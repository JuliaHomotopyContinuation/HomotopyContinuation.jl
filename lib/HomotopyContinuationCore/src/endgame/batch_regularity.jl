# 8-wide SIMD regular-endpoint verification for `EndgameFinishSink`: batches the three
# per-endpoint Jacobian + LU stages (equilibrated `J`/`J_ref` + `condest_1norm!`, and the
# two `δ = PERTURBATIONS[1]` perturbation Newton updates) across up to 8 finished paths at
# once using the idle `BatchWorkspace`. Any lane that is singular, ill-conditioned, or fails
# first-perturbation quadratic contraction falls back identically to scalar `check_regular`.
@inline function _can_batch_regular(Ew::Endgame, W::BatchWorkspace)
    return !WASM_BUILD && Ew.cert_level === :none && _polynomial_target(Ew) &&
        W.m == W.n && W.scale_c === nothing &&
        _is_solver_homotopy(W.homotopy) && _is_param_homotopy(W.homotopy) &&
        W.F_int isa ModelKit.InterpretedSystem && !isempty(W.jac_row_ptr)
end

# Inactive lanes repeat a live point. Only bits in mask can produce a result.
function _pack_regular_points!(W, mask)
    first = trailing_zeros(mask) + 1
    raw_x = reinterpret(reshape, Float64, W.x8)
    return @inbounds for w in 1:BATCH_W
        src = isodd(mask >> (w - 1)) ? w : first
        x = W.slots[src].x̂
        for j in eachindex(x)
            raw_x[w, j] = real(x[j])
            raw_x[BATCH_W + w, j] = imag(x[j])
        end
    end
end

@inline function _batch_jac_abs(re, im)
    r2 = muladd(re, re, im * im)
    return 0x1p-996 ≤ r2 < 0x1p996 ? sqrt(r2) : hypot(re, im)
end

@inline function _regular_row_max(W, raw_t, w, i, sc)
    mx = 0.0
    @inbounds for p in Int(W.jac_row_ptr[i]):(Int(W.jac_row_ptr[i + 1]) - 1)
        k = Int(W.jac_slot_idx[p])
        re, im = raw_t[w, k], raw_t[BATCH_W + w, k]
        isfinite(re) && isfinite(im) || return (false, 0.0)
        a = _batch_jac_abs(re, im) * sc[Int(W.jac_col_idx[p])]
        a > mx && (mx = a)
    end
    return (true, mx)
end

# Equilibrate J at the endpoint against the reference Jacobian. Leave the
# condition estimates in r_buf for the caller and the variable scales in M.
function _regular_condition_mask!(Ew, W, pending, lo, m)
    n = W.n
    F_int = W.F_int::ModelKit.InterpretedSystem
    jac8 = ModelKit.tapes(F_int.cache, Vector{ModelKit.ComplexVec8}).jac
    slots = W.slots
    row_ptr, col_idx = W.jac_row_ptr, W.jac_col_idx
    mask = (1 << m) - 1
    @inbounds for w in 1:m
        y = pending[lo + w - 1][2].x
        slot = slots[w]
        _perturbation_scale!(slot.M, y, Ew.tracker.s)
        _perturb!(slot.x̂, y, slot.M, Ew.phase, 0.1)
    end
    _pack_regular_points!(W, mask)
    ModelKit.execute!(W.u8, jac8, W.x8, W.p8)
    raw_t = reinterpret(reshape, Float64, jac8.tape)
    ref_ok_mask = mask
    @inbounds for w in 1:m
        slot = slots[w]
        for i in 1:n
            ok, slot.w[i] = _regular_row_max(W, raw_t, w, i, slot.M)
            ok || (ref_ok_mask &= ~(1 << (w - 1)))
        end
        copyto!(slot.x̂, pending[lo + w - 1][2].x)
    end
    _pack_regular_points!(W, mask)
    ModelKit.execute!(W.u8, W.U8, jac8, W.x8, W.p8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    eq_ok_mask = 0
    @inbounds for w in 1:m
        sc = slots[w].M
        mref = slots[w].w
        inv_row = slots[w].inv_w
        wi = BATCH_W + w
        ref_ok = ((ref_ok_mask >> (w - 1)) & 1) != 0
        ok_eq = true
        for i in 1:n
            ok, my = _regular_row_max(W, raw_t, w, i, sc)
            ok_eq &= ok
            sc_i = (ref_ok && isfinite(mref[i])) ? max(my, mref[i]) : my
            if sc_i > 0.0 && isfinite(sc_i)
                inv_row[i] = 1.0 / sc_i
            else
                inv_row[i] = 0.0
                ok_eq = false
            end
        end
        col_sum = slots[w].w
        fill!(col_sum, 0.0)
        for i in 1:n
            ir = inv_row[i]
            for p in Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                c = Int(col_idx[p])
                f = sc[c] * ir
                ur = raw_U[w, i, c] * f
                ui = raw_U[wi, i, c] * f
                raw_U[w, i, c] = ur
                raw_U[wi, i, c] = ui
                if !(isfinite(ur) && isfinite(ui))
                    ok_eq = false
                end
                col_sum[c] += _batch_jac_abs(ur, ui)
            end
        end
        W.s_buf[w] = maximum(col_sum)
        ok_eq && (eq_ok_mask |= 1 << (w - 1))
    end
    if m < BATCH_W
        @inbounds for w in (m + 1):BATCH_W
            wi = BATCH_W + w
            for i in 1:n
                for p in Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                    c = Int(col_idx[p])
                    raw_U[w, i, c] = raw_U[1, i, c]
                    raw_U[wi, i, c] = raw_U[BATCH_W + 1, i, c]
                end
            end
        end
    end

    limit = min(_rescale_threshold(Ew), _perturbation_limit(Ew))
    batch_factorize!(W.lu8, W.U8)
    active_mask = 0
    @inbounds for w in 1:m
        ((eq_ok_mask >> (w - 1)) & 1) == 0 && continue
        W.lu8.nonsingular[w] || continue
        try_extract_lane!(Ew.cond_lu, W.lu8, w) || continue
        κ = _condest_1norm_with_anorm!(Ew.cond_lu, W.s_buf[w], n, n, Ew.c_v, Ew.c_ξ, Ew.c_x)
        W.r_buf[w] = κ
        if isfinite(κ) && κ < limit
            active_mask |= 1 << (w - 1)
        end
    end

    return active_mask
end

# Evaluate and solve one Newton correction for all remaining lanes. The
# residual can use double-double precision while the factorization stays SIMD.
function _regular_newton_batch!(W, opts, B, mask, m)
    _pack_regular_points!(W, mask)
    _evaluate_factor!(W, opts, false)
    raw_u = reinterpret(reshape, Float64, W.u8)
    @inbounds for w in 1:m
        isodd(mask >> (w - 1)) || continue
        if !W.lu8.nonsingular[w]
            mask &= ~(1 << (w - 1))
        elseif B !== nothing
            x = W.slots[w].x̂
            for j in eachindex(x)
                B.x[j] = ComplexDF64(x[j])
            end
            ModelKit.evaluate!(B.u, W.F_int, B.x, B.p)
            for i in 1:W.n
                ui = ComplexF64(B.u[i])
                raw_u[w, i] = real(ui)
                raw_u[BATCH_W + w, i] = imag(ui)
            end
        end
    end
    mask == 0 && return 0
    batch_ldiv!(W.Δx8, W.lu8, W.u8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    @inbounds for w in 1:m
        isodd(mask >> (w - 1)) || continue
        Δx = W.slots[w].Δx
        for j in eachindex(Δx)
            Δx[j] = ComplexF64(raw_dx[w, j], raw_dx[BATCH_W + w, j])
        end
    end
    return mask
end

# Accept only lanes that pass the first perturbation. All other lanes go
# through the full scalar check, including smaller perturbations.
@noinline function _batch_regular_mask!(
        Ew::Endgame, W::BatchWorkspace,
        pending::Vector{Tuple{Int, PathResult, Float64}}, lo::Int, m::Int
    )
    m == 0 && return 0
    _, q_t = target_system_and_params(Ew.homotopy)
    @inbounds for j in eachindex(W.p8)
        W.p8[j] = ModelKit.ComplexVec8(ComplexF64(q_t[j]))
    end
    mask = _regular_condition_mask!(Ew, W, pending, lo, m)
    mask == 0 && return 0
    T = Ew.tracker
    B = EXTENDED_TRACKING ? dd_res_buffer(T) : nothing
    if B !== nothing
        @inbounds for j in eachindex(B.p)
            B.p[j] = ComplexDF64(q_t[j])
        end
    end
    δ = PERTURBATIONS[1]
    @inbounds for w in 1:m
        isodd(mask >> (w - 1)) || continue
        slot = W.slots[w]
        _perturb!(slot.x̂, pending[lo + w - 1][2].x, slot.M, Ew.phase, δ)
    end
    mask = _regular_newton_batch!(W, T.options, B, mask, m)
    @inbounds for w in 1:m
        isodd(mask >> (w - 1)) || continue
        slot = W.slots[w]
        n1 = _first_correction!(slot.x̂, slot.Δx, slot.M)
        W.s_buf[w] = n1
        isfinite(n1) && n1 > 0.0 || (mask &= ~(1 << (w - 1)))
    end
    mask == 0 && return 0
    mask = _regular_newton_batch!(W, T.options, B, mask, m)
    @inbounds for w in 1:m
        isodd(mask >> (w - 1)) || continue
        slot = W.slots[w]
        _, endpoint, acc = pending[lo + w - 1]
        verdict, _ = _perturbation_test(
            slot.x̂, slot.Δx, slot.M, endpoint.x,
            W.s_buf[w], δ, acc
        )
        verdict === :regular || (mask &= ~(1 << (w - 1)))
    end
    return mask
end
