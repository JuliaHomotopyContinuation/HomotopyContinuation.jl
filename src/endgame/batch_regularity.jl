# 8-wide SIMD regular-endpoint verification for `EndgameFinishSink`: batches the three
# per-endpoint Jacobian + LU stages (equilibrated `J`/`J_ref` + `condest_1norm!`, and the
# two `δ = PERTURBATIONS[1]` perturbation Newton updates) across up to 8 finished paths at
# once using the idle `BatchWorkspace`. Any lane that is singular, ill-conditioned, or fails
# first-perturbation quadratic contraction falls back identically to scalar `check_regular`.
@inline function _can_batch_regular(Ew::Endgame, W::BatchWorkspace)
    !WASM_BUILD && Ew.cert_level === :none && _polynomial_target(Ew) &&
        W.m == W.n && W.scale_c === nothing &&
        _is_solver_homotopy(W.homotopy) && _is_param_homotopy(W.homotopy) &&
        W.F_int isa ModelKit.InterpretedSystem && !isempty(W.jac_row_ptr)
end

# Return one bit per accepted lane. W.r_buf holds the corresponding condition
# estimates until the caller consumes the mask. Other lanes need check_regular.
@noinline function _batch_regular_mask!(Ew::Endgame, W::BatchWorkspace,
        pending::Vector{Tuple{Int,PathResult,Float64}}, lo::Int, m::Int)
    n = W.n
    F_int = W.F_int::ModelKit.InterpretedSystem
    _, q_t = target_system_and_params(Ew.homotopy)
    jac8 = ModelKit.tapes(F_int.cache, Vector{ModelKit.ComplexVec8}).jac
    T = Ew.tracker
    phase = Ew.phase
    sing_cond = Ew.options.sing_cond
    pert_cond_limit = Ew.certsys !== nothing ? min(sing_cond, 1e12) : sing_cond
    cond_thresh = min(0.01 * sing_cond, 1e8)
    slots = W.slots
    row_ptr, col_idx, slot_idx = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx

    @inbounds for j in eachindex(W.p8)
        W.p8[j] = ModelKit.ComplexVec8(ComplexF64(q_t[j]))
    end

    # Stage 1a: evaluate J_ref at y + 0.1 * sc * phase in 8-wide SIMD (read directly from tape).
    raw_x = reinterpret(reshape, Float64, W.x8)
    @inbounds for w = 1:m
        y = pending[lo + w - 1][2].x
        sc = slots[w].M
        wi = BATCH_W + w
        for j = 1:n
            yj = y[j]
            sj = max(abs(yj), PERTURBATION_FLOOR * T.s[j], floatmin())
            sc[j] = sj
            yr = yj + 0.1 * sj * phase[j]
            raw_x[w, j]  = real(yr)
            raw_x[wi, j] = imag(yr)
        end
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for j = 1:n
                raw_x[w, j]  = raw_x[1, j]
                raw_x[wi, j] = raw_x[BATCH_W + 1, j]
            end
        end
    end
    ModelKit.execute!(W.u8, jac8, W.x8, W.p8)
    raw_t = reinterpret(reshape, Float64, jac8.tape)
    ref_ok_mask = 0
    @inbounds for w = 1:m
        sc = slots[w].M
        mref = slots[w].w
        wi = BATCH_W + w
        ok_r = true
        for i = 1:n
            mx = 0.0
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                k = Int(slot_idx[p])
                jr, ji = raw_t[w, k], raw_t[wi, k]
                if !(isfinite(jr) && isfinite(ji))
                    ok_r = false
                end
                r2 = muladd(jr, jr, ji * ji)
                a = ((0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(jr, ji)) * sc[Int(col_idx[p])]
                a > mx && (mx = a)
            end
            mref[i] = mx
        end
        ok_r && (ref_ok_mask |= 1 << (w - 1))
    end

    # Stage 1b: evaluate J(y) in 8-wide SIMD, equilibrate in-place in W.U8, compute 1-norms.
    @inbounds for w = 1:m
        y = pending[lo + w - 1][2].x
        wi = BATCH_W + w
        for j = 1:n
            yj = y[j]
            raw_x[w, j]  = real(yj)
            raw_x[wi, j] = imag(yj)
        end
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for j = 1:n
                raw_x[w, j]  = raw_x[1, j]
                raw_x[wi, j] = raw_x[BATCH_W + 1, j]
            end
        end
    end
    ModelKit.execute!(W.u8, W.U8, jac8, W.x8, W.p8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    eq_ok_mask = 0
    @inbounds for w = 1:m
        sc = slots[w].M
        mref = slots[w].w
        inv_row = slots[w].inv_w
        wi = BATCH_W + w
        ref_ok = ((ref_ok_mask >> (w - 1)) & 1) != 0
        ok_eq = true
        for i = 1:n
            my = 0.0
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                k = Int(slot_idx[p])
                jr, ji = raw_t[w, k], raw_t[wi, k]
                if !(isfinite(jr) && isfinite(ji))
                    ok_eq = false
                end
                r2 = muladd(jr, jr, ji * ji)
                a = ((0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(jr, ji)) * sc[Int(col_idx[p])]
                a > my && (my = a)
            end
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
        for i = 1:n
            ir = inv_row[i]
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                c = Int(col_idx[p])
                f = sc[c] * ir
                ur = raw_U[w, i, c] * f
                ui = raw_U[wi, i, c] * f
                raw_U[w, i, c]  = ur
                raw_U[wi, i, c] = ui
                if !(isfinite(ur) && isfinite(ui))
                    ok_eq = false
                end
                r2 = muladd(ur, ur, ui * ui)
                col_sum[c] += (0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(ur, ui)
            end
        end
        anorm = 0.0
        for c = 1:n
            cs = col_sum[c]
            cs > anorm && (anorm = cs)
        end
        W.s_buf[w] = anorm
        ok_eq && (eq_ok_mask |= 1 << (w - 1))
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for i = 1:n
                for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                    c = Int(col_idx[p])
                    raw_U[w, i, c]  = raw_U[1, i, c]
                    raw_U[wi, i, c] = raw_U[BATCH_W + 1, i, c]
                end
            end
        end
    end

    # Stage 1c: 8-wide SIMD LU factorization + per-lane 1-norm condition estimate.
    batch_factorize!(W.lu8, W.U8)
    active_mask = 0
    @inbounds for w = 1:m
        ((eq_ok_mask >> (w - 1)) & 1) == 0 && continue
        W.lu8.nonsingular[w] || continue
        try_extract_lane!(Ew.cond_lu, W.lu8, w) || continue
        κ = _condest_1norm_with_anorm!(Ew.cond_lu, W.s_buf[w], n, n, Ew.c_v, Ew.c_ξ, Ew.c_x)
        W.r_buf[w] = κ
        if isfinite(κ) && κ < cond_thresh && κ < pert_cond_limit
            active_mask |= 1 << (w - 1)
        end
    end

    # Stage 2 & 3: 8-wide SIMD perturbation Newton steps #1 & #2 at δ = PERTURBATIONS[1].
    pass_mask = 0
    if active_mask != 0
        δ = PERTURBATIONS[1]
        first_w = trailing_zeros(active_mask) + 1
        @inbounds for w = 1:m
            ((active_mask >> (w - 1)) & 1) == 0 && continue
            y = pending[lo + w - 1][2].x
            sc = slots[w].M
            y2 = slots[w].x̂
            wi = BATCH_W + w
            for j = 1:n
                v = y[j] + δ * sc[j] * phase[j]
                y2[j] = v
                raw_x[w, j]  = real(v)
                raw_x[wi, j] = imag(v)
            end
        end
        @inbounds for w = 1:BATCH_W
            ((active_mask >> (w - 1)) & 1) != 0 && continue
            wi = BATCH_W + w
            w1i = BATCH_W + first_w
            for j = 1:n
                raw_x[w, j]  = raw_x[first_w, j]
                raw_x[wi, j] = raw_x[w1i, j]
            end
        end
        _evaluate_factor!(W, T.options, false)
        raw_u = reinterpret(reshape, Float64, W.u8)
        raw_dx = reinterpret(reshape, Float64, W.Δx8)
        B = EXTENDED_TRACKING ? dd_res_buffer(T) : nothing
        if B !== nothing
            @inbounds for j in eachindex(B.p)
                B.p[j] = ComplexDF64(q_t[j])
            end
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                if !W.lu8.nonsingular[w]
                    active_mask &= ~(1 << (w - 1))
                    continue
                end
                y2 = slots[w].x̂
                for j = 1:n
                    B.x[j] = ComplexDF64(y2[j])
                end
                ModelKit.evaluate!(B.u, F_int, B.x, B.p)
                wi = BATCH_W + w
                for i = 1:n
                    ui = ComplexF64(B.u[i])
                    raw_u[w, i]  = real(ui)
                    raw_u[wi, i] = imag(ui)
                end
            end
        else
            @inbounds for w = 1:m
                if ((active_mask >> (w - 1)) & 1) != 0 && !W.lu8.nonsingular[w]
                    active_mask &= ~(1 << (w - 1))
                end
            end
        end
        if active_mask != 0
            batch_ldiv!(W.Δx8, W.lu8, W.u8)
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                sc = slots[w].M
                y2 = slots[w].x̂
                wi = BATCH_W + w
                n1 = 0.0
                fin = true
                for j = 1:n
                    dr, di = raw_dx[w, j], raw_dx[wi, j]
                    if !(isfinite(dr) && isfinite(di))
                        fin = false; break
                    end
                    a = hypot(dr, di) / sc[j]
                    a > n1 && (n1 = a)
                    y2[j] -= ComplexF64(dr, di)
                end
                if fin && isfinite(n1) && n1 > 0.0
                    W.s_buf[w] = n1
                else
                    active_mask &= ~(1 << (w - 1))
                end
            end
        end

        if active_mask != 0
            first_w = trailing_zeros(active_mask) + 1
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                y2 = slots[w].x̂
                wi = BATCH_W + w
                for j = 1:n
                    v = y2[j]
                    raw_x[w, j]  = real(v)
                    raw_x[wi, j] = imag(v)
                end
            end
            @inbounds for w = 1:BATCH_W
                ((active_mask >> (w - 1)) & 1) != 0 && continue
                wi = BATCH_W + w
                w1i = BATCH_W + first_w
                for j = 1:n
                    raw_x[w, j]  = raw_x[first_w, j]
                    raw_x[wi, j] = raw_x[w1i, j]
                end
            end
            _evaluate_factor!(W, T.options, false)
            if B !== nothing
                @inbounds for w = 1:m
                    ((active_mask >> (w - 1)) & 1) == 0 && continue
                    if !W.lu8.nonsingular[w]
                        active_mask &= ~(1 << (w - 1))
                        continue
                    end
                    y2 = slots[w].x̂
                    for j = 1:n
                        B.x[j] = ComplexDF64(y2[j])
                    end
                    ModelKit.evaluate!(B.u, F_int, B.x, B.p)
                    wi = BATCH_W + w
                    for i = 1:n
                        ui = ComplexF64(B.u[i])
                        raw_u[w, i]  = real(ui)
                        raw_u[wi, i] = imag(ui)
                    end
                end
            else
                @inbounds for w = 1:m
                    if ((active_mask >> (w - 1)) & 1) != 0 && !W.lu8.nonsingular[w]
                        active_mask &= ~(1 << (w - 1))
                    end
                end
            end
            if active_mask != 0
                batch_ldiv!(W.Δx8, W.lu8, W.u8)
                @inbounds for w = 1:m
                    ((active_mask >> (w - 1)) & 1) == 0 && continue
                    y = pending[lo + w - 1][2].x
                    pre_acc = pending[lo + w - 1][3]
                    sc = slots[w].M
                    y2 = slots[w].x̂
                    wi = BATCH_W + w
                    n2 = 0.0
                    drift = 0.0
                    fin = true
                    for j = 1:n
                        dr, di = raw_dx[w, j], raw_dx[wi, j]
                        if !(isfinite(dr) && isfinite(di))
                            fin = false; break
                        end
                        a = hypot(dr, di) / sc[j]
                        a > n2 && (n2 = a)
                        d_j = abs((y2[j] - ComplexF64(dr, di)) - y[j]) / sc[j]
                        d_j > drift && (drift = d_j)
                    end
                    if fin
                        Θ = n2 / W.s_buf[w]
                        if isfinite(Θ) && Θ < QUADRATIC && drift ≤ max(0.1 * δ, 10.0 * pre_acc)
                            pass_mask |= 1 << (w - 1)
                        end
                    end
                end
            end
        end
    end
    pass_mask
end
