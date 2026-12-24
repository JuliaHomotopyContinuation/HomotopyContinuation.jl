# Parameter storage, evaluation and Taylor coefficients for packed paths.
# The workspace owns the buffers. The homotopy determines their contents.

const _SLOPE_GEN_COUNTER = Threads.Atomic{Int}(0)

function can_batch_track(H::ParameterHomotopy, options::TrackerOptions)
    H.path in (:linear, :arc, :geometric) || return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    n ≥ 1 && m ≥ n || return false
    if m > n
        return n ≤ BATCH_MAX_DENSE_N && m ≤ BATCH_MAX_OVERDET_M
    end
    if n ≤ BATCH_MAX_DENSE_N || schur_layout(F_int) !== nothing
        return true
    end
    bsl = block_schur_layout(F_int)
    bsl !== nothing && length(bsl.globals) ≤ BATCH_MAX_BLOCK_SCHUR_G && return true
    crl = const_row_layout(F_int)
    crl !== nothing && crl.m ≤ BATCH_MAX_DENSE_N && return true
    trl = tri_schur_layout(F_int)
    trl !== nothing && trl.g ≤ BATCH_MAX_DENSE_N && return true
    bl = banded_layout(F_int)
    bl !== nothing && (bl.kl + bl.ku) ≤ BATCH_MAX_DENSE_N && return true
    return !WASM_BUILD && n ≤ BATCH_MAX_SLOT_N && H.F isa ModelKit.InterpretedSystem
end

function init_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy)
    np = length(H.p)
    resize!(W.pH, np); copyto!(W.pH, H.p)
    resize!(W.qH, np); copyto!(W.qH, H.q)
    resize!(W.pq, np)
    resize!(W.p_slope_sc, np)
    @inbounds for j in 1:np
        W.pq[j] = H.p[j] - H.q[j]
    end
    W.slope_gen = 0
    return nothing
end

function batch_taylor!(
        A::_ArcBatch, H::ParameterHomotopy, order::Val, tx;
        incremental::Bool = false
    )
    ModelKit._arc_predict!(A.u8, A.tapes, order, tx, A.tp_arc)
    return nothing
end

@inline function pack_batch_homotopy!(
        A::_ArcBatch, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    _pack_arc_params!(A, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
    return nothing
end

# Fill 8-wide chord parameters at remaining chord fractions `r_buf[1..8]` matching `set_line!`
# directly into `dest[offset + j]`.
function _pack_batch_params_into!(
        dest::Vector{ComplexVec8}, offset::Int,
        W::BatchWorkspace, ca::Float64, cb::Float64, is_chord::Bool
    )
    r_buf = W.r_buf
    pq = W.pq
    pH, qH = W.pH, W.qH
    d = ca - cb
    lanes = Val(BATCH_W)
    @inbounds begin
        c_tup = ntuple(w -> is_chord ? (cb + r_buf[w] * d) : r_buf[w], lanes)
        fp_tup = ntuple(w -> (c_tup[w] - 1.0)^2 < c_tup[w] * c_tup[w], lanes)
        s_tup = ntuple(w -> ifelse(fp_tup[w], c_tup[w] - 1.0, c_tup[w]), lanes)
        all_fp = fp_tup[1] & fp_tup[2] & fp_tup[3] & fp_tup[4] &
            fp_tup[5] & fp_tup[6] & fp_tup[7] & fp_tup[8]
        any_fp = fp_tup[1] | fp_tup[2] | fp_tup[3] | fp_tup[4] |
            fp_tup[5] | fp_tup[6] | fp_tup[7] | fp_tup[8]
        if all_fp
            for j in eachindex(pq)
                pj = pH[j]; dq = pq[j]
                pjr, pji = real(pj), imag(pj)
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, pjr), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, pji), lanes),
                )
            end
        elseif !any_fp
            for j in eachindex(pq)
                qj = qH[j]; dq = pq[j]
                qjr, qji = real(qj), imag(qj)
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, qjr), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, qji), lanes),
                )
            end
        else
            m_tup = ntuple(w -> fp_tup[w] ? ~UInt64(0) : UInt64(0), lanes)
            for j in eachindex(pq)
                pj = pH[j]; qj = qH[j]; dq = pq[j]
                pjr_u = reinterpret(UInt64, real(pj)); qjr_u = reinterpret(UInt64, real(qj))
                pji_u = reinterpret(UInt64, imag(pj)); qji_u = reinterpret(UInt64, imag(qj))
                xr = pjr_u ⊻ qjr_u; xi = pji_u ⊻ qji_u
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, reinterpret(Float64, qjr_u ⊻ (xr & m_tup[w]))), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, reinterpret(Float64, qji_u ⊻ (xi & m_tup[w]))), lanes),
                )
            end
        end
    end
    return dest
end

@inline function _pack_batch_params!(
        W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool
    )
    W.p_in_jac = false
    return _pack_batch_params_into!(W.p8, 0, W, ca, cb, is_chord)
end

function _set_chord_slopes!(
        W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool
    )
    raw_D = reinterpret(reshape, Float64, W.tp_lin.data) # (16, 2, np)
    p_sc = W.p_slope_sc
    d = ca - cb
    pH, qH = W.pH, W.qH
    @inbounds for j in 1:W.np
        sl = is_chord ? (-d * W.pq[j]) : (qH[j] - pH[j])
        p_sc[j] = sl
        sr, si = real(sl), imag(sl)
        @simd ivdep for w in 1:BATCH_W
            raw_D[w, 2, j] = sr
            raw_D[BATCH_W + w, 2, j] = si
        end
    end
    W.slope_gen = Threads.atomic_add!(_SLOPE_GEN_COUNTER, 1) + 1
    return nothing
end

@inline set_batch_chord!(
    W::BatchWorkspace, ::ParameterHomotopy,
    ca::Float64, cb::Float64, is_chord::Bool
) =
    _set_chord_slopes!(W, ca, cb, is_chord)

# Curved edges carry per-coordinate quadratic arc weights `_arc_weight(j)`.
# Compute the arc scalars once per path. The width is known at compile time.
function _pack_arc_params!(W, ca, cb, α, weights::Vector{Float64}, for_taylor::Bool = false)
    d = ca - cb
    d2 = d * d
    r = W.r_buf
    lanes = Val(_width(W))
    c = ntuple(w -> @inbounds(r[w] == 1.0 ? ca : muladd(r[w], d, cb)), lanes)
    fp = ntuple(w -> c[w] > 0.5, lanes)
    s = ntuple(w -> ifelse(fp[w], c[w] - 1, c[w]), lanes)
    v = ntuple(w -> 1 - c[w], lanes)
    z = ntuple(w -> 2c[w] - 1, lanes)
    tp = W.tp_arc.data
    @inbounds for j in eachindex(W.pq)
        αj = α * weights[j]
        pr, pi = reim(W.pH[j])
        qr, qi = reim(W.qH[j])
        dr, di = reim(W.pq[j])
        y = ntuple(w -> αj * c[w] * v[w], lanes)
        vr = ntuple(w -> ifelse(fp[w], pr, qr) + (s[w] * dr + y[w] * di), lanes)
        vi = ntuple(w -> ifelse(fp[w], pi, qi) + (s[w] * di - y[w] * dr), lanes)
        W.p8[j] = ComplexVec(vr, vi)
        if for_taylor
            sli = ntuple(w -> -d * αj * z[w], lanes)
            sr = ntuple(w -> -d * dr - sli[w] * di, lanes)
            si = ntuple(w -> -d * di + sli[w] * dr, lanes)
            qval = αj * d2
            tp[1, j] = W.p8[j]
            tp[2, j] = ComplexVec(sr, si)
            tp[3, j] = ComplexVec{_width(W)}(ComplexF64(-qval * di, qval * dr))
            tp[4, j] = zero(eltype(tp))
        end
    end
    return W.p8
end

@inline function _geo_param_lane(pj::ComplexF64, qj::ComplexF64, Lj::ComplexF64, cw::Float64)
    cw == 1.0 && return pj
    cw == 0.0 && return qj
    if cw <= 0.5
        z = cw * Lj
        return abs2(z) < 0.01 ? (qj + qj * expm1(z)) : (qj * exp(z))
    else
        z = (cw - 1.0) * Lj
        return abs2(z) < 0.01 ? (pj + pj * expm1(z)) : (pj * exp(z))
    end
end

function _pack_geo_taylor_from_p8!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64
    )
    d = ca - cb
    p8 = W.p8
    tp = W.tp_arc.data
    geo, L, pq = H.geo, H.L, W.pq
    z = zero(ComplexVec8)
    @inbounds for j in eachindex(pq)
        a8 = p8[j]
        tp[1, j] = a8
        if geo[j]
            b = -d * L[j]
            b2 = 0.5 * (b * b)
            b3 = (1.0 / 6.0) * (b * (b * b))
            tp[2, j] = ModelKit.op_mul(b, a8)
            tp[3, j] = ModelKit.op_mul(b2, a8)
            tp[4, j] = ModelKit.op_mul(b3, a8)
        else
            tp[2, j] = ComplexVec8(-d * pq[j])
            tp[3, j] = z
            tp[4, j] = z
        end
    end
    return nothing
end

# Keep the eight lane evaluations explicit. Replacing them with a tuple map
# can change the rounding of the Taylor coefficients on ARM.
function _pack_geo_params!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    d = ca - cb
    r = W.r_buf
    lanes = Val(BATCH_W)
    c = ntuple(w -> @inbounds(is_chord ? (r[w] == 1.0 ? ca : muladd(r[w], d, cb)) : r[w]), lanes)
    c1 = c[1]
    all_same = (c[2] == c1) & (c[3] == c1) & (c[4] == c1) &
        (c[5] == c1) & (c[6] == c1) & (c[7] == c1) & (c[8] == c1)
    pH, qH, pq = W.pH, W.qH, W.pq
    geo, L = H.geo, H.L
    p8 = W.p8
    tp = W.tp_arc.data
    z = zero(ComplexVec8)
    @inbounds for j in eachindex(pq)
        pj = pH[j]; qj = qH[j]
        if geo[j]
            Lj = L[j]
            a8 = if all_same
                ComplexVec8(_geo_param_lane(pj, qj, Lj, c1))
            else
                a1 = _geo_param_lane(pj, qj, Lj, c[1])
                a2 = _geo_param_lane(pj, qj, Lj, c[2])
                a3 = _geo_param_lane(pj, qj, Lj, c[3])
                a4 = _geo_param_lane(pj, qj, Lj, c[4])
                a5 = _geo_param_lane(pj, qj, Lj, c[5])
                a6 = _geo_param_lane(pj, qj, Lj, c[6])
                a7 = _geo_param_lane(pj, qj, Lj, c[7])
                a8v = _geo_param_lane(pj, qj, Lj, c[8])
                ComplexVec8(
                    (real(a1), real(a2), real(a3), real(a4), real(a5), real(a6), real(a7), real(a8v)),
                    (imag(a1), imag(a2), imag(a3), imag(a4), imag(a5), imag(a6), imag(a7), imag(a8v)),
                )
            end
            p8[j] = a8
            if for_taylor
                b = -d * Lj
                b2 = 0.5 * (b * b)
                b3 = (1.0 / 6.0) * (b * (b * b))
                tp[1, j] = a8
                tp[2, j] = ModelKit.op_mul(b, a8)
                tp[3, j] = ModelKit.op_mul(b2, a8)
                tp[4, j] = ModelKit.op_mul(b3, a8)
            end
        else
            dq = pq[j]
            a8 = if all_same
                fp = (c1 - 1.0)^2 < c1 * c1
                ComplexVec8((fp ? pj : qj) + (fp ? c1 - 1.0 : c1) * dq)
            else
                pjr, pji = reim(pj); qjr, qji = reim(qj); dqr, dqi = reim(dq)
                ComplexVec8(
                    ntuple(
                        w -> begin
                            cw = c[w]; fp_w = (cw - 1.0)^2 < cw * cw
                            muladd(ifelse(fp_w, cw - 1.0, cw), dqr, ifelse(fp_w, pjr, qjr))
                        end, lanes
                    ),
                    ntuple(
                        w -> begin
                            cw = c[w]; fp_w = (cw - 1.0)^2 < cw * cw
                            muladd(ifelse(fp_w, cw - 1.0, cw), dqi, ifelse(fp_w, pji, qji))
                        end, lanes
                    ),
                )
            end
            p8[j] = a8
            if for_taylor
                tp[1, j] = a8
                tp[2, j] = ComplexVec8(-d * dq)
                tp[3, j] = z
                tp[4, j] = z
            end
        end
    end
    return p8
end

@inline function pack_batch_homotopy!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    W.p_in_jac = false
    if _curved(H)
        _pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
        return nothing
    elseif H.path === :geometric
        _pack_geo_params!(W, H, ca, cb, is_chord, for_taylor)
        return nothing
    end
    _pack_batch_params!(W, ca, cb, is_chord)
    if for_taylor && !(
            W.F_int isa ModelKit.InterpretedSystem &&
                (W.F_int.cache.f64.eval.sequence.is_poly_ops || W.F_int.cache.f64.eval.sequence.is_rat_ops)
        )
        raw_tp = reinterpret(reshape, Float64, W.tp_lin.data)
        raw_p = reinterpret(reshape, Float64, W.p8)
        @inbounds for j in 1:W.np
            @simd ivdep for w in 1:BATCH_W
                raw_tp[w, 1, j] = raw_p[w, j]
                raw_tp[BATCH_W + w, 1, j] = raw_p[BATCH_W + w, j]
            end
        end
    end
    return nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace, ::ParameterHomotopy)
    if W.F_int isa ModelKit.InterpretedSystem && W.scale_c === nothing
        jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
        ModelKit.execute!(W.u8, W.U8, jac, W.x8, W.p8; structural_zeros_clean = true)
    else
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, W.F_int, W.x8, W.p8)
    end
    return nothing
end

# Separate curved-arc SIMD Taylor evaluation behind a runtime barrier so straight-line
# parameter batch tracking does not eagerly compile generic `execute_taylor_tape!` for
# `Matrix{ComplexVec8}` during precompilation (compiled lazily on first curved-arc track).
@noinline function _batch_taylor_arc!(W::BatchWorkspace, K::Int, incremental::Bool)
    if W.F_int isa ModelKit.InterpretedSystem && W.F_int.cache.f64.eval.sequence.is_poly_ops
        t = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8})
        if K == 1
            ModelKit._arc_predict!(W.u8, t, Val(1), W.tx1, W.tp_arc)
        elseif K == 2
            ModelKit._arc_predict!(W.u8, t, Val(2), W.tx2, W.tp_arc)
        else
            ModelKit._arc_predict!(W.u8, t, Val(3), W.tx3, W.tp_arc)
        end
    elseif K == 1
        ModelKit.taylor!(W.u8, Val(1), W.F_int, W.tx1, W.tp_arc; incremental)
    elseif K == 2
        ModelKit.taylor!(W.u8, Val(2), W.F_int, W.tx2, W.tp_arc; incremental)
    else
        ModelKit.taylor!(W.u8, Val(3), W.F_int, W.tx3, W.tp_arc; incremental)
    end
    return nothing
end

@inline function batch_taylor!(
        W::BatchWorkspace, H::ParameterHomotopy, ::Val{K}, tx;
        incremental::Bool = false
    ) where {K}
    if _curved(H) || H.path === :geometric
        Base.inferencebarrier(_batch_taylor_arc!)(W, K, incremental)
    elseif W.F_int isa ModelKit.InterpretedSystem
        tape = ModelKit._predictor_tape(W.F_int.cache)
        if W.slope_gen > 0 && (tape.sequence.is_poly_ops || tape.sequence.is_rat_ops)
            if W.p_in_jac
                jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
                p0_off = first(jac.sequence.parameters_range) - 1
                ModelKit.execute_linear_predictor_fast!(
                    W.u8, Val(K), tape, tx, jac.tape,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, p0_off
                )
            else
                ModelKit.execute_linear_predictor_fast!(
                    W.u8, Val(K), tape, tx, W.p8,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, 0
                )
            end
        else
            ModelKit.taylor!(W.u8, Val(K), W.F_int, tx, W.tp_lin; incremental)
        end
    else
        ModelKit.taylor!(W.u8, Val(K), W.F_int, tx, W.tp_lin; incremental)
    end
    return nothing
end

# The Jacobian tape can own the only copy of the current parameters.
# Repeated chord corrections may reuse the previous transfer to the value tape.
@inline function _batch_values!(A::_ArcBatch, u, x, first_call)
    ModelKit.execute!(u, A.tapes.eval, x, A.p8)
    return nothing
end

@inline function _batch_values!(W::BatchWorkspace, u, x, first_call)
    if !(W.F_int isa ModelKit.InterpretedSystem)
        ModelKit.evaluate!(u, W.F_int, x, W.p8)
        return nothing
    end
    t8 = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8})
    ev = t8.eval
    if W.p_in_jac
        jac = t8.jac
        pr_j = jac.sequence.parameters_range
        if !WASM_BUILD && ev.fused !== nothing && !ev.sequence.has_param_stage && !ev.sequence.has_t_stage
            if first_call
                pr_e = ev.sequence.parameters_range
                copyto!(ev.tape, first(pr_e), jac.tape, first(pr_j), length(pr_e))
            end
            ModelKit.execute_preloaded_p!(u, nothing, ev, x)
            return nothing
        end
        copyto!(W.p8, 1, jac.tape, first(pr_j), length(pr_j))
        W.p_in_jac = false
    end
    ModelKit.execute!(u, ev, x, W.p8)
    return nothing
end

@inline function batch_eval_chord!(W::_BatchBuffers, first_call::Bool = true)
    _batch_values!(W, W.u8, W.x8, first_call)
    W isa BatchWorkspace && _scale_u!(W)
    return nothing
end

@inline batch_eval_probe!(W::_BatchBuffers, u, x) = _batch_values!(W, u, x, true)

@inline _incremental_batch_rows(W) =
    _is_param_homotopy(W.homotopy) && W.F_int isa ModelKit.InterpretedSystem

@inline function _prepare_batch_taylor!(W, ca, cb, is_chord, is_init, first_slot)
    H, r_buf = W.homotopy, W.r_buf
    slots, batch_ids, lanes = W.slots, W.batch_ids, W.conv_lanes
    # The linear parameter interpreter reads only row k on incremental pass k.
    # Curved parameter homotopies fill all four rows of W.tp_arc.
    incremental_rows = _incremental_batch_rows(W)
    if incremental_rows && !_is_curved_param(H)
        # `_fire_newton!` / `_fire_init!` already packed valid parameters for every
        # lane in `W.p8` (or `jac.tape` when `W.p_in_jac`). Only non-polynomial tapes
        # read `W.tp_lin.data[1, :]`.
        if !(W.F_int.cache.f64.eval.sequence.is_poly_ops || W.F_int.cache.f64.eval.sequence.is_rat_ops)
            @inbounds for j in eachindex(W.p8)
                W.tp_lin.data[1, j] = W.p8[j]
            end
        end
    elseif incremental_rows && W isa BatchWorkspace && _is_geo_param(H)
        # Reuse the exponential values from the Jacobian evaluation.
        _pack_geo_taylor_from_p8!(W, H, ca, cb)
    else
        fill!(r_buf, is_init ? 1.0 : first_slot.r′)
        @inbounds for w in lanes
            r_buf[w] = is_init ? 1.0 : slots[batch_ids[w]].r′
        end
        pack_batch_homotopy!(W, H, ca, cb, is_chord, true)
    end
    return incremental_rows
end

# Large linear parameter vectors can go straight into a fused Jacobian tape.
@inline function _prepare_batch_jacobian!(A, cfg)
    lu8 = A.lu8
    direct_p = !WASM_BUILD && A isa BatchWorkspace && A.np >= 32 &&
        A.scale_c === nothing && _is_solver_homotopy(A.homotopy) &&
        _is_param_homotopy(A.homotopy) && !_is_curved_param(A.homotopy) &&
        A.F_int isa ModelKit.InterpretedSystem &&
        (A.F_int.cache.f64.eval.sequence.is_poly_ops || A.F_int.cache.f64.eval.sequence.is_rat_ops) &&
        (
        lu8.tag == BLU_SPLIT || lu8.tag == BLU_QR || lu8.tag == BLU_CONST_ROW ||
            A.tri_schur_input !== nothing || A.block_schur_input !== nothing ||
            A.schur_input !== nothing || A.banded_input !== nothing
    )
    if direct_p
        jac = ModelKit.tapes(A.F_int.cache, Vector{ComplexVec8}).jac
        if jac.fused !== nothing && !jac.sequence.has_param_stage && !jac.sequence.has_t_stage
            _pack_batch_params_into!(
                jac.tape, first(jac.sequence.parameters_range) - 1,
                A, cfg.ca, cfg.cb, cfg.is_chord
            )
            A.p_in_jac = true
            return nothing
        end
    end
    return pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
end
