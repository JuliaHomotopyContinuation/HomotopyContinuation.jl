# Anchor construction for every active QR lane at the start of a path.
@noinline function _batch_qr_anchor_all!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        F::BatchQR{N}, ok_vec::Vector{Bool}, m_lanes::Int
    ) where {N}
    m_eq, n = F.m, F.n
    M, τ, bbuf, rs_src = F.M, F.τ, F.bbuf, F.row_scale
    raw_b = reinterpret(reshape, Float64, bbuf)
    @inbounds for w in 1:m_lanes
        ok_vec[w] || continue
        st = slots[batch_ids[w]].st
        proj = _qr_proj!(st, m_eq, n)
        rs, rse = proj.rs, proj.rs_exp
        esum = 0
        for i in 1:m_eq
            sc = rs_src[w, i]
            rs[i] = sc
            ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
            rse[i] = ei
            esum += ei
        end
        proj.rs_exp_sum = esum
        proj.valid = true
    end
    z8 = zero(ComplexVec{N})
    o8 = ComplexVec{N}(1.0)
    @inbounds for j in 1:n
        fill!(bbuf, z8)
        bbuf[j] = o8
        for k in j:-1:1
            LA.batch_qr_apply_vec!(M, bbuf, k, m_eq, conj(τ[k]))
        end
        for w in 1:m_lanes
            ok_vec[w] || continue
            proj = slots[batch_ids[w]].st.history.qr_proj::_QRDetProj
            Qr, Qi = proj.Qr, proj.Qi
            wi = N + w
            for i in 1:m_eq
                Qr[j, i] = raw_b[w, i]
                Qi[j, i] = -raw_b[wi, i]
            end
        end
    end
    @inbounds for w in 1:m_lanes
        ok_vec[w] || continue
        st = slots[batch_ids[w]].st
        ok, pr, pi, a2, e = _qr_diag_det_raw(F, w)
        _det_store_init!(st, ok, pr, pi, a2, e)
    end
    return nothing
end

@inline function _qr_fill_batch_lu_lane!(raw_M, proj::_QRDetProj, w::Int)
    n = proj.n
    Mr, Mi = proj.Mr, proj.Mi
    wi = (size(raw_M, 1) ÷ 2) + w
    @inbounds for c in 1:n, j in 1:n
        raw_M[w, j, c] = Mr[j, c]
        raw_M[wi, j, c] = Mi[j, c]
    end
    return nothing
end

@inline function _qr_fill_batch_lu_ident!(raw_M, n::Int, w::Int)
    wi = (size(raw_M, 1) ÷ 2) + w
    @inbounds for c in 1:n, j in 1:n
        raw_M[w, j, c] = (j == c) ? 1.0 : 0.0
        raw_M[wi, j, c] = 0.0
    end
    return nothing
end

# Anchored Plücker QR determinant. Use scalar SplitLU for one or two active lanes.
@inline function _batch_det_newton_qr_simd_tape!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        blu::BatchSplitLU{N}, tape::Vector{ComplexVec{N}},
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32},
        ok_vec::Vector{Bool}, m::Int, n::Int
    )::UInt8 where {N}
    raw_M = reinterpret(reshape, Float64, blu.M)
    raw_t = reinterpret(reshape, Float64, tape)
    active_mask = UInt8(0)
    @inbounds for w in 1:m
        slot = slots[batch_ids[w]]
        p = slot.st.history
        proj = p === nothing ? nothing : p.qr_proj
        if ok_vec[w] && proj !== nothing && proj.valid
            _qr_proj_mul_tape!(proj, raw_t, rp, ci, si, w, N)
            _qr_fill_batch_lu_lane!(raw_M, proj, w)
            active_mask |= UInt8(1) << (w - 1)
        else
            _qr_fill_batch_lu_ident!(raw_M, n, w)
        end
    end
    @inbounds for w in (m + 1):N
        _qr_fill_batch_lu_ident!(raw_M, n, w)
    end
    return active_mask
end

@inline function _batch_det_newton_qr_simd_U8!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        blu::BatchSplitLU{N}, U8::Matrix{ComplexVec{N}},
        ok_vec::Vector{Bool}, m::Int, n::Int
    )::UInt8 where {N}
    raw_M = reinterpret(reshape, Float64, blu.M)
    raw_U = reinterpret(reshape, Float64, U8)
    active_mask = UInt8(0)
    @inbounds for w in 1:m
        slot = slots[batch_ids[w]]
        p = slot.st.history
        proj = p === nothing ? nothing : p.qr_proj
        if ok_vec[w] && proj !== nothing && proj.valid
            _qr_proj_mul_U8!(proj, raw_U, w, N)
            _qr_fill_batch_lu_lane!(raw_M, proj, w)
            active_mask |= UInt8(1) << (w - 1)
        else
            _qr_fill_batch_lu_ident!(raw_M, n, w)
        end
    end
    @inbounds for w in (m + 1):N
        _qr_fill_batch_lu_ident!(raw_M, n, w)
    end
    return active_mask
end

@noinline function _batch_det_newton_qr!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        W::BatchWorkspace, ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    tape = W.jac_tape
    blu = W.qr_det_lu
    if blu !== nothing && m >= 3
        active_mask = if W.direct_jac && !isempty(W.jac_row_ptr) && tape !== nothing
            _batch_det_newton_qr_simd_tape!(
                slots, batch_ids, blu, tape,
                W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx, ok_vec, m, W.n
            )
        else
            _batch_det_newton_qr_simd_U8!(slots, batch_ids, blu, W.U8, ok_vec, m, W.n)
        end
        LA.factor_batch_split!(blu)
        pr8, pi8, odd8 = _simd_det_split8(blu)
        blu_ok = blu.nonsingular
        @inbounds for w in 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            bit = UInt8(1) << (w - 1)
            if (active_mask & bit) != UInt8(0) && blu_ok[w]
                prw = pr8[w]; piw = pi8[w]
                a2 = muladd(prw, prw, piw * piw)
                if 0x1p-450 <= a2 <= 0x1p450
                    neg = (odd8 & bit) != UInt8(0)
                    pr = neg ? -prw : prw
                    pi = neg ? -piw : piw
                    hard, early = _det_newton_update_state!(slot.st, true, pr, pi, a2, 0, slot.iters + 1, rules)
                else
                    ok, pr, pi, a2s, e = _det_raw_scaled(blu, w)
                    hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
                end
            else
                hard, early = _det_newton_update_state!(slot.st, false, 0.0, 0.0, 0.0, 0, slot.iters + 1, rules)
            end
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
        return (hard_mask, early_mask)
    end
    if W.direct_jac && !isempty(W.jac_row_ptr) && tape !== nothing
        raw_t = reinterpret(reshape, Float64, tape)
        rp, ci, si = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
        @inbounds for w in 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            p = slot.st.history
            proj = p === nothing ? nothing : p.qr_proj
            ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
                _qr_det_eval_tape!(proj, raw_t, rp, ci, si, w, _width(W)) :
                (false, 0.0, 0.0, 0.0, 0)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
            bit = UInt8(1) << (w - 1)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
    else
        raw_U = reinterpret(reshape, Float64, W.U8)
        @inbounds for w in 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            p = slot.st.history
            proj = p === nothing ? nothing : p.qr_proj
            ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
                _qr_det_eval_U8!(proj, raw_U, w, _width(W)) :
                (false, 0.0, 0.0, 0.0, 0)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
            bit = UInt8(1) << (w - 1)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
    end
    return (hard_mask, early_mask)
end

# Zero-closure, zero-alloc 8-wide SIMD sparse row-norm-squared extraction for Hadamard
# normalization (runs at most once per batch, touching each tape cache line once).
@inline function _add_abs2_8(a::NTuple{8, Float64}, v::ModelKit.ComplexVec8)
    r, iv = v.r, v.i
    return (
        muladd(r[1], r[1], muladd(iv[1], iv[1], a[1])),
        muladd(r[2], r[2], muladd(iv[2], iv[2], a[2])),
        muladd(r[3], r[3], muladd(iv[3], iv[3], a[3])),
        muladd(r[4], r[4], muladd(iv[4], iv[4], a[4])),
        muladd(r[5], r[5], muladd(iv[5], iv[5], a[5])),
        muladd(r[6], r[6], muladd(iv[6], iv[6], a[6])),
        muladd(r[7], r[7], muladd(iv[7], iv[7], a[7])),
        muladd(r[8], r[8], muladd(iv[8], iv[8], a[8])),
    )
end

@inline function _had_lane_dst!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        w::Int, n::Int, is_init::Bool
    )::Vector{Float64}
    p = _regular_history!(slots[batch_ids[w]].st)
    return _had_ensure_vec!(is_init ? p.had_curr : p.had_trial, n)
end

@inline function _had_set_ok!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        w::Int, ok::Bool, is_init::Bool
    )
    p = _regular_history!(slots[batch_ids[w]].st)
    if is_init
        p.had_has_curr = ok
        p.had_has_past = false
        p.had_has_ppast = false
        p.had_has_trial = false
    else
        p.had_has_trial = ok
    end
    return nothing
end

@noinline function _batch_had_from_tape!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        tape::Vector{ModelKit.ComplexVec8}, rp::Vector{Int32}, si::Vector{Int32},
        m::Int, n::Int, is_init::Bool
    )
    if m == 8
        @inbounds begin
            p1 = _regular_history!(slots[batch_ids[1]].st); d1 = _had_ensure_vec!(is_init ? p1.had_curr : p1.had_trial, n)
            p2 = _regular_history!(slots[batch_ids[2]].st); d2 = _had_ensure_vec!(is_init ? p2.had_curr : p2.had_trial, n)
            p3 = _regular_history!(slots[batch_ids[3]].st); d3 = _had_ensure_vec!(is_init ? p3.had_curr : p3.had_trial, n)
            p4 = _regular_history!(slots[batch_ids[4]].st); d4 = _had_ensure_vec!(is_init ? p4.had_curr : p4.had_trial, n)
            p5 = _regular_history!(slots[batch_ids[5]].st); d5 = _had_ensure_vec!(is_init ? p5.had_curr : p5.had_trial, n)
            p6 = _regular_history!(slots[batch_ids[6]].st); d6 = _had_ensure_vec!(is_init ? p6.had_curr : p6.had_trial, n)
            p7 = _regular_history!(slots[batch_ids[7]].st); d7 = _had_ensure_vec!(is_init ? p7.had_curr : p7.had_trial, n)
            p8 = _regular_history!(slots[batch_ids[8]].st); d8 = _had_ensure_vec!(is_init ? p8.had_curr : p8.had_trial, n)
            for i in 1:n
                s = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                for idx in Int(rp[i]):(Int(rp[i + 1]) - 1)
                    s = _add_abs2_8(s, tape[Int(si[idx])])
                end
                d1[i] = s[1]; d2[i] = s[2]; d3[i] = s[3]; d4[i] = s[4]
                d5[i] = s[5]; d6[i] = s[6]; d7[i] = s[7]; d8[i] = s[8]
            end
            if is_init
                p1.had_has_curr = true; p1.had_has_past = false; p1.had_has_ppast = false; p1.had_has_trial = false
                p2.had_has_curr = true; p2.had_has_past = false; p2.had_has_ppast = false; p2.had_has_trial = false
                p3.had_has_curr = true; p3.had_has_past = false; p3.had_has_ppast = false; p3.had_has_trial = false
                p4.had_has_curr = true; p4.had_has_past = false; p4.had_has_ppast = false; p4.had_has_trial = false
                p5.had_has_curr = true; p5.had_has_past = false; p5.had_has_ppast = false; p5.had_has_trial = false
                p6.had_has_curr = true; p6.had_has_past = false; p6.had_has_ppast = false; p6.had_has_trial = false
                p7.had_has_curr = true; p7.had_has_past = false; p7.had_has_ppast = false; p7.had_has_trial = false
                p8.had_has_curr = true; p8.had_has_past = false; p8.had_has_ppast = false; p8.had_has_trial = false
            else
                p1.had_has_trial = true; p2.had_has_trial = true; p3.had_has_trial = true; p4.had_has_trial = true
                p5.had_has_trial = true; p6.had_has_trial = true; p7.had_has_trial = true; p8.had_has_trial = true
            end
        end
        return nothing
    end
    d1 = _had_lane_dst!(slots, batch_ids, 1, n, is_init)
    d2 = m >= 2 ? _had_lane_dst!(slots, batch_ids, 2, n, is_init) : d1
    d3 = m >= 3 ? _had_lane_dst!(slots, batch_ids, 3, n, is_init) : d1
    d4 = m >= 4 ? _had_lane_dst!(slots, batch_ids, 4, n, is_init) : d1
    d5 = m >= 5 ? _had_lane_dst!(slots, batch_ids, 5, n, is_init) : d1
    d6 = m >= 6 ? _had_lane_dst!(slots, batch_ids, 6, n, is_init) : d1
    d7 = m >= 7 ? _had_lane_dst!(slots, batch_ids, 7, n, is_init) : d1
    @inbounds for i in 1:n
        s = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        for idx in Int(rp[i]):(Int(rp[i + 1]) - 1)
            s = _add_abs2_8(s, tape[Int(si[idx])])
        end
        d1[i] = s[1]
        if m >= 2
            d2[i] = s[2]
        end
        if m >= 3
            d3[i] = s[3]
        end
        if m >= 4
            d4[i] = s[4]
        end
        if m >= 5
            d5[i] = s[5]
        end
        if m >= 6
            d6[i] = s[6]
        end
        if m >= 7
            d7[i] = s[7]
        end
    end
    @inbounds for w in 1:m
        _had_set_ok!(slots, batch_ids, w, true, is_init)
    end
    return nothing
end

@noinline function _batch_had_from_U8!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        U8::Matrix{ModelKit.ComplexVec{W}}, m::Int, m_eq::Int, n_var::Int, is_init::Bool
    ) where {W}
    raw_U = reinterpret(reshape, Float64, U8)
    @inbounds for w in 1:m
        dst = _had_lane_dst!(slots, batch_ids, w, m_eq, is_init)
        fill!(dst, 0.0)
        wi = W + w
        for j in 1:n_var, i in 1:m_eq
            vr, vi = raw_U[w, i, j], raw_U[wi, i, j]
            dst[i] = muladd(vr, vr, muladd(vi, vi, dst[i]))
        end
        ok = true
        for i in 1:m_eq
            s = dst[i]
            if !(0x1p-900 < s < 0x1p900)
                ok = false
                break
            end
        end
        _had_set_ok!(slots, batch_ids, w, ok, is_init)
    end
    return nothing
end

@noinline function _batch_had_from_tape_lanes!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        tape::Vector{ModelKit.ComplexVec{AW}}, rp::Vector{Int32}, si::Vector{Int32},
        m::Int, n::Int, is_init::Bool
    ) where {AW}
    raw_t = reinterpret(reshape, Float64, tape)
    @inbounds for w in 1:m
        dst = _had_lane_dst!(slots, batch_ids, w, n, is_init)
        wi = AW + w
        ok = true
        for i in 1:n
            s = 0.0
            for idx in Int(rp[i]):(Int(rp[i + 1]) - 1)
                k = Int(si[idx])
                vr = raw_t[w, k]
                vi = raw_t[wi, k]
                s = muladd(vr, vr, muladd(vi, vi, s))
            end
            dst[i] = s
            ok &= (0x1p-900 < s < 0x1p900)
        end
        _had_set_ok!(slots, batch_ids, w, ok, is_init)
    end
    return nothing
end

# Only the eight-lane tape uses the unrolled row norm kernel.
_batch_had_from_tape!(slots, ids, tape::Vector{ComplexVec{N}}, rp, si, m, n, init) where {N} =
    _batch_had_from_tape_lanes!(slots, ids, tape, rp, si, m, n, init)

@noinline function _batch_had_all!(
        slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        W::BatchWorkspace, ::BatchWorkspace, m::Int, is_init::Bool
    )
    n = W.n
    n >= 5 || return nothing
    m_eq = W.m
    # On Newton iterations, each slot keeps the Jacobian norms from its most recent
    # factorization; on init, all lanes were factored into U8 so _batch_had_from_U8!
    # populates `had_curr` after `_batch_det_init!`.
    _slot_factors(W) && !is_init && return nothing
    tape = W.jac_tape
    if W.direct_jac && !isempty(W.jac_row_ptr) && tape !== nothing
        _batch_had_from_tape!(slots, batch_ids, tape, W.jac_row_ptr, W.jac_slot_idx, m, m_eq, is_init)
    else
        _batch_had_from_U8!(slots, batch_ids, W.U8, m, m_eq, n, is_init)
    end
    return nothing
end

# Use the packed point and parameters at the last Newton linearization.
# The two Taylor scratch vectors are free until the next Taylor calculation.
@noinline function _packed_probe!(A::BatchWorkspace, m)
    n = _width(A)
    shifted = reinterpret(reshape, Float64, A.dy1)
    raw = reinterpret(reshape, Float64, A.x8)
    @inbounds for lane in 1:n
        slot = A.slots[A.batch_ids[lane <= m ? lane : 1]]
        scale = _probe_scale(slot.st, slot.w)
        for i in eachindex(slot.w)
            d = A.scale_d === nothing ? 1.0 : A.scale_d[i]
            v = d * scale[i] * _probe_dir(i)
            shifted[lane, i] = raw[lane, i] + real(v)
            shifted[lane + n, i] = raw[lane + n, i] + imag(v)
        end
    end
    batch_eval_probe!(A, A.dy2, A.dy1)
    if A.scale_c !== nothing
        @inbounds for i in eachindex(A.dy2)
            A.dy2[i] = A.scale_c[i] * A.dy2[i]
        end
    end
    if A.lu8.tag == BLU_QR
        # A probe for one lane solves all right-hand sides. Later
        # lanes still need their Newton residual for the consistency check.
        res = (A.lu8.qr::BatchQR{_width(A)}).orth_res
        saved = ntuple(i -> @inbounds(res[i]), Val(_width(A)))
        batch_ldiv!(A.dy1, A.lu8, A.dy2)
        @inbounds for i in 1:_width(A)
            res[i] = saved[i]
        end
    elseif !_slot_factors(A)
        batch_ldiv!(A.dy1, A.lu8, A.dy2)
    end
    return nothing
end

# Zero-alloc single-lane scalar probe for sparse mid-path triggered W checks
# (~2.5x faster than evaluating and discarding 7/8 lanes in `_packed_probe!`).
@noinline function _scalar_lane_probe!(
        W::BatchWorkspace, slot::BatchSlot,
        lane::Int, arm_only::Bool
    )::Bool
    n = W.n
    x_tmp = W.probe_x
    p_tmp = W.probe_p
    raw_x = reinterpret(reshape, Float64, W.x8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    arm_only && _fixed_probe(slot.st) === nothing && _freeze_probe!(slot.st, slot.w)
    scale = _probe_scale(slot.st, slot.w)
    d_sc = W.scale_d
    li = _width(W) + lane
    @inbounds for i in 1:n
        di = d_sc === nothing ? 1.0 : d_sc[i]
        v = di * scale[i] * _probe_dir(i)
        x_tmp[i] = ComplexF64(raw_x[lane, i] + real(v), raw_x[li, i] + imag(v))
    end
    tape = W.jac_tape
    if W.p_in_jac && tape !== nothing
        raw_t = reinterpret(reshape, Float64, tape)
        p0 = W.jac_p_offset
        @inbounds for j in 1:W.np
            p_tmp[j] = ComplexF64(raw_t[lane, p0 + j], raw_t[li, p0 + j])
        end
    else
        raw_p = reinterpret(reshape, Float64, W.p8)
        @inbounds for j in 1:W.np
            p_tmp[j] = ComplexF64(raw_p[lane, j], raw_p[li, j])
        end
    end
    F_sys = W.F_sys
    if F_sys !== nothing
        ModelKit.evaluate!(slot.u, F_sys, x_tmp, p_tmp)
    else
        ModelKit.evaluate!(slot.u, W.F_int, x_tmp, p_tmp)
    end
    c_sc = W.scale_c
    if c_sc !== nothing
        @inbounds for i in 1:W.m
            slot.u[i] *= c_sc[i]
        end
    end
    extract_lane!(slot.lu, W.lu8, lane)
    LinearAlgebra.ldiv!(slot.ẋ, slot.lu, slot.u)
    slot.st.solves += 1
    @inbounds for i in 1:n
        slot.ẋ[i] -= ComplexF64(raw_dx[lane, i], raw_dx[li, i])
    end
    return arm_only ? _probe_arm_store!(slot.st, slot.w, slot.ẋ) :
        _probe_test!(slot.st, slot.w, false, slot.ẋ)
end

function _probe_lane!(slot, A, lane, is_init, arm_only::Bool = false)
    n = _width(A)
    d = reinterpret(reshape, Float64, A.Δx8)
    z = slot.ẋ
    if _slot_factors(A)
        # A slot can move between lanes. Solve with its own last full LU.
        solved = _decoupled_solve_lane!(slot, reinterpret(reshape, Float64, A.dy2), lane, A.m)
        @inbounds for i in eachindex(z)
            z[i] = solved[i] - ComplexF64(d[lane, i], d[lane + n, i])
        end
    else
        u = reinterpret(reshape, Float64, A.dy1)
        slot.st.solves += 1
        @inbounds for i in eachindex(z)
            z[i] = ComplexF64(u[lane, i] - d[lane, i], u[lane + n, i] - d[lane + n, i])
        end
    end
    return arm_only ? _probe_arm_store!(slot.st, slot.w, z) :
        _probe_test!(slot.st, slot.w, is_init, z)
end

@noinline function _restore_scalar_tracker!(
        T_sc::Tracker, slot::BatchSlot,
        H::AbstractHomotopy, ca::Float64, cb::Float64; rung::Int = F64
    )
    set_active_path!(H, slot.path_idx)
    set_segment!(T_sc.seg, H, ca, cb)
    T_sc.rung[] = rung
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    copyto!(T_sc.tx.data, slot.tx)
    T_sc.τ[] = slot.τ
    copyto!(T_sc.Δx, slot.Δx)
    return T_sc
end

@noinline function _resume_drive!(
        T_sc::Tracker, st::TrackState, limit::Int, pause::Bool,
        blowup_σ::Union{Nothing, Vector{Float64}} = nothing, blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps
    )
    return drive_line(T_sc, st, limit, pause, blowup_σ, blowup_thresh, dd_limit)
end

@inline function _release_batch_slot!(W::BatchWorkspace, sid::Int)
    push!(W.free_slots, sid)
    W.active -= 1
    return W.slots[sid].path_idx
end

Base.@nospecializeinfer @noinline function _retire_result!(W::BatchWorkspace, @nospecialize(sink), sid::Int, @nospecialize(res))
    k = _release_batch_slot!(W, sid)
    _emit_done!(sink, k, res)
    nothing
end

# Ordinary solves keep their results. A sink with a shorter lifetime can
# supply its own endpoint storage, indexed by path (slots are recycled).
_endpoint_copy!(sink, k, x) = copy(x)

@noinline function _batch_path_result(
        st::TrackState, status::Symbol, x::Vector{ComplexF64},
        accuracy::Float64, s::Vector{Float64}, opts::TrackerOptions, τ::Float64
    )
    t_end = 1.0 - st.r
    stalled_now = status === :max_steps && _budget_stalled(st, opts, τ, t_end, F64, 0)
    reason = _classify_exit_reason(status, x, s, stalled_now)
    chk_t, chk_x = _pick_checkpoint(st, status, t_end)
    return TrackerResult(
        status, x, t_end, accuracy, st.accepted, st.rejected, st.factorizations,
        st.solves, nothing, reason, st.accepted + st.rejected, chk_t, chk_x, st.r
    )
end

Base.@nospecializeinfer function _emit_endpoint!(
        @nospecialize(sink), k::Int, st::TrackState, status::Symbol, accuracy::Float64,
        @nospecialize(s::Union{Nothing, Vector{Float64}} = nothing),
        @nospecialize(opts::Union{Nothing, TrackerOptions} = nothing),
        τ::Float64 = NO_POLE
    )
    x = _endpoint_copy!(sink, k, st.x)
    res = if status === :success || s === nothing || opts === nothing
        TrackerResult(
            status, x, 1.0, accuracy, st.accepted, st.rejected, st.factorizations,
            st.solves, nothing, _default_exit_reason(status), st.accepted + st.rejected, NaN, nothing
        )
    else
        _batch_path_result(st, status, x, accuracy, s::Vector{Float64}, opts::TrackerOptions, τ)
    end
    _emit_done!(sink, k, res)
end

# Only pass the two chord bounds through the dynamic tracker dispatch.
Base.@nospecializeinfer @noinline function _retire_at_end!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        ca::Float64, cb::Float64, sid::Int, w::Int
    )
    slot = W.slots[sid]
    st = slot.st
    if T_sc.options.final_newton == 0
        status = all(isfinite, st.x) ? :success : :terminated_nonfinite
        accuracy = slot.last_nrm
        τ = slot.τ
        k = _release_batch_slot!(W, sid)
        if status === :success
            _emit_endpoint!(sink, k, st, status, accuracy)
        else
            _emit_endpoint!(sink, k, st, status, accuracy, T_sc.s, T_sc.options, τ)
        end
        return nothing
    end
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, ca, cb)
    T_sc.rung[] = F64
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    # Reuse the just-factored batch LU at `r' == 0.0` (unscaled square systems) so
    # `refine_endpoint!` starts with a cheap F-only chord solve instead of a full scalar
    # F+J evaluation and re-factorization, and hands the same LU to `certify_endpoint!`.
    pre_lu = T_sc.LU
    has_pre_lu = false
    init_acc = slot.last_nrm
    if W.m == W.n && W.scale_d === nothing && W.scale_c === nothing &&
            T_sc.LU isa SolverLU && isfinite(init_acc) && init_acc <= 1.0e-4
        if _slot_factors(W)
            if LinearAlgebra.issuccess(slot.lu) && LA.compatible_solver_lu(slot.lu, T_sc.LU)
                pre_lu = slot.lu
                has_pre_lu = true
            end
        elseif try_extract_lane!(T_sc.LU, W.lu8, w) && LinearAlgebra.issuccess(T_sc.LU)
            pre_lu = T_sc.LU
            has_pre_lu = true
        end
    end
    fac_before = st.factorizations
    status, accuracy = refine_endpoint!(
        T_sc, st.x, st; pre_lu, has_pre_lu, init_accuracy = init_acc
    )
    # If `pre_lu` was `slot.lu` and no fresh scalar factorization ran, let `EndgameFinishSink`
    # reuse `slot.lu` synchronously during `_emit_endpoint!` before `slot` returns to the pool.
    reused_slot_lu = has_pre_lu && pre_lu !== T_sc.LU && st.factorizations == fac_before
    if reused_slot_lu && sink isa EndgameFinishSink
        sink.last_lu = pre_lu
    end
    τ = slot.τ
    k = _release_batch_slot!(W, sid)
    if status === :success
        _emit_endpoint!(sink, k, st, status, accuracy)
    else
        _emit_endpoint!(sink, k, st, status, accuracy, T_sc.s, T_sc.options, τ)
    end
    if sink isa EndgameFinishSink
        sink.last_lu = nothing
    end
    return nothing
end

Base.@nospecializeinfer @noinline function _retire_early!(
        W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, tag::Symbol
    )
    slot = W.slots[sid]
    st = slot.st
    if tag === :pause || tag === :resume || tag === :drain
        _restore_scalar_tracker!(T_sc, slot, T_sc.homotopy, cfg.ca, cfg.cb; rung = F64)
        checkpoint = copy_track_state(st)
        tag === :drain && _clear_trial_state!(checkpoint)
        T_sc.LU isa SolverLU && _det_sync_handoff_sign!(checkpoint, W.lu8, T_sc.LU)
        res = tag === :pause ? checkpoint :
            _resume_drive!(
                T_sc, checkpoint, cfg.limit, cfg.pause,
                cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit
            )
    else
        copyto!(T_sc.Δx, slot.Δx)
        res = _batch_path_result(
            st, tag, copy(st.x), weighted_norm(slot.Δx, slot.w),
            cfg.s, cfg.opts, slot.τ
        )
    end
    _retire_result!(W, sink, sid, res)
end

# A checked square start must pass the same correction test as track. Hand a
# large or singular correction to the scalar tracker for its precision retry.
struct _CheckedBatchSink <: AbstractBatchSink
    results::Vector{TrackerResult}
end
function _emit_done!(sink::_CheckedBatchSink, k::Int, r::TrackerResult)
    sink.results[k] = r
    return nothing
end

# Worker-private batch sink that recycles per-slot endpoint buffers across chunks.
struct BufferedBatchSink <: AbstractBatchSink
    results::Vector{TrackerResult}
    endpoints::Vector{Vector{ComplexF64}}
end
BufferedBatchSink(results) =
    BufferedBatchSink(results, Vector{Vector{ComplexF64}}(undef, length(results)))
function _endpoint_copy!(sink::BufferedBatchSink, k, x)
    buffers = sink.endpoints
    if !isassigned(buffers, k)
        buffers[k] = similar(x)
    end
    return copyto!(resize!(buffers[k], length(x)), x)
end
function _emit_done!(sink::BufferedBatchSink, k::Int, r::TrackerResult)
    sink.results[k] = r
    return nothing
end

Base.@nospecializeinfer @noinline function _handoff_init_failed!(
        W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int
    )
    slot = W.slots[sid]
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, cfg.ca, cfg.cb)
    res = track_line(
        T_sc, slot.st.x, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh,
        cfg.dd_limit; check_start = sink isa _CheckedBatchSink
    )
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_tau_collapse!(
        W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int
    )
    slot = W.slots[sid]
    st = slot.st
    _restore_scalar_tracker!(T_sc, slot, T_sc.homotopy, cfg.ca, cfg.cb; rung = F64)
    copyto!(T_sc.x̂, slot.x̂)
    r = slot.r′
    scale, edge = _tau_scales(st, r, 1.0 - r)
    _refresh_tau_cold!(T_sc, st, PathTime(r), r, scale, edge, cfg.max_level)
    T_sc.rung[] == F64 && return false
    # The probe promoted this step. Finish it at the new precision, then
    # transfer ownership of the accepted point to the scalar tracker.
    copyto!(st.x, T_sc.x̂)
    st.r = r
    update_weights!(T_sc, st.x)
    _commit_history!(st, slot.h, cfg.regular)
    reanchor_probe!(T_sc, st, cfg.regular)
    _use_det(cfg.regular) && _det_reanchor!(st, dd_buffer(T_sc).LU, 1)
    _advance_step!(
        st, 1.0 - r, cfg.opts, T_sc.τ[], slot.conv_iters, slot.last_nrm,
        slot.conv_Θ, T_sc.rung[], slot.h, cfg.regular, cfg.opts.mode !== :main, 0.0
    )
    res = _resume_drive!(
        T_sc, copy_track_state(st), cfg.limit, cfg.pause,
        cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit
    )
    _retire_result!(W, sink, sid, res)
    true
end

Base.@nospecializeinfer function _enqueue_or_retire!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        cfg::BatchCfg, sid::Int
    )
    slot = W.slots[sid]
    st = slot.st
    opts = cfg.opts
    if cfg.blowup_σ !== nothing && st.r > 0.0 &&
            _batch_hit_diverging_blowup(slot, st.x, st.r, cfg.blowup_σ, cfg.blowup_thresh)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :pause)
        return
    end
    # A batch lane is still on Float64. Each attempt costs one unit. Match
    # drive_line's exception for a paused endgame close to the target.
    steps = st.accepted + st.rejected
    if _work_limit(st, steps, opts, cfg.limit, cfg.dd_limit)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, cfg.pause ? :pause : :max_steps)
        return
    end
    Δs, q, has_q, τ_fwd, promote = _step_plan(
        slot.tx, slot.w, st, slot.τ, opts,
        cfg.regular, cfg.cb == 0, F64
    )
    slot.τ_fwd = τ_fwd
    if promote || _need_start_clock(Δs, st, cfg.ca, T_sc.homotopy)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :resume)
        return
    end
    if _step_too_small(Δs, st, opts)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :step_size_too_small)
        return
    end
    r′ = max(0.0, st.r - Δs)
    h = st.r - r′
    slot.r′ = r′
    slot.h = h
    slot.iters = 0
    slot.prev_nrm = Inf
    slot.last_nrm = NaN
    slot.last_Θ = NaN
    if cfg.regular.shared_predictor
        _regular_predict!(slot.x̂, slot.tx, h, q, has_q)
    else
        _batch_predict!(slot, opts, h)
    end
    push!(W.q_iter1, sid)
    return nothing
end

Base.@nospecializeinfer function _handle_rejected!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        cfg::BatchCfg, sid::Int, nrm::Float64, Θ::Float64
    )
    slot = W.slots[sid]
    st = slot.st
    opts = cfg.opts
    noise, stalled = _stall_test(st, opts, nrm, Θ)
    if stalled && (opts.residual === :adaptive || cfg.max_level > 0)
        # Re-evaluate the stalled step with the scalar factors. This preserves
        # the same condition estimate, precision choice and retry limits.
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :drain)
    elseif _reject_step!(st, opts, slot.h, slot.τ, true, noise && cfg.max_level == 0) === :retry
        _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    else
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :accuracy_limit)
    end
    return nothing
end

# Run the Taylor passes (k=1,2,3) + 3× `batch_ldiv!` directly on `W.lu8`.
function _run_immediate_taylor!(
        W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool, is_init::Bool, x8_valid::Bool = false
    )
    n = W.n
    H = W.homotopy
    lu8 = W.lu8
    u8, Δx8 = W.u8, W.Δx8
    tx1_d, tx2_d, tx3_d = W.tx1.data, W.tx2.data, W.tx3.data
    raw_tx1 = reinterpret(reshape, Float64, tx1_d)
    raw_tx2 = reinterpret(reshape, Float64, tx2_d)
    raw_tx3 = reinterpret(reshape, Float64, tx3_d)
    raw_dx = reinterpret(reshape, Float64, Δx8)
    slots = W.slots
    batch_ids = W.batch_ids
    lanes = W.conv_lanes
    first_slot = slots[batch_ids[lanes[1]]]
    incremental_rows = _prepare_batch_taylor!(W, ca, cb, is_chord, is_init, first_slot)

    # Lanes are sorted. Pad only missing lanes with the first valid point.
    # When all lanes converged cleanly from `W.x8 - W.Δx8` (no partial chord, no column scale),
    # compute `tx1[1, :]` directly in SIMD without a scalar→SIMD transpose.
    d = W.scale_d
    if x8_valid && length(lanes) == _width(W) && d === nothing && !is_init
        x8 = W.x8
        @inbounds for i in 1:n
            v = x8[i] - Δx8[i]
            tx1_d[1, i] = v
            if !incremental_rows
                tx2_d[1, i] = v
                tx3_d[1, i] = v
            end
        end
    else
        next = 1
        @inbounds for w in 1:_width(W)
            active = next <= length(lanes) && lanes[next] == w
            slot = active ? slots[batch_ids[w]] : first_slot
            next += active
            src0 = is_init ? slot.st.x : slot.x̂
            wi = _width(W) + w
            for i in 1:n
                z = src0[i]
                di = d === nothing ? 1.0 : d[i]
                zr, zi = di * real(z), di * imag(z)
                raw_tx1[w, 1, i] = zr; raw_tx1[wi, 1, i] = zi
                if !incremental_rows
                    raw_tx2[w, 1, i] = zr; raw_tx2[wi, 1, i] = zi
                    raw_tx3[w, 1, i] = zr; raw_tx3[wi, 1, i] = zi
                end
            end
        end
    end

    dy1, dy2 = W.dy1, W.dy2
    # k = 1
    batch_taylor!(W, H, Val(1), W.tx1, false)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i in 1:n
        v = -Δx8[i]
        dy1[i] = v
        vs = d === nothing ? v : d[i] * v
        tx2_d[2, i] = vs
        incremental_rows || (tx3_d[2, i] = vs)
    end
    # k = 2
    batch_taylor!(W, H, Val(2), W.tx2, true)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i in 1:n
        v = -Δx8[i]
        dy2[i] = v
        tx3_d[3, i] = d === nothing ? v : d[i] * v
    end
    # k = 3
    batch_taylor!(W, H, Val(3), W.tx3, true)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)

    raw_dy1 = reinterpret(reshape, Float64, dy1)
    raw_dy2 = reinterpret(reshape, Float64, dy2)
    ok_mask = 0
    @inbounds for (idx, w) in enumerate(lanes)
        slot = slots[batch_ids[w]]
        slot.st.solves += 3
        wi = _width(W) + w
        fin = true
        for i in 1:n
            if !(
                    isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                        isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                        isfinite(raw_dx[w, i])  && isfinite(raw_dx[wi, i])
                )
                fin = false
                break
            end
        end
        if fin
            src0 = is_init ? slot.st.x : slot.x̂
            tx = slot.tx
            for i in 1:n
                tx[1, i] = src0[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = ComplexF64(-raw_dx[w, i], -raw_dx[wi, i])
            end
            ok_mask |= 1 << (idx - 1)
        end
    end
    return ok_mask
end

@inline function _decoupled_solve_lane!(slot::BatchSlot, raw_u, w::Int, m_eq::Int)
    wi = size(raw_u, 1) ÷ 2 + w
    su, sx = slot.u, slot.ẋ
    # A queued dense lane already has split real and imaginary values.
    # Load them straight into the scalar solve workspace.
    F = slot.lu.split
    if F !== nothing && !F.use_lapack
        @inbounds for i in 1:m_eq
            F.xre[i] = raw_u[w, i]
            F.xim[i] = raw_u[wi, i]
        end
        LA.ldiv_split_in_place!(F)
        @inbounds for i in 1:m_eq
            sx[i] = ComplexF64(F.xre[i], F.xim[i])
        end
    else
        @inbounds for i in 1:m_eq
            su[i] = ComplexF64(raw_u[w, i], raw_u[wi, i])
        end
        LinearAlgebra.ldiv!(sx, slot.lu, su)
    end
    slot.st.solves += 1
    return sx
end

@inline function _decoupled_taylor_step!(
        W::BatchWorkspace, ::Val{K}, tx_k,
        raw_dy, raw_dst, raw_dst2, m::Int, copy_dst2::Bool
    ) where {K}
    batch_taylor!(W, W.homotopy, Val(K), tx_k, K > 1)
    _scale_u!(W)
    raw_u = reinterpret(reshape, Float64, W.u8)
    slots, batch_ids, d = W.slots, W.batch_ids, W.scale_d
    m_eq, n = W.m, W.n
    row = K + 1
    @inbounds for w in 1:m
        sx = _decoupled_solve_lane!(slots[batch_ids[w]], raw_u, w, m_eq)
        wi = _width(W) + w
        for i in 1:n
            v = -sx[i]
            vr, vi = real(v), imag(v)
            raw_dy[w, i] = vr; raw_dy[wi, i] = vi
            di = d === nothing ? 1.0 : d[i]
            vsr, vsi = di * vr, di * vi
            raw_dst[w, row, i] = vsr; raw_dst[wi, row, i] = vsi
            if copy_dst2
                raw_dst2[w, row, i] = vsr; raw_dst2[wi, row, i] = vsi
            end
        end
    end
    @inbounds for w in (m + 1):_width(W)
        wi = _width(W) + w
        for i in 1:n
            raw_dst[w, row, i] = raw_dst[1, row, i]
            raw_dst[wi, row, i] = raw_dst[_width(W) + 1, row, i]
            if copy_dst2
                raw_dst2[w, row, i] = raw_dst2[1, row, i]
                raw_dst2[wi, row, i] = raw_dst2[_width(W) + 1, row, i]
            end
        end
    end
    return nothing
end

# Run decoupled Taylor passes with scalar solves on each slot.
function _run_decoupled_taylor!(
        W::BatchWorkspace,
        m::Int, ca::Float64, cb::Float64, is_chord::Bool
    )
    m_eq, n = W.m, W.n
    H = W.homotopy
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_tx1 = reinterpret(reshape, Float64, W.tx1.data)
    raw_tx2 = reinterpret(reshape, Float64, W.tx2.data)
    raw_tx3 = reinterpret(reshape, Float64, W.tx3.data)
    raw_dy1 = reinterpret(reshape, Float64, W.dy1)
    raw_dy2 = reinterpret(reshape, Float64, W.dy2)
    slots, batch_ids, r_buf, d = W.slots, W.batch_ids, W.r_buf, W.scale_d
    incremental_rows = _incremental_batch_rows(W)

    @inbounds for w in 1:_width(W)
        r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    pack_batch_homotopy!(W, H, ca, cb, is_chord, true)

    @inbounds for w in 1:_width(W)
        src = slots[batch_ids[w ≤ m ? w : 1]].x̂
        wi = _width(W) + w
        for i in 1:n
            z = src[i]
            di = d === nothing ? 1.0 : d[i]
            zr, zi = di * real(z), di * imag(z)
            raw_tx1[w, 1, i] = zr; raw_tx1[wi, 1, i] = zi
            if !incremental_rows
                raw_tx2[w, 1, i] = zr; raw_tx2[wi, 1, i] = zi
                raw_tx3[w, 1, i] = zr; raw_tx3[wi, 1, i] = zi
            end
        end
    end

    _decoupled_taylor_step!(W, Val(1), W.tx1, raw_dy1, raw_tx2, raw_tx3, m, !incremental_rows)
    _decoupled_taylor_step!(W, Val(2), W.tx2, raw_dy2, raw_tx3, raw_tx3, m, false)

    batch_taylor!(W, H, Val(3), W.tx3, true)
    _scale_u!(W)
    ok_mask = 0
    @inbounds for w in 1:m
        slot = slots[batch_ids[w]]
        sx = _decoupled_solve_lane!(slot, raw_u, w, m_eq)
        wi = _width(W) + w
        fin = true
        for i in 1:n
            if !(
                    isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                        isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                        isfinite(sx[i])
                )
                fin = false
                break
            end
        end
        if fin
            tx = slot.tx
            x̂ = slot.x̂
            for i in 1:n
                tx[1, i] = x̂[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = -sx[i]
            end
            ok_mask |= 1 << (w - 1)
        end
    end
    return ok_mask
end

Base.@nospecializeinfer @inline function _batch_accept_and_advance!(
        W::BatchWorkspace, T_sc::Tracker,
        @nospecialize(sink), cfg::BatchCfg, sid::Int, qr_F = nothing, qr_w::Int = 1
    )
    opts = cfg.opts
    slot = W.slots[sid]
    st = slot.st
    τ_prev = slot.τ
    slot.τ = opts.trust_region ? pole_distance(slot.tx, slot.w) : NO_POLE
    t = 1.0 - slot.r′
    scale, edge = _tau_scales(st, slot.r′, t)
    if opts.trust_region && _needs_tau_refresh(F64, cfg.max_level, slot.τ, τ_prev, scale, edge)
        Base.inferencebarrier(_handoff_tau_collapse!)(W, T_sc, sink, cfg, sid)::Bool && return
    end
    copyto!(st.x, slot.x̂)
    st.r = slot.r′
    _batch_update_weights!(slot, opts, cfg.s)
    _commit_history!(st, slot.h, cfg.regular)
    _use_det(cfg.regular) && _qr_maybe_reanchor!(st, qr_F, qr_w)
    _advance_step!(
        st, t, opts, slot.τ, slot.conv_iters, slot.last_nrm,
        slot.conv_Θ, F64, slot.h, cfg.regular, opts.mode !== :main, 0.0
    )
    _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    return nothing
end

# Read one lane directly into the scalar factorization. The block solver
# reads its blocks directly and can still access the full matrix on fallback.
struct _JacobianLane{T} <: AbstractMatrix{ComplexF64}
    data::T
    lane::Int
end
Base.size(A::_JacobianLane) = (size(A.data, 2), size(A.data, 3))
Base.@propagate_inbounds function Base.getindex(A::_JacobianLane, i::Int, j::Int)
    return ComplexF64(A.data[A.lane, i, j], A.data[A.lane + size(A.data, 1) ÷ 2, i, j])
end

@inline _slot_factors(W::BatchWorkspace) = W.lu8.tag == BLU_SLOT

# The first Newton iteration always refreshes a slot's factors. A second
# iteration may reuse them even if the scheduler moved the slot to another lane.
@noinline function _slot_newton!(W::BatchWorkspace, opts::TrackerOptions, m::Int, init::Bool)
    W.direct_jac = false
    slots, ids, ok = W.slots, W.batch_ids, W.lu8.nonsingular
    chord = 0
    reused = UInt8(0)
    reg = _active_rules(W.homotopy, opts)
    save_rows = !init && W.n >= 5 && _use_det(reg) && (reg.det_slope || reg.triggered_probe)
    if !init
        @inbounds for w in 1:m
            slot = slots[ids[w]]
            if _try_chord(opts, W.n, slot.iters, slot.prev_nrm, reg, slot.st)
                chord |= 1 << (w - 1)
            end
        end
    end

    # Mixed batches need the Jacobian anyway. If all lanes can reuse LU,
    # delay Jacobian evaluation until a correction fails the contraction test.
    have_jac = chord != (1 << m) - 1
    if have_jac
        batch_eval_and_jac!(W, W.homotopy)
        _scale_u_and_U!(W)
    else
        ModelKit.evaluate!(W.u8, W.F_sys::ModelKit.InterpretedSystem, W.x8, W.p8)
        _scale_u!(W)
    end
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    @inbounds for w in 1:m
        slot = slots[ids[w]]
        reuse = !iszero(chord & (1 << (w - 1)))
        if reuse
            dx = _decoupled_solve_lane!(slot, raw_u, w, W.m)
            reuse = _accept_chord(opts, weighted_norm(dx, slot.w), slot.prev_nrm)
        end
        if !reuse
            if !have_jac
                batch_eval_and_jac!(W, W.homotopy)
                _scale_u_and_U!(W)
                have_jac = true
            end
            J = _JacobianLane(raw_U, w)
            if save_rows
                dst = _had_lane_dst!(slots, ids, w, W.m, init)
                _had_set_ok!(slots, ids, w, _had_fill_from_matrix!(dst, J, W.m, W.n), init)
            end
            factorize!(slot.lu, J)
            slot.st.factorizations += 1
            ok[w] = LinearAlgebra.issuccess(slot.lu)
            ok[w] || continue
            _decoupled_solve_lane!(slot, raw_u, w, W.m)
        else
            ok[w] = true
            reused |= UInt8(1) << (w - 1)
        end
        for i in 1:W.n
            raw_dx[w, i], raw_dx[w + _width(W), i] = reim(slot.ẋ[i])
        end
    end
    return reused
end

Base.@nospecializeinfer function _fire_init!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        cfg::BatchCfg, m::Int
    )
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = W.lu8
    n = W.n

    @inbounds for w in 1:m
        batch_ids[w] = pop!(W.q_init)
    end
    fill!(W.r_buf, 1.0)
    _pack_batch_x!(W, m, false)
    pack_batch_homotopy!(W, W.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
    if _slot_factors(W)
        _slot_newton!(W, opts, m, true)
    else
        _evaluate_factor!(W, opts, false)
        batch_ldiv!(W.Δx8, lu8, W.u8)
    end

    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    empty!(conv_lanes)
    if _use_det(cfg.regular)
        _batch_det_init!(slots, batch_ids, lu8, m)
        n >= 5 && (cfg.regular.det_slope || cfg.regular.triggered_probe) &&
            _batch_had_all!(slots, batch_ids, W, W, m, true)
    end
    @inbounds for w in 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        _slot_factors(W) || (slot.st.factorizations += 1)
        ok = lu8.nonsingular[w]
        if ok
            _slot_factors(W) || (slot.st.solves += 1)
            wi = _width(W) + w
            for i in 1:n
                dr, di = raw_dx[w, i], raw_dx[wi, i]
                if !(isfinite(dr) && isfinite(di))
                    ok = false
                    break
                end
            end
        end
        if ok && sink isa _CheckedBatchSink
            for i in 1:n
                slot.Δx[i] = ComplexF64(raw_dx[w, i], raw_dx[w + _width(W), i])
            end
            ok = _valid_start_correction(slot.st.x, slot.Δx)
        end
        if ok
            push!(conv_lanes, w)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = TrackerResult(
                :terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves
            )
            _retire_result!(W, sink, sid, res)
        end
    end
    isempty(conv_lanes) && return
    if _use_probe(cfg.regular)
        for w in conv_lanes
            slot = slots[batch_ids[w]]
            _batch_update_weights!(slot, opts, cfg.s)
            cfg.regular.triggered_probe && _freeze_probe!(slot.st, slot.w)
        end
        _packed_probe!(W, m)
        for w in conv_lanes
            _probe_lane!(slots[batch_ids[w]], W, w, true)
        end
    end
    ok_mask = if _slot_factors(W)
        # Compact successful lanes before Taylor evaluation. A failed
        # initialization must never supply a factor to a predictor solve.
        for (idx, w) in enumerate(conv_lanes)
            batch_ids[idx] = batch_ids[w]
            conv_lanes[idx] = idx
            slot = slots[batch_ids[idx]]
            copyto!(slot.x̂, slot.st.x)
            slot.r′ = 1.0
        end
        _run_decoupled_taylor!(W, length(conv_lanes), cfg.ca, cfg.cb, cfg.is_chord)
    else
        _run_immediate_taylor!(W, cfg.ca, cfg.cb, cfg.is_chord, true)
    end
    for (idx, w) in enumerate(conv_lanes)
        sid = batch_ids[w]
        slot = slots[sid]
        if (ok_mask & (1 << (idx - 1))) != 0
            _use_probe(cfg.regular) || _batch_update_weights!(slot, opts, cfg.s)
            slot.τ = opts.trust_region ? pole_distance(slot.tx, slot.w) : NO_POLE
            _initial_checkpoint!(slot.st, opts, slot.τ, 1.0 - slot.st.r)
            _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = TrackerResult(
                :terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves
            )
            _retire_result!(W, sink, sid, res)
        end
    end
    return nothing
end

@inline function _batch_overdet_consistent(
        W::BatchWorkspace, w::Int,
        wt::Vector{Float64}, nrm::Float64, tol::Float64
    )
    W.m == W.n && return true
    lu8 = W.lu8
    lu8.tag == BLU_QR || return true
    ores = (lu8.qr::BatchQR{_width(W)}).orth_res[w]
    ores == 0.0 && return true
    min_w = Inf
    @inbounds for j in 1:W.n
        wj = wt[j]
        wj < min_w && (min_w = wj)
    end
    ores ≤ 1.0e-12 * min_w && return true
    raw_u = reinterpret(reshape, Float64, W.u8)
    wi = _width(W) + w
    r_eq = 0.0
    F_sys = W.F_sys
    if W.direct_jac && !isempty(W.jac_row_ptr) && F_sys !== nothing
        tape = ModelKit.tapes(F_sys.cache, typeof(W.x8)).jac.tape
        raw_t = reinterpret(reshape, Float64, tape)
        rp, ci, si = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
        @inbounds for i in 1:W.m
            ai = hypot(raw_u[w, i], raw_u[wi, i])
            ai == 0.0 && continue
            s = 0.0
            for p in Int(rp[i]):(Int(rp[i + 1]) - 1)
                k = Int(si[p])
                s += hypot(raw_t[w, k], raw_t[wi, k]) * wt[Int(ci[p])]
            end
            if s > 0.0
                ri = ai / s
                ri > r_eq && (r_eq = ri)
            else
                return false
            end
        end
    else
        raw_U = reinterpret(reshape, Float64, W.U8)
        @inbounds for i in 1:W.m
            ai = hypot(raw_u[w, i], raw_u[wi, i])
            ai == 0.0 && continue
            s = 0.0
            for j in 1:W.n
                s += hypot(raw_U[w, i, j], raw_U[wi, i, j]) * wt[j]
            end
            if s > 0.0
                ri = ai / s
                ri > r_eq && (r_eq = ri)
            else
                return false
            end
        end
    end
    return r_eq ≤ max(1.0e-4, 64.0 * max(nrm, tol))
end

@noinline function _weighted_norm_lane_safe(raw_dx, w::Int, width::Int, wt::Vector{Float64}, n::Int)
    wi = width + w
    m = 0.0
    @inbounds for i in 1:n
        v = hypot(raw_dx[w, i], raw_dx[wi, i]) / wt[i]
        m = max(m, v)
    end
    return m
end

@inline function _pack_chord_x!(A::BatchWorkspace, chord_mask::Int)
    W_w = _width(A)
    n = A.n
    d = A.scale_d
    if chord_mask == (1 << W_w) - 1 && d === nothing
        x8, dx8 = A.x8, A.Δx8
        @inbounds for i in 1:n
            x8[i] = x8[i] - dx8[i]
        end
        return nothing
    end
    raw_x = reinterpret(reshape, Float64, A.x8)
    slots, batch_ids = A.slots, A.batch_ids
    first_slot = slots[batch_ids[trailing_zeros(chord_mask) + 1]]
    if d === nothing
        @inbounds for w in 1:W_w
            src = ((chord_mask >> (w - 1)) & 1) != 0 ? slots[batch_ids[w]].x̂ : first_slot.x̂
            wi = W_w + w
            for i in 1:n
                zi = src[i]
                raw_x[w, i] = real(zi)
                raw_x[wi, i] = imag(zi)
            end
        end
    else
        @inbounds for w in 1:W_w
            src = ((chord_mask >> (w - 1)) & 1) != 0 ? slots[batch_ids[w]].x̂ : first_slot.x̂
            wi = W_w + w
            for i in 1:n
                di = d[i]
                zi = src[i]
                raw_x[w, i] = di * real(zi)
                raw_x[wi, i] = di * imag(zi)
            end
        end
    end
    return nothing
end

# Both Newton loops finish a converged lane here. Only lanes that still
# need Taylor coefficients remain in the returned mask.
Base.@nospecializeinfer @inline function _finish_newton_lane!(
        A::BatchWorkspace, W::BatchWorkspace,
        T_sc::Tracker, @nospecialize(sink), cfg::BatchCfg, sid, w, k, nrm, Θ
    )
    slot = W.slots[sid]
    opts = cfg.opts
    if opts.polish_cond < Inf
        needs_polish = A.direct_jac ?
            _batch_needs_polish_tape(A, w, slot.w, nrm, opts.polish_cond) :
            _batch_needs_polish(W.U8, W.u8, w, slot.w, nrm, opts.polish_cond)
        if needs_polish
            Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :drain)
            return 0
        end
    end
    if slot.r′ == 0.0
        st = slot.st
        copyto!(st.x, slot.x̂)
        st.r = 0.0
        st.accepted += 1
        slot.last_nrm = nrm
        _batch_update_weights!(slot, opts, cfg.s)
        _retire_at_end!(W, T_sc, sink, cfg.ca, cfg.cb, sid, w)
        return 0
    end
    slot.last_nrm = nrm
    slot.conv_iters = k
    slot.conv_Θ = Θ
    return 1 << (w - 1)
end

# Immediate in-place batch chord Newton reusing the hot LU factors in `A.lu8`
# and the already-packed parameters in `A.p8` (outlined so `_fire_newton!` stays lean).
Base.@nospecializeinfer @noinline function _fire_chord_loop!(
        A::BatchWorkspace, W::BatchWorkspace,
        T_sc::Tracker, @nospecialize(sink), cfg::BatchCfg, m::Int,
        chord_mask::Int, conv_mask::Int
    )::Tuple{Int, Bool}
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    lu8 = A.lu8
    n = W.n
    raw_dx = reinterpret(reshape, Float64, A.Δx8)
    ntol = opts.newton_tol
    max_k = opts.max_newton
    forcing = cfg.forcing
    W_w = _width(A)
    full_mask = (1 << W_w) - 1
    x8_valid = false
    first_chord = true
    while chord_mask != 0
        x8_valid = (chord_mask == full_mask)
        _pack_chord_x!(A, chord_mask)
        batch_eval_chord!(A, first_chord)
        first_chord = false
        batch_ldiv!(A.Δx8, lu8, A.u8)
        next_chord_mask = 0
        for w in 1:m
            ((chord_mask >> (w - 1)) & 1) == 0 && continue
            sid = batch_ids[w]
            slot = slots[sid]
            st = slot.st
            st.solves += 1
            wi = W_w + w
            wt, inv_w = slot.w, slot.inv_w
            nrm2 = 0.0
            fin = true
            @inbounds for i in 1:n
                dr, di = raw_dx[w, i], raw_dx[wi, i]
                if !(isfinite(dr) && isfinite(di))
                    fin = false
                    break
                end
                iw = inv_w[i]
                sr, si = dr * iw, di * iw
                nrm2 = max(nrm2, muladd(sr, sr, si * si))
            end
            nrm_c = if !fin
                NaN
            elseif 0x1p-996 <= nrm2 < 0x1p996
                sqrt(nrm2)
            else
                _weighted_norm_lane_safe(raw_dx, w, W_w, wt, n)
            end
            prev = slot.prev_nrm
            if _accept_chord(opts, nrm_c, prev)
                k = slot.iters + 1
                slot.iters = k
                x̂, Δx = slot.x̂, slot.Δx
                @inbounds for i in 1:n
                    dz = ComplexF64(raw_dx[w, i], raw_dx[wi, i])
                    Δx[i] = dz
                    x̂[i] -= dz
                end
                decision, Θ = _newton_decision(
                    opts, cfg.regular, forcing,
                    slot.r′ > 0, k, nrm_c, prev
                )
                Θ = _record_contraction!(st, nrm_c, Θ, opts)
                if decision === :accept
                    if _use_det(cfg.regular)
                        factor, danger = _det_trial_check(st, slot.h, n, slot.τ_fwd, cfg.regular, ntol)
                        if factor < 1
                            _regular_retry!(st, factor, slot.h)
                            _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
                            continue
                        elseif _probe_action(cfg.regular, st, danger) !== :skip
                            Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :drain)
                            continue
                        end
                    end
                    conv_mask |= _finish_newton_lane!(A, W, T_sc, sink, cfg, sid, w, k, nrm_c, Θ)
                elseif decision === :reject || k ≥ max_k
                    _handle_rejected!(W, T_sc, sink, cfg, sid, nrm_c, Θ)
                else
                    slot.prev_nrm = nrm_c
                    slot.last_nrm = nrm_c
                    slot.last_Θ = Θ
                    if _try_chord(opts, n, k, nrm_c, cfg.regular, st)
                        next_chord_mask |= 1 << (w - 1)
                    else
                        push!(W.q_iter2, sid)
                    end
                end
            else
                # Chord did not contract sufficiently: fall back to full Newton at same x̂, k.
                push!(W.q_iter2, sid)
            end
        end
        chord_mask = next_chord_mask
    end
    return conv_mask, x8_valid
end

# Values of all lanes without a Jacobian: on the parameter tape, or through the homotopy's own kernel.
has_packed_residual(W::BatchWorkspace) =
    (_is_param_homotopy(W.homotopy) && W.F_sys !== nothing) ||
    (!WASM_BUILD && W.vtable.eval_values != C_NULL)

Base.@nospecializeinfer function _fire_newton!(
        A::BatchWorkspace, W::BatchWorkspace,
        T_sc::Tracker, @nospecialize(sink), cfg::BatchCfg, m::Int, is_draining::Bool
    )
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = A.lu8
    n = W.n

    @inbounds for w in 1:_width(A)
        W.r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    # The slot backend handles chord corrections in _slot_newton!. For a
    # backend without a packed residual kernel the scalar driver takes over.
    packed_chord = W.m == n && !_slot_factors(A) && has_packed_residual(A)
    _pack_batch_x!(A, m, true)
    reused = UInt8(0)
    if _slot_factors(A)
        pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
        reused = _slot_newton!(A, opts, m, false)
    else
        _prepare_batch_jacobian!(A, cfg)
        _evaluate_factor!(A, opts, false)
        batch_ldiv!(A.Δx8, lu8, A.u8)
    end

    raw_dx = reinterpret(reshape, Float64, A.Δx8)
    empty!(conv_lanes)
    ntol = opts.newton_tol
    max_k = opts.max_newton
    probed = false
    scalar_probes = 0
    had_ready = false
    check_polish = opts.polish_cond < Inf
    forcing = cfg.forcing
    conv_mask = 0
    chord_mask = 0
    det_hard_mask = UInt8(0)
    det_early_mask = UInt8(0xff)
    if _use_det(cfg.regular)
        det_hard_mask, det_early_mask = _batch_det_newton!(slots, batch_ids, A, lu8, m, cfg.regular, reused)
    end

    for w in 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        st = slot.st
        _slot_factors(A) || (st.factorizations += 1)
        k = slot.iters + 1
        slot.iters = k

        if !lu8.nonsingular[w]
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
            continue
        end
        _slot_factors(A) || (st.solves += 1)

        wi = _width(A) + w
        x̂, Δx, wt, inv_w = slot.x̂, slot.Δx, slot.w, slot.inv_w
        nrm2 = 0.0
        fin = true
        @inbounds for i in 1:n
            dr, di = raw_dx[w, i], raw_dx[wi, i]
            if !(isfinite(dr) && isfinite(di))
                fin = false
                break
            end
            dz = ComplexF64(dr, di)
            Δx[i] = dz
            x̂[i] -= dz
            iw = inv_w[i]
            sr, si = dr * iw, di * iw
            nrm2 = max(nrm2, muladd(sr, sr, si * si))
        end
        if !fin
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
            continue
        end
        nrm = (0x1p-996 <= nrm2 < 0x1p996) ? sqrt(nrm2) : _weighted_norm_safe(Δx, wt)
        if !isfinite(nrm)
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, NaN)
            continue
        end
        det_hard = ((det_hard_mask >> (w - 1)) & UInt8(1)) != UInt8(0)
        det_early_ok = ((det_early_mask >> (w - 1)) & UInt8(1)) != UInt8(0)
        decision, Θ = _newton_decision(
            opts, cfg.regular, forcing, slot.r′ > 0,
            k, nrm, slot.prev_nrm, det_hard, det_early_ok
        )
        Θ = _record_contraction!(st, nrm, Θ, opts)
        conv = decision === :accept
        rejected = decision === :reject
        if conv && !_batch_overdet_consistent(W, w, wt, nrm, ntol)
            conv = false
            rejected = true
        end

        if conv && (_use_det(cfg.regular) || _use_probe(cfg.regular))
            factor = 1.0
            danger = false
            if _use_det(cfg.regular)
                if n >= 5 && !had_ready && (cfg.regular.det_slope || cfg.regular.triggered_probe)
                    _batch_had_all!(slots, batch_ids, A, W, m, false)
                    had_ready = true
                end
                factor, danger = _det_trial_check(st, slot.h, n, slot.τ_fwd, cfg.regular, ntol)
            end
            action = factor == 1 ? _probe_action(cfg.regular, st, danger) : :skip
            if action !== :skip
                arm = action === :arm
                use_sc_probe = !probed && st.accepted > 0 && scalar_probes < 2 &&
                    !_slot_factors(A) && A.F_sys !== nothing
                hit = if use_sc_probe
                    scalar_probes += 1
                    _scalar_lane_probe!(A, slot, w, arm)
                else
                    if !probed
                        _packed_probe!(A, m)
                        probed = true
                    end
                    _probe_lane!(slot, A, w, false, arm)
                end
                factor = _probe_factor!(cfg.regular, st, danger, hit)
            end
            if factor < 1
                _regular_retry!(st, factor, slot.h)
                _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
                continue
            end
        end

        if conv
            conv_mask |= _finish_newton_lane!(A, W, T_sc, sink, cfg, sid, w, k, nrm, Θ)
        elseif rejected || k ≥ max_k
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, Θ)
        else
            slot.prev_nrm = nrm
            slot.last_nrm = nrm
            slot.last_Θ = Θ
            if _try_chord(opts, n, k, nrm, cfg.regular, st)
                if _slot_factors(A) && !check_polish
                    push!(W.q_iter2, sid)
                elseif packed_chord
                    chord_mask |= 1 << (w - 1)
                else
                    Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :drain)
                end
            else
                push!(W.q_iter2, sid)
            end
        end
    end

    full_mask = (1 << _width(A)) - 1
    x8_valid = (conv_mask == full_mask)
    if chord_mask != 0
        if _use_det(cfg.regular) && n >= 5 && !had_ready && (cfg.regular.det_slope || cfg.regular.triggered_probe)
            _batch_had_all!(slots, batch_ids, A, W, m, false)
            had_ready = true
        end
        conv_mask, x8_valid = _fire_chord_loop!(A, W, T_sc, sink, cfg, m, chord_mask, conv_mask)
    end

    if conv_mask != 0
        for w in 1:m
            ((conv_mask >> (w - 1)) & 1) != 0 && push!(conv_lanes, w)
        end
    end
    isempty(conv_lanes) && return
    use_immediate = length(conv_lanes) ≥ W.immediate_thresh ||
        (is_draining && isempty(W.q_taylor) && length(conv_lanes) == m)
    if _slot_factors(A)
        for w in conv_lanes
            push!(W.q_taylor, batch_ids[w])
        end
    elseif use_immediate
        ok_mask = _run_immediate_taylor!(A, cfg.ca, cfg.cb, cfg.is_chord, false, x8_valid && conv_mask == full_mask)
        for (idx, w) in enumerate(conv_lanes)
            sid = batch_ids[w]
            slot = slots[sid]
            if (ok_mask & (1 << (idx - 1))) != 0
                _batch_accept_and_advance!(W, T_sc, sink, cfg, sid, lu8, w)
            else
                _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
            end
        end
    else
        for w in conv_lanes
            sid = batch_ids[w]
            extract_lane!(slots[sid].lu, lu8, w)
            push!(W.q_taylor, sid)
        end
    end
    return nothing
end

Base.@nospecializeinfer function _fire_taylor!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        cfg::BatchCfg, m::Int
    )
    slots = W.slots
    batch_ids = W.batch_ids
    @inbounds for w in 1:m
        batch_ids[w] = pop!(W.q_taylor)
    end
    ok_mask = _run_decoupled_taylor!(_batch_buffers(W, m, cfg.opts), m, cfg.ca, cfg.cb, cfg.is_chord)
    for w in 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        if (ok_mask & (1 << (w - 1))) != 0
            _batch_accept_and_advance!(W, T_sc, sink, cfg, sid, slot.lu, 1)
        else
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
        end
    end
    return nothing
end

# The type of the start vectors is dynamic here. The tracker passes without an allocation, its options do not.
load_start!(st::TrackState, x::AbstractVector, T_sc::Tracker) = reset_track_state!(st, x, T_sc.options)

# Core unified batch driver over a chunk of start vectors `starts[idx_range[p]]`.
Base.@nospecializeinfer function batch_track_chunk!(
        W::BatchWorkspace, T_sc::Tracker, @nospecialize(sink),
        @nospecialize(starts::AbstractVector), @nospecialize(idx_range::AbstractVector{Int}),
        from::Float64, to::Float64, limit::Int, pause::Bool,
        @nospecialize(blowup_σ::Union{Nothing, Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps
    )
    opts = T_sc.options
    s = T_sc.s
    forcing = T_sc.boundary_forcing
    opts.floor === :start_set && all(iszero, s) &&
        throw(ArgumentError("floor = :start_set needs set_scale!(tracker, starts)"))

    is_chord = !(from == 1.0 && to == 0.0)
    set_batch_chord!(W, W.homotopy, from, to, is_chord)
    # The unscaled parameter Jacobian has fixed sparsity. Clear unassigned entries once per chunk
    # only when `W.U8` may be written by the non-direct Jacobian path.
    if _is_param_homotopy(W.homotopy) && W.F_sys !== nothing && W.scale_c === nothing
        direct_only = !WASM_BUILD && opts.polish_cond == Inf && W.has_direct_param_tape &&
            (
            W.schur_input !== nothing || W.block_schur_input !== nothing ||
                W.tri_schur_input !== nothing || W.banded_input !== nothing ||
                W.lu8.tag == BLU_SPLIT || W.lu8.tag == BLU_QR || W.lu8.tag == BLU_CONST_ROW
        )
        direct_only || fill!(W.U8, zero(eltype(W.x8)))
    end
    cfg = BatchCfg(
        opts, forcing, _active_rules(W.homotopy, opts), s, from, to, is_chord, limit,
        pause, MAX_LEVEL[opts.max_precision], blowup_σ, blowup_thresh, dd_limit
    )

    free_slots = W.free_slots
    q_init, q_iter1, q_iter2, q_taylor = W.q_init, W.q_iter1, W.q_iter2, W.q_taylor
    slots = W.slots
    batch_ids = W.batch_ids

    empty!(free_slots)
    for sid in length(slots):-1:1
        push!(free_slots, sid)
    end
    empty!(q_init); empty!(q_iter1); empty!(q_iter2); empty!(q_taylor)
    W.active = 0

    next_pos = 1
    total = length(idx_range)::Int
    width = _width(W)
    # Below break-even lane count during chunk draining, scalar tracking is 1.5x–9x faster
    # per path-step than firing underfilled SIMD factorizations and Taylor passes.
    drain_thresh = (width < 8 || _keep_batch_tail(W.homotopy) || W.n < 11 || total < 32) ? 0 :
        ((W.lu8.tag == BLU_BLOCK_SCHUR || (W.lu8.tag == BLU_SPLIT && W.n >= 24)) ? 5 : 4)

    while true
        while !isempty(free_slots) && next_pos ≤ total
            sid = pop!(free_slots)
            k = idx_range[next_pos]::Int
            next_pos += 1
            slot = slots[sid]
            slot.path_idx = k
            load_start!(slot.st, starts[k], T_sc)
            fill!(slot.M, 0.0)
            fill!(slot.w, 1.0)
            fill!(slot.inv_w, 1.0)
            slot.τ = NO_POLE
            push!(q_init, sid)
            W.active += 1
        end
        W.active == 0 && break
        draining = next_pos > total
        if draining && W.active ≤ drain_thresh
            while !isempty(q_init)
                _handoff_init_failed!(W, T_sc, sink, cfg, pop!(q_init))
            end
            while !isempty(q_iter1)
                _retire_early!(W, T_sc, sink, cfg, pop!(q_iter1), :drain)
            end
            while !isempty(q_iter2)
                _retire_early!(W, T_sc, sink, cfg, pop!(q_iter2), :drain)
            end
            while !isempty(q_taylor)
                _retire_early!(W, T_sc, sink, cfg, pop!(q_taylor), :drain)
            end
            continue
        end

        if length(q_init) ≥ width
            _fire_init!(W, T_sc, sink, cfg, width)
        elseif length(q_iter2) ≥ width
            @inbounds for w in 1:width
                batch_ids[w] = pop!(q_iter2)
            end
            _fire_newton!(W, W, T_sc, sink, cfg, width, draining)
        elseif length(q_iter1) ≥ width
            @inbounds for w in 1:width
                batch_ids[w] = pop!(q_iter1)
            end
            _fire_newton!(W, W, T_sc, sink, cfg, width, draining)
        elseif length(q_taylor) ≥ width
            _fire_taylor!(W, T_sc, sink, cfg, width)
        elseif !isempty(q_init)
            _fire_init!(W, T_sc, sink, cfg, length(q_init))
        elseif W.n >= 12 && length(q_taylor) ≥ 4 && (length(q_iter2) + length(q_iter1) < width)
            _fire_taylor!(W, T_sc, sink, cfg, min(width, length(q_taylor)))
        elseif !isempty(q_iter2) || !isempty(q_iter1)
            m = 0
            while m < width && !isempty(q_iter2)
                m += 1; batch_ids[m] = pop!(q_iter2)
            end
            while m < width && !isempty(q_iter1)
                m += 1; batch_ids[m] = pop!(q_iter1)
            end
            _fire_newton!(_batch_buffers(W, m, opts), W, T_sc, sink, cfg, m, draining)
        else
            _fire_taylor!(W, T_sc, sink, cfg, length(q_taylor))
        end
    end
    return nothing
end
