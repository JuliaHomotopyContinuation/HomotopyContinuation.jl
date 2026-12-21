# 8-wide SIMD anchor construction for BatchQR{8} initialization at t = 0:
# applies H_1^* ... H_j^* e_j across all 8 lanes in one ComplexVec8 pass (~7x faster
# than 8 scalar strided passes).
@noinline function _batch_qr_anchor_all!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        F::BatchQR{8}, ok_vec::Vector{Bool}, m_lanes::Int)
    m_eq, n = F.m, F.n
    M, τ, bbuf, rs_src = F.M, F.τ, F.bbuf, F.row_scale
    raw_b = reinterpret(reshape, Float64, bbuf)
    @inbounds for w = 1:m_lanes
        ok_vec[w] || continue
        st = slots[batch_ids[w]].st
        proj = _qr_proj!(st, m_eq, n)
        rs, rse = proj.rs, proj.rs_exp
        esum = 0
        for i = 1:m_eq
            sc = rs_src[w, i]
            rs[i] = sc
            ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
            rse[i] = ei
            esum += ei
        end
        proj.rs_exp_sum = esum
        proj.valid = true
    end
    z8 = zero(ModelKit.ComplexVec8)
    o8 = ModelKit.ComplexVec8(1.0)
    @inbounds for j = 1:n
        fill!(bbuf, z8)
        bbuf[j] = o8
        for k = j:-1:1
            _batch_qr_apply_vec!(M, bbuf, k, m_eq, conj(τ[k]))
        end
        for w = 1:m_lanes
            ok_vec[w] || continue
            proj = slots[batch_ids[w]].st.history.qr_proj::_QRDetProj
            Qr, Qi = proj.Qr, proj.Qi
            wi = 8 + w
            for i = 1:m_eq
                Qr[j, i] = raw_b[w, i]
                Qi[j, i] = -raw_b[wi, i]
            end
        end
    end
    @inbounds for w = 1:m_lanes
        ok_vec[w] || continue
        st = slots[batch_ids[w]].st
        ok, pr, pi, a2, e = _qr_diag_det_raw(F, w)
        _det_store_init!(st, ok, pr, pi, a2, e)
    end
    nothing
end

@inline function _qr_fill_batch_lu_lane!(raw_M, proj::_QRDetProj, w::Int)
    n = proj.n
    Mr, Mi = proj.Mr, proj.Mi
    wi = BATCH_W + w
    @inbounds for c = 1:n, j = 1:n
        raw_M[w, j, c]  = Mr[j, c]
        raw_M[wi, j, c] = Mi[j, c]
    end
    nothing
end

@inline function _qr_fill_batch_lu_ident!(raw_M, n::Int, w::Int)
    wi = BATCH_W + w
    @inbounds for c = 1:n, j = 1:n
        raw_M[w, j, c]  = (j == c) ? 1.0 : 0.0
        raw_M[wi, j, c] = 0.0
    end
    nothing
end

# Zero-alloc anchored Plücker QR determinant evaluation for BatchQR{8} Newton steps.
# Uses 8-wide SIMD BatchSplitLU{8} when >= 3 lanes are active (and scalar SplitLU for 1-2 lanes).
@inline function _batch_det_newton_qr_simd_tape!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        blu::BatchSplitLU{8}, tape::Vector{ModelKit.ComplexVec8},
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32},
        ok_vec::Vector{Bool}, m::Int, n::Int)::UInt8
    raw_M = reinterpret(reshape, Float64, blu.M)
    raw_t = reinterpret(reshape, Float64, tape)
    active_mask = UInt8(0)
    @inbounds for w = 1:m
        slot = slots[batch_ids[w]]
        p = slot.st.history
        proj = p === nothing ? nothing : p.qr_proj
        if ok_vec[w] && proj !== nothing && proj.valid
            _qr_proj_mul_tape!(proj, raw_t, rp, ci, si, w, BATCH_W)
            _qr_fill_batch_lu_lane!(raw_M, proj, w)
            active_mask |= UInt8(1) << (w - 1)
        else
            _qr_fill_batch_lu_ident!(raw_M, n, w)
        end
    end
    @inbounds for w = (m + 1):BATCH_W
        _qr_fill_batch_lu_ident!(raw_M, n, w)
    end
    active_mask
end

@inline function _batch_det_newton_qr_simd_U8!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        blu::BatchSplitLU{8}, U8::Matrix{ModelKit.ComplexVec8},
        ok_vec::Vector{Bool}, m::Int, n::Int)::UInt8
    raw_M = reinterpret(reshape, Float64, blu.M)
    raw_U = reinterpret(reshape, Float64, U8)
    active_mask = UInt8(0)
    @inbounds for w = 1:m
        slot = slots[batch_ids[w]]
        p = slot.st.history
        proj = p === nothing ? nothing : p.qr_proj
        if ok_vec[w] && proj !== nothing && proj.valid
            _qr_proj_mul_U8!(proj, raw_U, w, BATCH_W)
            _qr_fill_batch_lu_lane!(raw_M, proj, w)
            active_mask |= UInt8(1) << (w - 1)
        else
            _qr_fill_batch_lu_ident!(raw_M, n, w)
        end
    end
    @inbounds for w = (m + 1):BATCH_W
        _qr_fill_batch_lu_ident!(raw_M, n, w)
    end
    active_mask
end

@noinline function _batch_det_newton_qr!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        W::BatchWorkspace, ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    tape = W.jac_tape
    blu = W.qr_det_lu
    if blu !== nothing && m >= 3
        active_mask = if W.direct_jac && !isempty(W.jac_row_ptr) && tape !== nothing
            _batch_det_newton_qr_simd_tape!(slots, batch_ids, blu, tape,
                W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx, ok_vec, m, W.n)
        else
            _batch_det_newton_qr_simd_U8!(slots, batch_ids, blu, W.U8, ok_vec, m, W.n)
        end
        _factor_batch_split!(blu)
        pr8, pi8, odd8 = _simd_det_split8(blu)
        blu_ok = blu.nonsingular
        @inbounds for w = 1:m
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
        @inbounds for w = 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            p = slot.st.history
            proj = p === nothing ? nothing : p.qr_proj
            ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
                _qr_det_eval_tape!(proj, raw_t, rp, ci, si, w, BATCH_W) :
                (false, 0.0, 0.0, 0.0, 0)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
            bit = UInt8(1) << (w - 1)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
    else
        raw_U = reinterpret(reshape, Float64, W.U8)
        @inbounds for w = 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            p = slot.st.history
            proj = p === nothing ? nothing : p.qr_proj
            ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
                _qr_det_eval_U8!(proj, raw_U, w, BATCH_W) :
                (false, 0.0, 0.0, 0.0, 0)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
            bit = UInt8(1) << (w - 1)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
    end
    (hard_mask, early_mask)
end

# Zero-closure, zero-alloc 8-wide SIMD sparse row-norm-squared extraction for Hadamard
# normalization (runs at most once per batch, touching each tape cache line once).
@inline function _add_abs2_8(a::NTuple{8,Float64}, v::ModelKit.ComplexVec8)
    r, iv = v.r, v.i
    (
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

@inline function _had_lane_dst!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        w::Int, n::Int, is_init::Bool)::Vector{Float64}
    p = _regular_history!(slots[batch_ids[w]].st)
    _had_ensure_vec!(is_init ? p.had_curr : p.had_trial, n)
end

@inline function _had_set_ok!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        w::Int, ok::Bool, is_init::Bool)
    p = _regular_history!(slots[batch_ids[w]].st)
    if is_init
        p.had_has_curr = ok
        p.had_has_past = false
        p.had_has_ppast = false
        p.had_has_trial = false
    else
        p.had_has_trial = ok
    end
    nothing
end

@noinline function _batch_had_from_tape!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        tape::Vector{ModelKit.ComplexVec8}, rp::Vector{Int32}, si::Vector{Int32},
        m::Int, n::Int, is_init::Bool)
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
            for i = 1:n
                s = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                for idx = Int(rp[i]):(Int(rp[i + 1]) - 1)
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
    @inbounds for i = 1:n
        s = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        for idx = Int(rp[i]):(Int(rp[i + 1]) - 1)
            s = _add_abs2_8(s, tape[Int(si[idx])])
        end
        d1[i] = s[1]
        if m >= 2; d2[i] = s[2]; end
        if m >= 3; d3[i] = s[3]; end
        if m >= 4; d4[i] = s[4]; end
        if m >= 5; d5[i] = s[5]; end
        if m >= 6; d6[i] = s[6]; end
        if m >= 7; d7[i] = s[7]; end
    end
    @inbounds for w = 1:m
        _had_set_ok!(slots, batch_ids, w, true, is_init)
    end
    nothing
end

@noinline function _batch_had_from_U8!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        U8::Matrix{ModelKit.ComplexVec{W}}, m::Int, m_eq::Int, n_var::Int, is_init::Bool) where {W}
    raw_U = reinterpret(reshape, Float64, U8)
    @inbounds for w = 1:m
        dst = _had_lane_dst!(slots, batch_ids, w, m_eq, is_init)
        fill!(dst, 0.0)
        wi = W + w
        for j = 1:n_var, i = 1:m_eq
            vr, vi = raw_U[w, i, j], raw_U[wi, i, j]
            dst[i] = muladd(vr, vr, muladd(vi, vi, dst[i]))
        end
        ok = true
        for i = 1:m_eq
            s = dst[i]
            if !(0x1p-900 < s < 0x1p900)
                ok = false
                break
            end
        end
        _had_set_ok!(slots, batch_ids, w, ok, is_init)
    end
    nothing
end

@noinline function _batch_had_from_tape_arc!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        tape::Vector{ModelKit.ComplexVec{AW}}, rp::Vector{Int32}, si::Vector{Int32},
        m::Int, n::Int, is_init::Bool) where {AW}
    raw_t = reinterpret(reshape, Float64, tape)
    @inbounds for w = 1:m
        dst = _had_lane_dst!(slots, batch_ids, w, n, is_init)
        wi = AW + w
        ok = true
        for i = 1:n
            s = 0.0
            for idx = Int(rp[i]):(Int(rp[i + 1]) - 1)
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
    nothing
end

@noinline function _batch_had_all!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        W::BatchWorkspace, ::BatchWorkspace, m::Int, is_init::Bool)
    n = W.n
    n >= 5 || return nothing
    m_eq = W.m
    if _slot_factors(W)
        @inbounds for w = 1:m
            _had_set_ok!(slots, batch_ids, w, false, is_init)
        end
        return nothing
    end
    tape = W.jac_tape
    if W.direct_jac && !isempty(W.jac_row_ptr) && tape !== nothing
        _batch_had_from_tape!(slots, batch_ids, tape, W.jac_row_ptr, W.jac_slot_idx, m, m_eq, is_init)
    else
        _batch_had_from_U8!(slots, batch_ids, W.U8, m, m_eq, n, is_init)
    end
    nothing
end

@noinline function _batch_had_all!(slots::Vector{BatchSlot}, batch_ids::Vector{Int},
        A::_ArcBatch, W::BatchWorkspace, m::Int, is_init::Bool)
    n = A.n
    n >= 5 || return nothing
    if !isempty(W.jac_row_ptr)
        _batch_had_from_tape_arc!(slots, batch_ids, A.tapes.jac.tape,
            W.jac_row_ptr, W.jac_slot_idx, m, n, is_init)
    else
        @inbounds for w = 1:m
            _had_set_ok!(slots, batch_ids, w, false, is_init)
        end
    end
    nothing
end

# Use the packed point and parameters at the last Newton linearization.
# The two Taylor scratch vectors are free until the next Taylor calculation.
@noinline function _packed_probe!(A::_BatchBuffers, m)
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
    if A isa BatchWorkspace && A.lu8.tag == BLU_QR
        # A probe for one lane solves all eight right-hand sides. Later
        # lanes still need their Newton residual for the consistency check.
        res = (A.lu8.qr::BatchQR{BATCH_W}).orth_res
        saved = ntuple(i -> @inbounds(res[i]), Val(BATCH_W))
        batch_ldiv!(A.dy1, A.lu8, A.dy2)
        @inbounds for i in 1:BATCH_W
            res[i] = saved[i]
        end
    elseif !_slot_factors(A)
        batch_ldiv!(A.dy1, A.lu8, A.dy2)
    end
    nothing
end

# Zero-alloc single-lane scalar probe for sparse mid-path triggered W checks
# (~2.5x faster than evaluating and discarding 7/8 lanes in `_packed_probe!`).
@noinline function _scalar_lane_probe!(W::BatchWorkspace, slot::BatchSlot,
        lane::Int, arm_only::Bool)::Bool
    n = W.n
    x_tmp = W.probe_x
    p_tmp = W.probe_p
    raw_x = reinterpret(reshape, Float64, W.x8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    arm_only && _fixed_probe(slot.st) === nothing && _freeze_probe!(slot.st, slot.w)
    scale = _probe_scale(slot.st, slot.w)
    d_sc = W.scale_d
    li = BATCH_W + lane
    @inbounds for i = 1:n
        di = d_sc === nothing ? 1.0 : d_sc[i]
        v = di * scale[i] * _probe_dir(i)
        x_tmp[i] = ComplexF64(raw_x[lane, i] + real(v), raw_x[li, i] + imag(v))
    end
    tape = W.jac_tape
    if W.p_in_jac && tape !== nothing
        raw_t = reinterpret(reshape, Float64, tape)
        p0 = W.jac_p_offset
        @inbounds for j = 1:W.np
            p_tmp[j] = ComplexF64(raw_t[lane, p0 + j], raw_t[li, p0 + j])
        end
    else
        raw_p = reinterpret(reshape, Float64, W.p8)
        @inbounds for j = 1:W.np
            p_tmp[j] = ComplexF64(raw_p[lane, j], raw_p[li, j])
        end
    end
    ModelKit.evaluate!(slot.u, W.F_int, x_tmp, p_tmp)
    c_sc = W.scale_c
    if c_sc !== nothing
        @inbounds for i = 1:W.m
            slot.u[i] *= c_sc[i]
        end
    end
    extract_lane!(slot.lu, W.lu8, lane)
    LinearAlgebra.ldiv!(slot.ẋ, slot.lu, slot.u)
    slot.st.solves += 1
    _probe_test_scalar_lane!(slot.st, slot.w, slot.ẋ, raw_dx, lane, BATCH_W, arm_only)
end

function _probe_lane!(slot, A, lane, is_init, arm_only::Bool = false)
    n = _width(A)
    u = reinterpret(reshape, Float64, A.dy1)
    d = reinterpret(reshape, Float64, A.Δx8)
    if _slot_factors(A)
        # A slot can move between lanes. Solve with its own last full LU.
        z = _decoupled_solve_lane!(slot, reinterpret(reshape, Float64, A.dy2), lane, A.m)
        if arm_only
            return _probe_arm_store!(slot.st, slot.w,
                i -> z[i] - ComplexF64(d[lane, i], d[lane + n, i]))
        end
        return _probe_test!(slot.st, slot.w, is_init,
            i -> z[i] - ComplexF64(d[lane, i], d[lane + n, i]))
    end
    slot.st.solves += 1
    _probe_test_batch!(slot.st, slot.w, is_init, u, d, lane, n, arm_only)
end

@noinline function _restore_scalar_tracker!(T_sc::Tracker, slot::BatchSlot,
        H::AbstractSolverHomotopy, ca::Float64, cb::Float64; rung::Int = F64)
    set_active_path!(H, slot.path_idx)
    set_segment!(T_sc.seg, H, ca, cb)
    T_sc.rung[] = rung
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    copyto!(T_sc.tx.data, slot.tx)
    T_sc.τ[] = slot.τ
    copyto!(T_sc.Δx, slot.Δx)
    T_sc
end

@noinline function _resume_drive!(T_sc::Tracker, st::TrackState, limit::Int, pause::Bool,
        blowup_σ::Union{Nothing,Vector{Float64}} = nothing, blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps)
    drive_line(T_sc, st, limit, pause, blowup_σ, blowup_thresh, dd_limit)
end

@inline function _release_batch_slot!(W::BatchWorkspace, sid::Int)
    push!(W.free_slots, sid)
    W.active -= 1
    W.slots[sid].path_idx
end

Base.@nospecializeinfer @noinline function _retire_result!(W::BatchWorkspace, @nospecialize(sink), sid::Int, @nospecialize(res))
    k = _release_batch_slot!(W, sid)
    _emit_done!(sink, k, res)
    nothing
end

# Ordinary solves keep their results. A sink with a shorter lifetime can
# supply its own endpoint storage, indexed by path (slots are recycled).
_endpoint_copy!(sink, k, x) = copy(x)

@inline function _batch_record_init_chk!(slot::BatchSlot, opts::TrackerOptions)
    st = slot.st
    if isnan(st.chk_t1) && all(isfinite, st.x) && (!opts.trust_region || slot.τ ≥ 1e-3)
        st.chk_t1 = 1.0 - st.r
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@inline function _batch_record_step_chk!(slot::BatchSlot, opts::TrackerOptions)
    st = slot.st
    t_now = 1.0 - st.r
    if st.r > 0.0 && slot.conv_iters ≤ 2 && slot.last_nrm ≤ opts.newton_tol &&
            (!opts.trust_region || slot.τ ≥ 1e-3) &&
            (isnan(st.chk_t1) || t_now - st.chk_t1 ≥ 0.02)
        if !isnan(st.chk_t1)
            st.chk_t2 = st.chk_t1
            copyto!(st.chk_x2, st.chk_x1)
        end
        st.chk_t1 = t_now
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@noinline function _batch_path_result(st::TrackState, status::Symbol, x::Vector{ComplexF64},
        accuracy::Float64, s::Vector{Float64}, opts::TrackerOptions, τ::Float64)
    t_end = 1.0 - st.r
    stalled_now = status === :max_steps && ((opts.trust_region && τ < 1e-4) || st.Δt < 1e-4)
    reason = _classify_exit_reason(status, x, s, stalled_now)
    chk_t, chk_x = _pick_checkpoint(st, status, t_end)
    PathResult(status, x, t_end, accuracy, st.accepted, st.rejected, st.factorizations,
        st.solves, nothing, reason, st.accepted + st.rejected, chk_t, chk_x, st.r)
end

Base.@nospecializeinfer function _emit_endpoint!(@nospecialize(sink), k::Int, st::TrackState, status::Symbol, accuracy::Float64,
        @nospecialize(s::Union{Nothing,Vector{Float64}} = nothing),
        @nospecialize(opts::Union{Nothing,TrackerOptions} = nothing),
        τ::Float64 = NO_POLE)
    x = _endpoint_copy!(sink, k, st.x)
    res = if status === :success || s === nothing || opts === nothing
        PathResult(status, x, 1.0, accuracy, st.accepted, st.rejected, st.factorizations,
            st.solves, nothing, _default_exit_reason(status), st.accepted + st.rejected, NaN, nothing)
    else
        _batch_path_result(st, status, x, accuracy, s::Vector{Float64}, opts::TrackerOptions, τ)
    end
    _emit_done!(sink, k, res)
end

# Only pass the two chord bounds through the dynamic tracker dispatch.
Base.@nospecializeinfer @noinline function _retire_at_end!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        ca::Float64, cb::Float64, sid::Int)
    slot = W.slots[sid]
    st = slot.st
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, ca, cb)
    T_sc.rung[] = F64
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    status, accuracy = refine_endpoint!(T_sc, st.x, st)
    τ = slot.τ
    k = _release_batch_slot!(W, sid)
    if status === :success
        _emit_endpoint!(sink, k, st, status, accuracy)
    else
        _emit_endpoint!(sink, k, st, status, accuracy, T_sc.s, T_sc.options, τ)
    end
    nothing
end

Base.@nospecializeinfer @noinline function _retire_early!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, tag::Symbol)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    if tag === :pause
        _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
        _retire_result!(W, sink, sid, copy_track_state(st))
    elseif tag === :handoff_start_clock || tag === :handoff_scalar
        _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
        st_copy = copy_track_state(st)
        T_sc.LU isa SolverLU && _det_sync_handoff_sign!(st_copy, W.lu8, T_sc.LU)
        res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause,
            cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
        _retire_result!(W, sink, sid, res)
    else
        copyto!(T_sc.Δx, slot.Δx)
        res = _batch_path_result(st, tag, copy(st.x), weighted_norm(slot.Δx, slot.w),
            cfg.s, cfg.opts, slot.τ)
        _retire_result!(W, sink, sid, res)
    end
end

Base.@nospecializeinfer @noinline function _handoff_init_failed!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, cfg.ca, cfg.cb)
    res = track_line(T_sc, slot.st.x, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_drain_scalar!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    _restore_scalar_tracker!(T_sc, slot, T_sc.homotopy, cfg.ca, cfg.cb; rung = F64)
    st_copy = copy_track_state(slot.st)
    T_sc.LU isa SolverLU && _det_sync_handoff_sign!(st_copy, W.lu8, T_sc.LU)
    res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause,
        cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_stalled!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, escalate_to_dd_res::Bool)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    st_copy = copy_track_state(st, slot.h)
    st_copy.β_eff = cfg.opts.β_τ
    if escalate_to_dd_res
        T_sc.LU isa SolverLU && _det_sync_handoff_sign!(st_copy, W.lu8, T_sc.LU)
        T_sc.rung[] = F64_DD_RESIDUAL
        st_copy.last_change = st_copy.accepted
        st_copy.clean_steps = 0
        st_copy.rejected += 1
        st_copy.successes = 0
        st_copy.failures = 0
    else
        st_copy.rejected += 1
        st_copy.successes = 0
        st_copy.failures = 0
        st_copy.last_change = st_copy.accepted
        st_copy.clean_steps = 0
        T_sc.rung[] = DOUBLE_DOUBLE
        D = dd_buffer(T_sc)
        D.x .= st_copy.x
        if !(extended_newton_update!(T_sc, D, D.x, st_copy.r, st_copy) &&
                taylor_coefficients!(T_sc, D.x, st_copy.r, st_copy))
            res = _batch_path_result(st_copy, :terminated_nonfinite, st_copy.x,
                weighted_norm(T_sc.Δx, T_sc.w), cfg.s, cfg.opts, slot.τ)
            _retire_result!(W, sink, sid, res)
            return
        end
        _det_reanchor!(st_copy, D.LU, 1)
    end
    res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_tau_collapse!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    st_copy = copy_track_state(st)
    if _probe_tau_dd!(T_sc, st_copy.x, st_copy.r, st_copy)
        _det_reanchor!(st_copy, dd_buffer(T_sc).LU, 1)
        res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
        _retire_result!(W, sink, sid, res)
        return true
    end
    st.tau_refresh_skip = st_copy.tau_refresh_skip
    st.tau_refresh_backoff = st_copy.tau_refresh_backoff
    false
end

Base.@nospecializeinfer @noinline function _handoff_polish!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, w::Int, nrm::Float64, iters::Int, Θ::Float64)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    opts = cfg.opts
    n = W.n
    m_eq = W.m
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    copyto!(T_sc.x̂, slot.x̂)
    raw_u = reinterpret(reshape, Float64, W.u8)
    wi = BATCH_W + w
    if W.direct_jac && W.F_int isa ModelKit.InterpretedSystem
        jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
        raw_t = reinterpret(reshape, Float64, jac.tape)
        fill!(T_sc.U, zero(ComplexF64))
        @inbounds for (r32, c32, k32) in jac.sequence.U_rc_assignments
            k = Int(k32)
            T_sc.U[Int(r32), Int(c32)] = ComplexF64(raw_t[w, k], raw_t[wi, k])
        end
    else
        raw_U = reinterpret(reshape, Float64, W.U8)
        @inbounds for j = 1:n, i = 1:m_eq
            T_sc.U[i, j] = ComplexF64(raw_U[w, i, j], raw_U[wi, i, j])
        end
    end
    @inbounds for i = 1:m_eq
        T_sc.u[i] = ComplexF64(raw_u[w, i], raw_u[wi, i])
    end
    if !(T_sc.LU isa SolverLU && try_extract_lane!(T_sc.LU::SolverLU, W.lu8, w))
        factorize!(T_sc.LU, T_sc.U)
    end
    st_copy = copy_track_state(st)
    polish!(T_sc, slot.r′, nrm, st_copy; reuse_at = false)
    if slot.r′ == 0.0
        copyto!(st_copy.x, T_sc.x̂)
        st_copy.r = 0.0
        update_weights!(T_sc, st_copy.x)
        st_copy.accepted += 1
        status, accuracy = refine_endpoint!(T_sc, st_copy.x, st_copy)
        res = _batch_path_result(st_copy, status, st_copy.x, accuracy, cfg.s, cfg.opts, slot.τ)
        _retire_result!(W, sink, sid, res)
        return
    end
    if taylor_coefficients!(T_sc, T_sc.x̂, slot.r′, st_copy)
        copyto!(st_copy.x, T_sc.x̂)
        st_copy.r = slot.r′
        update_weights!(T_sc, st_copy.x)
        st_copy.accepted += 1
        st_copy.successes += 1
        st_copy.stalls = 0
        st_copy.failures = 0
        apply_f64_step_growth!(st_copy, iters, Θ, opts)
    else
        st_copy.rejected += 1
        st_copy.failures += 1
        st_copy.successes = 0
        st_copy.Δt = slot.h * 0.5
    end
    res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer function _enqueue_or_retire!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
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
    if steps ≥ cfg.limit || (steps ≥ opts.max_cost_units &&
            (cfg.dd_limit ≥ opts.max_dd_steps || st.r > 1e-12))
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, cfg.pause ? :pause : :max_steps)
        return
    end
    Δs = opts.trust_region ? min(st.Δt, st.β_eff * slot.τ) : st.Δt
    q = zero(ComplexF64)
    has_q = false
    τ_fwd = slot.τ
    if _use_fit(cfg.regular)
        Δs, q, has_q, τ_fwd = _regular_step_fast(slot.tx, slot.w, st, slot.τ, cfg.regular)
    end
    slot.τ_fwd = τ_fwd
    τ_res = cfg.regular.forward_small_radius ? τ_fwd : slot.τ
    if cfg.regular.adaptive_residual && _guarded_residual(τ_res, opts, slot.tx, slot.w)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :handoff_scalar)
        return
    end
    if cfg.regular.forward_small_radius
        Δs = _guarded_limit_fwd(Δs, τ_fwd, opts.newton_tol)
    end
    cfg.regular.det_slope && (Δs = _det_step_cap(st, Δs, cfg.regular))
    if Δs < 4.0 * eps() * st.r && st.r > 0.5 && cfg.ca == 1.0 &&
            homotopy_is_linear_t(T_sc.homotopy)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :handoff_start_clock)
        return
    end
    if !(Δs >= max(opts.min_step, 4.0 * eps() * st.r))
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
    nothing
end

function _accept_slot!(slot::BatchSlot, opts::TrackerOptions, s::Vector{Float64})
    st = slot.st
    copyto!(st.x, slot.x̂)
    st.r = slot.r′
    _batch_update_weights!(slot, opts, s)
    st.accepted += 1
    st.successes += 1
    st.stalls = 0
    st.failures = 0
    apply_f64_step_growth!(st, slot.conv_iters, slot.conv_Θ, opts)
    nothing
end

Base.@nospecializeinfer function _handle_rejected!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, nrm::Float64, Θ::Float64, singular::Bool = false;
        damp_radius::Bool = true)
    slot = W.slots[sid]
    st = slot.st
    opts = cfg.opts
    noise = nrm ≤ opts.stall_factor * opts.newton_tol && Θ ≥ NOISE_CONTRACTION
    stalled = noise || st.failures + 1 ≥ opts.stall_rejections
    if stalled && opts.residual === :adaptive
        Base.inferencebarrier(_handoff_stalled!)(W, T_sc, sink, cfg, sid, !(singular && cfg.max_level > 0))
    elseif stalled && cfg.max_level > 0 && (st.accepted > st.last_change || singular)
        Base.inferencebarrier(_handoff_stalled!)(W, T_sc, sink, cfg, sid, false)
    elseif noise && cfg.max_level == 0 && (st.stalls += 1) ≥ opts.accuracy_stalls
        st.clean_steps = 0
        st.rejected += 1
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :accuracy_limit)
    else
        pole_capped = damp_radius && opts.trust_region && st.β_eff * slot.τ ≤ st.Δt * 1.01
        st.clean_steps = 0
        st.rejected += 1
        st.failures += 1
        st.successes = 0
        if pole_capped
            st.β_eff = max(0.5 * opts.β_τ, st.β_eff * 0.8)
        end
        st.Δt = slot.h * 0.5
        _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    end
    nothing
end

# Run the Taylor passes (k=1,2,3) + 3× `batch_ldiv!` directly on `W.lu8`.
function _run_immediate_taylor!(W::_BatchBuffers,
        ca::Float64, cb::Float64, is_chord::Bool, is_init::Bool, x8_valid::Bool = false)
    n = W.n
    H = W.homotopy
    lu8 = W.lu8
    u8, Δx8 = W.u8, W.Δx8
    tx1_d, tx2_d, tx3_d = W.tx1.data, W.tx2.data, W.tx3.data
    raw_tx1 = reinterpret(reshape, Float64, tx1_d)
    raw_tx2 = reinterpret(reshape, Float64, tx2_d)
    raw_tx3 = reinterpret(reshape, Float64, tx3_d)
    raw_dx  = reinterpret(reshape, Float64, Δx8)
    slots = W.slots
    batch_ids = W.batch_ids
    lanes = W.conv_lanes
    r_buf = W.r_buf

    # The linear parameter interpreter reads only row k on incremental pass k.
    # Curved parameter homotopies populate all 4 rows of `W.tp_arc` per lane directly.
    is_curved_param = _is_curved_param(H)
    incremental_rows = _is_param_homotopy(H) && W.F_int isa ModelKit.InterpretedSystem
    first_slot = slots[batch_ids[lanes[1]]]
    if incremental_rows && !is_curved_param
        # `_fire_newton!` / `_fire_init!` already packed valid parameters for every
        # lane in `W.p8` (or `jac.tape` when `W.p_in_jac`). Only non-polynomial tapes
        # read `W.tp_lin.data[1, :]`.
        if !(W.F_int.cache.f64.eval.sequence.is_poly_ops || W.F_int.cache.f64.eval.sequence.is_rat_ops)
            @inbounds for j in eachindex(W.p8)
                W.tp_lin.data[1, j] = W.p8[j]
            end
        end
    elseif incremental_rows && W isa BatchWorkspace && _is_geo_param(H)
        # `_fire_newton!` / `_fire_init!` already evaluated `exp(c_w * L_j)` into `W.p8`.
        # Derive `tp_arc[1..4, :]` by scalar multiplication with zero extra `exp` calls!
        _pack_geo_taylor_from_p8!(W, H, ca, cb)
    else
        fill!(r_buf, is_init ? 1.0 : first_slot.r′)
        @inbounds for w in lanes
            r_buf[w] = is_init ? 1.0 : slots[batch_ids[w]].r′
        end
        pack_batch_homotopy!(W, H, ca, cb, is_chord, true)
    end

    # Lanes are sorted. Pad only missing lanes with the first valid point.
    # When all lanes converged cleanly from `W.x8 - W.Δx8` (no partial chord, no column scale),
    # compute `tx1[1, :]` directly in SIMD without a scalar→SIMD transpose.
    d = W.scale_d
    if x8_valid && length(lanes) == _width(W) && d === nothing && !is_init
        x8 = W.x8
        @inbounds for i = 1:n
            v = x8[i] - Δx8[i]
            tx1_d[1, i] = v
            if !incremental_rows
                tx2_d[1, i] = v
                tx3_d[1, i] = v
            end
        end
    else
        next = 1
        @inbounds for w = 1:_width(W)
            active = next <= length(lanes) && lanes[next] == w
            slot = active ? slots[batch_ids[w]] : first_slot
            next += active
            src0 = is_init ? slot.st.x : slot.x̂
            wi = _width(W) + w
            for i = 1:n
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
    batch_taylor!(W, H, Val(1), W.tx1)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i = 1:n
        v = -Δx8[i]
        dy1[i] = v
        vs = d === nothing ? v : d[i] * v
        tx2_d[2, i] = vs
        incremental_rows || (tx3_d[2, i] = vs)
    end
    # k = 2
    batch_taylor!(W, H, Val(2), W.tx2; incremental = true)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i = 1:n
        v = -Δx8[i]
        dy2[i] = v
        tx3_d[3, i] = d === nothing ? v : d[i] * v
    end
    # k = 3
    batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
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
        for i = 1:n
            if !(isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                 isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                 isfinite(raw_dx[w, i])  && isfinite(raw_dx[wi, i]))
                fin = false
                break
            end
        end
        if fin
            src0 = is_init ? slot.st.x : slot.x̂
            tx = slot.tx
            for i = 1:n
                tx[1, i] = src0[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = ComplexF64(-raw_dx[w, i], -raw_dx[wi, i])
            end
            ok_mask |= 1 << (idx - 1)
        end
    end
    ok_mask
end

@inline function _decoupled_solve_lane!(slot::BatchSlot, raw_u, w::Int, m_eq::Int)
    wi = size(raw_u, 1) ÷ 2 + w
    su, sx = slot.u, slot.ẋ
    # A queued dense lane already has split real and imaginary values.
    # Load them straight into the scalar solve workspace.
    F = slot.lu.split
    if F !== nothing && !F.use_lapack
        @inbounds for i = 1:m_eq
            F.xre[i] = raw_u[w, i]
            F.xim[i] = raw_u[wi, i]
        end
        _ldiv_split_in_place!(F)
        @inbounds for i = 1:m_eq
            sx[i] = ComplexF64(F.xre[i], F.xim[i])
        end
    else
        @inbounds for i = 1:m_eq
            su[i] = ComplexF64(raw_u[w, i], raw_u[wi, i])
        end
        LinearAlgebra.ldiv!(sx, slot.lu, su)
    end
    slot.st.solves += 1
    sx
end

@inline function _decoupled_taylor_step!(W::_BatchBuffers, ::Val{K}, tx_k,
        raw_dy, raw_dst, raw_dst2, m::Int, copy_dst2::Bool) where {K}
    batch_taylor!(W, W.homotopy, Val(K), tx_k; incremental = (K > 1))
    _scale_u!(W)
    raw_u = reinterpret(reshape, Float64, W.u8)
    slots, batch_ids, d = W.slots, W.batch_ids, W.scale_d
    m_eq, n = W.m, W.n
    row = K + 1
    @inbounds for w = 1:m
        sx = _decoupled_solve_lane!(slots[batch_ids[w]], raw_u, w, m_eq)
        wi = _width(W) + w
        for i = 1:n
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
    @inbounds for w = (m + 1):_width(W)
        wi = _width(W) + w
        for i = 1:n
            raw_dst[w, row, i] = raw_dst[1, row, i]
            raw_dst[wi, row, i] = raw_dst[_width(W) + 1, row, i]
            if copy_dst2
                raw_dst2[w, row, i] = raw_dst2[1, row, i]
                raw_dst2[wi, row, i] = raw_dst2[_width(W) + 1, row, i]
            end
        end
    end
    nothing
end

# Run decoupled Taylor passes with scalar solves on each slot.
function _run_decoupled_taylor!(W::_BatchBuffers,
        m::Int, ca::Float64, cb::Float64, is_chord::Bool)
    m_eq, n = W.m, W.n
    H = W.homotopy
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_tx1 = reinterpret(reshape, Float64, W.tx1.data)
    raw_tx2 = reinterpret(reshape, Float64, W.tx2.data)
    raw_tx3 = reinterpret(reshape, Float64, W.tx3.data)
    raw_dy1 = reinterpret(reshape, Float64, W.dy1)
    raw_dy2 = reinterpret(reshape, Float64, W.dy2)
    slots, batch_ids, r_buf, d = W.slots, W.batch_ids, W.r_buf, W.scale_d
    incremental_rows = _is_param_homotopy(H) && W.F_int isa ModelKit.InterpretedSystem

    @inbounds for w = 1:_width(W)
        r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    pack_batch_homotopy!(W, H, ca, cb, is_chord, true)

    @inbounds for w = 1:_width(W)
        src = slots[batch_ids[w ≤ m ? w : 1]].x̂
        wi = _width(W) + w
        for i = 1:n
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

    batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
    _scale_u!(W)
    ok_mask = 0
    @inbounds for w = 1:m
        slot = slots[batch_ids[w]]
        sx = _decoupled_solve_lane!(slot, raw_u, w, m_eq)
        wi = _width(W) + w
        fin = true
        for i = 1:n
            if !(isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                 isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                 isfinite(sx[i]))
                fin = false
                break
            end
        end
        if fin
            tx = slot.tx
            x̂ = slot.x̂
            for i = 1:n
                tx[1, i] = x̂[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = -sx[i]
            end
            ok_mask |= 1 << (w - 1)
        end
    end
    ok_mask
end

Base.@nospecializeinfer @inline function _batch_check_tau_collapse!(W::BatchWorkspace, @nospecialize(T_sc),
        @nospecialize(sink), cfg::BatchCfg, sid::Int)::Bool
    opts = cfg.opts
    slot = W.slots[sid]
    st = slot.st
    if opts.trust_region && cfg.max_level ≥ 1 && st.r > 0.0
        t_prog = 1.0 - st.r
        t_end_min = t_prog > 0.0 ? min(t_prog, st.r) : st.r
        if slot.τ < 1e-6 * min(st.Δt, st.r) || slot.τ < 1e-6 * t_end_min
            if st.tau_refresh_skip > 0
                st.tau_refresh_skip -= 1
            elseif Base.inferencebarrier(_handoff_tau_collapse!)(W, T_sc, sink, cfg, sid)::Bool
                return true
            end
        end
    end
    false
end

Base.@nospecializeinfer @inline function _batch_accept_and_advance!(W::BatchWorkspace, @nospecialize(T_sc),
        @nospecialize(sink), cfg::BatchCfg, sid::Int, qr_F = nothing, qr_w::Int = 1)
    opts = cfg.opts
    slot = W.slots[sid]
    cfg.regular.triggered_probe && _commit_probe!(slot.st, cfg.regular)
    _accept_slot!(slot, opts, cfg.s)
    if _use_det(cfg.regular)
        _det_commit!(slot.st, slot.h, cfg.regular)
        slot.st.r > 0.0 && _qr_maybe_reanchor!(slot.st, qr_F, qr_w)
    end
    cfg.regular.limit_growth && (slot.st.Δt = min(slot.st.Δt, 2 * slot.h))
    slot.τ = opts.trust_region ? pole_distance(slot.tx, slot.w) : NO_POLE
    _batch_record_step_chk!(slot, opts)
    _batch_check_tau_collapse!(W, T_sc, sink, cfg, sid) ||
        _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    nothing
end

# Read one lane directly into the scalar factorization. The block solver
# reads its blocks directly and can still access the full matrix on fallback.
struct _JacobianLane{T} <: AbstractMatrix{ComplexF64}
    data::T
    lane::Int
end
Base.size(A::_JacobianLane) = (size(A.data, 2), size(A.data, 3))
Base.@propagate_inbounds function Base.getindex(A::_JacobianLane, i::Int, j::Int)
    ComplexF64(A.data[A.lane, i, j], A.data[A.lane + BATCH_W, i, j])
end

@inline _slot_factors(W::BatchWorkspace) = W.lu8.tag == BLU_SLOT
@inline _slot_factors(::_ArcBatch) = false

# The first Newton iteration always refreshes a slot's factors. A second
# iteration may reuse them even if the scheduler moved the slot to another lane.
@noinline function _slot_newton!(W::BatchWorkspace, opts::TrackerOptions, m::Int, init::Bool)
    W.direct_jac = false
    slots, ids, ok = W.slots, W.batch_ids, W.lu8.nonsingular
    chord = 0
    if !init && opts.polish_cond == Inf
        reg = _selected_regular(opts)
        use_det = _use_det(reg)
        @inbounds for w = 1:m
            slot = slots[ids[w]]
            # A probe needs the update and the factors at the same point;
            # unstable determinants also need a fresh Jacobian for newton_det_guard.
            if !(_has_probe(slot.st) && (slot.st.accepted == 0 || _check_probe(reg, slot.st))) &&
                    !(use_det && _det_unstable_for_chord(slot.st)) &&
                    _try_chord(opts, W.n, slot.iters, slot.prev_nrm)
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
        ModelKit.evaluate!(W.u8, W.F_int, W.x8, W.p8)
        _scale_u!(W)
    end
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    @inbounds for w = 1:m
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
            factorize!(slot.lu, _JacobianLane(raw_U, w))
            slot.st.factorizations += 1
            ok[w] = LinearAlgebra.issuccess(slot.lu)
            ok[w] || continue
            _decoupled_solve_lane!(slot, raw_u, w, W.m)
        else
            ok[w] = true
        end
        for i = 1:W.n
            raw_dx[w, i], raw_dx[w + BATCH_W, i] = reim(slot.ẋ[i])
        end
    end
    nothing
end

Base.@nospecializeinfer function _fire_init!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, m::Int)
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = W.lu8
    n = W.n

    @inbounds for w = 1:m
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
    @inbounds for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        _slot_factors(W) || (slot.st.factorizations += 1)
        ok = lu8.nonsingular[w]
        if ok
            _slot_factors(W) || (slot.st.solves += 1)
            wi = BATCH_W + w
            for i = 1:n
                dr, di = raw_dx[w, i], raw_dx[wi, i]
                if !(isfinite(dr) && isfinite(di))
                    ok = false
                    break
                end
            end
        end
        if ok
            push!(conv_lanes, w)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = PathResult(:terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves)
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
            _batch_record_init_chk!(slot, opts)
            _batch_check_tau_collapse!(W, T_sc, sink, cfg, sid) ||
                _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = PathResult(:terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves)
            _retire_result!(W, sink, sid, res)
        end
    end
    nothing
end

@inline function _batch_overdet_consistent(W::BatchWorkspace, w::Int,
        wt::Vector{Float64}, nrm::Float64, tol::Float64)
    W.m == W.n && return true
    lu8 = W.lu8
    lu8.tag == BLU_QR || return true
    ores = (lu8.qr::BatchQR{8}).orth_res[w]
    ores == 0.0 && return true
    min_w = Inf
    @inbounds for j = 1:W.n
        wj = wt[j]
        wj < min_w && (min_w = wj)
    end
    ores ≤ 1e-12 * min_w && return true
    raw_u = reinterpret(reshape, Float64, W.u8)
    wi = BATCH_W + w
    r_eq = 0.0
    if W.direct_jac && !isempty(W.jac_row_ptr) && W.F_int isa ModelKit.InterpretedSystem
        tape = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac.tape
        raw_t = reinterpret(reshape, Float64, tape)
        rp, ci, si = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
        @inbounds for i = 1:W.m
            ai = hypot(raw_u[w, i], raw_u[wi, i])
            ai == 0.0 && continue
            s = 0.0
            for p = Int(rp[i]):(Int(rp[i + 1]) - 1)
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
        @inbounds for i = 1:W.m
            ai = hypot(raw_u[w, i], raw_u[wi, i])
            ai == 0.0 && continue
            s = 0.0
            for j = 1:W.n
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
    r_eq ≤ max(1e-4, 64.0 * max(nrm, tol))
end

@noinline function _weighted_norm_lane_safe(raw_dx, w::Int, width::Int, wt::Vector{Float64}, n::Int)
    wi = width + w
    m = 0.0
    @inbounds for i = 1:n
        v = hypot(raw_dx[w, i], raw_dx[wi, i]) / wt[i]
        m = max(m, v)
    end
    m
end

@inline function _pack_chord_x!(A::_BatchBuffers, chord_mask::Int)
    W_w = _width(A)
    n = A.n
    d = A.scale_d
    if chord_mask == (1 << W_w) - 1 && d === nothing
        x8, dx8 = A.x8, A.Δx8
        @inbounds for i = 1:n
            x8[i] = x8[i] - dx8[i]
        end
        return nothing
    end
    raw_x = reinterpret(reshape, Float64, A.x8)
    slots, batch_ids = A.slots, A.batch_ids
    first_slot = slots[batch_ids[trailing_zeros(chord_mask) + 1]]
    if d === nothing
        @inbounds for w = 1:W_w
            src = ((chord_mask >> (w - 1)) & 1) != 0 ? slots[batch_ids[w]].x̂ : first_slot.x̂
            wi = W_w + w
            for i = 1:n
                zi = src[i]
                raw_x[w, i]  = real(zi)
                raw_x[wi, i] = imag(zi)
            end
        end
    else
        @inbounds for w = 1:W_w
            src = ((chord_mask >> (w - 1)) & 1) != 0 ? slots[batch_ids[w]].x̂ : first_slot.x̂
            wi = W_w + w
            for i = 1:n
                di = d[i]
                zi = src[i]
                raw_x[w, i]  = di * real(zi)
                raw_x[wi, i] = di * imag(zi)
            end
        end
    end
    nothing
end

# Immediate in-place batch chord Newton reusing the hot LU factors in `A.lu8`
# and the already-packed parameters in `A.p8` (outlined so `_fire_newton!` stays lean).
Base.@nospecializeinfer @noinline function _fire_chord_loop!(A::_BatchBuffers, W::BatchWorkspace,
        @nospecialize(T_sc), @nospecialize(sink), cfg::BatchCfg, m::Int,
        chord_mask::Int, conv_mask::Int, min_chord::Int)::Tuple{Int,Bool}
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    lu8 = A.lu8
    n = W.n
    raw_dx = reinterpret(reshape, Float64, A.Δx8)
    ntol = opts.newton_tol
    sqrt_ntol = sqrt(ntol)
    max_k = opts.max_newton
    check_polish = opts.polish_cond < Inf
    forcing = cfg.forcing
    chord_lim = min(0.25, opts.max_contraction)
    W_w = _width(A)
    full_mask = (1 << W_w) - 1
    x8_valid = false
    first_chord = true
    while count_ones(chord_mask) >= min_chord
        x8_valid = (chord_mask == full_mask)
        _pack_chord_x!(A, chord_mask)
        batch_eval_chord!(A, first_chord)
        first_chord = false
        batch_ldiv!(A.Δx8, lu8, A.u8)
        next_chord_mask = 0
        for w = 1:m
            ((chord_mask >> (w - 1)) & 1) == 0 && continue
            sid = batch_ids[w]
            slot = slots[sid]
            st = slot.st
            st.solves += 1
            wi = W_w + w
            wt, inv_w = slot.w, slot.inv_w
            nrm2 = 0.0
            fin = true
            @inbounds for i = 1:n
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
            if isfinite(nrm_c) && (nrm_c ≤ ntol || nrm_c < chord_lim * prev)
                k = slot.iters + 1
                slot.iters = k
                x̂, Δx = slot.x̂, slot.Δx
                @inbounds for i = 1:n
                    dz = ComplexF64(raw_dx[w, i], raw_dx[wi, i])
                    Δx[i] = dz
                    x̂[i] -= dz
                end
                if cfg.regular.check_motion && _regular_excess(x̂, Δx, wt, slot.tx, ntol, nrm_c)
                    _handle_rejected!(W, T_sc, sink, cfg, sid, nrm_c, NaN; damp_radius = false)
                    continue
                end
                Θ = nrm_c / prev
                conv = nrm_c ≤ ntol || (Θ / (1.0 - Θ) * nrm_c ≤ ntol) ||
                    (cfg.regular.early_newton && slot.r′ > 0.0 && _regular_converged(nrm_c, prev, Θ, ntol)) ||
                    (forcing && k == 2 && slot.r′ > 0.0 && Θ ≤ 0.03125 &&
                     Θ / (1.0 - Θ) * nrm_c ≤ min(prev * 1e-3, sqrt_ntol))
                if conv
                    if check_polish
                        needs_p = (A isa BatchWorkspace && A.direct_jac) ?
                            _batch_needs_polish_tape(A, w, wt, nrm_c, opts.polish_cond) :
                            _batch_needs_polish(W.U8, W.u8, w, wt, nrm_c, opts.polish_cond)
                        if needs_p
                            Base.inferencebarrier(_handoff_polish!)(W, T_sc, sink, cfg, sid, w, nrm_c, k, Θ)
                            continue
                        end
                    end
                    if slot.r′ == 0.0
                        copyto!(st.x, x̂)
                        st.r = 0.0
                        st.accepted += 1
                        _batch_update_weights!(slot, opts, cfg.s)
                        _retire_at_end!(W, T_sc, sink, cfg.ca, cfg.cb, sid)
                    else
                        slot.last_nrm = nrm_c
                        slot.conv_iters = k
                        slot.conv_Θ = Θ
                        conv_mask |= 1 << (w - 1)
                    end
                elseif k ≥ max_k
                    _handle_rejected!(W, T_sc, sink, cfg, sid, nrm_c, Θ)
                else
                    slot.prev_nrm = nrm_c
                    slot.last_nrm = nrm_c
                    slot.last_Θ = Θ
                    if nrm_c ≤ 1e-3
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
    if chord_mask != 0
        for w = 1:m
            ((chord_mask >> (w - 1)) & 1) != 0 && push!(W.q_iter2, batch_ids[w])
        end
    end
    conv_mask, x8_valid
end

Base.@nospecializeinfer function _fire_newton!(A::_BatchBuffers, W::BatchWorkspace,
        @nospecialize(T_sc), @nospecialize(sink), cfg::BatchCfg, m::Int, is_draining::Bool)
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = A.lu8
    n = W.n

    @inbounds for w = 1:_width(A)
        W.r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    allow_chord = opts.mode === :main && n >= 25 && W.m == n &&
        A isa BatchWorkspace && (lu8.tag == BLU_SPLIT || lu8.tag == BLU_BLOCK_SCHUR) &&
        _is_param_homotopy(A.homotopy) && A.F_int isa ModelKit.InterpretedSystem
    _pack_batch_x!(A, m, true)
    if _slot_factors(A)
        pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
        _slot_newton!(A, opts, m, false)
    else
        direct_p = !WASM_BUILD && A isa BatchWorkspace && A.np >= 32 &&
            A.scale_c === nothing && _is_solver_homotopy(A.homotopy) &&
            _is_param_homotopy(A.homotopy) && !_is_curved_param(A.homotopy) &&
            A.F_int isa ModelKit.InterpretedSystem &&
            (A.F_int.cache.f64.eval.sequence.is_poly_ops || A.F_int.cache.f64.eval.sequence.is_rat_ops) &&
            (lu8.tag == BLU_SPLIT || lu8.tag == BLU_QR || lu8.tag == BLU_CONST_ROW ||
             A.tri_schur_input !== nothing || A.block_schur_input !== nothing ||
             A.schur_input !== nothing || A.banded_input !== nothing)
        if direct_p
            jac = ModelKit.tapes(A.F_int.cache, Vector{ComplexVec8}).jac
            if jac.fused !== nothing && !jac.sequence.has_param_stage && !jac.sequence.has_t_stage
                _pack_batch_params_into!(jac.tape, first(jac.sequence.parameters_range) - 1,
                    A, cfg.ca, cfg.cb, cfg.is_chord)
                A.p_in_jac = true
            else
                pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
            end
        else
            pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
        end
        _evaluate_factor!(A, opts, false)
        batch_ldiv!(A.Δx8, lu8, A.u8)
    end

    raw_dx = reinterpret(reshape, Float64, A.Δx8)
    empty!(conv_lanes)
    ntol = opts.newton_tol
    sqrt_ntol = sqrt(ntol)
    max_c = opts.max_contraction
    max_k = opts.max_newton
    probed = false
    scalar_probes = 0
    had_ready = false
    check_polish = opts.polish_cond < Inf
    forcing = cfg.forcing
    min_chord = A isa BatchWorkspace ? A.min_chord_lanes : 3
    conv_mask = 0
    chord_mask = 0
    det_hard_mask = UInt8(0)
    det_early_mask = UInt8(0xff)
    if _use_det(cfg.regular)
        det_hard_mask, det_early_mask = _batch_det_newton!(slots, batch_ids, A, lu8, m, cfg.regular)
    end

    for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        st = slot.st
        _slot_factors(A) || (st.factorizations += 1)
        k = slot.iters + 1
        slot.iters = k

        if !lu8.nonsingular[w]
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ, true)
            continue
        end
        _slot_factors(A) || (st.solves += 1)

        wi = _width(A) + w
        x̂, Δx, wt, inv_w = slot.x̂, slot.Δx, slot.w, slot.inv_w
        nrm2 = 0.0
        fin = true
        @inbounds for i = 1:n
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
        Θ = NaN
        if cfg.regular.check_motion && _regular_excess(x̂, Δx, wt, slot.tx, ntol, nrm)
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, NaN; damp_radius = false)
            continue
        end
        det_hard = ((det_hard_mask >> (w - 1)) & UInt8(1)) != UInt8(0)
        det_early_ok = ((det_early_mask >> (w - 1)) & UInt8(1)) != UInt8(0)
        conv = nrm ≤ ntol
        rejected = false
        if conv && det_hard
            conv = false
            rejected = true
        elseif !conv && k > 1
            Θ = nrm / slot.prev_nrm
            if !(Θ < max_c)
                rejected = true
            elseif Θ / (1.0 - Θ) * nrm ≤ ntol
                if det_hard
                    rejected = true
                else
                    conv = true
                end
            elseif cfg.regular.early_newton && slot.r′ > 0 && _regular_converged(nrm, slot.prev_nrm, Θ, ntol)
                if det_hard
                    rejected = true
                elseif det_early_ok
                    conv = true
                end
            elseif forcing && k == 2 && slot.r′ > 0.0 && Θ ≤ 0.03125 &&
                    Θ / (1.0 - Θ) * nrm ≤ min(slot.prev_nrm * 1e-3, sqrt_ntol)
                conv = true
            end
        end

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
                factor, danger = _det_trial_check(st, slot.h, n, slot.τ_fwd, cfg.regular)
            end
            if factor == 1
                if _check_probe(cfg.regular, st) && _has_probe(st)
                    use_sc_probe = !probed && st.accepted > 0 && scalar_probes < 2 &&
                        A isa BatchWorkspace && !_slot_factors(A) && A.F_int isa ModelKit.InterpretedSystem
                    probe_hit = if use_sc_probe
                        scalar_probes += 1
                        _scalar_lane_probe!(A, slot, w, false)
                    else
                        if !probed
                            _packed_probe!(A, m)
                            probed = true
                        end
                        _probe_lane!(slot, A, w, false)
                    end
                    if probe_hit
                        factor = 0.5
                    elseif cfg.regular.triggered_probe && danger && st.accepted == 0 &&
                            st.history !== nothing && !st.history.probe_armed
                        st.history.probe_pending_arm = true
                    end
                elseif cfg.regular.triggered_probe && danger && !_check_probe(cfg.regular, st)
                    use_sc_probe = !probed && st.accepted > 0 && scalar_probes < 2 &&
                        A isa BatchWorkspace && !_slot_factors(A) && A.F_int isa ModelKit.InterpretedSystem
                    if use_sc_probe
                        scalar_probes += 1
                        _scalar_lane_probe!(A, slot, w, true)
                    else
                        if !probed
                            _packed_probe!(A, m)
                            probed = true
                        end
                        _probe_lane!(slot, A, w, false, true)
                    end
                end
            end
            if factor < 1
                _regular_retry!(st, factor, slot.h)
                _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
                continue
            end
        end

        if conv
            if check_polish
                needs_p = (A isa BatchWorkspace && A.direct_jac) ?
                    _batch_needs_polish_tape(A, w, wt, nrm, opts.polish_cond) :
                    _batch_needs_polish(W.U8, W.u8, w, wt, nrm, opts.polish_cond)
                if needs_p
                    Base.inferencebarrier(_handoff_polish!)(W, T_sc, sink, cfg, sid, w, nrm, k, Θ)
                    continue
                end
            end
            if slot.r′ == 0.0
                copyto!(st.x, x̂)
                st.r = 0.0
                st.accepted += 1
                _batch_update_weights!(slot, opts, cfg.s)
                _retire_at_end!(W, T_sc, sink, cfg.ca, cfg.cb, sid)
            else
                slot.last_nrm = nrm
                slot.conv_iters = k
                slot.conv_Θ = Θ
                conv_mask |= 1 << (w - 1)
            end
        elseif rejected || k ≥ max_k
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, Θ)
        else
            slot.prev_nrm = nrm
            slot.last_nrm = nrm
            slot.last_Θ = Θ
            if allow_chord && nrm ≤ (_use_det(cfg.regular) ? 1e-5 : 1e-3) &&
                    !(_check_probe(cfg.regular, st) && _has_probe(st)) &&
                    !(_use_det(cfg.regular) && _det_unstable_for_chord(st)) &&
                    !(cfg.regular.triggered_probe && slot.τ_fwd <= 1.28e-6)
                chord_mask |= 1 << (w - 1)
            else
                push!(W.q_iter2, sid)
            end
        end
    end

    full_mask = (1 << _width(A)) - 1
    x8_valid = (conv_mask == full_mask)
    if chord_mask != 0
        if count_ones(chord_mask) >= min_chord
            conv_mask, x8_valid = _fire_chord_loop!(A, W, T_sc, sink, cfg, m, chord_mask, conv_mask, min_chord)
        else
            for w = 1:m
                ((chord_mask >> (w - 1)) & 1) != 0 && push!(W.q_iter2, batch_ids[w])
            end
        end
    end

    if conv_mask != 0
        if _use_det(cfg.regular) && n >= 5 && !had_ready && (cfg.regular.det_slope || cfg.regular.triggered_probe)
            _batch_had_all!(slots, batch_ids, A, W, m, false)
            had_ready = true
        end
        for w = 1:m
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
    nothing
end

Base.@nospecializeinfer function _fire_taylor!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, m::Int)
    slots = W.slots
    batch_ids = W.batch_ids
    @inbounds for w = 1:m
        batch_ids[w] = pop!(W.q_taylor)
    end
    ok_mask = _run_decoupled_taylor!(_batch_buffers(W, m, cfg.opts), m, cfg.ca, cfg.cb, cfg.is_chord)
    for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        if (ok_mask & (1 << (w - 1))) != 0
            _batch_accept_and_advance!(W, T_sc, sink, cfg, sid, slot.lu, 1)
        else
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
        end
    end
    nothing
end

# Core unified 8-wide batch driver over a chunk of start vectors `starts[idx_range[p]]`.
Base.@nospecializeinfer function batch_track_chunk!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        @nospecialize(starts::AbstractVector), @nospecialize(idx_range::AbstractVector{Int}),
        from::Float64, to::Float64, limit::Int, pause::Bool,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps)
    opts = T_sc.options::TrackerOptions
    s = T_sc.s::Vector{Float64}
    forcing = T_sc.boundary_forcing::Bool
    opts.floor === :start_set && all(iszero, s) &&
        throw(ArgumentError("floor = :start_set needs set_scale!(tracker, starts)"))

    is_chord = !(from == 1.0 && to == 0.0)
    set_batch_chord!(W, W.homotopy, from, to, is_chord)
    # The unscaled parameter Jacobian has fixed sparsity. Clear unassigned entries once per chunk
    # only when `W.U8` may be written by the non-direct Jacobian path.
    if _is_param_homotopy(W.homotopy) && W.F_int isa ModelKit.InterpretedSystem && W.scale_c === nothing
        direct_only = !WASM_BUILD && opts.polish_cond == Inf && _is_solver_homotopy(W.homotopy) &&
            (W.schur_input !== nothing || W.block_schur_input !== nothing ||
             W.tri_schur_input !== nothing || W.banded_input !== nothing ||
             W.lu8.tag == BLU_SPLIT || W.lu8.tag == BLU_QR || W.lu8.tag == BLU_CONST_ROW)
        direct_only || fill!(W.U8, zero(ComplexVec8))
    end
    regular = _regular_active(W.homotopy, opts, forcing, from, to) ?
        _selected_regular(opts) : _REGULAR_OFF
    cfg = BatchCfg(opts, forcing, regular, s, from, to, is_chord, limit,
        pause, MAX_LEVEL[opts.max_precision], blowup_σ, blowup_thresh, dd_limit)

    free_slots = W.free_slots
    q_init, q_iter1, q_iter2, q_taylor = W.q_init, W.q_iter1, W.q_iter2, W.q_taylor
    slots = W.slots
    batch_ids = W.batch_ids

    empty!(free_slots)
    for sid = BATCH_POOL:-1:1
        push!(free_slots, sid)
    end
    empty!(q_init); empty!(q_iter1); empty!(q_iter2); empty!(q_taylor)
    W.active = 0

    next_pos = 1
    total = length(idx_range)
    # Below break-even lane count during chunk draining, scalar tracking is 1.5x–9x faster
    # per path-step than firing underfilled 8-wide SIMD factorizations and Taylor passes.
    drain_thresh = (_is_arc_param(W.homotopy) || W.n < 11 || total < 32) ? 0 :
        ((W.lu8.tag == BLU_BLOCK_SCHUR || (W.lu8.tag == BLU_SPLIT && W.n >= 24)) ? 5 : 4)

    while true
        while !isempty(free_slots) && next_pos ≤ total
            sid = pop!(free_slots)
            k = idx_range[next_pos]
            next_pos += 1
            slot = slots[sid]
            slot.path_idx = k
            reset_track_state!(slot.st, starts[k], opts)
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
                _handoff_drain_scalar!(W, T_sc, sink, cfg, pop!(q_iter1))
            end
            while !isempty(q_iter2)
                _handoff_drain_scalar!(W, T_sc, sink, cfg, pop!(q_iter2))
            end
            while !isempty(q_taylor)
                _handoff_drain_scalar!(W, T_sc, sink, cfg, pop!(q_taylor))
            end
            continue
        end

        if length(q_init) ≥ BATCH_W
            _fire_init!(W, T_sc, sink, cfg, BATCH_W)
        elseif length(q_iter2) ≥ BATCH_W
            @inbounds for w = 1:BATCH_W; batch_ids[w] = pop!(q_iter2); end
            _fire_newton!(W, W, T_sc, sink, cfg, BATCH_W, draining)
        elseif length(q_iter1) ≥ BATCH_W
            @inbounds for w = 1:BATCH_W; batch_ids[w] = pop!(q_iter1); end
            _fire_newton!(W, W, T_sc, sink, cfg, BATCH_W, draining)
        elseif length(q_taylor) ≥ BATCH_W
            _fire_taylor!(W, T_sc, sink, cfg, BATCH_W)
        elseif !isempty(q_init)
            _fire_init!(W, T_sc, sink, cfg, length(q_init))
        elseif W.n >= 12 && length(q_taylor) ≥ 4 && (length(q_iter2) + length(q_iter1) < BATCH_W)
            _fire_taylor!(W, T_sc, sink, cfg, min(BATCH_W, length(q_taylor)))
        elseif !isempty(q_iter2) || !isempty(q_iter1)
            m = 0
            while m < BATCH_W && !isempty(q_iter2)
                m += 1; batch_ids[m] = pop!(q_iter2)
            end
            while m < BATCH_W && !isempty(q_iter1)
                m += 1; batch_ids[m] = pop!(q_iter1)
            end
            _fire_newton!(_batch_buffers(W, m, opts), W, T_sc, sink, cfg, m, draining)
        else
            _fire_taylor!(W, T_sc, sink, cfg, length(q_taylor))
        end
    end
    nothing
end
