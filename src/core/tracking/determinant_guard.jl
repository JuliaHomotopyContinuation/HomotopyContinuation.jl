# Initialize accepted determinant history at t = 0.
@inline function _det_store_init!(st, ok::Bool, pr::Float64, pi::Float64, a2::Float64, e::Int)
    p = _regular_history!(st)
    p.det_has_curr = ok
    p.det_has_past = false
    p.det_has_slope = false
    p.det_curr_r = pr
    p.det_curr_i = pi
    p.det_curr_a2 = a2
    p.det_curr_e = e
    p.det_trial_ok = false
    p.det_iter_k = 0
    p.det_cap_active = false
    p.probe_keep_armed = false
    p.had_has_curr = false
    p.had_has_past = false
    p.had_has_ppast = false
    p.had_has_trial = false
    return nothing
end

@noinline function _det_init_qr!(st, F)
    if F isa SolverLU
        Fqr = F.qr::SplitQR
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SplitQR
        proj = _qr_proj!(st, F.m, F.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, F, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SolverDDLA
        Fqr = F.qr::SplitDDQR
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SolverExtLA
        Fqr = F.qr
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    else
        proj = _qr_proj!(st, F.m, F.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, F, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    end
end

function _det_init!(st, F, w::Int)
    if (F isa SolverLU && F.tag == LU_QR) ||
            (F isa SplitQR) ||
            (F isa SolverDDLA && F.is_qr) ||
            (F isa SolverExtLA && F.is_qr) ||
            (F isa ExtQR)
        return @cold _det_init_qr!(st, F)::Nothing
    end
    ok, pr, pi, a2, e = _det_raw(F, w)
    return _det_store_init!(st, ok, pr, pi, a2, e)
end

@noinline function _det_init_ext!(st, T, rung::Int)
    B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
    return _det_init!(st, B.LU, 1)
end

@inline function _det_init_scalar!(st, T)
    return if T.rung[] <= F64_DD_RESIDUAL
        _det_init!(st, _guard_factors!(st, T.LU, T.U), 1)
    else
        @cold _det_init_ext!(st, T, T.rung[])::Nothing
    end
end

# Re-anchor determinant history when switching LU representation (e.g. Float64
# structural Schur/BlockSchur/TriSchur/ConstRow LU <-> extended SplitDDLU/ExtendedLU)
# at the SAME accepted point x. Rescales det_curr, det_past, and det_ppast by the
# exact constant structural ratio C = det_new(x) / det_old(x) so all ratios, slopes,
# and phase differences remain strictly invariant across precision rung transitions.
# For QR factors, the shared Plücker anchor P carries identically across precision
# rungs and only re-anchors if degraded or uninitialized.
@noinline function _det_reanchor!(st, F, w::Int = 1)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    if (F isa SolverLU && F.tag == LU_QR) ||
            ((F isa SolverDDLA || F isa SolverExtLA) && F.is_qr) ||
            F isa Union{SplitQR, BatchQR, ExtQR}
        _qr_maybe_reanchor!(st, F, w)
        return nothing
    end
    ok, nr, ni, na2, en = _det_raw(F, w)
    if !ok
        p.det_has_curr = false
        p.det_has_past = false
        p.det_has_slope = false
        p.det_trial_ok = false
        p.det_iter_k = 0
        return nothing
    end
    return _det_rescale_history!(p, nr, ni, na2, en)
end

# If a batch workspace and scalar tracker ever select different structural LU families
# (e.g. BLU_SPLIT -> LU_BLOCK_SCHUR when g > BATCH_MAX_BLOCK_SCHUR_G), flip the static
# permutation sign of det history with zero extra factorizations.
@inline function _det_sync_handoff_sign!(st, lu8::BatchSolverLU, lu::SolverLU)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    bt, stg = lu8.tag, lu.tag
    (
        bt == BLU_SLOT ||
            (bt == BLU_SPLIT && stg == LU_SPLIT) ||
            (bt == BLU_QR && stg == LU_QR) ||
            (bt == BLU_SCHUR && stg == LU_SCHUR) ||
            (bt == BLU_BLOCK_SCHUR && stg == LU_BLOCK_SCHUR) ||
            (bt == BLU_CONST_ROW && stg == LU_CONST_ROW) ||
            (bt == BLU_TRI_SCHUR && stg == LU_TRI_SCHUR) ||
            (bt == BLU_BANDED && stg == LU_BANDED)
    ) && return nothing
    return Base.inferencebarrier(_det_sync_handoff_slow!)(p, lu8, lu)
end

@noinline function _det_sync_handoff_slow!(p::_RegularHistory, lu8::BatchSolverLU{W}, lu::SolverLU) where {W}
    bt, stg = lu8.tag, lu.tag
    odd_b = bt == BLU_SCHUR ? _schur_static_odd((lu8.schur::BatchSchurLU{W}).groups, (lu8.schur::BatchSchurLU{W}).globals) :
        bt == BLU_BLOCK_SCHUR ? _block_schur_static_odd(lu8.block_schur::BatchBlockSchurLU{W}) :
        bt == BLU_TRI_SCHUR ? _tri_schur_static_odd((lu8.tri_schur::BatchTriSchurLU{W}).spec) :
        bt == BLU_BANDED ? _banded_static_odd(lu8.banded::BatchBandedLU{W}) : false
    odd_s = stg == LU_SCHUR ? _schur_static_odd((lu.schur::SchurLU).groups, (lu.schur::SchurLU).globals) :
        stg == LU_BLOCK_SCHUR ? _block_schur_static_odd(lu.block_schur::BlockSchurLU) :
        stg == LU_TRI_SCHUR ? _tri_schur_static_odd((lu.tri_schur::TriSchurLU).spec) :
        stg == LU_BANDED ? _banded_static_odd(lu.banded::BandedLU) : false
    if bt == BLU_CONST_ROW || stg == LU_CONST_ROW
        p.det_has_curr = false
        p.det_has_past = false
        p.det_has_slope = false
        p.det_trial_ok = false
        p.det_iter_k = 0
    elseif odd_b != odd_s
        p.det_curr_r = -p.det_curr_r
        p.det_curr_i = -p.det_curr_i
        if p.det_has_past
            p.det_past_r = -p.det_past_r
            p.det_past_i = -p.det_past_i
        end
        if p.det_trial_ok
            p.det_trial_r = -p.det_trial_r
            p.det_trial_i = -p.det_trial_i
        end
    end
    return nothing
end

@inline function _det_unstable_for_chord(st)
    p = st.history
    p === nothing && return false
    p.det_cap_active && return true
    p.det_trial_ok && p.det_has_curr || return false
    r2 = _det_ratio2(p.det_trial_a2, p.det_trial_e, p.det_curr_a2, p.det_curr_e)
    (r2 < 0.5 || r2 > 2.0) && return true
    dot = muladd(p.det_curr_r, p.det_trial_r, p.det_curr_i * p.det_trial_i)
    return dot <= 0.0 || dot * dot < 0.25 * p.det_curr_a2 * p.det_trial_a2
end

@inline function _det_newton_update_state!(
        st, ok::Bool, pr::Float64, pi::Float64,
        a2::Float64, e::Int, k::Int, rules::RegularPathOptions
    )
    p = _regular_history!(st)
    # Until commit the trial determinant is the last Newton linearization.
    consecutive = k > 1 && p.det_iter_k == k - 1
    prev_r, prev_i = p.det_trial_r, p.det_trial_i
    prev_a2, prev_e = p.det_trial_a2, p.det_trial_e
    p.det_iter_k = k
    p.det_trial_r = pr
    p.det_trial_i = pi
    p.det_trial_a2 = a2
    p.det_trial_e = e
    p.det_trial_ok = ok
    consecutive && rules.newton_det_guard || return (false, true)
    ok || return (true, false)
    # Phase reversal (>90°): dot <= 0
    dot = muladd(prev_r, pr, prev_i * pi)
    !(dot > 0.0) && return (true, false)
    # >4x jump/collapse (r2 < 1/16 or r2 > 16); early stop requires within 2.5x (r2 ∈ [0.16, 6.25])
    if e == prev_e
        if a2 < 0.0625 * prev_a2 || a2 > 16.0 * prev_a2
            return (true, false)
        end
        return (false, 0.16 * prev_a2 <= a2 <= 6.25 * prev_a2)
    else
        r2 = _det_ratio2(a2, e, prev_a2, prev_e)
        if r2 < 0.0625 || r2 > 16.0
            return (true, false)
        end
        return (false, 0.16 <= r2 <= 6.25)
    end
end

# Record Newton iteration k determinant and check intra-Newton stability at fixed t'.
# Zero transcendental calls: 1 FMA + 2 multiplies in the common same-exponent path.
@inline function _det_newton_step!(st, F, w::Int, k::Int, rules::RegularPathOptions)
    ok, pr, pi, a2, e = _det_raw(F, w)
    return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
end

@noinline function _det_newton_step_qr!(
        st, U::AbstractMatrix, k::Int, rules::RegularPathOptions
    )::Tuple{Bool, Bool}
    p = st.history
    proj = p === nothing ? nothing : p.qr_proj
    ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
        _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
    return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
end

@inline function _det_newton_step!(
        st, F::SolverLU, U::AbstractMatrix, w::Int, k::Int,
        rules::RegularPathOptions
    )
    if F.tag == LU_QR
        return @cold _det_newton_step_qr!(st, U, k, rules)::Tuple{Bool, Bool}
    end
    return _det_newton_step!(st, F, w, k, rules)
end

@inline function _det_newton_step!(
        st, F::Union{SolverDDLA, SolverExtLA}, U::AbstractMatrix,
        w::Int, k::Int, rules::RegularPathOptions
    )
    if F.is_qr
        p = st.history
        proj = p === nothing ? nothing : p.qr_proj
        ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
            _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
        return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
    end
    return _det_newton_step!(st, F, w, k, rules)
end

@inline function _det_newton_step!(
        st, F::Union{SplitQR, ExtQR}, U::AbstractMatrix,
        w::Int, k::Int, rules::RegularPathOptions
    )
    p = st.history
    proj = p === nothing ? nothing : p.qr_proj
    ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
        _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
    return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
end

@inline _det_newton_step!(st, F, ::AbstractMatrix, w::Int, k::Int, rules::RegularPathOptions) =
    _det_newton_step!(st, F, w, k, rules)

# Dispatch on the factorization once per batch. Bit w-1 records the pivot
# parity of lane w, including for a partially occupied batch. Use scalar
# _det_raw for products outside the safe range and for LU fallbacks.
@inline function _simd_det_split8(F::BatchSplitLU{W}) where {W}
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    p = ModelKit.ComplexVec{W}(1.0)
    odd = UInt8(0)
    @inbounds for k in 1:n
        p = p * M[k, k]
        for w in 1:W
            odd ⊻= UInt8(ipiv[w, k] != k) << (w - 1)
        end
    end
    return (p.r, p.i, odd)
end

@inline _piv3_odd_lane(piv::Array{Int, 3}, w::Int, i::Int) = @inbounds begin
    a, b, c = piv[w, 1, i], piv[w, 2, i], piv[w, 3, i]
    UInt8((a > b) ⊻ (a > c) ⊻ (b > c))
end

@inline function _batch_det_newton_typed!(
        slots, batch_ids::Vector{Int}, F::BatchSplitLU{W},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    pr8, pi8, odd8 = _simd_det_split8(F)
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w in 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        prw = pr8[w]; piw = pi8[w]
        a2 = muladd(prw, prw, piw * piw)
        if 0x1p-450 <= a2 <= 0x1p450
            neg = (odd8 & bit) != UInt8(0)
            pr = neg ? -prw : prw
            pi = neg ? -piw : piw
            hard, early = _det_newton_update_state!(slot.st, true, pr, pi, a2, 0, slot.iters + 1, rules)
        else
            ok, pr, pi, a2s, e = _det_raw_scaled(F, w)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
        end
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    return (hard_mask, early_mask)
end

@inline function _batch_det_newton_schur_finish!(
        slots, batch_ids::Vector{Int}, F,
        cr8::NTuple{W, Float64}, ci8::NTuple{W, Float64}, lr8::NTuple{W, Float64}, li8::NTuple{W, Float64},
        odd8::UInt8, fb::Vector{Bool}, c_ok::Vector{Bool}, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w in 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        cr = cr8[w]; ci = ci8[w]; lrw = lr8[w]; liw = li8[w]
        ca2 = muladd(cr, cr, ci * ci)
        la2 = muladd(lrw, lrw, liw * liw)
        if !fb[w] && c_ok[w] && 0x1p-480 <= ca2 <= 0x1p480 && 0x1p-480 <= la2 <= 0x1p480
            inv_la2 = inv(la2)
            a2 = ca2 * inv_la2
            if 0x1p-450 <= a2 <= 0x1p450
                pr = muladd(cr, lrw, ci * liw) * inv_la2
                pi = muladd(ci, lrw, -cr * liw) * inv_la2
                if (odd8 & bit) != UInt8(0)
                    pr = -pr; pi = -pi
                end
                hard, early = _det_newton_update_state!(slot.st, true, pr, pi, a2, 0, slot.iters + 1, rules)
            else
                ok, pr, pi, a2s, e = _det_raw(F, w)
                hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
            end
        else
            ok, pr, pi, a2s, e = _det_raw(F, w)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
        end
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    return (hard_mask, early_mask)
end

@inline function _batch_det_newton_typed!(
        slots, batch_ids::Vector{Int}, F::BatchSchurLU{W},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    cr8, ci8, codd8 = _simd_det_split8(F.lu)
    K = F.K
    ip_v, iq_v, piv = F.ip, F.iq, F.piv
    lp = ModelKit.ComplexVec{W}(1.0)
    lodd = UInt8(0)
    @inbounds for i in 1:K
        lp = (lp * ip_v[i]) * iq_v[i]
        for w in 1:W
            lodd ⊻= _piv3_odd_lane(piv, w, i) << (w - 1)
        end
    end
    return _batch_det_newton_schur_finish!(
        slots, batch_ids, F, cr8, ci8, lp.r, lp.i,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules
    )
end

@inline function _batch_det_newton_typed!(
        slots, batch_ids::Vector{Int}, F::BatchBlockSchurLU{W},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    cr8, ci8, codd8 = _simd_det_split8(F.lu)
    lp = ModelKit.ComplexVec{W}(1.0)
    lodd = UInt8(0)
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k in 1:l
            lp = lp * L[k, k]
            for w in 1:W
                lodd ⊻= UInt8(piv[w, k] != k) << (w - 1)
            end
        end
    end
    return _batch_det_newton_schur_finish!(
        slots, batch_ids, F, cr8, ci8, lp.r, lp.i,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules
    )
end

@inline function _batch_det_newton_typed!(
        slots, batch_ids::Vector{Int}, F::BatchConstRowSchurLU{W},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    lu = F.use_dense[] ? F.dense_lu : F.lu
    lu === nothing && return (UInt8(0), UInt8(0xff))
    return _batch_det_newton_typed!(slots, batch_ids, lu::BatchSplitLU{W}, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(
        slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w in 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        ok, pr, pi, a2, e = _det_raw(F, w)
        hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
        bit = UInt8(1) << (w - 1)
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    return (hard_mask, early_mask)
end

@noinline function _batch_det_newton_cold!(
        slots, batch_ids::Vector{Int}, A, lu8::BatchSolverLU{W},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    t = lu8.tag
    if t == BLU_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{W}, ok_vec, m, rules)
    elseif t == BLU_QR
        return A === nothing ? (UInt8(0), UInt8(0xff)) :
            _batch_det_newton_qr!(slots, batch_ids, A, ok_vec, m, rules)
    elseif t == BLU_BLOCK_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{W}, ok_vec, m, rules)
    elseif t == BLU_CONST_ROW
        return _batch_det_newton_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{W}, ok_vec, m, rules)
    elseif t == BLU_TRI_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{W}, ok_vec, m, rules)
    elseif t == BLU_BANDED
        return _batch_det_newton_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{W}, ok_vec, m, rules)
    end
    return (UInt8(0), UInt8(0xff))
end

@noinline function _batch_det_newton!(
        slots, batch_ids::Vector{Int}, A, lu8::BatchSolverLU{W},
        m::Int, rules::RegularPathOptions, reused::UInt8 = UInt8(0)
    )::Tuple{UInt8, UInt8} where {W}
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        return _batch_det_newton_typed!(slots, batch_ids, lu8.split::BatchSplitLU{W}, ok_vec, m, rules)
    elseif t == BLU_SLOT
        hard_mask = UInt8(0)
        early_mask = UInt8(0)
        @inbounds for w in 1:m
            ok_vec[w] || continue
            bit = UInt8(1) << (w - 1)
            if !iszero(reused & bit)
                early_mask |= bit
                continue
            end
            slot = slots[batch_ids[w]]
            hard, early = _det_newton_step!(slot.st, slot.lu, 1, slot.iters + 1, rules)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
        return (hard_mask, early_mask)
    else
        return @cold _batch_det_newton_cold!(
            slots, batch_ids, A, lu8, ok_vec, m, rules
        )::Tuple{UInt8, UInt8}
    end
end

@noinline function _batch_det_newton!(
        slots, batch_ids::Vector{Int}, lu8::BatchSolverLU,
        m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8}
    return _batch_det_newton!(slots, batch_ids, nothing, lu8, m, rules)
end

@noinline function _batch_det_newton!(
        slots, batch_ids::Vector{Int}, ::Any, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions, reused::UInt8 = UInt8(0)
    )::Tuple{UInt8, UInt8} where {W}
    return _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@noinline function _batch_det_newton!(
        slots, batch_ids::Vector{Int}, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions
    )::Tuple{UInt8, UInt8} where {W}
    return _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@inline function _batch_det_init_typed!(slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool}, m::Int)
    @inbounds for w in 1:m
        ok_vec[w] || continue
        ok, pr, pi, a2, e = _det_raw(F, w)
        _det_store_init!(slots[batch_ids[w]].st, ok, pr, pi, a2, e)
    end
    return nothing
end

@noinline function _batch_det_init_cold!(
        slots, batch_ids::Vector{Int}, lu8::BatchSolverLU{W},
        ok_vec::Vector{Bool}, m::Int
    ) where {W}
    t = lu8.tag
    if t == BLU_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{W}, ok_vec, m)
    elseif t == BLU_QR
        _batch_qr_anchor_all!(slots, batch_ids, lu8.qr::BatchQR{W}, ok_vec, m)
    elseif t == BLU_BLOCK_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{W}, ok_vec, m)
    elseif t == BLU_CONST_ROW
        _batch_det_init_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{W}, ok_vec, m)
    elseif t == BLU_TRI_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{W}, ok_vec, m)
    elseif t == BLU_BANDED
        _batch_det_init_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{W}, ok_vec, m)
    end
    return nothing
end

@noinline function _batch_det_init!(slots, batch_ids::Vector{Int}, lu8::BatchSolverLU{W}, m::Int) where {W}
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        _batch_det_init_typed!(slots, batch_ids, lu8.split::BatchSplitLU{W}, ok_vec, m)
    elseif t == BLU_SLOT
        @inbounds for w in 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            _det_init!(slot.st, slot.lu, 1)
        end
    else
        @cold _batch_det_init_cold!(slots, batch_ids, lu8, ok_vec, m)
    end
    return nothing
end

# =========================================================================
# Hadamard row-norm-squared recording & effective drop decomposition (n >= 5)
# Uses the exact identity:
#   Δ ln|det J| = Δ ln(|det J| / Π_i ||J_{i,:}||_2) + Σ_i δ_i,   δ_i = Δ ln||J_{i,:}||_2
# Retaining the Hadamard angle collapse plus vanishing-row outlier(s) above the
# median row drift removes smooth O(n) drift while keeping BOTH coupled folds and
# vanishing-gradient folds (A3, A4) intact at exact multiplicity m >= 1/2.
# Zero log/sqrt/allocations on the hot path; evaluated ONLY on converged steps.
# =========================================================================

@inline function _had_ensure_vec!(v::Vector{Float64}, n::Int)
    length(v) == n || resize!(v, n)
    return v
end

@inline function _had_fill_from_matrix!(
        dst::Vector{Float64}, U::AbstractMatrix{ComplexF64},
        m_eq::Int, n_var::Int = m_eq
    )
    fill!(dst, 0.0)
    @inbounds for j in 1:n_var
        for i in 1:m_eq
            z = U[i, j]
            zr, zi = real(z), imag(z)
            dst[i] = muladd(zr, zr, muladd(zi, zi, dst[i]))
        end
    end
    @inbounds for i in 1:m_eq
        s = dst[i]
        (0x1p-900 < s < 0x1p900) || return false
    end
    return true
end

@noinline function _had_fill_from_ext!(
        dst::Vector{Float64}, U::Matrix,
        m_eq::Int, n_var::Int = m_eq
    )
    fill!(dst, 0.0)
    @inbounds for j in 1:n_var
        for i in 1:m_eq
            z = ComplexF64(U[i, j])
            zr, zi = real(z), imag(z)
            dst[i] = muladd(zr, zr, muladd(zi, zi, dst[i]))
        end
    end
    @inbounds for i in 1:m_eq
        s = dst[i]
        (0x1p-900 < s < 0x1p900) || return false
    end
    return true
end

@noinline _had_fill_dd!(dst::Vector{Float64}, T::Tracker, m_eq::Int, n_var::Int)::Bool =
    _had_fill_from_ext!(dst, dd_buffer(T).U, m_eq, n_var)

@noinline _had_fill_qd!(dst::Vector{Float64}, T::Tracker, m_eq::Int, n_var::Int)::Bool =
    _had_fill_from_ext!(dst, qd_buffer(T).U, m_eq, n_var)

@inline function _had_record_scalar!(st, T, is_init::Bool = false)
    m_eq, n_var = size(T.U)
    n_var >= 5 || return nothing
    p = _regular_history!(st)
    dst = _had_ensure_vec!(is_init ? p.had_curr : p.had_trial, m_eq)
    rung = T.rung[]
    ok = if rung <= F64_DD_RESIDUAL
        _had_fill_from_matrix!(dst, T.U, m_eq, n_var)
    elseif rung == DOUBLE_DOUBLE
        @cold _had_fill_dd!(dst, T, m_eq, n_var)::Bool
    else
        @cold _had_fill_qd!(dst, T, m_eq, n_var)::Bool
    end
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

# Cold Hadamard + vanishing-row outlier decomposition (called ONLY when raw det_slope
# or r2_lo triggers; zero allocations, 1–3 log calls instead of m_rows).
# Uses max(0.0, dL_raw - sum_δ) + outlier so an improving Hadamard angle (dL_had < 0)
# can never mask a genuine vanishing-row collapse (e.g. steiner_conics_real_g1 #2894).
# For rectangular m_rows > n_var, sum_δ is weighted by n_var / m_rows so uniform
# drift J -> α J cancels exactly (Δ ln|Δ_P| = n_var ln α = (n_var/m_rows) Σ δ_i).
@noinline function _had_effective_dL(
        dL_raw::Float64, r2_prev::Vector{Float64},
        r2_next::Vector{Float64}, buf::Vector{Float64}, n_var::Int = length(r2_prev)
    )
    m_rows = length(r2_prev)
    (m_rows >= 5 && n_var >= 1 && length(r2_next) == m_rows) || return dL_raw
    length(buf) == m_rows || resize!(buf, m_rows)
    prod_q = 1.0
    e_q = 0
    q_min = Inf
    q_max = 0.0
    @inbounds for i in 1:m_rows
        a, b = r2_prev[i], r2_next[i]
        (0x1p-900 < a < 0x1p900 && 0x1p-900 < b < 0x1p900) || return dL_raw
        q = a / b
        buf[i] = q
        q < q_min && (q_min = q)
        q > q_max && (q_max = q)
        p2 = prod_q * q
        if 0x1p-450 <= p2 <= 0x1p450
            prod_q = p2
        else
            (0.0 < p2 < Inf) || return dL_raw
            ep = Base.Math.exponent(p2)
            prod_q = ldexp(p2, -ep)
            e_q += ep
        end
    end
    sum_δ = (0.5 * n_var / m_rows) * (log(prod_q) + e_q * _DET_LN2)
    dL_had = max(0.0, dL_raw - sum_δ)
    # Dimension-normalized per-variable mean collapse: preserves simultaneous all-row
    # collapses (e.g. fano #1577, x_i^2 - t = 0) at exact multiplicity m >= 1/2
    # while dividing smooth O(n_var) drift by n_var.
    dL_avg = max(0.0, dL_raw / n_var)
    # Fast skip when all row ratios lie in a tight band (guaranteed zero outlier)
    if q_max <= 1.35 * q_min
        return max(dL_had, dL_avg)
    end
    # Zero-alloc insertion sort on raw ratios q_i (ln is strictly monotonic)
    @inbounds for i in 2:m_rows
        v = buf[i]
        j = i - 1
        while j >= 1 && buf[j] > v
            buf[j + 1] = buf[j]
            j -= 1
        end
        buf[j + 1] = v
    end
    # Compare top 1-2 rows against the upper-quartile bulk (m_rows >= 8) or median (5..7)
    # so smooth O(sqrt(log m)) variation across high-n sparse rows does not false-trigger,
    # while 1-2 vanishing rows (A3, A4, steiner #2894) remain exact.
    q_ref = m_rows >= 8 ? buf[(3 * m_rows) >>> 2] : buf[(m_rows + 1) >>> 1]
    q1 = buf[m_rows]
    out1 = q1 > 1.35 * q_ref ? 0.5 * log(q1 / q_ref) : 0.0
    if out1 > 0.0
        q2 = buf[m_rows - 1]
        out2 = q2 > 1.35 * q_ref ? 0.5 * log(q2 / q_ref) : 0.0
        outlier = out1 + (out2 > 0.5 * out1 ? out2 : 0.0)
        return max(dL_had + outlier, dL_avg)
    end
    return max(dL_had, dL_avg)
end

# Pre-step exact multiplicity- and dimension-invariant log|det J| cap (runs BEFORE
# proposing h, zero wasted LU, zero log calls on ~95% of steps).
# Caps only when step > 0.78 * a_est with cap = 0.72 * a_est and algebraic multiplicity floor m >= 1/2.
function _det_step_cap(st, step::Float64, rules::RegularPathOptions)
    p = st.history
    if p === nothing || !rules.det_slope || !p.det_has_past || !p.det_has_curr || !(p.last_h > 0.0)
        p !== nothing && (p.det_cap_active = false)
        return step
    end
    p.det_cap_active = false
    # Fast zero-log exit: |det J| did not shrink by >22% on the last accepted step
    r2_drop = _det_ratio2(p.det_past_a2, p.det_past_e, p.det_curr_a2, p.det_curr_e)
    r2_drop > 1.65 || return step
    g1 = p.last_h
    # Mantissas are only rescaled outside a wide safe range. Exponents alone
    # cannot order two determinants, especially after a change of LU backend.
    r2_prev = p.det_has_slope && p.det_g_prev > 0.0 ?
        _det_ratio2(p.det_ppast_a2, p.det_ppast_e, p.det_past_a2, p.det_past_e) : 0.0
    if r2_prev > 1.0
        # Exact zero-log algebraic pre-filters before computing any logarithms:
        # 2*dL1_raw > log1p(g1 / A)  <=>  r2_drop > 1 + g1 / A, and for g1 >= g0
        # accelerating collapse (dL1_raw*g0 > 1.25*dL0_raw*g1) requires r2_drop > r2_prev.
        A = step / 0.78
        r2_drop > 1.0 + g1 / A || return step
        g0 = p.det_g_prev
        if g1 >= g0
            r2_drop > r2_prev || return step
        end
        dL1_raw = 0.5 * log(p.det_past_a2 / p.det_curr_a2) + (p.det_past_e - p.det_curr_e) * _DET_LN2
        dL1_raw > 0.25 || return step
        dL0_raw = 0.5 * log(p.det_ppast_a2 / p.det_past_a2) + (p.det_ppast_e - p.det_past_e) * _DET_LN2
        if dL0_raw > 0.0 && dL1_raw * g0 > 1.25 * dL0_raw * g1
            log_ratio_A = log1p(g1 / A)
            log_ratio_0 = log1p(g0 / (A + g1))
            # Gate Hadamard decomposition behind the raw trigger (~4% of steps instead of ~25%)
            # so healthy high-n steps pay zero row-norm log/sort cost.
            if 2.0 * dL1_raw > log_ratio_A && 2.2 * dL0_raw > log_ratio_0 && dL0_raw * log_ratio_A < dL1_raw * log_ratio_0
                n_var = length(st.x)
                dL1 = (p.had_has_curr && p.had_has_past) ?
                    min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, n_var)) : dL1_raw
                (dL1 > 0.25 && 2.0 * dL1 > log_ratio_A) || return step
                dL0 = (p.had_has_past && p.had_has_ppast) ?
                    min(dL0_raw, _had_effective_dL(dL0_raw, p.had_ppast, p.had_past, p.had_buf, n_var)) : dL0_raw
                (
                    dL0 > 0.0 && dL1 * g0 > 1.25 * dL0 * g1 && 2.2 * dL0 > log_ratio_0 &&
                        dL0 * log_ratio_A < dL1 * log_ratio_0
                ) || return step
                hi = A
                a_min = dL1 > 25.0 ? g1 * exp(-50.0) : g1 / expm1(2.0 * dL1)
                lo = min(0.5 * hi, max(a_min, 1.0e-300))
                for _ in 1:8
                    mid = sqrt(lo * hi)
                    if dL0 * log1p(g1 / mid) < dL1 * log1p(g0 / (mid + g1))
                        hi = mid
                    else
                        lo = mid
                    end
                end
                cap = 0.72 * max(a_min, sqrt(lo * hi))
                # Only flag danger for mid-path W arming when the estimated singularity
                # is genuinely imminent (<0.45*step ahead with >40% effective collapse).
                p.det_cap_active = (cap < 0.45 * step && dL1 > 0.5)
                return min(step, cap)
            end
        end
    elseif r2_drop > 148.4 || (!p.det_has_slope && r2_drop > 4.0)
        # Sudden >12x effective collapse before two positive slopes exist, or >2x effective
        # drop on step 1 (prevents doubling Δt across a close near-start pinch before slope 2).
        dL1_raw = 0.5 * log(p.det_past_a2 / p.det_curr_a2) + (p.det_past_e - p.det_curr_e) * _DET_LN2
        dL1 = (p.had_has_curr && p.had_has_past) ?
            min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, length(st.x))) : dL1_raw
        if dL1 > 2.5
            cap = 0.5 * g1
            if cap < step
                p.det_cap_active = true
                return cap
            end
        elseif !p.det_has_slope && dL1 > 0.69
            cap = 0.75 * g1
            if cap < step
                return cap
            end
        end
    end
    return step
end

# Subtract the phase change predicted from the previous step. This cancels
# steady rotation even when the two steps have different lengths.
@noinline function _det_excess_flip_cut(
        p::_RegularHistory, h::Float64,
        dot::Float64, prod_a2::Float64, r2::Float64
    )
    im1 = muladd(p.det_curr_r, p.det_trial_i, -p.det_curr_i * p.det_trial_r)
    Δθ1 = atan(im1, dot)
    c_ex = dot / sqrt(prod_a2)
    if p.det_has_past && p.last_h > 0.0 && h > 0.0
        re0 = muladd(p.det_past_r, p.det_curr_r, p.det_past_i * p.det_curr_i)
        im0 = muladd(p.det_past_r, p.det_curr_i, -p.det_past_i * p.det_curr_r)
        Δθ0 = atan(im0, re0)
        c_ex = cos(Δθ1 - (Δθ0 / p.last_h) * h)
    end
    if c_ex < -0.5
        r1 = sqrt(clamp(r2, 1.0e-16, 1.0e16))
        t = 1.0 / (1.0 + r1)
        return (clamp(0.75 * t, 0.125, 0.5), true)
    end
    return (1.0, c_ex < -0.25)
end

# Post-step determinant check and danger detection for event-driven W arming.
function _det_trial_check(
        st, h::Float64, n::Int, τ_fwd::Float64, rules::RegularPathOptions,
        tol::Float64 = 1.0e-8
    )
    p = st.history
    p === nothing && return (1.0, false)
    p.probe_keep_armed = false
    p.probe_pending_arm = false
    p.det_trial_ok && p.det_has_curr || return (1.0, false)
    r2 = _det_ratio2(p.det_trial_a2, p.det_trial_e, p.det_curr_a2, p.det_curr_e)
    dot = muladd(p.det_curr_r, p.det_trial_r, p.det_curr_i * p.det_trial_i)
    prod_a2 = p.det_curr_a2 * p.det_trial_a2
    # Near-180° direct sign flip (>166°, cos < -0.97 -> dot^2 > 0.94 * prod_a2)
    exact_flip = dot < 0.0 && (dot * dot > 0.94 * prod_a2)
    # Dimension-aware |det J| collapse trigger with Hadamard + vanishing-row filtering:
    # det_cap_active handles genuine singular approaches in any dimension n (including n=38 A3);
    # for n >= 5, raw r2 < r2_lo is confirmed by Hadamard effective collapse dL_eff > 1.2 (>3.3x)
    # so smooth O(n) drift on high-dimensional systems (e.g. four_bar n=24) does not false-arm W.
    r2_lo = n <= 4 ? 0.42 : (n <= 12 ? 0.04 : 0.0025)
    drop_danger = if r2 < r2_lo
        if n >= 5 && p.had_has_curr && p.had_has_trial
            dL_raw = -0.5 * log(max(r2, 1.0e-300))
            dL_raw > 0.45 * n || min(dL_raw, _had_effective_dL(dL_raw, p.had_curr, p.had_trial, p.had_buf, n)) > 1.2
        else
            true
        end
    else
        false
    end
    danger = p.det_cap_active || drop_danger || (_small_radius(τ_fwd, tol) && r2 < (n <= 4 ? 0.5 : 0.16))
    # A rotating equation can mask the sign change across a fold. When the
    # probe is armed, check the change relative to the previous rotation
    # even if the absolute phase change is small. The probe can miss a fold
    # when the nonlinear remainder cancels in its direction.
    if exact_flip || (p.probe_armed && p.det_has_past)
        fac, flip_danger = _det_excess_flip_cut(p, h, dot, prod_a2, r2)
        fac < 1.0 && return (fac, true)
        danger |= flip_danger
    end
    if danger && p.probe_armed
        p.probe_keep_armed = true
    end
    return (1.0, danger)
end

function _det_commit!(st, h::Float64, rules::RegularPathOptions = _REGULAR_OFF)
    p = st.history
    p === nothing && return
    if p.det_trial_ok
        if p.det_has_curr && h > 0.0
            if p.det_has_past && p.last_h > 0.0
                # Defer log computation to `_det_step_cap` (zero log calls on ~95% of accepted steps!)
                p.det_ppast_a2 = p.det_past_a2
                p.det_ppast_e = p.det_past_e
                p.det_g_prev = p.last_h
                p.det_has_slope = true
            end
            p.det_past_r = p.det_curr_r
            p.det_past_i = p.det_curr_i
            p.det_past_a2 = p.det_curr_a2
            p.det_past_e = p.det_curr_e
            p.det_has_past = true
        end
        p.det_curr_r = p.det_trial_r
        p.det_curr_i = p.det_trial_i
        p.det_curr_a2 = p.det_trial_a2
        p.det_curr_e = p.det_trial_e
        p.det_has_curr = true
        p.last_h = h
        # Rotate Hadamard row-norm-squared history by pointer swap (zero copy, zero alloc)
        if p.had_has_trial
            p.had_ppast, p.had_past, p.had_curr, p.had_trial = p.had_past, p.had_curr, p.had_trial, p.had_ppast
            p.had_has_ppast = p.had_has_past
            p.had_has_past = p.had_has_curr
            p.had_has_curr = true
        else
            p.had_has_ppast = p.had_has_past
            p.had_has_past = p.had_has_curr
            p.had_has_curr = false
        end
    end
    p.had_has_trial = false
    p.det_trial_ok = false
    p.det_iter_k = 0
    return nothing
end
