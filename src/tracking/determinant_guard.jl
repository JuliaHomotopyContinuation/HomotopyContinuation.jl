# =========================================================================
# Determinant branch guards & Hadamard row-norm-squared decomposition
# =========================================================================

@inline function _qr_factor(F)
    F isa SolverLU && F.tag == LU_QR && return F.qr::SplitQR
    (F isa SolverDDLA || F isa SolverExtLA) && F.is_qr && return F.qr
    F isa Union{SplitQR,BatchQR,ExtQR} && return F
    nothing
end

# Initialize accepted determinant history at t = 0.
@inline function _det_store_init!(st, d::_DetVal)
    p = _regular_history!(st)
    p.det_curr = d
    p.det_past = _DET_NONE
    p.det_ppast = _DET_NONE
    p.det_trial = _DET_NONE
    p.det_iter_k = 0
    p.had_has_curr = false
    p.had_has_past = false
    p.had_has_ppast = false
    p.had_has_trial = false
    nothing
end

function _det_init!(st, F, w::Int)
    Fqr = _qr_factor(F)
    if Fqr !== nothing
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        return _det_store_init!(st, _qr_anchor_from_factor!(proj, Fqr, 1))
    end
    _det_store_init!(st, _det_raw(F, w))
end

@noinline function _det_init_ext!(st, T, rung::Int)
    B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
    _det_init!(st, B.LU, 1)
end

@inline function _det_init_scalar!(st, T)
    if T.rung[] <= F64_DD_RESIDUAL
        _det_init!(st, _guard_factors!(st, T.LU, T.U), 1)
    else
        _det_init_ext!(st, T, T.rung[])
    end
end

# Re-anchor determinant history when switching LU representation (e.g. Float64
# structural Schur/BlockSchur/TriSchur/ConstRow LU <-> extended SplitDDLU/ExtendedLU)
# at the SAME accepted point x. Rescales det_curr, det_past, and det_ppast by the
# exact constant structural ratio C = det_new(x) / det_old(x) so all ratios, slopes,
# and phase differences remain strictly invariant across precision rung transitions.
@noinline function _det_reanchor!(st, F, w::Int = 1)
    p = st.history
    (p === nothing || !_det_valid(p.det_curr)) && return nothing
    if _qr_factor(F) !== nothing
        _qr_maybe_reanchor!(st, F, w)
        return nothing
    end
    d = _det_raw(F, w)
    if !_det_valid(d)
        p.det_curr = _DET_NONE
        p.det_past = _DET_NONE
        p.det_ppast = _DET_NONE
        p.det_trial = _DET_NONE
        p.det_iter_k = 0
        return nothing
    end
    _det_rescale_history!(p, d)
end

# If a batch workspace and scalar tracker select different structural LU families
# (e.g. BLU_SPLIT -> LU_BLOCK_SCHUR when g > BATCH_MAX_BLOCK_SCHUR_G), flip the static
# permutation sign of det history with zero extra factorizations.
@inline function _det_sync_handoff_sign!(st, lu8::BatchSolverLU, lu::SolverLU)
    p = st.history
    (p === nothing || !_det_valid(p.det_curr)) && return nothing
    bt, stg = lu8.tag, lu.tag
    (bt == BLU_SLOT ||
     (bt == BLU_SPLIT && stg == LU_SPLIT) ||
     (bt == BLU_QR && stg == LU_QR) ||
     (bt == BLU_SCHUR && stg == LU_SCHUR) ||
     (bt == BLU_BLOCK_SCHUR && stg == LU_BLOCK_SCHUR) ||
     (bt == BLU_CONST_ROW && stg == LU_CONST_ROW) ||
     (bt == BLU_TRI_SCHUR && stg == LU_TRI_SCHUR) ||
     (bt == BLU_BANDED && stg == LU_BANDED)) && return nothing
    _det_sync_handoff_slow!(p, lu8, lu)
end

@noinline function _det_sync_handoff_slow!(p::_RegularHistory, lu8::BatchSolverLU, lu::SolverLU)
    bt, stg = lu8.tag, lu.tag
    odd_b = bt == BLU_SCHUR ? _schur_static_odd((lu8.schur::BatchSchurLU{8}).groups, (lu8.schur::BatchSchurLU{8}).globals) :
            bt == BLU_BLOCK_SCHUR ? _block_schur_static_odd(lu8.block_schur::BatchBlockSchurLU{8}) :
            bt == BLU_TRI_SCHUR ? _tri_schur_static_odd((lu8.tri_schur::BatchTriSchurLU{8}).spec) :
            bt == BLU_BANDED ? _banded_static_odd(lu8.banded::BatchBandedLU{8}) : false
    odd_s = stg == LU_SCHUR ? _schur_static_odd((lu.schur::SchurLU).groups, (lu.schur::SchurLU).globals) :
            stg == LU_BLOCK_SCHUR ? _block_schur_static_odd(lu.block_schur::BlockSchurLU) :
            stg == LU_TRI_SCHUR ? _tri_schur_static_odd((lu.tri_schur::TriSchurLU).spec) :
            stg == LU_BANDED ? _banded_static_odd(lu.banded::BandedLU) : false
    if bt == BLU_CONST_ROW || stg == LU_CONST_ROW
        p.det_curr = _DET_NONE
        p.det_past = _DET_NONE
        p.det_ppast = _DET_NONE
        p.det_trial = _DET_NONE
        p.det_iter_k = 0
    elseif odd_b != odd_s
        p.det_curr = _det_neg(p.det_curr)
        _det_valid(p.det_past) && (p.det_past = _det_neg(p.det_past))
        _det_valid(p.det_trial) && (p.det_trial = _det_neg(p.det_trial))
    end
    nothing
end

@inline function _det_unstable_for_chord(st)
    p = st.history
    p === nothing && return false
    _det_valid(p.det_trial) && _det_valid(p.det_curr) || return false
    r2 = _det_ratio2(p.det_trial, p.det_curr)
    (r2 < 0.5 || r2 > 2.0) && return true
    dot = muladd(p.det_curr.r, p.det_trial.r, p.det_curr.i * p.det_trial.i)
    dot <= 0.0 || dot * dot < 0.25 * p.det_curr.a2 * p.det_trial.a2
end

@inline function _det_newton_update_state!(st, d::_DetVal, k::Int, rules::RegularPathOptions)
    p = _regular_history!(st)
    consecutive = k > 1 && p.det_iter_k == k - 1
    prev = p.det_trial
    p.det_iter_k = k
    p.det_trial = d
    consecutive && rules.branch_guards || return (false, true)
    _det_valid(d) && _det_valid(prev) || return (true, false)
    # Phase reversal (>90°): dot <= 0
    dot = muladd(prev.r, d.r, prev.i * d.i)
    !(dot > 0.0) && return (true, false)
    # >4x jump/collapse (r2 < 1/16 or r2 > 16); early stop requires within 2.5x (r2 ∈ [0.16, 6.25])
    if d.e == prev.e
        if d.a2 < 0.0625 * prev.a2 || d.a2 > 16.0 * prev.a2
            return (true, false)
        end
        return (false, 0.16 * prev.a2 <= d.a2 <= 6.25 * prev.a2)
    end
    r2 = _det_ratio2(d, prev)
    if r2 < 0.0625 || r2 > 16.0
        return (true, false)
    end
    (false, 0.16 <= r2 <= 6.25)
end

# Record Newton iteration k determinant and check intra-Newton stability at fixed t'.
# Zero transcendental calls: 1 FMA + 2 multiplies in the common same-exponent path.
@inline _det_newton_step!(st, F, w::Int, k::Int, rules::RegularPathOptions) =
    _det_newton_update_state!(st, _det_raw(F, w), k, rules)

@inline function _det_newton_step!(st, F, U::AbstractMatrix, w::Int, k::Int,
        rules::RegularPathOptions)
    if _qr_factor(F) !== nothing
        p = st.history
        proj = p === nothing ? nothing : p.qr_proj
        d = (proj !== nothing && proj.valid) ? _qr_det_eval_mat!(proj, U) : _DET_NONE
        return _det_newton_update_state!(st, d, k, rules)
    end
    _det_newton_step!(st, F, w, k, rules)
end

# Fast 8-wide SIMD determinant product for BatchSplitLU{8}, BatchSchurLU{8},
# BatchBlockSchurLU{8}, and BatchConstRowSchurLU{8}: tracks a branchless per-step
# range bitmask `safe::UInt8` so subnormal/overflow intermediate products fall back
# cleanly to `_det_raw_scaled` on affected lanes.
@inline function _simd_safe_mask(p::ModelKit.ComplexVec8)::UInt8
    r, im = p.r, p.i
    m1 = abs(r[1]) + abs(im[1]); m2 = abs(r[2]) + abs(im[2])
    m3 = abs(r[3]) + abs(im[3]); m4 = abs(r[4]) + abs(im[4])
    m5 = abs(r[5]) + abs(im[5]); m6 = abs(r[6]) + abs(im[6])
    m7 = abs(r[7]) + abs(im[7]); m8 = abs(r[8]) + abs(im[8])
    (UInt8(0x1p-220 <= m1 <= 0x1p220)) |
    (UInt8(0x1p-220 <= m2 <= 0x1p220) << 1) |
    (UInt8(0x1p-220 <= m3 <= 0x1p220) << 2) |
    (UInt8(0x1p-220 <= m4 <= 0x1p220) << 3) |
    (UInt8(0x1p-220 <= m5 <= 0x1p220) << 4) |
    (UInt8(0x1p-220 <= m6 <= 0x1p220) << 5) |
    (UInt8(0x1p-220 <= m7 <= 0x1p220) << 6) |
    (UInt8(0x1p-220 <= m8 <= 0x1p220) << 7)
end

@inline function _simd_det_split8(F::BatchSplitLU{8})
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    p = ModelKit.ComplexVec8(1.0)
    odd = UInt8(0)
    safe = UInt8(0xff)
    @inbounds for k = 1:n
        p = p * M[k, k]
        safe &= _simd_safe_mask(p)
        odd ⊻= (UInt8(ipiv[1, k] != k)) |
               (UInt8(ipiv[2, k] != k) << 1) |
               (UInt8(ipiv[3, k] != k) << 2) |
               (UInt8(ipiv[4, k] != k) << 3) |
               (UInt8(ipiv[5, k] != k) << 4) |
               (UInt8(ipiv[6, k] != k) << 5) |
               (UInt8(ipiv[7, k] != k) << 6) |
               (UInt8(ipiv[8, k] != k) << 7)
    end
    (p.r, p.i, odd, safe)
end

@inline _piv3_odd_lane(piv::Array{Int,3}, w::Int, i::Int) = @inbounds begin
    a, b, c = piv[w, 1, i], piv[w, 2, i], piv[w, 3, i]
    UInt8((a > b) ⊻ (a > c) ⊻ (b > c))
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchSplitLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    pr8, pi8, odd8, safe8 = _simd_det_split8(F)
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        d = _det_finish_fast(pr8[w], pi8[w], (safe8 & bit) != UInt8(0), (odd8 & bit) != UInt8(0))
        _det_valid(d) || (d = _det_raw_scaled(F, w))
        hard, early = _det_newton_update_state!(slot.st, d, slot.iters + 1, rules)
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@inline function _batch_det_newton_schur_finish!(slots, batch_ids::Vector{Int}, F,
        cr8::NTuple{8,Float64}, ci8::NTuple{8,Float64}, csafe::UInt8,
        lr8::NTuple{8,Float64}, li8::NTuple{8,Float64}, lsafe::UInt8,
        odd8::UInt8, fb::Vector{Bool}, c_ok::Vector{Bool}, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    both_safe = csafe & lsafe
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        d = _DET_NONE
        if !fb[w] && c_ok[w] && (both_safe & bit) != UInt8(0)
            c = _det_finish_fast(cr8[w], ci8[w], true, false)
            l = _det_finish_fast(lr8[w], li8[w], true, false)
            if _det_valid(c) && _det_valid(l)
                d = _det_div_raw(c, l, (odd8 & bit) != UInt8(0))
            end
        end
        _det_valid(d) || (d = _det_raw(F, w))
        hard, early = _det_newton_update_state!(slot.st, d, slot.iters + 1, rules)
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    cr8, ci8, codd8, csafe = _simd_det_split8(F.lu)
    ip_v, iq_v, piv = F.ip, F.iq, F.piv
    lp = ModelKit.ComplexVec8(1.0)
    lodd = UInt8(0)
    lsafe = UInt8(0xff)
    @inbounds for i = 1:F.K
        lp = lp * ip_v[i]
        lsafe &= _simd_safe_mask(lp)
        lp = lp * iq_v[i]
        lsafe &= _simd_safe_mask(lp)
        lodd ⊻= _piv3_odd_lane(piv, 1, i) |
                (_piv3_odd_lane(piv, 2, i) << 1) |
                (_piv3_odd_lane(piv, 3, i) << 2) |
                (_piv3_odd_lane(piv, 4, i) << 3) |
                (_piv3_odd_lane(piv, 5, i) << 4) |
                (_piv3_odd_lane(piv, 6, i) << 5) |
                (_piv3_odd_lane(piv, 7, i) << 6) |
                (_piv3_odd_lane(piv, 8, i) << 7)
    end
    _batch_det_newton_schur_finish!(slots, batch_ids, F, cr8, ci8, csafe, lp.r, lp.i, lsafe,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchBlockSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    cr8, ci8, codd8, csafe = _simd_det_split8(F.lu)
    lp = ModelKit.ComplexVec8(1.0)
    lodd = UInt8(0)
    lsafe = UInt8(0xff)
    @inbounds for blk in F.blocks
        L, piv = blk.L, blk.piv
        for k = 1:length(blk.lcols)
            lp = lp * L[k, k]
            lsafe &= _simd_safe_mask(lp)
            lodd ⊻= (UInt8(piv[1, k] != k)) |
                    (UInt8(piv[2, k] != k) << 1) |
                    (UInt8(piv[3, k] != k) << 2) |
                    (UInt8(piv[4, k] != k) << 3) |
                    (UInt8(piv[5, k] != k) << 4) |
                    (UInt8(piv[6, k] != k) << 5) |
                    (UInt8(piv[7, k] != k) << 6) |
                    (UInt8(piv[8, k] != k) << 7)
        end
    end
    _batch_det_newton_schur_finish!(slots, batch_ids, F, cr8, ci8, csafe, lp.r, lp.i, lsafe,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchConstRowSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    lu = F.use_dense[] ? F.dense_lu : F.lu
    lu === nothing && return (UInt8(0), UInt8(0xff))
    _batch_det_newton_typed!(slots, batch_ids, lu::BatchSplitLU{8}, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        hard, early = _det_newton_update_state!(slot.st, _det_raw(F, w), slot.iters + 1, rules)
        bit = UInt8(1) << (w - 1)
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, A, lu8::BatchSolverLU,
        m::Int, rules::RegularPathOptions, reused::UInt8 = UInt8(0))::Tuple{UInt8,UInt8}
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        return _batch_det_newton_typed!(slots, batch_ids, lu8.split::BatchSplitLU{8}, ok_vec, m, rules)
    elseif t == BLU_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_BLOCK_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_CONST_ROW
        return _batch_det_newton_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_TRI_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_BANDED
        return _batch_det_newton_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{8}, ok_vec, m, rules)
    elseif t == BLU_QR
        return A === nothing ? (UInt8(0), UInt8(0xff)) :
            _batch_det_newton_qr!(slots, batch_ids, A, ok_vec, m, rules)
    elseif t == BLU_SLOT
        hard_mask = UInt8(0)
        early_mask = UInt8(0)
        @inbounds for w = 1:m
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
    end
    (UInt8(0), UInt8(0xff))
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, lu8::BatchSolverLU,
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    _batch_det_newton!(slots, batch_ids, nothing, lu8, m, rules)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, ::Any, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions, reused::UInt8 = UInt8(0))::Tuple{UInt8,UInt8} where {W}
    _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8} where {W}
    _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@inline function _batch_det_init_typed!(slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool}, m::Int)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        _det_store_init!(slots[batch_ids[w]].st, _det_raw(F, w))
    end
    nothing
end

@noinline function _batch_det_init!(slots, batch_ids::Vector{Int}, lu8::BatchSolverLU, m::Int)
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        _batch_det_init_typed!(slots, batch_ids, lu8.split::BatchSplitLU{8}, ok_vec, m)
    elseif t == BLU_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{8}, ok_vec, m)
    elseif t == BLU_BLOCK_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{8}, ok_vec, m)
    elseif t == BLU_CONST_ROW
        _batch_det_init_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{8}, ok_vec, m)
    elseif t == BLU_TRI_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{8}, ok_vec, m)
    elseif t == BLU_BANDED
        _batch_det_init_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{8}, ok_vec, m)
    elseif t == BLU_QR
        _batch_qr_anchor_all!(slots, batch_ids, lu8.qr::BatchQR{8}, ok_vec, m)
    elseif t == BLU_SLOT
        @inbounds for w = 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            _det_init!(slot.st, slot.lu, 1)
        end
    end
    nothing
end

# =========================================================================
# Hadamard row-norm-squared recording & effective drop decomposition (n >= 5)
# Uses the exact identity:
#   Δ ln|det J| = Δ ln(|det J| / Π_i ||J_{i,:}||_2) + Σ_i δ_i,   δ_i = Δ ln||J_{i,:}||_2
# Retaining the Hadamard angle collapse plus the worst vanishing-row collapse above
# the Q1 bulk (clamped at 1.0) removes smooth O(n) drift while keeping coupled folds,
# single vanishing-row folds, and k-of-m simultaneous vanishing-row folds intact for
# all k ∈ 1..m (k <= 0.75m via Q1; k > 0.75m via dL_avg).
# =========================================================================

@inline function _had_ensure_vec!(v::Vector{Float64}, n::Int)
    length(v) == n || resize!(v, n)
    v
end

@inline function _had_fill_from_matrix!(dst::Vector{Float64}, U::AbstractMatrix,
        m_eq::Int, n_var::Int = m_eq)
    fill!(dst, 0.0)
    @inbounds for j = 1:n_var, i = 1:m_eq
        z = ComplexF64(U[i, j])
        zr, zi = real(z), imag(z)
        dst[i] = muladd(zr, zr, muladd(zi, zi, dst[i]))
    end
    @inbounds for i = 1:m_eq
        s = dst[i]
        (0x1p-900 < s < 0x1p900) || return false
    end
    true
end

@inline function _had_record_scalar!(st, T, is_init::Bool = false)
    m_eq, n_var = size(T.U)
    n_var >= 5 || return nothing
    p = _regular_history!(st)
    dst = _had_ensure_vec!(is_init ? p.had_curr : p.had_trial, m_eq)
    rung = T.rung[]
    ok = if rung <= F64_DD_RESIDUAL
        _had_fill_from_matrix!(dst, T.U, m_eq, n_var)
    else
        B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
        _had_fill_from_matrix!(dst, B.U, m_eq, n_var)
    end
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

@noinline function _had_effective_dL(dL_raw::Float64, r2_prev::Vector{Float64},
        r2_next::Vector{Float64}, buf::Vector{Float64}, n_var::Int = length(r2_prev))
    m_rows = length(r2_prev)
    (m_rows >= 5 && n_var >= 1 && length(r2_next) == m_rows) || return dL_raw
    length(buf) == m_rows || resize!(buf, m_rows)
    prod_q = 1.0
    e_q = 0
    q_min = Inf
    q_max = 0.0
    @inbounds for i = 1:m_rows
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
    dL_avg = max(0.0, dL_raw / n_var)
    q_max <= 1.35 * q_min && return max(dL_had, dL_avg)
    # Zero-alloc insertion sort on raw ratios q_i (ln is strictly monotonic)
    @inbounds for i = 2:m_rows
        v = buf[i]
        j = i - 1
        while j >= 1 && buf[j] > v
            buf[j + 1] = buf[j]
            j -= 1
        end
        buf[j + 1] = v
    end
    # Q1 baseline (clamped >= 1.0 so growing rows cannot inflate the ratio) stays
    # immune both to up to 25% constant linear-slice equations and to up to 75%
    # simultaneously vanishing rows; >75% vanishing rows are covered by dL_avg.
    q_base = max(1.0, buf[(m_rows + 3) >>> 2])
    dL_row = q_max > 1.35 * q_base ? 0.5 * log(q_max / q_base) : 0.0
    max(dL_had + dL_row, dL_avg)
end

# Pre-step multiplicity- and dimension-invariant log|det J| cap (runs BEFORE
# proposing h, zero wasted LU, zero log calls on ~95% of steps).
function _det_step_cap(st, step::Float64, rules::RegularPathOptions, in_main::Bool = true)
    p = st.history
    (p === nothing || !rules.branch_guards || !_det_valid(p.det_past) ||
     !_det_valid(p.det_curr) || !(p.last_h > 0.0)) && return step
    # Fast zero-log exit when |det J| did not shrink noticeably on the last accepted step.
    # Keep a low floor (1.02) here so a small previous step g1 ≪ step still reaches the
    # exact scale-invariant filter `r2_drop > 1.0 + g1 / A` below.
    r2_drop = _det_ratio2(p.det_past, p.det_curr)
    r2_drop > 1.02 || return step
    g1 = p.last_h
    # Require bounded step-ratio g1 <= 4 * prev_h so a tiny prior crawl step cannot
    # produce a noisy slope dL0/g0 that masks a genuine >2× single-step collapse.
    has_prev = _det_valid(p.det_ppast) && p.prev_h > 0.0 && g1 <= 4.0 * p.prev_h
    r2_prev = has_prev ? _det_ratio2(p.det_ppast, p.det_past) : 0.0
    if r2_prev > 1.0
        # Exact zero-log algebraic pre-filters before computing any logarithms:
        # 2*dL1_raw > log1p(g1 / A)  <=>  r2_drop > 1 + g1 / A.
        A = step / 0.78
        r2_drop > 1.0 + g1 / A || return step
        g0 = p.prev_h
        if g1 >= g0
            r2_drop > r2_prev || return step
        end
        dL_min = step > 2.0 * g1 ? 0.01 : 0.25
        dL1_raw = 0.5 * log(p.det_past.a2 / p.det_curr.a2) + (p.det_past.e - p.det_curr.e) * _DET_LN2
        dL1_raw > dL_min || return step
        dL0_raw = 0.5 * log(p.det_ppast.a2 / p.det_past.a2) + (p.det_ppast.e - p.det_past.e) * _DET_LN2
        if dL0_raw > 0.0 && dL1_raw * g0 > 1.25 * dL0_raw * g1
            log_ratio_A = log1p(g1 / A)
            log_ratio_0 = log1p(g0 / (A + g1))
            if 2.0 * dL1_raw > log_ratio_A && 2.2 * dL0_raw > log_ratio_0 && dL0_raw * log_ratio_A < dL1_raw * log_ratio_0
                n_var = length(st.x)
                dL1 = (p.had_has_curr && p.had_has_past) ?
                    min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, n_var)) : dL1_raw
                (dL1 > dL_min && 2.0 * dL1 > log_ratio_A) || return step
                dL0 = (p.had_has_past && p.had_has_ppast) ?
                    min(dL0_raw, _had_effective_dL(dL0_raw, p.had_ppast, p.had_past, p.had_buf, n_var)) : dL0_raw
                (dL0 > 0.0 && dL1 * g0 > 1.25 * dL0 * g1 && 2.2 * dL0 > log_ratio_0 &&
                    dL0 * log_ratio_A < dL1 * log_ratio_0) || return step
                hi = A
                a_min = dL1 > 25.0 ? g1 * exp(-50.0) : g1 / expm1(2.0 * dL1)
                lo = min(0.5 * hi, max(a_min, 1e-300))
                for _ = 1:8
                    mid = sqrt(lo * hi)
                    if dL0 * log1p(g1 / mid) < dL1 * log1p(g0 / (mid + g1))
                        hi = mid
                    else
                        lo = mid
                    end
                end
                a_est = max(a_min, sqrt(lo * hi))
                # Bound predicted per-step |det J| drop to <= e^1.4 (~4x) for high-order
                # branch points (m > 2.2, e.g. α = 3/2 with m = 3) while keeping 0.72 * a_est
                # for lower-order singularities and endgame rays.
                m_est = dL1 / log1p(g1 / a_est)
                frac = m_est > 2.2 ? min(0.72, -expm1(-1.4 / m_est)) : 0.72
                return min(step, frac * a_est)
            end
        end
    elseif r2_drop > 4.0
        # Step 1 (no prior slope), post-maximum, or sudden >2× effective collapse after a
        # tiny prior step (g1 > 4 g0): power-law distance estimate a = g1 / (e^{dL1} - 1).
        dL1_raw = 0.5 * log(p.det_past.a2 / p.det_curr.a2) + (p.det_past.e - p.det_curr.e) * _DET_LN2
        dL1 = (p.had_has_curr && p.had_has_past) ?
            min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, length(st.x))) : dL1_raw
        if dL1 > 0.69
            cap = in_main ? 0.72 * (dL1 > 25.0 ? g1 * exp(-25.0) : g1 / expm1(dL1)) : 0.75 * g1
            return min(step, cap)
        end
    end
    step
end

# Cold on-demand excess-phase check: called ONLY on the <1% of steps where
# det(J) rotates past 90° (`dot < 0`). Cancels steady complex rotation (`A6`)
# while catching fold flips (>120° excess) even under strong complex phase drift.
@noinline function _det_excess_flip_cut(p::_RegularHistory, h::Float64,
        dot::Float64, prod_a2::Float64, r2::Float64)
    cut = if _det_valid(p.det_past) && p.last_h > 0.0 && h > 0.0 && h <= 4.0 * p.last_h
        re0 = muladd(p.det_past.r, p.det_curr.r, p.det_past.i * p.det_curr.i)
        im0 = muladd(p.det_past.r, p.det_curr.i, -p.det_past.i * p.det_curr.r)
        θ_pred = atan(im0, re0) * (h / p.last_h)
        if abs(θ_pred) <= 2.5
            im1 = muladd(p.det_curr.r, p.det_trial.i, -p.det_curr.i * p.det_trial.r)
            cos(atan(im1, dot) - θ_pred) < -0.88
        else
            dot * dot > 0.94 * prod_a2
        end
    else
        # Without a prior step slope (e.g. step 1 of a Cauchy chord), require a near-180°
        # raw reversal (>166°, cos < -0.97) to avoid false rejections on smooth complex loops.
        dot * dot > 0.94 * prod_a2
    end
    if cut
        r1 = sqrt(clamp(r2, 1e-16, 1e16))
        return clamp(0.75 / (1.0 + r1), 0.125, 0.5)
    end
    1.0
end

# Cold on-demand severe single-step determinant collapse check: called ONLY when
# |det J| drops >3000× in one step (`r2 < 1e-7`, e.g. landing directly on a pinch).
# Hadamard removes smooth O(n) drift on high-dimensional systems.
@noinline function _det_collapse_cut(p::_RegularHistory, n_var::Int)
    r2 = _det_ratio2(p.det_trial, p.det_curr)
    dL_raw = -0.5 * log(max(r2, 1e-300))
    dL = (n_var >= 5 && p.had_has_curr && p.had_has_trial) ?
        min(dL_raw, _had_effective_dL(dL_raw, p.had_curr, p.had_trial, p.had_buf, n_var)) : dL_raw
    dL > 8.0 ? 0.5 : 1.0
end

# Post-step determinant check: catches excess phase sign flips (>148° excess)
# and catastrophic >3000× effective single-step collapses. One FMA + one multiply on 99%+ of steps.
function _det_trial_check(st, h::Float64, n_var::Int = length(st.x))
    p = st.history
    p === nothing && return 1.0
    _det_valid(p.det_trial) && _det_valid(p.det_curr) || return 1.0
    dot = muladd(p.det_curr.r, p.det_trial.r, p.det_curr.i * p.det_trial.i)
    if dot < 0.0
        fac = _det_excess_flip_cut(p, h, dot, p.det_curr.a2 * p.det_trial.a2,
            _det_ratio2(p.det_trial, p.det_curr))
        fac < 1.0 && return fac
    end
    big_drop = p.det_trial.e == p.det_curr.e ?
        (p.det_trial.a2 < 1e-7 * p.det_curr.a2) :
        (_det_ratio2(p.det_trial, p.det_curr) < 1e-7)
    big_drop ? _det_collapse_cut(p, n_var) : 1.0
end

function _det_commit!(st, h::Float64)
    p = st.history
    p === nothing && return
    if _det_valid(p.det_trial)
        if _det_valid(p.det_curr) && h > 0.0
            if _det_valid(p.det_past) && p.last_h > 0.0
                p.det_ppast = p.det_past
                p.prev_h = p.last_h
            end
            p.det_past = p.det_curr
        end
        p.det_curr = p.det_trial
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
    p.det_trial = _DET_NONE
    p.det_iter_k = 0
    nothing
end
