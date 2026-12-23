# =========================================================================
# Anchored Plücker complex determinant for rectangular QR tracking (m > n)
# At an anchor t_a where equilibrated QR gives D_r(t_a) J(t_a) = Q_a R_a,
# define the fixed n × m projection P = Q_a^* D_r(t_a) and
#   Δ_P(x, t) = det(Q_a^* (D_r(t_a) J(x, t))) ∈ ℂ.
# By Cauchy–Binet, Δ_P is the Plücker pairing ⟨q₁∧⋯∧qₙ, (D_r J)₁∧⋯∧(D_r J)ₙ⟩:
# holomorphic in (x, t) between re-anchors, immune to power-of-2 row-equilibration
# jumps, flips by exact -1 across folds, vanishes to exact multiplicity m >= 1/2
# for both coupled and vanishing-row folds, and re-anchors seamlessly on accepted
# steps when im J(t) rotates in Gr(n, ℂ^m) or row scales drift.
# =========================================================================

@inline function _qr_proj!(st, m::Int, n::Int)::_QRDetProj
    p = _regular_history!(st)
    q = p.qr_proj
    if q === nothing || q.m != m || q.n != n
        q = _QRDetProj(m, n)
        p.qr_proj = q
    end
    q
end

@inline function _qr_diag_accum(p::Float64, e::Int, v::Float64)
    av = abs(v)
    if !(0x1p-100 <= av <= 0x1p100)
        (0.0 < av < Inf) || return (0.0, typemin(Int))
        ev = Base.Math.exponent(av)
        v = ldexp(v, -ev)
        e += ev
    end
    p *= v
    ap = abs(p)
    if !(0x1p-100 <= ap <= 0x1p100)
        (0.0 < ap < Inf) || return (0.0, typemin(Int))
        ep = Base.Math.exponent(ap)
        p = ldexp(p, -ep)
        e += ep
    end
    (p, e)
end

@inline function _qr_diag_finish(p::Float64, e::Int)::_DetVal
    e == typemin(Int) && return _DET_NONE
    a2 = p * p
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return _DET_NONE
        ep = Base.Math.exponent(abs(p))
        p = ldexp(p, -ep)
        a2 = p * p
        e += ep
    end
    _DetVal(p, 0.0, a2, e)
end

@inline function _qr_diag_det_raw(F::SplitQR, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    R = F.re
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, R[k, k])
    end
    _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::BatchQR{W}, w::Int)::_DetVal where {W}
    F.nonsingular[w] || return _DET_NONE
    M = F.M
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, M[k, k].r[w])
    end
    _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::ExtQR, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    mat = F.mat
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, Float64(real(_ext_get(mat, k, k))))
    end
    _qr_diag_finish(p, e)
end

@inline _row_scale_exp(sc::Float64) = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::SplitQR, w::Int = 1)
    rs_src, rse = F.row_scale, proj.rs_exp
    esum = mdiff = 0
    @inbounds for i = 1:F.m
        ei = _row_scale_exp(rs_src[i])
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::BatchQR{W}, w::Int) where {W}
    rs_src, rse = F.row_scale, proj.rs_exp
    esum = mdiff = 0
    @inbounds for i = 1:F.m
        ei = _row_scale_exp(rs_src[w, i])
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::ExtQR, w::Int = 1)
    rsh, rse = F.row_shift, proj.rs_exp
    esum = mdiff = 0
    @inbounds for i = 1:F.m
        ei = rsh[i]
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@inline function _qr_store_q_row!(Qr::Matrix{Float64}, Qi::Matrix{Float64},
        br::Vector{Float64}, bi::Vector{Float64}, j::Int, m::Int)
    @inbounds for i = 1:m
        Qr[j, i] = br[i]
        Qi[j, i] = -bi[i]
    end
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::SplitQR, w::Int = 1)::_DetVal
    F.nonsingular[] || (proj.valid = false; return _DET_NONE)
    m, n = F.m, F.n
    R, I, τr, τi, rs_src = F.re, F.im, F.τr, F.τi, F.row_scale
    Qr, Qi, br, bi, rs, rse = proj.Qr, proj.Qi, proj.br, proj.bi, proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        sc = rs_src[i]
        rs[i] = sc
        ei = _row_scale_exp(sc)
        rse[i] = ei
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            _qr_apply_vec!(R, I, br, bi, k, m, τr[k], -τi[k])
        end
        _qr_store_q_row!(Qr, Qi, br, bi, j, m)
    end
    proj.valid = true
    _qr_diag_det_raw(F, 1)
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::BatchQR{W}, w::Int)::_DetVal where {W}
    F.nonsingular[w] || (proj.valid = false; return _DET_NONE)
    m, n = F.m, F.n
    raw = reinterpret(reshape, Float64, F.M)
    raw_tau = reinterpret(reshape, Float64, F.τ)
    rs_src = F.row_scale
    wi = W + w
    Qr, Qi, br, bi, rs, rse = proj.Qr, proj.Qi, proj.br, proj.bi, proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        sc = rs_src[w, i]
        rs[i] = sc
        ei = _row_scale_exp(sc)
        rse[i] = ei
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            tk_r, tk_i = raw_tau[w, k], -raw_tau[wi, k]
            sr, si = br[k], bi[k]
            for i = (k + 1):m
                ur, ui = raw[w, i, k], raw[wi, i, k]
                vr, vi = br[i], bi[i]
                sr = muladd(ur, vr, muladd( ui, vi, sr))
                si = muladd(ur, vi, muladd(-ui, vr, si))
            end
            wr = muladd(tk_r, sr, -tk_i * si)
            wi_v = muladd(tk_r, si, tk_i * sr)
            br[k] -= wr; bi[k] -= wi_v
            for i = (k + 1):m
                ur, ui = raw[w, i, k], raw[wi, i, k]
                br[i] = muladd(-ur, wr, muladd( ui, wi_v, br[i]))
                bi[i] = muladd(-ur, wi_v, muladd(-ui, wr, bi[i]))
            end
        end
        _qr_store_q_row!(Qr, Qi, br, bi, j, m)
    end
    proj.valid = true
    _qr_diag_det_raw(F, w)
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::ExtQR, w::Int = 1)::_DetVal
    F.nonsingular[] || (proj.valid = false; return _DET_NONE)
    m, n = F.m, F.n
    mat, τ, rsh = F.mat, F.τ, F.row_shift
    Qr, Qi, br, bi, rs, rse = proj.Qr, proj.Qi, proj.br, proj.bi, proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        ei = rsh[i]
        rse[i] = ei
        rs[i] = ldexp(1.0, ei)
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            tk = ComplexF64(τ[k])
            tk_r, tk_i = real(tk), -imag(tk)
            sr, si = br[k], bi[k]
            for i = (k + 1):m
                uk = ComplexF64(_ext_get(mat, i, k))
                ur, ui = real(uk), imag(uk)
                vr, vi = br[i], bi[i]
                sr = muladd(ur, vr, muladd( ui, vi, sr))
                si = muladd(ur, vi, muladd(-ui, vr, si))
            end
            wr = muladd(tk_r, sr, -tk_i * si)
            wi_v = muladd(tk_r, si, tk_i * sr)
            br[k] -= wr; bi[k] -= wi_v
            for i = (k + 1):m
                uk = ComplexF64(_ext_get(mat, i, k))
                ur, ui = real(uk), imag(uk)
                br[i] = muladd(-ur, wr, muladd( ui, wi_v, br[i]))
                bi[i] = muladd(-ur, wi_v, muladd(-ui, wr, bi[i]))
            end
        end
        _qr_store_q_row!(Qr, Qi, br, bi, j, m)
    end
    proj.valid = true
    _qr_diag_det_raw(F, 1)
end

@inline function _qr_proj_accum!(Mr::Matrix{Float64}, Mi::Matrix{Float64},
        Qr::Matrix{Float64}, Qi::Matrix{Float64}, n::Int, i::Int, c::Int, ur::Float64, ui::Float64)
    @inbounds @simd ivdep for j = 1:n
        qr = Qr[j, i]; qi = Qi[j, i]
        Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
        Mi[j, c] = muladd(qr, ui, muladd( qi, ur, Mi[j, c]))
    end
end

@inline function _qr_proj_det_finish!(proj::_QRDetProj)::_DetVal
    n = proj.n
    Mr, Mi, M = proj.Mr, proj.Mi, proj.M
    @inbounds for c = 1:n, j = 1:n
        M[j, c] = ComplexF64(Mr[j, c], Mi[j, c])
    end
    factorize!(proj.lu, M)
    _det_raw(proj.lu, 1)
end

@noinline function _qr_det_eval_mat!(proj::_QRDetProj, U::AbstractMatrix)::_DetVal
    proj.valid || return _DET_NONE
    m, n = proj.m, proj.n
    Qr, Qi, rs, Mr, Mi = proj.Qr, proj.Qi, proj.rs, proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    @inbounds for c = 1:n, i = 1:m
        z = ComplexF64(U[i, c])
        ur, ui = real(z), imag(z)
        (ur == 0.0 && ui == 0.0) && continue
        sc = rs[i]
        _qr_proj_accum!(Mr, Mi, Qr, Qi, n, i, c, ur * sc, ui * sc)
    end
    _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_tape!(proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int)
    m, n = proj.m, proj.n
    Qr, Qi, rs, Mr, Mi = proj.Qr, proj.Qi, proj.rs, proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for i = 1:m
        sc = rs[i]
        for idx = Int(rp[i]):(Int(rp[i + 1]) - 1)
            k = Int(si[idx])
            _qr_proj_accum!(Mr, Mi, Qr, Qi, n, i, Int(ci[idx]), raw_t[w, k] * sc, raw_t[wi, k] * sc)
        end
    end
    nothing
end

@inline function _qr_det_eval_tape!(proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int)::_DetVal
    proj.valid || return _DET_NONE
    _qr_proj_mul_tape!(proj, raw_t, rp, ci, si, w, width)
    _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)
    m, n = proj.m, proj.n
    Qr, Qi, rs, Mr, Mi = proj.Qr, proj.Qi, proj.rs, proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for c = 1:n, i = 1:m
        ur, ui = raw_U[w, i, c], raw_U[wi, i, c]
        (ur == 0.0 && ui == 0.0) && continue
        sc = rs[i]
        _qr_proj_accum!(Mr, Mi, Qr, Qi, n, i, c, ur * sc, ui * sc)
    end
    nothing
end

@inline function _qr_det_eval_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)::_DetVal
    proj.valid || return _DET_NONE
    _qr_proj_mul_U8!(proj, raw_U, w, width)
    _qr_proj_det_finish!(proj)
end

@inline function _det_rescale_history!(p::_RegularHistory, d_new::_DetVal)
    c = _det_div_raw(d_new, p.det_curr, false)
    if _det_valid(c)
        if _det_valid(p.det_past)
            pr, pi, ep = _det_scale_accum(p.det_past.r, p.det_past.i, p.det_past.e + c.e, c.r, c.i)
            p.det_past = _det_norm_raw(pr, pi, ep, false)
            _det_valid(p.det_past) || (p.det_ppast = _DET_NONE)
        end
        if _det_valid(p.det_ppast)
            ppr, _, epp = _det_scale_accum(sqrt(p.det_ppast.a2), 0.0, p.det_ppast.e + c.e, sqrt(c.a2), 0.0)
            p.det_ppast = _det_norm_raw(ppr, 0.0, epp, false)
        end
    else
        p.det_past = _DET_NONE
        p.det_ppast = _DET_NONE
    end
    p.det_curr = d_new
    p.det_trial = _DET_NONE
    p.det_iter_k = 0
    nothing
end

@noinline function _qr_maybe_reanchor!(st, F::Union{SplitQR,BatchQR,ExtQR}, w::Int = 1)
    p = st.history
    (p === nothing || !_det_valid(p.det_curr)) && return nothing
    proj = p.qr_proj
    if proj === nothing || !proj.valid
        proj = _qr_proj!(st, F.m, F.n)
        d = _qr_anchor_from_factor!(proj, F, w)
        _det_valid(d) && _det_rescale_history!(p, d)
        return nothing
    end
    v = _qr_diag_det_raw(F, w)
    _det_valid(v) || return nothing
    curr_esum, max_diff = _qr_row_exp_diff(proj, F, w)
    # Re-anchor when any row drifts >8 powers of 2 (catches opposing +9/-9 skew even
    # when rs_exp_sum cancels) or when the Plücker projection rotates past ~48°.
    need_reanchor = max_diff > 8
    if !need_reanchor
        shift_d = (2.0 * F.n / F.m) * (proj.rs_exp_sum - curr_esum)
        s_int = round(Int, shift_d)
        s_frac = shift_d - s_int
        de2 = 2 * (p.det_curr.e - v.e) - s_int
        r2_rel = if -400 <= de2 <= 400
            ldexp(p.det_curr.a2 / v.a2, de2) * exp2(-s_frac)
        else
            de2 > 0 ? Inf : 0.0
        end
        need_reanchor = max_diff == 0 ? (r2_rel < 0.45) : !(0.22 <= r2_rel <= 4.5)
    end
    if need_reanchor
        d = _qr_anchor_from_factor!(proj, F, w)
        _det_valid(d) && _det_rescale_history!(p, d)
    end
    nothing
end

@inline function _qr_maybe_reanchor!(st, F::SolverLU, w::Int = 1)
    F.tag == LU_QR && _qr_maybe_reanchor!(st, F.qr::SplitQR, 1)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::BatchSolverLU, w::Int)
    F.tag == BLU_QR && _qr_maybe_reanchor!(st, F.qr::BatchQR{8}, w)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverDDLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr::SplitDDQR, 1)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverExtLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr, 1)
    nothing
end
@inline _qr_maybe_reanchor!(st, F, w::Int = 1) = nothing
