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
    return q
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
    return (p, e)
end

@inline function _qr_diag_finish(p::Float64, e::Int)
    e == typemin(Int) && return (false, 0.0, 0.0, 0.0, 0)
    a2 = p * p
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
        ep = Base.Math.exponent(abs(p))
        p = ldexp(p, -ep)
        a2 = p * p
        e += ep
    end
    return (true, p, 0.0, a2, e)
end

@inline function _qr_diag_det_raw(F::SplitQR, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    R = F.re
    p, e = 1.0, 0
    @inbounds for k in 1:F.n
        p, e = _qr_diag_accum(p, e, R[k, k])
    end
    return _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::BatchQR{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    M = F.M
    p, e = 1.0, 0
    @inbounds for k in 1:F.n
        p, e = _qr_diag_accum(p, e, M[k, k].r[w])
    end
    return _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::ExtQR, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    mat = F.mat
    p, e = 1.0, 0
    @inbounds for k in 1:F.n
        p, e = _qr_diag_accum(p, e, Float64(real(LA.ext_get(mat, k, k))))
    end
    return _qr_diag_finish(p, e)
end

@inline _scale_exponent(sc::Float64) = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0

_qr_row_exps!(e, F::SplitQR, w::Int) = (
    @inbounds for i in 1:F.m
        e[i] = _scale_exponent(F.row_scale[i])
    end; e
)
_qr_row_exps!(e, F::BatchQR, w::Int) = (
    @inbounds for i in 1:F.m
        e[i] = _scale_exponent(F.row_scale[w, i])
    end; e
)
_qr_row_exps!(e, F::ExtQR, w::Int) = (
    @inbounds for i in 1:F.m
        e[i] = F.row_shift[i]
    end; e
)
@inline _qr_ok(F::Union{SplitQR, ExtQR}, w::Int) = F.nonsingular[]
@inline _qr_ok(F::BatchQR, w::Int) = F.nonsingular[w]

@noinline function _qr_load_reflectors!(q::_QRDetProj, F::SplitQR, w::Int)
    copyto!(q.Vr, F.re); copyto!(q.Vi, F.im); copyto!(q.τr, F.τr); copyto!(q.τi, F.τi)
    copyto!(q.rs, F.row_scale)
    return nothing
end
@noinline function _qr_load_reflectors!(q::_QRDetProj, F::BatchQR{W}, w::Int) where {W}
    raw = reinterpret(reshape, Float64, F.M)
    raw_tau = reinterpret(reshape, Float64, F.τ)
    @inbounds for k in 1:F.n
        q.τr[k], q.τi[k] = raw_tau[w, k], raw_tau[W + w, k]
        for i in 1:F.m
            q.Vr[i, k], q.Vi[i, k] = raw[w, i, k], raw[W + w, i, k]
        end
    end
    @inbounds for i in 1:F.m
        q.rs[i] = F.row_scale[w, i]
    end
    return nothing
end
@noinline function _qr_load_reflectors!(q::_QRDetProj, F::ExtQR, w::Int)
    @inbounds for k in 1:F.n
        t = ComplexF64(F.τ[k])
        q.τr[k], q.τi[k] = real(t), imag(t)
        for i in 1:F.m
            v = ComplexF64(LA.ext_get(F.mat, i, k))
            q.Vr[i, k], q.Vi[i, k] = real(v), imag(v)
        end
    end
    @inbounds for i in 1:F.m
        q.rs[i] = ldexp(1.0, F.row_shift[i])
    end
    return nothing
end

@noinline function _qr_anchor!(proj::_QRDetProj)
    m, n = proj.m, proj.n
    Vr, Vi, τr, τi = proj.Vr, proj.Vi, proj.τr, proj.τi
    Qr, Qi, br, bi = proj.Qr, proj.Qi, proj.br, proj.bi
    esum = 0
    @inbounds for i in 1:m
        proj.rs_exp[i] = proj.exp_new[i]
        esum += proj.exp_new[i]
    end
    proj.rs_exp_sum = esum
    @inbounds for j in 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k in j:-1:1
            LA.qr_apply_vec!(Vr, Vi, br, bi, k, m, τr[k], -τi[k])
        end
        for i in 1:m
            Qr[j, i] = br[i]
            Qi[j, i] = -bi[i]
        end
    end
    proj.valid = true
    return nothing
end

function _qr_anchor_from_factor!(proj::_QRDetProj, F::Union{SplitQR, BatchQR, ExtQR}, w::Int = 1)
    _qr_ok(F, w) || (proj.valid = false; return (false, 0.0, 0.0, 0.0, 0))
    _qr_row_exps!(proj.exp_new, F, w)
    _qr_load_reflectors!(proj, F, w)
    _qr_anchor!(proj)
    return _qr_diag_det_raw(F, w)
end

@inline function _qr_proj_det_finish!(proj::_QRDetProj)
    n = proj.n
    Mr, Mi, M = proj.Mr, proj.Mi, proj.M
    @inbounds for c in 1:n, j in 1:n
        M[j, c] = ComplexF64(Mr[j, c], Mi[j, c])
    end
    factorize!(proj.lu, M)
    return _det_raw(proj.lu, 1)
end

@noinline function _qr_det_eval_mat!(proj::_QRDetProj, U::AbstractMatrix)
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    @inbounds for c in 1:n
        for i in 1:m
            z = ComplexF64(U[i, c])
            ur, ui = real(z), imag(z)
            (ur == 0.0 && ui == 0.0) && continue
            sc = rs[i]
            ur *= sc; ui *= sc
            @simd ivdep for j in 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd(qi, ur, Mi[j, c]))
            end
        end
    end
    return _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_tape!(
        proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int
    )
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for i in 1:m
        sc = rs[i]
        for idx in Int(rp[i]):(Int(rp[i + 1]) - 1)
            k = Int(si[idx])
            ur = raw_t[w, k] * sc
            ui = raw_t[wi, k] * sc
            c = Int(ci[idx])
            @simd ivdep for j in 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd(qi, ur, Mi[j, c]))
            end
        end
    end
    return nothing
end

@inline function _qr_det_eval_tape!(
        proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int
    )
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    _qr_proj_mul_tape!(proj, raw_t, rp, ci, si, w, width)
    return _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for c in 1:n
        for i in 1:m
            ur = raw_U[w, i, c]; ui = raw_U[wi, i, c]
            (ur == 0.0 && ui == 0.0) && continue
            sc = rs[i]
            ur *= sc; ui *= sc
            @simd ivdep for j in 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd(qi, ur, Mi[j, c]))
            end
        end
    end
    return nothing
end

@inline function _qr_det_eval_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    _qr_proj_mul_U8!(proj, raw_U, w, width)
    return _qr_proj_det_finish!(proj)
end

@noinline function _det_rescale_history!(
        p::_RegularHistory,
        nr::Float64, ni::Float64, na2::Float64, en::Int
    )
    ok_c, cr, ci, ca2, ec = _det_div_raw(
        true, nr, ni, na2, en,
        true, p.det_curr_r, p.det_curr_i, p.det_curr_a2, p.det_curr_e, false
    )
    if ok_c
        if p.det_has_past
            pr, pi, ep = _det_scale_accum(p.det_past_r, p.det_past_i, p.det_past_e + ec, cr, ci)
            ok_p, pr, pi, pa2, ep = _det_norm_raw(pr, pi, ep, false)
            if ok_p
                p.det_past_r = pr
                p.det_past_i = pi
                p.det_past_a2 = pa2
                p.det_past_e = ep
            else
                p.det_has_past = false
                p.det_has_slope = false
            end
        end
        if p.det_has_slope
            ppr, _, epp = _det_scale_accum(sqrt(p.det_ppast_a2), 0.0, p.det_ppast_e + ec, sqrt(ca2), 0.0)
            ok_pp, _, _, ppa2, epp = _det_norm_raw(ppr, 0.0, epp, false)
            if ok_pp
                p.det_ppast_a2 = ppa2
                p.det_ppast_e = epp
            else
                p.det_has_slope = false
            end
        end
    else
        p.det_has_past = false
        p.det_has_slope = false
    end
    p.det_curr_r = nr
    p.det_curr_i = ni
    p.det_curr_a2 = na2
    p.det_curr_e = en
    p.det_has_curr = true
    p.det_trial_ok = false
    p.det_iter_k = 0
    return nothing
end

@noinline function _qr_maybe_reanchor!(st, F::Union{SplitQR, BatchQR, ExtQR}, w::Int = 1)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    proj = _qr_proj!(st, F.m, F.n)
    if proj.valid
        ok_v, _, _, va2, ev = _qr_diag_det_raw(F, w)
        ok_v || return nothing
        _qr_row_exps!(proj.exp_new, F, w)
        _qr_needs_reanchor(p, proj, va2, ev) || return nothing
    end
    ok, nr, ni, na2, en = _qr_anchor_from_factor!(proj, F, w)
    ok && _det_rescale_history!(p, nr, ni, na2, en)
    return nothing
end

@noinline function _qr_needs_reanchor(p::_RegularHistory, proj::_QRDetProj, va2::Float64, ev::Int)
    curr_esum, max_diff = 0, 0
    @inbounds for i in 1:proj.m
        curr_esum += proj.exp_new[i]
        max_diff = max(max_diff, abs(proj.rs_exp[i] - proj.exp_new[i]))
    end
    max_diff > 16 && return true
    shift_d = (2.0 * proj.n / proj.m) * (proj.rs_exp_sum - curr_esum)
    s_int = round(Int, shift_d)
    s_frac = shift_d - s_int
    de2 = 2 * (p.det_curr_e - ev) - s_int
    r2_rel = -400 <= de2 <= 400 ? ldexp(p.det_curr_a2 / va2, de2) * exp2(-s_frac) : (de2 > 0 ? Inf : 0.0)
    # Equal row scales make r2_rel equal to cos^2 of the subspace angle. A row that
    # crossed a power of two gets the wider window.
    return max_diff == 0 ? (r2_rel < 0.45) : !(0.22 <= r2_rel <= 4.5)
end

@inline function _qr_maybe_reanchor!(st, F::SolverLU, w::Int = 1)
    F.tag == LU_QR && _qr_maybe_reanchor!(st, F.qr::SplitQR, 1)
    return nothing
end
@inline function _qr_maybe_reanchor!(st, F::BatchSolverLU{W}, w::Int) where {W}
    F.tag == BLU_QR && _qr_maybe_reanchor!(st, F.qr::BatchQR{W}, w)
    return nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverDDLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr::SplitDDQR, 1)
    return nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverExtLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr, 1)
    return nothing
end
@inline _qr_maybe_reanchor!(st, F, w::Int = 1) = nothing
