# =========================================================================
# Universal matrix-invariant complex determinant (zero-transcendental fast path)
# Represents det(J) = (pr + i*pi) * 2^e with a2 = pr^2 + pi^2 ∈ [2^-200, 2^200].
# Zero allocations, zero log/hypot/sqrt/div/atan on the hot path, supports EVERY LU type.
# =========================================================================

const _DET_LN2 = 0.6931471805599453

@inline function _det_scale_accum(pr::Float64, pi::Float64, e::Int, zr::Float64, zi::Float64)
    mr = max(abs(zr), abs(zi))
    if !(0x1p-100 <= mr <= 0x1p100)
        (0.0 < mr < Inf) || return (0.0, 0.0, typemin(Int))
        ez = Base.Math.exponent(mr)
        zr = ldexp(zr, -ez); zi = ldexp(zi, -ez)
        e += ez
    end
    nr = muladd(pr, zr, -pi * zi)
    ni = muladd(pr, zi, pi * zr)
    mn = max(abs(nr), abs(ni))
    if !(0x1p-100 <= mn <= 0x1p100)
        (0.0 < mn < Inf) || return (0.0, 0.0, typemin(Int))
        en = Base.Math.exponent(mn)
        nr = ldexp(nr, -en); ni = ldexp(ni, -en)
        e += en
    end
    return (nr, ni, e)
end

@inline function _det_norm_raw(pr::Float64, pi::Float64, e::Int, odd::Bool)
    e == typemin(Int) && return (false, 0.0, 0.0, 0.0, 0)
    a2 = muladd(pr, pr, pi * pi)
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
        en = Base.Math.exponent(max(abs(pr), abs(pi)))
        pr = ldexp(pr, -en); pi = ldexp(pi, -en)
        a2 = muladd(pr, pr, pi * pi)
        e += en
    end
    if odd
        pr = -pr; pi = -pi
    end
    return (true, pr, pi, a2, e)
end

@inline function _det_div_raw(
        ok_c::Bool, cr::Float64, ci::Float64, ca2::Float64, ec::Int,
        ok_l::Bool, lr::Float64, li::Float64, la2::Float64, el::Int, odd_l::Bool
    )
    (ok_c && ok_l && 0.0 < la2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
    inv_la2 = inv(la2)
    pr = muladd(cr, lr, ci * li) * inv_la2
    pi = muladd(ci, lr, -cr * li) * inv_la2
    a2 = ca2 * inv_la2
    e = ec - el
    if !(0x1p-200 <= a2 <= 0x1p200)
        return _det_norm_raw(pr, pi, e, odd_l)
    end
    if odd_l
        pr = -pr; pi = -pi
    end
    return (true, pr, pi, a2, e)
end

# Static parity of a permutation vector (used only on rare Schur/Block/Tri fallback).
@noinline function _perm_odd(p::Vector{Int})
    n = length(p)
    odd = false
    @inbounds for i in 1:(n - 1)
        pi = p[i]
        for j in (i + 1):n
            odd ⊻= (pi > p[j])
        end
    end
    return odd
end

@noinline function _schur_static_odd(groups::Vector{NTuple{5, Int}}, globals::Vector{Int})
    K = length(groups)
    n = 3K
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    @inbounds for i in 1:K
        a0, b0, c0, h, k = groups[i]
        rp[2i - 1] = a0; rp[2i] = b0; rp[2K + i] = c0
        cp[2i - 1] = h;  cp[2i] = k;  cp[2K + i] = globals[i]
    end
    return _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _block_schur_static_odd(F::Union{BlockSchurLU, BatchBlockSchurLU})
    n = F.n
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    loc_r = Int[]; schur_r = Int[]; loc_c = Int[]
    for blk in F.blocks
        l = length(blk.lcols)
        for k in 1:l
            push!(loc_r, blk.rows[k])
            push!(loc_c, blk.lcols[k])
        end
        for k in (l + 1):length(blk.rows)
            push!(schur_r, blk.rows[k])
        end
    end
    append!(schur_r, F.global_rows)
    copyto!(rp, 1, loc_r, 1, length(loc_r))
    copyto!(rp, length(loc_r) + 1, schur_r, 1, length(schur_r))
    copyto!(cp, 1, loc_c, 1, length(loc_c))
    copyto!(cp, length(loc_c) + 1, F.globals, 1, length(F.globals))
    return _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _tri_schur_static_odd(spec::TriSchurSpec)
    n = spec.n
    k = spec.k
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    copyto!(rp, 1, spec.tri_rows, 1, k)
    copyto!(rp, k + 1, spec.rem_rows, 1, spec.g)
    copyto!(cp, 1, spec.tri_cols, 1, k)
    copyto!(cp, k + 1, spec.rem_cols, 1, spec.g)
    return _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline _banded_static_odd(F::Union{BandedLU, BatchBandedLU}) =
    _perm_odd(F.rperm) ⊻ _perm_odd(F.cperm)

# --- SplitLU ---
@noinline function _det_raw_scaled(F::SplitLU, w::Int = 1)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    if F.use_lapack
        A, ipiv = F.lapack_A, F.lapack_ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            z = A[k, k]
            pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
        end
    else
        R, I, ipiv = F.re, F.im, F.ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            pr, pi, e = _det_scale_accum(pr, pi, e, R[k, k], I[k, k])
        end
    end
    return _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::SplitLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    pr, pi, odd = 1.0, 0.0, false
    if F.use_lapack
        A, ipiv = F.lapack_A, F.lapack_ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            z = A[k, k]
            zr, zi = real(z), imag(z)
            nr = muladd(pr, zr, -pi * zi)
            pi = muladd(pr, zi, pi * zr)
            pr = nr
        end
    else
        R, I, ipiv = F.re, F.im, F.ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            zr, zi = R[k, k], I[k, k]
            nr = muladd(pr, zr, -pi * zi)
            pi = muladd(pr, zi, pi * zr)
            pr = nr
        end
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    return _det_raw_scaled(F, w)
end

# --- BatchSplitLU ---
@noinline function _det_raw_scaled(F::BatchSplitLU{W}, w::Int) where {W}
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    return _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::BatchSplitLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, odd = 1.0, 0.0, false
    @inbounds for k in 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(pr, zr, -pi * zi)
        pi = muladd(pr, zi, pi * zr)
        pr = nr
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    return _det_raw_scaled(F, w)
end

# --- SchurLU & BatchSchurLU ---
@noinline function _det_raw_local_scaled(F::SchurLU)
    K = length(F.groups)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i in 1:K
        a, b, c = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        pr, pi, e = _det_scale_accum(pr, pi, e, real(ip), imag(ip))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(iq), imag(iq))
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return (ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::SchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _schur_static_odd(F.groups, F.globals)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    K = length(F.groups)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for i in 1:K
        a, b, c = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        zr, zi = real(ip), imag(ip)
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        zr, zi = real(iq), imag(iq)
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

@noinline function _det_raw_local_scaled(F::BatchSchurLU{W}, w::Int) where {W}
    K = F.K
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i in 1:K
        a, b, c = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.ip[i]; iq = F.iq[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, ip.r[w], ip.i[w])
        pr, pi, e = _det_scale_accum(pr, pi, e, iq.r[w], iq.i[w])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return (ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _schur_static_odd(F.groups, F.globals)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    K = F.K
    lr, li, odd = 1.0, 0.0, false
    @inbounds for i in 1:K
        a, b, c = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.ip[i]; iq = F.iq[i]
        zr, zi = ip.r[w], ip.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        zr, zi = iq.r[w], iq.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F, w)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

# --- BlockSchurLU & BatchBlockSchurLU ---
@noinline function _det_raw_local_scaled(F::BlockSchurLU)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k in 1:l
            odd ⊻= (piv[k] != k)
            pr, pi, e = _det_scale_accum(pr, pi, e, Lr[k, k], Li[k, k])
        end
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return (ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::BlockSchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _block_schur_static_odd(F)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k in 1:l
            odd ⊻= (piv[k] != k)
            zr, zi = Lr[k, k], Li[k, k]
            nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        end
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

@noinline function _det_raw_local_scaled(F::BatchBlockSchurLU{W}, w::Int) where {W}
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k in 1:l
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
        end
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return (ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchBlockSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _block_schur_static_odd(F)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k in 1:l
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            zr, zi = a.r[w], a.i[w]
            nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        end
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F, w)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

# --- ConstRowSchurLU & BatchConstRowSchurLU ---
# det(J) = (±det(B)) * det(S) where B is constant along the homotopy, so
# det(S(t')) / det(S(t)) == det(J(t')) / det(J(t)) identically.
@inline function _det_raw(F::ConstRowSchurLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? (false, 0.0, 0.0, 0.0, 0) : _det_raw(dlu, 1)
    end
    return _det_raw(F.lu, 1)
end

@inline function _det_raw(F::BatchConstRowSchurLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? (false, 0.0, 0.0, 0.0, 0) : _det_raw(dlu, w)
    end
    return _det_raw(F.lu, w)
end

# --- TriSchurLU & BatchTriSchurLU ---
# P_r J P_c = [L C; B D], inv_d[i] = 1/L[i,i], S = D - B L^-1 C.
# det(P_r J P_c) = det(S) / prod(inv_d).
@noinline function _det_raw_local_scaled(F::TriSchurLU)
    inv_dr, inv_di = F.inv_dr, F.inv_di
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i in 1:F.spec.k
        pr, pi, e = _det_scale_accum(pr, pi, e, inv_dr[i], inv_di[i])
    end
    return _det_norm_raw(pr, pi, e, false)
end

function _det_raw(F::TriSchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _tri_schur_static_odd(F.spec)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    inv_dr, inv_di = F.inv_dr, F.inv_di
    lr, li = 1.0, 0.0
    @inbounds for i in 1:F.spec.k
        zr, zi = inv_dr[i], inv_di[i]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, false)
    end
    ok_l, lr, li, la2, el = _det_raw_local_scaled(F)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, false)
end

@noinline function _det_raw_local_scaled(F::BatchTriSchurLU{W}, w::Int) where {W}
    inv_d = F.inv_d
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i in 1:F.spec.k
        a = inv_d[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    return _det_norm_raw(pr, pi, e, false)
end

@inline function _det_raw(F::BatchTriSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _tri_schur_static_odd(F.spec)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    inv_d = F.inv_d
    lr, li = 1.0, 0.0
    @inbounds for i in 1:F.spec.k
        a = inv_d[i]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, false)
    end
    ok_l, lr, li, la2, el = _det_raw_local_scaled(F, w)
    return _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, false)
end

# --- BandedLU & BatchBandedLU ---
@noinline function _det_raw_scaled(F::BandedLU, w::Int = 1)
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in 1:F.n
        odd ⊻= (ipiv[k] != k)
        pr, pi, e = _det_scale_accum(pr, pi, e, Br[diag, k], Bi[diag, k])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return _det_div_raw(true, 1.0, 0.0, 1.0, 0, ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::BandedLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    lr, li, odd = 1.0, 0.0, false
    @inbounds for k in 1:F.n
        odd ⊻= (ipiv[k] != k)
        zr, zi = Br[diag, k], Bi[diag, k]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(true, 1.0, 0.0, 1.0, 0, true, lr, li, la2, 0, odd)
    end
    return _det_raw_scaled(F, w)
end

@noinline function _det_raw_scaled(F::BatchBandedLU{W}, w::Int) where {W}
    B, ipiv, diag = F.B, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    return _det_div_raw(true, 1.0, 0.0, 1.0, 0, ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchBandedLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    B, ipiv, diag = F.B, F.ipiv, F.diag
    lr, li, odd = 1.0, 0.0, false
    @inbounds for k in 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(true, 1.0, 0.0, 1.0, 0, true, lr, li, la2, 0, odd)
    end
    return _det_raw_scaled(F, w)
end

# --- Extended LU (DD / QD) ---
@noinline function _det_raw_scaled(F::ExtLU, w::Int = 1)
    ipiv = F.ipiv
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(LA.ext_get(F.mat, k, k))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
    end
    return _det_norm_raw(pr, pi, e, odd)
end

function _det_raw(F::ExtLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    ipiv = F.ipiv
    pr, pi, odd = 1.0, 0.0, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(LA.ext_get(F.mat, k, k))
        zr, zi = real(z), imag(z)
        nr = muladd(pr, zr, -pi * zi); pi = muladd(pr, zi, pi * zr); pr = nr
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    return _det_raw_scaled(F, w)
end

# --- Tagged wrappers ---
@noinline function _det_raw_cold(F::SolverLU)::Tuple{Bool, Float64, Float64, Float64, Int}
    t = F.tag
    t == LU_SCHUR && return _det_raw(F.schur::SchurLU, 1)
    t == LU_BLOCK_SCHUR && return _det_raw(F.block_schur::BlockSchurLU, 1)
    t == LU_BANDED && return _det_raw(F.banded::BandedLU, 1)
    t == LU_CONST_ROW && return _det_raw(F.const_row::ConstRowSchurLU, 1)
    t == LU_TRI_SCHUR && return _det_raw(F.tri_schur::TriSchurLU, 1)
    return (false, 0.0, 0.0, 0.0, 0)
end

@inline function _det_raw(F::SolverLU, w::Int = 1)
    F.tag == LU_SPLIT && return _det_raw(F.split::SplitLU, 1)
    return @cold _det_raw_cold(F)::Tuple{Bool, Float64, Float64, Float64, Int}
end

@noinline function _det_raw_cold(F::BatchSolverLU{W}, w::Int)::Tuple{Bool, Float64, Float64, Float64, Int} where {W}
    t = F.tag
    t == BLU_SCHUR && return _det_raw(F.schur::BatchSchurLU{W}, w)
    t == BLU_BLOCK_SCHUR && return _det_raw(F.block_schur::BatchBlockSchurLU{W}, w)
    t == BLU_CONST_ROW && return _det_raw(F.const_row::BatchConstRowSchurLU{W}, w)
    t == BLU_TRI_SCHUR && return _det_raw(F.tri_schur::BatchTriSchurLU{W}, w)
    t == BLU_BANDED && return _det_raw(F.banded::BatchBandedLU{W}, w)
    return (false, 0.0, 0.0, 0.0, 0)
end

@inline function _det_raw(F::BatchSolverLU{W}, w::Int) where {W}
    F.tag == BLU_SPLIT && return _det_raw(F.split::BatchSplitLU{W}, w)
    return @cold _det_raw_cold(F, w)::Tuple{Bool, Float64, Float64, Float64, Int}
end

@inline _det_raw(F::SolverDDLA, w::Int = 1) =
    !F.is_qr ? _det_raw(F.lu::SplitDDLU, 1) : (false, 0.0, 0.0, 0.0, 0)
@inline _det_raw(F::SolverExtLA, w::Int = 1) =
    !F.is_qr ? _det_raw(F.lu, 1) : (false, 0.0, 0.0, 0.0, 0)
_det_raw(F, w::Int = 1) = (false, 0.0, 0.0, 0.0, 0)

# Custom workspaces can use the same normalized determinant as built-in LU.
@inline _det_raw(F::FactorizationWorkspace, w::Int = 1) =
    F.use_default ? _det_raw(F.default, w) : _det_raw(F.factors, w)

function _det_raw(F::LinearAlgebra.LU{ComplexF64}, w::Int = 1)
    LinearAlgebra.issuccess(F) || return (false, 0.0, 0.0, 0.0, 0)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in eachindex(F.ipiv)
        odd ⊻= F.ipiv[k] != k
        z = F.factors[k, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
    end
    return _det_norm_raw(pr, pi, e, odd)
end

# Use the standard factors for the guard if a custom solver has no determinant.
function _guard_factors!(st, F::FactorizationWorkspace, J)
    F.use_default && return F.default
    first(_det_raw(F.factors)) && return F.factors
    factorize!(F.default, J)
    st.factorizations += 1
    return F.default
end
@inline _guard_factors!(st, F, J) = F

@noinline function _det_raw_ext(T, rung::Int)
    B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
    return _det_raw(B.LU, 1)
end

# Log-polar compatibility wrapper (used by unit tests and diagnostics)
function _det_logpolar(F, w::Int = 1)
    ok, pr, pi, a2, e = _det_raw(F, w)
    ok || return (false, -Inf, zero(ComplexF64))
    a = sqrt(a2)
    return (true, log(a) + e * _DET_LN2, ComplexF64(pr / a, pi / a))
end

@inline function _det_ratio2(a2_num::Float64, e_num::Int, a2_den::Float64, e_den::Int)
    de = e_num - e_den
    if de == 0
        return a2_num / a2_den
    elseif -400 <= de <= 400
        return ldexp(a2_num / a2_den, 2 * de)
    else
        return de > 0 ? Inf : 0.0
    end
end
