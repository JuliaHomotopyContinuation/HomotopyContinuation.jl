# =========================================================================
# Universal matrix-invariant complex determinant (zero-transcendental fast path)
# Represents det(J) = (r + i*im) * 2^e as `_DetVal(r, i, a2, e)` with
# a2 = r^2 + i^2 ∈ [2^-200, 2^200] (`a2 == 0` encodes absent/singular `_DET_NONE`).
# Zero allocations, zero log/hypot/sqrt/div/atan on the hot path, supports EVERY LU type.
# Per-step branchless range guard (`0x1p-220 <= |pr| + |pi| <= 0x1p220`) prevents
# subnormal mantissa corruption on extreme alternating-scale diagonals.
# =========================================================================

const _DET_LN2 = 0.6931471805599453
const _DET_ONE = _DetVal(1.0, 0.0, 1.0, 0)

@inline function _det_mul_step(pr::Float64, pi::Float64, safe::Bool, zr::Float64, zi::Float64)
    nr = muladd(pr, zr, -pi * zi)
    ni = muladd(pr, zi, pi * zr)
    m = abs(nr) + abs(ni)
    (nr, ni, safe & (0x1p-220 <= m <= 0x1p220))
end

@inline function _det_finish_fast(pr::Float64, pi::Float64, safe::Bool, odd::Bool)::_DetVal
    safe || return _DET_NONE
    a2 = muladd(pr, pr, pi * pi)
    (0x1p-200 <= a2 <= 0x1p200) || return _DET_NONE
    odd ? _DetVal(-pr, -pi, a2, 0) : _DetVal(pr, pi, a2, 0)
end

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
    (nr, ni, e)
end

@inline function _det_norm_raw(pr::Float64, pi::Float64, e::Int, odd::Bool)::_DetVal
    e == typemin(Int) && return _DET_NONE
    a2 = muladd(pr, pr, pi * pi)
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return _DET_NONE
        en = Base.Math.exponent(max(abs(pr), abs(pi)))
        pr = ldexp(pr, -en); pi = ldexp(pi, -en)
        a2 = muladd(pr, pr, pi * pi)
        e += en
    end
    odd ? _DetVal(-pr, -pi, a2, e) : _DetVal(pr, pi, a2, e)
end

@inline function _det_div_raw(c::_DetVal, l::_DetVal, odd_l::Bool)::_DetVal
    (_det_valid(c) && _det_valid(l) && isfinite(l.a2)) || return _DET_NONE
    inv_la2 = inv(l.a2)
    pr = muladd(c.r, l.r, c.i * l.i) * inv_la2
    pi = muladd(c.i, l.r, -c.r * l.i) * inv_la2
    a2 = c.a2 * inv_la2
    e = c.e - l.e
    if !(0x1p-200 <= a2 <= 0x1p200)
        return _det_norm_raw(pr, pi, e, odd_l)
    end
    odd_l ? _DetVal(-pr, -pi, a2, e) : _DetVal(pr, pi, a2, e)
end

# Static parity of a permutation vector (used only on rare Schur/Block/Tri fallback).
@noinline function _perm_odd(p::Vector{Int})
    n = length(p)
    odd = false
    @inbounds for i = 1:n-1
        pi = p[i]
        for j = i+1:n
            odd ⊻= (pi > p[j])
        end
    end
    odd
end

@noinline function _schur_static_odd(groups::Vector{NTuple{5,Int}}, globals::Vector{Int})
    K = length(groups)
    n = 3K
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    @inbounds for i = 1:K
        a0, b0, c0, h, k = groups[i]
        rp[2i - 1] = a0; rp[2i] = b0; rp[2K + i] = c0
        cp[2i - 1] = h;  cp[2i] = k;  cp[2K + i] = globals[i]
    end
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _block_schur_static_odd(F::Union{BlockSchurLU,BatchBlockSchurLU})
    n = F.n
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    loc_r = Int[]; schur_r = Int[]; loc_c = Int[]
    for blk in F.blocks
        l = length(blk.lcols)
        for k = 1:l
            push!(loc_r, blk.rows[k])
            push!(loc_c, blk.lcols[k])
        end
        for k = l+1:length(blk.rows)
            push!(schur_r, blk.rows[k])
        end
    end
    append!(schur_r, F.global_rows)
    copyto!(rp, 1, loc_r, 1, length(loc_r))
    copyto!(rp, length(loc_r) + 1, schur_r, 1, length(schur_r))
    copyto!(cp, 1, loc_c, 1, length(loc_c))
    copyto!(cp, length(loc_c) + 1, F.globals, 1, length(F.globals))
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _tri_schur_static_odd(spec::TriSchurSpec)
    n, k = spec.n, spec.k
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    copyto!(rp, 1, spec.tri_rows, 1, k)
    copyto!(rp, k + 1, spec.rem_rows, 1, spec.g)
    copyto!(cp, 1, spec.tri_cols, 1, k)
    copyto!(cp, k + 1, spec.rem_cols, 1, spec.g)
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline _banded_static_odd(F::Union{BandedLU,BatchBandedLU}) =
    _perm_odd(F.rperm) ⊻ _perm_odd(F.cperm)

# --- SplitLU ---
@noinline function _det_raw_scaled(F::SplitLU, w::Int = 1)::_DetVal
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
    _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::SplitLU, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    pr, pi, safe, odd = 1.0, 0.0, true, false
    if F.use_lapack
        A, ipiv = F.lapack_A, F.lapack_ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            z = A[k, k]
            pr, pi, safe = _det_mul_step(pr, pi, safe, real(z), imag(z))
        end
    else
        R, I, ipiv = F.re, F.im, F.ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            pr, pi, safe = _det_mul_step(pr, pi, safe, R[k, k], I[k, k])
        end
    end
    d = _det_finish_fast(pr, pi, safe, odd)
    _det_valid(d) ? d : _det_raw_scaled(F, w)
end

# --- BatchSplitLU ---
@noinline function _det_raw_scaled(F::BatchSplitLU{W}, w::Int)::_DetVal where {W}
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::BatchSplitLU{W}, w::Int)::_DetVal where {W}
    F.nonsingular[w] || return _DET_NONE
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, safe, odd = 1.0, 0.0, true, false
    @inbounds for k = 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        pr, pi, safe = _det_mul_step(pr, pi, safe, a.r[w], a.i[w])
    end
    d = _det_finish_fast(pr, pi, safe, odd)
    _det_valid(d) ? d : _det_raw_scaled(F, w)
end

# --- SchurLU & BatchSchurLU ---
@noinline function _det_raw_local_scaled(F::SchurLU)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i = 1:length(F.groups)
        a, b, c = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        pr, pi, e = _det_scale_accum(pr, pi, e, real(ip), imag(ip))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(iq), imag(iq))
    end
    (_det_norm_raw(pr, pi, e, false), odd)
end

function _det_raw(F::SchurLU, w::Int = 1)::_DetVal
    if F.fallback[]
        d = _det_raw(F.dense, 1)
        return (_det_valid(d) && _schur_static_odd(F.groups, F.globals)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, 1)
    _det_valid(c) || return _DET_NONE
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for i = 1:length(F.groups)
        a, b, c0 = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c0) ⊻ (b > c0)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        lr, li, safe = _det_mul_step(lr, li, safe, real(ip), imag(ip))
        lr, li, safe = _det_mul_step(lr, li, safe, real(iq), imag(iq))
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) && return _det_div_raw(c, l, odd)
    ls, odds = _det_raw_local_scaled(F)
    _det_div_raw(c, ls, odds)
end

@noinline function _det_raw_local_scaled(F::BatchSchurLU{W}, w::Int) where {W}
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i = 1:F.K
        a, b, c = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.ip[i]; iq = F.iq[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, ip.r[w], ip.i[w])
        pr, pi, e = _det_scale_accum(pr, pi, e, iq.r[w], iq.i[w])
    end
    (_det_norm_raw(pr, pi, e, false), odd)
end

@inline function _det_raw(F::BatchSchurLU{W}, w::Int)::_DetVal where {W}
    if F.fallback[w]
        d = _det_raw(F.dense_lus[w], 1)
        return (_det_valid(d) && _schur_static_odd(F.groups, F.globals)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, w)
    _det_valid(c) || return _DET_NONE
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for i = 1:F.K
        a, b, c0 = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c0) ⊻ (b > c0)
        ip = F.ip[i]; iq = F.iq[i]
        lr, li, safe = _det_mul_step(lr, li, safe, ip.r[w], ip.i[w])
        lr, li, safe = _det_mul_step(lr, li, safe, iq.r[w], iq.i[w])
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) && return _det_div_raw(c, l, odd)
    ls, odds = _det_raw_local_scaled(F, w)
    _det_div_raw(c, ls, odds)
end

# --- BlockSchurLU & BatchBlockSchurLU ---
@noinline function _det_raw_local_scaled(F::BlockSchurLU)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k = 1:length(blk.lcols)
            odd ⊻= (piv[k] != k)
            pr, pi, e = _det_scale_accum(pr, pi, e, Lr[k, k], Li[k, k])
        end
    end
    (_det_norm_raw(pr, pi, e, false), odd)
end

function _det_raw(F::BlockSchurLU, w::Int = 1)::_DetVal
    if F.fallback[]
        d = _det_raw(F.dense, 1)
        return (_det_valid(d) && _block_schur_static_odd(F)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, 1)
    _det_valid(c) || return _DET_NONE
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for blk in F.blocks
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k = 1:length(blk.lcols)
            odd ⊻= (piv[k] != k)
            lr, li, safe = _det_mul_step(lr, li, safe, Lr[k, k], Li[k, k])
        end
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) && return _det_div_raw(c, l, odd)
    ls, odds = _det_raw_local_scaled(F)
    _det_div_raw(c, ls, odds)
end

@noinline function _det_raw_local_scaled(F::BatchBlockSchurLU{W}, w::Int) where {W}
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        L, piv = blk.L, blk.piv
        for k = 1:length(blk.lcols)
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
        end
    end
    (_det_norm_raw(pr, pi, e, false), odd)
end

@inline function _det_raw(F::BatchBlockSchurLU{W}, w::Int)::_DetVal where {W}
    if F.fallback[w]
        d = _det_raw(F.dense_lus[w], 1)
        return (_det_valid(d) && _block_schur_static_odd(F)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, w)
    _det_valid(c) || return _DET_NONE
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for blk in F.blocks
        L, piv = blk.L, blk.piv
        for k = 1:length(blk.lcols)
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            lr, li, safe = _det_mul_step(lr, li, safe, a.r[w], a.i[w])
        end
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) && return _det_div_raw(c, l, odd)
    ls, odds = _det_raw_local_scaled(F, w)
    _det_div_raw(c, ls, odds)
end

# --- ConstRowSchurLU & BatchConstRowSchurLU ---
# det(J) = (±det(B)) * det(S) where B is constant along the homotopy, so
# det(S(t')) / det(S(t)) == det(J(t')) / det(J(t)) identically.
@inline function _det_raw(F::ConstRowSchurLU, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? _DET_NONE : _det_raw(dlu, 1)
    end
    _det_raw(F.lu, 1)
end

@inline function _det_raw(F::BatchConstRowSchurLU{W}, w::Int)::_DetVal where {W}
    F.nonsingular[w] || return _DET_NONE
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? _DET_NONE : _det_raw(dlu, w)
    end
    _det_raw(F.lu, w)
end

# --- TriSchurLU & BatchTriSchurLU ---
# P_r J P_c = [L C; B D], inv_d[i] = 1/L[i,i], S = D - B L^-1 C.
# det(P_r J P_c) = det(S) / prod(inv_d).
@noinline function _det_raw_local_scaled(F::TriSchurLU)::_DetVal
    inv_dr, inv_di = F.inv_dr, F.inv_di
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i = 1:F.spec.k
        pr, pi, e = _det_scale_accum(pr, pi, e, inv_dr[i], inv_di[i])
    end
    _det_norm_raw(pr, pi, e, false)
end

function _det_raw(F::TriSchurLU, w::Int = 1)::_DetVal
    if F.fallback[]
        d = _det_raw(F.dense, 1)
        return (_det_valid(d) && _tri_schur_static_odd(F.spec)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, 1)
    _det_valid(c) || return _DET_NONE
    inv_dr, inv_di = F.inv_dr, F.inv_di
    lr, li, safe = 1.0, 0.0, true
    @inbounds for i = 1:F.spec.k
        lr, li, safe = _det_mul_step(lr, li, safe, inv_dr[i], inv_di[i])
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_div_raw(c, _det_valid(l) ? l : _det_raw_local_scaled(F), false)
end

@noinline function _det_raw_local_scaled(F::BatchTriSchurLU{W}, w::Int)::_DetVal where {W}
    inv_d = F.inv_d
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i = 1:F.spec.k
        a = inv_d[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    _det_norm_raw(pr, pi, e, false)
end

@inline function _det_raw(F::BatchTriSchurLU{W}, w::Int)::_DetVal where {W}
    if F.fallback[w]
        d = _det_raw(F.dense_lus[w], 1)
        return (_det_valid(d) && _tri_schur_static_odd(F.spec)) ? _det_neg(d) : d
    end
    c = _det_raw(F.lu, w)
    _det_valid(c) || return _DET_NONE
    inv_d = F.inv_d
    lr, li, safe = 1.0, 0.0, true
    @inbounds for i = 1:F.spec.k
        a = inv_d[i]
        lr, li, safe = _det_mul_step(lr, li, safe, a.r[w], a.i[w])
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_div_raw(c, _det_valid(l) ? l : _det_raw_local_scaled(F, w), false)
end

# --- BandedLU & BatchBandedLU ---
@noinline function _det_raw_scaled(F::BandedLU, w::Int = 1)::_DetVal
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[k] != k)
        pr, pi, e = _det_scale_accum(pr, pi, e, Br[diag, k], Bi[diag, k])
    end
    _det_div_raw(_DET_ONE, _det_norm_raw(pr, pi, e, false), odd)
end

function _det_raw(F::BandedLU, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[k] != k)
        lr, li, safe = _det_mul_step(lr, li, safe, Br[diag, k], Bi[diag, k])
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) ? _det_div_raw(_DET_ONE, l, odd) : _det_raw_scaled(F, w)
end

@noinline function _det_raw_scaled(F::BatchBandedLU{W}, w::Int)::_DetVal where {W}
    B, ipiv, diag = F.B, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    _det_div_raw(_DET_ONE, _det_norm_raw(pr, pi, e, false), odd)
end

@inline function _det_raw(F::BatchBandedLU{W}, w::Int)::_DetVal where {W}
    F.nonsingular[w] || return _DET_NONE
    B, ipiv, diag = F.B, F.ipiv, F.diag
    lr, li, safe, odd = 1.0, 0.0, true, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        lr, li, safe = _det_mul_step(lr, li, safe, a.r[w], a.i[w])
    end
    l = _det_finish_fast(lr, li, safe, false)
    _det_valid(l) ? _det_div_raw(_DET_ONE, l, odd) : _det_raw_scaled(F, w)
end

# --- Extended LU (DD / QD) ---
@noinline function _det_raw_scaled(F::ExtLU, w::Int = 1)::_DetVal
    ipiv = F.ipiv
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(_ext_get(F.mat, k, k))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
    end
    _det_norm_raw(pr, pi, e, odd)
end

function _det_raw(F::ExtLU, w::Int = 1)::_DetVal
    F.nonsingular[] || return _DET_NONE
    ipiv = F.ipiv
    pr, pi, safe, odd = 1.0, 0.0, true, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(_ext_get(F.mat, k, k))
        pr, pi, safe = _det_mul_step(pr, pi, safe, real(z), imag(z))
    end
    d = _det_finish_fast(pr, pi, safe, odd)
    _det_valid(d) ? d : _det_raw_scaled(F, w)
end

# --- Tagged wrappers ---
@inline function _det_raw(F::SolverLU, w::Int = 1)::_DetVal
    t = F.tag
    t == LU_SPLIT && return _det_raw(F.split::SplitLU, 1)
    t == LU_SCHUR && return _det_raw(F.schur::SchurLU, 1)
    t == LU_BLOCK_SCHUR && return _det_raw(F.block_schur::BlockSchurLU, 1)
    t == LU_BANDED && return _det_raw(F.banded::BandedLU, 1)
    t == LU_CONST_ROW && return _det_raw(F.const_row::ConstRowSchurLU, 1)
    t == LU_TRI_SCHUR && return _det_raw(F.tri_schur::TriSchurLU, 1)
    _DET_NONE
end

@inline function _det_raw(F::BatchSolverLU, w::Int)::_DetVal
    t = F.tag
    t == BLU_SPLIT && return _det_raw(F.split::BatchSplitLU{8}, w)
    t == BLU_SCHUR && return _det_raw(F.schur::BatchSchurLU{8}, w)
    t == BLU_BLOCK_SCHUR && return _det_raw(F.block_schur::BatchBlockSchurLU{8}, w)
    t == BLU_CONST_ROW && return _det_raw(F.const_row::BatchConstRowSchurLU{8}, w)
    t == BLU_TRI_SCHUR && return _det_raw(F.tri_schur::BatchTriSchurLU{8}, w)
    t == BLU_BANDED && return _det_raw(F.banded::BatchBandedLU{8}, w)
    _DET_NONE
end

@inline _det_raw(F::SolverDDLA, w::Int = 1)::_DetVal =
    !F.is_qr ? _det_raw(F.lu::SplitDDLU, 1) : _DET_NONE
@inline _det_raw(F::SolverExtLA, w::Int = 1)::_DetVal =
    !F.is_qr ? _det_raw(F.lu, 1) : _DET_NONE
_det_raw(F, w::Int = 1)::_DetVal = _DET_NONE

# Custom workspaces can use the same normalized determinant as built-in LU.
@inline _det_raw(F::FactorizationWorkspace, w::Int = 1)::_DetVal =
    F.use_default ? _det_raw(F.default, w) : _det_raw(F.factors, w)

function _det_raw(F::LinearAlgebra.LU{ComplexF64}, w::Int = 1)::_DetVal
    LinearAlgebra.issuccess(F) || return _DET_NONE
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in eachindex(F.ipiv)
        odd ⊻= F.ipiv[k] != k
        z = F.factors[k, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
    end
    _det_norm_raw(pr, pi, e, odd)
end

# Use the standard factors for the guard if a custom solver has no determinant.
function _guard_factors!(st, F::FactorizationWorkspace, J)
    F.use_default && return F.default
    _det_valid(_det_raw(F.factors)) && return F.factors
    factorize!(F.default, J)
    st.factorizations += 1
    F.default
end
@inline _guard_factors!(st, F, J) = F

# Log-polar compatibility wrapper (used by unit tests and diagnostics)
function _det_logpolar(F, w::Int = 1)
    d = _det_raw(F, w)
    _det_valid(d) || return (false, -Inf, zero(ComplexF64))
    a = sqrt(d.a2)
    (true, log(a) + d.e * _DET_LN2, ComplexF64(d.r / a, d.i / a))
end

@inline function _det_ratio2(num::_DetVal, den::_DetVal)
    de = num.e - den.e
    if de == 0
        return num.a2 / den.a2
    elseif -400 <= de <= 400
        return ldexp(num.a2 / den.a2, 2 * de)
    else
        return de > 0 ? Inf : 0.0
    end
end
