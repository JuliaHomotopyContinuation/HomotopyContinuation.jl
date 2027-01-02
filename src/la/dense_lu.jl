# Formatting dimensions calls print and IOBuffer even when the target traps
# on throw. Keep the checks and the exception type in both builds.
@noinline function _la_dimension_error(parts::Vararg{Any, N}) where {N}
    msg = WASM_BUILD ? "incompatible dimensions" : string(parts...)
    throw(DimensionMismatch(msg))
end

# Shared fallback helper for structured LU solvers (`SchurLU`, `BlockSchurLU`).
@noinline function dense_retry!(F, A)
    F.fallback[] = true
    factorize!(F.dense, A)
    return F
end

# Small-matrix / BLAS matrix multiply `C = A * B` (zero-allocation for small sizes).
function _small_or_blas_mul!(C::Matrix{ComplexF64}, A::Matrix{ComplexF64}, B::Matrix{ComplexF64})
    m, k = size(A)
    n = size(B, 2)
    if USE_LAPACK && m * k * n > 512
        return LinearAlgebra.mul!(C, A, B)
    end
    @inbounds for j in 1:n
        for i in 1:m
            C[i, j] = zero(ComplexF64)
        end
        for p in 1:k
            bpj = B[p, j]
            for i in 1:m
                C[i, j] += A[i, p] * bpj
            end
        end
    end
    return C
end

# Static tagged-union dispatch builder shared by `SolverLU` and `BatchSolverLU`.
function _tagged_branch_body(obj::Symbol, call::Expr, branches)
    ex = nothing
    for i in length(branches):-1:1
        tag, fld, T = branches[i]
        val = :($obj.$fld::$T)
        c = Expr(call.head, (a === :_ ? val : a for a in call.args)...)
        ex = ex === nothing ? c : :($obj.tag == $tag ? $c : $ex)
    end
    return ex
end

const UNROLLED_LU_MAX = 5
const UNROLLED_SOLVE_MAX = 7
const LAPACK_LU_MIN = 160
const LAPACK_INV_MIN = 64

"""
    SplitLU(n)

A data structure for the LU factorization with partial pivoting of a complex `n × n` matrix.
The factorization and the solves do not operate on the matrix directly but on separate real and imaginary parts. For small sizes
(`n ≤ $(UNROLLED_LU_MAX)` for the factorization and `n ≤ $(UNROLLED_SOLVE_MAX)` for the solves) the loops are unrolled, and for `n ≥ $(LAPACK_LU_MIN)` the LAPACK
functions `zgetrf!` and `zgetrs!` are used, if `USE_LAPACK` is enabled.
"""
mutable struct SplitLU
    const re::Matrix{Float64}
    const im::Matrix{Float64}
    const ipiv::Vector{Int}
    const xre::Vector{Float64}
    const xim::Vector{Float64}
    const inv_re::Vector{Float64}
    const inv_im::Vector{Float64}
    const lapack_A::Matrix{ComplexF64}
    const lapack_ipiv::Vector{LinearAlgebra.BlasInt}
    const lapack_rhs::Vector{ComplexF64}
    const use_lapack::Bool
    const nonsingular::Base.RefValue{Bool}
end
function SplitLU(n::Integer)
    ni = Int(n)
    use_lap = USE_LAPACK && ni >= LAPACK_LU_MIN
    need_ipiv = USE_LAPACK && ni >= LAPACK_INV_MIN
    return SplitLU(
        zeros(ni, ni), zeros(ni, ni), zeros(Int, ni), zeros(ni), zeros(ni),
        fill(NaN, ni), fill(NaN, ni),
        use_lap ? Matrix{ComplexF64}(undef, ni, ni) : Matrix{ComplexF64}(undef, 0, 0),
        need_ipiv ? zeros(LinearAlgebra.BlasInt, ni) : LinearAlgebra.BlasInt[],
        use_lap ? Vector{ComplexF64}(undef, ni) : ComplexF64[],
        use_lap, Ref(false),
    )
end

Base.size(F::SplitLU) = size(F.re)
LinearAlgebra.issuccess(F::SplitLU) = F.nonsingular[]

function _unpack_split!(F::SplitLU, A::AbstractMatrix{<:Complex})
    n = size(F.re, 1)
    R, I = F.re, F.im
    @inbounds for j in 1:n, i in 1:n
        a = A[i, j]
        R[i, j] = real(a)
        I[i, j] = imag(a)
    end
    return F
end

_factorize_loop!(F::SplitLU, A::AbstractMatrix{<:Complex}) =
    _factorize_loop_inplace!(_unpack_split!(F, A))
_factorize_rank2!(F::SplitLU, A::AbstractMatrix{<:Complex}) =
    _factorize_rank2_inplace!(_unpack_split!(F, A))

"""
    factorize!(F::SplitLU, A::AbstractMatrix{<:Complex})

Compute the LU factorization of `A` with partial pivoting and store it in `F`. The pivot is the entry with the largest absolute value.
If a pivot is zero, then `issuccess(F)` is `false`.
"""
@noinline function _factorize_lapack!(F::SplitLU, A::AbstractMatrix{<:Complex})
    LA = F.lapack_A
    n = size(LA, 1)
    all_fin = true
    @inbounds for j in 1:n, i in 1:n
        a = ComplexF64(A[i, j])
        LA[i, j] = a
        all_fin &= isfinite(a)
    end
    if !all_fin
        F.nonsingular[] = false
        return F
    end
    _, _, info = LinearAlgebra.LAPACK.getrf!(LA, F.lapack_ipiv)
    ok = (info == 0)
    if ok
        @inbounds for k in 1:n
            ok &= isfinite(LA[k, k])
        end
    end
    F.nonsingular[] = ok
    return F
end

@noinline function _factorize_lapack_from_split!(F::SplitLU)
    LA = F.lapack_A
    R, I = F.re, F.im
    n = size(LA, 1)
    all_fin = true
    @inbounds for j in 1:n, i in 1:n
        a = complex(R[i, j], I[i, j])
        LA[i, j] = a
        all_fin &= isfinite(a)
    end
    if !all_fin
        F.nonsingular[] = false
        return F
    end
    _, _, info = LinearAlgebra.LAPACK.getrf!(LA, F.lapack_ipiv)
    ok = (info == 0)
    if ok
        @inbounds for k in 1:n
            ok &= isfinite(LA[k, k])
        end
    end
    F.nonsingular[] = ok
    return F
end

@noinline function _factorize_split_lapack!(F::SplitLU)
    LA = F.lapack_A
    n = size(LA, 1)
    all_fin = true
    @inbounds for j in 1:n, i in 1:n
        all_fin &= isfinite(LA[i, j])
    end
    if !all_fin
        F.nonsingular[] = false
        return F
    end
    _, _, info = LinearAlgebra.LAPACK.getrf!(LA, F.lapack_ipiv)
    ok = (info == 0)
    if ok
        @inbounds for k in 1:n
            ok &= isfinite(LA[k, k])
        end
    end
    F.nonsingular[] = ok
    return F
end

function factorize!(F::SplitLU, A::AbstractMatrix{<:Complex})
    n = size(F.re, 1)
    size(A) == (n, n) || _la_dimension_error("expected a ", n, " × ", n, " matrix")
    n == 0 && (F.nonsingular[] = true; return F)
    USE_LAPACK && F.use_lapack && return _factorize_lapack!(F, A)
    _unpack_split!(F, A)
    return _factorize_split_in_place!(F)
end

# Factorize the matrix already stored in `F.re`, `F.im` without copying from a Complex matrix.
function _factorize_split_in_place!(F::SplitLU)
    n = size(F.re, 1)
    n == 0 && (F.nonsingular[] = true; return F)
    USE_LAPACK && F.use_lapack && return _factorize_lapack_from_split!(F)
    if n ≤ UNROLLED_LU_MAX
        n == 1 && return _factorize_unrolled_inplace!(F, Val(1))
        n == 2 && return _factorize_unrolled_inplace!(F, Val(2))
        n == 3 && return _factorize_unrolled_inplace!(F, Val(3))
        n == 4 && return _factorize_unrolled_inplace!(F, Val(4))
        return _factorize_unrolled_inplace!(F, Val(5))
    end
    return n ≥ RANK2_LU_MIN ? _factorize_rank2_inplace!(F) : _factorize_loop_inplace!(F)
end

const RANK2_LU_MIN = 8

# Cold-path overflow/underflow-safe pivot search & multiplier scaling for column k.
@noinline function _pivot_column_safe!(R, I, ipiv, inv_re, inv_im, k, n)
    @inbounds begin
        inv_re[k] = NaN
        inv_im[k] = NaN
        kp = k
        mmax = max(abs(R[k, k]), abs(I[k, k]))
        for i in (k + 1):n
            m = max(abs(R[i, k]), abs(I[i, k]))
            if m > mmax
                kp = i
                mmax = m
            end
        end
        ipiv[k] = kp
        (mmax == 0.0 || !isfinite(mmax)) && return false
        if kp != k
            for j in 1:n
                R[k, j], R[kp, j] = R[kp, j], R[k, j]
                I[k, j], I[kp, j] = I[kp, j], I[k, j]
            end
        end
        sh = -exponent(mmax)
        pr = ldexp(R[k, k], sh)
        pi = ldexp(I[k, k], sh)
        d = pr * pr + pi * pi
        ir, ii = pr / d, -pi / d
        for i in (k + 1):n
            r = ldexp(R[i, k], sh)
            m = ldexp(I[i, k], sh)
            R[i, k] = r * ir - m * ii
            I[i, k] = r * ii + m * ir
        end
    end
    return true
end

@inline function _pivot_column!(R, I, ipiv, inv_re, inv_im, k, n)
    @inbounds begin
        kp = k
        amax = R[k, k]^2 + I[k, k]^2
        for i in (k + 1):n
            a = R[i, k]^2 + I[i, k]^2
            kp, amax = ifelse(a > amax, (i, a), (kp, amax))
        end
        if 1.0e-290 < amax < 1.0e290
            ipiv[k] = kp
            if kp != k
                for j in 1:n
                    R[k, j], R[kp, j] = R[kp, j], R[k, j]
                    I[k, j], I[kp, j] = I[kp, j], I[k, j]
                end
            end
            ir, ii = R[k, k] / amax, -I[k, k] / amax
            inv_re[k] = ir
            inv_im[k] = ii
            @simd ivdep for i in (k + 1):n
                r, m = R[i, k], I[i, k]
                R[i, k] = r * ir - m * ii
                I[i, k] = r * ii + m * ir
            end
            return true
        end
        return _pivot_column_safe!(R, I, ipiv, inv_re, inv_im, k, n)
    end
end

# Rank-1 update of column j (rows k+1:n) by pivot column k
@inline function _update_column!(R, I, j, k, n)
    return @inbounds begin
        br, bi = R[k, j], I[k, j]
        @simd ivdep for i in (k + 1):n
            lr, li = R[i, k], I[i, k]
            R[i, j] = muladd(-lr, br, muladd(li, bi, R[i, j]))
            I[i, j] = muladd(-lr, bi, muladd(-li, br, I[i, j]))
        end
    end
end

@inline function _rank2_pivot_rows!(R, I, lr, li, k, j)
    @inbounds begin
        br, bi = R[k, j], I[k, j]
        cr = muladd(-lr, br, muladd(li, bi, R[k + 1, j]))
        ci = muladd(-lr, bi, muladd(-li, br, I[k + 1, j]))
        R[k + 1, j] = cr
        I[k + 1, j] = ci
        return br, bi, cr, ci
    end
end

@inline function _rank2_entry!(R, I, i, j, lr, li, mr, mi, br, bi, cr, ci)
    @inbounds begin
        sr = muladd(-lr, br, muladd(li, bi, R[i, j]))
        si = muladd(-lr, bi, muladd(-li, br, I[i, j]))
        R[i, j] = muladd(-mr, cr, muladd(mi, ci, sr))
        I[i, j] = muladd(-mr, ci, muladd(-mi, cr, si))
    end
    return nothing
end

function _factorize_rank2_inplace!(F::SplitLU)
    R, I, ipiv, inv_re, inv_im = F.re, F.im, F.ipiv, F.inv_re, F.inv_im
    n = size(R, 1)
    nonsingular = true
    @inbounds begin
        k = 1
        while k ≤ n
            ok₁ = _pivot_column!(R, I, ipiv, inv_re, inv_im, k, n)
            nonsingular &= ok₁
            k == n && break
            ok₁ && _update_column!(R, I, k + 1, k, n)
            ok₂ = _pivot_column!(R, I, ipiv, inv_re, inv_im, k + 1, n)
            nonsingular &= ok₂
            if ok₁ && ok₂
                lr, li = R[k + 1, k], I[k + 1, k]
                # Reuse the two pivot columns for two adjacent updates. Keep
                # the original order of both complex subtractions in each row.
                j = k + 2
                while j < n && n >= 16
                    br, bi, cr, ci = _rank2_pivot_rows!(R, I, lr, li, k, j)
                    dr, di, er, ei = _rank2_pivot_rows!(R, I, lr, li, k, j + 1)
                    @simd ivdep for i in (k + 2):n
                        lri, lii = R[i, k], I[i, k]
                        mr, mi = R[i, k + 1], I[i, k + 1]
                        _rank2_entry!(R, I, i, j, lri, lii, mr, mi, br, bi, cr, ci)
                        _rank2_entry!(R, I, i, j + 1, lri, lii, mr, mi, dr, di, er, ei)
                    end
                    j += 2
                end
                for col in j:n
                    br, bi, cr, ci = _rank2_pivot_rows!(R, I, lr, li, k, col)
                    @simd ivdep for i in (k + 2):n
                        lri, lii = R[i, k], I[i, k]
                        mr, mi = R[i, k + 1], I[i, k + 1]
                        _rank2_entry!(R, I, i, col, lri, lii, mr, mi, br, bi, cr, ci)
                    end
                end
            else
                for j in (k + 2):n
                    ok₁ && _update_column!(R, I, j, k, n)
                end
                for j in (k + 2):n
                    ok₂ && _update_column!(R, I, j, k + 1, n)
                end
            end
            k += 2
        end
    end
    F.nonsingular[] = nonsingular
    return F
end

@noinline function _factorize_loop_inplace!(F::SplitLU, k0::Int = 1)
    R, I, ipiv, inv_re, inv_im = F.re, F.im, F.ipiv, F.inv_re, F.inv_im
    n = size(R, 1)
    nonsingular = true
    @inbounds for k in k0:n
        ok = _pivot_column!(R, I, ipiv, inv_re, inv_im, k, n)
        nonsingular &= ok
        ok || continue
        for j in (k + 1):n
            _update_column!(R, I, j, k, n)
        end
    end
    F.nonsingular[] = nonsingular
    return F
end

@noinline function _ldiv_lapack!(x::AbstractVector{<:Complex}, F::SplitLU, b::AbstractVector)
    rhs = F.lapack_rhs
    @inbounds for i in eachindex(rhs)
        rhs[i] = ComplexF64(b[i])
    end
    LinearAlgebra.LAPACK.getrs!('N', F.lapack_A, F.lapack_ipiv, rhs)
    @inbounds for i in eachindex(rhs)
        x[i] = rhs[i]
    end
    return x
end

@noinline function _ldiv_lapack_in_place!(F::SplitLU, trans::Char)
    rhs = F.lapack_rhs
    xr, xi = F.xre, F.xim
    @inbounds for i in eachindex(rhs)
        rhs[i] = complex(xr[i], xi[i])
    end
    LinearAlgebra.LAPACK.getrs!(trans, F.lapack_A, F.lapack_ipiv, rhs)
    @inbounds for i in eachindex(rhs)
        v = rhs[i]
        xr[i] = real(v)
        xi[i] = imag(v)
    end
    return F
end

"""
    ldiv!(x, F::SplitLU, b)

Solve the linear system `Ax = b` using the factorization `F` of `A`. Here, `x` and `b` may be the same vector.
"""
function LinearAlgebra.ldiv!(
        x::AbstractVector{<:Complex},
        F::SplitLU,
        b::AbstractVector,
    )
    n = size(F.re, 1)
    length(x) == length(b) == n || _la_dimension_error("expected vectors of length ", n)
    n == 0 && return x
    USE_LAPACK && F.use_lapack && return _ldiv_lapack!(x, F, b)
    xr, xi = F.xre, F.xim
    @inbounds for i in 1:n
        xr[i] = real(b[i])
        xi[i] = imag(b[i])
    end
    _ldiv_split_in_place!(F)
    @inbounds for i in 1:n
        x[i] = complex(xr[i], xi[i])
    end
    return x
end

# Solve A x = b in-place on `F.xre`, `F.xim` (RHS in, solution out).
@eval function _ldiv_split_in_place!(F::SplitLU)
    n = size(F.re, 1)
    n == 0 && return F
    USE_LAPACK && F.use_lapack && return _ldiv_lapack_in_place!(F, 'N')
    $([:(n == $i && return _ldiv_unrolled_inplace!(F, Val($i))) for i in 1:UNROLLED_SOLVE_MAX]...)
    return _ldiv_tiled_inplace!(F)
end

@noinline function _cdiv_safe(br::Float64, bi::Float64, ar::Float64, ai::Float64)
    z = ComplexF64(br, bi) / ComplexF64(ar, ai)
    return real(z), imag(z)
end

@inline function _cdiv(br, bi, ar, ai)
    d = ar^2 + ai^2
    bd = br^2 + bi^2
    if (1.0e-290 < d < 1.0e290) & ((1.0e-290 < bd < 1.0e290) | ((br == 0.0) & (bi == 0.0)))
        return (br * ar + bi * ai) / d, (bi * ar - br * ai) / d
    end
    return _cdiv_safe(Float64(br), Float64(bi), Float64(ar), Float64(ai))
end

@inline function _cdiv_cached(br::Float64, bi::Float64, ir::Float64, ii::Float64, ar::Float64, ai::Float64)
    yr = muladd(br, ir, -bi * ii)
    yi = muladd(br, ii, bi * ir)
    if isfinite(yr) && isfinite(yi) && (abs(yr) > 1.0e-290 || abs(yi) > 1.0e-290 || (br == 0.0 && bi == 0.0))
        return yr, yi
    end
    return _cdiv_safe(br, bi, ar, ai)
end

# Left-looking solve in tiles of four rows. The short tile comes first, so every
# later tile has exactly four rows and no remainder loop exists.
@inline _load4(v, i) = @inbounds (v[i], v[i + 1], v[i + 2], v[i + 3])
@inline _load4(A, i, j) = @inbounds (A[i, j], A[i + 1, j], A[i + 2, j], A[i + 3, j])
@inline _tile_axpy(yr, yi, lr, li, br, bi) = (
    ntuple(k -> @inbounds(muladd(-lr[k], br, muladd(li[k], bi, yr[k]))), Val(4)),
    ntuple(k -> @inbounds(muladd(-lr[k], bi, muladd(-li[k], br, yi[k]))), Val(4)),
)
@inline _tile_entry(yr, yi, R, I, i, j, xr, xi) = @inbounds (
    muladd(-R[i, j], xr, muladd(I[i, j], xi, yr)),
    muladd(-R[i, j], xi, muladd(-I[i, j], xr, yi)),
)
@noinline function _ldiv_tiled_inplace!(F::SplitLU)
    R, I, ipiv, xr, xi, inv_re, inv_im = F.re, F.im, F.ipiv, F.xre, F.xim, F.inv_re, F.inv_im
    n = size(R, 1)
    short = n & 3
    @inbounds begin
        for k in 1:(n - 1)
            p = ipiv[k]
            1 <= p <= n || _la_dimension_error("invalid pivot index")
            xr[k], xr[p] = xr[p], xr[k]
            xi[k], xi[p] = xi[p], xi[k]
        end
        for i in 2:short
            ar, ai = xr[i], xi[i]
            for j in 1:(i - 1)
                ar, ai = _tile_entry(ar, ai, R, I, i, j, xr[j], xi[j])
            end
            xr[i], xi[i] = ar, ai
        end
        for t in (short + 1):4:n
            yr, yi = _load4(xr, t), _load4(xi, t)
            for j in 1:(t - 1)
                yr, yi = _tile_axpy(yr, yi, _load4(R, t, j), _load4(I, t, j), xr[j], xi[j])
            end
            a1, b1 = yr[1], yi[1]
            a2, b2 = _tile_entry(yr[2], yi[2], R, I, t + 1, t, a1, b1)
            a3, b3 = _tile_entry(yr[3], yi[3], R, I, t + 2, t, a1, b1)
            a4, b4 = _tile_entry(yr[4], yi[4], R, I, t + 3, t, a1, b1)
            a3, b3 = _tile_entry(a3, b3, R, I, t + 2, t + 1, a2, b2)
            a4, b4 = _tile_entry(a4, b4, R, I, t + 3, t + 1, a2, b2)
            a4, b4 = _tile_entry(a4, b4, R, I, t + 3, t + 2, a3, b3)
            xr[t], xr[t + 1], xr[t + 2], xr[t + 3] = a1, a2, a3, a4
            xi[t], xi[t + 1], xi[t + 2], xi[t + 3] = b1, b2, b3, b4
        end
        for t in (n - 3):-4:(short + 1)
            yr, yi = _load4(xr, t), _load4(xi, t)
            for j in n:-1:(t + 4)
                yr, yi = _tile_axpy(yr, yi, _load4(R, t, j), _load4(I, t, j), xr[j], xi[j])
            end
            a4, b4 = _tile_div(yr[4], yi[4], F, t + 3)
            a3, b3 = _tile_entry(yr[3], yi[3], R, I, t + 2, t + 3, a4, b4)
            a2, b2 = _tile_entry(yr[2], yi[2], R, I, t + 1, t + 3, a4, b4)
            a1, b1 = _tile_entry(yr[1], yi[1], R, I, t, t + 3, a4, b4)
            a3, b3 = _tile_div(a3, b3, F, t + 2)
            a2, b2 = _tile_entry(a2, b2, R, I, t + 1, t + 2, a3, b3)
            a1, b1 = _tile_entry(a1, b1, R, I, t, t + 2, a3, b3)
            a2, b2 = _tile_div(a2, b2, F, t + 1)
            a1, b1 = _tile_entry(a1, b1, R, I, t, t + 1, a2, b2)
            a1, b1 = _tile_div(a1, b1, F, t)
            xr[t], xr[t + 1], xr[t + 2], xr[t + 3] = a1, a2, a3, a4
            xi[t], xi[t + 1], xi[t + 2], xi[t + 3] = b1, b2, b3, b4
        end
        for i in short:-1:1
            ar, ai = xr[i], xi[i]
            for j in n:-1:(i + 1)
                ar, ai = _tile_entry(ar, ai, R, I, i, j, xr[j], xi[j])
            end
            xr[i], xi[i] = _tile_div(ar, ai, F, i)
        end
    end
    return F
end
@inline _tile_div(ar, ai, F::SplitLU, i) =
    @inbounds _cdiv_cached(ar, ai, F.inv_re[i], F.inv_im[i], F.re[i, i], F.im[i, i])

# Static unrolled in-place kernels for small n.
function _factorize_unrolled_expr(N::Int)
    r(i, j) = Symbol(:r_, i, :_, j)
    m(i, j) = Symbol(:m_, i, :_, j)
    body = Expr[:(fallback_k = 0)]
    for j in 1:N, i in 1:N
        push!(body, :($(r(i, j)) = R[$i, $j]; $(m(i, j)) = I[$i, $j]))
    end
    store_all = Expr[:(R[$i, $j] = $(r(i, j)); I[$i, $j] = $(m(i, j))) for j in 1:N for i in 1:N]
    for k in 1:N
        push!(body, :(kp = $k; amax = $(r(k, k))^2 + $(m(k, k))^2))
        for i in (k + 1):N
            push!(
                body, quote
                    a = $(r(i, k))^2 + $(m(i, k))^2
                    kp = ifelse(a > amax, $i, kp)
                    amax = ifelse(a > amax, a, amax)
                end
            )
        end
        push!(
            body, quote
                if !(1.0e-290 < amax < 1.0e290)
                    fallback_k = $k
                    @goto fallback
                end
            end
        )
        push!(body, :(ipiv[$k] = kp))
        for i in (k + 1):N, j in 1:N
            push!(
                body, quote
                    s = kp == $i
                    $(r(k, j)), $(r(i, j)) = ifelse(s, $(r(i, j)), $(r(k, j))), ifelse(s, $(r(k, j)), $(r(i, j)))
                    $(m(k, j)), $(m(i, j)) = ifelse(s, $(m(i, j)), $(m(k, j))), ifelse(s, $(m(k, j)), $(m(i, j)))
                end
            )
        end
        push!(body, :(ir = $(r(k, k)) / amax; ii = -$(m(k, k)) / amax; inv_re[$k] = ir; inv_im[$k] = ii))
        for i in (k + 1):N
            push!(
                body, :(
                    ($(r(i, k)), $(m(i, k))) =
                        ($(r(i, k)) * ir - $(m(i, k)) * ii, $(r(i, k)) * ii + $(m(i, k)) * ir)
                )
            )
        end
        for j in (k + 1):N, i in (k + 1):N
            push!(
                body, :(
                    ($(r(i, j)), $(m(i, j))) = (
                        muladd(-$(r(i, k)), $(r(k, j)), muladd($(m(i, k)), $(m(k, j)), $(r(i, j)))),
                        muladd(-$(r(i, k)), $(m(k, j)), muladd(-$(m(i, k)), $(r(k, j)), $(m(i, j)))),
                    )
                )
            )
        end
    end
    append!(body, store_all)
    return quote
        R, I, ipiv, inv_re, inv_im = F.re, F.im, F.ipiv, F.inv_re, F.inv_im
        @inbounds begin
            $(body...)
            F.nonsingular[] = true
            return F
            @label fallback
            $(store_all...)
        end
        return _factorize_loop_inplace!(F, fallback_k)
    end
end

function _ldiv_unrolled_expr(N::Int)
    xr(i) = Symbol(:xr_, i)
    xi(i) = Symbol(:xi_, i)
    axpy(i, j) = :(
        ($(xr(i)), $(xi(i))) = (
            muladd(-R[$i, $j], $(xr(j)), muladd(I[$i, $j], $(xi(j)), $(xr(i)))),
            muladd(-R[$i, $j], $(xi(j)), muladd(-I[$i, $j], $(xr(j)), $(xi(i)))),
        )
    )
    # Apply the recorded swaps once before loading the right-hand side
    # into registers. Comparing every pair would take O(N²) selections.
    body = Expr[
        quote
            for k in 1:$(N - 1)
                p = ipiv[k]
                1 <= p <= $N || _la_dimension_error("invalid pivot index")
                xre[k], xre[p] = xre[p], xre[k]
                xim[k], xim[p] = xim[p], xim[k]
            end
        end,
    ]
    for i in 1:N
        push!(body, :($(xr(i)) = xre[$i]; $(xi(i)) = xim[$i]))
    end
    for j in 1:N, i in (j + 1):N
        push!(body, axpy(i, j))
    end
    for j in N:-1:1
        push!(body, :(($(xr(j)), $(xi(j))) = _cdiv_cached($(xr(j)), $(xi(j)), inv_re[$j], inv_im[$j], R[$j, $j], I[$j, $j])))
        for i in 1:(j - 1)
            push!(body, axpy(i, j))
        end
    end
    for i in 1:N
        push!(body, :(xre[$i] = $(xr(i)); xim[$i] = $(xi(i))))
    end
    return quote
        R, I, ipiv, xre, xim, inv_re, inv_im = F.re, F.im, F.ipiv, F.xre, F.xim, F.inv_re, F.inv_im
        @inbounds begin
            $(body...)
        end
        F
    end
end

for N in 1:UNROLLED_LU_MAX
    @eval @noinline _factorize_unrolled_inplace!(F::SplitLU, ::Val{$N}) = $(_factorize_unrolled_expr(N))
end
for N in 1:UNROLLED_SOLVE_MAX
    @eval @noinline _ldiv_unrolled_inplace!(F::SplitLU, ::Val{$N}) = $(_ldiv_unrolled_expr(N))
end
