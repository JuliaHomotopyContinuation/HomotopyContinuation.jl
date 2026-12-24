# One-sided cyclic Jacobi for real and complex dense matrices. Work on the
# columns of A (or A' for a wide matrix), never on a formed Gram matrix.
# The same rotations accumulate the right singular vectors when requested.
const _SVDScalar = Union{Float64, ComplexF64}

function _normalize_column!(A, j)
    scale = 0.0
    ssq = 1.0
    @inbounds for i in axes(A, 1)
        a = abs(A[i, j])
        if a > scale
            ssq = 1.0 + ssq * (scale / a)^2
            scale = a
        elseif a != 0.0
            ssq += (a / scale)^2
        end
    end
    nrm = scale * sqrt(ssq)
    isfinite(nrm) || throw(ArgumentError("nonfinite SVD input or column norm"))
    nrm == 0.0 && return nrm
    @inbounds for i in axes(A, 1)
        A[i, j] = nrm >= floatmin(Float64) ? A[i, j] / nrm : (A[i, j] / scale) / sqrt(ssq)
    end
    return nrm
end

@inline function _jacobi_rotate!(A, p, q, c, sp, sq)
    return @inbounds for i in axes(A, 1)
        x, y = A[i, p], A[i, q]
        A[i, p] = c * x - sp * y
        A[i, q] = conj(sq) * x + c * y
    end
end

function _jacobi_sweeps!(B::Matrix{T}, V, S, max_sweeps) where {T}
    m, n = size(B)
    tol = max(8.0, sqrt(Float64(m))) * eps(Float64)
    @inbounds for j in 1:n
        S[j] = _normalize_column!(B, j)
    end
    @inbounds for _ in 1:max_sweeps
        changed = false
        for p in 1:(n - 1), q in (p + 1):n
            a, b = S[p], S[q]
            (a == 0.0 || b == 0.0) && continue
            # Normalize before computing the inner product to avoid squaring
            # the input scale. The phase makes the 2-by-2 rotation real.
            d = zero(T)
            for i in 1:m
                d += conj(B[i, p]) * B[i, q]
            end
            cross = abs(d)
            cross <= tol && continue
            ratio = min(a, b) / max(a, b)
            delta = (1 - ratio) * (1 + ratio)
            off = 2 * ratio * cross
            # B holds unit columns. Form tan(θ)/ratio directly so the
            # rotation of the smaller column survives even if ratio underflows.
            slope = copysign(2 * cross / (delta + hypot(delta, off)), b - a)
            t = slope * ratio
            c = inv(sqrt(1 + t * t))
            large = (c * slope) * (conj(d) / cross)
            small = large * (ratio * ratio)
            sp, sq = a <= b ? (large, small) : (small, large)
            _jacobi_rotate!(B, p, q, c, sp, sq)
            s = large * ratio
            V === nothing || _jacobi_rotate!(V, p, q, c, s, s)
            S[p] = a * _normalize_column!(B, p)
            S[q] = b * _normalize_column!(B, q)
            isfinite(S[p]) && isfinite(S[q]) || throw(OverflowError("SVD norm overflow"))
            changed = true
        end
        changed || return
    end
    throw(ErrorException("Jacobi SVD did not converge"))
end

function _swap_columns!(A, p, q)
    return @inbounds for i in axes(A, 1)
        A[i, p], A[i, q] = A[i, q], A[i, p]
    end
end

# Deterministically complete an orthonormal basis for zero singular values
# and full rectangular factors. Select the least represented coordinate,
# then project twice to remove roundoff from the first pass.
function _complete_column!(U::Matrix{T}, j) where {T}
    pivot, best = 1, Inf
    @inbounds for i in axes(U, 1)
        used = 0.0
        for k in 1:(j - 1)
            used += abs2(U[i, k])
        end
        if used < best
            pivot, best = i, used
        end
    end
    U[pivot, j] = one(T)
    @inbounds for _ in 1:2, k in 1:(j - 1)
        d = zero(T)
        for i in axes(U, 1)
            d += conj(U[i, k]) * U[i, j]
        end
        for i in axes(U, 1)
            U[i, j] -= U[i, k] * d
        end
    end
    return _normalize_column!(U, j) > 0.0 || throw(ErrorException("SVD basis completion failed"))
end

function _jacobi_svd(
        A::AbstractMatrix{T}, ::Val{vectors} = Val(true);
        full::Bool = false, max_sweeps::Int = 100
    ) where {T <: _SVDScalar, vectors}
    wide = size(A, 1) < size(A, 2)
    B = wide ? Matrix{T}(adjoint(A)) : Matrix{T}(A)
    m, n = size(B)
    S = zeros(Float64, n)
    V = vectors ? zeros(T, n, n) : nothing
    if vectors
        for i in 1:n
            V[i, i] = one(T)
        end
    end
    _jacobi_sweeps!(B, V, S, max_sweeps)
    for j in 1:n
        p = j
        for k in (j + 1):n
            S[k] > S[p] && (p = k)
        end
        if p != j
            S[p], S[j] = S[j], S[p]
            if vectors
                _swap_columns!(B, p, j)
                _swap_columns!(V, p, j)
            end
        end
    end
    vectors || return S
    U = zeros(T, m, full ? m : n)
    for j in axes(U, 2)
        if j <= n && S[j] > 0.0
            @inbounds for i in 1:m
                U[i, j] = B[i, j]
            end
        else
            _complete_column!(U, j)
        end
    end
    return wide ? LinearAlgebra.SVD(V, S, Matrix{T}(adjoint(U))) :
        LinearAlgebra.SVD(U, S, Matrix{T}(adjoint(V)))
end

# Select methods at package load. The portable methods have no LAPACK
# recovery path, even if a Jacobi iteration fails.
@static if USE_LAPACK
    _svd(A; full = false) = LinearAlgebra.svd(A; full)
    _svdvals(A) = LinearAlgebra.svdvals(A)
    _svdvals!(A) = LinearAlgebra.svdvals!(A)
    _cond2(A) = LinearAlgebra.cond(A)
    _nullspace(A; rtol) = LinearAlgebra.nullspace(A; rtol)
    _numerical_rank(A; atol) = LinearAlgebra.rank(A; atol)

    # Preallocated LAPACK zgesdd('S'/'N') workspace for zero-allocation repeated thin SVDs
    # and singular-value/condition queries (cached per task by `(m, n)`).
    struct _SVDWorkspace
        m::Int
        n::Int
        A::Matrix{ComplexF64}
        U::Matrix{ComplexF64}
        S::Vector{Float64}
        Vt::Matrix{ComplexF64}
        work::Vector{ComplexF64}
        rwork::Vector{Float64}
        iwork::Vector{LinearAlgebra.BlasInt}
        info::Base.RefValue{LinearAlgebra.BlasInt}
    end

    function _SVDWorkspace(m::Int, n::Int)
        k = min(m, n)
        A = Matrix{ComplexF64}(undef, m, n)
        U = Matrix{ComplexF64}(undef, m, k)
        S = Vector{Float64}(undef, k)
        Vt = Matrix{ComplexF64}(undef, k, n)
        rwork = Vector{Float64}(undef, max(1, k * max(5 * k + 7, 2 * max(m, n) + 2 * k + 1)))
        iwork = Vector{LinearAlgebra.BlasInt}(undef, max(1, 8 * k))
        work = Vector{ComplexF64}(undef, 1)
        info = Ref{LinearAlgebra.BlasInt}(0)
        if k > 0
            ccall(
                (LinearAlgebra.BLAS.@blasfunc(zgesdd_), LinearAlgebra.LAPACK.libblastrampoline), Cvoid,
                (
                    Ref{UInt8}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                    Ptr{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Clong,
                ),
                UInt8('S'), m, n, A, max(1, m), S, U, max(1, m), Vt, max(1, k),
                work, -1, rwork, iwork, info, 1
            )
            lw = max(1, Int(real(work[1])))
            ccall(
                (LinearAlgebra.BLAS.@blasfunc(zgesdd_), LinearAlgebra.LAPACK.libblastrampoline), Cvoid,
                (
                    Ref{UInt8}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt},
                    Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                    Ptr{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Clong,
                ),
                UInt8('N'), m, n, A, max(1, m), S, U, max(1, m), Vt, max(1, k),
                work, -1, rwork, iwork, info, 1
            )
            lw = max(lw, Int(real(work[1])))
            resize!(work, lw)
        end
        _SVDWorkspace(m, n, A, U, S, Vt, work, rwork, iwork, info)
    end

    @noinline function _get_svd_workspace(m::Int, n::Int)::_SVDWorkspace
        (m > 128 || n > 128) && return _SVDWorkspace(m, n)
        tls = task_local_storage()
        cache = get(tls, :_hc_svd_ws, nothing)
        if cache === nothing
            cache = Dict{Tuple{Int, Int}, _SVDWorkspace}()
            tls[:_hc_svd_ws] = cache
        end
        d = cache::Dict{Tuple{Int, Int}, _SVDWorkspace}
        W = get(d, (m, n), nothing)
        if W === nothing
            W = _SVDWorkspace(m, n)
            length(d) < 32 && (d[(m, n)] = W)
        end
        W
    end

    function _svd!(W::_SVDWorkspace, M::Matrix{ComplexF64})
        m, n = W.m, W.n
        k = min(m, n)
        k == 0 && return LinearAlgebra.SVD(W.U, W.S, W.Vt)
        copyto!(W.A, M)
        ccall(
            (LinearAlgebra.BLAS.@blasfunc(zgesdd_), LinearAlgebra.LAPACK.libblastrampoline), Cvoid,
            (
                Ref{UInt8}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                Ptr{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Clong,
            ),
            UInt8('S'), m, n, W.A, max(1, m), W.S, W.U, max(1, m), W.Vt, max(1, k),
            W.work, length(W.work), W.rwork, W.iwork, W.info, 1
        )
        W.info[] == 0 || return LinearAlgebra.svd(M)
        LinearAlgebra.SVD(W.U, W.S, W.Vt)
    end

    function _svdvals_ws!(W::_SVDWorkspace, M::Matrix{ComplexF64})::Bool
        m, n = W.m, W.n
        k = min(m, n)
        k == 0 && return true
        copyto!(W.A, M)
        ccall(
            (LinearAlgebra.BLAS.@blasfunc(zgesdd_), LinearAlgebra.LAPACK.libblastrampoline), Cvoid,
            (
                Ref{UInt8}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt},
                Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64},
                Ptr{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Clong,
            ),
            UInt8('N'), m, n, W.A, max(1, m), W.S, W.U, max(1, m), W.Vt, max(1, k),
            W.work, length(W.work), W.rwork, W.iwork, W.info, 1
        )
        W.info[] == 0
    end

    function _svdvals(A::Matrix{ComplexF64})
        m, n = size(A)
        (m == 0 || n == 0 || m > 128 || n > 128) && return LinearAlgebra.svdvals(A)
        all(isfinite, A) || return LinearAlgebra.svdvals(A)
        W = _get_svd_workspace(m, n)
        _svdvals_ws!(W, A) ? copy(W.S) : LinearAlgebra.svdvals(A)
    end

    function _cond2(A::Matrix{ComplexF64})
        m, n = size(A)
        (m == 0 || n == 0 || m > 128 || n > 128) && return LinearAlgebra.cond(A)
        all(isfinite, A) || return LinearAlgebra.cond(A)
        W = _get_svd_workspace(m, n)
        if _svdvals_ws!(W, A)
            S = W.S
            return @inbounds(S[end] == 0.0 ? Inf : S[1] / S[end])
        end
        LinearAlgebra.cond(A)
    end
else
    _svd(A; full = false) = _jacobi_svd(A; full)
    _svdvals(A) = _jacobi_svd(A, Val(false))
    _svdvals!(A) = _svdvals(A)
    function _cond2(A)
        S = _svdvals(A)
        isempty(S) && return 0.0
        S[end] == 0.0 ? Inf : S[1] / S[end]
    end
    function _nullspace(A; rtol)
        F = _svd(A; full = size(A, 1) < size(A, 2))
        r = isempty(F.S) ? 0 : count(>(rtol * F.S[1]), F.S)
        Matrix(F.V[:, (r + 1):end])
    end
    _numerical_rank(A; atol) = count(>(atol), _svdvals(A))
    struct _SVDWorkspace end
    _SVDWorkspace(::Int, ::Int) = _SVDWorkspace()
    _get_svd_workspace(::Int, ::Int) = _SVDWorkspace()
    _svd!(::_SVDWorkspace, M::Matrix{ComplexF64}) = _svd(M)
end
