# Use non-strided storage for the Julia factors. This selects the generic
# LinearAlgebra methods for factorization, LU solves and Cholesky solves.
# Calling the copying qr/lu methods could restore strided storage.
@static if USE_LAPACK
    _dense_qr(A, args...) = LinearAlgebra.qr(A, args...)
    _least_squares_factor(A) = LinearAlgebra.qr(A)
    _least_squares_solve(F, b) = F \ b
    _dense_lu(A; check = true) = LinearAlgebra.lu(A; check)
    _dense_lu!(A) = LinearAlgebra.lu!(A)
    _dense_det(A) = LinearAlgebra.det(A)
    _dense_inv(A) = inv(A)
    _solve_adjoint_upper(R, b) = LinearAlgebra.UpperTriangular(R)' \ b
    _dense_cholesky!(A) = LinearAlgebra.cholesky!(LinearAlgebra.Symmetric(A))
    _dense_solve(A, b) = A \ b
else
    struct _JuliaMatrix{T} <: AbstractMatrix{T}
        data::Matrix{T}
    end
    Base.size(A::_JuliaMatrix) = size(A.data)
    Base.IndexStyle(::Type{<:_JuliaMatrix}) = IndexLinear()
    Base.@propagate_inbounds Base.getindex(A::_JuliaMatrix, i::Int) = A.data[i]
    Base.@propagate_inbounds Base.setindex!(A::_JuliaMatrix, v, i::Int) = (A.data[i] = v)
    _dense_qr(A, args...) = LinearAlgebra.qr!(_JuliaMatrix(Matrix(A)), args...)

    # The generic QR backslash operator also compiles a wide-matrix branch
    # with a LAPACK triangular solve. These two callers always have m >= n.
    # Do not equilibrate rows here: that changes the least-squares objective.
    function _least_squares_factor(A)
        F = SplitQR(size(A, 1), size(A, 2); equilibrate = false)
        factorize!(F, A)
    end
    function _least_squares_solve(F, b)
        LinearAlgebra.issuccess(F) || throw(LinearAlgebra.SingularException(0))
        LinearAlgebra.ldiv!(zeros(ComplexF64, F.n), F, b)
    end
    _dense_lu(A; check = true) = LinearAlgebra.lu!(_JuliaMatrix(Matrix(A)); check)
    _dense_lu!(A) = LinearAlgebra.lu!(_JuliaMatrix(A))
    _dense_det(A) = LinearAlgebra.det(_dense_lu(A; check = false))
    _dense_inv(A) = _dense_lu(A) \ Matrix{eltype(A)}(LinearAlgebra.I, size(A)...)
    _solve_adjoint_upper(R, b) = LinearAlgebra.UpperTriangular(_JuliaMatrix(R))' \ b
    _dense_cholesky!(A) = LinearAlgebra.cholesky!(LinearAlgebra.Symmetric(_JuliaMatrix(A)))
    _dense_solve(A, b) = _dense_lu(A) \ b
end

# Ref-counted BLAS single-thread guard for multithreaded Julia worker pools.
# Prevents OpenBLAS/MKL thread-pool oversubscription and contention when spawned
# Julia tasks call BLAS/LAPACK (`mul!`, `svd`, `qr`, `lu`, `eigen`, `zgetrf!`, `zgetri!`).
const _BLAS_GUARD_LOCK = ReentrantLock()
const _BLAS_GUARD_COUNT = Ref{Int}(0)
const _BLAS_GUARD_SAVED = Ref{Int}(1)

@noinline function _blas_guard_enter!()
    @static if !WASM_BUILD
        lock(_BLAS_GUARD_LOCK) do
            c = _BLAS_GUARD_COUNT[]
            if c == 0
                prev = LinearAlgebra.BLAS.get_num_threads()
                _BLAS_GUARD_SAVED[] = prev
                prev > 1 && LinearAlgebra.BLAS.set_num_threads(1)
            end
            _BLAS_GUARD_COUNT[] = c + 1
        end
    end
    return nothing
end

@noinline function _blas_guard_exit!()
    @static if !WASM_BUILD
        lock(_BLAS_GUARD_LOCK) do
            c = _BLAS_GUARD_COUNT[] - 1
            _BLAS_GUARD_COUNT[] = c
            if c == 0
                prev = _BLAS_GUARD_SAVED[]
                prev > 1 && LinearAlgebra.BLAS.set_num_threads(prev)
            end
        end
    end
    return nothing
end

@inline function with_single_blas_thread(f::F) where {F}
    _blas_guard_enter!()
    try
        return f()
    finally
        _blas_guard_exit!()
    end
end


# Equilibrated truncated-SVD / Levenberg–Marquardt solver for arbitrary m × N matrices
# (handles underdetermined m < N, overdetermined m > N, and rank-deficient manifolds like
# Demazure essential matrix or SO(3) cleanly).
function _damped_svd_solve(
        A::AbstractMatrix{ComplexF64}, rhs::AbstractVector{ComplexF64};
        tol::Float64 = 1.0e-11, reg::Float64 = 0.0
    )
    m, N = size(A)
    m == 0 && return (zeros(ComplexF64, N), true, 1.0, 0)
    # Row-equilibrate A and rhs so multi-scale equations don't distort rank truncation
    Ae = Matrix{ComplexF64}(undef, m, N)
    be = Vector{ComplexF64}(undef, m)
    @inbounds for i in 1:m
        rm = 0.0
        for j in 1:N
            a = abs(A[i, j])
            a > rm && (rm = a)
        end
        if rm > 0.0 && isfinite(rm)
            s = inv(rm)
            for j in 1:N
                Ae[i, j] = A[i, j] * s
            end
            be[i] = rhs[i] * s
        else
            for j in 1:N
                Ae[i, j] = zero(ComplexF64)
            end
            be[i] = rhs[i]
        end
    end
    sv = _svd(Ae)
    S = sv.S
    (isempty(S) || !isfinite(S[1]) || S[1] == 0.0) &&
        return (zeros(ComplexF64, N), false, Inf, 0)
    thresh = tol * S[1]
    rk = count(>(thresh), S)
    utr = sv.U' * be
    @inbounds for i in eachindex(S)
        si = S[i]
        if reg > 0.0
            utr[i] *= si / (si * si + reg)
        elseif si > thresh
            utr[i] /= si
        else
            utr[i] = zero(ComplexF64)
        end
    end
    sol = sv.V * utr
    cond_est = rk > 0 ? (S[1] / S[rk]) : Inf
    return (sol, all(isfinite, sol), cond_est, rk)
end
