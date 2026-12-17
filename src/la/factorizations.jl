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
