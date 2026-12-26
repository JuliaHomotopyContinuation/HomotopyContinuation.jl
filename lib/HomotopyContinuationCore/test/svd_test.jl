using HomotopyContinuationCore, LinearAlgebra, Test, Random

@testset "Jacobi SVD" begin
    rng = Xoshiro(17)
    for T in (Float64, ComplexF64)
        for (m, n) in ((0, 0), (0, 3), (3, 0), (1, 3), (3, 3), (4, 7), (9, 5))
            k = min(m, n)
            A = randn(rng, T, m, n)
            for B in (A, zeros(T, m, n), fill(T(1.0e150), m, n), 1.0e-200A, 1.0e200A)
                original = copy(B)
                expected = svdvals(B)
                for full in (false, true)
                    F = HomotopyContinuationCore.LA._jacobi_svd(B; full)
                    p, q = full ? (m, n) : (k, k)
                    @test size(F.U) == (m, p)
                    @test size(F.Vt) == (q, n)
                    @test F.U' * F.U ≈ Matrix{T}(I, p, p) atol = 2.0e-12
                    @test F.Vt * F.V ≈ Matrix{T}(I, q, q) atol = 2.0e-12
                    @test F.U[:, 1:k] * Diagonal(F.S) * F.Vt[1:k, :] ≈ B rtol = 2.0e-12
                    @test issorted(F.S; rev = true) && all(>=(0), F.S)
                    @test F.S ≈ expected rtol = 2.0e-12
                    @test HomotopyContinuationCore.LA._jacobi_svd(B, Val(false)) == F.S
                end
                @test HomotopyContinuationCore.LA._svdvals(B) ≈ expected rtol = 2.0e-12
                @test HomotopyContinuationCore.LA._svdvals!(copy(B)) ≈ expected rtol = 2.0e-12
                @test B == original
            end
        end
    end
    F = HomotopyContinuationCore.LA._jacobi_svd([1.0e200 1.0e-200; 0.0 1.0e-200])
    @test F.S[1] ≈ 1.0e200
    @test F.S[2] ≈ 1.0e-200
    @test F.U' * F.U ≈ I
    @test_throws ArgumentError HomotopyContinuationCore.LA._jacobi_svd([NaN 1.0; 1.0 0.0])
    @test_throws ErrorException HomotopyContinuationCore.LA._jacobi_svd([1.0 2.0; 0.0 3.0]; max_sweeps = 0)
end

@testset "HomotopyContinuationCore dense factorization backend" begin
    rng = Xoshiro(123)
    for T in (Float64, ComplexF64)
        A, b = randn(rng, T, 4, 4), randn(rng, T, 4)
        @test HomotopyContinuationCore.LA._dense_det(A) ≈ det(A)
        @test HomotopyContinuationCore.LA._dense_inv(A) ≈ inv(A)
        @test HomotopyContinuationCore.LA._solve_adjoint_upper(A, b) ≈ UpperTriangular(A)' \ b
        @test HomotopyContinuationCore.LA._dense_solve(A, b) ≈ A \ b
        @test HomotopyContinuationCore.LA._dense_lu!(copy(A)) \ b ≈ A \ b
        @test (HomotopyContinuationCore.LA._dense_lu(A).factors isa StridedMatrix) == HomotopyContinuationCore.USE_LAPACK
        @test HomotopyContinuationCore.LA._cond2(A) ≈ cond(A)
        for (m, n) in ((5, 2), (4, 4), (2, 5))
            M = randn(rng, T, m, n)
            for F in (HomotopyContinuationCore.LA._dense_qr(M), HomotopyContinuationCore.LA._dense_qr(M, ColumnNorm()))
                @test (F.factors isa StridedMatrix) == HomotopyContinuationCore.USE_LAPACK
                @test Matrix(F.Q) * F.R ≈ (F isa QRPivoted ? M[:, F.p] : M)
            end
            N = HomotopyContinuationCore.LA._nullspace(M; rtol = 1.0e-12)
            @test size(N) == (n, max(n - m, 0))
            @test norm(M * N) <= 1.0e-12
            if m >= n && T == ComplexF64
                y = randn(rng, T, m)
                F = HomotopyContinuationCore.LA._least_squares_factor(M)
                @test HomotopyContinuationCore.LA._least_squares_solve(F, y) ≈ M \ y
            end
        end
    end
    A = [2.0 1.0; 1.0 2.0]
    @test HomotopyContinuationCore.LA._dense_cholesky!(copy(A)) \ [1.0, 0.0] ≈ [2 / 3, -1 / 3]
    M = ComplexF64[1 im; -im 1]
    @test HomotopyContinuationCore.LA._numerical_rank(M; atol = 1.0e-10) == 1
    @test first(HomotopyContinuationCore._probe_rank_and_nullspace(M, 1.0e-10, 0)) == 1
    b = M[:, 1]
    y, ok, _, r = HomotopyContinuationCore.LA._damped_svd_solve(M, b)
    @test ok && r == 1
    @test M * y ≈ b
    z, ok2, _, r2 = HomotopyContinuationCore.LA._damped_svd_solve(M[1:1, :], b[1:1])
    @test ok2 && r2 == 1
    @test z ≈ y
end
