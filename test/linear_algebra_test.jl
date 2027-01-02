@testset "SplitLU" begin
    using HomotopyContinuation.LA: SplitLU, factorize!

    @testset "solves match LAPACK (n = $n)" for n in (1, 2, 3, 5, 7, 8, 12, 13, 17, 48)
        A = randn(ComplexF64, n, n)
        F = factorize!(SplitLU(n), A)
        @test issuccess(F)
        # several right-hand sides with one factorization
        for _ in 1:3
            b = randn(ComplexF64, n)
            x = ldiv!(zeros(ComplexF64, n), F, b)
            @test x ≈ A \ b rtol = 1.0e-11
        end
        # in place
        b = randn(ComplexF64, n)
        @test ldiv!(copy(b), F, copy(b)) ≈ A \ b rtol = 1.0e-11
    end

    @testset "Unrolled kernels match loop arithmetic" begin
        rng = Random.Xoshiro(760)
        for n in 1:14, scale in (1.0, 1.0e-200, 1.0e200)
            A = scale .* randn(rng, ComplexF64, n, n)
            F = factorize!(SplitLU(n), A)
            G = HomotopyContinuation.LA._factorize_loop!(SplitLU(n), A)
            @test issuccess(F) && issuccess(G)
            @test F.ipiv == G.ipiv
            # Unrolled and `@simd` loop kernels both use `muladd`, which LLVM may
            # contract into FMA differently on x86_64 (~1 ULP). Compare L and U separately
            # so O(1) multipliers and O(scale) upper entries are both checked tightly.
            @test isapprox(tril(F.re, -1), tril(G.re, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(tril(F.im, -1), tril(G.im, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.re), triu(G.re); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.im), triu(G.im); rtol = 1.0e-13, atol = 0.0)
            b = A * randn(rng, ComplexF64, n)
            G.xre .= real.(b)
            G.xim .= imag.(b)
            HomotopyContinuation.LA._ldiv_tiled_inplace!(G)
            L = UnitLowerTriangular(complex.(G.re, G.im))
            U = UpperTriangular(complex.(G.re, G.im) ./ scale)
            c = b ./ scale
            for i in 1:n
                c[i], c[G.ipiv[i]] = c[G.ipiv[i]], c[i]
            end
            @test isapprox(U \ (L \ c), complex.(G.xre, G.xim); rtol = 1.0e-10, atol = 0.0)
            # Both kernels evaluate the same operations via `muladd`, which LLVM may
            # contract into FMA differently across unrolled vs. `@simd` codegen on x86_64.
            @test isapprox(ldiv!(b, F, b), complex.(G.xre, G.xim); rtol = 1.0e-13, atol = 0.0)
        end
    end

    @testset "Paired columns preserve pivot order and arithmetic" begin
        rng = Random.Xoshiro(762)
        for n in (15, 16, 17, 26, 35, 48), scale in (1.0, 1.0e-200, 1.0e200)
            A = scale .* randn(rng, ComplexF64, n, n)
            F = factorize!(SplitLU(n), A)
            G = HomotopyContinuation.LA._factorize_loop!(SplitLU(n), A)
            @test issuccess(F) && issuccess(G)
            @test F.ipiv == G.ipiv
            @test isapprox(tril(F.re, -1), tril(G.re, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(tril(F.im, -1), tril(G.im, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.re), triu(G.re); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.im), triu(G.im); rtol = 1.0e-13, atol = 0.0)
        end
    end

    @testset "Small solves apply a chain of pivot swaps" begin
        for n in 2:14
            A = circshift(Matrix{ComplexF64}(I, n, n), (1, 0))
            F = factorize!(SplitLU(n), A)
            @test F.ipiv[1:(n - 1)] == collect(2:n)
            b = ComplexF64[complex(i, n - i) for i in 1:n]
            @test ldiv!(b, F, b) == ComplexF64[complex(mod1(i + 1, n), n - mod1(i + 1, n)) for i in 1:n]
        end
    end

    @testset "pivoting" begin
        # zero leading entry and imaginary-only entries: wrong without row exchanges
        A = ComplexF64[0 2im 1; 3im 0 -1; 1 1 1]
        b = ComplexF64[1, 2im, 3]
        F = factorize!(SplitLU(3), A)
        @test F.ipiv[1] == 2
        @test ldiv!(zeros(ComplexF64, 3), F, b) ≈ A \ b rtol = 1.0e-14
        # badly ordered rows of very different magnitude: residual stays small
        n = 20
        A = randn(ComplexF64, n, n) .* (10.0 .^ (8 .* rand(n)))
        b = randn(ComplexF64, n)
        x = ldiv!(zeros(ComplexF64, n), factorize!(SplitLU(n), A), b)
        @test norm(A * x - b) / (opnorm(A, Inf) * norm(x)) < 1.0e-14
    end

    @testset "refactorization reuses the workspace" begin
        F = SplitLU(4)
        A₁, A₂ = randn(ComplexF64, 4, 4), randn(ComplexF64, 4, 4)
        b = randn(ComplexF64, 4)
        factorize!(F, A₁)
        factorize!(F, A₂)
        @test ldiv!(zeros(ComplexF64, 4), F, b) ≈ A₂ \ b rtol = 1.0e-12
    end

    @testset "singular" begin
        F = SplitLU(2)
        @test !issuccess(factorize!(F, ComplexF64[1 2; 2 4]))
        @test issuccess(factorize!(F, ComplexF64[1 2; 3 4]))
        @test_throws DimensionMismatch factorize!(SplitLU(2), zeros(ComplexF64, 3, 3))
    end

    @testset "two-pivot factorization equals the one-pivot loop (n = $n)" for n in (20, 21, 24)
        # also with zero pivot columns (one, or two adjacent) on either pivot of a pair
        for zero_cols in ((), (5,), (6,), (5, 6), (n,))
            A = randn(ComplexF64, n, n)
            A[:, collect(zero_cols)] .= 0
            F, G = factorize!(SplitLU(n), A), HomotopyContinuation.LA._factorize_loop!(SplitLU(n), A)
            @test isapprox(tril(F.re, -1), tril(G.re, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(tril(F.im, -1), tril(G.im, -1); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.re), triu(G.re); rtol = 1.0e-13, atol = 0.0) &&
                isapprox(triu(F.im), triu(G.im); rtol = 1.0e-13, atol = 0.0)
            @test F.ipiv == G.ipiv
            @test issuccess(F) == issuccess(G) == isempty(zero_cols)
        end
    end
end

@testset "ExtendedLU" begin
    using HomotopyContinuation.LA: ExtendedLU, factorize!
    setprecision(BigFloat, 512) do
        for (E, tol) in ((HomotopyContinuation.ComplexDF64, 1.0e-28), (HomotopyContinuation.ComplexQD, 1.0e-58)), n in (1, 3, 8, 17)
            A = E.(randn(ComplexF64, n, n)) .+ E.(randn(ComplexF64, n, n)) .* 1.0e-17
            b = E.(randn(ComplexF64, n))
            F = factorize!(ExtendedLU{E}(n), A)
            @test LinearAlgebra.issuccess(F)
            x = ldiv!(similar(b), F, b)
            # residual relative to |A| |x| + |b| at the working precision
            r = Complex{BigFloat}.(A) * Complex{BigFloat}.(x) .- Complex{BigFloat}.(b)
            s = abs.(Complex{BigFloat}.(A)) * abs.(Complex{BigFloat}.(x)) .+ abs.(Complex{BigFloat}.(b))
            @test Float64(maximum(abs.(r) ./ s)) < tol
        end
    end
    A = HomotopyContinuation.ComplexDF64[1 2; 2 4]
    @test !LinearAlgebra.issuccess(factorize!(ExtendedLU{HomotopyContinuation.ComplexDF64}(2), A))
end

@testset "SplitDDLU" begin
    using HomotopyContinuation.LA: SplitDDLU, factorize!
    E = HomotopyContinuation.ComplexDF64
    setprecision(BigFloat, 256) do
        for n in (1, 3, 8, 17)
            A = E.(randn(ComplexF64, n, n)) .+ E.(randn(ComplexF64, n, n)) .* 1.0e-17
            b = E.(randn(ComplexF64, n))
            F = factorize!(SplitDDLU(n), A)
            @test LinearAlgebra.issuccess(F)
            x = ldiv!(similar(b), F, b)
            r = Complex{BigFloat}.(A) * Complex{BigFloat}.(x) .- Complex{BigFloat}.(b)
            s = abs.(Complex{BigFloat}.(A)) * abs.(Complex{BigFloat}.(x)) .+ abs.(Complex{BigFloat}.(b))
            @test Float64(maximum(abs.(r) ./ s)) < 1.0e-28
            # in-place solve and the same pivots as ExtendedLU
            @test ldiv!(copy(b), F, copy(b)) == x
            @test F.ipiv == factorize!(HomotopyContinuation.ExtendedLU{E}(n), A).ipiv
        end
    end
    @test !LinearAlgebra.issuccess(factorize!(SplitDDLU(2), E[1 2; 2 4]))
end

@testset "LU contract: ldiv_adjoint!, inv_matrix!, condest_1norm" begin
    using HomotopyContinuation.LA: SplitLU, factorize!, ldiv_adjoint!, inv_matrix!, condest_1norm
    rng = Random.MersenneTwister(42)

    for n in (1, 2, 3, 7, 12, 24)
        A = randn(rng, ComplexF64, n, n)
        F = factorize!(SplitLU(n), A)
        b = randn(rng, ComplexF64, n)
        @test ldiv_adjoint!(zeros(ComplexF64, n), F, b) ≈ A' \ b rtol = 1.0e-12
        # in-place adjoint solve
        @test ldiv_adjoint!(copy(b), F, copy(b)) ≈ A' \ b rtol = 1.0e-12

        C = zeros(ComplexF64, n, n)
        inv_matrix!(C, F, zeros(ComplexF64, n), zeros(ComplexF64, n))
        @test C ≈ inv(A) rtol = 1.0e-12

        exact_c1 = opnorm(A, 1) * opnorm(inv(A), 1)
        est_c1 = condest_1norm(F, A)
        @test 0.25 * exact_c1 ≤ est_c1 ≤ 1.05 * exact_c1
    end

    # Ill-conditioned matrix (cond ~ 1e10) and singular matrix
    U = qr(randn(rng, ComplexF64, 10, 10)).Q |> Matrix
    V = qr(randn(rng, ComplexF64, 10, 10)).Q |> Matrix
    A_ill = U * Diagonal(exp10.(range(0, -10, length = 10))) * V'
    F_ill = factorize!(SplitLU(10), A_ill)
    exact_ill = opnorm(A_ill, 1) * opnorm(inv(A_ill), 1)
    est_ill = condest_1norm(F_ill, A_ill)
    @test 0.2 * exact_ill ≤ est_ill ≤ 1.05 * exact_ill

    F_sing = factorize!(SplitLU(2), ComplexF64[1 2; 2 4])
    @test condest_1norm(F_sing, ComplexF64[1 2; 2 4]) == Inf
end

@testset "Eight inverse columns per block for certification" begin
    HC = HomotopyContinuation
    rng = Random.Xoshiro(899)
    inverse_allocations(C, F, block) = @allocated HomotopyContinuation.LA.inverse_columns!(C, F, block)
    @test HC.LA.inverse_block(7) === nothing
    @test HC.LA.inverse_block(HC.LA.LAPACK_INV_MIN) === nothing
    @test_throws DimensionMismatch HC.LA.inverse_columns!(
        zeros(ComplexF64, 8, 8),
        HC.SplitLU(8), HC.LA.inverse_block(9)
    )
    for n in (8, 9, 15, 16, 31, 63)
        block = HC.LA.inverse_block(n)
        F = HC.SplitLU(n)
        C, ref = zeros(ComplexF64, n, n), zeros(ComplexF64, n, n)
        e, dx = zeros(ComplexF64, n), zeros(ComplexF64, n)
        for scale in (1.0, 1.0e-200, 1.0e200)
            A = scale .* randn(rng, ComplexF64, n, n)
            HC.factorize!(F, A)
            @test issuccess(F)
            HC.LA.inv_matrix!(ref, F, e, dx)
            @test HC.LA.invert_split_lu!(C, F, e, block)
            # 8-column batched and 1-column scalar solves both use `muladd`, which LLVM
            # may contract into FMA differently on x86_64 (~1 ULP).
            @test isapprox(C, ref; rtol = 1.0e-13, atol = 0.0)
            @test norm(C * A - I, Inf) < 1.0e-11
            @test inverse_allocations(C, F, block) == 0
        end
        HC.factorize!(F, zeros(ComplexF64, n, n))
        @test !HC.LA.invert_split_lu!(C, F, e, block)
        @test_throws ArgumentError HC.LA.inverse_columns!(C, F, block)
    end

    # Check the certificate with a partial last block and a known regular root.
    n = 9
    @var x[1:n]
    F = InterpretedSystem(System([4 * x[i]^2 + x[mod1(i + 1, n)] - 5 for i in 1:n], x))
    cache = HC.Certification.CertifyCache(F; lu = HC.SplitLU(n))
    z = fill(ComplexF64(1.0, 1.0e-14), n)
    cert = HC.Certification.certify_endpoint!(cache, z, nothing, 1; real_system = true, pre_refined = true)
    @test is_certified(cert) && cert.precision == 53
    ref = similar(cache.C)
    HC.LA.inv_matrix!(ref, cache.LU, cache.e, cache.Δ)
    @test isapprox(cache.C, ref; rtol = 1.0e-13, atol = 0.0)
end

@testset "SchurLU" begin
    using HomotopyContinuation.LA: SchurLU, SplitLU, make_lu, factorize!, ldiv_adjoint!, inv_matrix!, condest_1norm
    rng = Random.MersenneTwister(123)

    # Permuted 3-block (3 rows, 2 local cols) system (n = 9)
    @var g[1:3] u[1:3] v[1:3]
    vars = vcat(g, u, v)
    eqs = Expression[]
    for i in 1:3
        append!(
            eqs, [
                (g[1] + i * g[2]) * u[i] + g[3] * v[i] + 1,
                u[i] * v[i] + u[i] + v[i],
                g[i] * u[i] - g[mod1(i + 1, 3)] * v[i] + g[1] * g[2],
            ]
        )
    end
    rperm = [7, 2, 9, 1, 5, 8, 3, 6, 4]
    cperm = [4, 1, 7, 5, 2, 8, 6, 3, 9]
    Fsys = InterpretedSystem(System(eqs[rperm], vars[cperm]))

    withenv("HC_SCHUR" => "1") do
        lu = make_lu(Fsys, 9)
        @test lu isa SchurLU && length(lu.groups) == 3
        x = randn(rng, ComplexF64, 9)
        J = zeros(ComplexF64, 9, 9)
        ModelKit.jacobian!(J, Fsys, x)
        factorize!(lu, J)
        @test issuccess(lu) && !lu.fallback[]

        b = randn(rng, ComplexF64, 9)
        @test ldiv!(zeros(ComplexF64, 9), lu, b) ≈ J \ b rtol = 1.0e-12
        @test ldiv!(copy(b), lu, copy(b)) ≈ J \ b rtol = 1.0e-12
        @test ldiv_adjoint!(zeros(ComplexF64, 9), lu, b) ≈ J' \ b rtol = 1.0e-12
        @test ldiv_adjoint!(copy(b), lu, copy(b)) ≈ J' \ b rtol = 1.0e-12

        C = zeros(ComplexF64, 9, 9)
        inv_matrix!(C, lu, zeros(ComplexF64, 9), zeros(ComplexF64, 9))
        @test C ≈ inv(J) rtol = 1.0e-12

        exact_c1 = opnorm(J, 1) * opnorm(inv(J), 1)
        @test 0.25 * exact_c1 ≤ condest_1norm(lu, J) ≤ 1.05 * exact_c1

        # Weak local pivot: zero out local columns of block 1 -> triggers dense fallback
        J_weak = copy(J)
        rows1 = collect(lu.groups[1][1:3])
        col1 = lu.groups[1][4]
        J_weak[rows1, col1] .= 0
        # Make J_weak nonsingular overall by filling an off-block entry in col1
        J_weak[lu.groups[2][1], col1] = 1.5 + 0.3im
        factorize!(lu, J_weak)
        @test lu.fallback[] && issuccess(lu)
        @test ldiv!(zeros(ComplexF64, 9), lu, b) ≈ J_weak \ b rtol = 1.0e-12
        @test ldiv_adjoint!(zeros(ComplexF64, 9), lu, b) ≈ J_weak' \ b rtol = 1.0e-12

        # Exactly singular matrix
        J_sing = copy(J)
        J_sing[1, :] .= J_sing[2, :]
        factorize!(lu, J_sing)
        @test !issuccess(lu)
        @test condest_1norm(lu, J_sing) == Inf
    end

    # HC_SCHUR=0 forces dense SplitLU
    withenv("HC_SCHUR" => "0") do
        @test make_lu(Fsys, 9) isa SplitLU
    end

    # Small (4 rows, 3 local cols) × 2 + 2 globals (n = 8) stays SplitLU by cost model
    @var h[1:2] p1[1:3] p2[1:3]
    eqs43 = [
        h[1] * p1[1] + h[2] * p1[2] + p1[3] - 1, p1[1]^2 + p1[2]^2 - 1, p1[2] * p1[3] - 1, p1[1] * p1[3] + h[1],
        h[1] * p2[1] + h[2] * p2[2] + p2[3] - 1, p2[1]^2 + p2[2]^2 - 1, p2[2] * p2[3] - 1, p2[1] * p2[3] + h[2],
    ]
    F43 = InterpretedSystem(System(eqs43, vcat(h, p1, p2)))
    @test make_lu(F43, 8) isa SplitLU
end

@testset "Structured LU: BlockSchurLU, BandedLU" begin
    using HomotopyContinuation.LA: BlockSchurLU, BandedLU, SplitLU,
        make_lu, factorize!, ldiv_adjoint!, inv_matrix!, condest_1norm
    rng = Random.MersenneTwister(31415)

    function check_lu_contract(lu, J, b)
        n = size(J, 1)
        factorize!(lu, J)
        @test issuccess(lu)
        x = ldiv!(zeros(ComplexF64, n), lu, b)
        @test x ≈ J \ b rtol = 1.0e-11
        @test ldiv!(copy(b), lu, copy(b)) ≈ x rtol = 1.0e-14
        xa = ldiv_adjoint!(zeros(ComplexF64, n), lu, b)
        @test xa ≈ J' \ b rtol = 1.0e-11
        @test ldiv_adjoint!(copy(b), lu, copy(b)) ≈ xa rtol = 1.0e-14
        C = zeros(ComplexF64, n, n)
        inv_matrix!(C, lu, zeros(ComplexF64, n), zeros(ComplexF64, n))
        @test C ≈ inv(J) rtol = 1.0e-11
        exact_c1 = opnorm(J, 1) * opnorm(inv(J), 1)
        @test 0.25 * exact_c1 ≤ condest_1norm(lu, J) ≤ 1.05 * exact_c1
        # Warm zero-allocation check
        @test (@allocated factorize!(lu, J)) == 0
        @test (@allocated ldiv!(x, lu, b)) == 0
        @test (@allocated ldiv_adjoint!(xa, lu, b)) == 0
    end

    @testset "BlockSchurLU: (4,3) × 3 + 3 globals and asymmetric + global rows" begin
        # 3 blocks of (4 rows, 3 local cols) + 3 globals (n = 12, tritangents-shaped)
        @var g[1:3] q1[1:3] q2[1:3] q3[1:3]
        vars = vcat(g, q1, q2, q3)
        eqs = Expression[]
        for (bi, q) in enumerate((q1, q2, q3))
            append!(
                eqs, [
                    (g[1] + bi * g[2]) * q[1] + g[3] * q[2] + q[3]^2 - 1,
                    q[1]^2 + q[2]^2 + q[3] - bi,
                    q[1] * q[2] + q[2] * q[3] - 1,
                    g[bi] * q[1] * q[3] + g[mod1(bi + 1, 3)] * q[2] + g[1] * g[3] + 1,
                ]
            )
        end
        rperm = [11, 2, 7, 1, 9, 4, 12, 5, 8, 3, 10, 6]
        cperm = [5, 1, 10, 6, 2, 11, 7, 3, 12, 8, 4, 9]
        sys = System(eqs[rperm], vars[cperm])
        Fint = InterpretedSystem(sys)
        withenv("HC_SCHUR" => "1") do
            lu = make_lu(Fint, 12)
            @test lu isa BlockSchurLU
            x = randn(rng, ComplexF64, 12)
            J = zeros(ComplexF64, 12, 12)
            ModelKit.jacobian!(J, Fint, x)
            b = randn(rng, ComplexF64, 12)
            check_lu_contract(lu, J, b)
            @test !lu.fallback[]

            # Weak local pivot triggers dense fallback and still solves accurately
            J_weak = copy(J)
            blk1 = lu.blocks[1]
            J_weak[blk1.rows, blk1.lcols[1]] .= 0
            J_weak[lu.blocks[2].rows[1], blk1.lcols[1]] = 2.0 + 0.5im
            factorize!(lu, J_weak)
            @test lu.fallback[] && issuccess(lu)
            @test ldiv!(zeros(ComplexF64, 12), lu, b) ≈ J_weak \ b rtol = 1.0e-11
            @test ldiv_adjoint!(zeros(ComplexF64, 12), lu, b) ≈ J_weak' \ b rtol = 1.0e-11

            # Singular matrix
            J_sing = copy(J)
            J_sing[:, 1] .= 0
            factorize!(lu, J_sing)
            @test !issuccess(lu)
            @test condest_1norm(lu, J_sing) == Inf
        end
        withenv("HC_SCHUR" => "0") do
            @test make_lu(Fint, 12) isa SplitLU
        end

        # Asymmetric blocks (4, 3) + (4, 3) + (3, 2) + (3, 3) + 1 global-only row + 4 globals (n = 15)
        @var h[1:4] u1[1:3] u2[1:3] u3[1:2] u4[1:3]
        vars2 = vcat(h, u1, u2, u3, u4)
        eqs2 = [
            h[1] * u1[1] + h[2] * u1[2] + u1[3]^2 - 1, u1[1]^2 + u1[2]^2 + h[3] - 1, u1[2] * u1[3] + h[4] - 1, u1[1] * u1[3] + h[1] + h[2],
            h[2] * u2[1] + h[3] * u2[2] + u2[3]^2 - 1, u2[1]^2 + u2[2]^2 + h[4] - 1, u2[2] * u2[3] + h[1] - 1, u2[1] * u2[3] + h[2] - h[3],
            h[3] * u3[1] + h[4] * u3[2] - 1, u3[1]^2 + u3[2]^2 + h[1] - 2, u3[1] * u3[2] + h[2] + h[4],
            h[1] * u4[1] + h[4] * u4[2] + u4[3] - 1, u4[1]^2 + u4[2]^2 + h[2] * u4[3] - 3, u4[1] * u4[3] + u4[2] * h[3] - 1,
            h[1]^2 + h[2] * h[3] + h[4]^2 - 1, # global-only row
        ]
        F2 = InterpretedSystem(System(eqs2, vars2))
        lu2 = make_lu(F2, 15)
        @test lu2 isa BlockSchurLU
        @test !isempty(lu2.global_rows)
        J2 = zeros(ComplexF64, 15, 15)
        ModelKit.jacobian!(J2, F2, randn(rng, ComplexF64, 15))
        check_lu_contract(lu2, J2, randn(rng, ComplexF64, 15))
    end

    @testset "BandedLU: pure tridiagonal and permuted pentadiagonal" begin
        # 1) Pure tridiagonal (n = 24, kl = 1, ku = 1)
        n = 24
        @var x[1:n]
        eqs_tri = Expression[
            i == 1 ? (x[1]^2 + 2 * x[2] - 1) :
                i == n ? (2 * x[n - 1] + x[n]^2 - 1) :
                (x[i - 1] + x[i]^2 + x[i + 1] - 1)
                for i in 1:n
        ]
        Ftri = InterpretedSystem(System(eqs_tri, x))
        lu_tri = make_lu(Ftri, n)
        @test lu_tri isa BandedLU
        @test lu_tri.kl == 1 && lu_tri.ku == 1
        J = zeros(ComplexF64, n, n)
        ModelKit.jacobian!(J, Ftri, randn(rng, ComplexF64, n))
        check_lu_contract(lu_tri, J, randn(rng, ComplexF64, n))
        # Exact singular matrix (zero column)
        Js = copy(J); Js[:, 7] .= 0
        factorize!(lu_tri, Js)
        @test !issuccess(lu_tri)
        @test condest_1norm(lu_tri, Js) == Inf

        # 2) Permuted pentadiagonal (n = 24, exercises RCM reordering)
        eqs_p = Expression[
            sum(x[j] * (j == i ? x[j] : 1) for j in max(1, i - 2):min(n, i + 2)) - 1
                for i in 1:n
        ]
        rp = Random.randperm(rng, n)
        cp = Random.randperm(rng, n)
        Fp = InterpretedSystem(System(eqs_p[rp], x[cp]))
        lu_p = make_lu(Fp, n)
        @test lu_p isa BandedLU
        Jp = zeros(ComplexF64, n, n)
        ModelKit.jacobian!(Jp, Fp, randn(rng, ComplexF64, n))
        check_lu_contract(lu_p, Jp, randn(rng, ComplexF64, n))
    end
end

@testset "ComplexVec8 and BatchLU{8}" begin
    using HomotopyContinuation.LA: BatchSplitLU, BatchSchurLU, batch_factorize!, batch_ldiv!, extract_lane!
    using HomotopyContinuation.ModelKit: ComplexVec8
    rng = Random.MersenneTwister(99)

    @testset "ComplexVec8 arithmetic" begin
        za = [randn(rng, ComplexF64) for _ in 1:8]
        zb = [randn(rng, ComplexF64) for _ in 1:8]
        zc = [randn(rng, ComplexF64) for _ in 1:8]
        zd = [randn(rng, ComplexF64) for _ in 1:8]
        va = ComplexVec8(ntuple(w -> real(za[w]), 8), ntuple(w -> imag(za[w]), 8))
        vb = ComplexVec8(ntuple(w -> real(zb[w]), 8), ntuple(w -> imag(zb[w]), 8))
        vc = ComplexVec8(ntuple(w -> real(zc[w]), 8), ntuple(w -> imag(zc[w]), 8))
        vd = ComplexVec8(ntuple(w -> real(zd[w]), 8), ntuple(w -> imag(zd[w]), 8))
        for (v, ref) in (
                (ModelKit.op_add(va, vb), za .+ zb),
                (ModelKit.op_sub(va, vb), za .- zb),
                (ModelKit.op_mul(va, vb), za .* zb),
                (ModelKit.op_muladd(va, vb, vc), za .* zb .+ zc),
                (ModelKit.op_mulsub(va, vb, vc), za .* zb .- zc),
                (ModelKit.op_submul(va, vb, vc), zc .- za .* zb),
                (ModelKit.op_mulmuladd(va, vb, vc, vd), za .* zb .+ zc .* zd),
                (ModelKit.op_mulmulsub(va, vb, vc, vd), za .* zb .- zc .* zd),
                (ModelKit.op_inv(va), inv.(za)),
                (ModelKit.op_pow_int(va, 5), za .^ 5),
                (ModelKit.op_exp(va), exp.(za)),
                (ModelKit.op_sin(va), sin.(za)),
            )
            for w in 1:8
                @test ComplexF64(v.r[w], v.i[w]) ≈ ref[w] rtol = 1.0e-13
            end
        end
    end

    @testset "BatchSplitLU{8} (n = $n)" for n in (1, 5, 6, 8, 12, 15)
        As = [randn(rng, ComplexF64, n, n) for _ in 1:8]
        bs = [randn(rng, ComplexF64, n) for _ in 1:8]
        # Make lane 4 singular to test per-lane singularity isolation
        n > 1 && (As[4][:, 1] .= 0)
        A8 = [
            ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8))
                for i in 1:n, j in 1:n
        ]
        b8 = [
            ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8))
                for i in 1:n
        ]
        x8 = similar(b8)
        F8 = BatchSplitLU{8}(n)
        batch_factorize!(F8, A8)
        @test all(w -> F8.nonsingular[w] == (n == 1 || w != 4), 1:8)
        batch_ldiv!(x8, F8, b8)
        lu_sc = HomotopyContinuation.SplitLU(n)
        x_sc = zeros(ComplexF64, n)
        for w in 1:8
            (n > 1 && w == 4) && continue
            xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
            @test xw ≈ As[w] \ bs[w] rtol = 1.0e-12
            extract_lane!(lu_sc, F8, w)
            @test issuccess(lu_sc)
            ldiv!(x_sc, lu_sc, bs[w])
            @test x_sc ≈ xw rtol = 1.0e-13
        end
    end

    @testset "Batch LU with shared and mixed pivot rows" begin
        F = BatchSplitLU{8}(4)
        rhs = [
            ComplexVec8(
                ntuple(w -> Float64(10w + i), 8),
                ntuple(w -> Float64(i - w), 8)
            ) for i in 1:4
        ]
        for mixed in (true, false)
            # All lanes keep row 1. Only odd lanes exchange rows 2 and 3.
            rows = [mixed && isodd(w) ? (1, 3, 2, 4) : (1, 2, 3, 4) for w in 1:8]
            A = [
                ModelKit._pack_cvec(ntuple(w -> ComplexF64(rows[w][i] == j), 8))
                    for i in 1:4, j in 1:4
            ]
            batch_factorize!(F, A)
            @test all(==(1), F.ipiv[:, 1])
            @test F.ipiv[:, 2] == [r[2] for r in rows]
            x = copy(rhs)
            batch_ldiv!(x, F, x)
            for w in 1:8, i in 1:4
                @test ModelKit.lane(x[i], w) == ModelKit.lane(rhs[rows[w][i]], w)
            end
        end
    end

    @testset "Batch LU pivot order and workspace reuse (n = $n)" for n in (9, 10, 11, 17, 36)
        F, G = BatchSplitLU{8}(n), BatchSplitLU{8}(n)
        for singular in (true, false)
            As = [randn(rng, ComplexF64, n, n) for _ in 1:8]
            # Lane 1 swaps rows at the second pivot. Lane 2 has a first-pivot tie.
            As[1][:, 1:2] .= 0
            As[1][1:3, 1:2] .= [2 3; 1 1; 0 2]
            As[2][:, 1] .= 0
            As[2][1:2, 1] .= (1, -1)
            if singular
                As[3][:, 1] .= 0
                As[4][:, 2] .= 0
                As[5][:, 5:6] .= 0
                As[6][:, n] .= 0
                As[7] .*= 1.0e-200
                As[8] .*= 1.0e200
            end
            A8 = [ModelKit._pack_cvec(ntuple(w -> As[w][i, j], 8)) for i in 1:n, j in 1:n]
            copyto!(G.M, A8)
            HomotopyContinuation.LA._factorize_batch_split_inplace!(G)
            batch_factorize!(F, A8)
            @test F.ipiv[1, 2] == 3
            @test F.ipiv[2, 1] == 1
            @test F.ipiv == G.ipiv
            # Rank-4 2-lane panel and 8-lane loop kernels both use `muladd` (~1 ULP on x86_64).
            @test all(1:8) do w
                Fm = [ModelKit.lane(F.M[i, j], w) for i in 1:n, j in 1:n]
                Gm = [ModelKit.lane(G.M[i, j], w) for i in 1:n, j in 1:n]
                Fi = [ModelKit.lane(F.invd[i], w) for i in 1:n]
                Gi = [ModelKit.lane(G.invd[i], w) for i in 1:n]
                all(idx -> isnan(Fm[idx]) == isnan(Gm[idx]) && isinf(Fm[idx]) == isinf(Gm[idx]), eachindex(Fm)) &&
                    all(idx -> isnan(Fi[idx]) == isnan(Gi[idx]) && isinf(Fi[idx]) == isinf(Gi[idx]), eachindex(Fi)) &&
                    (
                    !F.nonsingular[w] || (
                        isapprox(tril(Fm, -1), tril(Gm, -1); rtol = 1.0e-13, atol = 0.0) &&
                            isapprox(triu(Fm), triu(Gm); rtol = 1.0e-13, atol = 0.0) &&
                            all(i -> isequal(Fi[i], Gi[i]) || isapprox(Fi[i], Gi[i]; rtol = 1.0e-13, atol = 0.0), 1:n)
                    )
                )
            end
            @test F.nonsingular == G.nonsingular == [!(singular && 3 <= w <= 6) for w in 1:8]
            @test (@allocated batch_factorize!(F, A8)) == 0
            xs = [randn(rng, ComplexF64, n) for _ in 1:8]
            bs = As .* xs
            b8 = [ModelKit._pack_cvec(ntuple(w -> bs[w][i], 8)) for i in 1:n]
            batch_ldiv!(b8, F, b8)
            for w in 1:8
                F.nonsingular[w] || continue
                @test [ModelKit.lane(z, w) for z in b8] ≈ xs[w] rtol = 1.0e-11
            end
        end
    end

    @testset "Deferred panel pivots and scalar extraction" begin
        rng_panel = Random.Xoshiro(762)
        for W in (2, 4, 8), n in (3, 10, 17, 32)
            # Later pivots must move nonzero multipliers in the scalar factors.
            A = [randn(rng_panel, ComplexF64, n, n) for _ in 1:W]
            B = [randn(rng_panel, ComplexF64, n) for _ in 1:W]
            M = [ModelKit._pack_cvec(ntuple(w -> A[w][i, j], W)) for i in 1:n, j in 1:n]
            b = [ModelKit._pack_cvec(ntuple(w -> B[w][i], W)) for i in 1:n]
            F = BatchSplitLU{W}(n)
            batch_factorize!(F, M)
            x = batch_ldiv!(copy(b), F, b)
            before = copy(F.M)
            G = SplitLU(n)
            for w in 1:W
                extract_lane!(G, F, w)
                @test issuccess(G)
                @test G.ipiv == F.ipiv[w, :]
                v = ldiv!(similar(B[w]), G, B[w])
                @test v ≈ A[w] \ B[w] rtol = 1.0e-11
                @test v ≈ [ModelKit.lane(z, w) for z in x] rtol = 1.0e-11
            end
            @test isequal(F.M, before)
            @test isequal(batch_ldiv!(b, F, b), x)
        end
    end

    @testset "Schur factorization from interpreter outputs" begin
        hc = HomotopyContinuation
        @var x[1:4] y[1:4] z[1:4] p
        eqs = Expression[]
        for i in 1:4
            push!(eqs, y[i]^2 + z[i] + x[1] * x[3] + i * x[1])
            push!(eqs, y[i] - z[i]^2 + p * x[2] + x[4]^i)
            push!(eqs, y[i] * z[i] + 1)
        end
        vars = vcat(x, y, z)
        xx = [ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8)) for _ in vars]
        factor_allocations(W, opts) = @allocated HomotopyContinuation.HCCore._evaluate_factor!(W, opts)
        for single in (true, false)
            single || (eqs[3] += p * x[1])
            F = InterpretedSystem(System(eqs, vars, [p]))
            W = hc.HCCore.BatchWorkspace(ParameterHomotopy(F, [1.0], [0.0]))
            W.x8 .= xx
            @test (W.schur_input.single !== nothing) == single
            ref = BatchSchurLU{8}(hc.LA.schur_layout(F))
            fast = W.lu8.schur
            opts = TrackerOptions()
            full = TrackerOptions(polish_cond = 1.0e4)
            J = similar(W.U8)
            u = similar(W.u8)
            # q = 0 removes the second global column. Test dense fallback,
            # a single bad lane, and subsequent reuse of the same workspace.
            for q in (1.0, 0.0, -0.5, 1.0)
                mixed = q == 0.0
                W.p8[1] = ModelKit._pack_cvec(ntuple(w -> ComplexF64(w == 8 ? q : 1.0), 8))
                ModelKit.evaluate_and_jacobian!(u, J, F, xx, W.p8)
                batch_factorize!(ref, J)
                fill!(W.U8, ComplexVec8(NaN))
                hc.HCCore._evaluate_factor!(W, opts)
                @test isequal(W.u8, u)
                @test fast.nonsingular == ref.nonsingular
                @test fast.fallback == ref.fallback
                @test fast.nonsingular[8] != mixed
                @test fast.piv == ref.piv
                for field in (:ip, :m, :n_mul, :t, :iq, :w_mul, :u1, :u2)
                    fa, fb = getfield(fast, field), getfield(ref, field)
                    if eltype(fa) <: ModelKit.ComplexVec
                        @test all(eachindex(fa)) do idx
                            a, b = fa[idx], fb[idx]
                            all(
                                w -> (isequal(a.r[w], b.r[w]) || isapprox(a.r[w], b.r[w]; rtol = 1.0e-13, atol = 1.0e-14)) &&
                                    (isequal(a.i[w], b.i[w]) || isapprox(a.i[w], b.i[w]; rtol = 1.0e-13, atol = 1.0e-14)),
                                eachindex(a.r)
                            )
                        end
                    else
                        @test isequal(fa, fb)
                    end
                end
                @test all(eachindex(fast.lu.M)) do idx
                    a, b = fast.lu.M[idx], ref.lu.M[idx]
                    all(
                        w -> (isequal(a.r[w], b.r[w]) || isapprox(a.r[w], b.r[w]; rtol = 1.0e-13, atol = 1.0e-14)) &&
                            (isequal(a.i[w], b.i[w]) || isapprox(a.i[w], b.i[w]; rtol = 1.0e-13, atol = 1.0e-14)),
                        eachindex(a.r)
                    )
                end
                if mixed
                    @test isequal(W.U8, J)
                else
                    @test isnan(W.U8[1, 1].r[1])
                    xf = batch_ldiv!(similar(u), fast, u)
                    xr = batch_ldiv!(similar(u), ref, u)
                    @test all(eachindex(xf)) do idx
                        a, b = xf[idx], xr[idx]
                        all(
                            w -> isapprox(a.r[w], b.r[w]; rtol = 1.0e-13, atol = 1.0e-14) &&
                                isapprox(a.i[w], b.i[w]; rtol = 1.0e-13, atol = 1.0e-14),
                            eachindex(a.r)
                        )
                    end
                end
                fill!(W.U8, zero(ComplexVec8))
                hc.HCCore._evaluate_factor!(W, full)
                @test isequal(W.U8, J)
            end
            @test factor_allocations(W, opts) == 0
        end
    end

    @testset "One exceptional lane preserves the other local pivots" begin
        hc = HomotopyContinuation
        layout = ([(1, 2, 3, 1, 2)], [3])
        plan = hc.LA.SchurTapePlan(reshape(collect(1:9), 3, 3), nothing)
        Z = randn(rng, ComplexF64, 3, 3, 8)
        J = Matrix{ComplexVec8}(undef, 3, 3)
        f = BatchSchurLU{8}(layout)
        b = [ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8)) for _ in 1:3]
        known = nothing
        for (s, t) in (
                (1.0, 1.0), (1.0e-150, 1.0), (1.0e150, 1.0),
                (1.0, 16eps()), (1.0, 64eps()), (1.0, 1.0),
            )
            Z[:, :, 8] .= ComplexF64[s 1 0; 0 t 1; 0 0 1]
            for i in 1:3, j in 1:3
                J[i, j] = ModelKit._pack_cvec(ntuple(w -> Z[i, j, w], 8))
            end
            used = hc.LA.factor_schur_tape!(f, hc.LA.SchurTape(vec(J), plan))
            @test used == (s == 1.0 && t > 32eps())
            used || batch_factorize!(f, J)
            @test all(f.nonsingular)
            out = batch_ldiv!(similar(b), f, b)
            good = [ModelKit.lane(v, w) for w in 1:7, v in out]
            known === nothing && (known = good)
            @test isapprox(good, known; rtol = 1.0e-13, atol = 0.0)
            @test all(!, f.fallback[1:7])
        end
    end

    @testset "Dense Jacobian can overwrite all previous LU entries" begin
        hc = HomotopyContinuation
        @var x y p
        F = InterpretedSystem(System([x + p * y, x * y - p], [x, y], [p]))
        W = hc.HCCore.BatchWorkspace(ParameterHomotopy(F, [1.0], [0.0]))
        W.x8 .= ComplexVec8.([2.0, 4.0])
        F8 = W.lu8.split
        for q in (1.0, 0.0, -1.0)
            W.p8[1] = ComplexVec8(q)
            fill!(F8.M, ComplexVec8(NaN))
            hc.HCCore._evaluate_factor!(W, TrackerOptions())
            x8 = batch_ldiv!(similar(W.u8), F8, W.u8)
            @test [ModelKit.lane(v, 1) for v in x8] ≈ [1.0 q; 4.0 2.0] \ [2 + 4q, 8 - q]
        end
    end

    @testset "Structural zeros in the batch LU workspace" begin
        hc = HomotopyContinuation
        @var x y z p
        F = InterpretedSystem(System([x + p * y, y * z - p, x * z - p], [x, y, z], [p]))
        W = hc.HCCore.BatchWorkspace(ParameterHomotopy(F, [1.0], [0.0]))
        W.x8 .= ComplexVec8.([2.0, 4.0, 1.0])
        opts = TrackerOptions()
        ref = BatchSplitLU{8}(3)
        J = similar(W.U8)
        u = similar(W.u8)
        for q in (1.0, 0.0, -0.5, -1.0)
            W.p8[1] = ModelKit._pack_cvec(ntuple(w -> ComplexF64(w == 8 ? q : 1.0), 8))
            ModelKit.evaluate_and_jacobian!(u, J, F, W.x8, W.p8)
            batch_factorize!(ref, J)
            fill!(W.U8, ComplexVec8(NaN))
            fill!(W.lu8.split.M, ComplexVec8(NaN))
            hc.HCCore._evaluate_factor!(W, opts)
            @test isequal(W.u8, u)
            @test isequal(W.lu8.split.M, ref.M)
            @test W.lu8.split.ipiv == ref.ipiv
            @test W.lu8.split.nonsingular == ref.nonsingular
            @test W.lu8.split.nonsingular[8] == (q != -0.5)
            # Polishing still needs the original Jacobian.
            fill!(W.U8, zero(ComplexVec8))
            hc.HCCore._evaluate_factor!(W, TrackerOptions(polish_cond = 1.0e4))
            @test isequal(W.U8, J)
        end
    end

    @testset "Extract a fallback lane into a previously factored workspace" begin
        hc = HomotopyContinuation
        for n in (9, 3 * cld(hc.LA.LAPACK_LU_MIN, 3))
            groups = [(3i - 2, 3i - 1, 3i, 3i - 2, 3i - 1) for i in 1:(n ÷ 3)]
            layout = (groups, collect(3:3:n))
            src = BatchSchurLU{8}(layout)
            dest = hc.LA.SchurLU(layout)
            # Prime both formats with valid, unrelated factors. This also keeps
            # the test safe if a regression leaves the LAPACK pivots untouched.
            A = Matrix{ComplexF64}(I, n, n)
            hc.factorize!(dest.dense, A)
            A[1, 1] = A[2, 2] = 0
            A[1, 2], A[2, 1] = 2 + im, 1 - 2im
            hc.factorize!(src.dense_lus[3], A)
            src.fallback[3] = true
            src.nonsingular[3] = true
            b = ones(ComplexF64, n)
            x = similar(b)
            extract_lane!(dest, src, 3)
            ldiv!(x, dest, b)
            @test dest.fallback[] && issuccess(dest)
            @test A * x ≈ b
        end
    end

    @testset "Extract split factors into a LAPACK workspace" begin
        hc = HomotopyContinuation
        n = hc.LA.LAPACK_LU_MIN
        dest = hc.SplitLU(n)
        if dest.use_lapack
            A = Matrix{ComplexF64}(I, n, n)
            hc.factorize!(dest, A)
            A[1, 1] = A[2, 2] = 0
            A[1, 2], A[2, 1] = 2 + im, 1 - 2im
            A[3, 1] = 0.125
            A[4, 2] = 0.25
            A[3, 3] = A[4, 4] = 0
            A[3, 4] = A[4, 3] = 1
            src = BatchSplitLU{8}(n)
            batch_factorize!(src, ComplexVec8.(A))
            extract_lane!(dest, src, 5)
            @test dest.lapack_ipiv == src.ipiv[5, :]
            b = ones(ComplexF64, n)
            x = similar(b)
            ldiv!(x, dest, b)
            @test A * x ≈ b
        end
    end

    @testset "BatchSchurLU{8} and SchurLU lane extraction with dense fallback" begin
        @var x[1:3] y[1:3] z[1:3] p
        vars = vcat(x, y, z)
        eqs = Expression[]
        for i in 1:3
            push!(eqs, y[i] + 2z[i] + x[i]^2 + p * sum(x) - i)
            push!(eqs, 3y[i] - z[i] + x[i] * x[mod1(i + 1, 3)] + p)
            push!(eqs, y[i] + z[i] + x[i]^2 - 2x[mod1(i + 2, 3)] - 1)
        end
        Fsys = InterpretedSystem(System(eqs, vars, [p]))
        layout = HomotopyContinuation.LA.schur_layout(Fsys)
        @test layout !== nothing
        n = 9
        xs = [randn(rng, ComplexF64, n) for _ in 1:8]
        ps = [randn(rng, ComplexF64, 1) for _ in 1:8]
        x8 = [ComplexVec8(ntuple(w -> real(xs[w][i]), 8), ntuple(w -> imag(xs[w][i]), 8)) for i in 1:n]
        p8 = [ComplexVec8(ntuple(w -> real(ps[w][1]), 8), ntuple(w -> imag(ps[w][1]), 8))]
        u8 = similar(x8); U8 = Matrix{ComplexVec8}(undef, n, n)
        ModelKit.evaluate_and_jacobian!(u8, U8, Fsys, x8, p8)
        # Force lane 3 local block 1 to trigger dense fallback while keeping matrix nonsingular
        a0, b0, c0, h, k = layout[1][1]
        rawU = reinterpret(reshape, Float64, U8)
        rawU[3, a0, h] = 0.0; rawU[11, a0, h] = 0.0
        rawU[3, b0, h] = 0.0; rawU[11, b0, h] = 0.0
        rawU[3, c0, h] = 0.0; rawU[11, c0, h] = 0.0
        # Give column h weight in another row so lane 3's full matrix is still nonsingular
        other_row = layout[1][2][1]
        rawU[3, other_row, h] = 1.7
        F8 = BatchSchurLU{8}(layout)
        batch_factorize!(F8, U8)
        @test F8.fallback[3] && !F8.fallback[1]
        @test all(F8.nonsingular)
        dx8 = similar(u8)
        batch_ldiv!(dx8, F8, u8)
        sc_lu = HomotopyContinuation.LA.SchurLU(layout)
        dx_sc = zeros(ComplexF64, n)
        for w in 1:8
            Uw = [ComplexF64(U8[i, j].r[w], U8[i, j].i[w]) for i in 1:n, j in 1:n]
            uw = [ComplexF64(u8[i].r[w], u8[i].i[w]) for i in 1:n]
            dxw = [ComplexF64(dx8[i].r[w], dx8[i].i[w]) for i in 1:n]
            @test dxw ≈ Uw \ uw rtol = 1.0e-12
            extract_lane!(sc_lu, F8, w)
            ldiv!(dx_sc, sc_lu, uw)
            @test dx_sc ≈ dxw rtol = 1.0e-13
        end
    end
end

@testset "Wave 0F: overflow/underflow-safe complex pivots (1e±200)" begin
    using HomotopyContinuation.LA: SplitLU, SplitDDLU, ExtendedLU, BatchSplitLU,
        factorize!, ldiv_adjoint!, batch_factorize!, batch_ldiv!, extract_lane!
    using HomotopyContinuation.ModelKit: ComplexVec8
    rng = Random.MersenneTwister(20260)

    @testset "SplitLU extreme scales (n = $n, s = $s)" for n in (1, 2, 3, 4, 6, 12), s in (1.0e-200, 1.0e200)
        A0 = randn(rng, ComplexF64, n, n)
        # Ensure row swap is needed in column 1 when n > 1
        if n > 1
            A0[1, 1] = 1.0e-3 * A0[n, 1]
        end
        x_true = randn(rng, ComplexF64, n)
        A = s .* A0
        b = A * x_true
        F = SplitLU(n)
        factorize!(F, A)
        @test issuccess(F)
        x = ldiv!(zeros(ComplexF64, n), F, b)
        @test norm(x - x_true) / norm(x_true) < 1.0e-13
        # Unscaled RHS (solution has magnitude 1/s = 1e±200)
        b_unit = A0 * x_true
        x_scaled = ldiv!(zeros(ComplexF64, n), F, b_unit)
        @test norm(x_scaled .- (x_true ./ s)) / norm(x_true ./ s) < 1.0e-13
        # Adjoint solve at extreme scale
        ba = A' * x_true
        xa = ldiv_adjoint!(zeros(ComplexF64, n), F, ba)
        @test norm(xa - x_true) / norm(x_true) < 1.0e-13
        # Zero allocations on warm factorize!/ldiv!
        @test (@allocated factorize!(F, A)) == 0
        @test (@allocated ldiv!(x, F, b)) == 0
        @test (@allocated ldiv_adjoint!(xa, F, ba)) == 0
    end

    @testset "SplitLU singular/non-finite still rejected" begin
        for n in (1, 2, 4, 8)
            F = SplitLU(n)
            @test !issuccess(factorize!(F, zeros(ComplexF64, n, n)))
            Ainf = randn(rng, ComplexF64, n, n)
            Ainf[1, 1] = ComplexF64(Inf, 0.0)
            @test !issuccess(factorize!(F, Ainf))
            Anan = randn(rng, ComplexF64, n, n)
            Anan[1, 1] = ComplexF64(NaN, 0.0)
            @test !issuccess(factorize!(F, Anan))
        end
    end

    @testset "SplitDDLU and ExtendedLU extreme scales (1e±200)" begin
        setprecision(BigFloat, 512) do
            for (label, LU_ctor, E, tol) in (
                    ("SplitDDLU", SplitDDLU, HomotopyContinuation.ComplexDF64, 1.0e-28),
                    ("ExtendedLU{DD}", ExtendedLU{HomotopyContinuation.ComplexDF64}, HomotopyContinuation.ComplexDF64, 1.0e-28),
                    ("ExtendedLU{QD}", ExtendedLU{HomotopyContinuation.ComplexQD}, HomotopyContinuation.ComplexQD, 1.0e-58),
                )
                for n in (1, 3, 8), s in (1.0e-200, 1.0e200)
                    A0 = E.(randn(rng, ComplexF64, n, n)) .+ E.(randn(rng, ComplexF64, n, n)) .* 1.0e-17
                    if n > 1
                        A0[1, 1] = A0[n, 1] * E(1.0e-3)
                    end
                    sE = E(s)
                    A = sE .* A0
                    x_true = E.(randn(rng, ComplexF64, n))
                    b = A * x_true
                    F = LU_ctor(n)
                    factorize!(F, A)
                    @test LinearAlgebra.issuccess(F)
                    x = ldiv!(similar(b), F, b)
                    err = maximum(abs.(Complex{BigFloat}.(x) .- Complex{BigFloat}.(x_true))) /
                        maximum(abs.(Complex{BigFloat}.(x_true)))
                    @test Float64(err) < tol
                    # Unscaled RHS (solution ~ 1/s)
                    b_unit = A0 * x_true
                    x_unit = ldiv!(similar(b_unit), F, b_unit)
                    x_ref = Complex{BigFloat}.(x_true) ./ BigFloat(s)
                    err_u = maximum(abs.(Complex{BigFloat}.(x_unit) .- x_ref)) / maximum(abs.(x_ref))
                    @test Float64(err_u) < tol
                    # Zero allocations on warm calls
                    @test (@allocated factorize!(F, A)) == 0
                    @test (@allocated ldiv!(x, F, b)) == 0
                end
            end
        end
    end

    @testset "BatchSplitLU{8} mixed extreme scales (1, 1e-200, 1e+200, singular)" begin
        scales = (1.0, 1.0, 1.0e-200, 1.0e-200, 1.0e200, 1.0e200, 1.0e-250, 0.0)
        for n in (1, 4, 8, 12)
            A0s = [randn(rng, ComplexF64, n, n) for _ in 1:8]
            for w in 1:8
                n > 1 && (A0s[w][1, 1] = 1.0e-3 * A0s[w][n, 1])
            end
            xs_true = [randn(rng, ComplexF64, n) for _ in 1:8]
            As = [scales[w] .* A0s[w] for w in 1:8]
            bs = [scales[w] == 0.0 ? randn(rng, ComplexF64, n) : As[w] * xs_true[w] for w in 1:8]
            A8 = [
                ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8))
                    for i in 1:n, j in 1:n
            ]
            b8 = [
                ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8))
                    for i in 1:n
            ]
            x8 = similar(b8)
            F8 = BatchSplitLU{8}(n)
            batch_factorize!(F8, A8)
            @test all(w -> F8.nonsingular[w] == (w != 8), 1:8)
            batch_ldiv!(x8, F8, b8)
            @test (@allocated batch_factorize!(F8, A8)) == 0
            @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
            lu_sc = SplitLU(n)
            x_sc = zeros(ComplexF64, n)
            for w in 1:7
                xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
                @test norm(xw - xs_true[w]) / norm(xs_true[w]) < 1.0e-12
                extract_lane!(lu_sc, F8, w)
                @test issuccess(lu_sc)
                ldiv!(x_sc, lu_sc, bs[w])
                @test norm(x_sc - xs_true[w]) / norm(xs_true[w]) < 1.0e-12
            end
        end
    end
end

@testset "WP-OD1: SplitQR, SplitDDQR, ExtendedQR{ComplexQD} & BatchQR{8}" begin
    rng = MersenneTwister(0x000d1001)
    SplitQR = HomotopyContinuation.LA.SplitQR
    SplitDDQR = HomotopyContinuation.LA.SplitDDQR
    ExtendedQR = HomotopyContinuation.LA.ExtendedQR
    SolverDDLA = HomotopyContinuation.LA.SolverDDLA
    SolverExtLA = HomotopyContinuation.LA.SolverExtLA
    SolverLU = HomotopyContinuation.LA.SolverLU
    BatchQR = HomotopyContinuation.LA.BatchQR
    orth_residual = HomotopyContinuation.LA.orth_residual
    ComplexQD = HomotopyContinuation.ComplexQD

    @testset "SplitQR accuracy, adjoint duality, orth_res & zero allocs" begin
        for (m, n) in ((1, 1), (3, 1), (5, 3), (10, 3), (15, 9), (16, 12), (24, 15))
            A = randn(rng, ComplexF64, m, n)
            x_true = randn(rng, ComplexF64, n)
            b_cons = A * x_true
            b_gen = randn(rng, ComplexF64, m)
            ξ = randn(rng, ComplexF64, n)

            for eq in (false, true)
                F = SplitQR(m, n; equilibrate = eq)
                factorize!(F, A)
                @test issuccess(F)
                x = zeros(ComplexF64, n)
                ldiv!(x, F, b_cons)
                @test norm(x - x_true) / norm(x_true) < 1.0e-13
                @test orth_residual(F) < 1.0e-12 * max(1.0, norm(x_true))

                # Least-squares & exact orthogonal residual identity
                ldiv!(x, F, b_gen)
                Dr = Diagonal(F.row_scale)
                Aeq = Dr * A
                beq = Dr * b_gen
                x_ref = Aeq \ beq
                @test norm(x - x_ref) / max(1.0, norm(x_ref)) < 1.0e-12
                r_perp = beq - Aeq * x_ref
                # orth_res = ‖Q₂ᴴ D_r b‖_∞ / max|R_jj|; verify ≤ ‖r_perp‖₂ and bounded below by ‖r_perp‖₂ / √(m-n)
                if m > n
                    rp_norm = norm(r_perp)
                    piv = maximum(j -> abs(F.re[j, j]), 1:n)
                    @test piv * orth_residual(F) <= rp_norm * (1.0 + 1.0e-12)
                    @test piv * orth_residual(F) >= rp_norm / sqrt(m - n) * (1.0 - 1.0e-12)
                else
                    @test orth_residual(F) == 0.0
                end

                # Exact adjoint duality ⟨A⁺ b, ξ⟩ == ⟨b, (A⁺)ᴴ ξ⟩
                y = zeros(ComplexF64, m)
                HomotopyContinuation.LA.ldiv_adjoint!(y, F, ξ)
                lhs = dot(x, ξ)
                rhs = dot(b_gen, y)
                @test abs(lhs - rhs) / max(1.0, abs(lhs), abs(rhs)) < 1.0e-12

                # Zero steady-state allocations
                @test (@allocated factorize!(F, A)) == 0
                @test (@allocated ldiv!(x, F, b_gen)) == 0
                @test (@allocated HomotopyContinuation.LA.ldiv_adjoint!(y, F, ξ)) == 0
            end

            # SolverLU(SplitQR) & rectangular condest_1norm
            S = SolverLU(SplitQR(m, n))
            factorize!(S, A)
            @test issuccess(S)
            x = zeros(ComplexF64, n)
            ldiv!(x, S, b_cons)
            @test norm(x - x_true) / norm(x_true) < 1.0e-13
            κ_est = HomotopyContinuation.LA.condest_1norm(S, A)
            @test isfinite(κ_est) && κ_est >= 1.0
        end
    end

    @testset "QR binary row scaling and exponent limits" begin
        A = ComplexF64[2.0^-1010 -0.0; 1im 8.0; 0.0 0.0; 2.0^1010 1.0im]
        shifts = (950, -3, 0, -950)
        m, n = size(A)
        A8 = [
            ComplexVec8(
                ntuple(w -> real(A[mod1(i + w, m), j]), 8),
                ntuple(w -> imag(A[mod1(i + w, m), j]), 8)
            ) for i in 1:m, j in 1:n
        ]
        for eq in (true, false)
            F = SplitQR(m, n; equilibrate = eq)
            HomotopyContinuation.LA._unpack_and_equilibrate_qr!(F, A)
            F8 = BatchQR{8}(m, n; equilibrate = eq)
            batch_factorize!(F8, A8)
            for i in 1:m
                sh = eq ? shifts[i] : 0
                @test F.row_scale[i] == ldexp(1.0, sh)
                @test all(w -> F8.row_scale[w, mod1(i - w, m)] == F.row_scale[i], 1:8)
                for j in 1:n
                    @test isequal(F.re[i, j], ldexp(real(A[i, j]), sh))
                    @test isequal(F.im[i, j], ldexp(imag(A[i, j]), sh))
                end
            end
        end
    end

    @testset "SplitQR extreme row/col scales (1e-200 .. 1e+200) & rank deficiency" begin
        m, n = 10, 4
        A0 = randn(rng, ComplexF64, m, n)
        x_true = randn(rng, ComplexF64, n)
        # Extreme row scaling spanning 1e-200 to 1e+200 + one exact zero row
        rscales = ComplexF64[1.0e-200, 1.0e-100, 1.0e-30, 1.0, 1.0e30, 1.0e100, 1.0e200, 1.0e-150, 1.0e150, 0.0]
        A = Diagonal(rscales) * A0
        b = A * x_true
        F = SplitQR(m, n; equilibrate = true)
        factorize!(F, A)
        @test issuccess(F)
        x = zeros(ComplexF64, n)
        ldiv!(x, F, b)
        @test norm(x - x_true) / norm(x_true) < 1.0e-12

        # Uniform 1e-200 and 1e+200 scaling without equilibration (tests safe reflector path)
        for s in (1.0e-200, 1.0e200)
            F_neq = SplitQR(m, n; equilibrate = false)
            factorize!(F_neq, s .* A0)
            @test issuccess(F_neq)
            ldiv!(x, F_neq, s .* (A0 * x_true))
            @test norm(x - x_true) / norm(x_true) < 1.0e-12
        end

        # Rank-deficient column (duplicate column)
        A_rank = copy(A0)
        A_rank[:, 3] .= 0.0
        F_bad = SplitQR(m, n)
        factorize!(F_bad, A_rank)
        @test !issuccess(F_bad)
    end

    @testset "SplitDDQR, ExtendedQR{ComplexQD} & SolverDDLA / SolverExtLA" begin
        for (m, n) in ((5, 3), (12, 6))
            A_f64 = randn(rng, ComplexF64, m, n)
            x_f64 = randn(rng, ComplexF64, n)
            # Perturb rows by 2^±40 to stress badly scaled rows
            rsh = [ldexp(1.0, 40 * (isodd(i) ? 1 : -1)) for i in 1:m]
            A_dd = ComplexDF64.(Diagonal(rsh) * A_f64)
            x_dd_true = ComplexDF64.(x_f64)
            b_dd = A_dd * x_dd_true

            F_dd = SolverDDLA(SplitDDQR(m, n))
            factorize!(F_dd, A_dd)
            @test issuccess(F_dd)
            x_dd = zeros(ComplexDF64, n)
            ldiv!(x_dd, F_dd, b_dd)
            @test Float64(norm(x_dd - x_dd_true) / norm(x_dd_true)) < 1.0e-28
            @test orth_residual(F_dd) < 1.0e-27

            # Off-variety residual detection in DD (O(1) relative perturbation on row `end`).
            # With such badly scaled rows it needs row equilibration.
            b_off = copy(b_dd); b_off[end] += ComplexDF64(rsh[end])
            F_eq = SolverDDLA(SplitDDQR(m, n; equilibrate = true))
            factorize!(F_eq, A_dd)
            ldiv!(x_dd, F_eq, b_off)
            @test orth_residual(F_eq) > 1.0e-4

            # Without it, multiplying the whole system by a constant does not change the residual
            A_1 = ComplexDF64.(A_f64)
            b_1 = A_1 * x_dd_true
            b_1[end] += one(ComplexDF64)
            for c in (2.0^-60, 1.0, 2.0^60)
                factorize!(F_dd, c .* A_1)
                ldiv!(x_dd, F_dd, c .* b_1)
                @test orth_residual(F_dd) > 1.0e-4
            end

            # Quad-double ExtendedQR{ComplexQD}
            A_qd = ComplexQD.(Diagonal(rsh) * A_f64)
            x_qd_true = ComplexQD.(x_f64)
            b_qd = A_qd * x_qd_true
            F_qd = SolverExtLA(ExtendedQR{ComplexQD}(m, n))
            factorize!(F_qd, A_qd)
            @test issuccess(F_qd)
            x_qd = zeros(ComplexQD, n)
            ldiv!(x_qd, F_qd, b_qd)
            @test Float64(norm(x_qd - x_qd_true) / norm(x_qd_true)) < 1.0e-58
            @test orth_residual(F_qd) < 1.0e-55
        end
    end

    @testset "BatchQR{8} lane parity, extreme scales, extract_lane! & zero allocs" begin
        scales = (1.0, 1.0, 1.0e-200, 1.0e-200, 1.0e200, 1.0e200, 1.0e-250, 0.0)
        for (m, n) in ((3, 1), (6, 4), (15, 9))
            As = [scales[w] .* randn(rng, ComplexF64, m, n) for w in 1:8]
            xs_true = [randn(rng, ComplexF64, n) for _ in 1:8]
            bs = [scales[w] == 0.0 ? randn(rng, ComplexF64, m) : As[w] * xs_true[w] for w in 1:8]
            A8 = [
                ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8))
                    for i in 1:m, j in 1:n
            ]
            b8 = [
                ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8))
                    for i in 1:m
            ]
            x8 = fill(zero(ComplexVec8), n)
            F8 = BatchQR{8}(m, n)
            batch_factorize!(F8, A8)
            @test all(w -> F8.nonsingular[w] == (w != 8), 1:8)
            batch_ldiv!(x8, F8, b8)
            @test (@allocated batch_factorize!(F8, A8)) == 0
            @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
            qr_sc = SplitQR(m, n)
            x_sc = zeros(ComplexF64, n)
            for w in 1:7
                xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
                @test norm(xw - xs_true[w]) / norm(xs_true[w]) < 1.0e-12
                @test F8.orth_res[w] < 1.0e-11 * max(1.0, norm(xs_true[w]))
                extract_lane!(qr_sc, F8, w)
                @test issuccess(qr_sc)
                ldiv!(x_sc, qr_sc, bs[w])
                @test norm(x_sc - xs_true[w]) / norm(xs_true[w]) < 1.0e-12
            end
        end
    end

    @testset "BatchQR{8} blocked compact-WY (m >= n >= 8)" begin
        rng = MersenneTwister(202604)
        for (m, n) in ((13, 9), (25, 21), (45, 42))
            F8 = HomotopyContinuation.LA.BatchQR{8}(m, n)
            As = [randn(rng, ComplexF64, m, n) for _ in 1:8]
            As[7] .*= 1.0e-200
            As[8] .*= 1.0e200
            xs_true = [randn(rng, ComplexF64, n) for _ in 1:8]
            bs = [As[w] * xs_true[w] + (w == 3 ? 1.0e-3 * randn(rng, ComplexF64, m) : zeros(ComplexF64, m)) for w in 1:8]
            A8 = [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8)) for i in 1:m, j in 1:n]
            b8 = [ModelKit.ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8)) for i in 1:m]
            x8 = Vector{ModelKit.ComplexVec8}(undef, n)
            batch_factorize!(F8, A8)
            batch_ldiv!(x8, F8, b8)
            @test (@allocated batch_factorize!(F8, A8)) == 0
            @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
            qr_sc = SplitQR(m, n)
            x_sc = zeros(ComplexF64, n)
            for w in 1:8
                @test F8.nonsingular[w]
                factorize!(qr_sc, As[w])
                ldiv!(x_sc, qr_sc, bs[w])
                xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
                @test norm(xw - x_sc) / max(norm(x_sc), 1.0e-300) < 1.0e-12
                @test abs(F8.orth_res[w] - qr_sc.orth_res[]) / max(1.0, qr_sc.orth_res[]) < 1.0e-12
                qr_ext = SplitQR(m, n)
                extract_lane!(qr_ext, F8, w)
                ldiv!(x_sc, qr_ext, bs[w])
                @test norm(xw - x_sc) / max(norm(x_sc), 1.0e-300) < 1.0e-12
            end
        end
    end

    @testset "BatchBandedLU{8} accuracy, distinct pivots, extreme scales & isolation" begin
        rng = MersenneTwister(202605)
        for (n, kl, ku) in ((8, 1, 1), (16, 2, 3), (38, 2, 3), (20, 4, 2))
            rperm = randperm(rng, n); cperm = randperm(rng, n)
            spec = (; kl, ku, rperm, cperm, cost = 0.0)
            F8 = HomotopyContinuation.LA.BatchBandedLU{8}(spec, n)
            As = [zeros(ComplexF64, n, n) for _ in 1:8]
            bs = [randn(rng, ComplexF64, n) for _ in 1:8]
            for w in 1:8, j in 1:n, i in max(1, j - ku):min(n, j + kl)
                As[w][rperm[i], cperm[j]] = randn(rng, ComplexF64)
            end
            As[7] .*= 1.0e-200; As[8] .*= 1.0e200
            A8 = [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8)) for i in 1:n, j in 1:n]
            b8 = [ModelKit.ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8)) for i in 1:n]
            x8 = Vector{ModelKit.ComplexVec8}(undef, n)
            batch_factorize!(F8, A8)
            batch_ldiv!(x8, F8, b8)
            @test (@allocated batch_factorize!(F8, A8)) == 0
            @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
            @test any(k -> length(unique(F8.ipiv[:, k])) > 1, 1:n)
            Fs = HomotopyContinuation.LA.BandedLU(spec, n)
            xs = zeros(ComplexF64, n)
            for w in 1:8
                @test F8.nonsingular[w]
                factorize!(Fs, As[w]); ldiv!(xs, Fs, bs[w])
                xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
                @test norm(xw - xs) / max(norm(xs), 1.0e-300) < 1.0e-13
                Fe = HomotopyContinuation.LA.BandedLU(spec, n)
                extract_lane!(Fe, F8, w)
                ldiv!(xs, Fe, bs[w])
                @test norm(xw - xs) / max(norm(xs), 1.0e-300) < 1.0e-13
            end
        end
        # Singular lane isolation
        n, kl, ku = 12, 2, 2
        spec = (; kl, ku, rperm = collect(1:n), cperm = collect(1:n), cost = 0.0)
        F8 = HomotopyContinuation.LA.BatchBandedLU{8}(spec, n)
        As = [zeros(ComplexF64, n, n) for _ in 1:8]
        for w in 1:8, j in 1:n, i in max(1, j - ku):min(n, j + kl)
            As[w][i, j] = randn(rng, ComplexF64)
        end
        As[4][:, 5] .= 0.0
        A8 = [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8)) for i in 1:n, j in 1:n]
        bs = [randn(rng, ComplexF64, n) for _ in 1:8]
        b8 = [ModelKit.ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8)) for i in 1:n]
        x8 = Vector{ModelKit.ComplexVec8}(undef, n)
        batch_factorize!(F8, A8); batch_ldiv!(x8, F8, b8)
        @test !F8.nonsingular[4]
        for w in 1:8
            w == 4 && continue
            @test F8.nonsingular[w]
            xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
            xs = As[w] \ bs[w]
            @test norm(xw - xs) / norm(xs) < 1.0e-12
        end
    end

    @testset "TriSchurLU & BatchTriSchurLU{8}" begin
        rng = MersenneTwister(202606)
        k, g = 11, 4
        n = k + g
        rperm = randperm(rng, n); cperm = randperm(rng, n)
        tri_rows = rperm[1:k]; tri_cols = cperm[1:k]
        rem_rows = rperm[(k + 1):n]; rem_cols = cperm[(k + 1):n]
        # Structurally lower-triangular k×k block L, dense C (k×g), B (g×k), D (g×g)
        row_vars = [Int[] for _ in 1:n]
        for i in 1:k
            r = tri_rows[i]
            for j in 1:i
                (j == i || rand(rng) < 0.4) && push!(row_vars[r], tri_cols[j])
            end
            append!(row_vars[r], rem_cols)
            sort!(unique!(row_vars[r]))
        end
        for i in 1:g
            r = rem_rows[i]
            append!(row_vars[r], tri_cols)
            append!(row_vars[r], rem_cols)
            sort!(unique!(row_vars[r]))
        end
        spec = HomotopyContinuation.LA._build_tri_schur_spec(row_vars, n, tri_rows, tri_cols)
        @test spec !== nothing
        As = [zeros(ComplexF64, n, n) for _ in 1:8]
        bs = [randn(rng, ComplexF64, n) for _ in 1:8]
        for w in 1:8
            for r in 1:n, c in row_vars[r]
                As[w][r, c] = randn(rng, ComplexF64)
            end
            # Keep triangular diagonal well-conditioned so fast path triggers
            for i in 1:k
                As[w][tri_rows[i], tri_cols[i]] += 4.0 * one(ComplexF64)
            end
        end
        Fs = HomotopyContinuation.LA.TriSchurLU(spec)
        xs = zeros(ComplexF64, n)
        factorize!(Fs, As[1]); ldiv!(xs, Fs, bs[1])
        @test issuccess(Fs) && !Fs.fallback[]
        @test norm(xs - (As[1] \ bs[1])) / norm(xs) < 1.0e-12
        F8 = HomotopyContinuation.LA.BatchTriSchurLU{8}(spec)
        A8 = [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8)) for i in 1:n, j in 1:n]
        b8 = [ModelKit.ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8)) for i in 1:n]
        x8 = Vector{ModelKit.ComplexVec8}(undef, n)
        batch_factorize!(F8, A8); batch_ldiv!(x8, F8, b8)
        @test (@allocated batch_factorize!(F8, A8)) == 0
        @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
        for w in 1:8
            @test F8.nonsingular[w] && !F8.fallback[w]
            xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
            xref = As[w] \ bs[w]
            @test norm(xw - xref) / norm(xref) < 1.0e-12
            Fe = HomotopyContinuation.LA.TriSchurLU(spec)
            extract_lane!(Fe, F8, w)
            ldiv!(xs, Fe, bs[w])
            @test norm(xs - xref) / norm(xref) < 1.0e-12
        end
    end

    @testset "BatchBlockSchurLU{8} general-l kernels" begin
        rng = MersenneTwister(202607)
        for (m, l, nb, g) in ((4, 2, 3, 6), (10, 7, 2, 6), (10, 8, 3, 6), (20, 10, 2, 20))
            n = nb * m
            blocks = [(collect(((bi - 1) * m + 1):(bi * m)), collect(((bi - 1) * l + 1):(bi * l))) for bi in 1:nb]
            globals = collect((nb * l + 1):n)
            spec = (; blocks, globals, global_rows = Int[], cost = 0.0)
            F8 = HomotopyContinuation.LA.BatchBlockSchurLU{8}(spec, n)
            As = [zeros(ComplexF64, n, n) for _ in 1:8]
            bs = [randn(rng, ComplexF64, n) for _ in 1:8]
            for w in 1:8, (rs, ls) in blocks
                for r in rs, c in ls
                    As[w][r, c] = randn(rng, ComplexF64)
                end
                for r in rs, c in globals
                    As[w][r, c] = randn(rng, ComplexF64)
                end
            end
            A8 = [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), 8), ntuple(w -> imag(As[w][i, j]), 8)) for i in 1:n, j in 1:n]
            b8 = [ModelKit.ComplexVec8(ntuple(w -> real(bs[w][i]), 8), ntuple(w -> imag(bs[w][i]), 8)) for i in 1:n]
            x8 = Vector{ModelKit.ComplexVec8}(undef, n)
            batch_factorize!(F8, A8); batch_ldiv!(x8, F8, b8)
            @test (@allocated batch_factorize!(F8, A8)) == 0
            @test (@allocated batch_ldiv!(x8, F8, b8)) == 0
            for w in 1:8
                @test F8.nonsingular[w] && !F8.fallback[w]
                xw = [ComplexF64(x8[i].r[w], x8[i].i[w]) for i in 1:n]
                xref = As[w] \ bs[w]
                @test norm(xw - xref) / norm(xref) < 1.0e-12
                Fe = HomotopyContinuation.LA.BlockSchurLU(spec, n)
                extract_lane!(Fe, F8, w)
                xe = zeros(ComplexF64, n); ldiv!(xe, Fe, bs[w])
                @test norm(xe - xref) / norm(xref) < 1.0e-12
            end
        end
    end

    @testset "Sparse ExtLU (with column ordering) & ExtQR" begin
        rng = MersenneTwister(202608)
        # Dense columns first -> triggers use_cperm in SplitDDLU & ExtendedLU{ComplexQD}
        n = 32
        A_dd = zeros(ComplexDF64, n, n)
        for j in 1:8, i in 1:n
            A_dd[i, j] = ComplexDF64(randn(rng, ComplexF64))
        end
        for j in 9:n
            A_dd[j, j] = ComplexDF64(randn(rng, ComplexF64))
            A_dd[mod1(j + 1, n), j] = ComplexDF64(randn(rng, ComplexF64))
        end
        x_dd = [ComplexDF64(randn(rng, ComplexF64)) for _ in 1:n]
        b_dd = A_dd * x_dd
        Fdd = HomotopyContinuation.LA.SplitDDLU(n)
        factorize!(Fdd, A_dd)
        @test issuccess(Fdd) && Fdd.use_cperm[]
        xo_dd = Vector{ComplexDF64}(undef, n)
        ldiv!(xo_dd, Fdd, b_dd)
        @test Float64(norm(xo_dd - x_dd) / norm(x_dd)) < 1.0e-28
        @test (@allocated factorize!(Fdd, A_dd)) == 0
        @test (@allocated ldiv!(xo_dd, Fdd, b_dd)) == 0

        A_qd = HomotopyContinuation.ComplexQD.(A_dd)
        x_qd = HomotopyContinuation.ComplexQD.(x_dd)
        b_qd = A_qd * x_qd
        Fqd = HomotopyContinuation.ExtendedLU{HomotopyContinuation.ComplexQD}(n)
        factorize!(Fqd, A_qd)
        @test issuccess(Fqd) && Fqd.use_cperm[]
        xo_qd = Vector{HomotopyContinuation.ComplexQD}(undef, n)
        ldiv!(xo_qd, Fqd, b_qd)
        @test Float64(norm(xo_qd - x_qd) / norm(x_qd)) < 1.0e-55

        # Sparse & dense SplitDDQR
        for sp in (true, false)
            m_qr, n_qr = 28, 24
            Aq = zeros(ComplexDF64, m_qr, n_qr)
            for j in 1:n_qr
                Aq[j, j] = ComplexDF64(randn(rng, ComplexF64))
                for i in 1:m_qr
                    (!sp || rand(rng) < 0.15) && (Aq[i, j] = ComplexDF64(randn(rng, ComplexF64)))
                end
            end
            xq = [ComplexDF64(randn(rng, ComplexF64)) for _ in 1:n_qr]
            bq = Aq * xq
            Fqr = HomotopyContinuation.LA.SplitDDQR(m_qr, n_qr)
            factorize!(Fqr, Aq)
            @test issuccess(Fqr) && (Fqr.sparse[] == sp)
            xoq = Vector{ComplexDF64}(undef, n_qr)
            ldiv!(xoq, Fqr, bq)
            @test Float64(norm(xoq - xq) / norm(xq)) < 1.0e-28
            @test (@allocated factorize!(Fqr, Aq)) == 0
            @test (@allocated ldiv!(xoq, Fqr, bq)) == 0
        end
    end
end

@testset "LA submodule isolation" begin
    HC = HomotopyContinuation
    @test isdefined(HC, :LA) && HC.LA isa Module
    @test parentmodule(HC.LA) === HC
    for T in (
            HC.SplitLU, HC.LA.SchurLU, HC.LA.BlockSchurLU, HC.LA.ConstRowSchurLU,
            HC.LA.TriSchurLU, HC.LA.BandedLU, HC.LA.SplitQR, HC.LA.SolverLU,
            HC.ExtendedLU, HC.LA.SplitDDLU, HC.LA.ExtendedQR, HC.LA.SplitDDQR,
            HC.LA.BatchSplitLU, HC.LA.BatchSchurLU, HC.LA.BatchQR, HC.LA.BatchSolverLU,
        )
        @test parentmodule(T) === HC.LA
    end
    for priv in (
            :_jacobi_svd, :_rcm_order, :_factorize_split_in_place!,
            :_detect_block_schur, :_detect_const_row_schur,
            :_build_tri_schur_spec, :LAPACK_LU_MIN, :LAPACK_INV_MIN,
            :_BLAS_GUARD_COUNT,
        )
        @test isdefined(HC.LA, priv)
        @test !isdefined(HC, priv)
    end
end
