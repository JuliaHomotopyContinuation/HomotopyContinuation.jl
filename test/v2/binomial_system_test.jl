@testset "Binomial System Test" begin
    # v2.24.1 used GMP setters for Windows. v3 uses checked Int128 and BigInt.
    # Build one cell for the original x^A = b, without the random phase changes
    # of polyhedral_start_system. v3 stores one exponent vector per row.
    # The iterator computes all roots from this cell.
    function binomial_starts(A, b)
        V = Matrix{Int32}(transpose(A))
        L, U = HC.PolyhedralHomotopy.column_hnf(V)
        d = Int.(diag(L))
        D = HC.Float64x2
        radii = exp.(Float64.(V) \ log.(abs.(b)))
        turns = [
            HC.ModelKit.xatan(D(imag(z)), D(real(z))) /
                (2 * HC.ModelKit._XCONSTS_DD.pi) for z in b
        ]
        fast = max(maximum(abs, L), maximum(abs, U)) <= 64
        cell = HC.PolyhedralHomotopy._ToricCellSolver(
            Float64.(L), Float64.(U), D.(L), D.(U), inv.(D.(d)), d, radii,
            angle.(b), turns, V, b, nothing, nothing, fast, maximum(abs, V),
            prod(d), 0, Int32(1),
        )
        X = HC.PolyhedralStartSolutionsIterator(length(b), [cell], [0], prod(d))
        @test length(unique(X)) == length(X) == abs(round(Int, det(Float64.(A))))
        X
    end

    @testset "Hermite Normal Form" begin
        A = [0 3 1 0; -2 2 -1 2; 1 -1 2 3; -3 3 3 2]
        H, U = HC.PolyhedralHomotopy.column_hnf(A)
        @test A * U == H

        D = zeros(Int, 1, 1)
        D[1, 1] = -2
        H, U = HC.PolyhedralHomotopy.column_hnf(D)
        @test H[1, 1] == 2
        @test U[1, 1] == -1

        # The v2 overflow case fits the v3 Int128 calculation.
        A = [
            2 4 4 2 -4 -3 -4 3 0 3
            -4 -2 -5 -5 1 0 -3 0 -1 -2
            -3 5 -3 1 4 3 -1 -4 -1 0
            1 3 3 4 -2 -3 -2 -5 -4 -3
            2 2 0 2 -4 4 3 -4 -2 -4
            -3 -3 1 1 -4 4 0 4 4 -4
            -3 -1 -1 -1 2 -4 -3 -4 4 -4
            0 1 -2 4 5 4 3 1 -5 2
            -5 -4 -5 3 1 5 0 -3 -3 -1
            2 -5 -3 -1 -1 5 -4 5 -3 1
        ]
        @test HC.PolyhedralHomotopy.column_hnf(A) == HC.PolyhedralHomotopy._column_hnf_typed(BigInt, A)
        H, U = HC.PolyhedralHomotopy.column_hnf(A)
        @test BigInt.(A) * U == H
    end

    @testset "Solving (unit b)" begin
        A = [0 1 1 0 -1; 0 0 0 1 -1; -1 0 -1 0 -1; 0 -1 0 -1 -1; 1 0 0 0 -1]
        b = [
            0.9053223983046926 + 0.4247250347316951im,
            0.7000429487508004 - 0.7141007421255663im,
            0.018811552539476483 - 0.9998230470893611im,
            -0.9983533473373446 + 0.057363698105327716im,
            0.9999409355072137 - 0.010868555421874721im,
        ]
        X = binomial_starts(A, b)
        @test maximum(X) do x
            maximum(abs.([prod(x .^ a) for a in eachcol(A)] - b) ./ abs.(b))
        end < 1.0e-12

        A = [
            3 2 3 4 2 5
            6 -3 8 -3 8 7
            -2 -5 7 3 6 5
            1 2 3 4 5 6
            1 0 2 0 5 0
            1 2 0 -3 0 5
        ]
        b = randn(ComplexF64, 6)
        b ./= abs.(b)
        X = binomial_starts(A, b)
        @test maximum(X) do x
            maximum(abs.([prod(x .^ a) for a in eachcol(A)] - b) ./ abs.(b))
        end < 1.0e-12
    end

    @testset "General solving" begin
        A = [0 1 1 0 -1; 0 0 0 1 -1; -1 0 -1 0 -1; 0 -1 0 -1 -1; 1 0 0 0 -1]
        b = randn(ComplexF64, size(A, 1))
        X = binomial_starts(A, b)
        @test maximum(X) do x
            maximum(abs.([prod(x .^ a) for a in eachcol(A)] - b) ./ abs.(b))
        end < 1.0e-12

        A = [
            3 2 3 4 2 5
            6 -3 8 -3 8 7
            -2 -5 7 3 6 5
            1 2 3 4 5 6
            1 0 2 0 5 0
            1 2 0 -3 0 5
        ]
        b = randn(ComplexF64, 6)
        X = binomial_starts(A, b)
        @test maximum(X) do x
            maximum(abs.([prod(x .^ a) for a in eachcol(A)] - b) ./ abs.(b))
        end < 1.0e-12
    end

    @testset "MixedCell" begin
        f = cyclic(5)
        supp, _ = HC.HomotopyContinuationCore.extract_polynomial_support(f)
        cells, lift = MixedSubdivisions.fine_mixed_cells(supp; threads = false)
        coeffs = map(l -> randn(ComplexF64, length(l)), lift)
        cell = first(cells)
        edges = enumerate(cell.indices)
        A = hcat([supp[i][:, a] - supp[i][:, b] for (i, (a, b)) in edges]...)
        b = [-coeffs[i][v] / coeffs[i][u] for (i, (u, v)) in edges]
        X = binomial_starts(A, b)
        @test maximum(X) do x
            maximum(abs.([prod(x .^ a) for a in eachcol(A)] - b) ./ abs.(b))
        end < 1.0e-12
        @test length(X) == MixedSubdivisions.volume(cell)

        # Check the solver cells built by the production path as well.
        _, starts = HC.polyhedral_start_system(f; only_torus = true, threading = false)
        @test length(starts) == 70
        @test maximum(starts) do x
            solver = starts.cells[x.cell_id]
            rhs = solver.neg_gb_over_ga
            maximum(abs.([prod(x .^ v) for v in eachrow(solver.V)] - rhs) ./ abs.(rhs))
        end < 1.0e-12
    end

    @testset "Int128 overflow and automatic BigInt fallback" begin
        # The inverse contains twice the largest representable Int128.
        A = Int128[1 typemax(Int128) 0; 0 1 2; 0 0 1]
        @test_throws OverflowError HC.PolyhedralHomotopy._column_hnf_typed(Int128, A)
        H, U = HC.PolyhedralHomotopy.column_hnf(A)
        @test eltype(U) == BigInt
        @test BigInt.(A) * U == H == I
    end
end
