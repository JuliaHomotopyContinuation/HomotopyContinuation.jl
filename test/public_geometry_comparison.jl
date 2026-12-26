# This file also runs unchanged with the v2.24.1 project.
using HomotopyContinuation, Test

@testset "Public geometry calls" begin
    @var x y
    F = System([x^2 + y^2 - 5], [x, y])
    L = LinearSubspace(ComplexF64[1 1], ComplexF64[-1])
    opts = (; seed = UInt32(41), threading = false, show_progress = false)
    W = witness_set(F, L; opts...)
    @test (dim(W), codim(W), degree(W)) == (1, 1, 2)
    @test sort(real.(solutions(W))) ≈ [[-2, 1], [1, -2]]
    @test results(W) isa Vector{PathResult}
    @test solution.(results(W)) == solutions(W)
    @test all(is_nonsingular, results(W))

    C = intersect(W, x - 2; show_progress = false, threading = false)
    @test C isa WitnessSet
    @test (dim(C), degree(C)) == (0, 2)
    @test sort(real.(solutions(C)); by = last) ≈ [[2, -1], [2, 1]]

    D = nid(F; opts...)
    @test seed(D) == 41
    @test degrees(D) == Dict(1 => [2])
    @test ncomponents(D) == n_components(D) == 1
    @test length(witness_sets(D, 1)[1]) == 1
    @test all(is_irreducible, witness_sets(D, 1)[1])

    @var p
    A = System([x^2 - p], [x], [p])
    M = monodromy_solve(A, [[1.0]], [1.0]; target_solutions_count = 2, opts...)
    @test is_success(M)
    @test nresults(M) == 2
    @test results(M) isa Vector{PathResult}
    @test solution.(results(M)) == solutions(M)
    @test sort(only.(real.(solutions(M)))) ≈ [-1, 1]

    # V3 gives the geometry in the heading, including in arrays.
    heading(d) = pkgversion(HomotopyContinuation).major == 2 ?
        "Witness set for dimension $d of degree 2" : "Affine witness set of dimension $d and degree 2"
    for (object, title) in (
            (W, heading(1)),
            (C, heading(0)),
            (D, "Numerical irreducible decomposition with 1 component"),
        )
        display_text = sprint(show, MIME"text/plain"(), object)
        @test startswith(display_text, title)
        abspath(PROGRAM_FILE) == (@__FILE__) && println(display_text)
    end
end
