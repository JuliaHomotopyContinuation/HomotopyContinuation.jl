using Test, LinearAlgebra, Random, HomotopyContinuation
include("run_tier_a.jl")
include("block_orbits.jl")

@testset "Permutation of tensor factors" begin
    rng = MersenneTwister(17)
    d = BlockOrbitDistance([1:2, 3:4, 5:6])
    @test_throws ArgumentError BlockOrbitDistance([[1, 3], [2, 4]])
    permutations = [
        vcat([2i - 1, 2i], [2j - 1, 2j], [2k - 1, 2k])
            for i in 1:3 for j in 1:3 for k in 1:3 if i != j && j != k && k != i
    ]
    brute(x, y) = minimum(p -> norm(x - y[p], Inf), permutations)
    x = randn(rng, ComplexF64, 6)
    points = UniquePoints(x, 1; distance = d)
    for i in 1:64
        y = randn(rng, ComplexF64, 6)
        @test d(x, y) == brute(x, y)
        @test add!(points, y, i) == (i, true)
        for perm in permutations
            @test search_in_radius(points, y[perm], 0.0) == i
            @test search_in_radius(points, y[perm] .+ 1.0e-10, 1.0e-8) == i
        end
    end
    @test search_in_radius(points, zeros(6), 0.0) === nothing
    @test search_in_radius(points, x, 10.0) == 1
    @test _within_blocks([1, 0], [0, 2], 1, 1.0)
    @test !_within_blocks([1, 0], [0, 3], 1, 1.0)
    @test d(ComplexF64[1, 2, 3, 4, 5, 6], zeros(6)) == 6.0
end

@testset "Rank-10 tensor classes after elimination" begin
    data = LargeScaleSuite.build_tensor_decomp_4_5_7(
        Variable, System;
        rng = MersenneTwister(1001)
    )
    blocks = data.extra[:blocks]
    same = block_permutation_classes(blocks)
    torn = HomotopyContinuation._maybe_tear_system(data.F)
    @test length(torn.core_var_indices) == 133
    # Each cyclic shift moves a different factor into the eliminated block.
    starts = [circshift(data.x0, 14i) for i in 0:9]
    for tearing in (:none, :safe)
        R = monodromy_solve(
            data.F, starts, data.p0; same_class = same,
            expected_classes = 1, tearing, graph = :petal, workers = 1, seed = 19
        )
        @test is_complete(R) && nclasses(R) == 1
        @test same(only(solutions(R)), data.x0)
        @test ndistinct_certified(certification(R)) == 1
    end
end

@testset "Tier A counts" begin
    @test_throws ArgumentError parse_cli(["--checkpoints="])
    @test_throws ArgumentError parse_cli(["--checkpoints=  "])
    gaussian = (; is_lower_bound = false, expected_roots = 248400, expected_orbits = 10350)
    @test target_match(gaussian, true, 248400, 10350)
    @test !target_match(gaussian, true, 248379, 10350)
    @test !target_match(gaussian, true, 248400, 10349)
    @test target_match(gaussian, false, 10350, 10350)
    @test !target_match(gaussian, false, 10349, 10350)
    bound = (; is_lower_bound = true, expected_roots = 10, expected_orbits = 10)
    @test target_match(bound, false, 12, 12)
    @test !target_match(bound, false, 9, 9)
end
