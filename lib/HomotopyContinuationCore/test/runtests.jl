using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "HomotopyContinuationCore standalone typed API" begin
    @var x y
    F = System([x^2 + y^2 - 1, x - y], [x, y])

    @test paths_to_track(F, TotalDegree()) == 2
    @test paths_to_track(F, MultiHomogeneous()) == 2
    @test paths_to_track(F, AutoStartSystem()) == 2

    R = solve(F, TotalDegree(); seed = 17, workers = 1)
    @test nsolutions(R) == 2
    @test ndistinct_certified(certification(R)) == 2
    @test all(z -> abs(z[1]^2 + z[2]^2 - 1) < 1.0e-12 && abs(z[1] - z[2]) < 1.0e-12, solutions(R))

    S = Solver(F, TotalDegree(); seed = 17, workers = 1)
    @test nsolutions(solve(S)) == 2

    S2, starts = solver_startsolutions(F, TotalDegree(); seed = 17, workers = 1)
    @test length(starts) == 2
    @test nsolutions(solve(S2, starts)) == 2
end

const CORE_TEST_FILES = [
    "linear_algebra_test.jl",
    "simd_la_test.jl",
    "factorization_test.jl",
    "svd_test.jl",
    "homotopy_protocol_test.jl",
    "composed_homotopies_test.jl",
    "symbolic_kit_integration_test.jl",
    "tracker_test.jl",
    "endgame_test.jl",
    "endgame_reuse_test.jl",
    "tracking_precision_test.jl",
    "duplicates_test.jl",
    "solve_test.jl",
    "solve_checkpoint_test.jl",
    "iterator_test.jl",
    "interrupt_test.jl",
    "checkpoints_test.jl",
    "certification_test.jl",
    "streaming_certification_test.jl",
    "interface_paths_test.jl",
    "point_search_test.jl",
    "solver_tools_test.jl",
]

for f in CORE_TEST_FILES
    include(f)
end
