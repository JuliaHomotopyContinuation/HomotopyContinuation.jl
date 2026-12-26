using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD
using PolyhedralHomotopy
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "PolyhedralHomotopy standalone typed API" begin
    @var x y
    F = System([x^2 + y^2 - 1, x * y - 1 // 4], [x, y])

    @test mixed_volume(F) == 4
    @test paths_to_track(F, Polyhedral()) == 4
    @test paths_to_track(F, AutoPolyhedral()) == 4

    R_poly = solve(F, Polyhedral(); seed = 17, workers = 1)
    @test nsolutions(R_poly) == 4
    @test ndistinct_certified(certification(R_poly)) == 4

    R_auto = solve(F, AutoPolyhedral(); seed = 17, workers = 1)
    @test nsolutions(R_auto) == 4

    S, starts = solver_startsolutions(F, Polyhedral(); seed = 17, workers = 1)
    @test length(starts) == 4
    @test nsolutions(solve(S, starts)) == 4

    let (solver, starts_c) = polyhedral(System([x^2 - 1], [x]); compile = :none)
        @test count(is_success, track.(solver, starts_c)) == 2
    end

    # Verify MixedSubdivisions is isolated inside PolyhedralHomotopy
    @test !isdefined(HomotopyContinuationCore, :MixedSubdivisions)
    @test parentmodule(PolyhedralHomotopy) === PolyhedralHomotopy
end

include("mixed_subdivisions_test.jl")
include("simd_homotopies_test.jl")
include("start_systems_test.jl")
include("polyhedral_iterator_test.jl")
