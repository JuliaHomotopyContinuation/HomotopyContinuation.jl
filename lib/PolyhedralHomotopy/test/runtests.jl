using HomotopyContinuationCore
using HomotopyContinuationCore: ComplexDF64
using PolyhedralHomotopy
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "PolyhedralHomotopy standalone typed API" begin
    @var x y
    F = System([x^2 + y - 2, x + y^2 - 2], [x, y])

    @test paths_to_track(F, Polyhedral()) == 4
    @test paths_to_track(F, AutoPolyhedral()) == 4

    R_poly = solve(F, Polyhedral(); seed = 17, show_progress = false)
    @test nsolutions(R_poly) == 4
    @test is_complete(R_poly)
    @test all(q -> norm(F(q), Inf) < 1.0e-8, solutions(R_poly))

    R_auto = solve(F, AutoPolyhedral(); seed = 17, show_progress = false)
    @test nsolutions(R_auto) == 4

    S, starts = solver_startsolutions(F, Polyhedral(); seed = 17)
    @test length(starts) == 4
    @test occursin("4", sprint(show, starts))
    @test occursin("4", sprint(show, MIME"text/plain"(), starts))
    @test nsolutions(solve(S; show_progress = false)) == 4

    S2 = Solver(F, Polyhedral(); seed = 17)
    @test nsolutions(solve(S2; show_progress = false)) == 4
end

include("mixed_subdivisions_test.jl")
include("polyhedral_iterator_test.jl")
include("start_systems_test.jl")
