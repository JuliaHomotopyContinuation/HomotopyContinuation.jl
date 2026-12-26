using HomotopyContinuationCore
using PolyhedralHomotopy
using Test

@testset "PolyhedralHomotopy standalone" begin
    @var x y
    F = System([x^2 + y - 2, x + y^2 - 2], [x, y])
    @test paths_to_track(F, Polyhedral()) == 4
    R = solve(F, Polyhedral(); show_progress = false)
    @test nsolutions(R) == 4
    S, starts = polyhedral(F; seed = 3)
    @test S isa PolyhedralTracker
    @test length(starts) == 4
end
