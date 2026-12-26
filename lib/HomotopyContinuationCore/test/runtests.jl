using HomotopyContinuationCore
using Test

@testset "HomotopyContinuationCore standalone" begin
    @var x y
    F = System([x^2 + y^2 - 5, x * y - 2], [x, y])
    @test paths_to_track(F, TotalDegree()) == 4
    @test paths_to_track(F, AutoStartSystem()) == 4
    R = solve(F, TotalDegree(); show_progress = false)
    @test nsolutions(R) == 4
    C = certify(F, R)
    @test ncertified(C) == 4
end
