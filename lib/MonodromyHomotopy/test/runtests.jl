using HomotopyContinuationCore
using MonodromyHomotopy
using Test

@testset "MonodromyHomotopy standalone" begin
    @var x p
    F = System([x^3 - p], [x], [p])
    R = monodromy_solve(F, [1.0 + 0im], [1.0 + 0im]; show_progress = false, seed = 1)
    @test nsolutions(R) == 3
end
