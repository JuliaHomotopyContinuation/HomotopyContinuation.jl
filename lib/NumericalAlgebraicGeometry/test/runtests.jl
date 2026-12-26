using HomotopyContinuationCore
using NumericalAlgebraicGeometry
using Test

@testset "NumericalAlgebraicGeometry standalone" begin
    @var x y
    F = System([x^2 + y^2 - 5], [x, y])
    W = witness_set(F; seed = 1, show_progress = false)
    @test dim(W) == 1
    @test degree(W) == 2
end
