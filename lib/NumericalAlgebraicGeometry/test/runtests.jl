using HomotopyContinuationCore
using CertifiedPathTracking
using MonodromyHomotopy
using NumericalAlgebraicGeometry
using HomotopyContinuationCore: ModelKit
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "NumericalAlgebraicGeometry standalone typed API" begin
    @var x y z

    # Reducible curve: union of circle x^2 + y^2 - 1 = 0 and line x - y = 0
    F = System([(x^2 + y^2 - 1) * (x - y)], [x, y])

    W = witness_set(F, TotalDegree(); dim = 1, seed = 17, workers = 1)
    @test W isa WitnessSet
    @test dim(W) == 1
    @test degree(W) == 3

    D = nid(F, TotalDegree(); seed = 17, workers = 1)
    @test D isa NumericalDecomposition
    @test length(components(D, 1)) == 2
    @test sort(degree.(components(D, 1))) == [1, 2]

    # Point membership test on witness set
    @test membership([1.0, 0.0], W)
    @test membership([2.0, 2.0], W)
    @test !membership([3.0, 1.0], W)

    # Pseudo-witness set for projection of twisted cubic (t, t^2, t^3) -> (x, y)
    C = System([y - x^2, z - x^3], [x, y, z])
    Wc = witness_set(C, TotalDegree(); dim = 1, seed = 17, workers = 1)
    PW = pseudo_witness_set(Wc, [x, y])
    @test PW isa PseudoWitnessSet
    @test degree(PW) == 2
end

include("partition_retry_test.jl")
