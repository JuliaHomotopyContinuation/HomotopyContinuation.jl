module RelatedRegressionTests
using HomotopyContinuation, LinearAlgebra, Test, Random
using HomotopyContinuation.PolyhedralHomotopy: MixedSubdivisions
const HC = HomotopyContinuation
include("../test_systems.jl")

@testset verbose = true "Related regression tests" begin
    for suite in ("additional", "binomial_system", "polyhedral", "endgame", "linear", "endgame_tracker")
        Random.seed!(0x8b868a97)
        include(suite * "_test.jl")
    end
    include("path_displays.jl")
end
end
