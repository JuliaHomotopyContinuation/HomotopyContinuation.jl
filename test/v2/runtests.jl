# The test systems and numerical inputs come from v2.24.1. Keep test globals local.
module V2RegressionTests
using HomotopyContinuation, LinearAlgebra, Test, Random
const HC = HomotopyContinuation
include("../test_systems.jl")

@testset verbose = true "Release regression tests from v2.24.1" begin
    for suite in ("solve", "result", "certification", "witness_set", "nid", "monodromy")
        Random.seed!(0x8b868a97)
        include(suite * "_test.jl")
    end
end
end
