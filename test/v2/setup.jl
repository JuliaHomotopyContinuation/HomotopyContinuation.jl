# Include this file in a separate module for each release test group.
using HomotopyContinuation, LinearAlgebra, Test, Random
const HC = HomotopyContinuation
include("../test_systems.jl")

function run_release_tests(suites...)
    return @testset verbose = true "Release regression tests from v2.24.1" begin
        for suite in suites
            Random.seed!(0x8b868a97)
            include(suite * "_test.jl")
        end
    end
end
