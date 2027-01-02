# Include this file in a separate module for each group of regression tests.
using HomotopyContinuation, LinearAlgebra, Test, Random
const HC = HomotopyContinuation
include("../test_systems.jl")

function run_regression_tests(suites...)
    return @testset verbose = true "Regression tests" begin
        for suite in suites
            Random.seed!(0x8b868a97)
            include(suite * "_test.jl")
        end
    end
end
