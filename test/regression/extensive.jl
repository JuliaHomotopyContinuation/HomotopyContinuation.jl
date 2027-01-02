# These larger checks are not part of the default suite.
module ExtensiveRegressionTests
using HomotopyContinuation, LinearAlgebra, Test, Random
include("../test_systems.jl")
Random.seed!(0x8b868a97)
include("extensive_test.jl")
end
