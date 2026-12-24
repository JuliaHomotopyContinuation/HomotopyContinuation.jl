# The release kept these larger checks separate from the default suite.
module V2ExtensiveTests
using HomotopyContinuation, LinearAlgebra, Test, Random
include("../test_systems.jl")
Random.seed!(0x8b868a97)
include("extensive_test.jl")
end
