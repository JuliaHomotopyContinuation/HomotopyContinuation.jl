using ModelKit
using ModelKit: ComplexDF64, ComplexQD
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "ModelKit" begin
    include("symbolic_test.jl")
    include("operations_test.jl")
    include("e2e_test.jl")
    include("slp_test.jl")
    include("simd_interpreter_test.jl")
end
