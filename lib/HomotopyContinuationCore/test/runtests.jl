using HomotopyContinuationCore
using HomotopyContinuationCore: ComplexDF64
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

const CORE_TEST_FILES = [
    "core_api_test.jl",
    "linear_algebra_test.jl",
    "svd_test.jl",
    "homotopy_protocol_test.jl",
    "symbolic_kit_integration_test.jl",
    "certification_test.jl",
    "endgame_test.jl",
    "interface_paths_test.jl",
    "point_search_test.jl",
    "solver_tools_test.jl",
]

for f in CORE_TEST_FILES
    include(f)
end
