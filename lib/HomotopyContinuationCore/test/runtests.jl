using HomotopyContinuationCore
using HomotopyContinuationCore: ComplexDF64
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

struct _CoreTestBatchSink <: HomotopyContinuationCore.AbstractBatchSink
    results::Vector{PathResult}
    endpoints::Vector{Vector{ComplexF64}}
end
HomotopyContinuationCore._endpoint_copy!(sink::_CoreTestBatchSink, k, x) = (sink.endpoints[k] = copy(x))
function HomotopyContinuationCore._emit_done!(sink::_CoreTestBatchSink, k::Int, r::PathResult)
    sink.results[k] = r
    return nothing
end

const CORE_TEST_FILES = [
    "core_api_test.jl",
    "linear_algebra_test.jl",
    "svd_test.jl",
    "homotopy_protocol_test.jl",
    "symbolic_kit_integration_test.jl",
    "factorization_test.jl",
    "tracker_test.jl",
    "endgame_test.jl",
    "duplicates_test.jl",
    "solve_test.jl",
    "solve_checkpoint_test.jl",
    "iterator_test.jl",
    "interrupt_test.jl",
    "checkpoints_test.jl",
    "certification_test.jl",
    "streaming_certification_test.jl",
    "interface_paths_test.jl",
    "point_search_test.jl",
    "solver_tools_test.jl",
]

for f in CORE_TEST_FILES
    include(f)
end
