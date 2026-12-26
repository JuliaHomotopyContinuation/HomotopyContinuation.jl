using Test
using CheckConcreteStructs: all_concrete
using ModelKit

const ROOT = dirname(dirname(dirname(dirname(@__DIR__))))
include(joinpath(ROOT, "workloads", "workloads.jl"))
include(joinpath(ROOT, "test", "quality", "helpers", "concrete_types_analysis.jl"))

const ALLOWLIST = Set{Tuple{Symbol, Symbol}}(
    [
        (:ModelKit, :IRStatement),
        (:ModelKit, :LitKey),
        (:ModelKit, :Node),
        (:ModelKit, :_HTerm),
    ]
)

test_concrete_types((ModelKit,), Workloads.run, (:modelkit_evaluation,); allowlist = ALLOWLIST)
