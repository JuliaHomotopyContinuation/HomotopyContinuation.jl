using Test
using CheckConcreteStructs: all_concrete
using HomotopyContinuationCore

const ROOT = dirname(dirname(dirname(dirname(@__DIR__))))
include(joinpath(ROOT, "workloads", "workloads.jl"))
include(joinpath(ROOT, "test", "quality", "helpers", "concrete_types_analysis.jl"))

const CORE_WORKLOADS = (
    :total_degree_serial,
    :multi_homogeneous,
    :overdetermined_total_degree,
    :singular_endgame,
    :parameter_continuation,
    :reusable_solver,
    :typed_solve_options,
    :typed_core_verbs,
    :result_iterator,
    :tracker_track,
    :newton_refine,
    :composition_and_fix_parameters,
)

test_concrete_types((HomotopyContinuationCore,), Workloads.run, CORE_WORKLOADS)
