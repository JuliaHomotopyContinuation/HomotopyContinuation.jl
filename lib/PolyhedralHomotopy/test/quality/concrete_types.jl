using Test
using CheckConcreteStructs: all_concrete
using PolyhedralHomotopy

const ROOT = dirname(dirname(dirname(dirname(@__DIR__))))
include(joinpath(ROOT, "workloads", "workloads.jl"))
include(joinpath(ROOT, "test", "quality", "helpers", "concrete_types_analysis.jl"))

test_concrete_types(
    (PolyhedralHomotopy,), Workloads.run, (:polyhedral_serial, :overdetermined_polyhedral)
)
