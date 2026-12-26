using Test
using CheckConcreteStructs: all_concrete
using NumericalAlgebraicGeometry

const ROOT = dirname(dirname(dirname(dirname(@__DIR__))))
include(joinpath(ROOT, "workloads", "workloads.jl"))
include(joinpath(ROOT, "test", "quality", "helpers", "concrete_types_analysis.jl"))

test_concrete_types(
    (NumericalAlgebraicGeometry,),
    Workloads.run,
    (:witness_set, :numerical_irreducible_decomposition),
)
