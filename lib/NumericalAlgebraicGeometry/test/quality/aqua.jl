using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry

include(joinpath(@__DIR__, "..", "..", "..", "..", "test", "quality", "helpers", "aqua_helpers.jl"))

run_aqua_suite(NumericalAlgebraicGeometry)
