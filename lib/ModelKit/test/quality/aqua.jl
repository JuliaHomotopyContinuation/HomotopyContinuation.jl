using ModelKit: ModelKit

include(joinpath(@__DIR__, "..", "..", "..", "..", "test", "quality", "helpers", "aqua_helpers.jl"))

# `variables(:x, 1:3)` intentionally extends `MultivariatePolynomials.variables`
# as part of the public symbolic variable-creation API.
run_aqua_suite(ModelKit; piracies = (treat_as_own = [ModelKit.MP.variables],))
