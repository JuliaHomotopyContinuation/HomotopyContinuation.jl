using HomotopyContinuation: HomotopyContinuation
using HomotopyContinuationCore: HomotopyContinuationCore
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry

include(joinpath(@__DIR__, "helpers", "aqua_helpers.jl"))

# The umbrella package intentionally provides the 1-argument default-start-system
# methods that integrate HomotopyContinuationCore, PolyhedralHomotopy, and
# NumericalAlgebraicGeometry.
run_aqua_suite(
    HomotopyContinuation;
    piracies = (
        treat_as_own = [
            HomotopyContinuationCore.Solver,
            HomotopyContinuationCore._resolve_start_alg,
            HomotopyContinuationCore.solve,
            HomotopyContinuationCore.paths_to_track,
            HomotopyContinuationCore.solver_startsolutions,
            NumericalAlgebraicGeometry.witness_superset,
            NumericalAlgebraicGeometry.witness_set,
            NumericalAlgebraicGeometry.numerical_irreducible_decomposition,
        ],
    ),
)
