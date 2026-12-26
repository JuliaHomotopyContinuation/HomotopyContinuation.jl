using HomotopyContinuation: HomotopyContinuation
using HomotopyContinuationCore: HomotopyContinuationCore

include(joinpath(@__DIR__, "helpers", "aqua_helpers.jl"))

# The umbrella package intentionally provides the 1-argument default-start-system
# methods that integrate HomotopyContinuationCore and PolyhedralHomotopy.
run_aqua_suite(
    HomotopyContinuation;
    piracies = (
        treat_as_own = [
            HomotopyContinuationCore.Solver,
            HomotopyContinuationCore.solve,
            HomotopyContinuationCore.paths_to_track,
            HomotopyContinuationCore.solver_startsolutions,
        ],
    ),
)
