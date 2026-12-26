using PolyhedralHomotopy: PolyhedralHomotopy

include(joinpath(@__DIR__, "..", "..", "..", "..", "test", "quality", "helpers", "aqua_helpers.jl"))

# PolyhedralHomotopy intentionally extends `MixedSubdivisions.mixed_volume` for
# `System`, `InterpretedSystem`, and `SquaredSystem` while keeping `MixedSubdivisions`
# isolated inside this package.
run_aqua_suite(
    PolyhedralHomotopy;
    piracies = (treat_as_own = [PolyhedralHomotopy.mixed_volume],),
)
