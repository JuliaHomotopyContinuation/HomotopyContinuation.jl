##########################################################################
## Families of slices for the monodromy decomposition
##
## The decomposition moves a finite sample of points on a variety through a family of
## slices. The family fixes four things: the parameterized slice system, how loop and
## tilt parameters are drawn, which slice parameters a trace translation moves, and in
## which coordinates the trace is summed. Everything else (loops, merges, path-jump
## checks, trace tests and splits) is the same for every family.
##
## `_LinearSlices` gives witness sets. The pseudo-witness family is defined in
## `geometry/pseudo_operations.jl`.
##########################################################################

abstract type _SliceFamily end

"""
Affine slices `{A x = b}` of codimension `c` in `ℂⁿ` with parameters `[vec(A); b]`.
`L0` is the base slice, if known.
"""
struct _LinearSlices <: _SliceFamily
    n::Int
    c::Int
    L0::Union{Nothing,LinearSubspace}
end

# The square or overdetermined system [F; slice rows] with the slice parameters.
_slice_system(fam::_LinearSlices, F_orig, rng) = _build_slice_system(F_orig, fam.c, rng)

# The slice parameters that a trace translation moves.
_slice_trace_indices(fam::_LinearSlices) = (fam.c * fam.n + 1):(fam.c * (fam.n + 1))

# Parameters of a random slice of the family. `scale` is the size of the offsets.
_slice_sample(fam::_LinearSlices, scale, rng) =
    _subspace_to_params(_sample_scaled_subspace(fam.n, fam.c, scale, rng))

# The coordinates whose sum the trace test checks.
_slice_trace_point(::_LinearSlices, x) = x

# Extra checkpoint key. `nothing` keeps the keys of witness sets unchanged.
_slice_key(::_LinearSlices) = nothing

# Homotopy template for loop tracking, or `nothing` for square slice systems.
function _slice_loop_template(fam::_LinearSlices, F_orig, F_slice, p0, rng)
    size(F_slice, 1) == fam.n && return nothing
    L0 = something(fam.L0, _params_to_subspace(p0, fam.c, fam.n))
    linear_subspace_homotopy(F_orig, L0, L0; complex_twist = :auto, rng)
end

# Whether a single point already lies on a linear component (then its trace is exact).
_slice_is_linear(fam::_LinearSlices, F_orig, F_slice, p0, x, seed) =
    _is_linear_component(F_orig, F_slice, p0, x, fam.c; seed)
