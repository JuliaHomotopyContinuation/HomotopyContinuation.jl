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
Linear subspaces `{A x = b}` of codimension `c` in `ℂⁿ` with parameters `[vec(A); b]`.
Here, `L0` is the linear subspace from which the loops start, if it is known.
"""
struct _LinearSlices <: _SliceFamily
    n::Int
    c::Int
    L0::Union{Nothing, LinearSubspace}
end

# The square or overdetermined system [F; slice rows] with the slice parameters.
slice_system(fam::_LinearSlices, F_orig, rng) = HCCore.build_slice_system(F_orig, fam.c, rng)

# A square slice system for certified path tracking. It contains some of the equations F, or
# combinations of them, the same for all slices. Call them G. A component X of V(F) is also a component of V(G).
# A certified path consists of regular points of V(G). Each of them lies on one component
# only, so a path that starts on X stays on X.
_certifiable_slice_system(::_SliceFamily, F_orig, F_slice, points) = F_slice
function _certifiable_slice_system(fam::_LinearSlices, F_orig, F_slice, points)
    size(F_slice, 1) == fam.n && return F_slice
    F = F_orig isa ModelKit.System ? F_orig : F_orig.system
    k = fam.n - fam.c
    rows = _regular_rows(F, k, points)
    G = isnothing(rows) ? _integer_combinations(F, k) : F.expressions[rows]
    return HCCore.build_slice_system(ModelKit.System(G, ModelKit.variables(F)), fam.c)
end

# `k` equations of `F` whose gradients are independent at all `points`, or `nothing`.
# Equations of low degree are preferred.
function _regular_rows(F::ModelKit.System, k::Int, points)
    m, n = size(F)
    E, u = HCCore.evaluator(F), zeros(ComplexF64, m)
    J = map(points) do x
        U = zeros(ComplexF64, m, n)
        ModelKit.evaluate_and_jacobian!(u, U, E, x)
        for i in 1:m
            s = LinearAlgebra.norm(view(U, i, :))
            s > 0 && (U[i, :] ./= s)
        end
        U
    end
    independent(rows) = all(U -> LA.svdvals(U[rows, :])[end] > 1.0e-4, J)
    rows = Int[]
    for i in sortperm(ModelKit.degrees(F))
        independent([rows; i]) && push!(rows, i)
        length(rows) == k && return rows
    end
    return nothing
end

# Combinations with small integers keep the coefficients exact and short.
function _integer_combinations(F::ModelKit.System, k::Int)
    m, rng = size(F, 1), Random.Xoshiro(0)
    order = sortperm(ModelKit.degrees(F); rev = true)
    return [
        F.expressions[order[i]] + sum(
            rand(rng, (-3, -2, -1, 1, 2, 3)) * F.expressions[order[j]]
                for j in (k + 1):m
        ) for i in 1:k
    ]
end

# The slice parameters that a trace translation moves.
_slice_trace_indices(fam::_LinearSlices) = (fam.c * fam.n + 1):(fam.c * (fam.n + 1))

# Parameters of a random slice of the family. `scale` is the size of the offsets.
_slice_sample(fam::_LinearSlices, scale, rng) =
    HCCore.subspace_to_params(HCCore.sample_scaled_subspace(fam.n, fam.c, scale, rng))

# The coordinates whose sum the trace test checks.
_slice_trace_point(::_LinearSlices, x) = x

# Extra checkpoint key. `nothing` keeps the keys of witness sets unchanged.
_slice_key(::_LinearSlices) = nothing

# Homotopy template for loop tracking, or `nothing` for square slice systems.
function _slice_loop_template(fam::_LinearSlices, F_orig, F_slice, p0, rng)
    size(F_slice, 1) == fam.n && return nothing
    L0 = something(fam.L0, HCCore.params_to_subspace(p0, fam.c, fam.n))
    return linear_subspace_homotopy(F_orig, L0, L0; complex_twist = :auto, rng)
end

# Whether a single point already lies on a linear component (then its trace is exact).
_slice_is_linear(fam::_LinearSlices, F_orig, F_slice, p0, x, seed) =
    _is_linear_component(F_orig, F_slice, p0, x, fam.c; seed)
