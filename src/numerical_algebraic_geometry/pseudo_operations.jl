##########################################################################
## Helpers for pseudo-witness sets and their decomposition by monodromy
##
## A pseudo-witness set of Y = closure(π(X)) lives on a product slice: the
## image slice M (codim d in ℂᵐ) is pulled back by π, and the fiber slice N
## (codim f in ℂⁿ) cuts the generic fiber. Every loop and translation below
## moves (M, N) inside this family, so the slice keeps the form π⁻¹(M) ∩ N.
##########################################################################

# Square n × n system [squared source; A_im π(x) - b_im; A_f x - b_f] with
# parameters [vec(A_im); b_im; vec(A_f); b_f].
function _product_slice_system(PW::PseudoWitnessSet, rng::Random.AbstractRNG)
    vars = variables(PW.support)
    n = length(vars)
    d, f = PW.image_dim, PW.fiber_dim
    codim_X = n - PW.source_dim
    eq_src = if codim_X == 0
        Expression[]
    elseif length(expressions(PW.support)) == codim_X
        expressions(PW.support)
    else
        _square_rows(PW.support, codim_X, rng)
    end
    eq_im, im_params = _param_pullback_slice_rows(PW.map, d, vars)
    a_f = [_aux(Symbol(:_pw_fa_, i, :_, j), vars) for j in 1:n for i in 1:f]
    b_f = [_aux(Symbol(:_pw_fb_, i), vars) for i in 1:f]
    eq_fib = Expression[sum(a_f[(j - 1) * f + i] * vars[j] for j in 1:n) - b_f[i] for i in 1:f]
    return InterpretedSystem(System([eq_src; eq_im; eq_fib], vars, [im_params; a_f; b_f]))
end

_product_params(M::LinearSubspace, N::LinearSubspace) =
    [HCCore.subspace_to_params(M); codim(N) == 0 ? ComplexF64[] : HCCore.subspace_to_params(N)]

# Copy a pseudo-witness set and replace some fields.
function _pw_with(
        PW::PseudoWitnessSet; image_slice = PW.image_slice, fiber_slice = PW.fiber_slice,
        images = PW.images, lifts = PW.lifts, fiber_degree = PW.fiber_degree,
        certification = PW.certification, image_boxes = PW.image_boxes, coverage = PW.coverage,
        trace_status = PW.trace_status, trace_error = PW.trace_error, square = PW.square,
        reports = PW.reports
    )
    return PseudoWitnessSet(
        PW.system, PW.support, PW.map, PW.source_dim, PW.image_dim, PW.fiber_dim,
        image_slice, fiber_slice, images, lifts, PW.lift_mode, fiber_degree, certification,
        image_boxes, coverage, trace_status, trace_error, square, reports
    )
end

"""
    move_slice(PW::PseudoWitnessSet, M::LinearSubspace, N = fiber_slice(PW); seed = 0, threading = true)

Compute a new pseudo-witness set by moving the linear subspace that intersects the image to `M`. It is also possible to move the linear
subspace that intersects the fibers to `N`. The preimages in the new pseudo-witness set lie on ``π^{-1}(M) ∩ N``.

All paths must end in non-singular points. Otherwise, an error is thrown.
"""
function move_slice(
        PW::PseudoWitnessSet, M::LinearSubspace, fiber_slice::LinearSubspace = PW.fiber_slice;
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-8
    )
    ambient_dim(M) == target_dim(PW) && codim(M) == PW.image_dim ||
        throw(DimensionMismatch("expected an image slice of codimension $(PW.image_dim) in ℂ^$(target_dim(PW))"))
    codim(fiber_slice) == PW.fiber_dim ||
        throw(DimensionMismatch("expected a fiber slice of codimension $(PW.fiber_dim)"))
    PW.image_dim == 0 && PW.fiber_dim == 0 && return PW
    F = _product_slice_system(PW, Random.Xoshiro(seed))
    p0 = _product_params(PW.image_slice, PW.fiber_slice)
    p1 = _product_params(M, fiber_slice)
    starts = _all_lifts_flat(PW)
    records = Monodromy.trace_translate(F, starts, p0, p1, workers, :default)
    ok = count(is_nonsingular, records)
    ok == length(starts) || throw(ArgumentError("incomplete slice move ($ok/$(length(starts)))"))
    pts = _Point[r.x for r in records]
    dd = Certification.refine_dd_batch(F, pts, ComplexDF64.(p1), workers)
    C = certify(F, pts, p1; workers)
    imgs, glifts, _, boxes, _, ambiguous, _ =
        _group_projected_points(PW.map, pts, dd, trues(length(pts)), certificates(C); tol, workers)
    length(imgs) == degree(PW) || throw(
        ArgumentError(
            "the moved lifts have $(length(imgs)) distinct images, expected $(degree(PW))"
        )
    )
    cnts = length.(glifts)
    fdeg = PW.lift_mode === :all_lifts && allequal(cnts) ? first(cnts) : PW.fiber_degree
    return _pw_with(
        PW; image_slice = M, fiber_slice, images = imgs, lifts = glifts, fiber_degree = fdeg,
        certification = C, image_boxes = boxes, square = nothing,
        coverage = ambiguous ? :partial : PW.coverage,
        reports = [PW.reports; (; stage = :move_slice, ambiguous_grouping = ambiguous)]
    )
end

function _random_slice(PW::PseudoWitnessSet, rng)
    M = rand_subspace(target_dim(PW); codim = PW.image_dim, rng)
    N = PW.fiber_dim == 0 ? PW.fiber_slice :
        rand_subspace(source_dim(PW.map); codim = PW.fiber_dim, rng)
    return (M, N)
end

"""
The family of linear subspaces `π⁻¹(M) ∩ N` for pseudo-witness sets. Here, `M` is a linear subspace of codimension `d`
in `ℂᵐ` that intersects the image of `π`, and `N` is a linear subspace of codimension `f` in `ℂⁿ` that intersects the fibers. The parameters
are `[vec(A_im); b_im; vec(A_f); b_f]`. For the trace test `b_im` is moved, and the trace is the sum of the points `π(x)`.
"""
struct _ProductSlices <: SliceFamily
    map::AbstractProjectionMap
    system::InterpretedSystem
    n::Int
    m::Int
    d::Int
    f::Int
end
_ProductSlices(PW::PseudoWitnessSet, rng) = _ProductSlices(
    PW.map, _product_slice_system(PW, rng),
    source_dim(PW.map), target_dim(PW), PW.image_dim, PW.fiber_dim
)

slice_system(fam::_ProductSlices, F_orig, rng) = fam.system
slice_trace_indices(fam::_ProductSlices) = (fam.d * fam.m + 1):(fam.d * (fam.m + 1))
function slice_sample(fam::_ProductSlices, scale, rng)
    p_im = HCCore.subspace_to_params(HCCore.sample_scaled_subspace(fam.m, fam.d, scale, rng))
    fam.f == 0 && return p_im
    return [p_im; HCCore.subspace_to_params(HCCore.sample_scaled_subspace(fam.n, fam.f, scale, rng))]
end
slice_trace_point(fam::_ProductSlices, x) = fam.map(x)
slice_key(fam::_ProductSlices) = (
    :product_slices, fam.d, fam.f,
    Checkpoints.content_hash(HCCore.extract_modelkit_system(fam.system)),
)
slice_loop_template(::_ProductSlices, F_orig, F_slice, p0, rng) = nothing
# A single lift passes the trace test only on a linear image component. Accept it only
# after the early loops, as for curved witness sets.
slice_is_linear(::_ProductSlices, F_orig, F_slice, p0, x, seed) = false

# The points of a pseudo-witness set as seen by monodromy: a list of lifts on the product
# slice. New lifts are appended, so the labels of a partition stay valid.
struct _LiftSet
    PW::PseudoWitnessSet
    points::Vector{_Point}
    coverage::Symbol
end
ModelKit.degree(X::_LiftSet) = length(X.points)
dim(X::_LiftSet) = X.PW.image_dim
_equations(X::_LiftSet) = X.PW.support

function _slice_data(X::_LiftSet, rng)
    family = _ProductSlices(X.PW, rng)
    return (; family, F = family.system, p0 = _product_params(X.PW.image_slice, X.PW.fiber_slice), X.points)
end
# One lift per image point suffices for the image.
_slice_data(PW::PseudoWitnessSet, rng) =
    _slice_data(_LiftSet(PW, _representative_lifts(PW), PW.coverage), rng)

Base.@nospecializeinfer function _run_partition(
        X::_LiftSet, @nospecialize(discoveries),
        conjugation::Bool, trace_tol::Float64, limit::Int, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, seed::UInt64, certified_tracking::Bool, combinatorial::Bool
    )
    certified_tracking && throw(
        ArgumentError(
            "certified tracking is not available for pseudo-witness sets"
        )
    )
    S = _slice_data(X, Random.Xoshiro(seed))
    family_decompose_impl!(
        S.family, HCCore.evaluator(X.PW.support), copy.(X.points), S.p0,
        nothing, discoveries, conjugation, trace_tol, limit, workers, checkpoints,
        checkpoint_revision, seed, :auto, :certified, combinatorial
    )
end

function _retry_partition_impl(
        X::_LiftSet, first, seed::UInt64, certified_tracking::Bool,
        max_loops_no_progress::Int, workers::Int, checkpoints, checkpoint_revision::Int,
        trace_tol::Float64
    )
    return _retry_partition_with(
        first, degree(X), max_loops_no_progress,
        xor(seed, 0x7d826a2745d19b31)
    ) do s, limit
        _run_partition(
            X, nothing, false, trace_tol, limit, workers, checkpoints,
            checkpoint_revision, s, certified_tracking, true
        )
    end
end

# Random product slices for `monodromy_solve`.
struct _FamilySampler{F <: SliceFamily}
    family::F
    scale::Float64
end
call_param_sampler(
    s::_FamilySampler, rng::Random.AbstractRNG, ::AbstractVector;
    scale_mult::Float64 = 1.0, wide::Bool = false
) = slice_sample(s.family, s.scale * scale_mult, rng)

# Add the points that are new, regular lifts of X on this slice.
function _extend_lifts(X::_LiftSet, S, points; workers)
    PW = X.PW
    full = _build_upstairs_sliced_system(PW.support, PW.map, PW.image_slice, PW.fiber_slice)
    cands = _Point[x for x in points if _on_system(full, x) && _off_map_poles(PW.map, x; tol = 1.0e-10)]
    isempty(cands) && return X
    combined = [X.points; cands]
    keep = _new_certified_points(_ -> true, certify(S.F, combined, S.p0; workers), degree(X))
    return isnothing(keep) ? X : _LiftSet(PW, combined[keep], X.coverage)
end

function _search_witnesses_impl(
        X::_LiftSet, defect::Float64, workers::Int,
        max_loops_no_progress::Int, equations::System, discoveries, seed::UInt64,
        trace_tol::Float64, checkpoints, checkpoint_revision::Int
    )
    Progress.emit(:retry; action = :recover_witnesses, limit = max_loops_no_progress)
    S = _slice_data(X, Random.Xoshiro(seed))
    extended = isnothing(discoveries) || isempty(discoveries) ? X :
        _extend_lifts(X, S, [X.points; discoveries]; workers)
    scale = max(1.0, LinearAlgebra.norm(view(S.p0, slice_trace_indices(S.family))))
    M = monodromy_solve(
        S.F, extended.points, S.p0; workers, max_loops_no_progress,
        parameter_sampler = _FamilySampler(S.family, scale), progress = false, seed, checkpoints,
        checkpoint_revision
    )
    V = _extend_lifts(extended, S, solutions(M); workers)
    return (degree(V) == degree(X) ? nothing : V), (;
            initial = degree(X), seeded = degree(extended),
            found = degree(V), status = M.status, trace_error = defect,
            paths = M.statistics.tracked_paths, cycles = M.statistics.completed_cycles,
        )
end

# Restrict a certification to the given lifts by matching certified solutions.
function _subset_certification(C, lifts::Vector{_Point})
    isnothing(C) && return nothing
    certs = certificates(C)
    out = SolutionCertificate[]
    for x in lifts
        k = findfirst(
            c -> LinearAlgebra.norm(c.solution - x, Inf) <=
                1.0e-6 * max(1.0, LinearAlgebra.norm(x, Inf)), certs
        )
        isnothing(k) && return nothing
        push!(out, reindex_certificate(certs[k], length(out) + 1))
    end
    return CertificationResult(out, collect(eachindex(out)), Tuple{Int, Int}[])
end

function _pw_component(PW::PseudoWitnessSet, group::Vector{Int}, images, lifts, status, err, report)
    sub_lifts = [copy.(lifts[k]) for k in group]
    flat = reduce(vcat, sub_lifts; init = _Point[])
    boxes = isnothing(PW.image_boxes) || maximum(group) > length(PW.image_boxes) ? nothing :
        PW.image_boxes[group]
    sq = isnothing(PW.square) ? nothing : (
            C = _subset_certification(PW.square.certification, flat);
            isnothing(C) ? nothing : (; system = PW.square.system, certification = C)
        )
    return _pw_with(
        PW; images = [copy(images[k]) for k in group], lifts = sub_lifts,
        certification = _subset_certification(PW.certification, flat), image_boxes = boxes,
        square = sq, trace_status = status, trace_error = err,
        coverage = PW.image_dim == 0 || PW.coverage === :partial ? PW.coverage : :numerical,
        reports = [PW.reports; report]
    )
end

"""
    decompose(PW::PseudoWitnessSet; options...)

This function decomposes the closure of the image ``π(X)`` described by the pseudo-witness set `PW` into irreducible components.
Returns a vector with one pseudo-witness set for each component. Their trace status is `:heuristic_complete`, `:trace_union` or `:inconclusive`, or
`:not_applicable` if the image consists of points or is the whole space.

As in [`decompose`](@ref) for witness sets, the decomposition is computed by monodromy. In each loop both linear subspaces of `PW` are moved,
and the trace is computed for the points in the image. Preimages of the same point belong to the same component.

### Options

* `trace_tol = 1e-8`: the tolerance for the trace test. It is smaller than for witness sets, because the trace of two points near a common asymptote is almost linear, when the linear subspace is far away from the origin.
* `max_loops_no_progress`: the maximal number of monodromy loops without progress.
* `recover = true`: if `true`, points that are missing in `PW` are added, when they are found by monodromy.
* `retry = true`: if `true`, the decomposition is repeated with new loops, when the trace test fails. For `false` the default of `recover` is also `false`.
* `conjugation = true`: if `true`, complex conjugation is used in the decomposition of real systems.
* `threading = true`: Enable multi-threading for the computation.
* `seed = 0`: choose the random seed.
"""
function decompose(
        PW::PseudoWitnessSet; seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        trace_tol::Real = 1.0e-8, max_loops_no_progress::Union{Nothing, Int} = nothing,
        conjugation::Bool = true, retry::Bool = true, recover::Bool = retry,
        @nospecialize(checkpoints = nothing),
        checkpoint_revision::Int = 1, certified_tracking::Bool = false, tol::Real = 1.0e-6
    )
    certified_tracking && throw(
        ArgumentError(
            "certified tracking is not available for pseudo-witness sets"
        )
    )
    D0, d = degree(PW), PW.image_dim
    D0 == 0 && return PseudoWitnessSet[]
    s = UInt64(seed)
    if d == 0 || d == target_dim(PW)
        # Points, or the whole target space, are irreducible already.
        groups = d == 0 ? [[k] for k in 1:D0] : [collect(1:D0)]
        report = (; stage = :pseudo_decompose, loops = 0, tracked_paths = 0)
        return [
            _pw_component(PW, g, PW.images, PW.lifts, :not_applicable, 0.0, report)
                for g in groups
        ]
    end
    # With one lift per image point the lifts can be incomplete even if the image is complete.
    coverage = PW.lift_mode === :all_lifts ? PW.coverage : :numerical
    X, info = with_single_blas_thread() do
        _partition_witness(
            _LiftSet(PW, _all_lifts_flat(PW), coverage), s, workers, checkpoints,
            checkpoint_revision, retry, recover, certified_tracking, Float64(trace_tol),
            something(max_loops_no_progress, -1), conjugation
        )
    end
    points = X.points

    # Group the lifts by image point. Keep the image points of PW first.
    images = copy.(PW.images)
    bucket = _projected_bucket(target_dim(PW))
    foreach(y -> _bucket_push!(bucket, y), images)
    image_of = map(points) do x
        y = PW.map(x)
        k = _bucket_find(bucket, y, tol)
        k == 0 || return k
        push!(images, y)
        _bucket_push!(bucket, y)
    end
    lifts = [_Point[] for _ in images]
    foreach(((x, k),) -> push!(lifts[k], x), zip(points, image_of))
    # Orbits of lifts are source components. Join those with a common image point.
    statuses = _partition_statuses(info)
    parent = collect(eachindex(info.components))
    owner = zeros(Int, length(images))
    for (g, group) in enumerate(info.components), j in group
        k = image_of[j]
        if owner[k] == 0
            owner[k] = g
        else
            uf_union!(parent, owner[k], g)
        end
    end
    joined = Dict{Int, Vector{Int}}()
    foreach(g -> push!(get!(joined, uf_find(parent, g), Int[]), g), eachindex(parent))
    order = sort!(collect(values(joined)); by = gs -> minimum(image_of[first(info.components[g])] for g in gs))
    report = (;
        stage = :pseudo_decompose, loops = info.loops, tracked_paths = info.tracked_paths,
        added_lifts = length(points) - length(_all_lifts_flat(PW)), partition = info,
    )
    return map(order) do gs
        image_idx = sort!(unique(image_of[j] for g in gs for j in info.components[g]))
        st = statuses[gs]
        status = all(==(:heuristic_complete), st) ? :heuristic_complete :
            any(==(:inconclusive), st) ? :inconclusive : :trace_union
        err = maximum(g -> info.trace_errors[g], gs)
        _pw_component(PW, image_idx, images, lifts, status, err, report)
    end
end

"""
    decompose(PWs::AbstractVector{PseudoWitnessSet}; options...)

Decompose every pseudo-witness set in `PWs`. Returns a vector with all components in the same order.
"""
function decompose(pws::AbstractVector{PseudoWitnessSet}; kwargs...)
    out = PseudoWitnessSet[]
    for PW in pws
        append!(out, decompose(PW; kwargs...))
    end
    return out
end

##########################################################################
## Witness-set operations for pseudo-witness sets
##########################################################################

"""Get the linear subspace that intersects the image. This is the same as [`image_slice`](@ref)."""
linear_subspace(PW::PseudoWitnessSet) = PW.image_slice

"""
    is_irreducible(PW::PseudoWitnessSet)

Return `true`, if it was computed that the image described by `PW` is irreducible, and `:undecided` otherwise. The value is `true` for the
components from [`decompose`](@ref) with a successful trace test, and for complete pseudo-witness sets of degree 1.
If `PW` was not decomposed, a successful trace test only shows that `PW` is complete.
"""
function is_irreducible(PW::PseudoWitnessSet)
    decomposed = !isempty(PW.reports) && get(last(PW.reports), :stage, nothing) === :pseudo_decompose
    decomposed && PW.trace_status in (:heuristic_complete, :trace_union) && return true
    degree(PW) == 1 && PW.trace_status in (:heuristic_complete, :not_applicable) && return true
    return :undecided
end

# The target variables of a coordinate projection, otherwise nothing.
function _target_variables(PW::PseudoWitnessSet)
    π = PW.map
    π isa LinearProjection && !isnothing(π.coordinate_indices) && !isempty(π.variables) || return nothing
    return π.variables[π.coordinate_indices]
end

# The map x ↦ A π(x). `map` is a matrix, coordinate indices or target variables.
function _compose_map(PW::PseudoWitnessSet, f)
    m = target_dim(PW)
    A = if f isa AbstractMatrix
        Matrix{ComplexF64}(f)
    elseif f isa AbstractVector{<:Integer}
        Matrix{ComplexF64}(LinearAlgebra.I(m)[f, :])
    elseif f isa AbstractVector{Variable}
        tv = _target_variables(PW)
        isnothing(tv) && throw(
            ArgumentError(
                "target variables are only known for coordinate projections; pass a matrix or indices"
            )
        )
        idx = Int[]
        for v in f
            j = findfirst(==(v), tv)
            isnothing(j) && throw(ArgumentError("$v is not a target variable"))
            push!(idx, j)
        end
        Matrix{ComplexF64}(LinearAlgebra.I(m)[idx, :])
    else
        throw(ArgumentError("expected a matrix, coordinate indices or target variables"))
    end
    size(A, 2) == m || throw(DimensionMismatch("expected a matrix with $m columns"))
    π = PW.map
    vars = variables(PW.support)
    return if π isa LinearProjection
        LinearProjection(A * π.matrix; variables = isempty(π.variables) ? vars : π.variables)
    elseif π isa PolynomialMap
        g = _map_expressions(π, vars)
        PolynomialMap(System([sum(A[i, j] * g[j] for j in 1:m) for i in 1:size(A, 1)], vars))
    else
        p, q = expressions(π.numerators), expressions(π.denominators)
        RationalMap([sum(A[i, j] * p[j] / q[j] for j in 1:m) for i in 1:size(A, 1)], vars)
    end
end

"""
    pseudo_witness_set(PW::PseudoWitnessSet, map; options...)

Compute a pseudo-witness set for the image of ``π(X)`` under another linear map. Here, `map` is a matrix `A` or a vector of coordinate indices.
If `π` is a coordinate projection, `map` can also be a vector of variables. The new pseudo-witness set is computed for the
map ``x ↦ A π(x)``, starting from the preimages stored in `PW`.
"""
function pseudo_witness_set(PW::PseudoWitnessSet, map; kwargs...)
    return pseudo_witness_set(
        PW.system, _compose_map(PW, map); seed_points = _representative_lifts(PW),
        kwargs...
    )
end

"""
    project_witness(PW::PseudoWitnessSet, A::AbstractMatrix; options...)

Compute a pseudo-witness set for the image of ``π(X)`` under the linear map `A`. See [`pseudo_witness_set(::PseudoWitnessSet, map)`](@ref).
"""
project_witness(PW::PseudoWitnessSet, A::AbstractMatrix; kwargs...) = pseudo_witness_set(PW, A; kwargs...)

"""
    image_dimension(PW::PseudoWitnessSet, map; options...)

Compute the dimension of the image of ``π(X)`` under another linear map. The dimension is estimated at the preimages stored in `PW`.
"""
image_dimension(PW::PseudoWitnessSet, map; kwargs...) =
    image_dimension(
    PW.support, _compose_map(PW, map), _representative_lifts(PW);
    expected_source_dim = PW.source_dim, kwargs...
)

# The original equations of the source together with both slices.
function HCCore.sliced_system(PW::PseudoWitnessSet)
    F = PW.system
    vars = variables(F)
    return System(
        [
            ModelKit.inline_defs(F); _pullback_slice_rows(PW.map, PW.image_slice, vars);
            HCCore.slice_rows(PW.fiber_slice, vars)
        ], vars, F.parameters; variable_groups = F.variable_groups
    )
end

"""
    local_algebra(PW::PseudoWitnessSet, i = 1, j = 1; options...)

Compute the local algebra of ``X`` at the point `lifts(PW)[i][j]`, which is the `j`-th preimage of the `i`-th point in the image.
For this, the original equations of ``X`` are intersected with both linear subspaces of `PW`. The `options` are the same as for [`local_algebra`](@ref).

Note that this gives the multiplicity of ``X`` and not of the image. The multiplicity of the image can be smaller, because it is possible that ``X`` only has
multiplicities in the direction of the fibers.

### Example
The equations define a curve of multiplicity two, but its image is the parabola `y = x^2` with multiplicity one.
```julia
@var x y u
PW = pseudo_witness_set(System([y - x^2, u^2], [x, y, u]), [x, y])
local_algebra(PW).multiplicity # 2
```
"""
local_algebra(PW::PseudoWitnessSet, i::Int = 1, j::Int = 1; kwargs...) =
    local_algebra(HCCore.sliced_system(PW), PW.lifts[i][j]; kwargs...)

"""
    intersect_hypersurface(PW::PseudoWitnessSet, h; variables, options...)

Intersect the image described by `PW` with the hypersurface `h = 0`. Here, `variables` are the coordinates of the target space, in which `h` is given. For
coordinate projections the default is the vector of projected variables.
Returns the components as a vector of pseudo-witness sets. See also [`slice_pseudo_witness`](@ref).
"""
function intersect_hypersurface(
        PW::PseudoWitnessSet, h; variables = _target_variables(PW),
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-7, kwargs...
    )
    isnothing(variables) && throw(ArgumentError("pass the target coordinates as `variables`"))
    return slice_pseudo_witness(PW, h, variables; seed, workers, tol, kwargs...).components
end

"""
    intersect_witness_sets(X::PseudoWitnessSet, Y::PseudoWitnessSet; options...)

Intersect two images in the same target space. For this, the equations of the fiber product are solved. Returns the components as a vector of
pseudo-witness sets. See also [`intersect_pseudo_witness_sets`](@ref).
"""
intersect_witness_sets(X::PseudoWitnessSet, Y::PseudoWitnessSet; kwargs...) =
    intersect_pseudo_witness_sets(X, Y; method = :product_nid, kwargs...).components

Base.intersect(X::PseudoWitnessSet, Y::PseudoWitnessSet; kwargs...) = intersect_witness_sets(X, Y; kwargs...)
Base.intersect(PW::PseudoWitnessSet, h::Symbolic; kwargs...) = intersect_hypersurface(PW, h; kwargs...)
Base.intersect(h::Symbolic, PW::PseudoWitnessSet; kwargs...) = intersect(PW, h; kwargs...)

"""
    diagonal_intersection(X::PseudoWitnessSet, Y::PseudoWitnessSet; options...)

Intersect two images by intersecting their product with the diagonal. This assumes that the intersection is proper.
Returns the components as a vector of pseudo-witness sets.
"""
diagonal_intersection(X::PseudoWitnessSet, Y::PseudoWitnessSet; kwargs...) =
    intersect_pseudo_witness_sets(X, Y; method = :diagonal, kwargs...).components
