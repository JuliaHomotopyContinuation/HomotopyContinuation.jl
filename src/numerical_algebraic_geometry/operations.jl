export project_witness, projection_fiber, projective_witness_sets, projective_nid,
    intersect_witness_sets, ed_critical_points, singular_locus, local_algebra, tangent_space

"""
    tangent_space(F, x; rtol = 1e-10)
    tangent_space(W::WitnessSet, x; rtol = 1e-10)

Returns a basis of the kernel of the Jacobian matrix of `F` at the zero `x`. If `x` is a singular point, the dimension of the kernel can be larger than
the local dimension of the variety. `rtol` is the relative tolerance for the rank of the Jacobian matrix.

For a witness set `W` the point `x` must lie on the variety described by `W`. In this case, factors of the equations that do not vanish on the
variety are left out. Note that the kernel can still be larger than the tangent space, if `x` lies on two components. If `W` describes a variety
in projective space, this returns the tangent space on the affine chart, which has the projective dimension.
"""
function tangent_space(F, point::AbstractVector; rtol::Real = 1.0e-10)
    sys = _geometry_system(F)
    length(point) == nvariables(sys) || throw(DimensionMismatch("invalid point dimension"))
    _on_system(sys, point) || throw(ArgumentError("point is off the equations"))
    isempty(expressions(sys)) && return Matrix{ComplexF64}(LinearAlgebra.I, nvariables(sys), nvariables(sys))
    return LA.nullspace(_geometry_jacobian(sys, Vector{ComplexF64}(point)); rtol)
end
function tangent_space(W::WitnessSet, x::AbstractVector; rtol::Real = 1.0e-10)
    x in W || throw(ArgumentError("the point is not on the variety of the witness set"))
    F = reduced_support(_component_system(W))
    return tangent_space(F == W.support ? W.support : F, HCCore.on_chart(W, x); rtol)
end

"""
    project_witness(W::WitnessSet, A::AbstractMatrix; options...)

Compute witness points for the image of the variety described by `W` under the linear map `A`. Returns a [`ProjectedWitness`](@ref).

The dimension of the image is estimated at smooth points. The image is intersected with a linear subspace, and
further linear equations are used to intersect the general fiber. For every point in the image the preimages in this intersection are stored.
Note that the image is not necessarily closed.
"""
function project_witness(
        W::WitnessSet, A::AbstractMatrix; seed::Integer = 0, tol::Real = 1.0e-8,
        threading::Bool = true, workers::Int = default_workers(threading),
        checkpoints = nothing, checkpoint_revision::Int = 1
    )
    _require_affine(W, "project_witness")
    m, n = size(A)
    m > 0 && n == ambient_dim(W) || throw(DimensionMismatch("invalid projection matrix"))
    isempty(W.points) && throw(ArgumentError("projection requires witnesses"))
    M = Matrix{ComplexF64}(A)
    PW = pseudo_witness_set(
        W, LinearProjection(M; variables = variables(W.support));
        method = :specialization, seed, tol, workers, do_trace = false, retry = false,
        checkpoints, checkpoint_revision
    )
    r = image_dim(PW)
    f = fiber_dim(PW)
    B = PW.image_slice.A
    b_im = PW.image_slice.b
    C = PW.fiber_slice.A
    b_fib = PW.fiber_slice.b
    A_comb = vcat(
        r == 0 ? zeros(ComplexF64, 0, n) : B * M,
        f == 0 ? zeros(ComplexF64, 0, n) : C
    )
    b_comb = vcat(
        r == 0 ? ComplexF64[] : b_im,
        f == 0 ? ComplexF64[] : b_fib
    )
    L = LinearSubspace(A_comb, b_comb)
    flat_lifts = _Point[]
    groups = Vector{Int}[]
    for g in PW.lifts
        idxs = Int[]
        for pt in g
            push!(flat_lifts, pt)
            push!(idxs, length(flat_lifts))
        end
        push!(groups, idxs)
    end
    all_reg = length(flat_lifts) == degree(W)
    return ProjectedWitness(
        (;
            dimension = r, fiber_dimension = f, projection = M,
            image_slice = (B, b_im), source_slice = L, images = PW.images, lifts = flat_lifts,
            groups, all_paths_regular = all_reg,
        )
    )
end

"""
    projection_fiber(F, A::AbstractMatrix, y::AbstractVector; options...)

Compute the numerical irreducible decomposition of the fiber ``\\{x : F(x) = 0, Ax = y\\}``. The `options` are the same as for [`nid`](@ref).
Note that `y` can be contained in the closure of the image, even if the fiber is empty.
"""
function projection_fiber(F, A::AbstractMatrix, y::AbstractVector; kwargs...)
    sys = _geometry_system(F)
    size(A) == (length(y), nvariables(sys)) || throw(DimensionMismatch("invalid projection"))
    x = variables(sys)
    cuts = Expression[sum(A[i, j] * x[j] for j in eachindex(x)) - y[i] for i in eachindex(y)]
    return nid(System([ModelKit.inline_defs(sys); cuts], x); projective = false, kwargs...)
end

"""
    intersect_witness_sets(W::WitnessSet, V::WitnessSet; options...)

Intersect the varieties described by `W` and `V`. Returns the irreducible components of the intersection as a vector of witness sets.
Use `W ∩ V` to get one witness set for all components of the same dimension.

For this, the equations of `W` and `V` are solved together, and for each component it is tested whether it is contained in both varieties. If a
[`membership`](@ref) test is inconclusive, the component is left out and a warning is printed.

Factors of the equations that do not vanish on the variety are left out. If there are no such factors, a part of the
intersection can be contained in a larger component of the combined equations. In this case, a warning is printed.

If `W` comes from an intersection that also has components of larger dimension, the points that `W` shares with them are also returned.
"""
intersect_witness_sets(X::WitnessSet, Y::WitnessSet; kwargs...) =
    _accepted_intersection(X, Y; kwargs...).components

function _accepted_intersection(X, Y; kwargs...)
    r = _intersect_witness_sets_report(X, Y; kwargs...)
    if !isempty(r.unresolved)
        k = length(r.unresolved)
        @warn string(
            Printing.count_string(k, "component"), " of the combined equations ",
            k == 1 ? "is" : "are", " left out: membership in the inputs was inconclusive",
            isempty(r.contradictions) ? "" : " (contradicting tests for $(length(r.contradictions)))",
            ". Pass `assume_complete = true` only with independent evidence of complete witness sets."
        )
    end
    _warn_hidden(r)
    return r
end
_warn_hidden(r) = isempty(r.hiding) || @warn string(
    "the intersection can be incomplete: ",
    Printing.count_string(length(r.hiding), "component"), " of the combined equations ",
    length(r.hiding) == 1 ? "is" : "are", " larger than the expected intersection and can contain ",
    "a part of it. Use equations that only one of the varieties satisfies"
)

"""
    intersect(W::WitnessSet, V::WitnessSet; options...)
    W ∩ V

This intersects the varieties described by the witness sets `W` and `V`. Returns a [`WitnessSet`](@ref), if all components of the
intersection have the same dimension. Otherwise, a vector of witness sets is returned. This vector is empty, if the intersection is empty.
See [`intersect_witness_sets`](@ref) for the irreducible components of the intersection.

If the intersection has components of different dimensions, the witness sets of smaller dimension have `residual == true`. When such a
witness set is intersected with a hypersurface, only points are returned that do not lie on a component of larger dimension.
Use `intersect(W, V; residual = false)` to get all points.

### Example

The following example intersects a curve with a sphere.

```julia-repl
julia> @var x y z
julia> H = witness_set(x^2 + y^2 + z^2 - 1)
julia> W = witness_set([x^2 + y^2 - 4; (x-1)^2 + (z-1)^2 - 1], codim = 2)
julia> degree(intersect(W, H))
8
```
"""
function Base.intersect(
        X::WitnessSet, Y::WitnessSet;
        residual::Bool = (X.residual && codim(Y) == 1) || (Y.residual && codim(X) == 1), kwargs...
    )
    if residual
        if Y.residual && codim(X) == 1
            X, Y = Y, X
        end
        X.residual && codim(Y) == 1 ||
            throw(ArgumentError("expected a residual witness set and a hypersurface"))
    end
    r = _accepted_intersection(X, Y; residual, kwargs...)
    return _group_intersection(r, residual)
end

function _group_intersection(r, residual)
    # All components retain the points and slice of their source. Select by exact
    # coordinates, so a nearby point rejected by membership cannot be included.
    accepted = Set((W.slice, x) for W in r.components for x in W.points)
    sets = WitnessSet[]
    for W in witness_supersets(r.decomposition)
        ids = findall(x -> (W.slice, x) in accepted, W.points)
        isempty(ids) && continue
        if length(ids) == degree(W)
            push!(sets, W)
        else
            square = isnothing(W.square) ? nothing : W.square.system
            push!(
                sets, _witness_subset(
                    W.system, W.support, W.slice, W.points,
                    _witness_certificates(W), ids, W.coverage; square, records = W.records
                )
            )
        end
    end
    # Only use the parent equations if all their components belonged to
    # the inputs. A rejected component must not suppress a later cut.
    all_sets = witness_supersets(r.decomposition)
    full = length(accepted) == sum(degree, all_sets; init = 0)
    return _intersection_result(sets, residual || full ? all_sets : WitnessSet[])
end

function _intersection_result(sets, all_sets = sets)
    top = maximum((dim(W) for W in all_sets if degree(W) > 0); init = -1)
    for (i, W) in pairs(sets)
        dim(W) < top && (sets[i] = _residual_witness(W))
    end
    return length(sets) == 1 ? only(sets) : sets
end

"""
    intersect(W::WitnessSet, h::Expression; options...)
    W ∩ h

This intersects the variety described by `W` with the hypersurface `h = 0`. Returns a [`WitnessSet`](@ref), if all components of the
intersection have the same dimension, and a vector of witness sets otherwise.

If `W.residual` is `true`, points on components of larger dimension of the previous intersection are left out. Use `intersect(W, h; residual = false)` to get
all points. See [`intersect_hypersurface`](@ref) for the `options`.
"""
function Base.intersect(W::WitnessSet, h::Symbolic; residual::Bool = W.residual, kwargs...)
    if residual
        W.residual || throw(ArgumentError("expected a residual witness set"))
        r = _accepted_intersection(W, h; residual = true, kwargs...)
        return _group_intersection(r, true)
    end
    D = intersect_hypersurface(W, h; kwargs...)
    sets = filter(V -> degree(V) > 0, witness_supersets(D))
    return _intersection_result(sets)
end
Base.intersect(h::Symbolic, W::WitnessSet; kwargs...) = intersect(W, h; kwargs...)

"""
    intersect_witness_sets(W::WitnessSet, h::Expression; options...)

Intersect the variety described by `W` with the hypersurface `h = 0`. Returns the irreducible components of the intersection as a vector of witness sets.
"""
function intersect_witness_sets(
        W::WitnessSet, h::Symbolic; progress = nothing, show_progress = nothing,
        seed::Integer = 0, kwargs...
    )
    progress = Progress.option(progress, show_progress, false)
    return Progress.with(progress, :intersection, W.system, seed, :intersect) do
        components(decompose(intersect_hypersurface(W, h; seed, kwargs...)))
    end
end

function _intersect_witness_sets_report(
        X::WitnessSet, Y::Union{WitnessSet, Symbolic}; seed::Integer = 0,
        checkpoints = nothing, workers = nothing, threading = nothing, assume_complete::Bool = false,
        progress = nothing, show_progress = nothing, residual = false, kwargs...
    )
    workers = worker_count(workers, threading, 1)
    vars = variables(X.system)
    rows = if Y isa WitnessSet
        vars == variables(Y.system) || throw(ArgumentError("different variable orders"))
        X.projective == Y.projective ||
            throw(ArgumentError("one of the varieties is affine and the other one is projective"))
        HCCore.equation_rows(_component_system(Y))
    else
        X.projective && !is_homogeneous(Y, vars) &&
            throw(ArgumentError("the variety is projective. Use a homogeneous equation"))
        Expression[Y]
    end
    # Dropping factors here can turn points on a larger component into
    # regular isolated solutions of the restricted equations.
    system_X = residual ? X.system : _component_system(X)
    F = System([HCCore.equation_rows(system_X); rows], vars)
    progress = Progress.option(progress, show_progress, false)
    return Progress.with(progress, :intersection, F, seed, :intersect) do
        _with_slice_blas(checkpoints) do
            _intersect_witness_sets(X, Y, F, seed, checkpoints, workers, assume_complete; residual, kwargs...)
        end
    end
end

function _intersect_witness_sets(
        X, Y, F, seed, checkpoints, workers, assume_complete;
        residual = false, kwargs...
    )
    D = nid(F; seed, checkpoints, workers, projective = X.projective, kwargs...)
    accepted, unresolved = WitnessSet[], WitnessSet[]
    contradictions = NamedTuple[]
    # Every component of the intersection has at least this dimension. A larger component of
    # the combined equations that is not in both varieties can contain a component of it.
    expected = max(dim(X) - (Y isa WitnessSet ? codim(Y) : 1), 0)
    hiding = WitnessSet[]
    npoints = sum(degree, components(D); init = 0)
    ntests = (Y isa WitnessSet ? 2 : 1) * npoints
    # Keep one workspace per input. Progress callbacks can change the input
    # points. Checkpoints must preserve the work of each individual test.
    reuse = npoints > 1 && isnothing(checkpoints) && isnothing(Progress.observer())
    batch_X = reuse ? _MembershipBatch(X) : nothing
    batch_Y = reuse && Y isa WitnessSet ? _MembershipBatch(Y) : nothing
    tested = 0
    function test(Z, x, batch)
        r = isnothing(batch) ? membership(Z, x; seed, workers, checkpoints, assume_complete) :
            _membership_status(Z, x, batch; seed, workers, assume_complete)
        tested += 1
        Progress.batch(:membership, tested, ntests)
        return r
    end
    for (idx, W) in enumerate(components(D))
        checks_X = [test(X, x, batch_X) for x in W.points]
        checks_Y = Y isa WitnessSet ? [test(Y, x, batch_Y) for x in W.points] : Symbol[]
        mixed_X = (:member in checks_X) && (:nonmember in checks_X)
        mixed_Y = (:member in checks_Y) && (:nonmember in checks_Y)
        if mixed_X || mixed_Y
            push!(
                contradictions, (;
                    component = idx, witness = W,
                    checks_X, checks_Y, mixed_X, mixed_Y,
                )
            )
            push!(unresolved, W)
        elseif all(==(:member), checks_X) && all(==(:member), checks_Y)
            push!(accepted, W)
        elseif !(:nonmember in checks_X) && !(:nonmember in checks_Y)
            push!(unresolved, W)
        elseif dim(W) > expected && !(residual && all(==(:member), checks_Y))
            push!(hiding, W)
        end
    end
    return (; components = accepted, unresolved, hiding, contradictions, decomposition = D)
end

function _projective_chart(F, groups, seed)
    return HCCore.homogeneous_chart(_geometry_system(F), groups, seed)
end

"""
    projective_nid(F; groups = nothing, seed = 0, options...)

Computes the numerical irreducible decomposition of a variety in a product of projective spaces. Returns a [`ProjectiveDecomposition`](@ref).
Here, `F` is a homogeneous or multihomogeneous polynomial system, and `groups` are the groups of variables. By default, all variables are in one group. The `options` are the same as for [`nid`](@ref).

The decomposition is computed on a random affine chart with one linear equation for each projective space. Components that are contained in
the hyperplanes at infinity of this chart are not found. Note that for a product of projective spaces the degree of a component is not a multidegree.
See [`projective_witness_sets`](@ref) for the multidegrees.
"""
function projective_nid(F; groups = nothing, seed::Integer = 0, kwargs...)
    chart = _projective_chart(F, groups, seed)
    patched = System([chart.rows; chart.patches], chart.vars)
    D = nid(patched; seed, fixed_rows = length(chart.patches), kwargs...)
    return ProjectiveDecomposition(
        (;
            system = F, groups = chart.blocks, patches = chart.patches,
            decomposition = D,
        )
    )
end

"""
    projective_witness_sets(F, dimensions; groups = nothing, seed = 0, options...)

Computes multidegrees of a variety in a product of projective spaces. Here, `F` is a multihomogeneous polynomial system, and
`groups` are the groups of variables. By default, all variables are in one group.

Each entry of `dimensions` is a tuple with the number of linear equations for each projective space and specifies one entry of the multidegree.
Returns a vector with one [`MultidegreeWitness`](@ref) for each entry of `dimensions`. The points are computed on a random affine chart.
"""
function projective_witness_sets(
        F, dimensions; groups = nothing, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        checkpoints = nothing, retry::Bool = true, kwargs...
    )
    (; vars, blocks, rows, patches, linear, rng) = _projective_chart(F, groups, seed)
    answers = NamedTuple[]
    for counts in dimensions
        c = counts isa Integer ? (counts,) : Tuple(counts)
        length(c) == length(blocks) && all(i -> 0 <= c[i] < length(blocks[i]), eachindex(c)) ||
            throw(ArgumentError("invalid projective slice type"))
        cuts = Expression[linear(blocks[i]) for i in eachindex(c) for _ in 1:c[i]]
        S = System([rows; patches; cuts], vars)
        D = witness_superset(
            S; seed = rand(rng, UInt64), workers, checkpoints, retry,
            dimensions = (0,), fixed_rows = length(patches) + length(cuts), kwargs...
        )
        points = reduce(vcat, (W.points for W in D.sets); init = _Point[])
        push!(answers, (; counts = c, patches, cuts, points, degree = length(points), reports = D.reports))
    end
    retry && _check_chart_membership!(answers, System([rows; patches], vars))
    return MultidegreeWitness[MultidegreeWitness(a) for a in answers]
end

# All slice types use the same patches. A positive-dimensional solution
# after the block cuts may belong to a component from a larger slice type.
# Run after all types so the input order does not determine the evidence.
function _check_chart_membership!(answers, support)
    for a in answers
        isempty(a.reports) && continue
        r = only(a.reports)
        r.stage === :slice && :singular in r.statuses && haskey(r, :decisions) || continue
        statuses = copy(r.statuses)
        decisions = copy(r.decisions)
        cut_system = System([expressions(support); a.cuts], variables(support))
        for c in r.result.clusters
            c.isolated === false && all(i -> statuses[i] === :singular, c.members) || continue
            _on_system(cut_system, c.point; tol = 1.0e-10) || continue
            j = findfirst(answers) do b
                sum(b.counts) > sum(a.counts) && _line_member((; support, b.points), c.point)
            end
            isnothing(j) && continue
            statuses[c.members] .= :higher_dimensional
            push!(decisions, (; indices = c.members, action = :line_membership, slice_type = j))
        end
        coverage = all(_resolved_path, statuses) ? :numerical : :partial
        a.reports[1] = merge(r, (; statuses, decisions, coverage))
    end
    return
end

function _index_subsets!(result, indices, first, n, k)
    if length(indices) == k
        push!(result, copy(indices))
        return
    end
    for i in first:(n - k + length(indices) + 1)
        push!(indices, i)
        _index_subsets!(result, indices, i + 1, n, k)
        pop!(indices)
    end
    return nothing
end
function _index_subsets(n, k)
    result = Vector{Int}[]
    _index_subsets!(result, Int[], 1, n, k)
    return result
end
const index_subsets = _index_subsets

"""
    singular_locus(F; expected_rank, max_minors = 10_000, options...)
    singular_locus(W::WitnessSet; expected_rank = codim(W), options...)

Computes the numerical irreducible decomposition of the set of points in ``F=0``, at which the rank of the Jacobian matrix is smaller than `expected_rank`.
For this, the minors of the Jacobian matrix are added to the equations. An error is thrown, if there are more than `max_minors` minors.
The other `options` are the same as for [`nid`](@ref).

If the equations have multiplicities, the rank drops of the original equations are computed. The rank alone does not decide
whether there is an embedded component. For this, see [`local_algebra`](@ref).

For a witness set `W` only the components on the variety described by `W` are returned. Note that the intersection of `W` with other components
of its equations also belongs to the result.
"""
function singular_locus(W::WitnessSet; expected_rank::Int = codim(W), workers::Int = 1, kwargs...)
    D = singular_locus(
        HCCore.original_system(_component_system(W)); expected_rank, workers,
        projective = W.projective, kwargs...
    )
    return _restrict_to(D, W; workers)
end
# Keep the components of `D` that lie on the variety of `W`.
function _restrict_to(D::NumericalIrreducibleDecomposition, W::WitnessSet; workers::Int)
    cache = _MembershipBatch(W)
    status = [_membership_statuses(W, V.points, cache; workers) for V in components(D)]
    keep = [all(==(:member), s) for s in status]
    any(s -> :inconclusive in s, status) &&
        @warn "the membership test is inconclusive for a component of the singular locus"
    return NumericalIrreducibleDecomposition(
        D.system, D.sets, components(D)[keep],
        [D.reports; (; stage = :restriction, status)], D.seed
    )
end
function singular_locus(F; expected_rank::Int, max_minors::Int = 10_000, kwargs...)
    sys = _geometry_system(F)
    m, n = size(sys)
    k = expected_rank
    1 <= k <= min(m, n) || throw(ArgumentError("invalid expected rank"))
    binomial(big(m), k) * binomial(big(n), k) <= max_minors ||
        throw(ArgumentError("too many Jacobian minors"))
    J = ModelKit.jacobian(sys)
    minors = Expression[LinearAlgebra.det(J[I, K]) for I in _index_subsets(m, k) for K in _index_subsets(n, k)]
    return nid(System([ModelKit.inline_defs(sys); minors], variables(sys)); kwargs...)
end

"""
    ed_critical_points(F, center; options...)
    ed_critical_points(W::WitnessSet, center; options...)

Computes the Euclidean distance (ED) critical points. These are the critical points of the squared distance to `center` on the variety defined by
``F=0``. Returns [`EDCriticalPoints`](@ref). The `options` are the same as for [`witness_superset`](@ref).

The critical points are computed with Lagrange multipliers. For this, the variety must be a smooth complete intersection, and only isolated
non-singular solutions are returned. Singular points of the variety can be computed with [`singular_locus`](@ref).

For a witness set `W` only the points on the variety described by `W` are returned. The equations of `W` must also define a complete intersection.
"""
function ed_critical_points(
        W::WitnessSet, center::AbstractVector;
        workers::Int = 1, kwargs...
    )
    _require_affine(W, "ed_critical_points")
    r = ed_critical_points(_component_system(W), center; workers, kwargs...)
    status = _membership_statuses(W, r.points; workers)
    :inconclusive in status && @warn "the membership test is inconclusive for a critical point"
    points = r.points[status .=== :member]
    # The real points are copies of a subset of r.points in the same order.
    real_points = filter(in(Set(points)), r.real_points)
    return EDCriticalPoints((; points, real_points, r.result, r.center))
end
function ed_critical_points(F, center::AbstractVector; kwargs...)
    sys = _geometry_system(F)
    m, n = size(sys)
    0 < m <= n || throw(ArgumentError("expected a complete intersection presentation"))
    length(center) == n || throw(DimensionMismatch("invalid center"))
    xs = variables(sys)
    λ = [_aux(Symbol(:multiplier_, i), xs) for i in 1:m]
    J = ModelKit.jacobian(sys)
    stationarity = [xs[i] - center[i] + sum(λ[j] * J[j, i] for j in 1:m) for i in 1:n]
    S = System([ModelKit.inline_defs(sys); stationarity], [xs; λ])
    D = witness_superset(S; projective = false, dimensions = (0,), kwargs...)
    pts, real_pts = _Point[], _Point[]
    for W in D.sets, (x, cert) in zip(W.points, certificates(W.certification))
        push!(pts, x[1:n])
        is_real(cert) && push!(real_pts, x[1:n])
    end
    return EDCriticalPoints(
        (;
            points = pts, real_points = real_pts, result = D,
            center = collect(center),
        )
    )
end

export real_points_per_component, diagonal_intersection, deflate_witness

"""
    real_points_per_component(F, center; options...)

Computes real points on the variety defined by ``F=0``. Here, `F` is a system with real coefficients. Returns [`RealPointsPerComponent`](@ref).

The points are the real [`ed_critical_points`](@ref) for `center` and the isolated real points of the [`singular_locus`](@ref). Note that this is only a sample.
It does not show that there are no real points, and it does not give the number of connected components.
"""
function real_points_per_component(
        F, center::AbstractVector{<:Real}; seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        checkpoints = nothing, checkpoint_revision::Int = 1
    )
    sys = _geometry_system(F)
    all(f -> all(isreal, last(exponents_coefficients(f, variables(sys)))), ModelKit.inline_defs(sys)) ||
        throw(ArgumentError("real samples require real coefficients"))
    opts = (; seed, workers, checkpoints, checkpoint_revision)
    critical = ed_critical_points(sys, center; opts...)
    singular = singular_locus(sys; projective = false, expected_rank = length(sys), certify_overdetermined = true, opts...)
    points = copy(critical.real_points)
    for W in components(singular, 0)
        for (x, c) in zip(W.points, certificates(W.certification))
            is_real(c) && push!(points, x)
        end
    end
    return RealPointsPerComponent((; points, critical, singular))
end

"""
    diagonal_intersection(W::WitnessSet, V::WitnessSet; seed = 0, options...)

Intersect the varieties described by `W` and `V` by intersecting their product with the diagonal. Returns a [`NumericalIrreducibleDecomposition`](@ref)
that is not decomposed.

This assumes that the intersection is proper, i.e., it has dimension `dim(W) + dim(V) - n`, where `n` is the number of variables. Use [`intersect_witness_sets`](@ref) to
also find components of larger dimension. Singular endpoints are only contained in the field `reports`.
"""
function diagonal_intersection(
        X::WitnessSet, Y::WitnessSet; seed::Integer = 0,
        checkpoints = nothing,
        threading::Bool = true, workers::Int = default_workers(threading), checkpoint_revision::Int = 1
    )
    foreach(W -> _require_affine(W, "diagonal_intersection"), (X, Y))
    vars = variables(X.support)
    vars == variables(Y.support) || throw(ArgumentError("different variable orders"))
    n = length(vars)
    d = dim(X) + dim(Y) - n
    d >= 0 || throw(ArgumentError("negative expected intersection dimension"))
    rng = Random.Xoshiro(seed)
    aux = [_aux(Symbol(:diagonal_, i), vars) for i in 1:n]
    rows = [expressions(X.support); subs(expressions(Y.support), vars => aux)]
    product = System(rows, [vars; aux])
    starts = _Point[[x; y] for x in X.points for y in Y.points]
    start = LinearSubspace(
        [X.slice.A zeros(dim(X), n); zeros(dim(Y), n) Y.slice.A],
        [X.slice.b; Y.slice.b]
    )
    L = rand_subspace(n; codim = d, rng)
    I = Matrix{ComplexF64}(LinearAlgebra.I, n, n)
    target = LinearSubspace([I -I; L.A zeros(d, n)], [zeros(n); L.b])
    inputs = isnothing(checkpoints) ? nothing :
        (Checkpoints.content_hash(product), starts, start.A, start.b, target.A, target.b, seed)
    R = Checkpoints.geometry_stage(
        checkpoints, :diagonal, inputs, r -> length(r.records) == length(starts);
        revision = checkpoint_revision
    ) do
        solve(
            product, starts; start_subspace = start, target_subspace = target, rng,
            workers, targets = :all, certify = :none, verify = :all
        )
    end
    candidates = _Point[
        r.x[1:n] for r in R.records if is_nonsingular(r) &&
            r.reverse ∉ (:mismatch, :failed) && isapprox(r.x[1:n], r.x[(n + 1):end]; atol = 1.0e-8, rtol = 1.0e-8)
    ]
    sys = System([ModelKit.inline_defs(X.system); ModelKit.inline_defs(Y.system)], vars)
    supp_xy = reduced_support(System([expressions(X.support); expressions(Y.support)], vars))
    rational = !ModelKit.is_polynomial(sys)
    reports = NamedTuple[(; stage = :diagonal, dimension = d, paths = length(starts), result = R)]
    W = _collect_cut!(
        reports, sys, supp_xy, L, candidates, length(candidates) != length(starts);
        workers, certify_overdetermined = rational
    )
    sets = isempty(W.points) ? WitnessSet[] : [W]
    D = NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, UInt64(seed))
    return rational ? _restrict_rational_domain(D, sys) : D
end

"""
    deflate_witness(F, L::LinearSubspace, points; max_depth = 3, options...)

Computes a witness set from witness `points` at which the Jacobian matrix does not have full rank. Returns a [`DeflatedWitness`](@ref).

In each step, minors of the Jacobian matrix are added to the equations until the points are non-singular solutions on the (affine)
linear subspace `L`. The system before the deflation is stored in `W.system`, where `W` is the new witness set.
The points must be general points of a component, and the Jacobian matrix must have the same rank at all points. At a special point the ranks can be different.

### Options

* `max_depth = 3`: the maximal number of deflation steps.
* `max_minors = 10_000`: the maximal number of minors in one step.
* `rtol = 1e-9`: the relative tolerance for the rank of the Jacobian matrix.
"""
function deflate_witness(
        F, L::LinearSubspace, points; max_depth::Int = 3,
        rtol::Real = 1.0e-9, max_minors::Int = 10_000,
        threading::Bool = true, workers::Int = default_workers(threading)
    )
    sys = _geometry_system(F)
    vars = variables(sys)
    current = System(ModelKit.inline_defs(sys), vars)
    isempty(points) && throw(ArgumentError("expected at least one witness"))
    sequence = Int[]
    for depth in 0:max_depth
        all(x -> _on_system(current, x; tol = rtol), points) ||
            throw(ArgumentError("point failed a deflation equation"))
        F_cur = InterpretedSystem(current)
        m, n = size(current)
        u_buf = Vector{ComplexF64}(undef, m)
        Jm = Matrix{ComplexF64}(undef, m, n)
        Jr = Matrix{ComplexF64}(undef, m, n)
        ranks = map(points) do x
            xc = ComplexF64.(x)
            ModelKit.evaluate_and_jacobian!(u_buf, Jm, F_cur, xc)
            xr = ComplexF64[xc[j] + 1.0e-2 * max(1.0, abs(xc[j])) * cis(2π * j / 7) for j in eachindex(xc)]
            ModelKit.evaluate_and_jacobian!(u_buf, Jr, F_cur, xr)
            ref_scale = all(isfinite, Jr) ? LinearAlgebra.norm(Jr) : 0.0
            jscale = max(LinearAlgebra.norm(Jm), ref_scale)
            LA.numerical_rank(Jm; atol = rtol * (jscale > 0 ? jscale : 1.0))
        end
        all(==(first(ranks)), ranks) || throw(ArgumentError("split witnesses by Jacobian rank"))
        r = first(ranks)
        push!(sequence, r)
        if r == dim(L)
            W = _checked_set(sys, current, L, points; workers)
            return DeflatedWitness((; witnesses = W, ranks = sequence))
        end
        r < dim(L) || throw(ArgumentError("rank exceeds the component codimension"))
        depth == max_depth && break
        k = r + 1
        binomial(big(m), k) * binomial(big(n), k) <= max_minors ||
            throw(ArgumentError("deflation exceeds max_minors"))
        J = ModelKit.jacobian(current)
        minors = Expression[LinearAlgebra.det(J[I, K]) for I in _index_subsets(m, k) for K in _index_subsets(n, k)]
        # A determinant can vanish identically even if its expression
        # graph contains several products. Avoid a zero row with a nonzero
        # roundoff residual and zero coefficient scale.
        filter!(f -> !all(iszero, last(exponents_coefficients(f, vars))), minors)
        current = reduced_support(System([expressions(current); minors], vars))
    end
    throw(ArgumentError("deflation did not reach a regular slice within max_depth"))
end

## Displays of the results above

"""
    ProjectedWitness

The result of [`project_witness`](@ref).

## Fields

* `dimension`: the dimension of the image.
* `fiber_dimension`: the dimension of the general fiber.
* `projection`: the matrix of the linear map.
* `image_slice`: the linear equations that intersect the image.
* `source_slice`: the (affine) linear subspace that contains the preimages.
* `images`: the witness points of the image.
* `lifts`: the preimages of these points.
* `groups`: the indices of the preimages of each point in `images`.
* `all_paths_regular`: this is `true`, if there is one preimage for each point in the original witness set.
"""
@named_result ProjectedWitness
export ProjectedWitness

Base.show(io::IO, P::ProjectedWitness) = print(
    io, "ProjectedWitness(dimension ",
    P.dimension, ", degree ", length(P.images), ")"
)

function Base.show(io::IO, ::MIME"text/plain", P::ProjectedWitness)
    return Printing.block(io) do io
        Printing.header(io, "Projected witness set")
        println(io, "• image of dimension ", P.dimension, " and degree ", length(P.images))
        println(io, "• fibers of dimension ", P.fiber_dimension)
        lifts = length.(P.groups)
        println(
            io, "• ", Printing.count_string(length(P.lifts), "lift"), " (",
            allequal(lifts) && !isempty(lifts) ? "$(first(lifts)) per image point" :
                "per image point: " * Printing.short_list(lifts), ")"
        )
        println(io, "• projection: ", Printing.size_string(P.projection))
        line = "• all paths regular: " * string(P.all_paths_regular)
        P.all_paths_regular ? print(io, line) : Printing.warning(io, line)
    end
end

"""
    ProjectiveDecomposition

The result of [`projective_nid`](@ref).

## Fields

* `system`: the polynomial system.
* `groups`: the groups of variables, one for each projective space.
* `patches`: the equations of the affine chart, one for each projective space.
* `decomposition`: the [`NumericalIrreducibleDecomposition`](@ref) on the affine chart.
"""
@named_result ProjectiveDecomposition
export ProjectiveDecomposition

Base.show(io::IO, P::ProjectiveDecomposition) = print(
    io, "ProjectiveDecomposition(",
    sprint(show, P.decomposition), ")"
)

function Base.show(io::IO, ::MIME"text/plain", P::ProjectiveDecomposition)
    return Printing.block(io) do io
        k = length(P.groups)
        println(
            io, "Decomposition in a generic affine chart of ",
            k == 1 ? "a projective space" : "a product of $k projective spaces"
        )
        for g in P.groups
            println(io, " • projective factor → ", join(string.(g), ", "))
        end
        println(io, " • chart equations → see `.patches`")
        println(io)
        show(io, MIME"text/plain"(), P.decomposition)
    end
end

"""
    MultidegreeWitness

One entry of the multidegree computed by [`projective_witness_sets`](@ref).

## Fields

* `counts`: the number of linear equations for each projective space.
* `patches`: the equations of the affine chart.
* `cuts`: the linear equations.
* `points`: the witness points.
* `degree`: the number of witness points.
* `reports`: information about the paths.
"""
@named_result MultidegreeWitness
export MultidegreeWitness

Base.show(io::IO, M::MultidegreeWitness) = print(
    io, "MultidegreeWitness(cuts ",
    M.counts, ", degree ", M.degree, ")"
)

function Base.show(io::IO, ::MIME"text/plain", M::MultidegreeWitness)
    return Printing.block(io) do io
        println(io, "Multidegree entry for cuts ", M.counts, ":")
        println(io, " • degree → ", M.degree)
        coverage = isempty(M.reports) ? :none : get(last(M.reports), :coverage, :numerical)
        println(io, " • coverage → ", coverage)
        Printing.print_points(io, M.points)
    end
end

"""
    EDCriticalPoints

The result of [`ed_critical_points`](@ref).

## Fields

* `points`: the isolated non-singular critical points of the squared distance to `center`.
* `real_points`: the real critical points.
* `result`: the witness superset of the system with Lagrange multipliers.
* `center`: the given point.
"""
@named_result EDCriticalPoints
export EDCriticalPoints

Base.show(io::IO, C::EDCriticalPoints) = print(
    io, "EDCriticalPoints(",
    Printing.count_string(length(C.points), "point"), ", ", length(C.real_points), " real)"
)

function Base.show(io::IO, ::MIME"text/plain", C::EDCriticalPoints)
    return Printing.block(io) do io
        Printing.header(io, "ED critical points of the distance to " * Printing.point_string(C.center))
        println(
            io, "• ", Printing.count_string(length(C.points), "critical point"), " (",
            length(C.real_points), " real)"
        )
        isempty(C.real_points) || println(io, "• real critical points:")
        Printing.print_points(io, C.real_points)
    end
end

"""
    RealPointsPerComponent

The result of [`real_points_per_component`](@ref).

## Fields

* `points`: the real points.
* `critical`: the [`EDCriticalPoints`](@ref).
* `singular`: the numerical irreducible decomposition of the singular locus.
"""
@named_result RealPointsPerComponent
export RealPointsPerComponent

Base.show(io::IO, R::RealPointsPerComponent) = print(
    io, "RealPointsPerComponent(",
    Printing.count_string(length(R.points), "point"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", R::RealPointsPerComponent)
    return Printing.block(io) do io
        Printing.header(io, "Real points per component: $(length(R.points)) $(Printing.plural("point", length(R.points)))")
        nc = length(R.critical.real_points)
        println(
            io, "• ", nc, " real ", Printing.plural("critical point", nc), " (of ",
            length(R.critical.points), ")"
        )
        ns = length(R.points) - nc
        println(io, "• ", ns, " real isolated ", Printing.plural("point", ns), " of the rank-drop locus")
        println(io, "• rank-drop locus: ", sprint(show, R.singular))
        isempty(R.points) || println(io, "• points:")
        Printing.print_points(io, R.points)
    end
end

"""
    DeflatedWitness

The result of [`deflate_witness`](@ref).

## Fields

* `witnesses`: a [`WitnessSet`](@ref) for the system after the deflation.
* `ranks`: the rank of the Jacobian matrix in each step.
"""
@named_result DeflatedWitness
export DeflatedWitness

Base.show(io::IO, D::DeflatedWitness) = print(
    io, "DeflatedWitness(", length(D.ranks) - 1,
    " deflation ", Printing.plural("step", length(D.ranks) - 1), ", ", sprint(show, D.witnesses), ")"
)

function Base.show(io::IO, ::MIME"text/plain", D::DeflatedWitness)
    return Printing.block(io) do io
        println(io, "Deflated witness set:")
        println(io, " • deflation steps → ", length(D.ranks) - 1)
        println(io, " • Jacobian ranks → ", join(D.ranks, ", "))
        print(io, " • witnesses → ", sprint(show, D.witnesses))
    end
end
