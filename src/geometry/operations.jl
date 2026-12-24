export project_witness, projection_fiber, projective_witness_sets, projective_nid,
    intersect_witness_sets, ed_critical_points, singular_locus, local_algebra, tangent_space

"""
    tangent_space(F, x; rtol = 1e-10)
    tangent_space(W::WitnessSet, x; rtol = 1e-10)

Return a basis of the kernel of the Jacobian matrix at the zero `x`. Its dimension can exceed
the local dimension. For a witness set, `x` must lie on the variety of `W`. Factors of the
equations that do not vanish on `W` are left out. At a point on two components, the kernel can
still be larger than the tangent space of `W`. If `W` is projective, the result is the tangent
space on its affine chart. It has the projective dimension.
"""
function tangent_space(F, point::AbstractVector; rtol::Real = 1e-10)
    sys = _geometry_system(F)
    length(point) == nvariables(sys) || throw(DimensionMismatch("invalid point dimension"))
    _on_system(sys, point) || throw(ArgumentError("point is off the equations"))
    isempty(expressions(sys)) && return Matrix{ComplexF64}(LinearAlgebra.I, nvariables(sys), nvariables(sys))
    _nullspace(_geometry_jacobian(sys, Vector{ComplexF64}(point)); rtol)
end
function tangent_space(W::WitnessSet, x::AbstractVector; rtol::Real = 1e-10)
    x in W || throw(ArgumentError("the point is not on the variety of the witness set"))
    F = reduced_support(_component_system(W))
    tangent_space(F == W.support ? W.support : F, _on_chart(W, x); rtol)
end

"""
    project_witness(W, A; ...)

Estimate the image dimension on the smooth locus. Use image equations as
slice rows and add complementary source rows to cut the generic fiber.
Keep the lifts of each image point. The image can omit points of its closure.
"""
function project_witness(W::WitnessSet, A::AbstractMatrix; seed::Integer = 0, tol::Real = 1e-8,
    threading::Bool = true, workers::Int = _default_workers(threading),
    checkpoints = nothing, checkpoint_revision::Int = 1)
    _require_affine(W, "project_witness")
    m, n = size(A)
    m > 0 && n == ambient_dim(W) || throw(DimensionMismatch("invalid projection matrix"))
    isempty(W.points) && throw(ArgumentError("projection requires witnesses"))
    M = Matrix{ComplexF64}(A)
    PW = pseudo_witness_set(W, LinearProjection(M; variables = variables(W.support));
        method = :specialization, seed, tol, workers, do_trace = false, retry = false,
        checkpoints, checkpoint_revision)
    r = image_dim(PW)
    f = fiber_dim(PW)
    B = PW.image_slice.A
    b_im = PW.image_slice.b
    C = PW.fiber_slice.A
    b_fib = PW.fiber_slice.b
    A_comb = vcat(r == 0 ? zeros(ComplexF64, 0, n) : B * M,
                  f == 0 ? zeros(ComplexF64, 0, n) : C)
    b_comb = vcat(r == 0 ? ComplexF64[] : b_im,
                  f == 0 ? ComplexF64[] : b_fib)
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
    ProjectedWitness((; dimension = r, fiber_dimension = f, projection = M,
        image_slice = (B, b_im), source_slice = L, images = PW.images, lifts = flat_lifts,
        groups, all_paths_regular = all_reg))
end

"""Solve the affine lift equations. A missing lift does not rule out closure membership."""
function projection_fiber(F, A::AbstractMatrix, y::AbstractVector; kwargs...)
    sys = _geometry_system(F)
    size(A) == (length(y), nvariables(sys)) || throw(DimensionMismatch("invalid projection"))
    x = variables(sys)
    cuts = Expression[sum(A[i,j]*x[j] for j in eachindex(x)) - y[i] for i in eachindex(y)]
    nid(System([ModelKit.inline_defs(sys); cuts], x); projective = false, kwargs...)
end

"""
    intersect_witness_sets(X, Y; ...)

Compute the intersection by imposing the diagonal in the product equations
through substitution. Filter the resulting groups by numerical membership
in each supplied witness set. Return the accepted components as a vector of
witness sets. Groups whose membership is inconclusive are left out with a warning.

Factors of the equations that do not vanish on the variety of an input are left out.
Otherwise two components of the same system would have the same equations. If the equations
have no such factors, a part of the intersection can stay hidden in a larger component of
the combined equations. A warning tells you about this case.
Use `X ∩ Y` to collect the accepted components on each slice into one witness set.
For a lower dimensional set from a mixed intersection, `intersect_witness_sets`
intersects that set alone, including points it shares with the larger components.
"""
intersect_witness_sets(X::WitnessSet, Y::WitnessSet; kwargs...) =
    _accepted_intersection(X, Y; kwargs...).components

function _accepted_intersection(X, Y; kwargs...)
    r = _intersect_witness_sets_report(X, Y; kwargs...)
    if !isempty(r.unresolved)
        k = length(r.unresolved)
        @warn string(_count_string(k, "component"), " of the combined equations ",
            k == 1 ? "is" : "are", " left out: membership in the inputs was inconclusive",
            isempty(r.contradictions) ? "" : " (contradicting tests for $(length(r.contradictions)))",
            ". Pass `assume_complete = true` only with independent evidence of complete witness sets.")
    end
    _warn_hidden(r)
    r
end
_warn_hidden(r) = isempty(r.hiding) || @warn string("the intersection can be incomplete: ",
    _count_string(length(r.hiding), "component"), " of the combined equations ",
    length(r.hiding) == 1 ? "is" : "are", " larger than the expected intersection and can contain ",
    "a part of it. Use equations that only one of the varieties satisfies")

"""
    intersect(W::WitnessSet, V::WitnessSet)
    W ∩ V

Intersect the varieties of two witness sets. Collect the accepted components on
each slice into one [`WitnessSet`](@ref). Return that set when there is only one,
or a vector for an empty intersection or several sets. If you intersect each set
in a mixed-dimensional result with a hypersurface, points on a larger component
of the full intersection do not count as isolated points. A lower dimensional
set is then marked `W.residual`. Use `intersect(W, V; residual = false)` to
intersect that set independently, or [`intersect_witness_sets`](@ref) to get
its individual components.
"""
function Base.intersect(X::WitnessSet, Y::WitnessSet;
        residual::Bool = (X.residual && codim(Y) == 1) || (Y.residual && codim(X) == 1), kwargs...)
    if residual
        if Y.residual && codim(X) == 1
            X, Y = Y, X
        end
        X.residual && codim(Y) == 1 ||
            throw(ArgumentError("expected a residual witness set and a hypersurface"))
    end
    r = _accepted_intersection(X, Y; residual, kwargs...)
    _group_intersection(r, residual)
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
            push!(sets, _witness_subset(W.system, W.support, W.slice, W.points,
                _witness_certificates(W), ids, W.coverage; square, records = W.records))
        end
    end
    # Only use the parent equations if all their components belonged to
    # the inputs. A rejected component must not suppress a later cut.
    all_sets = witness_supersets(r.decomposition)
    full = length(accepted) == sum(degree, all_sets; init = 0)
    _intersection_result(sets, residual || full ? all_sets : WitnessSet[])
end

function _intersection_result(sets, all_sets = sets)
    top = maximum((dim(W) for W in all_sets if degree(W) > 0); init = -1)
    for (i, W) in pairs(sets)
        dim(W) < top && (sets[i] = _residual_witness(W))
    end
    length(sets) == 1 ? only(sets) : sets
end

"""
    intersect(W::WitnessSet, h::Expression)
    W ∩ h

Intersect the variety of `W` with the hypersurface `h = 0`. Return one witness
set if the intersection has one nonempty slice, or a vector otherwise. If
`W.residual` is true, the cut keeps the equations of the larger components.
Use `intersect(W, h; residual = false)` to cut `W` alone.
See `intersect_hypersurface` for the options and path reports.
"""
function Base.intersect(W::WitnessSet, h::Symbolic; residual::Bool = W.residual, kwargs...)
    if residual
        W.residual || throw(ArgumentError("expected a residual witness set"))
        r = _accepted_intersection(W, h; residual = true, kwargs...)
        return _group_intersection(r, true)
    end
    D = intersect_hypersurface(W, h; kwargs...)
    sets = filter(V -> degree(V) > 0, witness_supersets(D))
    _intersection_result(sets)
end
Base.intersect(h::Symbolic, W::WitnessSet; kwargs...) = intersect(W, h; kwargs...)

"""
    intersect_witness_sets(W::WitnessSet, h::Expression)

Return the components of `W ∩ h` as a vector of witness sets.
"""
function intersect_witness_sets(W::WitnessSet, h::Symbolic; progress = nothing, show_progress = nothing,
        seed::Integer = 0, kwargs...)
    progress = _progress_option(progress, show_progress, false)
    _with_progress(progress, :intersection, W.system, seed; mode = :intersect) do
        components(decompose(intersect_hypersurface(W, h; seed, kwargs...)))
    end
end

function _intersect_witness_sets_report(X::WitnessSet, Y::Union{WitnessSet,Symbolic}; seed::Integer = 0,
    checkpoints = nothing, workers = nothing, threading = nothing, assume_complete::Bool = false,
    progress = nothing, show_progress = nothing, residual = false, kwargs...)
    workers = _worker_count(workers, threading, 1)
    vars = variables(X.system)
    rows = if Y isa WitnessSet
        vars == variables(Y.system) || throw(ArgumentError("different variable orders"))
        X.projective == Y.projective ||
            throw(ArgumentError("one of the varieties is affine and the other one is projective"))
        _equation_rows(_component_system(Y))
    else
        X.projective && !is_homogeneous(Y, vars) &&
            throw(ArgumentError("the variety is projective. Use a homogeneous equation"))
        Expression[Y]
    end
    # Dropping factors here can turn points on a larger component into
    # regular isolated solutions of the restricted equations.
    system_X = residual ? X.system : _component_system(X)
    F = System([_equation_rows(system_X); rows], vars)
    progress = _progress_option(progress, show_progress, false)
    _with_progress(progress, :intersection, F, seed; mode = :intersect) do
        _with_slice_blas(checkpoints) do
            _intersect_witness_sets(X, Y, F, seed, checkpoints, workers, assume_complete; residual, kwargs...)
        end
    end
end

# For a curve and a hypersurface, start from the supplied curve instead of
# reconstructing it. Only a full set of distinct certified roots of the
# combined square system can rule out missed points or larger components.
function _try_curve_cut(X, Y, F, seed, workers)
    # A plane curve would only save the initial line solve.
    !X.projective && !X.residual && !Y.residual && dim(X) == 1 && codim(Y) == 1 &&
        length(X.support) > 1 && length(Y.support) == 1 &&
        length(F) == ambient_dim(X) || return nothing
    for W in (X, Y)
        W.coverage === :degree_bound && W.support == W.system &&
            isempty(W.system.defs) && ModelKit.is_polynomial(W.system) || return nothing
    end
    bound = _checked_bezout_product(degrees(F))
    bound > 0 && bound == widemul(degree(X), degree(Y)) || return nothing
    # The points and slice can have changed since construction.
    isnothing(_membership_proof(X, UInt64(seed))) && return nothing
    length(certificates(X.certification)) == degree(X) || return nothing
    D = intersect_hypersurface(X, only(expressions(Y.support)); seed, workers, warning = false)
    D.system == F && length(D.sets) == 1 || return nothing
    Z = only(D.sets)
    dim(Z) == 0 && Z.coverage !== :partial && Z.support == F &&
        degree(Z) == bound && !isnothing(Z.certification) &&
        ndistinct_certified(Z.certification) == bound &&
        distinctness_proven(Z.certification) || return nothing
    decompose(D; workers)
end

function _intersect_witness_sets(X, Y, F, seed, checkpoints, workers, assume_complete;
        residual = false, kwargs...)
    D = if Y isa WitnessSet && !residual && isempty(kwargs) && isnothing(checkpoints)
        _try_curve_cut(X, Y, F, seed, workers)
    end
    if isnothing(D)
        D = nid(F; seed, checkpoints, workers, projective = X.projective, kwargs...)
    end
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
    reuse = npoints > 1 && isnothing(checkpoints) && isnothing(_observer())
    batch_X = reuse ? _MembershipBatch(X) : nothing
    batch_Y = reuse && Y isa WitnessSet ? _MembershipBatch(Y) : nothing
    tested = 0
    function test(Z, x, batch)
        r = isnothing(batch) ? membership(Z, x; seed, workers, checkpoints, assume_complete) :
            _membership_status(Z, x, batch; seed, workers, assume_complete)
        tested += 1
        _progress_batch(:membership, tested, ntests)
        r
    end
    for (idx, W) in enumerate(components(D))
        checks_X = [test(X, x, batch_X) for x in W.points]
        checks_Y = Y isa WitnessSet ? [test(Y, x, batch_Y) for x in W.points] : Symbol[]
        mixed_X = (:member in checks_X) && (:nonmember in checks_X)
        mixed_Y = (:member in checks_Y) && (:nonmember in checks_Y)
        if mixed_X || mixed_Y
            push!(contradictions, (; component = idx, witness = W,
                checks_X, checks_Y, mixed_X, mixed_Y))
            push!(unresolved, W)
        elseif all(==(:member), checks_X) && all(==(:member), checks_Y)
            push!(accepted, W)
        elseif !(:nonmember in checks_X) && !(:nonmember in checks_Y)
            push!(unresolved, W)
        elseif dim(W) > expected && !(residual && all(==(:member), checks_Y))
            push!(hiding, W)
        end
    end
    (; components = accepted, unresolved, hiding, contradictions, decomposition = D)
end

function _projective_chart(F, groups, seed)
    _homogeneous_chart(_geometry_system(F), groups, seed)
end

function _homogeneous_chart(sys, groups, seed)
    vars = variables(sys)
    blocks = isnothing(groups) ? [vars] : [collect(Variable, g) for g in groups]
    flat = reduce(vcat, blocks; init = Variable[])
    length(flat) == length(vars) && Set(flat) == Set(vars) && all(!isempty, blocks) ||
        throw(ArgumentError("groups must partition the variables"))
    rows = ModelKit.inline_defs(sys)
    all(g -> all(f -> ModelKit.is_homogeneous(f, g), rows), blocks) ||
        throw(ArgumentError("expected multihomogeneous equations"))
    # Other random choices use the same seed: keep the chart independent of them.
    rng = Random.Xoshiro(seed ⊻ 0x9b05688c2b3e6c1f)
    linear(g) = sum(randn(rng, ComplexF64)*x for x in g)
    patches = [linear(g) - 1 for g in blocks]
    (; vars, blocks, rows, patches, linear, rng)
end

export on_affine_chart
"""
    on_affine_chart(F::System; seed)

Add the equation `ℓ(x) = 1` with a random linear form `ℓ` for each variable group of the homogeneous
system `F`. The solutions are representatives of the solutions in projective space.
[`solve`](@ref) and the other functions do this automatically.
"""
function on_affine_chart(F::System; seed::Integer = rand(Random.RandomDevice(), UInt32))
    chart = _homogeneous_chart(F, F.variable_groups, seed)
    System([chart.rows; chart.patches], F.variables, F.parameters; F.variable_groups)
end

"""
    projective_nid(F; groups=nothing, seed=0, ...)

Decompose a homogeneous or multihomogeneous zero set in a generic affine
chart. Keep one normalization equation per projective factor. A component
contained in the excluded hyperplanes would be missed. For products,
the degree of an affine component is not a multidegree.
"""
function projective_nid(F; groups = nothing, seed::Integer = 0, kwargs...)
    chart = _projective_chart(F, groups, seed)
    patched = System([chart.rows; chart.patches], chart.vars)
    D = nid(patched; seed, fixed_rows = length(chart.patches), kwargs...)
    ProjectiveDecomposition((; system = F, groups = chart.blocks, patches = chart.patches,
        decomposition = D))
end

"""
    projective_witness_sets(F, dimensions; groups=[variables(F)], ...)

Use one patch per projective factor. Each tuple of cut counts specifies
one multidegree entry. Supply multihomogeneous equations.
"""
function projective_witness_sets(F, dimensions; groups = nothing, seed::Integer = 0,
    threading::Bool = true, workers::Int = _default_workers(threading),
    checkpoints = nothing, retry::Bool = true, kwargs...)
    (; vars, blocks, rows, patches, linear, rng) = _projective_chart(F, groups, seed)
    answers = NamedTuple[]
    for counts in dimensions
        c = counts isa Integer ? (counts,) : Tuple(counts)
        length(c) == length(blocks) && all(i -> 0 <= c[i] < length(blocks[i]), eachindex(c)) ||
            throw(ArgumentError("invalid projective slice type"))
        cuts = Expression[linear(blocks[i]) for i in eachindex(c) for _ in 1:c[i]]
        S = System([rows; patches; cuts], vars)
        D = witness_superset(S; seed = rand(rng, UInt64), workers, checkpoints, retry,
            dimensions = (0,), fixed_rows = length(patches) + length(cuts), kwargs...)
        points = reduce(vcat, (W.points for W in D.sets); init = _Point[])
        push!(answers, (; counts = c, patches, cuts, points, degree = length(points), reports = D.reports))
    end
    retry && _check_chart_membership!(answers, System([rows; patches], vars))
    MultidegreeWitness[MultidegreeWitness(a) for a in answers]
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
            _on_system(cut_system, c.point; tol = 1e-10) || continue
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
    nothing
end
function _index_subsets(n, k)
    result = Vector{Int}[]
    _index_subsets!(result, Int[], 1, n, k)
    result
end

"""
    singular_locus(F; expected_rank, ...)

Add Jacobian minors of the expected rank. For nonreduced input this finds
rank drops of the original equations. These are candidates for further
local analysis. Rank alone does not establish an embedded component.

`singular_locus(W)` returns the rank drops on the variety of the witness set `W`. The default
of `expected_rank` is `codim(W)`. The intersection of `W` with other components of its
equations also belongs to the result.
"""
function singular_locus(W::WitnessSet; expected_rank::Int = codim(W), workers::Int = 1, kwargs...)
    D = singular_locus(_original_system(_component_system(W)); expected_rank, workers,
        projective = W.projective, kwargs...)
    _restrict_to(D, W; workers)
end
# Keep the components of `D` that lie on the variety of `W`.
function _restrict_to(D::NumericalIrreducibleDecomposition, W::WitnessSet; workers::Int)
    cache = _MembershipBatch(W)
    status = [_membership_statuses(W, V.points, cache; workers) for V in components(D)]
    keep = [all(==(:member), s) for s in status]
    any(s -> :inconclusive in s, status) &&
        @warn "the membership test is inconclusive for a component of the singular locus"
    NumericalIrreducibleDecomposition(D.system, D.sets, components(D)[keep],
        [D.reports; (; stage = :restriction, status)], D.seed)
end
function singular_locus(F; expected_rank::Int, max_minors::Int = 10_000, kwargs...)
    sys = _geometry_system(F)
    m, n = size(sys)
    k = expected_rank
    1 <= k <= min(m,n) || throw(ArgumentError("invalid expected rank"))
    binomial(big(m), k) * binomial(big(n), k) <= max_minors ||
        throw(ArgumentError("too many Jacobian minors"))
    J = ModelKit.jacobian(sys)
    minors = Expression[LinearAlgebra.det(J[I,K]) for I in _index_subsets(m,k) for K in _index_subsets(n,k)]
    nid(System([ModelKit.inline_defs(sys); minors], variables(sys)); kwargs...)
end

"""
    ed_critical_points(F, center; ...)

Find the Euclidean distance (ED) critical points: the isolated regular
stationary points of the squared distance to `center` on a smooth
complete intersection by Lagrange multipliers. Inspect the singular locus
separately. Real critical points alone do not describe the topology.

For a witness set `W` as first argument, return only the points on the variety of `W`. The
equations of `W` must still present a complete intersection.
"""
function ed_critical_points(W::WitnessSet, center::AbstractVector;
        workers::Int = 1, kwargs...)
    _require_affine(W, "ed_critical_points")
    r = ed_critical_points(_component_system(W), center; workers, kwargs...)
    status = _membership_statuses(W, r.points; workers)
    :inconclusive in status && @warn "the membership test is inconclusive for a critical point"
    points = r.points[status .=== :member]
    # The real points are copies of a subset of r.points in the same order.
    real_points = filter(in(Set(points)), r.real_points)
    EDCriticalPoints((; points, real_points, r.result, r.center))
end
function ed_critical_points(F, center::AbstractVector; kwargs...)
    sys = _geometry_system(F)
    m, n = size(sys)
    0 < m <= n || throw(ArgumentError("expected a complete intersection presentation"))
    length(center) == n || throw(DimensionMismatch("invalid center"))
    xs = variables(sys)
    λ = [_aux(Symbol(:multiplier_, i), xs) for i in 1:m]
    J = ModelKit.jacobian(sys)
    stationarity = [xs[i] - center[i] + sum(λ[j]*J[j,i] for j in 1:m) for i in 1:n]
    S = System([ModelKit.inline_defs(sys); stationarity], [xs; λ])
    D = witness_superset(S; projective = false, dimensions = (0,), kwargs...)
    pts, real_pts = _Point[], _Point[]
    for W in D.sets, (x, cert) in zip(W.points, certificates(W.certification))
        push!(pts, x[1:n])
        is_real(cert) && push!(real_pts, x[1:n])
    end
    EDCriticalPoints((; points = pts, real_points = real_pts, result = D,
        center = collect(center)))
end

export real_points_per_component, diagonal_intersection, deflate_witness

"""
    real_points_per_component(F, center; ...)

Collect real regular critical points and isolated real points of the
Jacobian rank-drop locus. The output is a sample. It cannot certify
emptiness or count connected components.
"""
function real_points_per_component(F, center::AbstractVector{<:Real}; seed::Integer = 0,
        threading::Bool = true, workers::Int = _default_workers(threading),
    checkpoints = nothing, checkpoint_revision::Int = 1)
    sys = _geometry_system(F)
    all(f -> all(isreal, last(exponents_coefficients(f, variables(sys)))), ModelKit.inline_defs(sys)) ||
        throw(ArgumentError("real samples require real coefficients"))
    opts = (; seed, workers, checkpoints, checkpoint_revision)
    critical = ed_critical_points(sys, center; opts...)
    singular = singular_locus(sys; projective = false, expected_rank = length(sys), certify_overdetermined = true, opts...)
    points = copy(critical.real_points)
    for W in components(singular, 0)
        for (x,c) in zip(W.points, certificates(W.certification))
            is_real(c) && push!(points, x)
        end
    end
    RealPointsPerComponent((; points, critical, singular))
end

"""
    diagonal_intersection(X, Y; seed=0, ...)

Move the product witnesses to the diagonal with additional linear cuts
for a proper intersection. A nontransverse endpoint is retained in the
path report. Use `intersect_witness_sets` to search for excess dimensions.
"""
function diagonal_intersection(X::WitnessSet, Y::WitnessSet; seed::Integer = 0,
    checkpoints = nothing,
    threading::Bool = true, workers::Int = _default_workers(threading), checkpoint_revision::Int = 1)
    foreach(W -> _require_affine(W, "diagonal_intersection"), (X, Y))
    vars = variables(X.support)
    vars == variables(Y.support) || throw(ArgumentError("different variable orders"))
    n = length(vars)
    d = dim(X) + dim(Y) - n
    d >= 0 || throw(ArgumentError("negative expected intersection dimension"))
    rng = Random.Xoshiro(seed)
    aux = [_aux(Symbol(:diagonal_,i), vars) for i in 1:n]
    rows = [expressions(X.support); subs(expressions(Y.support), vars => aux)]
    product = System(rows, [vars; aux])
    starts = _Point[[x; y] for x in X.points for y in Y.points]
    start = LinearSubspace([X.slice.A zeros(dim(X),n); zeros(dim(Y),n) Y.slice.A],
        [X.slice.b; Y.slice.b])
    L = rand_subspace(n; codim = d, rng)
    I = Matrix{ComplexF64}(LinearAlgebra.I,n,n)
    target = LinearSubspace([I -I; L.A zeros(d,n)], [zeros(n); L.b])
    inputs = isnothing(checkpoints) ? nothing :
        (_checkpoint_hash(product), starts, start.A, start.b, target.A, target.b, seed)
    R = _geometry_stage(checkpoints, :diagonal, inputs, r -> length(r.records) == length(starts);
        revision = checkpoint_revision) do
        solve(product, starts; start_subspace = start, target_subspace = target, rng,
            workers, targets = :all, certify = :none, verify = :all)
    end
    candidates = _Point[r.x[1:n] for r in R.records if is_nonsingular(r) &&
        r.reverse ∉ (:mismatch,:failed) && isapprox(r.x[1:n], r.x[n+1:end]; atol = 1e-8, rtol = 1e-8)]
    sys = System([ModelKit.inline_defs(X.system); ModelKit.inline_defs(Y.system)], vars)
    supp_xy = reduced_support(System([expressions(X.support); expressions(Y.support)], vars))
    rational = !ModelKit.is_polynomial(sys)
    reports = NamedTuple[(; stage = :diagonal, dimension = d, paths = length(starts), result = R)]
    W = _collect_cut!(reports, sys, supp_xy, L, candidates, length(candidates) != length(starts);
        workers, certify_overdetermined = rational)
    sets = isempty(W.points) ? WitnessSet[] : [W]
    D = NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, UInt64(seed))
    rational ? _restrict_rational_domain(D, sys) : D
end

"""
    deflate_witness(F, L, points; max_depth=3, ...)

For generic points with the same rank, add Jacobian minors until the
slice has regular witnesses. Keep the system before deflation in `W.system`.
A special point can give a different rank sequence from the generic point.
"""
function deflate_witness(F, L::LinearSubspace, points; max_depth::Int = 3,
    rtol::Real = 1e-9, max_minors::Int = 10_000,
    threading::Bool = true, workers::Int = _default_workers(threading))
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
            xr = ComplexF64[xc[j] + 1e-2 * max(1.0, abs(xc[j])) * cis(2π * j / 7) for j in eachindex(xc)]
            ModelKit.evaluate_and_jacobian!(u_buf, Jr, F_cur, xr)
            ref_scale = all(isfinite, Jr) ? LinearAlgebra.norm(Jr) : 0.0
            jscale = max(LinearAlgebra.norm(Jm), ref_scale)
            _numerical_rank(Jm; atol = rtol * (jscale > 0 ? jscale : 1.0))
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
        binomial(big(m), k)*binomial(big(n), k) <= max_minors ||
            throw(ArgumentError("deflation exceeds max_minors"))
        J = ModelKit.jacobian(current)
        minors = Expression[LinearAlgebra.det(J[I,K]) for I in _index_subsets(m,k) for K in _index_subsets(n,k)]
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

Result of [`project_witness`](@ref). Fields: `dimension` and `fiber_dimension` of the
image, `projection`, `image_slice`, `source_slice`, `images` (witness points of the
image), `lifts` (their preimages), `groups` (indices of the lifts of each image point)
and `all_paths_regular`.
"""
@named_result ProjectedWitness

Base.show(io::IO, P::ProjectedWitness) = print(io, "ProjectedWitness(dimension ",
    P.dimension, ", degree ", length(P.images), ")")

function Base.show(io::IO, ::MIME"text/plain", P::ProjectedWitness)
    _print_block(io) do io
        _print_header(io, "Projected witness set")
        println(io, "• image of dimension ", P.dimension, " and degree ", length(P.images))
        println(io, "• fibers of dimension ", P.fiber_dimension)
        lifts = length.(P.groups)
        println(io, "• ", _count_string(length(P.lifts), "lift"), " (",
            allequal(lifts) && !isempty(lifts) ? "$(first(lifts)) per image point" :
            "per image point: " * _short_list(lifts), ")")
        println(io, "• projection: ", _size_string(P.projection))
        line = "• all paths regular: " * string(P.all_paths_regular)
        P.all_paths_regular ? print(io, line) : _print_warning(io, line)
    end
end

"""
    ProjectiveDecomposition

Result of [`projective_nid`](@ref). Fields: `system`, `groups` (the projective factors),
`patches` (one affine chart equation per factor) and `decomposition`.
"""
@named_result ProjectiveDecomposition

Base.show(io::IO, P::ProjectiveDecomposition) = print(io, "ProjectiveDecomposition(",
    sprint(show, P.decomposition), ")")

function Base.show(io::IO, ::MIME"text/plain", P::ProjectiveDecomposition)
    _print_block(io) do io
        k = length(P.groups)
        println(io, "Decomposition in a generic affine chart of ",
            k == 1 ? "a projective space" : "a product of $k projective spaces")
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

One entry of [`projective_witness_sets`](@ref). Fields: `counts` (linear cuts per
projective factor), `patches`, `cuts`, `points`, `degree` and `reports`.
"""
@named_result MultidegreeWitness

Base.show(io::IO, M::MultidegreeWitness) = print(io, "MultidegreeWitness(cuts ",
    M.counts, ", degree ", M.degree, ")")

function Base.show(io::IO, ::MIME"text/plain", M::MultidegreeWitness)
    _print_block(io) do io
        println(io, "Multidegree entry for cuts ", M.counts, ":")
        println(io, " • degree → ", M.degree)
        coverage = isempty(M.reports) ? :none : get(last(M.reports), :coverage, :numerical)
        println(io, " • coverage → ", coverage)
        _print_points(io, M.points)
    end
end

"""
    EDCriticalPoints

Result of [`ed_critical_points`](@ref). Fields: `points` (all isolated regular critical
points of the squared distance to `center`), `real_points`, `result` and `center`.
"""
@named_result EDCriticalPoints

Base.show(io::IO, C::EDCriticalPoints) = print(io, "EDCriticalPoints(",
    _count_string(length(C.points), "point"), ", ", length(C.real_points), " real)")

function Base.show(io::IO, ::MIME"text/plain", C::EDCriticalPoints)
    _print_block(io) do io
        _print_header(io, "ED critical points of the distance to " * _point_string(C.center))
        println(io, "• ", _count_string(length(C.points), "critical point"), " (",
            length(C.real_points), " real)")
        isempty(C.real_points) || println(io, "• real critical points:")
        _print_points(io, C.real_points)
    end
end

"""
    RealPointsPerComponent

Result of [`real_points_per_component`](@ref). Fields: `points` (real sample points), `critical`
(a [`EDCriticalPoints`](@ref)) and `singular` (the decomposition of the rank-drop locus).
"""
@named_result RealPointsPerComponent

Base.show(io::IO, R::RealPointsPerComponent) = print(io, "RealPointsPerComponent(",
    _count_string(length(R.points), "point"), ")")

function Base.show(io::IO, ::MIME"text/plain", R::RealPointsPerComponent)
    _print_block(io) do io
        _print_header(io, "Real points per component: $(length(R.points)) $(_plural("point", length(R.points)))")
        nc = length(R.critical.real_points)
        println(io, "• ", nc, " real ", _plural("critical point", nc), " (of ",
            length(R.critical.points), ")")
        ns = length(R.points) - nc
        println(io, "• ", ns, " real isolated ", _plural("point", ns), " of the rank-drop locus")
        println(io, "• rank-drop locus: ", sprint(show, R.singular))
        isempty(R.points) || println(io, "• points:")
        _print_points(io, R.points)
    end
end

"""
    DeflatedWitness

Result of [`deflate_witness`](@ref). Fields: `witnesses` (a witness set of the deflated
system) and `ranks` (the Jacobian rank at each deflation step).
"""
@named_result DeflatedWitness

Base.show(io::IO, D::DeflatedWitness) = print(io, "DeflatedWitness(", length(D.ranks) - 1,
    " deflation ", _plural("step", length(D.ranks) - 1), ", ", sprint(show, D.witnesses), ")")

function Base.show(io::IO, ::MIME"text/plain", D::DeflatedWitness)
    _print_block(io) do io
        println(io, "Deflated witness set:")
        println(io, " • deflation steps → ", length(D.ranks) - 1)
        println(io, " • Jacobian ranks → ", join(D.ranks, ", "))
        print(io, " • witnesses → ", sprint(show, D.witnesses))
    end
end
