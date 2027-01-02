export certify_component_group, certify_component_groups, component_groups

"""A permutation group acting on the witness points of one component. The label `i` refers to the witness point with index `indices[i]`."""
struct ComponentGroupAction
    indices::Vector{Int}
    generators::Vector{Vector{Int}}
    degree::Int
    order::BigInt
    symmetric::Bool
    name::String
    chain::Vector{CertifiedPathTracking.StabLevel}
end
group_order(a::ComponentGroupAction) = a.order
Base.in(π::AbstractVector{<:Integer}, a::ComponentGroupAction) = CertifiedPathTracking.in_group(π, a)
Base.show(io::IO, a::ComponentGroupAction) =
    print(io, a.name, " (degree ", a.degree, ", order ", a.order, ")")

struct ComponentGroupLayer
    dimension::Int
    status::Symbol
    reason::Symbol
    expected::Vector{Vector{Int}}
    group::Union{Nothing, CertifiedMonodromyGroup}
    routes::Union{Nothing, Vector{Vector{_Point}}}
    actions::Union{Nothing, Vector{ComponentGroupAction}}
    membership::Union{Nothing, Vector{Bool}}
    same_group::Union{Nothing, Bool}
    fiber_complete::Bool
    full_symmetric::Bool
end

struct ComponentGroupReport
    status::Symbol
    layers::Vector{ComponentGroupLayer}
end

"""
    component_groups(report)

Returns the permutation groups in the result of [`certify_component_groups`](@ref), in the order of `components(D)`. An entry is
`nothing` if no group could be certified for this component. The result of a comparison with given generators is stored in the `status` of each layer.
"""
component_groups(r::ComponentGroupReport) = Union{Nothing, ComponentGroupAction}[
    isnothing(l.actions) ? nothing : l.actions[j]
        for l in r.layers for j in eachindex(l.expected)
]

function _show_group_layer(io, l, offset)
    print(io, "Dimension ", l.dimension, "   ", Progress.label(l.status))
    l.status === :verified || print(io, "   ", Progress.label(l.reason))
    if isnothing(l.actions)
        print(io, "   ", Progress.quantity(length(l.expected), "component"))
        return
    end
    print(io, "\n  Component   Degree   Group             Order")
    for (j, a) in enumerate(l.actions)
        print(io, "\n  ", rpad(offset + j, 12), rpad(a.degree, 9), rpad(a.name, 18), a.order)
    end
    return
end
Base.show(io::IO, l::ComponentGroupLayer) =
    print(io, "ComponentGroupLayer(dim=", l.dimension, ", status=", l.status, ")")
Base.show(io::IO, ::MIME"text/plain", l::ComponentGroupLayer) = _show_group_layer(io, l, 0)
Base.show(io::IO, r::ComponentGroupReport) =
    print(io, "Component groups   ", Progress.label(r.status), "   ", Progress.quantity(length(r.layers), "layer"))
function Base.show(io::IO, ::MIME"text/plain", r::ComponentGroupReport)
    show(io, r)
    offset = 0
    for l in r.layers
        println(io)
        _show_group_layer(io, l, offset)
        offset += length(l.expected)
    end
    return
end

# Preserve the [vec(A); b] layout used by HCCore.subspace_to_params. Use stable
# parameter names so a different ModelKit allocation order can reuse a proof.
function _component_slice_system(W)
    vars = variables(W.support)
    n, c = length(vars), dim(W)
    params = [_aux(Symbol(:_proof_slice_, i), vars) for i in 1:((n + 1) * c)]
    cuts = [sum(params[i + (j - 1) * c] * vars[j] for j in 1:n) - params[i + n * c] for i in 1:c]
    return System([ModelKit.inline_defs(W.support); cuts], vars, params)
end

# Discovery may track only active witnesses and uses different homotopies.
# Construct independent closed loops in the coefficients of the slice.
function _component_loops(W, loops, nloops, seed; recorded_routes = nothing)
    n, c = ambient_dim(W), dim(W)
    p = HCCore.subspace_to_params(W.slice)
    if isnothing(loops)
        nloops > 0 || throw(ArgumentError("expected at least one proof loop"))
        routes = Vector{Vector{_Point}}()
        # Replay recorded spanning-tree merge loops from discovery first so orbit
        # connectivity is certified immediately instead of guessing random loops blindly.
        if !isnothing(recorded_routes)
            for wp in recorded_routes
                length(routes) >= nloops && break
                length(wp) >= 2 && first(wp) == p == last(wp) &&
                    all(v -> length(v) == length(p), wp) &&
                    push!(routes, [copy(v) for v in wp])
            end
        end
        remaining = nloops - length(routes)
        remaining <= 0 && return routes
        rng = Random.Xoshiro(seed)
        # Sweep four sectors in a complex line of parallel slices. Keep
        # the normal fixed and scale the offsets with b. A distant witness
        # can otherwise send every path on a long excursion near infinity.
        scale = max(1.0, LinearAlgebra.norm(W.slice.b))
        radii = (1.0, 2.0, 4.0, 0.5)
        for block in 1:cld(remaining, 4)
            v = randn(rng, ComplexF64, c)
            v .*= scale * radii[mod1(block, length(radii))] / LinearAlgebra.norm(v)
            for _ in 1:min(4, nloops - length(routes))
                a, b = copy(p), copy(p)
                a[(c * n + 1):end] .+= v
                v .*= im
                b[(c * n + 1):end] .+= v
                push!(routes, [p, a, b, p])
            end
        end
        return routes
    end
    isempty(loops) && throw(ArgumentError("expected at least one proof loop"))
    return map(loops) do loop
        length(loop) >= 2 || throw(ArgumentError("a loop needs at least two slices"))
        all(L -> L isa LinearSubspace && ambient_dim(L) == n && codim(L) == c, loop) ||
            throw(ArgumentError("incompatible slice in proof loop"))
        route = HCCore.subspace_to_params.(loop)
        first(route) == p == last(route) || throw(ArgumentError("loop must start and end at the witness slice"))
        route
    end
end

function _proposed_permutations(generators, d)
    isnothing(generators) && return nothing
    perms = Vector{Int}[]
    for g in generators
        g isa AbstractVector{<:Integer} && sort(g) == 1:d ||
            throw(ArgumentError("expected permutations of 1:$d in witness order"))
        push!(perms, collect(Int, g))
    end
    return perms
end

# Restrict a verified action to each invariant set. The orders of these
# images cannot in general be multiplied to obtain the joint group order.
function _component_action(indices, G)
    local_index = Dict(j => i for (i, j) in enumerate(indices))
    generators = [[local_index[g[j]] for j in indices] for g in G.generators]
    d = length(indices)
    chain, order = CertifiedPathTracking.schreier_sims(d, generators)
    bound = factorial(big(d))
    name = if order == 1
        "trivial"
    elseif order == bound
        "S$d"
    elseif order == d && any(g -> length(CertifiedPathTracking.perm_orbits(d, [g])) == 1, generators)
        "C$d"
    elseif 2order == bound
        # The unique index-two subgroup of S_d is A_d.
        "A$d"
    else
        "subgroup of S$d"
    end
    return ComponentGroupAction(indices, generators, d, order, order == bound, name, chain)
end

function _certify_layer(
        W, expected; generators = nothing, loops = nothing, nloops::Int = 15,
        seed::Integer = 0, workers::Int = Threads.nthreads(:default),
        checkpoints = nothing, checkpoint_revision::Int = 1,
        max_steps::Int = 50_000, max_precision::Int = 1024, recorded_routes = nothing
    )
    d = degree(W)
    proposed = _proposed_permutations(generators, d)
    result(
        status, reason; group = nothing, routes = nothing, actions = nothing,
        membership = nothing, same_group = nothing, fiber_complete = false,
        full_symmetric = false
    ) =
        ComponentGroupLayer(
        dim(W), status, reason, expected, group, routes, actions,
        membership, same_group, fiber_complete, full_symmetric
    )
    if dim(W) == 0 || dim(W) == ambient_dim(W)
        isnothing(proposed) && isnothing(loops) || throw(ArgumentError("no moving slice for this layer"))
        return result(:not_applicable, :no_moving_slice)
    end
    d > 0 || throw(ArgumentError("expected a nonempty witness set"))
    workers > 0 && max_steps > 0 && max_precision >= 128 ||
        throw(ArgumentError("invalid worker, step or precision limit"))
    # Reject underdetermined supports; overdetermined supports (including non-complete
    # intersections like the twisted cubic) are accepted whenever exact polynomial
    # syzygies prove that the tracked square subsystem implies all original rows.
    length(W.support) >= dim(W.slice) || return result(:unsupported, :nonsquare_slice)
    support = reduced_support(W.system)
    variables(support) == variables(W.support) &&
        issetequal(expressions(support), expressions(W.support)) ||
        return result(:unsupported, :different_support)

    routes = _component_loops(W, loops, nloops, seed; recorded_routes)
    if !isnothing(loops) && !isnothing(proposed) && length(proposed) != length(routes)
        throw(ArgumentError("supply one proposed permutation per explicit loop"))
    end
    F = _component_slice_system(W)
    if length(W.support) > dim(W.slice)
        S_od, _, _ = syzygy_row_basis(ModelKit.exact_system(F))
        isnothing(S_od) && return result(:unsupported, :nonsquare_slice)
    end
    G = certify_monodromy_group(
        F, W.points, routes; workers, checkpoints,
        checkpoint_revision, max_steps, max_precision, complete_proper_fiber = false
    )
    G.certified || return result(:inconclusive, :uncertified_loop; group = G, routes)
    membership = isnothing(proposed) ? nothing : [g in G for g in proposed]
    same_group = isnothing(proposed) ? nothing :
        all(membership) && last(CertifiedPathTracking.schreier_sims(d, proposed)) == group_order(G)
    # A degree bound applies to the whole sliced system, never to one
    # guessed component just because a trace test passed.
    fiber_complete = CertifiedPathTracking.bezout_bound(F) == d
    full_symmetric = group_order(G) == factorial(big(d))
    details = (; group = G, routes, membership, same_group, fiber_complete, full_symmetric)
    if !isnothing(loops) && !isnothing(proposed) && proposed != G.generators
        return result(:conflict, :wrong_permutation; details...)
    end
    labels = zeros(Int, d)
    for (i, group) in enumerate(expected)
        labels[group] .= i
    end
    any(g -> any(j -> labels[j] != labels[g[j]], 1:d), G.generators) &&
        return result(:conflict, :cross_component; details...)
    length(orbits(G)) == length(expected) ||
        return result(:inconclusive, :split_orbit; details...)
    actions = [_component_action(indices, G) for indices in expected]
    if same_group === false
        # A failed membership test excludes an element from this subgroup
        # only. A different family of proof loops may generate a larger one.
        return result(
            :inconclusive, all(membership) ? :proper_subgroup : :unproved_generator;
            actions, details...
        )
    end
    return result(:verified, :matching_orbits; actions, details...)
end

"""
    certify_component_group(W; options...)

Certifies that the witness points of `W` form a single orbit under monodromy. For this, the points are tracked along closed loops of linear subspaces
with certified path tracking. The permutations that are found in this way generate a subgroup of the monodromy group of `W`.
Note that this can be a proper subgroup.

### Options

* `generators = nothing`: a vector of permutations. It is checked whether they are contained in the certified group and whether they generate it. The indices refer to `W.points`.
* `loops = nothing`: a vector of loops. Each loop is a vector of `LinearSubspace`s that starts and ends at `W.slice`. If also `generators` are given, there must be one permutation for every loop, and the permutations are compared in this order.
* `nloops = 15`: the number of random loops, if no `loops` are given.
* `seed = 0`: the random seed.

The field `fiber_complete` of the result is `true` if the number of witness points equals the Bézout bound of the sliced system.
"""
certify_component_group(W::WitnessSet; kwargs...) =
    _certify_layer(W, [collect(1:degree(W))]; kwargs...)

# Bind the partition to the actual stored components, including their point
# order. Do not recover labels with a nearest-neighbour test.
function _component_partitions(D)
    partitions = [r.result.components for r in D.reports if r.stage === :partition]
    length(partitions) >= length(D.sets) || throw(ArgumentError("call decompose before certification"))
    groups = last(partitions, length(D.sets))
    k = 0
    for (W, parts) in zip(D.sets, groups)
        all(!isempty, parts) && sort(reduce(vcat, parts; init = Int[])) == 1:degree(W) ||
            throw(ArgumentError("invalid partition of witness indices"))
        for ids in parts
            k += 1
            k <= length(D.components) || throw(ArgumentError("missing component"))
            V = D.components[k]
            V.slice.A == W.slice.A && V.slice.b == W.slice.b &&
                V.points == W.points[ids] && V.support === W.support ||
                throw(ArgumentError("component $k does not match the recorded partition"))
        end
    end
    k == length(D.components) || throw(ArgumentError("unexpected extra components"))
    return deepcopy(groups)
end

function _recorded_merge_routes(D)
    partitions = [r.result for r in D.reports if r.stage === :partition]
    length(partitions) >= length(D.sets) || return fill(nothing, length(D.sets))
    selected = last(partitions, length(D.sets))
    return map(selected) do info
        hasproperty(info, :merge_loops) && !isempty(info.merge_loops) ?
            Vector{_Point}[copy.(ml.waypoints) for ml in info.merge_loops] : nothing
    end
end

"""
    certify_component_groups(D; options...)

Calls [`certify_component_group`](@ref) for every witness set in `witness_supersets(D)`. Here, the orbits are compared with the components of `D`.
The decomposition `D` is not changed. Use [`component_groups`](@ref) to obtain the groups.

### Options

* `nloops = 15`: the number of loops for every witness set. By default, the loops recorded in the computation of `D` are used first.
* `seed = D.seed`: the random seed.
* `generators = Dict()` and `loops = Dict()`: the options `generators` and `loops` of [`certify_component_group`](@ref) for the individual witness sets. The keys are the indices of the witness sets and not the dimensions. The permutations act on all points of a witness set.
* `checkpoints`: store the certified loops, so that they can be used again. See [Checkpoints](@ref).
"""
function certify_component_groups(
        D::NumericalIrreducibleDecomposition; seed::Integer = D.seed,
        generators::AbstractDict = Dict(), loops::AbstractDict = Dict(),
        use_recorded_loops::Bool = true, kwargs...
    )
    parts = _component_partitions(D)
    recorded = use_recorded_loops ? _recorded_merge_routes(D) : fill(nothing, length(D.sets))
    for options in (generators, loops), i in keys(options)
        i isa Integer && i in eachindex(D.sets) || throw(ArgumentError("unknown witness set $i"))
    end
    layers = ComponentGroupLayer[
        _certify_layer(
            W, parts[i]; seed = UInt64(seed) + UInt64(i - 1),
            generators = get(generators, i, nothing), loops = get(loops, i, nothing),
            recorded_routes = recorded[i], kwargs...
        )
            for (i, W) in enumerate(D.sets)
    ]
    statuses = [r.status for r in layers]
    status = :conflict in statuses ? :conflict : :inconclusive in statuses ? :inconclusive :
        :unsupported in statuses ? :unsupported : :verified in statuses ? :verified : :not_applicable
    return ComponentGroupReport(status, layers)
end
