# The scheduler calls these checks only at saturation, with no outstanding
# work or repairs. A full table must give a bijection in BOTH directions.
function _closed_mesh(G, n)
    n > 0 || return false
    for id in G.active_node_ids
        _pool_norbits(G.nodes[id].pool) == n || return false
    end
    for eid in G.active_edge_ids
        e = G.edges[eid]
        isempty(e.repair_queue) || return false
        length(e.fwd) == length(e.bwd) == n || return false
        for i in 1:n
            j = e.fwd[i]
            1 <= j <= n && e.bwd[j] == i || return false
        end
    end
    return true
end

# The refreshed node has incoming edges in bundles (line, left, right, ...).
# Use the same surviving node as the domain of every permutation. Orbit IDs
# at different nodes have no common meaning, even for equal-sized pools.
function _connect_draw!(state::_ConnectedValidation, G, newest, n)
    anchor = state.anchor
    ids = G.nodes[newest].incident_edges
    k = findfirst(id -> G.edges[id].u == anchor, ids)
    (isnothing(k) || k + 2 > length(ids)) && return false
    straight, left, right = G.edges[ids[k]], G.edges[ids[k + 1]], G.edges[ids[k + 2]]
    straight.u == left.u == right.u == anchor || return false
    straight.v == left.v == right.v == newest || return false
    a(i) = left.bwd[straight.fwd[i]]
    b(i) = right.bwd[straight.fwd[i]]
    # Do not let a cyclic factor or a repeated identity close a group.
    any(i -> a(b(i)) != b(a(i)), 1:n) || return false

    # For permutations, the connected components of the undirected pairs
    # (i, sigma(i)) are precisely the orbits of the generated subgroup.
    parent = state.parent
    if length(parent) != n
        resize!(parent, n)
        for i in 1:n
            parent[i] = i
        end
    end
    for i in 1:n
        uf_union!(parent, i, a(i))
        uf_union!(parent, i, b(i))
    end
    all(i -> uf_find(parent, i) == 1, 2:n) || return false
    empty!(parent) # A second group must use completely new draws.
    return true
end

function _reset_validation!(state::_ConnectedValidation)
    v = state.checks
    v.clean = v.mixed = 0
    empty!(state.parent)
    return nothing
end

function _validation_decision!(state::_ConnectedValidation, G, stats, n)
    v = state.checks
    # Count a new parameter value only once. A draw that grew the set
    # cannot validate it, even if its own permutations are transitive.
    # Even a repeated parameter can replace an old node. Check the
    # anchor before filtering repeated draws, in case a slot is reused.
    if state.anchor != first(G.active_node_ids)
        empty!(state.parent)
        state.anchor = first(G.active_node_ids)
    end
    newest = last(G.active_node_ids)
    key = hash(G.nodes[newest].p)
    fresh = !(key in v.draws) && all(
        id -> id == newest ||
            G.nodes[id].p != G.nodes[newest].p, G.active_node_ids
    )
    grew = n > G.round_start_best_orbits
    if grew
        v.late_gain |= v.clean > 0
        state.longest_gap = max(state.longest_gap, v.clean)
        _reset_validation!(state)
        empty!(v.draws)
    end
    for i in G.active_node_ids
        push!(v.draws, hash(G.nodes[i].p))
    end
    failed_or_open = v.failures != stats.tracking_failures || !_closed_mesh(G, n)
    repaired = v.repairs != stats.jump_collisions_repaired
    v.failures = stats.tracking_failures
    v.repairs = stats.jump_collisions_repaired
    if failed_or_open
        _reset_validation!(state)
        return :continue, false
    end
    if repaired
        # A repaired jump collision whose mesh still closed cleanly is neutral:
        # do not credit it toward stopping, and do not wipe prior clean groups.
        return :continue, false
    end
    if !grew && fresh
        v.clean += 1
        if n >= 100
            v.mixed += _connect_draw!(state, G, newest, n)
        end
    end
    # The thresholds are heuristics. Disjoint groups of parameter draws
    # need not induce statistically independent permutations.
    required = (n >= 1000 ? 2 : 3) + v.late_gain
    enough = v.mixed >= required && v.clean > state.longest_gap
    if enough || v.clean >= 20
        return :stop, false
    end
    # Probe the same number of nodes on a new draw before adding more
    # edges. If a probe finds a missed orbit, resume normal graph growth.
    hold = n >= 100 && !v.late_gain && (grew || v.mixed > 0)
    return :continue, hold
end

# Change to the common scale of all parameters if the search is about to stop or finds nothing
# at the scales of the base point. Return true while rounds at the common scale are missing.
function _wide_round!(G, opts, stats, p_base, stop::Bool)
    if G.wide_rounds == 0
        (stop || stats.stagnant_cycles >= _WIDE_ROUNDS) && isnothing(opts.parameter_sampler) &&
            _has_small_parameter(p_base) || return false
    end
    G.wide_rounds += 1
    return G.wide_rounds <= _WIDE_ROUNDS
end

function _saturation_decision!(G, opts, stats, orbits, points, p_base)
    decision, hold = _saturation_decision(G, opts, stats, orbits, points)
    _wide_round!(G, opts, stats, p_base, decision !== :continue) && return :continue, false
    return decision, hold
end
function _saturation_decision(G, opts, stats, orbits, points)
    exhausted = stats.stagnant_cycles >= opts.max_loops_no_progress
    enough = points >= opts.min_solutions
    if isnothing(G.validation)
        exhausted && return (enough ? :heuristic_stop : :inconclusive), false
        return :continue, false
    end
    decision, hold = _validation_decision!(G.validation, G, stats, orbits)
    decision === :stop && enough && return :heuristic_stop, false
    # In adaptive mode this is a hard limit. An unmet minimum cannot
    # justify stopping successfully or allow the draw history to grow forever.
    exhausted && return :inconclusive, false
    return :continue, hold && enough
end
