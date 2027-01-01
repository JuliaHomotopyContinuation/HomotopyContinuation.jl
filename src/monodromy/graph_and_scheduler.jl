##########################################################################
## Decorated Monodromy Graph, Cross-Edge Schnabel CMR Estimator,
## Lock-Free Multi-Edge SIMD Scheduler (`_MonodromyWorker`),
## Homogeneous `K_{3,2}`, `:petal` Mode & 2-to-1 Collision Jump Repair
##########################################################################

# Cross-edge capture-mark-recapture estimator (`2005.00327`), adjusted for partial edge
# bijections `m_e` so recaptures are measured ONLY against points discovered via OTHER
# incident edges (`w != u`), avoiding self-loop fixed-point inflation. Strictly advisory:
# used only as the degree plug-in in `potential_E` and telemetry in `MonodromyStatistics`.
mutable struct SchnabelEstimator
    num_buf::Vector{Float64}
    R_buf::Vector{Float64}
    count::Int
    head::Int
    cap::Int
    total_R::Float64
    estimate::Float64
end

SchnabelEstimator(cap::Int = 64) =
    SchnabelEstimator(zeros(Float64, cap), zeros(Float64, cap), 0, 0, cap, 0.0, NaN)

function _update_schnabel!(
        est::SchnabelEstimator, M_unm::Int, C_k::Int, R_k::Int, m_e::Int,
        min_orbits::Int
    )
    # A batch can add solutions without supplying a recapture sample.
    # Keep the sample history, but advance the lower bound. NaN stays NaN.
    if M_unm <= 0 || C_k <= 0
        est.estimate = max(est.estimate, Float64(min_orbits))
        return est.estimate
    end
    est.head = mod1(est.head + 1, est.cap)
    est.count = min(est.count + 1, est.cap)
    est.num_buf[est.head] = muladd(Float64(m_e), Float64(R_k), Float64(M_unm) * Float64(C_k))
    est.R_buf[est.head] = Float64(R_k)
    sum_num = 0.0
    sum_R = 0.0
    @inbounds for i in 1:est.count
        sum_num += est.num_buf[i]
        sum_R += est.R_buf[i]
    end
    est.total_R = sum_R
    return est.estimate = sum_R < 3.0 ? NaN : max(Float64(min_orbits), sum_num / sum_R)
end

##########################################################################
## MonodromyNode, MonodromyEdge & MonodromyGraph
##########################################################################

mutable struct MonodromyNode
    id::Int
    p::Vector{ComplexF64}
    pool::FiberPool
    active::Bool
    incident_edges::Vector{Int}
end

# Edge status codes in `fwd` / `bwd`:
#   0  = untracked
#  -1  = in-flight (checked out by a worker)
#  -2  = failed (do not re-queue automatically)
#  >0  = matched target orbit ID at the opposite node
mutable struct MonodromyEdge
    id::Int
    u::Int
    v::Int
    γ_u::ComplexF64
    γ_v::ComplexF64
    active::Bool
    fwd::Vector{Int}
    bwd::Vector{Int}
    pending_fwd::Vector{Int}
    pending_bwd::Vector{Int}
    matched_count::Int
    inflight_fwd::Int
    inflight_bwd::Int
    repair_queue::Vector{Tuple{Bool, Int}}
    repaired_fwd::BitVector
    repaired_bwd::BitVector
    failed_fwd::Int
    failed_bwd::Int
end

function MonodromyEdge(
        id::Int, u::Int, v::Int, nu::Int, nv::Int;
        γ_u::ComplexF64 = one(ComplexF64), γ_v::ComplexF64 = one(ComplexF64)
    )
    fwd = zeros(Int, nu)
    bwd = zeros(Int, nv)
    pfwd = collect(1:nu)
    pbwd = collect(1:nv)
    return MonodromyEdge(
        id, u, v, γ_u, γ_v, true,
        fwd, bwd, pfwd, pbwd,
        0, 0, 0,
        Tuple{Bool, Int}[], falses(nu), falses(nv),
        0, 0,
    )
end

function _edge_sync_node_size!(e::MonodromyEdge, is_u::Bool, new_n::Int)
    arr = is_u ? e.fwd : e.bwd
    pend = is_u ? e.pending_fwd : e.pending_bwd
    rep = is_u ? e.repaired_fwd : e.repaired_bwd
    old_n = length(arr)
    new_n <= old_n && return nothing
    resize!(arr, new_n)
    resize!(rep, new_n)
    @inbounds for id in (old_n + 1):new_n
        arr[id] = 0
        rep[id] = false
        push!(pend, id)
    end
    return nothing
end

function _edge_pending_count(e::MonodromyEdge, is_fwd::Bool, limit::Int = typemax(Int))
    arr = is_fwd ? e.fwd : e.bwd
    pend = is_fwd ? e.pending_fwd : e.pending_bwd
    c = 0
    @inbounds for id in pend
        if id <= length(arr) && arr[id] == 0
            c += 1
            c >= limit && break
        end
    end
    return c
end

function _edge_parameter!(dest, p, γ)
    resize!(dest, length(p))
    if isone(γ)
        copyto!(dest, p)
    else
        dest .= γ .* p
    end
    return dest
end

# Used for unknown-count mesh searches. This is part of
# the saved graph, so resuming at saturation repeats the same decision.
mutable struct _LoopValidation
    draws::Set{UInt}
    clean::Int
    mixed::Int
    failures::Int
    repairs::Int
    late_gain::Bool
end
_LoopValidation() = _LoopValidation(Set{UInt}(), 0, 0, 0, 0, false)

# Only the connected rule keeps partial orbits between fresh draws.
# Store this with the graph so checkpoint replay preserves the partition.
mutable struct _ConnectedValidation
    checks::_LoopValidation
    parent::Vector{Int}
    anchor::Int
    longest_gap::Int
end
_ConnectedValidation() = _ConnectedValidation(_LoopValidation(), Int[], 0, 0)
_loop_checks(v) = v
_loop_checks(v::_ConnectedValidation) = v.checks

mutable struct MonodromyGraph
    n_core::Int
    nodes::Vector{MonodromyNode}
    edges::Vector{MonodromyEdge}
    active_node_ids::Vector{Int}
    active_edge_ids::Vector{Int}
    pool_mode::Symbol
    cert_level::Symbol
    auto_escalate_arb::Bool
    F_cert::Any
    homogeneous_p::Bool
    graph_kind::Symbol
    protected_node::Int
    schnabel::SchnabelEstimator
    round_cycles::Int
    round_start_best_orbits::Int
    round_start_best_sols::Int
    active_scale::Float64
    last_trial_scale::Float64
    petal_perms::Vector{Vector{Int}}
    # Keep MonodromyEdge compatible with existing serialized checkpoints.
    # Only curved graphs store a signed bend for each edge.
    bends::Vector{Float64}
    validation::Union{Nothing, _ConnectedValidation}
    # Count insertions across all nodes, including nodes later recycled.
    conjugate_orbits::Union{Nothing, Int}
    # Rounds at the common scale of all parameters, see `_has_small_parameter`.
    wide_rounds::Int
    # `petal_perms` permutes the solutions of this node. Meshes keep the loops of earlier rounds.
    perm_node::Int
end

@inline function _edge_bend(G, eid, fwd)
    isempty(G.bends) && return 0.0
    return fwd ? G.bends[eid] : -G.bends[eid]
end

function _make_graph_node(G::MonodromyGraph, p::Vector{ComplexF64}, nid::Int)
    real_sys = (G.pool_mode === :certified || !isnothing(G.conjugate_orbits)) && G.F_cert !== nothing &&
        is_real_cert_system(G.F_cert, p)
    pool = FiberPool(
        G.n_core, p;
        mode = G.pool_mode, cert_level = G.cert_level,
        auto_escalate_arb = G.auto_escalate_arb, real_system = real_sys
    )
    return MonodromyNode(nid, copy(p), pool, true, Int[])
end

function _add_node!(G::MonodromyGraph, p::Vector{ComplexF64})
    nid = length(G.nodes) + 1
    push!(G.nodes, _make_graph_node(G, p, nid))
    push!(G.active_node_ids, nid)
    return nid
end

function _add_edge!(
        G::MonodromyGraph, u::Int, v::Int;
        γ_u::ComplexF64 = one(ComplexF64), γ_v::ComplexF64 = one(ComplexF64),
        bend::Float64 = 0.0
    )
    eid = length(G.edges) + 1
    nu = _pool_norbits(G.nodes[u].pool)
    nv = _pool_norbits(G.nodes[v].pool)
    e = MonodromyEdge(eid, u, v, nu, nv; γ_u, γ_v)
    _arc_mesh(G.graph_kind) && push!(G.bends, bend)
    push!(G.edges, e)
    push!(G.active_edge_ids, eid)
    push!(G.nodes[u].incident_edges, eid)
    push!(G.nodes[v].incident_edges, eid)
    return eid
end

function _notify_new_orbit!(G::MonodromyGraph, nid::Int, new_oid::Int, source_edge_id::Int)
    node = G.nodes[nid]
    for eid in node.incident_edges
        e = G.edges[eid]
        e.active || continue
        is_u = (e.u == nid)
        if eid == source_edge_id
            arr = is_u ? e.fwd : e.bwd
            rep = is_u ? e.repaired_fwd : e.repaired_bwd
            old_n = length(arr)
            if new_oid > old_n
                resize!(arr, new_oid)
                resize!(rep, new_oid)
                @inbounds for id in (old_n + 1):new_oid
                    arr[id] = 0
                    rep[id] = false
                end
            end
        else
            _edge_sync_node_size!(e, is_u, new_oid)
        end
    end
    return nothing
end

include("conjugation.jl")

function _best_active_node(G::MonodromyGraph)
    best_id = G.active_node_ids[1]
    best_orbs = _pool_norbits(G.nodes[best_id].pool)
    best_sols = length(G.nodes[best_id].pool.points)
    for nid in G.active_node_ids
        no = _pool_norbits(G.nodes[nid].pool)
        ns = length(G.nodes[nid].pool.points)
        if no > best_orbs || (no == best_orbs && ns > best_sols)
            best_id = nid
            best_orbs = no
            best_sols = ns
        end
    end
    return (best_id, best_orbs, best_sols)
end

function _has_active_edge(G::MonodromyGraph, u::Int, v::Int)
    for eid in G.active_edge_ids
        e = G.edges[eid]
        if (e.u == u && e.v == v) || (e.u == v && e.v == u)
            return true
        end
    end
    return false
end

# Sample a well-separated phase `cis(θ)` away from `1` for homogeneous-in-p multi-edges.
@inline function _rand_twist_phase(rng::Random.AbstractRNG, idx::Int)
    # Stratified angle around unit circle + continuous jitter (never near 0)
    base = 2π * mod(WEYL_A * idx, 1.0)
    θ = base + 0.25 * (2.0 * rand(rng) - 1.0)
    # Keep at least 0.35 rad away from 0 mod 2π
    a = mod(θ, 2π)
    if a < 0.35 || a > 2π - 0.35
        θ += π
    end
    return cis(θ)
end

# Connect a new parameter value to every other node. The line and each
# curve have separate inverse maps, including for the same pair of endpoints.
function _grow_mesh!(G, p, k)
    v = _add_node!(G, p)
    for u in G.active_node_ids
        u == v && continue
        for i in 1:k
            _add_edge!(G, u, v; bend = _ARC_BENDS[i])
        end
    end
    G.round_cycles = (v - 1) * k - 1
    return nothing
end

# Called only at saturation with no outstanding jobs. Preserve all matches
# between surviving nodes. Reuse the removed node and edge slots, but give
# new edges unique IDs for the failure log and cross-edge recapture counts.
function _refresh_mesh!(G, p, opts; hold = false)
    n = length(G.nodes)
    !hold && n < opts.max_active_nodes && return _grow_mesh!(G, p, opts.edges_per_pair)
    keep, orbits = _best_active_node(G)
    _keeps_base(G) && (keep = 1)
    newest = last(G.active_node_ids)
    # Leave the scale of the base point. Otherwise all loops contain a node of this scale.
    !_keeps_base(G) && G.wide_rounds > 0 && _pool_norbits(G.nodes[newest].pool) == orbits && (keep = newest)
    drop = first(
        u for u in G.active_node_ids if u != keep &&
            (n == 2 || u != G.protected_node)
    )
    if _keeps_base(G) && n >= 3   # replace the random node with the fewest solutions, oldest first
        others = [u for u in reverse(G.active_node_ids) if u != 1]
        best = others[argmax([length(G.nodes[u].pool.points) for u in others])]
        drop = last(u for u in others if u != best)
    end
    # Keep at least one real parameter node active across mesh refreshes when conjugation
    # is active on the default sampler so complex-conjugate discovery stays live after Round 1.
    if opts.conjugation && isnothing(opts.parameter_sampler) &&
            !any(u -> u != drop && G.nodes[u].pool.real_system, G.active_node_ids)
        p .= sqrt(2.0) .* real.(p)
    end
    opts.record_permutations && _record_loops!(G, keep)
    slots = G.nodes[drop].incident_edges
    G.nodes[drop] = _make_graph_node(G, p, drop)
    G.nodes[drop].incident_edges = slots
    filter!(!=(drop), G.active_node_ids)
    push!(G.active_node_ids, drop)
    serial = maximum(e -> e.id, G.edges)
    for slot in slots
        e = G.edges[slot]
        u = e.u == drop ? e.v : e.u
        serial += 1
        G.edges[slot] = MonodromyEdge(serial, u, drop, _pool_norbits(G.nodes[u].pool), 0)
    end
    G.round_cycles = length(slots) - 1
    return nothing
end

# Build the initial graph at node 1 (the base parameter).
function _build_initial_graph(
        n_core::Int,
        p_base::Vector{ComplexF64},
        opts::MonodromyOptions,
        rng::Random.AbstractRNG;
        pool_mode::Symbol,
        cert_level::Symbol,
        auto_escalate_arb::Bool,
        F_cert,
        homogeneous_p::Bool,
        graph_kind::Symbol,
        protected_node::Int,
    )
    G = MonodromyGraph(
        n_core, MonodromyNode[], MonodromyEdge[], Int[], Int[],
        pool_mode, cert_level, auto_escalate_arb, F_cert,
        homogeneous_p, graph_kind, protected_node,
        SchnabelEstimator(), 0, 0, 0, 1.0, 1.0, Vector{Int}[], Float64[],
        opts.stopping === :connected ? _ConnectedValidation() : nothing,
        opts.conjugation ? 0 : nothing, 0, protected_node,
    )
    n1 = _add_node!(G, p_base)
    if graph_kind === :petal
        G.round_cycles = 1
    elseif _arc_mesh(graph_kind)
        k = opts.edges_per_pair
        n = opts.max_active_nodes
        for i in 2:n
            p = _call_param_sampler(opts.parameter_sampler, rng, p_base)
            if i == 2 && opts.conjugation && !G.nodes[1].pool.real_system &&
                    isnothing(opts.parameter_sampler)
                # Reuse the same complex sample so later probes use exactly
                # the same RNG stream. Restore the marginal RMS scale.
                p .= sqrt(2.0) .* real.(p)
            end
            _grow_mesh!(G, p, k)
        end
        G.round_cycles = length(G.edges) - n + 1
    else
        # K_4: 4 nodes, 6 edges (β_1 = 3 independent fundamental cycles)
        init_ps = _sample_initial_nodes(opts.parameter_sampler, rng, p_base, 3)
        n2 = _add_node!(G, init_ps[1])
        n3 = _add_node!(G, init_ps[2])
        n4 = _add_node!(G, init_ps[3])
        for (a, b) in ((n1, n2), (n1, n3), (n1, n4), (n2, n3), (n2, n4), (n3, n4))
            _add_edge!(G, a, b)
        end
        G.round_cycles = 3
    end
    return G
end

# Augment the graph by +1 independent fundamental cycle when all active edges saturate.
# Respects `opts.max_active_nodes` via memory-bounded node recycling and applies
# multi-scale radius breathing on stagnant rounds (when using the default sampler).
function _augment_graph!(
        G::MonodromyGraph, opts::MonodromyOptions, rng::Random.AbstractRNG,
        p_base::Vector{ComplexF64}; prefer_fresh_node::Bool = false, stagnant_round::Int = 0,
        hold::Bool = false
    )
    scale_mult = stagnant_round > 0 ? _STAGNANT_SCALES[mod1(stagnant_round, length(_STAGNANT_SCALES))] : G.active_scale
    G.last_trial_scale = scale_mult

    if _arc_mesh(G.graph_kind)
        return _refresh_mesh!(
            G, _call_param_sampler(
                opts.parameter_sampler, rng,
                p_base; scale_mult, wide = G.wide_rounds > 0
            ), opts; hold
        )
    end

    # 1. If not stagnated and a non-adjacent active pair exists, add 1 chord edge (Δβ_1 = +1 in 1d paths)
    ranked = sort(G.active_node_ids; by = nid -> -_pool_norbits(G.nodes[nid].pool))
    if !prefer_fresh_node
        for i in eachindex(ranked), j in (i + 1):length(ranked)
            u, v = ranked[i], ranked[j]
            if !_has_active_edge(G, u, v)
                _add_edge!(G, u, v)
                G.round_cycles = 1
                return nothing
            end
        end
    end

    # 2. Recycle oldest non-best node if at `max_active_nodes`
    if length(G.active_node_ids) >= opts.max_active_nodes
        best_id, _, _ = _best_active_node(G)
        drop_id = 0
        for nid in G.active_node_ids
            nid == best_id && continue
            nid == G.protected_node && length(G.active_node_ids) >= 3 && continue
            drop_id = nid
            break
        end
        if drop_id == 0
            for nid in G.active_node_ids
                nid != best_id && (drop_id = nid; break)
            end
        end
        if drop_id != 0
            dnode = G.nodes[drop_id]
            dnode.active = false
            for eid in dnode.incident_edges
                G.edges[eid].active = false
            end
            filter!(!=(drop_id), G.active_node_ids)
            filter!(eid -> G.edges[eid].active, G.active_edge_ids)
            _clear_pool!(dnode.pool)
        end
    end

    # Add 1 fresh node (with multi-scale breathing when stagnant) connected to a rotating anchor pair
    ranked2 = sort(G.active_node_ids; by = nid -> -_pool_norbits(G.nodes[nid].pool))
    wide = G.wide_rounds > 0
    p_new = _call_param_sampler(opts.parameter_sampler, rng, p_base; scale_mult, wide)
    v_new = _add_node!(G, p_new)
    _add_edge!(G, ranked2[1], v_new)
    if length(ranked2) >= 2
        if stagnant_round == 2 || wide
            # Connect to the most recently added other active node so consecutive scaled-out
            # breathing nodes form a triangle enclosing outer discriminant rings.
            anchor2 = ranked2[2]
            for nid in ranked2
                nid != ranked2[1] && nid > anchor2 && (anchor2 = nid)
            end
            _add_edge!(G, anchor2, v_new)
        else
            idx2 = mod1(length(G.nodes), length(ranked2) - 1) + 1
            _add_edge!(G, ranked2[idx2], v_new)
        end
    end
    G.round_cycles = 1
    return nothing
end

# Bliss et al. (`1805.12212` Prop. 3) in-flight `potential_E` with SIMD lane-packing factor `η_SIMD`.
function _select_best_edge(G::MonodromyGraph, opts::MonodromyOptions)
    _, max_orbs, max_sols = _best_active_node(G)
    d_hat = if opts.expected_orbits !== nothing
        Float64(max(opts.expected_orbits, max_orbs + 1))
    elseif opts.expected !== nothing
        est_orb_sz = max_orbs > 0 ? max(1.0, max_sols / max_orbs) : 1.0
        Float64(max(ceil(Int, opts.expected / est_orb_sz), max_orbs + 1))
    elseif !isnan(G.schnabel.estimate)
        Float64(max(round(Int, G.schnabel.estimate), max_orbs + 1))
    else
        Float64(max_orbs + 1)
    end

    best_score = -1.0
    best_eid = 0
    best_fwd = true
    for eid in G.active_edge_ids
        e = G.edges[eid]
        e.active || continue
        for is_fwd in (true, false)
            # A match fills both directions. Wait for outstanding batches
            # on this edge before selecting reverse starts. Otherwise a
            # worker can track a path whose inverse is still in flight.
            (is_fwd ? e.inflight_bwd : e.inflight_fwd) > 0 && continue
            v = is_fwd ? e.v : e.u
            N_v = _pool_norbits(G.nodes[v].pool)
            infl = is_fwd ? e.inflight_fwd : e.inflight_bwd
            p_new = max(0.0, d_hat - N_v - infl) / max(1.0, d_hat - e.matched_count)
            p_eff = max(p_new, 1.0e-6)
            # A full batch has the highest possible score. Keep the first
            # edge on ties. Repairs can reactivate entries, so leave the
            # queue intact and count only enough live IDs to fill one batch.
            p_eff <= best_score && continue
            q_pend = _edge_pending_count(e, is_fwd, BATCH_W)
            q_pend == 0 && continue
            η_simd = 0.25 + 0.75 * q_pend / BATCH_W
            score = p_eff * η_simd
            if score > best_score
                best_score = score
                best_eid = eid
                best_fwd = is_fwd
            end
        end
    end
    return (best_eid, best_fwd, best_score)
end

function _pop_edge_batch!(e::MonodromyEdge, is_fwd::Bool, max_batch::Int, ids::Vector{Int} = Int[])
    arr = is_fwd ? e.fwd : e.bwd
    pend = is_fwd ? e.pending_fwd : e.pending_bwd
    empty!(ids)
    sizehint!(ids, min(max_batch, length(pend)))
    while !isempty(pend) && length(ids) < max_batch
        id = popfirst!(pend)
        if id <= length(arr) && arr[id] == 0
            arr[id] = -1
            push!(ids, id)
        end
    end
    if is_fwd
        e.inflight_fwd += length(ids)
    else
        e.inflight_bwd += length(ids)
    end
    return ids
end

_keeps_base(G::MonodromyGraph) = G.protected_node == 1 && _arc_mesh(G.graph_kind)

function _target_reached(G::MonodromyGraph, opts::MonodromyOptions)
    opts.expected_orbits === nothing && opts.expected === nothing && return 0
    for nid in (_keeps_base(G) ? (1,) : G.active_node_ids)
        pool = G.nodes[nid].pool
        opts.expected_orbits !== nothing && _pool_norbits(pool) < opts.expected_orbits && continue
        opts.expected !== nothing && length(pool.points) < opts.expected && continue
        return nid
    end
    return 0
end

# Permutations are only complete after all solutions have been tracked along all loops. Finish
# the current round in this case.
_stop_at_target(G::MonodromyGraph, opts::MonodromyOptions) =
    opts.record_permutations ? 0 : _target_reached(G, opts)

# Record a successful edge transition `src_oid -> dst_oid` on edge `e` (direction `is_fwd`),
# updating `fwd`/`bwd` and queueing 2-to-1 correspondence collisions for lazy strict repair.
function _record_edge_match!(
        e::MonodromyEdge, is_fwd::Bool, src_oid::Int, dst_oid::Int,
        is_repair::Bool
    )
    _edge_sync_node_size!(e, is_fwd, src_oid)
    _edge_sync_node_size!(e, !is_fwd, dst_oid)
    f_arr = is_fwd ? e.fwd : e.bwd
    b_arr = is_fwd ? e.bwd : e.fwd
    f_rep = is_fwd ? e.repaired_fwd : e.repaired_bwd
    prev_src = b_arr[dst_oid]
    old_dst = f_arr[src_oid]
    if is_repair
        f_rep[src_oid] = true
    end
    if prev_src > 0 && prev_src != src_oid
        if !is_repair
            if !f_rep[prev_src]
                push!(e.repair_queue, (is_fwd, prev_src))
                f_rep[prev_src] = true
            end
            if !f_rep[src_oid]
                push!(e.repair_queue, (is_fwd, src_oid))
                f_rep[src_oid] = true
            end
            # Release conflicted `b_arr[dst_oid]` so the strict repair cleanly reclaims it
            b_arr[dst_oid] = 0
            f_arr[src_oid] = dst_oid
            return true
        else
            if old_dst > 0 && old_dst != dst_oid && old_dst <= length(b_arr) && b_arr[old_dst] == src_oid
                b_arr[old_dst] = 0
            end
            f_arr[src_oid] = dst_oid
            if prev_src > length(f_arr) || f_arr[prev_src] != dst_oid
                b_arr[dst_oid] = src_oid
            end
            return false
        end
    end
    if is_repair && old_dst > 0 && old_dst != dst_oid && old_dst <= length(b_arr) && b_arr[old_dst] == src_oid
        b_arr[old_dst] = 0
    end
    if old_dst <= 0 && prev_src <= 0
        e.matched_count += 1
    end
    f_arr[src_oid] = dst_oid
    b_arr[dst_oid] = src_oid
    return false
end

# Extract monodromy permutations along fundamental cycles of a spanning tree rooted at `root_nid`,
# after those of the earlier rounds (or directly from `G.petal_perms` in `:petal` mode).
function _extract_permutations(G::MonodromyGraph, root_nid::Int)
    d = _pool_norbits(G.nodes[root_nid].pool)
    d == 0 && return Vector{Int}[]
    if G.graph_kind === :petal
        out = Vector{Int}[]
        seen = falses(d)
        for π in G.petal_perms
            length(π) == d || continue
            fill!(seen, false)
            ok = true
            @inbounds for i in 1:d
                v = π[i]
                if !(1 <= v <= d) || seen[v]
                    ok = false
                    break
                end
                seen[v] = true
            end
            ok && push!(out, copy(π))
        end
        return out
    end
    return copy(_record_loops!(G, root_nid))
end

# Add the loops of the current mesh to `G.petal_perms`. The labels of the solutions differ from
# node to node, so move the loops of earlier rounds to `root_nid` first.
function _record_loops!(G::MonodromyGraph, root_nid::Int)
    d = _pool_norbits(G.nodes[root_nid].pool)
    path_to, perms = _mesh_loops(G, root_nid, d)
    if G.perm_node != root_nid
        P = get(path_to, G.perm_node, nothing)
        if isnothing(P)
            empty!(G.petal_perms)
        else
            Pinv = invperm(P)
            filter!(π -> length(π) == d, G.petal_perms)
            map!(π -> Int[Pinv[π[P[i]]] for i in 1:d], G.petal_perms, G.petal_perms)
        end
        G.perm_node = root_nid
    end
    # A loop from a round with fewer solutions does not act on all of them.
    filter!(π -> length(π) == d, G.petal_perms)
    return append!(G.petal_perms, perms)
end

function _mesh_loops(G::MonodromyGraph, root_nid::Int, d::Int)
    path_to = Dict{Int, Vector{Int}}(root_nid => collect(1:d))
    tree_edges = Set{Int}()
    queue = Int[root_nid]
    function edge_bij(e::MonodromyEdge, is_fwd::Bool)
        arr = is_fwd ? e.fwd : e.bwd
        length(arr) >= d || return nothing
        out = Vector{Int}(undef, d)
        seen = falses(d)
        @inbounds for i in 1:d
            t = arr[i]
            (1 <= t <= d && !seen[t]) || return nothing
            seen[t] = true
            out[i] = t
        end
        return out
    end
    while !isempty(queue)
        u = popfirst!(queue)
        pu = path_to[u]
        for eid in G.nodes[u].incident_edges
            e = G.edges[eid]
            is_fwd = (e.u == u)
            v = is_fwd ? e.v : e.u
            haskey(path_to, v) && continue
            bij = edge_bij(e, is_fwd)
            bij === nothing && continue
            rev = edge_bij(e, !is_fwd)
            rev === nothing && continue
            path_to[v] = Int[bij[pu[i]] for i in 1:d]
            push!(tree_edges, e.id)
            push!(queue, v)
        end
    end
    perms = Vector{Int}[]
    for e in G.edges
        e.id in tree_edges && continue
        (haskey(path_to, e.u) && haskey(path_to, e.v)) || continue
        bij_uv = edge_bij(e, true)
        bij_uv === nothing && continue
        pu = path_to[e.u]
        pv = path_to[e.v]
        pv_inv = zeros(Int, d)
        @inbounds for i in 1:d
            pv_inv[pv[i]] = i
        end
        π = Int[pv_inv[bij_uv[pu[i]]] for i in 1:d]
        push!(perms, π)
    end
    return path_to, perms
end

##########################################################################
## WP-M2 Lock-Free Multi-Edge SIMD Worker Pool (`_MonodromyWorker`)
##########################################################################

function _monodromy_tracker_options(opts::MonodromyOptions)
    opts.options !== nothing && return opts.options
    return regular_tracking_options(first_pass_options(opts.profile))
end

function _monodromy_strict_options(opts::MonodromyOptions)
    base = _monodromy_tracker_options(opts)
    return with_options(
        base;
        β_τ = min(base.β_τ, 0.15),
        max_steps = max(base.max_steps, 5_000),
        max_dd_steps = max(base.max_dd_steps, 1_000),
        max_qd_steps = max(base.max_qd_steps, 150),
        regular = safety_only(base.regular)
    )
end

# Worker-private storage. Allocate a vector only when the chunk first
# reaches this index. A short chunk must not discard the unused buffers.
function _copy_chunk_point!(buffers, k, x)
    if !isassigned(buffers, k)
        buffers[k] = similar(x)
    end
    return copyto!(resize!(buffers[k], length(x)), x)
end

const MonodromyBatchSink = BufferedBatchSink

mutable struct _MonodromyWorker{H <: AbstractHomotopy, T <: Tracker, DC}
    id::Int
    H::H
    T_fast::T
    T_strict::T
    ws2::Union{Nothing, BatchWorkspace{2}}
    ws4::Union{Nothing, BatchWorkspace{4}}
    ws8::Union{Nothing, BatchWorkspace{8}}
    can_batch_fast::Bool
    can_batch_strict::Bool
    cc::Union{Nothing, CertifyCache}
    dc::DC
    sink::MonodromyBatchSink
    scale_buf::Vector{Float64}
    cand_buf::Vector{Int}
    lift_ctx::Union{Nothing, _SymmetryLiftCtx, _ClassLift}
    rng::Random.Xoshiro
    # Per-worker timing & telemetry (aggregated on join -> zero lock overhead)
    track_secs::Float64
    dedup_secs::Float64
end

@noinline function _build_monodromy_workers_typed(
        H1::H,
        @nospecialize(F_core),
        is_param_default::Bool,
        @nospecialize(opts_fast::TrackerOptions),
        @nospecialize(opts_strict::TrackerOptions),
        need_cert::Bool,
        eff_workers::Int,
        plan::Union{Nothing, TornPlan},
        need_sym::Bool,
        @nospecialize(comparison),
        seed::UInt64,
    ) where {H <: AbstractHomotopy}
    m_H, n_H = size(H1)
    # Warm cached structural LU / certification sequences once serially before spawning workers
    homotopy_lu(H1, m_H, n_H)
    if F_core isa ModelKit.InterpretedSystem
        system_geometry(F_core.system)
        need_cert && certification_system(F_core)
        ModelKit.warm_predictor_plan!(F_core.cache; arc = H1 isa ParameterHomotopy && H1.path === :arc)
    end
    nw = max(1, min(eff_workers, Threads.nthreads(:default)))
    Hs = H[k == 1 ? H1 : worker_homotopy(H1) for k in 1:nw]
    Fs_dedup = is_param_default ?
        [Hk.F for Hk in Hs] :
        [k == 1 ? F_core : worker_system(F_core) for k in 1:nw]

    function build_one(k::Int)
        Hk = Hs[k]
        Fk = Fs_dedup[k]
        Tf = Tracker(Hk, opts_fast, false)
        Ts = Tracker(Hk, opts_strict, false)
        bfast, bstrict = can_batch_track(Tf), can_batch_track(Ts)
        cck = need_cert ? certify_cache(certifiable(Fk)) : nothing
        dck = DuplicateCache(Fk)
        sink = MonodromyBatchSink(Vector{TrackerResult}(undef, BATCH_CHUNK))
        lctx = _make_lift_ctx(plan, need_sym, comparison, k)
        wrk_rng = Random.Xoshiro(seed ⊻ (UInt64(k) * 0x9e3779b97f4a7c15))
        return _MonodromyWorker(
            k, Hk, Tf, Ts, nothing, nothing, nothing, bfast, bstrict, cck, dck, sink,
            ones(Float64, n_H), Int[], lctx, wrk_rng, 0.0, 0.0
        )
    end

    w1 = build_one(1)
    workers = Vector{typeof(w1)}(undef, nw)
    workers[1] = w1
    if nw > 1
        with_single_blas_thread() do
            @sync for k in 2:nw
                Threads.@spawn :default begin
                    workers[k] = build_one(k)
                end
            end
        end
    end
    return workers
end

Base.@nospecializeinfer @noinline function _make_monodromy_workers(
        @nospecialize(F_core),
        p_base::Vector{ComplexF64},
        @nospecialize(opts_fast::TrackerOptions),
        @nospecialize(opts_strict::TrackerOptions),
        need_cert::Bool,
        eff_workers::Int,
        plan::Union{Nothing, TornPlan},
        need_sym::Bool;
        @nospecialize(comparison = nothing),
        @nospecialize(H_template::Union{Nothing, AbstractHomotopy} = nothing),
        seed::UInt64 = UInt64(1),
        arc::Bool = false,
    )
    if H_template === nothing
        H1 = ParameterHomotopy(F_core, copy(p_base), copy(p_base); path = arc ? :arc : :linear)
        return _build_monodromy_workers_typed(
            H1, F_core, true, opts_fast, opts_strict,
            need_cert, eff_workers, plan, need_sym, comparison, seed
        )
    end
    Base.inferencebarrier(_build_monodromy_workers_typed)(
        H_template, F_core, false, opts_fast,
        opts_strict, need_cert, eff_workers, plan, need_sym, comparison, seed
    )
end

# Repair scale entries that collapsed to numerical zero (`~1e-22` / `~1e-68`) because every
# start point in a chunk lies on an invariant coordinate hyperplane (e.g. `z = 0` on a quiver
# component). Uses the column-scaling-invariant product `s_j * ‖J[:, j]‖₂`, so genuine
# `2^{±30}` column scaling is preserved bit-for-bit while true zero coordinates inherit their
# natural Jacobian scale `c_max / ‖J[:, j]‖₂`. Fast-path O(n) with zero evaluations whenever
# `min(s) ≥ 1e-12 * max(s)`.
function _repair_zero_coord_scale!(
        s::Vector{Float64}, T::Tracker, H::AbstractHomotopy,
        x1::AbstractVector
    )
    isempty(s) && return s
    smin = Inf
    smax = 0.0
    @inbounds for v in s
        v < smin && (smin = v)
        v > smax && (smax = v)
    end
    (smax > 0.0 && smin < 1.0e-12 * smax) || return s
    set_segment!(T.seg, H, 1.0, 0.0)
    homotopy_eval_and_jac!(T.u, T.U, H, T.seg, x1, 1.0, nothing)
    m_U, n_U = size(T.U)
    n_U == length(s) || return s
    cmax = 0.0
    @inbounds for j in 1:n_U
        cn2 = 0.0
        for i in 1:m_U
            cn2 += abs2(T.U[i, j])
        end
        cj = s[j] * sqrt(cn2)
        isfinite(cj) && cj > cmax && (cmax = cj)
    end
    cmax > 0.0 || return s
    @inbounds for j in 1:n_U
        cn2 = 0.0
        for i in 1:m_U
            cn2 += abs2(T.U[i, j])
        end
        cn = sqrt(cn2)
        if cn > 0.0 && isfinite(cn) && s[j] * cn < 1.0e-12 * cmax
            s[j] = cmax / cn
        end
    end
    return s
end

# A poorly conditioned start can corrupt the initial Taylor coefficients.
# Raising precision near the failed step cannot repair the earlier trajectory.
# Keep the original diagnostics if restarting the same segment does not help.
@noinline function _retry_small_step(T::Tracker, start, failed::TrackerResult)
    retry = track_segment(T, ComplexDF64.(start))
    @debug "monodromy_precision_retry" status = retry.status
    return is_success(retry) ? retry : failed
end

@noinline function _track_monodromy_narrow_batch!(
        w::_MonodromyWorker, T::Tracker, starts::Vector{Vector{ComplexF64}},
        width::Int, m::Int, init_batch::Bool
    )
    if width == 4
        W = w.ws4
        if W === nothing
            W = w.ws4 = BatchWorkspace(w.H, Val(4))
        elseif init_batch
            init_batch_homotopy!(W, W.homotopy)
        end
        batch_track_chunk!(W, T, w.sink, starts, 1:m, 1.0, 0.0, T.options.max_steps, false)
    else
        W = w.ws2
        if W === nothing
            W = w.ws2 = BatchWorkspace(w.H, Val(2))
        elseif init_batch
            init_batch_homotopy!(W, W.homotopy)
        end
        batch_track_chunk!(W, T, w.sink, starts, 1:m, 1.0, 0.0, T.options.max_steps, false)
    end
    return nothing
end

function _track_prepared_chunk!(
        w::_MonodromyWorker,
        starts::Vector{Vector{ComplexF64}},
        is_strict::Bool;
        init_batch::Bool = false,
    )
    m = length(starts)
    T = is_strict ? w.T_strict : w.T_fast
    compute_scale!(w.scale_buf, starts)
    m > 0 && _repair_zero_coord_scale!(w.scale_buf, T, T.homotopy, starts[1])
    copyto!(T.s, w.scale_buf)
    refresh_tracker_log_ratios!(T)
    use_batch = (is_strict ? w.can_batch_strict : w.can_batch_fast) &&
        batch_group(w.H, m)
    if use_batch
        width = batch_width(w.H, m)
        if width == 8
            W = w.ws8
            if W === nothing
                W = w.ws8 = BatchWorkspace(w.H, Val(8))
            elseif init_batch
                init_batch_homotopy!(W, W.homotopy)
            end
            batch_track_chunk!(W, T, w.sink, starts, 1:m, 1.0, 0.0, T.options.max_steps, false)
        else
            Base.inferencebarrier(_track_monodromy_narrow_batch!)(w, T, starts, width, m, init_batch)
        end
    else
        @inbounds for k in 1:m
            w.sink.results[k] = track_segment(T, starts[k])
        end
    end
    return T
end

# Track a chunk of `m <= BATCH_CHUNK` start points along `(p_src -> p_dst)` completely UNLOCKED
# using SIMD `BatchWorkspace` when eligible, else scalar `Tracker`.
function _worker_track_chunk!(
        w::_MonodromyWorker{<:ParameterHomotopy},
        starts::Vector{Vector{ComplexF64}},
        p_src::Vector{ComplexF64},
        p_dst::Vector{ComplexF64},
        is_strict::Bool,
        bend::Float64 = 0.0,
    )
    m = length(starts)
    w.H.bend[] = bend
    retarget_homotopy!(w.H, p_src, p_dst)
    T = _track_prepared_chunk!(w, starts, is_strict; init_batch = true)
    # Both scalar and batch lanes use this worker's active path and scale.
    # Retry before the scheduler consumes results or updates the edge maps.
    if MAX_LEVEL[T.options.max_precision] >= 1
        @inbounds for k in 1:m
            r = w.sink.results[k]
            r.status === :step_size_too_small || continue
            w.sink.results[k] = Base.inferencebarrier(_retry_small_step)(T, starts[k], r)::TrackerResult
        end
    end
    return m
end

@noinline function _worker_track_subspace_chunk!(
        w::_MonodromyWorker{<:AbstractSubspaceHomotopy},
        starts::Vector{Vector{ComplexF64}},
        p_src::Vector{ComplexF64},
        p_dst::Vector{ComplexF64},
        is_strict::Bool,
        bend::Float64,
    )::Int
    iszero(bend) || throw(ArgumentError("arcs require parameter vectors"))
    m = length(starts)
    H = w.H
    c_dim = codim(H.V)
    n_amb = ambient_dim(H.V)
    L_src = HCCore.params_to_subspace(p_src, c_dim, n_amb)
    L_dst = HCCore.params_to_subspace(p_dst, c_dim, n_amb)
    retarget_subspaces!(H, L_src, L_dst; rng = w.rng)
    is_ext = H isa ExtrinsicSubspaceHomotopy
    starts_H = is_ext ? starts : Vector{ComplexF64}[start_coordinates(H, s) for s in starts]
    _track_prepared_chunk!(w, starts_H, is_strict)
    if !is_ext
        @inbounds for k in 1:m
            r = w.sink.results[k]
            if is_success(r)
                x_amb = target_extrinsic(H, r.x)
                w.sink.results[k] = TrackerResult(
                    r.status, x_amb, r.t, r.accuracy,
                    r.accepted_steps, r.rejected_steps, r.factorizations, r.solves,
                    nothing, r.reason, r.cost_units, r.chk_t, nothing
                )
            end
        end
    end
    return m
end

function _worker_track_chunk!(
        w::_MonodromyWorker{<:AbstractSubspaceHomotopy},
        starts::Vector{Vector{ComplexF64}},
        p_src::Vector{ComplexF64},
        p_dst::Vector{ComplexF64},
        is_strict::Bool,
        bend::Float64 = 0.0,
    )
    return Base.inferencebarrier(_worker_track_subspace_chunk!)(w, starts, p_src, p_dst, is_strict, bend)::Int
end

# One snapshot per worker. The scheduler can release its lock as soon as
# these starts have been copied. Repairs and petal legs need the original
# start even after the corresponding endpoint has been computed.
struct _ChunkStarts
    ids::Vector{Int}
    points::Vector{Vector{ComplexF64}}
    buffers::Vector{Vector{ComplexF64}}
    p_src::Vector{ComplexF64}
    p_dst::Vector{ComplexF64}
end
_ChunkStarts(n = BATCH_CHUNK) = _ChunkStarts(
    Int[], Vector{ComplexF64}[],
    Vector{Vector{ComplexF64}}(undef, n), ComplexF64[], ComplexF64[]
)

function _load_starts!(batch::_ChunkStarts, pool::FiberPool)
    resize!(batch.points, length(batch.ids))
    for (k, id) in enumerate(batch.ids)
        x = pool.points[pool.orbit_rep_point[id]]
        batch.points[k] = _copy_chunk_point!(batch.buffers, k, x)
    end
    return batch
end

struct _EdgeChunkJob
    eid::Int
    is_fwd::Bool
    is_repair::Bool
    src_nid::Int
    dst_nid::Int
    src_oids::Vector{Int}
    starts::Vector{Vector{ComplexF64}}
    p_src::Vector{ComplexF64}
    p_dst::Vector{ComplexF64}
    bend::Float64
end

function _edge_job!(batch, G, slot, fwd, repair)
    # A refreshed mesh assigns a new serial number to the same edge slot.
    e = G.edges[slot]
    src, dst = fwd ? (e.u, e.v) : (e.v, e.u)
    _load_starts!(batch, G.nodes[src].pool)
    _edge_parameter!(batch.p_src, G.nodes[src].p, fwd ? e.γ_u : e.γ_v)
    _edge_parameter!(batch.p_dst, G.nodes[dst].p, fwd ? e.γ_v : e.γ_u)
    return _EdgeChunkJob(
        slot, fwd, repair, src, dst, batch.ids, batch.points,
        batch.p_src, batch.p_dst, _edge_bend(G, slot, fwd)
    )
end

# Checkout up to `max_batch` pending repair items (caller holds sched.lock).
function _checkout_repair_job!(G::MonodromyGraph, max_batch::Int, batch = _ChunkStarts(max_batch))
    for eid in G.active_edge_ids
        e = G.edges[eid]
        (e.active && !isempty(e.repair_queue)) || continue
        dir = e.repair_queue[1][1]
        empty!(batch.ids)
        keep = 0
        for item in e.repair_queue
            if item[1] == dir && length(batch.ids) < max_batch
                push!(batch.ids, item[2])
            else
                keep += 1
                e.repair_queue[keep] = item
            end
        end
        resize!(e.repair_queue, keep)
        isempty(batch.ids) && continue
        return _edge_job!(batch, G, eid, dir, true)
    end
    return nothing
end

# Checkout pending paths from the highest-priority edge (caller holds sched.lock).
function _checkout_edge_job!(
        G::MonodromyGraph, opts::MonodromyOptions, max_batch::Int,
        batch = _ChunkStarts(max_batch)
    )
    eid, is_fwd, _ = _select_best_edge(G, opts)
    eid == 0 && return nothing
    e = G.edges[eid]
    _pop_edge_batch!(e, is_fwd, max_batch, batch.ids)
    isempty(batch.ids) && return nothing
    return _edge_job!(batch, G, eid, is_fwd, false)
end

include("loop_validation.jl")

mutable struct _SchedulerState{O <: MonodromyOptions}
    G::MonodromyGraph
    opts::O
    rng::Random.Xoshiro
    p_base::Vector{ComplexF64}
    stats::MonodromyStatistics
    t_start::Float64
    lock::ReentrantLock
    cond::Threads.Condition
    total_inflight::Int
    done::Bool
    status::Symbol
    winning_nid::Int
    trace_hook::Any
    trace_err::Float64
end

function _SchedulerState(
        G::MonodromyGraph, opts::MonodromyOptions, rng::Random.Xoshiro,
        p_base::Vector{ComplexF64}, stats::MonodromyStatistics, t_start::Float64;
        trace_hook = nothing
    )
    lk = ReentrantLock()
    return _SchedulerState(
        G, opts, rng, p_base, stats, t_start, lk, Threads.Condition(lk),
        0, false, :heuristic_stop, 0, trace_hook, NaN
    )
end

# Shared Step 3a fast-match + scale snapshot for graph edges and petal hubs.
function _fast_match_batch!(
        matched_oids::Vector{Int},
        unmatched_idx::Vector{Int},
        scale_snap::Vector{Float64},
        node::MonodromyNode,
        results::Vector{TrackerResult},
        m::Int,
        comparison,
        lift_ctx,
    )
    pool = node.pool
    empty!(unmatched_idx)
    fast_hits = 0
    n_fail = 0
    scale_init_snap = false
    active = true
    lock(pool.lock)
    try
        active = node.active
        if active
            for k in 1:m
                matched_oids[k] = 0
                r = results[k]
                if !is_success(r)
                    n_fail += 1
                    continue
                end
                hit = if r.x_ext === nothing
                    h0 = _fast_match_orbit(pool, r.x, r.accuracy)
                    h0 > 0 ? h0 : _fast_match_class(pool, r.x, r.accuracy, comparison, lift_ctx)
                else
                    0
                end
                if hit > 0
                    matched_oids[k] = hit
                    fast_hits += 1
                else
                    push!(unmatched_idx, k)
                end
            end
            if !isempty(unmatched_idx)
                _ensure_scale!(pool, results[unmatched_idx[1]].x)
                copyto!(resize!(scale_snap, length(pool.scale)), pool.scale)
                scale_init_snap = pool.scale_init
            end
        end
    finally
        unlock(pool.lock)
    end
    return (active, fast_hits, n_fail, scale_init_snap)
end

# Shared Step 3c prepared-candidate commit + stats accounting (caller holds `pool.lock`).
@inline function _commit_prepared!(
        pool::FiberPool,
        prep::_PreparedCandidate,
        origin::Int,
        stats::MonodromyStatistics,
        cc,
        cand_buf::Vector{Int},
        comparison,
        lift_ctx,
    )
    stats.krawczyk_certifications += prep.krawczyk_calls
    stats.arb_escalations += prep.arb_calls
    verdict, oid_dst, extra_arb = _commit_candidate!(
        pool, prep, origin, cc, cand_buf, comparison, lift_ctx
    )
    stats.arb_escalations += extra_arb
    if verdict === :rejected
        prep.krawczyk_calls > 0 && (stats.discarded_uncertified += 1)
        stats.tracking_failures += 1
    end
    return (verdict, oid_dst)
end

@inline function _record_schnabel_estimate!(
        estimator::SchnabelEstimator,
        stats::MonodromyStatistics,
        M::Int,
        C_k::Int,
        R_k::Int,
        m_e::Int,
        cur_orbs::Int,
        cur_sols::Int,
    )
    est_orb = _update_schnabel!(estimator, M, C_k, R_k, m_e, cur_orbs)
    orb_mult = cur_orbs > 0 ? (cur_sols / cur_orbs) : 1.0
    # Propagate NaN when the last recaptures leave the sampling window.
    # Otherwise the statistics keep a finite estimate from an older batch.
    stats.estimated_solutions = max(Float64(cur_sols), est_orb * orb_mult)
    return nothing
end

@inline function _record_petal_perm!(pet_u, so::Int, oid_dst::Int)
    old_l = length(pet_u.perm)
    if old_l < so
        resize!(pet_u.perm, so)
        @inbounds for ii in (old_l + 1):so
            pet_u.perm[ii] = 0
        end
    end
    pet_u.perm[so] = oid_dst
    pet_u.n_ok += 1
    return nothing
end

function _check_stop_conditions(
        G::MonodromyGraph, opts::MonodromyOptions,
        stats::MonodromyStatistics, t_start::Float64
    )
    hit_nid = _stop_at_target(G, opts)
    hit_nid != 0 && return (:complete, hit_nid)
    time() - t_start >= opts.timeout && return (:timeout, 0)
    if opts.stop_callback !== nothing
        _, co, cs = _best_active_node(G)
        opts.stop_callback(cs, co, stats) === true && return (:callback_stop, 0)
    end
    return (nothing, 0)
end

# Keep the calling task free, so that it receives the interrupt. Then `stop!` lets the workers
# finish their current batch.
function _launch_interruptible(f, stop!, workers)
    return with_single_blas_thread() do
        tasks = [Threads.@spawn(:default, f(w)) for w in workers]
        try
            foreach(wait, tasks)
        catch err
            only_interrupt(err) && stop!()
            foreach(t -> wait(t; throw = false), tasks)
            only_interrupt(err) || rethrow()
            foreach(wait, tasks)
        end
    end
end

function _launch_workers(f, workers)
    return if length(workers) == 1
        f(workers[1])
    else
        with_single_blas_thread() do
            @sync for k in eachindex(workers)
                wk = workers[k]
                Threads.@spawn :default f(wk)
            end
        end
    end
end

# Orbits of another node that no edge to node 1 has matched with an orbit there
function _unmatched_to_base(G, v::Int)
    pool = G.nodes[v].pool
    matched(j) = any(G.active_edge_ids) do eid
        e = G.edges[eid]
        (e.u == 1 && e.v == v && j <= length(e.bwd) && e.bwd[j] > 0) ||
            (e.u == v && e.v == 1 && j <= length(e.fwd) && e.fwd[j] > 0)
    end
    return Int[j for j in 1:_pool_norbits(pool) if !(j in pool.no_endpoint) && !matched(j)]
end

function _transport_to_base!(w, G, @nospecialize(F_core), opts, stats)
    base = G.nodes[1].pool
    for v in G.active_node_ids
        v == 1 && continue
        ids = _unmatched_to_base(G, v)
        isempty(ids) && continue
        pool = G.nodes[v].pool
        xs = Vector{ComplexF64}[copy(pool.points[pool.orbit_rep_point[j]]) for j in ids]
        H = ParameterHomotopy(F_core, copy(G.nodes[v].pool.p), copy(base.p))
        R = solve(
            H, xs; targets = :regular, certify = :none, verify = :none,
            tearing = :none, detours = :local, workers = 1, show_progress = false
        )
        stats.tracked_paths += length(xs)
        for r in R.records
            if !is_nonsingular(r)
                if !is_failed(r)   # at infinity, singular or excess: no regular endpoint at p0
                    push!(G.nodes[v].pool.no_endpoint, ids[r.start])
                end
                continue
            end
            prep = _prepare_candidate(
                base.mode, base.cert_level, base.auto_escalate_arb, base.real_system,
                base.scale, true, w.cc, w.dc, copy(r.x), nothing, base.p; pre_refined = false,
            )
            verdict, oid = _commit_prepared!(
                base, prep, 0, stats, w.cc, w.cand_buf, opts.comparison, w.lift_ctx
            )
            verdict === :new || continue
            if opts.symmetry !== nothing
                _, kc, ac = _close_orbit!(
                    base, oid, opts.symmetry, F_core, w.cc, w.dc, w.cand_buf, w.lift_ctx
                )
                stats.krawczyk_certifications += kc
                stats.arb_escalations += ac
            end
            _notify_new_orbit!(G, 1, oid, 0)
            if opts.conjugation && base.real_system
                _insert_conjugate!(
                    G, 1, oid, 0, F_core, opts, stats, w.cc, w.dc, w.cand_buf, w.lift_ctx
                )
            end
        end
    end
    return nothing
end

Base.@nospecializeinfer @noinline function _worker_graph_loop!(
        w::_MonodromyWorker,
        @nospecialize(sched::_SchedulerState), @nospecialize(F_core),
        @nospecialize(progress), @nospecialize(monitor)
    )
    G = sched.G
    opts = sched.opts
    stats = sched.stats
    matched_oids = zeros(Int, BATCH_CHUNK)
    unmatched_idx = Int[]
    sizehint!(unmatched_idx, BATCH_CHUNK)
    preps = _PreparedCandidate[]
    sizehint!(preps, BATCH_CHUNK)
    batch = _ChunkStarts()
    scale_snap = Float64[]

    try
        while true
            # 1. Checkout next chunk under `sched.lock` (~1 µs)
            job = nothing
            lock(sched.lock)
            try
                while true
                    sched.done && return nothing
                    stop_sym, hit_nid = _check_stop_conditions(G, opts, stats, sched.t_start)
                    if stop_sym !== nothing
                        hit_nid != 0 && (sched.winning_nid = hit_nid)
                        sched.status = stop_sym
                        sched.done = true
                        notify(sched.cond; all = true)
                        return nothing
                    end

                    if _checkpoint_due(progress)
                        if sched.total_inflight > 0
                            wait(sched.cond)
                            continue
                        end
                        _save_discovery!(progress)
                    end
                    job = _checkout_repair_job!(G, BATCH_CHUNK, batch)
                    if job === nothing
                        job = _checkout_edge_job!(G, opts, BATCH_CHUNK, batch)
                    end
                    if job !== nothing
                        sched.total_inflight += 1
                        break
                    end
                    if sched.total_inflight > 0
                        wait(sched.cond)
                        continue
                    end

                    # Graph saturated with zero in-flight chunks!
                    _save_discovery!(progress)
                    stats.completed_cycles += G.round_cycles
                    if _keeps_base(G) && _target_reached(G, opts) == 0
                        _transport_to_base!(w, G, F_core, opts, stats)
                    end
                    best_nid, cur_orbs, cur_sols = _best_active_node(G)
                    if _keeps_base(G)   # progress and the stop decision are about p0 alone
                        pool1 = G.nodes[1].pool
                        best_nid, cur_orbs, cur_sols = 1, _pool_norbits(pool1), length(pool1.points)
                    end
                    hit_nid = _target_reached(G, opts)
                    if hit_nid != 0
                        sched.winning_nid = hit_nid
                        sched.status = :complete
                        sched.done = true
                        notify(sched.cond; all = true)
                        return nothing
                    end
                    for _ in 1:max(1, G.round_cycles)
                        push!(stats.solutions, cur_orbs)
                    end
                    if cur_orbs > G.round_start_best_orbits
                        stats.stagnant_cycles = 0
                        G.active_scale = clamp(G.last_trial_scale, 0.25, 16.0)
                    else
                        stats.stagnant_cycles += 1
                    end
                    if sched.trace_hook !== nothing && cur_sols >= opts.min_solutions
                        terr = sched.trace_hook(G, best_nid)
                        if isfinite(terr)
                            sched.trace_err = terr
                            if terr < opts.trace_tol
                                sched.winning_nid = best_nid
                                sched.status = :complete
                                sched.done = true
                                notify(sched.cond; all = true)
                                return nothing
                            end
                        end
                    end
                    stop, hold = _saturation_decision!(G, opts, stats, cur_orbs, cur_sols, sched.p_base)
                    if stop !== :continue
                        sched.status = stop
                        sched.done = true
                        notify(sched.cond; all = true)
                        return nothing
                    end
                    G.round_start_best_orbits = cur_orbs
                    G.round_start_best_sols = cur_sols
                    _augment_graph!(
                        G, opts, sched.rng, sched.p_base;
                        prefer_fresh_node = stats.stagnant_cycles > 0,
                        stagnant_round = stats.stagnant_cycles, hold
                    )
                    notify(sched.cond; all = true)
                end
            finally
                unlock(sched.lock)
            end

            j = job::_EdgeChunkJob
            m = length(j.starts)

            # 2. Track chunk completely UNLOCKED (SIMD `BatchWorkspace`)
            t_tr0 = time()
            _worker_track_chunk!(w, j.starts, j.p_src, j.p_dst, j.is_repair, j.bend)
            w.track_secs += time() - t_tr0

            # 3a. O(n) contraction-basin duplicate fast-path under `dst_pool.lock` only
            t_dd0 = time()
            local snapshot
            dst_node = G.nodes[j.dst_nid]
            dst_pool = dst_node.pool
            dst_mode = dst_pool.mode
            dst_cert_lvl = dst_pool.cert_level
            dst_auto_arb = dst_pool.auto_escalate_arb
            dst_real_sys = dst_pool.real_system
            dst_p_canon = dst_pool.p

            dst_active, fast_hits, n_fail, scale_init_snap = _fast_match_batch!(
                matched_oids, unmatched_idx, scale_snap, dst_node,
                w.sink.results, m, opts.comparison, w.lift_ctx
            )
            if !isnothing(opts.failure_log) && n_fail > 0
                for k in 1:m
                    is_success(w.sink.results[k]) && continue
                    Base.inferencebarrier(_log_failure)(
                        opts.failure_log, opts.seed, w, j.is_fwd ? :forward : :backward,
                        G.edges[j.eid].id, 1, j.is_repair, j.src_oids, j.starts, j.p_src, j.p_dst, k, :tracking
                    )
                end
            end

            # 3b. Run Krawczyk / Arb / Kantorovich certification (and symmetry BFS orbit expansion)
            # on misses completely UNLOCKED across all worker threads!
            n_unm = length(unmatched_idx)
            resize!(preps, n_unm)
            orbit_batches = opts.symmetry === nothing ? nothing :
                Vector{Vector{_PreparedCandidate}}(undef, n_unm)
            if dst_active && n_unm > 0
                for idx in 1:n_unm
                    k = unmatched_idx[idx]
                    r = w.sink.results[k]
                    p_cand = _prepare_candidate(
                        dst_mode, dst_cert_lvl, dst_auto_arb, dst_real_sys,
                        scale_snap, scale_init_snap,
                        w.cc, w.dc, r.x, r.x_ext, dst_p_canon;
                        pre_refined = true,
                    )
                    preps[idx] = p_cand
                    if !p_cand.ok && !isnothing(opts.failure_log)
                        Base.inferencebarrier(_log_failure)(
                            opts.failure_log, opts.seed, w, j.is_fwd ? :forward : :backward,
                            G.edges[j.eid].id, 1, j.is_repair, j.src_oids, j.starts, j.p_src, j.p_dst,
                            k, _failure_stage(p_cand, r)
                        )
                    end
                    if orbit_batches !== nothing
                        orbit_batches[idx] = Base.inferencebarrier(_expand_and_prepare_orbit)(
                            p_cand, opts.symmetry::SymmetryGroup,
                            dst_mode, dst_cert_lvl, dst_auto_arb, dst_real_sys,
                            scale_snap, scale_init_snap, dst_p_canon,
                            w.cc, w.dc, w.lift_ctx,
                        )::Vector{_PreparedCandidate}
                    end
                end
            end

            # 3c. Commit chunk under `sched.lock` -> `dst_pool.lock` (~5 µs)
            lock(sched.lock)
            try
                sched.total_inflight -= 1
                e = G.edges[j.eid]
                if !j.is_repair
                    if j.is_fwd
                        e.inflight_fwd -= m
                    else
                        e.inflight_bwd -= m
                    end
                end
                stats.tracked_paths += m
                stats.tracking_failures += n_fail
                stats.duplicate_fast_hits += fast_hits
                if j.is_repair
                    stats.jump_collisions_repaired += m
                end

                if dst_node.active && e.active
                    lock(dst_pool.lock)
                    try
                        # Snapshot cross-edge Schnabel `M_unm` BEFORE inserting this chunk
                        M_unm = 0
                        if !j.is_repair
                            b_arr_snap = j.is_fwd ? e.bwd : e.fwd
                            @inbounds for oid in 1:_pool_norbits(dst_pool)
                                unm = oid > length(b_arr_snap) || b_arr_snap[oid] <= 0
                                if unm && dst_pool.discovered_via[oid] != e.id
                                    M_unm += 1
                                end
                            end
                        end
                        m_e_before = e.matched_count

                        C_k = 0
                        R_k = 0
                        f_arr = j.is_fwd ? e.fwd : e.bwd
                        for k in 1:m
                            r = w.sink.results[k]
                            if !is_success(r)
                                if !j.is_repair
                                    f_arr[j.src_oids[k]] = -2
                                    if j.is_fwd
                                        e.failed_fwd += 1
                                    else
                                        e.failed_bwd += 1
                                    end
                                end
                                continue
                            end
                            oid_dst = matched_oids[k]
                            oid_dst > 0 || continue
                            C_k += 1
                            if !j.is_repair && dst_pool.discovered_via[oid_dst] != e.id
                                R_k += 1
                            end
                            _record_edge_match!(e, j.is_fwd, j.src_oids[k], oid_dst, j.is_repair)
                        end
                        for idx in 1:n_unm
                            k = unmatched_idx[idx]
                            prep = preps[idx]
                            verdict, oid_dst = _commit_prepared!(
                                dst_pool, prep, e.id, stats, w.cc, w.cand_buf, opts.comparison, w.lift_ctx
                            )
                            if verdict === :rejected
                                !j.is_repair && (f_arr[j.src_oids[k]] = -2)
                                continue
                            end
                            C_k += 1
                            if verdict === :duplicate
                                if !j.is_repair && dst_pool.discovered_via[oid_dst] != e.id
                                    R_k += 1
                                end
                            else # :new
                                _save_arrival!(dst_pool, oid_dst, j.starts[k], w.sink.results[k])
                                if orbit_batches !== nothing
                                    ob = orbit_batches[idx]
                                    for oi in 2:length(ob)
                                        stats.krawczyk_certifications += ob[oi].krawczyk_calls
                                        stats.arb_escalations += ob[oi].arb_calls
                                    end
                                    stats.arb_escalations += Base.inferencebarrier(_commit_orbit_members!)(
                                        dst_pool, oid_dst, ob, w.cc, w.cand_buf
                                    )::Int
                                end
                                _notify_new_orbit!(G, j.dst_nid, oid_dst, j.eid)
                                if opts.conjugation && dst_real_sys
                                    Base.inferencebarrier(_insert_conjugate!)(
                                        G, j.dst_nid, oid_dst, e.id, F_core,
                                        opts, stats, w.cc, w.dc, w.cand_buf, w.lift_ctx
                                    )
                                end
                            end
                            _record_edge_match!(e, j.is_fwd, j.src_oids[k], oid_dst, j.is_repair)
                        end

                        # Repair batches have M_unm == 0. They only update the bound.
                        _, cur_orbs, cur_sols = _best_active_node(G)
                        _record_schnabel_estimate!(G.schnabel, stats, M_unm, C_k, R_k, m_e_before, cur_orbs, cur_sols)
                    finally
                        unlock(dst_pool.lock)
                    end
                end

                # Immediate target check
                hit_nid = _stop_at_target(G, opts)
                if hit_nid != 0
                    sched.winning_nid = hit_nid
                    sched.status = :complete
                    sched.done = true
                end
                snapshot = _discovery_snapshot_ui(monitor, G, opts, stats, progress)
                notify(sched.cond; all = true)
            finally
                unlock(sched.lock)
            end
            _publish_discovery!(monitor, snapshot)
            w.dedup_secs += time() - t_dd0
            # On one thread the caller needs a turn with the scheduler lock
            # released to handle an interrupt before the next batch.
            opts.catch_interrupt && yield()
        end
    catch err
        _stop_scheduler!(sched, err) || rethrow()
        nothing
    end
end

# Return `true` if the error is an interrupt that must be caught.
function _stop_scheduler!(sched, err)
    caught = sched.opts.catch_interrupt && only_interrupt(err)
    lock(sched.lock) do
        caught && !sched.done && (sched.status = :interrupted)
        sched.done = true
        notify(sched.cond; all = true)
    end
    return caught
end

##########################################################################
## `:petal` Mode (1-Hub Memory-Bounded Multi-Leg Petal Scheduler)
##########################################################################

mutable struct _PetalLoop
    id::Int
    legs::Vector{Tuple{Vector{ComplexF64}, Vector{ComplexF64}}} # 2 legs (hom-p) or 3 legs
    next_oid::Int
    inflight::Int
    perm::Vector{Int}
    n_ok::Int
end

function _make_petal(
        id::Int, p_base::Vector{ComplexF64}, opts::MonodromyOptions,
        rng::Random.AbstractRNG, homogeneous_p::Bool, stagnant_round::Int, wide::Bool = false
    )
    return _make_petal_with_sampler(id, p_base, opts.parameter_sampler, rng, homogeneous_p, stagnant_round, wide)
end

# Specialize the loop construction on the actual sampler. An ahead-of-time
# caller can pass nothing without reaching the user callback in MonodromyOptions.
function _make_petal_with_sampler(
        id::Int, p_base::Vector{ComplexF64}, sampler::S,
        rng::Random.AbstractRNG, homogeneous_p::Bool, stagnant_round::Int,
        wide::Bool = false
    ) where {S}
    scale_mult = stagnant_round > 0 ? _STAGNANT_SCALES[mod1(stagnant_round, length(_STAGNANT_SCALES))] : 1.0
    if homogeneous_p
        pa = _call_param_sampler(sampler, rng, p_base; scale_mult = 1.0)
        γ = _rand_twist_phase(rng, id)
        legs = Tuple{Vector{ComplexF64}, Vector{ComplexF64}}[
            (p_base, pa),
            (γ .* pa, p_base),
        ]
    else
        pa = _call_param_sampler(sampler, rng, p_base; scale_mult, wide)
        pb = _call_param_sampler(sampler, rng, p_base; scale_mult, wide)
        legs = Tuple{Vector{ComplexF64}, Vector{ComplexF64}}[
            (p_base, pa),
            (pa, pb),
            (pb, p_base),
        ]
    end
    return _PetalLoop(id, legs, 1, 0, Int[], 0)
end

# Called with the scheduler lock held. Give the first loop priority. Once it
# has grown the fiber, use an otherwise idle worker to open a second loop.
# Both cursors see new orbits, but each visits each orbit at most once.
function _next_petal!(petals, norb, round_start, p_base, opts, rng, homogeneous_p)
    for petal in petals
        petal.next_oid <= norb && return petal
    end
    if length(petals) == 1 && first(petals).inflight > 0 && norb > round_start
        # A productive loop resets the scale for the next draw. Do not start
        # speculative loops during a run of cycles with no new solutions.
        petal = _make_petal(first(petals).id + 1, p_base, opts, rng, homogeneous_p, 0)
        push!(petals, petal)
        return petal
    end
    return nothing
end

function _finish_petals!(G, petals, stats, record_permutations)
    pool = G.nodes[1].pool
    norb = _pool_norbits(pool)
    # Attribute discoveries in loop order even if batches finished out of order.
    # Only the second loop can overlap, and only after the first made progress.
    for petal in petals
        stats.completed_cycles += 1
        if record_permutations && petal.n_ok == norb && length(petal.perm) == norb &&
                isperm(petal.perm)
            push!(G.petal_perms, copy(petal.perm))
        end
        added = any(==(petal.id), @view pool.discovered_via[(G.round_start_best_orbits + 1):norb])
        stats.stagnant_cycles = added ? 0 : stats.stagnant_cycles + 1
        push!(stats.solutions, norb)
    end
    G.round_start_best_orbits = norb
    return nothing
end

Base.@nospecializeinfer @noinline function _run_petal_loop!(
        @nospecialize(workers::Vector{<:_MonodromyWorker}),
        G::MonodromyGraph,
        @nospecialize(F_core),
        @nospecialize(opts::MonodromyOptions),
        rng::Random.Xoshiro,
        p_base::Vector{ComplexF64},
        stats::MonodromyStatistics,
        t_start::Float64,
        @nospecialize(progress), @nospecialize(monitor),
    )
    hub_pool = G.nodes[1].pool
    lk = ReentrantLock()
    cond = Threads.Condition(lk)
    petals = if isnothing(progress) || isnothing(progress.petals)
        [_make_petal(1, p_base, opts, rng, G.homogeneous_p, 0)]
    else
        progress.petals::Vector{_PetalLoop}
    end
    done = Ref(false)
    status = Ref(:heuristic_stop)
    total_inflight = Ref(0)

    function stop!(err)
        caught = opts.catch_interrupt && only_interrupt(err)
        lock(lk) do
            caught && !done[] && (status[] = :interrupted)
            done[] = true
            notify(cond; all = true)
        end
        caught
    end

    function petal_worker!(w::_MonodromyWorker)
        matched_oids = zeros(Int, BATCH_CHUNK)
        unmatched_idx = Int[]
        preps = _PreparedCandidate[]
        batch = _ChunkStarts()
        cur_pts, cur_oids = batch.points, batch.ids
        scale_snap = Float64[]
        try
            while true
                pet = nothing
                lock(lk)
                try
                    while true
                        done[] && return nothing
                        stop_sym, _ = _check_stop_conditions(G, opts, stats, t_start)
                        if stop_sym !== nothing
                            status[] = stop_sym; done[] = true
                            notify(cond; all = true); return nothing
                        end
                        if _checkpoint_due(progress)
                            if total_inflight[] > 0
                                wait(cond)
                                continue
                            end
                            _save_discovery!(progress, petals)
                        end
                        norb = _pool_norbits(hub_pool)
                        found_p = _next_petal!(
                            petals, norb, G.round_start_best_orbits,
                            p_base, opts, rng, G.homogeneous_p
                        )
                        if found_p !== nothing
                            pet = found_p
                            lo = pet.next_oid
                            # Share a short second queue across the remaining workers.
                            chunk = BATCH_CHUNK
                            if pet !== first(petals)
                                free = length(workers) - total_inflight[]
                                chunk = clamp(cld(norb - lo + 1, free), BATCH_W, BATCH_CHUNK)
                            end
                            hi = min(norb, lo + chunk - 1)
                            pet.next_oid = hi + 1
                            pet.inflight += 1
                            total_inflight[] += 1
                            empty!(cur_oids)
                            append!(cur_oids, lo:hi)
                            _load_starts!(batch, hub_pool)
                            break
                        end
                        if total_inflight[] > 0
                            wait(cond)
                            continue
                        end
                        # Both queues are empty and all their results have been committed.
                        _save_discovery!(progress, petals)
                        _finish_petals!(G, petals, stats, opts.record_permutations)
                        if _target_reached(G, opts) != 0
                            status[] = :complete; done[] = true
                            notify(cond; all = true); return nothing
                        end
                        stop = stats.stagnant_cycles >= opts.max_loops_no_progress &&
                            length(hub_pool.points) >= opts.min_solutions
                        if !_wide_round!(G, opts, stats, p_base, stop) && stop
                            status[] = :heuristic_stop; done[] = true
                            notify(cond; all = true); return nothing
                        end
                        empty!(petals)
                        push!(
                            petals, _make_petal(
                                stats.completed_cycles + 1, p_base, opts, rng,
                                G.homogeneous_p, stats.stagnant_cycles, G.wide_rounds > 0
                            )
                        )
                        notify(cond; all = true)
                    end
                finally
                    unlock(lk)
                end

                # Track all legs of the petal completely UNLOCKED
                t_tr0 = time()
                pet_u = pet::_PetalLoop
                n_legs = length(pet_u.legs)
                legs_tracked = 0
                legs_failed = 0
                for li in 1:n_legs
                    isempty(cur_pts) && break
                    p_src, p_dst = pet_u.legs[li]
                    m_leg = _worker_track_chunk!(w, cur_pts, p_src, p_dst, false)
                    legs_tracked += m_leg
                    if !isnothing(opts.failure_log)
                        for k in 1:m_leg
                            is_success(w.sink.results[k]) && continue
                            _log_failure(
                                opts.failure_log, opts.seed, w, :petal, pet_u.id,
                                li, false, cur_oids, cur_pts, p_src, p_dst, k, :tracking
                            )
                        end
                    end
                    if li < n_legs
                        # Compact successes in order. Copy out of the sink
                        # before the next leg reuses its endpoint buffers.
                        kept = 0
                        for k in 1:m_leg
                            r = w.sink.results[k]
                            if is_success(r)
                                kept += 1
                                copyto!(cur_pts[kept], r.x)
                                cur_oids[kept] = cur_oids[k]
                            else
                                legs_failed += 1
                            end
                        end
                        resize!(cur_pts, kept)
                        resize!(cur_oids, kept)
                    end
                end
                w.track_secs += time() - t_tr0

                # Deduplicate final-leg arrivals at hub `hub_pool`
                t_dd0 = time()
                local snapshot
                m_end = length(cur_pts)
                _, fast_hits, end_fail, scale_init_snap = _fast_match_batch!(
                    matched_oids, unmatched_idx, scale_snap, G.nodes[1],
                    w.sink.results, m_end, opts.comparison, w.lift_ctx
                )
                legs_failed += end_fail

                n_unm = length(unmatched_idx)
                resize!(preps, n_unm)
                if n_unm > 0
                    for idx in 1:n_unm
                        k = unmatched_idx[idx]
                        r = w.sink.results[k]
                        preps[idx] = _prepare_candidate(
                            hub_pool.mode, hub_pool.cert_level, hub_pool.auto_escalate_arb,
                            hub_pool.real_system, scale_snap, scale_init_snap,
                            w.cc, w.dc, r.x, r.x_ext, hub_pool.p; pre_refined = true,
                        )
                        if !preps[idx].ok && !isnothing(opts.failure_log)
                            _log_failure(
                                opts.failure_log, opts.seed, w, :petal, pet_u.id,
                                n_legs, false, cur_oids, cur_pts, pet_u.legs[end]...,
                                k, _failure_stage(preps[idx], r)
                            )
                        end
                    end
                end

                lock(lk)
                try
                    pet_u.inflight -= 1
                    total_inflight[] -= 1
                    stats.tracked_paths += legs_tracked
                    stats.tracking_failures += legs_failed
                    stats.duplicate_fast_hits += fast_hits
                    lock(hub_pool.lock)
                    try
                        M_before = _pool_norbits(hub_pool)
                        C_k = 0
                        R_k = 0
                        for k in 1:m_end
                            oid_dst = matched_oids[k]
                            oid_dst > 0 || continue
                            C_k += 1
                            if oid_dst != cur_oids[k] # exclude fixed points in petal Schnabel
                                R_k += 1
                            end
                            opts.record_permutations && _record_petal_perm!(pet_u, cur_oids[k], oid_dst)
                        end
                        for idx in 1:n_unm
                            k = unmatched_idx[idx]
                            prep = preps[idx]
                            verdict, oid_dst = _commit_prepared!(
                                hub_pool, prep, pet_u.id, stats, w.cc, w.cand_buf, opts.comparison, w.lift_ctx
                            )
                            verdict === :rejected && continue
                            C_k += 1
                            if verdict === :duplicate
                                oid_dst != cur_oids[k] && (R_k += 1)
                            else
                                _save_arrival!(hub_pool, oid_dst, cur_pts[k], w.sink.results[k])
                                if opts.symmetry !== nothing
                                    _, kc_sym, ac_sym = _close_orbit!(
                                        hub_pool, oid_dst,
                                        opts.symmetry, F_core, w.cc, w.dc, w.cand_buf, w.lift_ctx
                                    )
                                    stats.krawczyk_certifications += kc_sym
                                    stats.arb_escalations += ac_sym
                                end
                            end
                            opts.record_permutations && _record_petal_perm!(pet_u, cur_oids[k], oid_dst)
                        end
                        cur_orbs = _pool_norbits(hub_pool)
                        cur_sols = length(hub_pool.points)
                        _record_schnabel_estimate!(G.schnabel, stats, M_before - 1, C_k, R_k, 0, cur_orbs, cur_sols)
                    finally
                        unlock(hub_pool.lock)
                    end
                    if _stop_at_target(G, opts) != 0
                        status[] = :complete
                        done[] = true
                    end
                    snapshot = _discovery_snapshot_ui(monitor, G, opts, stats, progress)
                    notify(cond; all = true)
                finally
                    unlock(lk)
                end
                _publish_discovery!(monitor, snapshot)
                w.dedup_secs += time() - t_dd0
                opts.catch_interrupt && yield()
            end
        catch err
            stop!(err) || rethrow()
            nothing
        end
    end

    if opts.catch_interrupt
        _launch_interruptible(petal_worker!, () -> stop!(InterruptException()), workers)
    else
        _launch_workers(petal_worker!, workers)
    end
    status[] === :interrupted || _save_discovery!(progress, petals)
    (1, status[])
end

Base.@nospecializeinfer @noinline _init_failure_log_pos(log, arc::Bool) =
    _init_failure_log(log; arc)

# Main entry point for WP-M2 multi-edge SIMD scheduler (and `:petal` mode).
Base.@nospecializeinfer @noinline function _run_monodromy_loop!(
        G::MonodromyGraph,
        @nospecialize(F_core),
        @nospecialize(opts::MonodromyOptions),
        rng::Random.Xoshiro,
        p_base::Vector{ComplexF64},
        stats::MonodromyStatistics,
        t_start::Float64;
        eff_workers::Int,
        plan::Union{Nothing, TornPlan} = nothing,
        @nospecialize(trace_hook = nothing),
        @nospecialize(trace_rng = nothing),
        @nospecialize(checkpoint_system = F_core),
        @nospecialize(checkpoint_context = nothing),
        @nospecialize(H_template::Union{Nothing, AbstractHomotopy} = nothing),
    )
    isnothing(opts.failure_log) || Base.inferencebarrier(_init_failure_log_pos)(opts.failure_log, _arc_mode(opts.graph))
    opts_fast = _monodromy_tracker_options(opts)
    opts_strict = _monodromy_strict_options(opts)
    need_cert = G.pool_mode === :certified
    workers = _make_monodromy_workers(
        F_core, p_base, opts_fast, opts_strict,
        need_cert, eff_workers, plan, opts.symmetry !== nothing;
        H_template, seed = opts.seed, comparison = opts.comparison,
        arc = _arc_mode(opts.graph)
    )

    t_run0 = time()
    _, G.round_start_best_orbits, G.round_start_best_sols = _best_active_node(G)
    progress = _discovery_progress(G, opts, checkpoint_system, rng, stats, workers, trace_rng, checkpoint_context)
    monitor = _discovery_monitor()
    _publish_discovery!(monitor, _discovery_snapshot_ui(monitor, G, opts, stats, progress; force = true))
    if G.graph_kind === :petal
        win_nid, status = Base.inferencebarrier(_run_petal_loop!)(
            workers, G, F_core, opts, rng,
            p_base, stats, t_start, progress, monitor
        )::Tuple{Int, Symbol}
        trace_err = NaN
    else
        sched = _SchedulerState(G, opts, rng, p_base, stats, t_start; trace_hook)
        run!(wk) = _worker_graph_loop!(wk, sched, F_core, progress, monitor)
        if opts.catch_interrupt
            _launch_interruptible(run!, () -> _stop_scheduler!(sched, InterruptException()), workers)
        else
            _launch_workers(run!, workers)
        end
        sched.status === :interrupted || _save_discovery!(progress)
        win_nid = _keeps_base(G) ? 1 : sched.winning_nid == 0 ? first(_best_active_node(G)) : sched.winning_nid
        status = sched.status
        trace_err = sched.trace_err
    end
    _publish_discovery!(monitor, _discovery_snapshot_ui(monitor, G, opts, stats, progress; force = true); force = true)
    wall_run = time() - t_run0
    @debug "monodromy_graph" graph = G
    # Attribute wall time proportionally between tracking and dedup based on worker CPU sum
    sum_tr = sum(w -> w.track_secs, workers)
    sum_dd = sum(w -> w.dedup_secs, workers)
    denom = sum_tr + sum_dd
    if denom > 0.0
        stats.seconds[:track] += wall_run * (sum_tr / denom)
        stats.seconds[:dedup] += wall_run * (sum_dd / denom)
    else
        stats.seconds[:track] += wall_run
    end
    (win_nid, status, trace_err)
end
