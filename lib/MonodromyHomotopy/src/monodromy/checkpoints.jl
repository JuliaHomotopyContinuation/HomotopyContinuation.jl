# A snapshot is taken under the scheduler lock with all worker jobs committed.
# Omit workspaces, locks, callbacks and interpreted systems. Rebuild them on entry.
function _saved_fields(x, skip)
    fields = filter(f -> !(f in skip), fieldnames(typeof(x)))
    return NamedTuple{fields}(map(f -> getfield(x, f), fields))
end

function _restore_fields!(x, data)
    for (field, value) in pairs(data)
        setfield!(x, field, value)
    end
    return x
end

function _discovery_snapshot(s, petals)
    skip = isempty(s.G.bends) ? (:nodes, :F_cert, :bends) : (:nodes, :F_cert)
    isnothing(s.G.validation) && (skip = (skip..., :validation))
    isnothing(s.G.conjugate_orbits) && (skip = (skip..., :conjugate_orbits))
    s.G.wide_rounds == 0 && (skip = (skip..., :wide_rounds))
    graph = _saved_fields(s.G, skip)
    nodes = [
        (;
            node.id, node.p, node.active, node.incident_edges,
            pool = _saved_fields(node.pool, (:lock, :class_index, :index)),
        ) for node in s.G.nodes
    ]
    state = (; graph, nodes, s.stats, s.rng, s.trace_rng, workers = [w.rng for w in s.workers])
    # Keep the original format for a single loop and for non-petal graphs.
    if isnothing(petals) || length(petals) == 1
        return (; state..., petal = isnothing(petals) ? nothing : only(petals))
    end
    return (; state..., petals)
end

function _saved_petals(data)
    hasproperty(data, :petals) && return data.petals
    return isnothing(data.petal) ? nothing : [data.petal]
end

function _valid_discovery(data)
    if _arc_mesh(data.graph.graph_kind)
        hasproperty(data.graph, :bends) && length(data.graph.bends) == length(data.graph.edges) &&
            all(isfinite, data.graph.bends) || return false
    end
    for (i, node) in enumerate(data.nodes)
        pool = node.pool
        node.id == i && pool.p == node.p && pool.n == data.graph.n_core || return false
        count = length(pool.points)
        count == length(pool.estimates) == length(pool.point_to_orbit) || return false
        all(x -> length(x) == pool.n && all(isfinite, x), pool.points) || return false
        all(id -> 1 <= id <= count, pool.orbit_rep_point) || return false
        all(id -> 1 <= id <= length(pool.orbit_rep_point), pool.point_to_orbit) || return false
        if pool.mode === :certified
            count == length(pool.certs) || return false
            all(
                j -> is_certified(pool.certs[j]) ||
                    (!pool.auto_escalate_arb && is_converged(pool.estimates[j])), 1:count
            ) || return false
        else
            all(is_converged, pool.estimates) || return false
        end
    end
    all(
        e -> e.inflight_fwd == e.inflight_bwd == 0 &&
            !(-1 in e.fwd) && !(-1 in e.bwd), data.graph.edges
    ) || return false
    petals = _saved_petals(data)
    data.graph.graph_kind === :petal || return isnothing(petals)
    petals isa Vector{_PetalLoop} && 1 <= length(petals) <= 2 || return false
    length(data.nodes) == 1 || return false
    pool = only(data.nodes).pool
    norb = length(pool.orbit_rep_point)
    0 <= data.graph.round_start_best_orbits <= norb == length(pool.discovered_via) || return false
    for (i, p) in enumerate(petals)
        p.id == data.stats.completed_cycles + i && p.inflight == 0 || return false
        1 <= p.next_oid <= norb + 1 && 0 <= p.n_ok <= length(p.perm) < p.next_oid || return false
    end
    return true
end

Base.@nospecializeinfer @noinline function _discovery_progress_active(
        @nospecialize(G), @nospecialize(opts),
        @nospecialize(F), @nospecialize(rng), @nospecialize(stats), @nospecialize(workers),
        @nospecialize(trace_rng), @nospecialize(context)
    )
    skip = (
        :checkpoints, :checkpoint_interval, :stop_callback, :catch_interrupt,
        :timeout, :max_loops_no_progress, :failure_log,
    )
    opts.stopping === :rounds && (skip = (skip..., :stopping))
    opts.conjugation || (skip = (skip..., :conjugation))
    settings = _saved_fields(opts, _arc_mesh(opts.graph) ? skip : (skip..., :edges_per_pair))
    spec = (
        Checkpoints.content_hash(Slices.extract_modelkit_system(F)), context, settings,
        G.graph_kind, G.nodes[1].p, G.nodes[1].pool.points, length(workers),
    )
    # Older checkpoints can contain a two-leg loop chosen by numerical
    # sampling alone. Do not restore it if parameter scaling is unsafe.
    log, data = Checkpoints.open_rolling(
        opts.checkpoints, :monodromy_solve, spec,
        d -> d.graph.homogeneous_p == G.homogeneous_p && _valid_discovery(d)
    )
    if !isnothing(data)
        _restore_fields!(G, data.graph)
        D = _graph_distance_type(G)
        G.nodes = MonodromyNode{D}[
            (
                pool = _restore_fields!(FiberPool(node.pool.n, node.p; distance_type = D), node.pool);
                _rebuild_pool_index!(pool);
                MonodromyNode(node.id, node.p, pool, node.active, node.incident_edges)
            ) for node in data.nodes
        ]
        _restore_fields!(stats, _saved_fields(data.stats, ()))
        copy!(rng, data.rng)
        isnothing(trace_rng) || copy!(trace_rng, data.trace_rng)
        for (w, state) in zip(workers, data.workers)
            copy!(w.rng, state)
        end
    end
    (;
        log, G, stats, rng, workers, trace_rng, interval = opts.checkpoint_interval,
        resumed = !isnothing(data), writes = Ref(0),
        saved_at = Ref(time()), saved_paths = Ref(stats.tracked_paths),
        petals = isnothing(data) ? nothing : _saved_petals(data),
    )
end

Base.@nospecializeinfer function _discovery_progress(
        @nospecialize(G), @nospecialize(opts),
        @nospecialize(F), @nospecialize(rng), @nospecialize(stats), @nospecialize(workers),
        @nospecialize(trace_rng), @nospecialize(context)
    )
    isnothing(opts.checkpoints) && return nothing
    Base.inferencebarrier(_discovery_progress_active)(G, opts, F, rng, stats, workers, trace_rng, context)
end

_checkpoint_due(s) = !isnothing(s) && s.stats.tracked_paths != s.saved_paths[] &&
    time() - s.saved_at[] >= s.interval

Base.@nospecializeinfer @noinline function _save_discovery_active!(@nospecialize(s), @nospecialize(petals))
    Checkpoints.save_rolling!(s.log, _discovery_snapshot(s, petals), _valid_discovery)
    s.writes[] += 1
    s.saved_paths[] = s.stats.tracked_paths
    s.saved_at[] = time()
end

Base.@nospecializeinfer function _save_discovery!(@nospecialize(s), @nospecialize(petals = nothing))
    (isnothing(s) || s.saved_paths[] == s.stats.tracked_paths) && return nothing
    Base.inferencebarrier(_save_discovery_active!)(s, petals)
end

# The trace translations are expensive. Keep their results separate from the
# orbit partition so that a restart can recompute the trace verdicts.
Base.@nospecializeinfer @noinline function _trace_samples_active(
        @nospecialize(f), @nospecialize(store),
        @nospecialize(F), @nospecialize(points), @nospecialize(params), @nospecialize(mode),
        @nospecialize(seed), @nospecialize(workers), @nospecialize(tol), @nospecialize(revision), mirror::Bool
    )
    inputs = (Checkpoints.content_hash(Slices.extract_modelkit_system(F)), points, params, mode, seed, workers, tol)
    validate = (pair, _) -> length(pair) == 2 && length(pair[1]) == length(points) &&
        (isnothing(pair[2]) ? mirror && all(is_success, pair[1]) : length(pair[2]) == length(points))
    c = checkpoint!(_ -> f(), store, :trace_samples, inputs; validate, revision)
    Progress.emit(:checkpoint; stage = :trace_samples, c.source)
    checkpoint_value(c), c.id
end

Base.@nospecializeinfer function _trace_samples(
        @nospecialize(f), @nospecialize(store), @nospecialize(F),
        @nospecialize(points), @nospecialize(params), @nospecialize(mode), @nospecialize(seed),
        @nospecialize(workers), @nospecialize(tol), @nospecialize(revision); mirror::Bool = false
    )
    isnothing(store) && return (f(), nothing)
    Base.inferencebarrier(_trace_samples_active)(f, store, F, points, params, mode, seed, workers, tol, revision, mirror)
end

function _valid_partition(data)
    n = length(data.parent)
    anchor = get(data, :anchor, nothing)
    return (isnothing(anchor) || isempty(anchor) || (length(anchor) == n && isperm(anchor))) &&
        0 <= get(data, :orientation_paths, 0) <= 12n &&
        data.loops >= data.stagnant >= 0 && data.tracked_paths >= get(data, :samples, 2n) >= n &&
        all(i -> 1 <= data.parent[i] <= i, eachindex(data.parent))
end

Base.@nospecializeinfer @noinline function _resume_partition_active(
        @nospecialize(store), @nospecialize(trace_id),
        @nospecialize(parent), @nospecialize(rng), @nospecialize(workers), @nospecialize(pool),
        @nospecialize(anchor), samples::Int, @nospecialize(extra)
    )
    log, data = Checkpoints.open_rolling(
        store, :partition, trace_id,
        d -> length(d.parent) == length(parent) && _valid_partition(d) &&
            get(d, :samples, 2length(parent)) == samples &&
            isnothing(get(d, :anchor, nothing)) == isnothing(anchor)
    )
    isnothing(data) && return (log, 0, 0, samples, 0)
    Progress.emit(:checkpoint; stage = :partition, source = :reused)
    copyto!(parent, data.parent)
    isnothing(anchor) || append!(anchor, data.anchor)
    copy!(rng, data.rng)
    for (w, state) in zip(workers, data.workers)
        copy!(w.rng, state)
    end
    if !isnothing(pool)
        _restore_fields!(pool, data.pool)
        _rebuild_pool_index!(pool)
    end
    if !isnothing(extra) && hasproperty(data, :extra) && data.extra isa NamedTuple
        extra[] = data.extra
    end
    log, data.loops, data.stagnant, data.tracked_paths, get(data, :orientation_paths, 0)
end

Base.@nospecializeinfer function _resume_partition(
        @nospecialize(store), @nospecialize(trace_id),
        @nospecialize(parent), @nospecialize(rng), @nospecialize(workers = ()), @nospecialize(pool = nothing);
        @nospecialize(anchor = nothing), samples::Int = 2length(parent), @nospecialize(extra = nothing)
    )
    initial = (nothing, 0, 0, samples, 0)
    isnothing(store) && return initial
    Base.inferencebarrier(_resume_partition_active)(store, trace_id, parent, rng, workers, pool, anchor, samples, extra)
end

Base.@nospecializeinfer @noinline function _save_partition_active!(
        @nospecialize(log), @nospecialize(parent),
        @nospecialize(rng), loops::Int, stagnant::Int, tracked_paths::Int, @nospecialize(workers),
        @nospecialize(pool), @nospecialize(anchor), samples::Int, orientation_paths::Int, @nospecialize(extra)
    )
    value = (;
        parent, rng, loops, stagnant, tracked_paths, workers = [w.rng for w in workers],
        pool = isnothing(pool) ? nothing : _saved_fields(pool, (:lock, :class_index, :index)),
    )
    if !isnothing(anchor) || samples != 2length(parent)
        value = (; value..., anchor, samples)
    end
    # A rejected split can subsequently merge into one orbit. A restart
    # then needs the count even if it never reads the second trace again.
    orientation_paths > 0 && (value = (; value..., orientation_paths))
    isnothing(extra) || (value = (; value..., extra))
    Checkpoints.save_rolling!(log, value, _valid_partition)
    Progress.emit(:checkpoint; stage = :partition, source = :computed)
end

Base.@nospecializeinfer function _save_partition!(
        @nospecialize(log), @nospecialize(parent), @nospecialize(rng),
        loops::Int, stagnant::Int, tracked_paths::Int, @nospecialize(workers = ()), @nospecialize(pool = nothing);
        @nospecialize(anchor = nothing), samples::Int = 2length(parent), orientation_paths::Int = 0,
        @nospecialize(extra = nothing)
    )
    isnothing(log) && return nothing
    Base.inferencebarrier(_save_partition_active!)(
        log, parent, rng, loops, stagnant, tracked_paths,
        workers, pool, anchor, samples, orientation_paths, extra
    )
end
