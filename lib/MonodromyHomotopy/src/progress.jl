# Monodromy progress monitoring and completion hooks (extends Core progress engine).

function _finish_solver_progress(R::MonodromyResult)
    s = R.statistics
    _progress(
        :finish; R.status, solutions = nsolutions(R), orbits = norbits(R),
        paths = s.tracked_paths, cycles = s.completed_cycles, failures = s.tracking_failures,
        R.trace_error, estimate = s.estimated_solutions,
        current_loop = _solutions_current_loop(s, norbits(R)), last_loop = _solutions_last_loop(s),
        no_change = _loops_no_change(s, norbits(R)),
        certified = isnothing(R.certification) ? nothing : ndistinct_certified(R.certification)
    )
    return R
end

# Capture a coherent snapshot under the scheduler lock. Deliver it outside
# that lock. Never pass mutable graph state to a user callback.
mutable struct _DiscoveryMonitor{O <: _ProgressObserver}
    observer::O
    lock::ReentrantLock
    sampled::UInt64
    last_paths::Int
end
function _discovery_monitor()
    _observing(:monodromy) || return nothing
    obs = _observer()
    return obs isa _ProgressObserver ? _DiscoveryMonitor(obs, ReentrantLock(), UInt64(0), -1) : nothing
end

Base.@nospecializeinfer @noinline function _discovery_snapshot_ui_active(
        m::_DiscoveryMonitor, @nospecialize(G), @nospecialize(opts), @nospecialize(stats),
        @nospecialize(progress), force::Bool
    )
    now = time_ns()
    force || now - m.sampled >= 50_000_000 || return nothing
    m.sampled = now
    _, orbits, solutions = _best_active_node(G)
    (;
        solutions, orbits, opts.expected, opts.expected_orbits, graph = G.graph_kind,
        nodes = length(G.active_node_ids), paths = stats.tracked_paths,
        cycles = stats.completed_cycles, stagnant = stats.stagnant_cycles,
        limit = opts.max_loops_no_progress, failures = stats.tracking_failures,
        repairs = stats.jump_collisions_repaired, estimate = stats.estimated_solutions,
        current_loop = _solutions_current_loop(stats, orbits),
        last_loop = _solutions_last_loop(stats), no_change = _loops_no_change(stats, orbits),
        saved = isnothing(progress) ? 0 : progress.writes[],
        reused = !isnothing(progress) && progress.resumed,
    )
end

Base.@nospecializeinfer function _discovery_snapshot_ui(
        @nospecialize(m), @nospecialize(G),
        @nospecialize(opts), @nospecialize(stats), @nospecialize(progress); force::Bool = false
    )
    isnothing(m) && return nothing
    Base.inferencebarrier(_discovery_snapshot_ui_active)(m::_DiscoveryMonitor, G, opts, stats, progress, force)
end

Base.@nospecializeinfer @noinline function _publish_discovery_active!(m::_DiscoveryMonitor, @nospecialize(snapshot), force::Bool)
    lock(m.lock) do
        !force && snapshot.paths <= m.last_paths && return
        m.last_paths = snapshot.paths
        _emit_progress(m.observer, :discovery; snapshot...)
    end
end

Base.@nospecializeinfer function _publish_discovery!(@nospecialize(m), @nospecialize(snapshot); force::Bool = false)
    isnothing(snapshot) && return nothing
    Base.inferencebarrier(_publish_discovery_active!)(m::_DiscoveryMonitor, snapshot, force)
end
