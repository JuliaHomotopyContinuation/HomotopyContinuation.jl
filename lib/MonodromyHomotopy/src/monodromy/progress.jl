# Monodromy progress mode & live discovery monitor.

function _finish_monodromy_progress(R::MonodromyResult)
    s = R.statistics
    Progress.emit(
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
mutable struct _DiscoveryMonitor{O <: Progress.Observer}
    observer::O
    lock::ReentrantLock
    sampled::UInt64
    last_paths::Int
end
function _discovery_monitor()
    Progress.observing(:monodromy) || return nothing
    obs = Progress.observer()
    return obs isa Progress.Observer ? _DiscoveryMonitor(obs, ReentrantLock(), UInt64(0), -1) : nothing
end

Base.@nospecializeinfer @noinline function _discovery_snapshot_ui_active(
        m::_DiscoveryMonitor, @nospecialize(G), @nospecialize(opts), @nospecialize(stats),
        @nospecialize(progress), force::Bool
    )
    now = time_ns()
    force || now - m.sampled >= 50_000_000 || return nothing
    m.sampled = now
    _, orbs, sols = _best_active_node(G)
    (;
        solutions = sols, orbits = orbs, opts.expected, opts.expected_orbits, graph = G.graph_kind,
        nodes = length(G.active_node_ids), paths = stats.tracked_paths,
        cycles = stats.completed_cycles, stagnant = stats.stagnant_cycles,
        limit = opts.max_loops_no_progress, failures = stats.tracking_failures,
        repairs = stats.jump_collisions_repaired, estimate = stats.estimated_solutions,
        current_loop = _solutions_current_loop(stats, orbs),
        last_loop = _solutions_last_loop(stats), no_change = _loops_no_change(stats, orbs),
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
        Progress.emit_to(m.observer, :discovery; snapshot...)
    end
end

Base.@nospecializeinfer function _publish_discovery!(@nospecialize(m), @nospecialize(snapshot); force::Bool = false)
    isnothing(snapshot) && return nothing
    Base.inferencebarrier(_publish_discovery_active!)(m::_DiscoveryMonitor, snapshot, force)
end

# The monodromy counter line: v2's open counter of solutions.
function _monodromy_head(p, e)
    d = p.discovery
    f = p.final
    sols = f !== nothing ? f.solutions : d === nothing ? 0 : d.solutions
    orbs = f !== nothing ? f.orbits : d === nothing ? 0 : d.orbits
    label = orbs != sols ? "Solutions (modulo group action) found: $orbs" : "Solutions found: $sols"
    return (label, "Time: " * Progress.v2_time(e.elapsed))
end

function _monodromy_values(p)
    d = p.discovery
    f = p.final
    src = f !== nothing ? f : d
    vals = Pair{String, String}[]
    src === nothing && return Progress.extra_values!(vals, p)
    push!(vals, "tracked paths" => string(src.paths))
    push!(vals, "solutions in current (last) loop" => "$(src.current_loop) ($(src.last_loop))")
    push!(vals, "generated loops (no change)" => "$(src.cycles) ($(src.no_change))")
    # Information that v2 did not have.
    est = src.estimate
    isfinite(est) && push!(vals, "estimated number of solutions" => string(round(est; digits = 1)))
    src.failures > 0 && push!(vals, "failed paths" => string(src.failures))
    if f !== nothing
        f.certified === nothing || push!(vals, "certified solutions" => string(f.certified))
        isfinite(f.trace_error) &&
            push!(vals, "trace error" => string(round(f.trace_error; sigdigits = 3)))
    end
    return Progress.extra_values!(vals, p)
end

function _update_monodromy_panel!(p, e)
    k = e.kind
    if k === :discovery
        p.discovery = e
        isempty(p.homotopy) && (p.homotopy = Progress.label(e.graph))
        p.saved, p.reused = e.saved, Int(e.reused)
        return first(_monodromy_head(p, e)) * "   " *
            Progress.log(_monodromy_values(p))
    elseif k === :retry
        p.retries += 1
        return "Retry: " * Progress.label(e.action)
    elseif k === :finish
        p.finished = true
        p.final = e
        return first(_monodromy_head(p, e)) * "   " *
            Progress.log(_monodromy_values(p))
    end
    return ""
end

function _monodromy_lines!(add, p, e)
    final = p.finished
    label, timing = _monodromy_head(p, e)
    add(label * "    " * timing, final ? "32" : "1")
    Progress.values!(add, _monodromy_values(p))
    return if final && p.final.status in (:invalid_start, :failed)
        add("No valid start solution", "1;33")
    end
end

struct _MonodromyProgress <: Progress.Mode end
function _register_monodromy_progress_modes!()
    Progress.register_mode!(:monodromy, _MonodromyProgress())
    return nothing
end

Progress.finish(::_MonodromyProgress, ::Symbol, D) = _finish_monodromy_progress(D)
Progress.stage(::_MonodromyProgress, p) = p.finished ? "done" : "finding solutions"
Progress.update_panel!(::_MonodromyProgress, p, e, ::Int) = _update_monodromy_panel!(p, e)
Progress.render_lines!(::_MonodromyProgress, add, p, e, ::Int) = _monodromy_lines!(add, p, e)
