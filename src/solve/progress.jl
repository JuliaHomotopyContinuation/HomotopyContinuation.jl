# Solver observers share the terminal renderer with numerical decomposition.
# Only the outermost call emits start/finish events. Worker tasks receive a
# counter explicitly because Julia task-local storage is not inherited.
function _finish_solver_progress(R::SolveResult)
    cert = R.certification
    _progress(:finish; status = is_complete(R) ? :complete : :incomplete,
        paths = length(R.records), regular = nregular(R), singular = nsingular(R),
        infinite = nat_infinity(R), failed = nfailed(R), excess = nexcess_solutions(R),
        distinct = length(solutions(R)), retracked = sum(R.retracked),
        conflicts = length(R.conflicts), unsure = length(R.unsure), unconfirmed = nunconfirmed(R),
        certified = isnothing(cert) ? nothing : ndistinct_certified(cert))
    R
end

function _finish_solver_progress(C::Union{CertificationResult,CertificationSummary})
    _progress(:finish; status = :finished, certified = ncertified(C))
    C
end

function _finish_solver_progress(rs::AbstractVector)
    _progress(:finish; status = :finished, outputs = length(rs))
    rs
end

function _finish_solver_progress(R::MonodromyResult)
    s = R.statistics
    _progress(:finish; R.status, solutions = nsolutions(R), orbits = norbits(R),
        paths = s.tracked_paths, cycles = s.completed_cycles, failures = s.tracking_failures,
        R.trace_error, certified = isnothing(R.certification) ? nothing :
            ndistinct_certified(R.certification))
    R
end

struct _PathProgress
    observer::_ProgressObserver
    stage::Symbol
    total::Int
    done::Threads.Atomic{Int}
    lock::ReentrantLock
    reported::Base.RefValue{Int}
end

function _path_progress(stage, total)
    observer = _observer()
    (isnothing(observer) || observer.mode === :monodromy || total <= 1 ||
        (stage === :certification && observer.mode !== :solve) ||
        observer.estimate.scope === :leg) && return nothing
    _PathProgress(observer, stage, total, Threads.Atomic{Int}(0), ReentrantLock(), Ref(0))
end

_advance_paths!(::Nothing, n = 1) = nothing
Base.@nospecializeinfer @noinline function _advance_paths_active!(c::_PathProgress, n::Int)
    n > 0 || return
    old = Threads.atomic_add!(c.done, n)
    # Bound callback volume and serialize observations in completion order.
    step = max(1, cld(c.total, 500))
    div(old, step) == div(old+n, step) && return
    trylock(c.lock) || return
    try
        done = c.done[]
        c.reported[] < done < c.total || return
        c.reported[] = done
        _emit_progress(c.observer, :batch; stage = c.stage, done, total = c.total, leg = 1, legs = 1)
    finally
        unlock(c.lock)
    end
end
_advance_paths!(c::_PathProgress, n = 1) = Base.inferencebarrier(_advance_paths_active!)(c, Int(n))

function _solve_stage(stage, total)
    _observing(:solve) && _progress(:stage; stage, total)
    nothing
end

# Capture a coherent snapshot under the scheduler lock. Deliver it outside
# that lock. Never pass mutable graph state to a user callback.
mutable struct _DiscoveryMonitor
    observer::_ProgressObserver
    lock::ReentrantLock
    sampled::UInt64
    last_paths::Int
end
_discovery_monitor() = _observing(:monodromy) ?
    _DiscoveryMonitor(_observer(), ReentrantLock(), 0, -1) : nothing

Base.@nospecializeinfer @noinline function _discovery_snapshot_ui_active(
        m::_DiscoveryMonitor, @nospecialize(G), @nospecialize(opts), @nospecialize(stats),
        @nospecialize(progress), force::Bool)
    now = time_ns()
    force || now - m.sampled >= 50_000_000 || return nothing
    m.sampled = now
    _, orbits, solutions = _best_active_node(G)
    (; solutions, orbits, opts.expected, opts.expected_orbits, graph = G.graph_kind,
        nodes = length(G.active_node_ids), paths = stats.tracked_paths,
        cycles = stats.completed_cycles, stagnant = stats.stagnant_cycles,
        limit = opts.max_loops_no_progress, failures = stats.tracking_failures,
        repairs = stats.jump_collisions_repaired, estimate = stats.estimated_solutions,
        saved = isnothing(progress) ? 0 : progress.writes[],
        reused = !isnothing(progress) && progress.resumed)
end

Base.@nospecializeinfer function _discovery_snapshot_ui(@nospecialize(m), @nospecialize(G),
        @nospecialize(opts), @nospecialize(stats), @nospecialize(progress); force::Bool = false)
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

function _update_solver_panel!(p, e, width)
    if e.kind === :plan
        p.stage = "PATHS"
        p.layer = "$(_label(e.homotopy))   " * _quantity(e.paths, "path") *
            "   " * _quantity(e.workers, "worker")
        p.activity = p.detail = ""
        return p.layer
    elseif e.kind === :stage
        p.stage = uppercase(_label(e.stage))
        p.activity = _label(e.stage) * "   " * _quantity(e.total, "path")
        p.detail = ""
        return p.activity
    elseif e.kind === :batch
        p.stage = uppercase(_label(e.stage))
        if e.done == 0
            p.phase_start = e.elapsed
        end
        p.activity = _meter(e.done, e.total, width-23) * " paths"
        p.detail = _throughput(e.done, e.elapsed - p.phase_start, "paths")
        if e.total > 0 && width >= 45
            p.activity *= "   $(_progress_units(e.done, e.total, 100))%"
        end
        return e.done == e.total ? "$(_label(e.stage))   $(e.done)/$(e.total)" : ""
    elseif e.kind === :discovery
        if p.stage != "DISCOVERY"
            p.phase_start = e.elapsed
            p.phase_paths = e.paths
        end
        p.stage = "DISCOVERY"
        p.saved, p.reused = e.saved, Int(e.reused)
        by_orbit = !isnothing(e.expected_orbits)
        current, target = by_orbit ? (e.orbits, e.expected_orbits) : (e.solutions, e.expected)
        label = by_orbit ? "Orbits" : "Solutions"
        p.layer = if isnothing(target)
            est = isfinite(e.estimate) ? "   estimate $(round(e.estimate; sigdigits = 4))" : ""
            "$label   $current$est"
        else
            "$label   " * _meter(current, target, width-32)
        end
        p.activity = "$(e.graph)   " * _quantity(e.nodes, "node") * "   " *
            _quantity(e.paths, "path leg") * "   " * _quantity(e.cycles, "cycle")
        p.detail = "No growth   $(e.stagnant)/$(e.limit)   $(e.failures) failed   $(e.repairs) repaired"
        p.preview = _throughput(e.paths - p.phase_paths, e.elapsed - p.phase_start, "path legs")
        return p.layer * "   " * p.activity
    elseif e.kind === :finish
        p.layer = p.activity = p.detail = ""
        p.stage = "RESULT"
        empty!(p.completed)
        if e.status === :finished && haskey(e, :certified)
            p.summary = "Finished   $(e.certified) certified"
            return p.summary
        end
        if haskey(e, :outputs)
            p.summary = "Finished   " * _quantity(e.outputs, "result")
            return p.summary
        end
        p.warning = e.status !== :complete
        if p.mode === :solve
            push!(p.completed, "$(e.regular) regular   $(e.singular) singular   $(e.infinite) at infinity   $(e.failed) failed")
            push!(p.completed, "$(e.retracked) retracked   $(e.conflicts) conflicts   $(e.unsure) unsure")
            e.excess + e.unconfirmed > 0 && push!(p.completed, "$(e.excess) excess   $(e.unconfirmed) unconfirmed")
            p.warning |= e.failed + e.unconfirmed > 0
            count = _quantity(e.distinct, "distinct regular solution")
        else
            push!(p.completed, _quantity(e.paths, "path leg") * "   " *
                _quantity(e.cycles, "cycle") * "   $(e.failures) failed")
            isfinite(e.trace_error) && push!(p.completed, "Trace error   $(round(e.trace_error; sigdigits = 3))")
            count = _quantity(e.solutions, "solution") * "   " * _quantity(e.orbits, "orbit")
        end
        p.summary = uppercase(_label(e.status)) * "   " * count
        isnothing(e.certified) || (p.summary *= "   $(e.certified) certified")
        return join([p.completed; p.summary; _counts(p)], "   ")
    end
    ""
end

function _throughput(done, elapsed, unit)
    elapsed >= 0.1 && done > 0 || return ""
    rate = done / elapsed
    value = rate < 10 ? round(rate; digits = 1) :
        rate >= typemax(Int) ? round(rate; sigdigits = 4) : round(Int, rate)
    "Average   $value $unit/s"
end
