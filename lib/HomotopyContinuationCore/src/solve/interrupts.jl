# Only the outer public solve enables recovery. Nested stages must still
# return in the original coordinates and must never publish an intermediate
# fiber as a target solution.
mutable struct _InterruptScope
    stopped::Bool
end

_only_interrupt(err) = err isa InterruptException
_only_interrupt(e::CompositeException) = !isempty(e.exceptions) && all(_only_interrupt, e.exceptions)
function _only_interrupt(e::TaskFailedException)
    exceptions = Base.current_exceptions(e.task; backtrace = false)
    return !isempty(exceptions) && all(item -> _only_interrupt(item.exception), exceptions)
end

Base.@nospecializeinfer @noinline function _catch_interrupt_active(scope::_InterruptScope, @nospecialize(err))::Bool
    _only_interrupt(err) || return false
    scope.stopped && return false  # A second interrupt aborts recovery.
    scope.stopped = true
end

function _catch_interrupt(@nospecialize(err))
    scope = get(task_local_storage(), _InterruptScope, nothing)
    isnothing(scope) && return false
    return Base.inferencebarrier(_catch_interrupt_active)(scope::_InterruptScope, err)::Bool
end

_stopped(R::Result) = with_fields(R; stopped = true)

Base.@nospecializeinfer function _with_interrupt_scope(@nospecialize(f), @nospecialize(fallback), enabled::Bool)
    if !enabled
        # A nested solve can rebuild its result after scaling or tearing.
        # Preserve the outer interrupt flag through these transformations.
        R = f()
        outer = get(task_local_storage(), _InterruptScope, nothing)
        return outer isa _InterruptScope && outer.stopped && R isa Result ? _stopped(R) : R
    end
    tls = task_local_storage()
    has_old = haskey(tls, _InterruptScope)
    old = has_old ? tls[_InterruptScope] : nothing
    scope = _InterruptScope(false)
    tls[_InterruptScope] = scope
    R = try
        try
            f()
        catch err
            _catch_interrupt(err) || rethrow()
            # There is no target data yet, e.g. during construction of a start system.
            fallback()
        end
    finally
        has_old ? (tls[_InterruptScope] = old) : delete!(tls, _InterruptScope)
    end
    return scope.stopped && R isa Result ? _stopped(R) : R
end

Base.@nospecializeinfer function _with_interrupt_recovery(
        @nospecialize(f), enabled::Bool, targets::SolveTargets.T,
        @nospecialize(expected)
    )
    return _with_interrupt_scope(
        f, () -> _empty_solve_result(targets, CertifyMode.None, nothing; expected), enabled
    )
end

function _partial_solve(
        records, n, F_t, q, csys, targets::SolveTargets.T, expected, endgame,
        level::CertifyMode.T, rtol, seconds
    )
    # A successful track to the endgame boundary is not a target endpoint.
    # Preserve the start indices, including holes left by parallel tasks.
    for i in eachindex(records)
        if isassigned(records, i)
            r = records[i]
            if isnothing(endgame)
                !is_nonsingular(r) && continue
                any(a -> is_success(a) && isone(a.t) && a.x == r.x, r.attempts) && continue
            elseif !isnothing(r.endgame) && r.endgame.kind === r.kind &&
                    r.x == r.endgame.x && is_nonsingular(r) == (r.kind === :regular)
                continue
            end
        end
        records[i] = PathResult(
            i, :interrupted, fill(ComplexF64(NaN), n), 0,
            TrackerResult[], :none, :interrupted, 0, 0, nothing
        )
    end
    ok = findall(is_nonsingular, records)
    groups = singular_clusters!(records, rtol)
    unsure = Int[]
    conflicts = Vector{Int}[]
    C = if level === CertifyMode.None
        append!(conflicts, clusters([r.x for r in records], ok; rtol))
        nothing
    else
        # The interrupt can occur in the middle of certification. Recheck
        # retained endpoints with a fresh cache and no worker callbacks.
        cache = CertifyCache(worker_system(csys))
        certs = SolutionCertificate[]
        lvl_sym = _to_symbol(level)
        for i in ok
            r = records[i]
            x = isnothing(r.x_ext) ? r.x : r.x_ext
            push!(certs, certify_endpoint!(cache, x, q, length(certs) + 1; level = lvl_sym))
        end
        C = CertificationResult(certs, distinct_classes(certs)...)
        _reconcile_cert_conflicts!(conflicts, unsure, C, ok, records, endgame, level, rtol)
        C
    end
    if F_t isa SquaredSystem
        conflicts, unsure, C, groups = _filter_excess_solutions!(
            records, conflicts, unsure, C, groups, F_t.original, q
        )
    end
    return Result(
        records, conflicts, unsure, expected, Int[], seconds, C, endgame,
        groups, :none, _to_symbol(targets), true
    )
end
