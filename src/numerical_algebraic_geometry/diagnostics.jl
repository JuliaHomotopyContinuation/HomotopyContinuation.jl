export diagnose, RecoveryReport

"""
    diagnose(D)
    diagnose(run)
    diagnose(err)

Returns a [`RecoveryReport`](@ref) with the stages that were repeated or could not be resolved. The argument is a numerical irreducible decomposition,
the result of [`checkpointed_certify_paths`](@ref), or the error of a rejected checkpoint.

For every event the report contains the reason, the action, the outcome and the affected indices. For a decomposition `D`
the entry `report` is the index in `D.reports`. Note that the decomposition can be incomplete even if there are no events.
"""
function diagnose end

"""
    RecoveryReport

The result of [`diagnose`](@ref). It contains the vector `events` and the `status`, which is `:ok` if there are no events, `:recovered` if all problems
were resolved, and `:partial` or `:blocked` otherwise.
"""
struct RecoveryReport
    status::Symbol
    events::Vector{NamedTuple}
end

function _event!(
        events, stage, reason, action, outcome;
        report = nothing, dimension = nothing, leg = nothing, indices = Int[]
    )
    return push!(events, (; stage, report, dimension, leg, indices, reason, action, outcome))
end

function _recovery_report(events)
    status = any(e -> e.outcome === :blocked, events) ? :blocked :
        any(e -> e.outcome === :unresolved, events) ? :partial :
        isempty(events) ? :ok : :recovered
    return RecoveryReport(status, events)
end

function _path_events!(events, history, stage; kwargs...)
    for batch in history
        if batch.source === :repaired
            _event!(
                events, stage, :invalid_checkpoint, :recompute_batch, :accepted;
                leg = batch.leg, indices = batch.indices, kwargs...
            )
        end
        for r in batch.retries
            _event!(
                events, stage, r.reason, :change_predictor, :certified;
                leg = batch.leg, indices = [r.index], kwargs...
            )
        end
    end
    return
end

diagnose(run::CertifiedPaths) = diagnose(Printing.data(run))
function diagnose(run::NamedTuple{(:boxes, :history)})
    events = NamedTuple[]
    _path_events!(events, run.history, :certified_paths)
    return _recovery_report(events)
end

# A successful numerical retrack can resolve a path without a path certificate.
_numerical_retrack(t) = t.result isa NamedTuple && get(t.result, :return_code, nothing) === :retracked
function _recovered_cut_indices(r)
    ids = Set{Int}(t.index for t in get(r, :retries, ()) if t.result.certified || _numerical_retrack(t))
    return setdiff!(ids, get(r, :collisions, ()), get(r, :probe_failed, ()))
end

function _cut_events!(events, r; kwargs...)
    for t in r.retries
        numerical = _numerical_retrack(t)
        action = numerical ? :retrack : :certify_path
        outcome = numerical ? :numerical : t.result.certified ? :certified : :unresolved
        _event!(events, r.stage, t.reason, action, outcome; indices = [t.index], leg = r.leg, kwargs...)
    end
    return
end

function diagnose(err::CheckpointRejected)
    events = NamedTuple[]
    r = err.value isa NamedTuple ? err.value : (;)
    dimension = get(r, :dimension, nothing)
    leg = get(r, :leg, nothing)
    if haskey(r, :results) && haskey(r, :retries)
        for t in r.retries
            _event!(
                events, err.stage, t.reason, :change_predictor,
                t.outcome === :certified ? :tracked : :unresolved;
                dimension, leg, indices = [t.index]
            )
        end
    elseif haskey(r, :ready) && haskey(r, :retries)
        _cut_events!(events, r; dimension)
    end
    indices = haskey(r, :index) ? [r.index] : get(r, :indices, Int[])
    _event!(
        events, err.stage, get(r, :reason, :validation_failed), :stop, :blocked;
        dimension, leg, indices
    )
    return _recovery_report(events)
end

function diagnose(D::NumericalIrreducibleDecomposition)
    events = NamedTuple[]
    # A new slice replaces the entire previous attempt. Keep the restart event.
    superseded = Set{Int}(
        r.failed_report for r in D.reports if
            r.stage === :retry_slice && haskey(r, :failed_report)
    )
    for (i, r) in enumerate(D.reports)
        i in superseded && continue
        stage = r.stage
        if stage === :restriction
            # The membership test covers components of potentially different dimensions.
            indices = findall(s -> :inconclusive in s, r.status)
            isempty(indices) || _event!(
                events, stage, :membership_inconclusive,
                :inspect_witnesses, :unresolved; report = i, indices
            )
            continue
        end
        where_ = (; report = i, dimension = r.dimension)
        if stage === :recovery || (stage === :partition && haskey(r.result, :recovery))
            t = stage === :recovery ? r : r.result.recovery
            _event!(
                events, stage, :trace_defect, :recover_witnesses,
                t.accepted ? :accepted : :kept_original;
                indices = t.accepted ? collect((t.initial + 1):t.found) : Int[], where_...
            )
        end
        if stage === :partition
            info = r.result
            if haskey(info, :retry)
                t = info.retry
                _event!(
                    events, stage, :trace_inconclusive, t.square ? :square_system : :new_loops,
                    t.accepted ? :trace_passed : :unresolved; where_...
                )
            end
            if haskey(info, :trace_unions)
                for u in info.trace_unions
                    _event!(
                        events, stage, :stalled_orbits, :combinatorial_trace_union, :trace_union;
                        indices = u.indices, where_...
                    )
                end
            end
            for (j, group) in enumerate(info.components)
                info.verified[j] && continue
                reason = haskey(info, :trace_statuses) ? info.trace_statuses[j] : :trace_inconclusive
                _event!(events, stage, reason, :inspect_witnesses, :unresolved; indices = group, where_...)
            end
        elseif stage === :retry_slice
            # One restart can supersede several legs. Report its cause once.
            haskey(r, :trigger) && r.trigger != r.failed_report && continue
            _event!(
                events, stage, get(r, :reason, :incomplete_move), get(r, :action, :new_slice), :restarted;
                leg = r.leg, where_...
            )
        elseif stage === :slice
            if haskey(r, :retry)
                _event!(
                    events, stage, :unresolved_paths, r.retry.action,
                    r.retry.accepted ? :accepted : :kept_original; where_...
                )
            end
            if haskey(r, :decisions)
                groups = Dict{Tuple{Symbol, Symbol}, Vector{Int}}()
                for decision in r.decisions
                    reason = r.raw_statuses[first(decision.indices)]
                    append!(get!(groups, (reason, decision.action), Int[]), decision.indices)
                end
                for ((reason, action), ids) in sort!(collect(groups); by = first)
                    outcome = action in (:membership, :line_membership) ? :higher_dimensional : :regularized
                    _event!(events, stage, reason, action, outcome; indices = ids, where_...)
                end
            end
            for status in unique(r.statuses)
                _resolved_path(status) && continue
                _event!(
                    events, stage, status, :inspect_paths, :unresolved;
                    indices = findall(==(status), r.statuses), where_...
                )
            end
        elseif haskey(r, :retries)
            _cut_events!(events, r; where_...)
            for t in get(r, :decisions, NamedTuple[])
                _event!(
                    events, stage, :singular, t.action,
                    t.action in (:membership, :line_membership) ? :higher_dimensional : :regularized;
                    leg = r.leg, indices = t.indices, where_...
                )
            end
            if r.coverage === :partial
                # A singular or infinite endpoint can be expected. Record
                # it separately from paths recovered by retracking.
                recovered = _recovered_cut_indices(r)
                for t in get(r, :decisions, NamedTuple[])
                    union!(recovered, t.indices)
                end
                groups = Dict{Symbol, Vector{Int}}()
                probes = get(r, :probe_failed, Int[])
                isempty(probes) || (groups[:probe_failed] = probes)
                index = 0
                for batch in r.result, path in batch.records
                    index += 1
                    index in recovered && continue
                    is_nonsingular(path) && continue
                    path.kind === :at_infinity && !is_unconfirmed_infinity(path) && continue
                    push!(get!(groups, path.status, Int[]), index)
                end
                for reason in sort!(collect(keys(groups)))
                    _event!(
                        events, stage, reason, :inspect_paths, :unresolved;
                        leg = r.leg, indices = groups[reason], where_...
                    )
                end
                cols = get(r, :collisions, Int[])
                !isempty(cols) && _event!(
                    events, stage, :duplicate_collision, :inspect_paths,
                    :unresolved; leg = r.leg, indices = cols, where_...
                )
                isempty(groups) && isempty(cols) && _event!(
                    events, stage, :missing_endpoint,
                    :inspect_paths, :unresolved; leg = r.leg, where_...
                )
            end
        elseif haskey(r, :result) && hasproperty(r.result, :history)
            _path_events!(events, r.result.history, stage; where_...)
        elseif stage === :containment
            if get(r, :torn, false)
                _event!(events, stage, :torn_containment, :inspect_witnesses, :unresolved; where_...)
            elseif !isempty(get(r, :grey_zone, Int[]))
                _event!(
                    events, stage, :grey_zone_split, :inspect_witnesses, :unresolved;
                    indices = r.grey_zone, where_...
                )
            end
        elseif stage === :split && !isempty(get(r, :grey_zone, Int[]))
            _event!(
                events, stage, :grey_zone_split, :inspect_witnesses, :unresolved;
                indices = r.grey_zone, where_...
            )
        elseif stage === :cascade_starts_dropped
            _event!(events, stage, :dropped_starts, :inspect_paths, :unresolved; where_...)
        elseif stage === :merge && !isempty(r.unresolved)
            _event!(events, stage, :uncertain_witnesses, :inspect_witnesses, :unresolved; where_...)
        end
    end
    # A caller can pass a partial witness set to decompose without the
    # reports from the original solve. New points cannot resolve lost paths.
    if !any(e -> e.outcome === :unresolved, events) &&
            (
            any(W -> W.coverage === :partial, D.sets) ||
                any(
                i -> !(i in superseded) && get(D.reports[i], :coverage, nothing) === :partial,
                eachindex(D.reports)
            )
        )
        _event!(events, :coverage, :partial, :inspect_paths, :unresolved)
    end
    return _recovery_report(events)
end

# The layout of v2. Give the user a visible warning at the REPL without
# printing every path.
Base.show(io::IO, ::MIME"text/plain", D::NumericalIrreducibleDecomposition) =
    Printing.block(io -> _show_decomposition(io, D), io)

# The table of dimensions and degrees for `(dimension, degree)` pairs.
function _degree_table(io::IO, dd; title = "degrees of components")
    rows = Any[]
    for d in sort!(unique(first.(dd)); rev = true)
        degs = sort!([g for (e, g) in dd if e == d]; rev = true)
        text = length(degs) == 1 ? string(only(degs)) :
            length(degs) <= 10 ? "(" * join(degs, ", ") * ")" :
            "(" * join(degs[1:10], ", ") * ", ...)"
        push!(rows, [d, text])
    end
    return Printing.box_table(io, ["dimension", title], rows)
end

function _nid_might_have_diagnostics(D::NumericalIrreducibleDecomposition)::Bool
    any(W -> W.coverage === :partial, D.sets) && return true
    any(W -> W.coverage === :partial, D.components) && return true
    for r in D.reports
        get(r, :coverage, nothing) === :partial && return true
        st = get(r, :stage, :none)
        if st === :restriction || st === :containment || st === :split ||
                st === :cascade_starts_dropped || st === :merge
            return true
        elseif st === :partition
            info = get(r, :result, nothing)
            info !== nothing && (!all(info.verified) || haskey(info, :retry)) && return true
        elseif st === :slice
            sts = get(r, :statuses, nothing)
            sts !== nothing && !all(_resolved_path, sts) && return true
        elseif haskey(r, :result) && hasproperty(r.result, :history)
            return true
        end
    end
    return false
end

@noinline function _show_nid_diagnostics(@nospecialize(io::IO), D::NumericalIrreducibleDecomposition)
    report = diagnose(D)
    if report.status in (:partial, :blocked)
        nunres = count(e -> e.outcome in (:unresolved, :blocked), report.events)
        Printing.warnln(
            io, "• status: $(report.status) ($nunres unresolved " *
                "$(Printing.plural("event", nunres))), see diagnose(D)"
        )
        show(io, MIME"text/plain"(), report)
    end
    return nothing
end

function _show_decomposition(io::IO, D::NumericalIrreducibleDecomposition)
    comps = components(D)
    if _use_supersets(D)
        Printing.header(io, sprint(show, D))
        for W in sort(D.sets; by = dim, rev = true)
            println(io, "• ", sprint(show, W))
        end
    else
        Printing.header(io, sprint(show, D))
        for d in sort!(unique(dim.(comps)); rev = true)
            Ws = filter(W -> dim(W) == d, comps)
            nund = count(W -> is_irreducible(W) !== true, Ws)
            n = length(Ws) - nund
            n > 0 && println(io, "• ", Printing.count_string(n, "component"), " of dimension $d.")
            nund > 0 && Printing.warnln(
                io,
                "• $(Printing.count_string(nund, "undecided group")) of dimension $d."
            )
        end
        accepted = components(D; only_irreducible = true)
        if !isempty(accepted)
            println(io, "\n degree table of components:")
            _degree_table(io, [(dim(W), degree(W)) for W in accepted])
            println(io)
        end
    end
    println(io, "• random_seed: ", sprint(show, seed(D)))
    # Further information.
    _nid_might_have_diagnostics(D) && Base.inferencebarrier(_show_nid_diagnostics)(io, D)
    return nothing
end

function Base.show(io::IO, report::RecoveryReport)
    return print(io, "RecoveryReport(", report.status, ", ", length(report.events), " events)")
end

function Base.show(io::IO, ::MIME"text/plain", report::RecoveryReport)
    show(io, report)
    for e in Iterators.take(report.events, 12)
        print(io, "\n  ", e.stage)
        isnothing(e.report) || print(io, " [", e.report, "]")
        isnothing(e.dimension) || print(io, ", dimension ", e.dimension)
        isnothing(e.leg) || print(io, ", leg ", e.leg)
        if !isempty(e.indices)
            print(io, ", indices ", join(Iterators.take(e.indices, 5), ", "))
            length(e.indices) > 5 && print(io, " …")
        end
        print(io, "   ", e.reason, " → ", e.action, " → ", e.outcome)
    end
    length(report.events) > 12 && print(io, "\n  See .events for all entries.")
    return if report.status in (:blocked, :partial)
        reasons = Set(e.reason for e in report.events if e.outcome in (:blocked, :unresolved))
        hint = if :step_limit in reasons
            "Increase max_steps only on the failed leg with leg_options."
        elseif :precision_exhausted in reasons || :overlapping_endpoints in reasons
            "Increase max_precision on the failed leg. Check for coincident roots."
        elseif :certified_incomplete in reasons || :trace_inconclusive in reasons
            "Check the witness count and repeat the partition with more loops."
        elseif :unconfirmed_infinity in reasons
            "Retrack unconfirmed infinite paths without scaling or in a projective chart."
        elseif :duplicate_collision in reasons
            "Retrack colliding paths with tighter steps or certified path tracking."
        elseif :torn_containment in reasons || :grey_zone_split in reasons
            "Resample the slice or repeat with a fresh seed to resolve ambiguous containment."
        elseif any(
                e -> e.reason === :singular && e.outcome === :unresolved &&
                    e.stage in (:u_regeneration, :regeneration), report.events
            )
            "Regeneration discarded singular endpoints. Components with multiplicities can be missing. " *
                "Use nid(F; method = :slices). If all components are reduced, sorted = :randomized is enough."
        elseif :singular in reasons
            "Check the singular locus and higher dimensions before counting isolated roots."
        elseif report.status === :blocked
            "Check the failed stage. Reuse earlier checkpoints after correction."
        else
            "Inspect the indicated stages before using the result."
        end
        print(io, "\n  ", hint)
    end
end
