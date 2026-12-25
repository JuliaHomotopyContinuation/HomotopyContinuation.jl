# Solver observers share the terminal renderer with numerical decomposition.
# Only the outermost call emits start/finish events. Worker tasks receive a
# counter explicitly because Julia task-local storage is not inherited.
function _finish_solver_progress(R::Result)
    cert = R.certification
    c = _result_counts(R)
    _progress(:finish; status = is_complete(R) ? :complete : :incomplete,
        paths = length(R.records), regular = c.nonsingular, singular = c.singular,
        real_regular = c.real_nonsingular, real_singular = c.real_singular,
        infinite = nat_infinity(R), failed = nfailed(R), excess = nexcess_solutions(R),
        distinct = c.nonsingular, retracked = sum(R.retracked),
        conflicts = length(R.conflicts), unsure = length(R.unsure), unconfirmed = nunconfirmed(R),
        ncertified = isnothing(cert) ? nothing : ncertified(cert),
        certified = isnothing(cert) ? nothing : ndistinct_certified(cert))
    R
end

function _finish_solver_progress(C::CertificationResult)
    _progress(:finish; status = :finished, certified = ncertified(C), real = nreal_certified(C),
        nonreal = ncomplex_certified(C), distinct_nonreal = ndistinct_complex_certified(C),
        failed = length(C.certificates) - ncertified(C), distinct = ndistinct_certified(C),
        distinct_real = ndistinct_real_certified(C), undecided = length(C.undecided),
        spilled = 0, file_bytes = 0)
    C
end

function _finish_solver_progress(C::CertificationSummary)
    _progress(:finish; status = :finished, certified = C.certified, real = C.real,
        nonreal = C.nonreal, distinct_nonreal = C.distinct_nonreal,
        failed = C.failed, distinct = C.distinct, distinct_real = C.distinct_real,
        undecided = C.undecided, spilled = C.spilled, file_bytes = C.file_bytes)
    C
end

struct _SolveProgress <: _ProgressMode end
_register_progress_mode!(:solve, _SolveProgress())

_progress_finish(::_SolveProgress, ::Symbol, D) = _finish_solver_progress(D)
function _progress_stage(::_SolveProgress, p)
    p.finished && return "done"
    p.phase === :none ? "preparing" :
        p.phase === :parameters ? "solving for parameters" :
        p.phase === :certification ? "certifying" : _label(p.phase)
end
_update_mode_panel!(::_SolveProgress, p, e, width::Int) = _update_solver_panel!(p, e, width)
_render_mode_lines!(::_SolveProgress, add, p, e, width::Int) = _solver_lines!(add, p, e, width)

function _finish_solver_progress(rs::AbstractVector)
    _progress(:finish; status = :finished, outputs = length(rs))
    rs
end

# Running counts that v2 showed below its progress bars.
const _PROGRESS_COUNTS = (:regular, :real_regular, :singular, :real_singular, :certified,
    :real_certified, :failed, :paths, :results)

struct _PathProgress
    observer::_ProgressObserver
    stage::Symbol
    total::Int
    done::Threads.Atomic{Int}
    lock::ReentrantLock
    reported::Base.RefValue{Int}
    counts::NTuple{9,Threads.Atomic{Int}}
end

function _path_progress(stage, total)
    observer = _observer()
    (isnothing(observer) || observer.mode === :monodromy ||
        (total <= 1 && stage !== :base_fiber) ||
        (stage === :certification && observer.mode !== :solve) ||
        observer.estimate.scope === :leg) && return nothing
    _PathProgress(observer, stage, total, Threads.Atomic{Int}(0), ReentrantLock(), Ref(0),
        ntuple(_ -> Threads.Atomic{Int}(0), length(_PROGRESS_COUNTS)))
end

_count_snapshot(c::_PathProgress) =
    NamedTuple{_PROGRESS_COUNTS}(ntuple(i -> c.counts[i][], length(_PROGRESS_COUNTS)))

_advance_paths!(::Nothing, n = 1; kwargs...) = nothing
Base.@nospecializeinfer @noinline function _advance_paths_active!(c::_PathProgress, n::Int)
    n > 0 || return
    old = Threads.atomic_add!(c.done, n)
    # Bound callback volume and serialize observations in completion order.
    step = _progress_stride(c.total)
    div(old, step) == div(old+n, step) && return
    trylock(c.lock) || return
    try
        done = c.done[]
        c.reported[] < done < c.total || return
        c.reported[] = done
        _emit_progress(c.observer, :batch; stage = c.stage, done, total = c.total, leg = 1,
            legs = 1, counts = _count_snapshot(c))
    finally
        unlock(c.lock)
    end
end
function _advance_paths!(c::_PathProgress, n = 1; kwargs...)
    for (k, v) in kwargs
        i = findfirst(==(k), _PROGRESS_COUNTS)
        i === nothing || iszero(v) || Threads.atomic_add!(c.counts[i], Int(v))
    end
    Base.inferencebarrier(_advance_paths_active!)(c, Int(n))
end

# Emit the final counts of a stage. The batch counter skips the last update.
function _finish_paths!(c::_PathProgress)
    _emit_progress(c.observer, :batch; stage = c.stage, done = c.total, total = c.total,
        leg = 1, legs = 1, counts = _count_snapshot(c))
end
_finish_paths!(::Nothing) = nothing

# Regular and singular endpoints of finished records, and how many are real.
function _outcome_counts(records, indices)
    regular = real_regular = singular = real_singular = 0
    for i in indices
        r = records[i]
        if r.kind === :singular
            singular += 1
            real_singular += _real_point(r.x, 1e-6, 0.0)
        elseif r.status === :success
            regular += 1
            real_regular += _real_point(r.x, 1e-6, 0.0)
        end
    end
    (; regular, real_regular, singular, real_singular)
end

function _solve_stage(stage, total)
    _observing(:solve) && _progress(:stage; stage, total)
    nothing
end

# The counts a stage reports. Other stages keep their values.
const _STAGE_COUNTS = Dict(
    :tracking => (:regular, :real_regular, :singular, :real_singular),
    :endgame => (:regular, :real_regular, :singular, :real_singular),
    :certification => (:certified, :real_certified, :failed, :paths),
    :parameters => (:paths, :results),
)

function _start_system_label(homotopy::AbstractString)
    homotopy == "Toric Homotopy" && return "polyhedral"
    lowercase(homotopy)
end

function _update_solver_panel!(p, e, width)
    k = e.kind
    # A certified iterator tracks its paths one at a time. Show the certification only.
    _certify_only(p) && (k === :plan || (k in (:stage, :batch) && e.stage !== :certification)) &&
        return ""
    if k === :plan
        # Two steps: from scratch to generic parameters, then a parameter homotopy.
        label = _start_system_label(e.homotopy)
        if isempty(p.homotopy)
            p.homotopy = label
        elseif label == "parameter homotopy" && !endswith(p.homotopy, label)
            p.homotopy *= " → " * label
        end
        return ""
    elseif k === :stage || k === :batch
        if e.stage !== p.phase
            p.phase = e.stage
            p.phase_start = e.elapsed
        end
        p.done = k === :batch ? e.done : 0
        p.total = e.total
        p.phase === :tracking && (p.tracked = p.done)
        if k === :batch && haskey(e, :counts)
            for key in get(_STAGE_COUNTS, p.phase, ())
                p.counts[key] = getfield(e.counts, key)
            end
            haskey(e.counts, :iterator) && (p.counts[:iterator] = Int(e.counts.iterator))
            for key in (:nonreal_certified, :distinct, :distinct_real, :distinct_nonreal, :spilled, :file_bytes)
                haskey(e.counts, key) && (p.counts[key] = getfield(e.counts, key))
            end
        end
        return k === :batch && e.done == e.total && e.total > 0 ?
            _phase_description(p) * " done" : ""
    elseif k === :retry
        p.retries += 1
        return "Retry: " * _label(e.action)
    elseif k === :finish
        p.finished = true
        p.final = e
        return _progress_log(_solver_values(p))
    end
    ""
end

_certify_only(p) = p.method == "certification"

function _phase_description(p)
    n = p.total
    p.phase === :tracking && return "Tracking $n $(_plural("path", n))..."
    p.phase === :endgame && return "Endgame $n $(_plural("path", n))..."
    if p.phase === :certification
        get(p.counts, :iterator, 0) == 1 && return "Certifying iterator:"
        return "Certifying $n $(_plural("solution", n))..."
    end
    p.phase === :parameters && return "Solving for $n $(_plural("parameter set", n))..."
    p.phase === :none && return _certify_only(p) ? "Certifying..." : "Preparing..."
    uppercasefirst(_label(p.phase)) * " $n..."
end

_count(p, key) = get(p.counts, key, 0)

# The values below the bar, with v2's labels.
function _solver_values(p)
    f = p.final
    vals = Pair{String,String}[]
    if _certify_only(p)
        c = f === nothing ? _count(p, :certified) : f.certified
        r = f === nothing ? _count(p, :real_certified) : f.real
        failed = f === nothing ? _count(p, :failed) : f.failed
        distinct = f === nothing ? get(p.counts, :distinct, nothing) : f.distinct
        distinct_real = f === nothing ? get(p.counts, :distinct_real, 0) : f.distinct_real
        iterator = get(p.counts, :iterator, 0) == 1
        if iterator
            push!(vals, "Phase" => (f === nothing ? (p.done < p.total ? "Track paths and certify" :
                "Check distinctness") : "Finished"))
            push!(vals, "Total # paths tracked" => string(p.done))
            push!(vals, "Selected paths" => string(p.total))
        else
            push!(vals, "# processed" => string(f === nothing ? p.done : c + failed))
        end
        # Only report a nonreal count when the certifier supplied it.
        nr = f === nothing ? get(p.counts, :nonreal_certified, nothing) : f.nonreal
        if isnothing(nr)
            push!(vals, "# certified (real)" => "$c ($r)")
        else
            push!(vals, "# certified" => "$c " * _reality_counts(c, r, nr))
        end
        iterator && push!(vals, "Not certified" => string(failed))
        if !isnothing(distinct)
            dn = f === nothing ? get(p.counts, :distinct_nonreal, nothing) : f.distinct_nonreal
            label = f !== nothing && f.undecided > 0 ? "# distinct (at most)" : "# distinct"
            proof = isnothing(dn) ? "($distinct_real real)" : _reality_counts(distinct, distinct_real, dn)
            push!(vals, label => "$distinct $proof")
        end
        # Information that v2 did not have.
        if f !== nothing && f.undecided > 0
            # A streaming summary retains the verdict, not the list of pairs.
            push!(vals, f.undecided isa Bool ? ("Distinctness" => "not proven") :
                ("# undecided pairs" => string(f.undecided)))
        end
        spilled = f === nothing ? get(p.counts, :spilled, 0) : f.spilled
        if spilled > 0
            bytes = f === nothing ? get(p.counts, :file_bytes, 0) : f.file_bytes
            push!(vals, "Certificates moved to disk" => "$spilled ($(Base.format_bytes(bytes)))")
        end
    elseif p.phase === :parameters || (f !== nothing && haskey(f, :outputs))
        push!(vals, "# parameter sets solved" => string(f === nothing ? p.done : p.total))
        push!(vals, "# paths tracked" => string(_count(p, :paths)))
        _count(p, :results) > 0 && push!(vals, "# solutions" => string(_count(p, :results)))
    else
        regular = f === nothing ? _count(p, :regular) : f.regular
        real_regular = f === nothing ? _count(p, :real_regular) : f.real_regular
        singular = f === nothing ? _count(p, :singular) : f.singular
        real_singular = f === nothing ? _count(p, :real_singular) : f.real_singular
        push!(vals, "# paths tracked" => string(f === nothing ? p.tracked : f.paths))
        push!(vals, "# non-singular solutions (real)" => "$regular ($real_regular)")
        push!(vals, "# singular endpoints (real)" => "$singular ($real_singular)")
        push!(vals, "# total solutions (real)" => "$(regular + singular) ($(real_regular + real_singular))")
        # Information that v2 did not have.
        if f !== nothing && f.certified !== nothing
            push!(vals, "# certified (distinct)" => "$(f.ncertified) ($(f.certified))")
        elseif p.phase === :certification
            push!(vals, "# certified" => string(_count(p, :certified)))
        end
        f !== nothing && f.unsure > 0 && push!(vals, "# unsure endpoints" => string(f.unsure))
        f !== nothing && f.failed > 0 && push!(vals, "# failed paths" => string(f.failed))
    end
    _extra_values!(vals, p)
end

function _solver_lines!(add, p, e, width)
    _progress_meter!(add, p, e, width, _phase_description(p))
    _progress_values!(add, _solver_values(p))
    f = p.final
    if f !== nothing && haskey(f, :status) && f.status === :incomplete
        add("The result is incomplete, see is_complete and path_results", "33")
    end
end

function _throughput(done, elapsed, unit)
    elapsed >= 0.1 && done > 0 || return ""
    rate = done / elapsed
    value = rate < 10 ? round(rate; digits = 1) :
        rate >= typemax(Int) ? round(rate; sigdigits = 4) : round(Int, rate)
    "Average   $value $unit/s"
end
