# The observer belongs to the outermost call. A path worker may run on another
# task, so pass the counter to it explicitly and publish after endpoint matching.
_proof_mode(mode) = mode === :certified_tracking || mode === :certified_monodromy
_observing_proofs() = (o = Progress.observer(); !isnothing(o) && _proof_mode(o.mode))
_proof_stage(stage) = _observing_proofs() && Progress.emit(:stage; stage)

function _base_progress(d)
    _observing_proofs() || return nothing
    counter = Progress.path_progress(:base_fiber, d)
    Progress.batch(:base_fiber, 0, d)
    return counter
end

const _EMPTY_PROOF_COUNTS = (
    paths = 0, certified = 0, failed = 0, cancelled = 0,
    steps = 0, rejections = 0, matched = 0,
)

function _add_proof(c, r::CertifiedPathResult, matched = false)
    cancelled = r.return_code === :cancelled
    return (;
        paths = c.paths + 1, certified = c.certified + r.certified,
        failed = c.failed + (!r.certified && !cancelled), cancelled = c.cancelled + cancelled,
        steps = c.steps + r.steps, rejections = c.rejections + r.rejections,
        matched = c.matched + matched,
    )
end

mutable struct _ProofCounter{O <: Progress.Observer}
    observer::O
    total::Int
    leg::Int
    legs::Int
    counts::typeof(_EMPTY_PROOF_COUNTS)
end

function _proof_counter(total, leg = 1, legs = 1)
    _observing_proofs() || return nothing
    counts = _EMPTY_PROOF_COUNTS
    Progress.emit(:batch; stage = :certified_paths, done = 0, total, leg, legs, counts)
    return _ProofCounter(Progress.observer(), total, leg, legs, counts)
end

function _proof_completed!(counter::_ProofCounter, result, matched = false)
    # Update the outcome and the progress position together. A snapshot must
    # never include results from a later batch or arrive out of order.
    return lock(counter.observer.lock) do
        counts = counter.counts = _add_proof(counter.counts, result, matched)
        done, total = counts.paths, counter.total
        if done == total || done % Progress.stride(total) == 0
            Progress.emit_to(
                counter.observer, :batch; stage = :certified_paths,
                done, total, counter.leg, counter.legs, counts
            )
        end
    end
end

# Recount the actual records, including proofs read from a checkpoint. An
# inferred permutation entry is a valid destination but has no path proof.
function _finish_proof_progress(r::Union{CertifiedPathResult, Vector{CertifiedPathResult}})
    records = r isa CertifiedPathResult ? (r,) : r
    counts = foldl(_add_proof, records; init = _EMPTY_PROOF_COUNTS)
    status = counts.certified == counts.paths ? :certified : :incomplete
    code = status === :certified ? status : first(p.return_code for p in records if !p.certified)
    Progress.emit(:finish; status, counts..., return_code = code)
    return r
end

function _loop_counts(loop::CertifiedMonodromyLoop, counts = _EMPTY_PROOF_COUNTS)
    for (i, path) in enumerate(loop.path_results)
        counts = _add_proof(counts, path, path.certified && loop.permutation[i] != 0)
    end
    return counts
end

function _finish_proof_progress(r::Union{CertifiedMonodromyLoop, CertifiedMonodromyGroup})
    records = r isa CertifiedMonodromyLoop ? (r,) : r.loops
    counts = _EMPTY_PROOF_COUNTS
    loops = certified_loops = inferred = 0
    code = :certified
    for loop in records
        !loop.certified && code === :certified && (code = loop.return_code)
        isempty(loop.path_results) && continue  # base fiber check failed
        loops += 1
        certified_loops += loop.certified
        inferred += loop.inferred_last_root != 0
        counts = _loop_counts(loop, counts)
    end
    Progress.emit(
        :finish; status = r.certified ? :certified : :incomplete, return_code = code,
        counts..., loops, certified_loops, inferred
    )
    return r
end

function _finish_proof_progress(r::CertifiedPaths)
    # Checkpointed batches verify each leg before advancing to the next.
    paths = length(r.boxes)
    Progress.emit(
        :finish; status = :certified, return_code = :certified, paths,
        certified = paths, failed = 0, cancelled = 0
    )
    return r
end

function _update_proof_panel!(p, e)
    if e.kind === :stage
        p.stage = Progress.label(e.stage)
        p.phase = e.stage
    elseif e.kind === :step
        p.stage = "segment $(e.leg) of $(e.legs)"
        p.phase = :step
        p.done = clamp(floor(Int, 100 * e.position), 0, 100)
        p.total = 100
        p.counts[:steps], p.counts[:rejections] = e.steps, e.rejections
    elseif e.kind === :batch
        p.phase, p.done, p.total = e.stage, e.done, e.total
        if e.stage === :base_fiber
            p.stage = "checking base roots"
        else
            p.stage = p.mode === :certified_monodromy ? "loop $(e.leg) of $(e.legs)" :
                e.legs > 1 ? "leg $(e.leg) of $(e.legs)" : "checking enclosures"
            if haskey(e, :counts)
                for (key, value) in pairs(e.counts)
                    p.counts[key] = value
                end
            else
                p.counts[:certified] = e.done
            end
        end
        e.done == e.total && return Progress.title(p) * "   $(e.done)/$(e.total)"
    elseif e.kind === :retry
        p.retries += 1
    elseif e.kind === :finish
        p.finished = true
        p.final = e
        p.warning = e.status !== :certified
        p.done = p.total = e.paths
        return Progress.title(p) * "   " * Progress.log(_proof_values(p))
    end
    return ""
end

function _proof_values(p)
    vals = Pair{String, String}[]
    f = p.final
    if p.finished || p.phase === :certified_paths
        loops = isnothing(f) ? get(p.counts, :loops, 0) : f.loops
        loops > 0 && push!(vals, "# loops certified" => "$(f.certified_loops)/$loops")
        cert = isnothing(f) ? get(p.counts, :certified, 0) : something(f.certified, 0)
        push!(vals, "# paths certified" => string(cert))
        if p.mode === :certified_monodromy
            matched = isnothing(f) ? get(p.counts, :matched, 0) : f.matched
            push!(vals, "# endpoints matched" => string(matched))
            inferred = isnothing(f) ? get(p.counts, :inferred, 0) : f.inferred
            inferred > 0 && push!(vals, "# inferred destinations" => string(inferred))
        end
        failed = isnothing(f) ? get(p.counts, :failed, 0) : f.failed
        failed > 0 && push!(vals, "# failed paths" => string(failed))
        cancelled = isnothing(f) ? get(p.counts, :cancelled, 0) : f.cancelled
        cancelled > 0 && push!(vals, "# cancelled paths" => string(cancelled))
        p.finished && p.warning && push!(vals, "First failure" => Progress.label(f.return_code))
    end
    has_steps = isnothing(f) ? haskey(p.counts, :steps) : f.has_steps
    if p.mode === :certified_tracking && (p.finished || p.phase in (:step, :certified_paths)) && has_steps
        steps = isnothing(f) ? p.counts[:steps] : f.steps
        rejs = isnothing(f) ? p.counts[:rejections] : f.rejections
        push!(vals, "Steps (accepted / rejected)" => "$steps / $rejs")
    end
    return Progress.extra_values!(vals, p)
end

function _proof_lines!(add, p, e, width)
    final = p.finished
    if p.total > 0 && (final || p.phase in (:base_fiber, :certified_paths, :step))
        title = final ? "Paths processed" : p.phase === :base_fiber ? "Checking roots" :
            p.phase === :step ? "Segment progress" :
            haskey(p.counts, :steps) ? "Tracking paths" : "Checking paths"
        Progress.meter!(add, p, e, width, title * "..."; show_counts = final || p.phase !== :step)
    else
        add("Time: " * Progress.v2_time(e.elapsed))
    end
    return Progress.values!(add, _proof_values(p))
end

struct _ProofProgress <: Progress.Mode end
function _register_proof_progress_modes!()
    Progress.register_mode!(:certified_tracking, _ProofProgress())
    Progress.register_mode!(:certified_monodromy, _ProofProgress())
    return nothing
end

function Progress.start_event(::_ProofProgress, mode::Symbol, method::Symbol, F, seed)
    m, n = size(Slices.extract_modelkit_system(F))
    return Progress.emit(:start; mode, method, equations = m, variables = n, seed)
end
Progress.finish(::_ProofProgress, ::Symbol, D) = _finish_proof_progress(D)
function Progress.stage(::_ProofProgress, p)
    p.warning && return "incomplete"
    p.finished && return "done"
    return isempty(p.stage) ? "preparing" : p.stage
end
Progress.update_panel!(::_ProofProgress, p, e, ::Int) = _update_proof_panel!(p, e)
Progress.render_lines!(::_ProofProgress, add, p, e, width::Int) = _proof_lines!(add, p, e, width)
