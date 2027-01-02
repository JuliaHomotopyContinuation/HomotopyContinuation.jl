export checkpointed_certify_paths, CertifiedPaths

# A stored path joins the preceding path only if their enclosures refer to the
# same locally unique zero. Overlap or a small residual is insufficient.
_same_checkpoint_root(a, b) =
    enclosure_in_uniqueness(a, b) || enclosure_in_uniqueness(b, a)

function _checkpoint_path_options(;
        preconditioner::Symbol, max_steps::Int,
        max_precision::Int, min_step::Float64, initial_step::Float64
    )
    preconditioner in (:taylor1, :secant1) || throw(ArgumentError("invalid preconditioner"))
    max_steps > 0 && max_precision >= 128 && 0 < min_step <= initial_step <= 1 ||
        throw(ArgumentError("invalid step or precision limits"))
    return (; preconditioner, max_steps, max_precision, min_step, initial_step)
end

function _check_path_batch!(dest, ws, batch, spec, anchors)
    batch.leg == spec.leg && batch.indices == spec.indices &&
        length(batch.results) == length(spec.indices) || return (0, :wrong_batch)
    for (i, r) in zip(spec.indices, batch.results)
        r.certified && r.return_code === :certified || return (i, r.return_code)
        r.start_box.chart == r.end_box.chart == 0 || return (i, :wrong_chart)
        _same_checkpoint_root(anchors[i], r.start_box) || return (i, :start_mismatch)

        # Independently certify the endpoint at this exact waypoint. Carry
        # the new enclosure into the next leg, including after a disk restart.
        b = r.end_box
        guess = isnothing(b.center_arb) ? b.center : b.center_arb
        ok, fresh, _, _ = _certify_point_box!(
            ws, 0, guess, spec.to;
            max_precision = spec.options.max_precision
        )
        ok || return (i, :endpoint_uncertified)
        _same_checkpoint_root(fresh, b) || return (i, :endpoint_mismatch)
        for j in 1:(i - 1)
            boxes_disjoint(dest[j], fresh) || return (i, :overlapping_endpoints)
        end
        dest[i] = fresh
    end
    return nothing
end

# Retry only the affected paths. Keep the same segments, starts and precision
# limits. A different route could change the permutation of the fiber.
function _retry_certified_paths!(results, prob, boxes, seg, input, workers)
    retries = NamedTuple[]
    opts = input.options
    for reason in (:step_limit, :precision_exhausted, :singular)
        ids = findall(r -> !r.certified && r.return_code === reason, results)
        isempty(ids) && continue
        step = reason === :step_limit ? max(0.5, opts.initial_step) :
            max(opts.min_step, opts.initial_step / 4)
        other = opts.preconditioner === :taylor1 ? :secant1 : :taylor1
        options = merge(opts, (; preconditioner = other, initial_step = step))
        subset = boxes[ids]
        fresh = _certify_paths_compiled(
            prob, [b.center for b in subset], [seg];
            workers, start_boxes = subset, options...
        )
        for (j, r) in zip(ids, fresh)
            push!(
                retries, (;
                    index = input.indices[j], reason, previous = results[j],
                    options, outcome = r.return_code,
                )
            )
            results[j] = r
        end
    end
    return retries
end

"""
    checkpointed_certify_paths(store, F, starts, waypoints; options...)

Track the solutions `starts` of a square system `F` along the line segments between the parameters `waypoints` as in [`certify_paths`](@ref), and store the intermediate results in `store`. If the function is
called again, the stored results are used and only the remaining paths are tracked. Returns [`CertifiedPaths`](@ref).

The solutions in `starts` must be distinct, and it is certified that the endpoints are distinct on every line segment. If a path cannot be certified, a
`CheckpointRejected` error is thrown. Its field `value` contains the index of the line segment, the indices of the paths and the path results.

Note that the certificates of stored paths are not computed again. Only the endpoints are checked. Use `restart_from = 1` to track all paths again.

### Options

* `batch_size = 64`: The number of paths that are stored together.
* `restart_from = nothing`: If this is an integer `j`, the `j`-th line segment and all following line segments are computed again. The first line segment goes from `waypoints[1]` to `waypoints[2]`.
* `retry = true`: If a path fails with the return code `:step_limit`, `:precision_exhausted` or `:singular`, it is tracked once more with the other preconditioner and a different initial step size.
* `leg_options = Dict()`: Different options for some of the line segments. For example, `leg_options = Dict(2 => (max_precision = 2048,))` changes the precision for the second line segment.
* `revision = 1`: Increase this number to not use the stored results, e.g. if the code has changed.
* `threading = true`: Enable multithreading of the path tracking. The number of threads can be limited with `workers`.
* `preconditioner`, `max_steps`, `max_precision`, `min_step`, `initial_step` and `progress`: See [`certify_path`](@ref). Here, `max_steps` is the maximal number of steps for a single line segment.
"""
function checkpointed_certify_paths(
        store::Checkpoints.Destination, F, starts::AbstractVector{<:AbstractVector}, waypoints::AbstractVector;
        batch_size::Int = 64, restart_from::Union{Nothing, Int} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        revision::Integer = 1, leg_options::AbstractDict = Dict(),
        retry::Bool = true,
        preconditioner::Symbol = :taylor1, max_steps::Int = 50_000, max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14, initial_step::Float64 = 0.25,
        progress = :auto, show_progress = nothing,
    )
    option = Progress.option(progress, show_progress)
    return Progress.with(option, :certified_tracking, F, nothing, :certified_tracking) do
        _checkpointed_certify_paths(
            store, F, starts, waypoints; batch_size, restart_from,
            workers, revision, leg_options, retry, preconditioner, max_steps,
            max_precision, min_step, initial_step
        )
    end
end

function _checkpointed_certify_paths(
        store, F, starts, waypoints; batch_size, restart_from,
        workers, revision, leg_options, retry, preconditioner, max_steps,
        max_precision, min_step, initial_step
    )
    store = Checkpoints.store(store)
    sys = HCCore.extract_modelkit_system(F)
    m, n = size(sys)
    m == n && n > 0 || throw(ArgumentError("expected a nonempty square system"))
    isempty(starts) && throw(ArgumentError("an empty start set cannot establish a fiber"))
    all(x -> length(x) == n, starts) || throw(DimensionMismatch("invalid start dimension"))
    batch_size > 0 && workers > 0 || throw(ArgumentError("expected positive batch size and workers"))
    segments = _build_segments(waypoints, ModelKit.nparameters(sys))
    isnothing(restart_from) || restart_from in eachindex(segments) ||
        throw(ArgumentError("restart_from must name an existing leg"))
    all(k -> k isa Integer && k in eachindex(segments), keys(leg_options)) ||
        throw(ArgumentError("leg_options must refer to existing legs"))
    options = map(eachindex(segments)) do leg
        _checkpoint_path_options(;
            preconditioner, max_steps, max_precision,
            min_step, initial_step, get(leg_options, leg, (;))...
        )
    end

    prob = _prepare_certified_problem(sys)
    ok, code, initial = _certify_disjoint_base_fiber(
        prob, starts, first(segments).p0_exact;
        workers, max_precision = first(options).max_precision
    )
    ok || throw(ArgumentError("cannot certify distinct starts ($code)"))
    system_id = Checkpoints.content_hash(sys)
    ws = CertifiedTrackerWorkspace(prob)
    ranges = collect(Iterators.partition(1:length(starts), batch_size))
    previous = Checkpoint[]
    history = NamedTuple[]
    anchors = initial
    for (leg, seg) in enumerate(segments)
        dest = Vector{CertifiedBox}(undef, length(starts))
        current = Checkpoint[]
        Progress.batch(:certified_paths, 0, length(starts); leg, legs = length(segments))
        for (k, indices) in enumerate(ranges)
            parents = leg == 1 ? () : (previous[k],)
            spec = (;
                system_id, leg, indices, from = seg.p0_exact, to = seg.p1_exact,
                starts = leg == 1 ? starts[indices] : nothing, options = options[leg],
            )
            # If a predecessor was lost or rejected, replay this branch even
            # when recomputation happens to produce exactly the same bytes.
            refresh = (!isnothing(restart_from) && leg >= restart_from) ||
                (leg > 1 && previous[k].source !== :reused)
            failure = Ref{Union{Nothing, Tuple{Int, Symbol}}}(nothing)
            attempts = Ref(NamedTuple[])
            validate = function (batch, input, _...)
                attempts[] = get(batch, :retries, NamedTuple[])
                failure[] = _check_path_batch!(dest, ws, batch, input, anchors)
                return isnothing(failure[])
            end
            c = try
                checkpoint!(store, :certified_paths, spec; parents, refresh, validate, revision) do input, _...
                    boxes = anchors[input.indices]
                    results = _certify_paths_compiled(
                        prob, [b.center for b in boxes], [seg];
                        workers, start_boxes = boxes, input.options...
                    )
                    retries = retry ? _retry_certified_paths!(results, prob, boxes, seg, input, workers) :
                        NamedTuple[]
                    for _ in retries
                        Progress.emit(:retry; action = :change_predictor)
                    end
                    (; input.leg, input.indices, results, retries)
                end
            catch err
                err isa CheckpointRejected && !isnothing(failure[]) || rethrow()
                index, reason = failure[]
                throw(CheckpointRejected(err.stage, err.key, merge(err.value, (; index, reason))))
            end
            Progress.emit(:checkpoint; stage = :certified_paths, c.source)
            Progress.batch(:certified_paths, last(indices), length(starts); leg, legs = length(segments))
            push!(current, c)
            push!(history, (; leg, indices, c.key, c.id, c.source, retries = attempts[]))
        end
        previous = current
        anchors = dest
    end
    return CertifiedPaths((; boxes = anchors, history))
end

"""
    CertifiedPaths

The result of [`checkpointed_certify_paths`](@ref). The field `boxes` contains a [`CertifiedBox`](@ref) for the endpoint of each path. The field `history` has an entry for every batch of
paths on every line segment.
"""
@named_result CertifiedPaths

Base.show(io::IO, C::CertifiedPaths) = print(
    io, "CertifiedPaths(",
    Printing.count_string(length(C.boxes), "certified path"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", C::CertifiedPaths)
    return Printing.block(io) do io
        println(io, "CertifiedPaths:")
        println(io, " • certified paths → ", length(C.boxes))
        nseg = isempty(C.history) ? 0 : maximum(h -> h.leg, C.history)
        println(io, " • segments → ", nseg)
        reused = count(h -> h.source === :reused, C.history)
        println(io, " • checkpointed batches → ", length(C.history), " (", reused, " reused)")
        nretry = sum(h -> length(h.retries), C.history; init = 0)
        print(io, " • retried paths → ", nretry)
    end
end
