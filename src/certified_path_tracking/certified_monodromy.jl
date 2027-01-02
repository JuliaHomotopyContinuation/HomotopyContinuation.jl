###############################################################################
## Certified Path Tracking API, Monodromy Permutations, Galois Groups (Schreier–Sims),
## Certified Braid Separation, and Honest Parallel-Slice Trace Test (WP-CERT3 & WP-CERT4)
###############################################################################

export certify_path, certify_paths, CertifiedMonodromyLoop, certify_monodromy_loop,
    CertifiedMonodromyGroup, certify_monodromy_group, group_order, is_transitive,
    is_primitive, minimal_block_systems, StrandSeparation, separate_strands,
    CertifiedTraceResult, certify_parallel_trace

###############################################################################
## 1. Public `certify_path` & `certify_paths` API
###############################################################################

@inline function _normalize_param_vec(p::AbstractVector, k::Int)
    length(p) == k || throw(DimensionMismatch("expected parameter vector of length $k, got $(length(p))"))
    return p
end
@inline function _normalize_param_vec(p::Number, k::Int)
    k == 1 || throw(DimensionMismatch("scalar parameter passed to system with $k parameters"))
    return Any[p]
end

function _build_segments(waypoints::AbstractVector, k::Int)
    length(waypoints) >= 2 || throw(ArgumentError("path must have at least 2 waypoints"))
    segs = Vector{_ExactSegment}(undef, length(waypoints) - 1)
    for i in 1:(length(waypoints) - 1)
        p0 = _normalize_param_vec(waypoints[i], k)
        p1 = _normalize_param_vec(waypoints[i + 1], k)
        segs[i] = _make_exact_segment(p0, p1)
    end
    return segs
end

"""
    certify_path(F, x0, p_start, p_end; options...)
    certify_path(F, x0, waypoints; options...)

Track the solution `x0` of ``F(x; p) = 0`` from the parameters `p_start` to the parameters `p_end` along a straight line, and certify that the computed
path is the solution path starting at `x0`. If a list of parameters `waypoints = [p₀, p₁, …]` is given, the solution is tracked along the line segments between them.
Returns a [`CertifiedPathResult`](@ref).

In every step the Krawczyk method is used to prove that a neighborhood of the path contains exactly one solution.
The computation starts with `Float64` and uses higher precision if this is necessary.

### Options

* `projective = false`: If `true`, use different affine charts of projective space. The chart is changed if a coordinate has absolute value larger than 2. This is useful if
  the coordinates become large along the path. The system must be polynomial.
* `preconditioner = :taylor1`: How the inverse of the Jacobian is approximated along a step. Possible values are `:taylor1` (the first order Taylor expansion) and `:secant1` (a linear interpolation).
* `max_steps = 50_000`: The maximal number of accepted steps for the whole path.
* `max_precision = 1024`: The maximal accuracy (in bits) that is used.
* `min_step = 1e-14`: If the step size is smaller than this at the maximal precision, the path is considered to be singular.
* `initial_step = 0.25`: The size of the first step on each line segment, relative to the length of the segment.
* `save_tubes = false`: Whether to store the certified neighborhoods of the path. This is required for [`separate_strands`](@ref).
* `progress = :auto`: Whether a progress bar should be displayed. Possible values are `true`, `false`, `:auto`, an `IO` stream,
  a [`TerminalProgress`](@ref HomotopyContinuation.Progress.TerminalProgress) or a function. It is also possible to use `show_progress`.
"""
function certify_path(
        F,
        x0::AbstractVector,
        p_start::Union{AbstractVector, Number},
        p_end::Union{AbstractVector, Number};
        kwargs...,
    )
    return certify_path(F, x0, Any[p_start, p_end]; kwargs...)
end

@inline function _check_preconditioner(preconditioner::Symbol)
    return preconditioner in (:taylor1, :secant1) ||
        throw(ArgumentError("preconditioner must be :taylor1 or :secant1, got :$preconditioner"))
end

function _validate_fiber_dims(xs::AbstractVector{<:AbstractVector}, n::Int, label::String)
    for (idx, x0) in enumerate(xs)
        length(x0) == n || throw(DimensionMismatch("$label[$idx] has length $(length(x0)), expected $n"))
    end
    return
end

function _cert_workers(prob::_CertifiedProblem, workers::Int, d::Int)
    nw = max(1, min(workers, Threads.nthreads(:default), d))
    return [CertifiedTrackerWorkspace(prob) for _ in 1:nw]
end

"""
    PreconditionerMode

The possible values for the option `preconditioner` in
[`CertifiedTrackOptions`](@ref HomotopyContinuation.CertifiedPathTracking.CertifiedTrackOptions):

* `PreconditionerMode.TAYLOR1`
* `PreconditionerMode.SECANT1`

They correspond to the values `:taylor1` and `:secant1` in [`certify_path`](@ref HomotopyContinuation.CertifiedPathTracking.certify_path).
"""
module PreconditionerMode
    @enum T::UInt8 TAYLOR1 SECANT1
    Base.show(io::IO, v::T) = print(io, "PreconditionerMode.", Symbol(v))
end

@inline _as_preconditioner_mode(v::PreconditionerMode.T)::PreconditionerMode.T = v
function _as_preconditioner_mode(s::Symbol)::PreconditionerMode.T
    s === :taylor1 && return PreconditionerMode.TAYLOR1
    s === :secant1 && return PreconditionerMode.SECANT1
    throw(ArgumentError("preconditioner must be :taylor1 or :secant1, got :$s"))
end
@inline _preconditioner_sym(m::PreconditionerMode.T)::Symbol =
    m === PreconditionerMode.SECANT1 ? :secant1 : :taylor1

@inline _as_ct_progress_mode(v::ProgressMode.T)::ProgressMode.T = v
@inline _as_ct_progress_mode(b::Bool)::ProgressMode.T = b ? ProgressMode.ON : ProgressMode.OFF
function _as_ct_progress_mode(s::Symbol)::ProgressMode.T
    s === :auto && return ProgressMode.AUTO
    throw(ArgumentError("progress must be :auto or a Bool, got :$s"))
end

export PreconditionerMode, CertifiedTrackOptions

"""
    CertifiedTrackOptions(; workers = 0, threading = nothing, projective = false,
        preconditioner = :taylor1, max_steps = 50_000, max_precision = 1024,
        min_step = 1e-14, initial_step = 0.25, save_tubes = false, progress = ProgressMode.AUTO)

The set of options for [`certify_path`](@ref) and [`certify_paths`](@ref). It can be passed to these functions as the last
argument instead of the keyword arguments. See [`certify_path`](@ref) for an explanation of the options. For `workers = 0` the number of threads is chosen automatically.
"""
struct CertifiedTrackOptions
    workers::Int
    projective::Bool
    preconditioner::PreconditionerMode.T
    max_steps::Int
    max_precision::Int
    min_step::Float64
    initial_step::Float64
    save_tubes::Bool
    progress::ProgressMode.T
end

function Base.show(io::IO, opts::CertifiedTrackOptions)
    print(io, "CertifiedTrackOptions(workers=", opts.workers, ", preconditioner=")
    show(io, opts.preconditioner)
    print(io, ", max_steps=", opts.max_steps, ", max_precision=", opts.max_precision, ")")
    return nothing
end

const _CERTIFIED_TRACK_KWS = (
    :workers, :threading, :projective, :preconditioner, :max_steps,
    :max_precision, :min_step, :initial_step, :save_tubes, :progress, :show_progress,
)

@inline _default_certified_track_options() =
    CertifiedTrackOptions(
    0, false, PreconditionerMode.TAYLOR1, 50_000, 1024, 1.0e-14, 0.25, false, ProgressMode.AUTO
)

Base.@nospecializeinfer function CertifiedTrackOptions(; kw...)::CertifiedTrackOptions
    isempty(kw) && return _default_certified_track_options()
    return _build_certified_track_options(kw)
end

Base.@nospecializeinfer @noinline function _build_certified_track_options(@nospecialize(kw))::CertifiedTrackOptions
    workers = 0
    threading = nothing
    projective = false
    preconditioner = PreconditionerMode.TAYLOR1
    max_steps = 50_000
    max_precision = 1024
    min_step = 1.0e-14
    initial_step = 0.25
    save_tubes = false
    progress = ProgressMode.AUTO
    show_progress = nothing
    for (k, v) in pairs(kw)
        if k === :workers
            workers = Int(v)
        elseif k === :threading
            threading = Bool(v)
        elseif k === :projective
            projective = Bool(v)
        elseif k === :preconditioner
            preconditioner = _as_preconditioner_mode(v)
        elseif k === :max_steps
            max_steps = Int(v)
        elseif k === :max_precision
            max_precision = Int(v)
        elseif k === :min_step
            min_step = Float64(v)
        elseif k === :initial_step
            initial_step = Float64(v)
        elseif k === :save_tubes
            save_tubes = Bool(v)
        elseif k === :progress
            progress = _as_ct_progress_mode(v)
        elseif k === :show_progress
            show_progress = v
        else
            throw(ArgumentError("unknown keyword argument :$k for CertifiedTrackOptions"))
        end
    end
    workers >= 0 || throw(ArgumentError("workers must be non-negative"))
    max_steps > 0 || throw(ArgumentError("max_steps must be positive"))
    max_precision > 0 || throw(ArgumentError("max_precision must be positive"))
    (isfinite(min_step) && min_step > 0.0) || throw(ArgumentError("min_step must be positive and finite"))
    (isfinite(initial_step) && initial_step > 0.0) || throw(ArgumentError("initial_step must be positive and finite"))
    w = workers > 0 ? workers : (threading === nothing ? 0 : default_workers(threading))
    prog = show_progress === nothing ? progress : _as_ct_progress_mode(show_progress)
    return CertifiedTrackOptions(
        w, projective, preconditioner, max_steps, max_precision, min_step, initial_step,
        save_tubes, prog
    )
end

@inline _ct_progress_opt(opts::CertifiedTrackOptions) =
    opts.progress === ProgressMode.OFF ? false : opts.progress === ProgressMode.ON ? true : :auto

function certify_path(
        F,
        x0::AbstractVector,
        waypoints::AbstractVector,
        opts::CertifiedTrackOptions,
    )::CertifiedPathResult
    return certify_path(
        F, x0, waypoints;
        projective = opts.projective,
        preconditioner = _preconditioner_sym(opts.preconditioner),
        max_steps = opts.max_steps,
        max_precision = opts.max_precision,
        min_step = opts.min_step,
        initial_step = opts.initial_step,
        save_tubes = opts.save_tubes,
        progress = _ct_progress_opt(opts),
    )
end

function certify_path(
        F,
        x0::AbstractVector,
        p_start::Union{AbstractVector, Number},
        p_end::Union{AbstractVector, Number},
        opts::CertifiedTrackOptions,
    )::CertifiedPathResult
    return certify_path(F, x0, Any[p_start, p_end], opts)
end

function certify_path(
        F,
        x0::AbstractVector,
        waypoints::AbstractVector;
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        progress = :auto, show_progress = nothing,
    )::CertifiedPathResult
    option = Progress.option(progress, show_progress)
    return Progress.with(option, :certified_tracking, F, nothing, :certified_tracking) do
        _check_preconditioner(preconditioner)
        prob = _prepare_certified_problem(F; projective = projective)
        length(x0) == prob.n || throw(
            DimensionMismatch(
                "expected start vector of length $(prob.n), got $(length(x0))"
            )
        )
        segs = _build_segments(waypoints, prob.k)
        ws = CertifiedTrackerWorkspace(prob)
        _track_certified_path!(
            ws, x0, segs;
            preconditioner, max_steps, max_precision, min_step, initial_step, save_tubes,
            report_steps = Progress.observing(:certified_tracking)
        )
    end::CertifiedPathResult
end

"""
    certify_paths(F, starts, p_start, p_end; threading = true, options...)
    certify_paths(F, starts, waypoints; threading = true, options...)

Track all solutions in `starts` as in [`certify_path`](@ref). Returns a vector of [`CertifiedPathResult`](@ref)s.

If `threading = true`, multithreading is enabled. The number of threads can be limited with `workers`. The other options are those of [`certify_path`](@ref).
"""
function certify_paths(
        F,
        starts::AbstractVector{<:AbstractVector},
        p_start::Union{AbstractVector, Number},
        p_end::Union{AbstractVector, Number};
        kwargs...,
    )::Vector{CertifiedPathResult}
    return certify_paths(F, starts, Any[p_start, p_end]; kwargs...)
end

function certify_paths(
        F,
        starts::AbstractVector{<:AbstractVector},
        waypoints::AbstractVector,
        opts::CertifiedTrackOptions,
    )::Vector{CertifiedPathResult}
    w = opts.workers > 0 ? opts.workers : default_workers(true)
    return certify_paths(
        F, starts, waypoints;
        workers = w,
        projective = opts.projective,
        preconditioner = _preconditioner_sym(opts.preconditioner),
        max_steps = opts.max_steps,
        max_precision = opts.max_precision,
        min_step = opts.min_step,
        initial_step = opts.initial_step,
        save_tubes = opts.save_tubes,
        progress = _ct_progress_opt(opts),
    )
end

function certify_paths(
        F,
        starts::AbstractVector{<:AbstractVector},
        p_start::Union{AbstractVector, Number},
        p_end::Union{AbstractVector, Number},
        opts::CertifiedTrackOptions,
    )::Vector{CertifiedPathResult}
    return certify_paths(F, starts, Any[p_start, p_end], opts)
end

function certify_paths(
        F,
        starts::AbstractVector{<:AbstractVector},
        waypoints::AbstractVector;
        threading::Bool = true, workers::Int = default_workers(threading),
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        progress = :auto, show_progress = nothing,
    )::Vector{CertifiedPathResult}
    option = Progress.option(progress, show_progress)
    return Progress.with(option, :certified_tracking, F, nothing, :certified_tracking) do
        _check_preconditioner(preconditioner)
        isempty(starts) && return CertifiedPathResult[]
        prob = _prepare_certified_problem(F; projective = projective)
        _validate_fiber_dims(starts, prob.n, "start")
        segs = _build_segments(waypoints, prob.k)
        _certify_paths_compiled(
            prob, starts, segs;
            workers, preconditioner, max_steps, max_precision, min_step, initial_step, save_tubes,
            counter = _proof_counter(length(starts))
        )
    end::Vector{CertifiedPathResult}
end

Base.@nospecializeinfer function _certify_paths_compiled(
        prob::_CertifiedProblem,
        @nospecialize(starts::AbstractVector{<:AbstractVector}),
        segs::Vector{_ExactSegment};
        workers::Int = Threads.nthreads(:default),
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        @nospecialize(start_boxes::Union{Nothing, Vector{CertifiedBox}} = nothing),
        @nospecialize(cancel::Union{Nothing, Threads.Atomic{Bool}} = nothing),
        counter = nothing,
    )
    _certify_paths_compiled_impl(
        prob, starts, segs, workers, preconditioner, max_steps,
        max_precision, min_step, initial_step, save_tubes, start_boxes, cancel, counter
    )
end

Base.@nospecializeinfer @noinline function _certify_paths_compiled_impl(
        prob::_CertifiedProblem,
        @nospecialize(starts::AbstractVector{<:AbstractVector}),
        segs::Vector{_ExactSegment},
        workers::Int,
        preconditioner::Symbol,
        max_steps::Int,
        max_precision::Int,
        min_step::Float64,
        initial_step::Float64,
        save_tubes::Bool,
        @nospecialize(start_boxes::Union{Nothing, Vector{CertifiedBox}}),
        @nospecialize(cancel::Union{Nothing, Threads.Atomic{Bool}}),
        counter,
    )
    d = length(starts)
    results = Vector{CertifiedPathResult}(undef, d)
    each_path(_cert_workers(prob, workers, d), d) do ws_w, i
        sb = start_boxes === nothing ? nothing : start_boxes[i]
        results[i] = _track_certified_path_impl!(
            ws_w, starts[i], segs,
            preconditioner, max_steps, max_precision, min_step, initial_step,
            save_tubes, sb, cancel
        )
        counter === nothing || _proof_completed!(counter, results[i])
    end
    results
end

###############################################################################
## 2. Certified Base Fiber Disjointness & `certify_monodromy_loop`
###############################################################################

"""
    CertifiedMonodromyLoop

The result of [`certify_monodromy_loop`](@ref).

## Fields

* `certified`: Whether the permutation is certified.
* `return_code`: The reason why the computation stopped. Possible values are `:certified`, `:start_uncertified`, `:disjointness_failed`, `:path_failed`, `:matching_failed` and `:excess_solution`.
* `permutation`: The permutation that is induced by the loop. The path starting at the `i`-th solution ends at the solution `permutation[i]`. If `certified` is `false`, some entries can be zero.
* `base_boxes`: A [`CertifiedBox`](@ref) for each of the given solutions.
* `path_results`: A [`CertifiedPathResult`](@ref) for each path.
* `total_steps` and `total_rejections`: The total number of accepted and rejected steps.
* `inferred_last_root`: The index of the solution whose path was not tracked, or 0 if all paths were tracked. See the option `complete_proper_fiber` in [`certify_monodromy_loop`](@ref).
"""
struct CertifiedMonodromyLoop
    certified::Bool
    return_code::Symbol # :certified, :start_uncertified, :disjointness_failed, :path_failed, :matching_failed, :excess_solution
    permutation::Vector{Int}
    base_boxes::Vector{CertifiedBox}
    path_results::Vector{CertifiedPathResult}
    total_steps::Int
    total_rejections::Int
    inferred_last_root::Int # 0 if all d paths tracked; index in 1:d if (d-1)-of-d fired
end

function Base.show(io::IO, r::CertifiedMonodromyLoop)
    counts = _loop_counts(r)
    print(
        io, "CertifiedMonodromyLoop(:", r.return_code, ", degree ", length(r.base_boxes),
        ", ", counts.certified, " paths certified, ", counts.matched, " endpoints matched"
    )
    r.inferred_last_root > 0 && print(io, ", inferred destination for path ", r.inferred_last_root)
    return print(io, ")")
end

# Certify all `d` base fiber points at `p0_exact` and prove pairwise disjointness!
function _certify_disjoint_base_fiber(
        prob::_CertifiedProblem,
        fiber::AbstractVector{<:AbstractVector},
        p0_exact::AbstractVector;
        workers::Int = Threads.nthreads(:default),
        max_precision::Int = 1024,
    )
    d = length(fiber)
    boxes = Vector{CertifiedBox}(undef, d)
    ok_flags = fill(false, d)
    excess_flags = fill(false, d)
    base_progress = _base_progress(d)
    each_path(_cert_workers(prob, workers, d), d) do ws_w, i
        ok, b, _, _ = _certify_point_box!(ws_w, 0, fiber[i], p0_exact; max_precision)
        boxes[i] = b
        if ok && prob.is_overdetermined && _verify_overdetermined_box!(ws_w, b, p0_exact) === :excess
            excess_flags[i] = true
        end
        ok_flags[i] = ok && _proves_path_rows(prob, b)
        Progress.advance_paths!(base_progress)
    end
    Progress.finish_paths!(base_progress)

    if any(excess_flags)
        return (false, :excess_solution, boxes)
    end
    if (!prob.rows_proven && isempty(prob.row_relations)) || !all(ok_flags)
        return (false, :start_uncertified, boxes)
    end

    _proof_stage(:checking_disjointness)
    # Prove ALL d(d-1)/2 pairs are strictly disjoint!
    # Tightening an overlapping pair must preserve root identity (`enclosure_in_uniqueness`)
    # and re-verify prior pairs / sweep bounds so replacing a box can never create a hidden duplicate.
    ws_retry::Union{Nothing, CertifiedTrackerWorkspace} = nothing
    function _box_re1_bounds(b::CertifiedBox)
        if b.chart != 0 || !isfinite(b.center[1]) || !isfinite(b.radius[1])
            return (false, -Inf, Inf)
        end
        re1 = real(b.center[1])
        pad = up(b.radius[1] + 2 * BALL_U * abs(re1))
        return (true, re1 - pad, re1 + pad)
    end
    function _tighten_pair_disjoint!(i::Int, j::Int)
        boxes_disjoint(boxes[i], boxes[j]) && return (true, false)
        ws_retry === nothing && (ws_retry = CertifiedTrackerWorkspace(prob))
        changed = false
        for idx in (i, j)
            old_b = boxes[idx]
            p_start = old_b.center_arb === nothing ? 128 :
                min(max_precision, precision(old_b.center_arb[1]) * 2)
            seed_x = old_b.center_arb !== nothing ? old_b.center_arb : old_b.center
            ok_t, b_t, _, _ = _certify_point_box!(
                ws_retry, old_b.chart, seed_x, p0_exact;
                max_precision = max_precision, start_precision = p_start
            )
            if ok_t && (enclosure_in_uniqueness(b_t, old_b) || enclosure_in_uniqueness(old_b, b_t))
                boxes[idx] = b_t
                changed = true
            end
        end
        return (boxes_disjoint(boxes[i], boxes[j]), changed)
    end

    idx_all = collect(1:d)
    lo = Vector{Float64}(undef, d)
    hi = Vector{Float64}(undef, d)
    for _pass in 1:(2 * d + 2)
        any_changed = false
        failed = false
        use_sweep = d > 64
        if use_sweep
            for i in 1:d
                ok_b, li, hi_i = _box_re1_bounds(boxes[i])
                ok_b || (use_sweep = false; break)
                lo[i] = li; hi[i] = hi_i
            end
        end
        if use_sweep
            overlapping_pairs(idx_all, lo, hi) do i, j
                (failed || any_changed) && return
                ok_p, ch = _tighten_pair_disjoint!(i, j)
                ok_p || (failed = true; return)
                ch && (any_changed = true)
            end
            failed && return (false, :disjointness_failed, boxes)
        else
            for i in 1:(d - 1), j in (i + 1):d
                ok_p, ch = _tighten_pair_disjoint!(i, j)
                ok_p || return (false, :disjointness_failed, boxes)
                any_changed |= ch
            end
        end
        !any_changed && return (true, :certified, boxes)
    end
    # Final verification pass with zero mutations allowed
    for i in 1:(d - 1), j in (i + 1):d
        boxes_disjoint(boxes[i], boxes[j]) || return (false, :disjointness_failed, boxes)
    end
    return (true, :certified, boxes)
end

# Match a certified endpoint box `end_box` against pairwise-disjoint `base_boxes` via
# symmetric uniqueness-disk inclusion: `end_box ⊆ U(base_boxes[j])` OR `base_boxes[j] ⊆ U(end_box)`.
# Returns matched index `j ∈ 1:d`, or `0` if unmatched / ambiguous.
function _match_end_box_to_base(
        ws::CertifiedTrackerWorkspace,
        end_box::CertifiedBox,
        base_boxes::Vector{CertifiedBox},
        p0_exact::AbstractVector,
        max_precision::Int,
    )
    d = length(base_boxes)
    match_j = 0
    for j in 1:d
        if enclosure_in_uniqueness(end_box, base_boxes[j]) ||
                enclosure_in_uniqueness(base_boxes[j], end_box)
            match_j != 0 && return 0 # ambiguous (should never happen for disjoint base boxes)
            match_j = j
        end
    end
    match_j != 0 && return match_j

    # If end_box was wider than base_boxes[j].uniqueness, tighten end_box at p0 while proving
    # `tight ⊆ U(end_box)` (same root!) and then check `tight ⊆ U(base_boxes[j])`.
    x_guess = end_box.center_arb === nothing ? end_box.center : end_box.center_arb
    ok_t, tight_box, _, _ = _certify_point_box!(
        ws, end_box.chart, x_guess, p0_exact;
        max_precision = max_precision
    )
    if ok_t && (enclosure_in_uniqueness(tight_box, end_box) || enclosure_in_uniqueness(end_box, tight_box))
        for j in 1:d
            if enclosure_in_uniqueness(tight_box, base_boxes[j]) ||
                    enclosure_in_uniqueness(base_boxes[j], tight_box)
                match_j != 0 && return 0
                match_j = j
            end
        end
    end
    return match_j
end

function _is_same_waypoint(a::AbstractVector, b::AbstractVector)
    length(a) == length(b) || return false
    for i in eachindex(a)
        a[i] == b[i] || return false
    end
    return true
end

function _normalize_loop_waypoints(waypoints::AbstractVector, k::Int)
    length(waypoints) >= 2 || throw(ArgumentError("loop must have at least 2 waypoints"))
    wps = [_normalize_param_vec(w, k) for w in waypoints]
    if !_is_same_waypoint(wps[1], wps[end])
        push!(wps, wps[1])
    end
    return wps
end

"""
    certify_monodromy_loop(F, fiber, waypoints; options...)

Compute and certify the permutation of the solutions `fiber` that is induced by a closed loop in the parameter space of `F`. The loop consists of the line segments between
the parameters `waypoints`, and `fiber` are solutions of ``F(x; p) = 0`` for the first of these parameters. If the last parameters are different from the first ones, the loop is closed automatically. Returns a [`CertifiedMonodromyLoop`](@ref).

First, it is certified that the given solutions are pairwise distinct. Then, all paths are certified, and it is proven which of the given solutions the
endpoints are equal to.

### Options

* `complete_proper_fiber = false`: Set this to `true` if `fiber` contains all solutions and if no solution diverges along the loop. Then, the last path
  need not be tracked, because its endpoint is determined by the other paths. Note that these assumptions are not checked. This has no effect if `save_tubes = true`.
* `threading = true`: Enable multithreading of the path tracking. The number of threads can be limited with `workers`.

The other options are those of [`certify_path`](@ref).
"""
function certify_monodromy_loop(
        F,
        fiber::AbstractVector{<:AbstractVector},
        loop_waypoints::AbstractVector;
        complete_proper_fiber::Bool = false,
        threading::Bool = true, workers::Int = default_workers(threading),
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        progress = :auto, show_progress = nothing,
    )
    option = Progress.option(progress, show_progress)
    return Progress.with(option, :certified_monodromy, F, nothing, :certified_monodromy) do
        _check_preconditioner(preconditioner)
        d = length(fiber)
        d >= 1 || throw(ArgumentError("fiber must contain at least one root"))
        prob = _prepare_certified_problem(F; projective = projective)
        _validate_fiber_dims(fiber, prob.n, "fiber")
        wps = _normalize_loop_waypoints(loop_waypoints, prob.k)
        segs = _build_segments(wps, prob.k)
        ok_base, base_code, base_boxes = _certify_disjoint_base_fiber(
            prob, fiber, segs[1].p0_exact; workers, max_precision
        )
        if !ok_base
            return CertifiedMonodromyLoop(
                false, base_code, Int[], base_boxes,
                CertifiedPathResult[], 0, 0, 0
            )
        end
        _certify_monodromy_loop_compiled(
            prob, fiber, base_boxes, segs;
            complete_proper_fiber, workers, preconditioner, max_steps, max_precision,
            min_step, initial_step, save_tubes
        )
    end
end

Base.@nospecializeinfer @noinline function _certify_monodromy_loop_compiled(
        prob::_CertifiedProblem,
        @nospecialize(fiber::AbstractVector{<:AbstractVector}),
        base_boxes::Vector{CertifiedBox},
        segs::Vector{_ExactSegment};
        complete_proper_fiber::Bool = false,
        workers::Int = Threads.nthreads(:default),
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        leg::Int = 1, legs::Int = 1,
    )
    d = length(fiber)
    p0_exact = segs[1].p0_exact
    allow_d_minus_1 = complete_proper_fiber && d >= 2 && !save_tubes
    cancel = allow_d_minus_1 ? Threads.Atomic{Bool}(false) : nothing

    path_results = Vector{CertifiedPathResult}(undef, d)
    perm = zeros(Int, d)
    matched_targets = fill(false, d)
    matched_count = Threads.Atomic{Int}(0)
    match_lock = ReentrantLock()
    target_collision = Threads.Atomic{Bool}(false)
    counter = _proof_counter(d, leg, legs)

    function _run_one!(ws_w::CertifiedTrackerWorkspace, i::Int)
        res = _track_certified_path!(
            ws_w, fiber[i], segs;
            preconditioner, max_steps, max_precision, min_step, initial_step,
            save_tubes, start_box_pre = base_boxes[i], cancel = cancel
        )
        path_results[i] = res
        if res.certified
            j = _match_end_box_to_base(ws_w, res.end_box, base_boxes, p0_exact, max_precision)
            if j > 0
                lock(match_lock) do
                    if !matched_targets[j]
                        matched_targets[j] = true
                        perm[i] = j
                        c = Threads.atomic_add!(matched_count, 1) + 1
                        if allow_d_minus_1 && c == d - 1 && !target_collision[] && cancel !== nothing
                            cancel[] = true
                        end
                    else
                        target_collision[] = true
                    end
                end
            end
        end
        nothing
    end

    each_path(_cert_workers(prob, workers, d), d) do ws_w, i
        if allow_d_minus_1 && cancel !== nothing && cancel[]
            path_results[i] = CertifiedPathResult(
                false, :cancelled, base_boxes[i], base_boxes[i],
                0, 0, :cdisk, 53, 0, nothing
            )
        else
            _run_one!(ws_w, i)
        end
        counter === nothing || _proof_completed!(counter, path_results[i], perm[i] != 0)
    end

    tot_steps = sum(r -> r.steps, path_results; init = 0)
    tot_rej = sum(r -> r.rejections, path_results; init = 0)

    # Check if all d roots matched bijectively
    n_matched = count(!iszero, perm)
    inferred_root = 0
    if n_matched == d
        # Verify strict bijection
        if sort(perm) == collect(1:d)
            return CertifiedMonodromyLoop(
                true, :certified, perm, base_boxes,
                path_results, tot_steps, tot_rej, 0
            )
        end
        return CertifiedMonodromyLoop(
            false, :matching_failed, perm, base_boxes,
            path_results, tot_steps, tot_rej, 0
        )
    elseif allow_d_minus_1 && n_matched == d - 1 && !target_collision[]
        # Sound (d-1)-of-d deduction ONLY if the remaining path was genuinely cancelled
        # (never if it completed and certified to an external or conflicting root!).
        i_rem = findfirst(iszero, perm)::Int
        rem_res = path_results[i_rem]
        if !rem_res.certified && rem_res.return_code === :cancelled
            j_rem = findfirst(!, matched_targets)::Int
            perm[i_rem] = j_rem
            inferred_root = i_rem
            if sort(perm) == collect(1:d)
                return CertifiedMonodromyLoop(
                    true, :certified, perm, base_boxes,
                    path_results, tot_steps, tot_rej, inferred_root
                )
            end
        end
    end

    any_path_fail = any(r -> !r.certified && r.return_code !== :cancelled, path_results)
    code = any_path_fail ? :path_failed : :matching_failed
    CertifiedMonodromyLoop(
        false, code, perm, base_boxes,
        path_results, tot_steps, tot_rej, inferred_root
    )
end

###############################################################################
## 3. Pure-Julia Schreier–Sims Engine & Atkinson Minimal Block Systems
###############################################################################

@inline function _perm_id(d::Int)
    return collect(1:d)
end

@inline function _perm_is_id(p::Vector{Int})
    @inbounds for i in eachindex(p)
        p[i] == i || return false
    end
    return true
end

# Composition (a ∘ b)[i] = a[b[i]]
@inline function _perm_mul(a::Vector{Int}, b::Vector{Int})
    d = length(a)
    out = Vector{Int}(undef, d)
    @inbounds for i in 1:d
        out[i] = a[b[i]]
    end
    return out
end

@inline function _perm_inv(a::Vector{Int})
    d = length(a)
    out = Vector{Int}(undef, d)
    @inbounds for i in 1:d
        out[a[i]] = i
    end
    return out
end

mutable struct _StabLevel
    beta::Int
    gens::Vector{Vector{Int}}
    orbit::Vector{Int}
    transversal::Dict{Int, Vector{Int}} # ω => u_ω with u_ω[beta] == ω
end

function _rebuild_orbit!(lvl::_StabLevel, d::Int)
    empty!(lvl.orbit)
    empty!(lvl.transversal)
    push!(lvl.orbit, lvl.beta)
    lvl.transversal[lvl.beta] = _perm_id(d)
    head = 1
    while head <= length(lvl.orbit)
        ω = lvl.orbit[head]
        head += 1
        u_ω = lvl.transversal[ω]
        for g in lvl.gens
            γ = g[ω]
            if !haskey(lvl.transversal, γ)
                lvl.transversal[γ] = _perm_mul(g, u_ω)
                push!(lvl.orbit, γ)
            end
        end
    end
    return lvl
end

function _sift_chain(chain::Vector{_StabLevel}, g::Vector{Int})
    cur = g
    for l in 1:length(chain)
        lvl = chain[l]
        ω = cur[lvl.beta]
        u = get(lvl.transversal, ω, nothing)
        u === nothing && return (cur, l)
        # u[beta] == ω => (u^-1 ∘ cur)[beta] == beta
        cur = _perm_mul(_perm_inv(u), cur)
    end
    return (cur, length(chain) + 1)
end

function _first_moved(g::Vector{Int})
    @inbounds for i in eachindex(g)
        g[i] != i && return i
    end
    return 0
end

# Deterministic Schreier–Sims strong generating set construction (exact BigInt order!)
function _schreier_sims(d::Int, raw_gens::Vector{Vector{Int}})
    chain = _StabLevel[]
    # Deduplicate nontrivial generators
    seen = Set{Vector{Int}}()
    gens = Vector{Int}[]
    for g in raw_gens
        length(g) == d || throw(DimensionMismatch("permutation length $(length(g)) != degree $d"))
        _perm_is_id(g) && continue
        if !(g in seen)
            push!(seen, g)
            push!(gens, copy(g))
        end
    end
    isempty(gens) && return (chain, BigInt(1))

    # Helper to insert a nontrivial element g ∈ G^(start_lvl) into the stabilizer chain.
    # Maintains the Schreier–Sims invariant: every strong generator at level j also
    # belongs to G^(1) ≥ G^(2) ≥ … ≥ G^(j), so levels 1..j include it and rebuild orbits.
    function _insert_gen!(g::Vector{Int}, start_lvl::Int)
        cur = g
        ins_lvl = 0
        for l in start_lvl:length(chain)
            lvl = chain[l]
            ω = cur[lvl.beta]
            u = get(lvl.transversal, ω, nothing)
            if u === nothing
                ins_lvl = l
                break
            end
            cur = _perm_mul(_perm_inv(u), cur)
            _perm_is_id(cur) && return 0
        end
        if ins_lvl == 0
            β = _first_moved(cur)
            β == 0 && return 0
            new_lvl = _StabLevel(β, Vector{Int}[cur], Int[], Dict{Int, Vector{Int}}())
            _rebuild_orbit!(new_lvl, d)
            push!(chain, new_lvl)
            ins_lvl = length(chain)
        else
            push!(chain[ins_lvl].gens, cur)
            _rebuild_orbit!(chain[ins_lvl], d)
        end
        # Propagate `cur` (which fixes β_1..β_{ins_lvl-1}) into all shallower levels 1:(ins_lvl-1)
        for k in 1:(ins_lvl - 1)
            if !(cur in chain[k].gens)
                push!(chain[k].gens, cur)
                _rebuild_orbit!(chain[k], d)
            end
        end
        return ins_lvl
    end

    # Seed initial generators at level 1
    for g in gens
        _insert_gen!(g, 1)
    end

    # Close all Schreier generators bottom-up until every level is closed!
    l = length(chain)
    while l >= 1
        lvl = chain[l]
        changed = false
        i_orb = 1
        while i_orb <= length(lvl.orbit)
            ω = lvl.orbit[i_orb]
            u_ω = lvl.transversal[ω]
            j_gen = 1
            while j_gen <= length(lvl.gens)
                s = lvl.gens[j_gen]
                γ = s[ω]
                u_γ = lvl.transversal[γ]
                # Schreier generator h = u_γ^-1 ∘ s ∘ u_ω fixes β_l
                h = _perm_mul(_perm_inv(u_γ), _perm_mul(s, u_ω))
                if !_perm_is_id(h)
                    ins = _insert_gen!(h, l + 1)
                    if ins > 0
                        changed = true
                    end
                end
                j_gen += 1
            end
            i_orb += 1
        end
        if changed
            l = length(chain)
        else
            l -= 1
        end
    end

    ord = BigInt(1)
    for lvl in chain
        ord *= BigInt(length(lvl.orbit))
    end
    return (chain, ord)
end

function _perm_orbits(d::Int, gens::Vector{Vector{Int}})
    visited = falses(d)
    orbs = Vector{Int}[]
    for start in 1:d
        visited[start] && continue
        orb = Int[start]
        visited[start] = true
        head = 1
        while head <= length(orb)
            x = orb[head]
            head += 1
            for g in gens
                y = g[x]
                if !visited[y]
                    visited[y] = true
                    push!(orb, y)
                end
            end
        end
        sort!(orb)
        push!(orbs, orb)
    end
    return orbs
end

# Atkinson's O(d^2 |S|) algorithm for all minimal nontrivial block systems of a transitive group
function _atkinson_minimal_blocks(d::Int, gens::Vector{Vector{Int}})
    d <= 2 && return Vector{Vector{Int}}[]
    all_systems = Vector{Vector{Vector{Int}}}()
    seen_sys = Set{Vector{Vector{Int}}}()

    parent = Vector{Int}(undef, d)
    queue = Tuple{Int, Int}[]
    for ω in 2:d
        for i in 1:d
            parent[i] = i
        end
        empty!(queue)
        parent[ω] = 1
        push!(queue, (1, ω))
        nclasses = d - 1
        head = 1
        while head <= length(queue) && nclasses > 1
            a, b = queue[head]
            head += 1
            for g in gens
                ra = uf_find(parent, g[a])
                rb = uf_find(parent, g[b])
                if ra != rb
                    uf_union!(parent, ra, rb)
                    nclasses -= 1
                    push!(queue, (ra, rb))
                    nclasses == 1 && break
                end
            end
        end
        if 1 < nclasses < d
            buckets = Dict{Int, Vector{Int}}()
            for i in 1:d
                push!(get!(buckets, uf_find(parent, i), Int[]), i)
            end
            sys = sort!([sort!(v) for v in values(buckets)]; by = first)
            if !(sys in seen_sys)
                push!(seen_sys, sys)
                push!(all_systems, sys)
            end
        end
    end
    isempty(all_systems) && return all_systems

    # Keep only MINIMAL nontrivial block systems (no other nontrivial block system properly refines it)
    function _refines(fine::Vector{Vector{Int}}, coarse::Vector{Vector{Int}})
        length(fine) > length(coarse) || return false
        # Every block of `fine` must be contained in a single block of `coarse`
        cmap = Vector{Int}(undef, d)
        for (cid, blk) in enumerate(coarse), x in blk
            cmap[x] = cid
        end
        for blk in fine
            c0 = cmap[blk[1]]
            for x in blk
                cmap[x] == c0 || return false
            end
        end
        return true
    end

    minimal = Vector{Vector{Vector{Int}}}()
    for (i, s) in enumerate(all_systems)
        is_min = true
        for (j, other) in enumerate(all_systems)
            i == j && continue
            if _refines(other, s)
                is_min = false
                break
            end
        end
        is_min && push!(minimal, s)
    end
    sort!(minimal; by = s -> (length(s[1]), s))
    return minimal
end

"""
    CertifiedMonodromyGroup

The result of [`certify_monodromy_group`](@ref). It is the permutation group that is generated by the certified permutations. The group is a subgroup of the monodromy group. Use `π in G` to check
whether a permutation `π` is contained in the group `G`. See also [`group_order`](@ref), [`is_transitive`](@ref), [`is_primitive`](@ref) and [`minimal_block_systems`](@ref).

If the field `certified` is `false`, some of the loops could not be certified. In this case, the group is generated by the remaining loops.
"""
struct CertifiedMonodromyGroup
    certified::Bool
    degree::Int
    generators::Vector{Vector{Int}}
    chain::Vector{_StabLevel}
    order::BigInt
    orbits::Vector{Vector{Int}}
    transitive::Bool
    primitive::Bool
    minimal_blocks::Vector{Vector{Vector{Int}}}
    loops::Vector{CertifiedMonodromyLoop}
end

"""
    group_order(G)

Returns the number of elements of the group `G` as a `BigInt`.
"""
group_order(G::CertifiedMonodromyGroup) = G.order
orbits(G::CertifiedMonodromyGroup) = G.orbits
"""
    is_transitive(G)

Returns `true` if the group `G` acts transitively on the solutions.
"""
is_transitive(G::CertifiedMonodromyGroup) = G.transitive
"""
    is_primitive(G)

Returns `true` if the group `G` acts primitively on the solutions.
"""
is_primitive(G::CertifiedMonodromyGroup) = G.primitive
"""
    minimal_block_systems(G)

Returns the minimal nontrivial block systems of the group `G`. Each block system is a partition of the indices of the solutions.
"""
minimal_block_systems(G::CertifiedMonodromyGroup) = G.minimal_blocks

Base.in(π::AbstractVector{<:Integer}, G::CertifiedMonodromyGroup) = _in_group(π, G)

function _in_group(π, G)
    length(π) == G.degree || return false
    p = Int[Int(x) for x in π]
    # Validate π is a permutation of 1:d
    seen = falses(G.degree)
    @inbounds for x in p
        (1 <= x <= G.degree && !seen[x]) || return false
        seen[x] = true
    end
    rem, _ = _sift_chain(G.chain, p)
    return _perm_is_id(rem)
end

function Base.show(io::IO, G::CertifiedMonodromyGroup)
    return print(
        io, "CertifiedMonodromyGroup(certified=", G.certified,
        ", degree=", G.degree, ", order=", G.order,
        ", transitive=", G.transitive, ", primitive=", G.primitive,
        ", gens=", length(G.generators), ")"
    )
end

function _build_certified_group(d::Int, perms::Vector{Vector{Int}}, loops::Vector{CertifiedMonodromyLoop}, ok::Bool)
    chain, ord = _schreier_sims(d, perms)
    orbs = _perm_orbits(d, perms)
    trans = length(orbs) == 1
    mblocks = trans ? _atkinson_minimal_blocks(d, perms) : Vector{Vector{Vector{Int}}}()
    prim = trans && isempty(mblocks)
    return CertifiedMonodromyGroup(ok, d, perms, chain, ord, orbs, trans, prim, mblocks, loops)
end

"""
    certify_monodromy_group(F, fiber, loops; options...)
    certify_monodromy_group(R::MonodromyResult; nloops = 5, seed = R.seed, options...)

Compute the group that is generated by the permutations along the given `loops`. Every loop is a list of parameters as in [`certify_monodromy_loop`](@ref), and all loops
must start at the same parameters. Returns a [`CertifiedMonodromyGroup`](@ref).

If a [`MonodromyResult`](@ref HomotopyContinuation.Monodromy.MonodromyResult) is given, the permutations are computed for `nloops` random loops. Note that the group can be smaller than the
monodromy group, if there are not enough loops.

The options are those of [`certify_monodromy_loop`](@ref), but for a [`MonodromyResult`](@ref HomotopyContinuation.Monodromy.MonodromyResult) the options `min_step`, `initial_step`, `save_tubes` and `threading` are not available. In addition, `checkpoints` can be used to store intermediate results. See [Checkpoints](@ref).
"""
function certify_monodromy_group(
        F,
        fiber::AbstractVector{<:AbstractVector},
        loops::AbstractVector;
        checkpoints::Union{Nothing, Checkpoints.Destination} = nothing,
        checkpoint_revision::Int = 1,
        complete_proper_fiber::Bool = false,
        threading::Bool = true, workers::Int = default_workers(threading),
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        progress = :auto, show_progress = nothing,
    )
    option = Progress.option(progress, show_progress)
    return Progress.with(option, :certified_monodromy, F, nothing, :certified_monodromy) do
        _certify_monodromy_group(
            F, fiber, loops; checkpoints, checkpoint_revision,
            complete_proper_fiber, workers, projective, preconditioner, max_steps,
            max_precision, min_step, initial_step, save_tubes
        )
    end
end

function _certify_monodromy_group(
        F, fiber, loops; checkpoints, checkpoint_revision,
        complete_proper_fiber, workers, projective, preconditioner, max_steps,
        max_precision, min_step, initial_step, save_tubes
    )
    d = length(fiber)
    d >= 1 || throw(ArgumentError("fiber must contain at least one root"))
    isempty(loops) && return _build_certified_group(d, Vector{Int}[], CertifiedMonodromyLoop[], true)

    prob = _prepare_certified_problem(F; projective = projective)
    _validate_fiber_dims(fiber, prob.n, "fiber")
    norm_loops = [_normalize_loop_waypoints(lp, prob.k) for lp in loops]
    all_segs = [_build_segments(wps, prob.k) for wps in norm_loops]
    p0_exact = all_segs[1][1].p0_exact
    for (li, segs) in enumerate(all_segs)
        _is_same_waypoint(segs[1].p0_exact, p0_exact) || throw(
            ArgumentError(
                "loop $li does not start at the same base parameter as loop 1"
            )
        )
    end

    # Prove base fiber pairwise disjoint ONCE across all loops
    ok_base, base_code, base_boxes = _certify_disjoint_base_fiber(
        prob, fiber, p0_exact; workers, max_precision
    )
    if !ok_base
        bad_loop = CertifiedMonodromyLoop(
            false, base_code, Int[], base_boxes,
            CertifiedPathResult[], 0, 0, 0
        )
        return _build_certified_group(d, Vector{Int}[], [bad_loop], false)
    end

    loop_results = Vector{CertifiedMonodromyLoop}(undef, length(all_segs))
    perms = Vector{Int}[]
    all_ok = true
    settings = (;
        complete_proper_fiber, preconditioner, max_steps, max_precision,
        min_step, initial_step, save_tubes,
    )
    problem_id = isnothing(checkpoints) ? nothing :
        Checkpoints.content_hash((Checkpoints.content_hash(HCCore.extract_modelkit_system(F)), fiber, projective, settings))
    ws = isnothing(checkpoints) ? nothing : CertifiedTrackerWorkspace(prob)
    for (li, segs) in enumerate(all_segs)
        run = _ -> _certify_monodromy_loop_compiled(
            prob, fiber, base_boxes, segs;
            workers, leg = li, legs = length(all_segs), settings...
        )
        if isnothing(checkpoints)
            lr = run(nothing)
        else
            validate = function (loop, _)
                loop.certified && loop.return_code === :certified || return false
                sort(loop.permutation) == collect(1:d) && length(loop.path_results) == d || return false
                for (i, path) in enumerate(loop.path_results)
                    if i == loop.inferred_last_root
                        complete_proper_fiber && !save_tubes && d >= 2 || return false
                        continue
                    end
                    path.certified && _same_checkpoint_root(path.start_box, base_boxes[i]) || return false
                    j = _match_end_box_to_base(ws, path.end_box, base_boxes, p0_exact, max_precision)
                    j == loop.permutation[i] || return false
                end
                return true
            end
            lr = try
                c = checkpoint!(
                    run, checkpoints, :certified_loop, (problem_id, norm_loops[li]);
                    validate, revision = checkpoint_revision
                )
                Progress.observing(:certified_monodromy) && Progress.emit(:checkpoint; stage = :certified_loop, c.source)
                checkpoint_value(c)
            catch err
                # Preserve the ordinary failure result, but never save a failed loop.
                err isa CheckpointRejected && !err.value.certified || rethrow()
                err.value
            end
        end
        loop_results[li] = lr
        if lr.certified
            push!(perms, lr.permutation)
        else
            all_ok = false
        end
    end
    _proof_stage(:computing_group)
    return _build_certified_group(d, perms, loop_results, all_ok)
end

###############################################################################
## 4. Certified Braid Strand Separation (`separate_strands`, `save_tubes = true`)
###############################################################################

"""
    StrandSeparation

A certificate that two paths are separated in a part of the parameter interval. It is returned by [`separate_strands`](@ref).

If `certified` is `true`, then for all `t` in the interval `[t_start, t_end]` of the line segment with index `piece` the real parts (`axis = :real`) or the imaginary parts
(`axis = :imag`) of the chosen coordinate are different for the paths `strand_a` and `strand_b`. If `order = :lt`, the value for `strand_a` is smaller than the value for `strand_b`, and for
`order = :gt` it is larger.
"""
struct StrandSeparation
    certified::Bool
    piece::Int
    t_start::Float64
    t_end::Float64
    strand_a::Int
    strand_b::Int
    axis::Symbol   # :real or :imag
    order::Symbol  # :lt or :gt
end

# Exact segment boundary helper: lift `t0` / `t1` to exact zero-radius Arb without
# discarding widely separated Float64x2 limbs via `get_mid!`.
@noinline function _seg_endpoint_arb(seg::CertifiedTubeSegment, is_end::Bool, prec::Int)
    src_arb = is_end ? seg.t1_arb : seg.t0_arb
    if src_arb !== nothing
        a = Arblib.Arb(prec = max(prec, precision(src_arb)))
        Arblib.set!(a, src_arb)
        return a
    end
    t_dd = is_end ? seg.t1 : seg.t0
    return ModelKit.arb_from_dd_exact(t_dd, prec)
end

# Compute a tight, rigorous Arb enclosure of `τ ∈ [(t_lo - t0)/h, (t_hi - t0)/h]` at precision `prec`.
# Uses `(a_lo + b_hi)/2 ± (b_hi - a_lo)/2` (NEVER `Arblib.union!`, which over-inflates!).
@noinline function _subinterval_tau_arb(
        seg::CertifiedTubeSegment,
        t_lo::Arblib.Arb,
        t_hi::Arblib.Arb,
        prec::Int,
    )
    t0_a = _seg_endpoint_arb(seg, false, prec)
    t1_a = _seg_endpoint_arb(seg, true, prec)
    (Bool(Arblib.ge(t_lo, t0_a)) && Bool(Arblib.le(t_hi, t1_a)) && Bool(Arblib.le(t_lo, t_hi))) ||
        throw(ArgumentError("subinterval [t_lo, t_hi] lies outside certified tube segment [seg.t0, seg.t1]"))
    if seg.t0_arb !== nothing
        h_a = Arblib.Arb(prec = prec); Arblib.set!(h_a, seg.h_arb::Arblib.Arb)
    else
        h_a = Arblib.Arb(prec = prec); Arblib.set!(h_a, seg.h)
    end
    τ_lo_ball = Arblib.Arb(prec = prec)
    τ_hi_ball = Arblib.Arb(prec = prec)
    Arblib.sub!(τ_lo_ball, t_lo, t0_a); Arblib.div!(τ_lo_ball, τ_lo_ball, h_a)
    Arblib.sub!(τ_hi_ball, t_hi, t0_a); Arblib.div!(τ_hi_ball, τ_hi_ball, h_a)

    a_lo = Arblib.Arf(prec = prec); Arblib.get_lbound!(a_lo, τ_lo_ball)
    b_hi = Arblib.Arf(prec = prec); Arblib.get_ubound!(b_hi, τ_hi_ball)
    # Safe clamp of tiny negative roundoff only after proving exact t_lo >= t0_a above.
    Arblib.sgn(a_lo) < 0 && Arblib.zero!(a_lo)
    Arblib.cmp(b_hi, a_lo) < 0 && Arblib.set!(b_hi, a_lo)

    a_arb = Arblib.Arb(prec = prec); Arblib.set!(a_arb, a_lo)
    b_arb = Arblib.Arb(prec = prec); Arblib.set!(b_arb, b_hi)
    mid_arb = Arblib.Arb(prec = prec)
    Arblib.add!(mid_arb, a_arb, b_arb)
    Arblib.mul_2exp!(mid_arb, mid_arb, -1)
    half_arb = Arblib.Arb(prec = prec)
    Arblib.sub!(half_arb, b_arb, a_arb)
    Arblib.mul_2exp!(half_arb, half_arb, -1)
    half_m = Arblib.Mag()
    Arblib.get!(half_m, half_arb)
    Arblib.add_error!(mid_arb, half_m)
    return mid_arb
end

# Rigorously enclose coordinate `coord` (mapped to affine chart 0) of a Disk tube segment
# over exact Arb sub-interval `[t_lo, t_hi] ⊆ [seg.t0, seg.t1]` as a `CDisk`.
function _enclose_tube_subinterval_disk(
        seg::CertifiedTubeSegment,
        t_lo::Arblib.Arb,
        t_hi::Arblib.Arb,
        coord::Int,
        prec::Int,
    )
    n = length(seg.tm)
    τ_arb = _subinterval_tau_arb(seg, t_lo, t_hi, prec)
    τ_mid = Float64(Arblib.midref(τ_arb))
    τ_rad = Float64(Arblib.radref(τ_arb), Arblib.ArbRoundUp)
    τ_half = up(τ_rad + BALL_U * abs(τ_mid) + floatmin(Float64))
    τ_disk = CDisk(ComplexF64(τ_mid, 0.0), τ_half)
    if seg.chart == 0
        p_disk = eval_tm_at(seg.tm[coord], τ_disk)
        return CDisk(p_disk.m, up(p_disk.r + seg.tube_radius[coord]))
    end
    disks = Vector{CDisk}(undef, n)
    @inbounds for k in 1:n
        pk = eval_tm_at(seg.tm[k], τ_disk)
        disks[k] = CDisk(pk.m, up(pk.r + seg.tube_radius[k]))
    end
    mapped = _map_chart_disks(disks, seg.chart, 0)
    return mapped[coord]
end

# Rigorously enclose coordinate `coord` (mapped to affine chart 0) of any tube segment
# over exact Arb sub-interval `[t_lo, t_hi]` as an `Acb` at full precision `prec` (never
# downcasts Arb tubes to Float64, preserving arbitrary-precision strand separation!).
@noinline function _enclose_tube_subinterval_arb(
        seg::CertifiedTubeSegment,
        t_lo::Arblib.Arb,
        t_hi::Arblib.Arb,
        coord::Int,
        prec::Int,
    )
    if seg.tm_arb === nothing
        d_out = _enclose_tube_subinterval_disk(seg, t_lo, t_hi, coord, prec)
        return ModelKit.acb_from_exact(d_out, prec)
    end
    tm_a = seg.tm_arb::Vector{TaylorModel3{Acb}}
    r_a = seg.tube_radius_arb::Vector{Arblib.Arb}
    n = length(tm_a)
    τ_arb = _subinterval_tau_arb(seg, t_lo, t_hi, prec)
    τ_a = Acb(prec = prec)
    Arblib.set!(Arblib.realref(τ_a), τ_arb)
    if seg.chart == 0
        v = eval_tm_at(tm_a[coord], τ_a)
        Arblib.add_error!(v, r_a[coord])
        return v
    end
    vals = Acb[
        let v = eval_tm_at(tm_a[k], τ_a)
            Arblib.add_error!(v, r_a[k]); v
        end for k in 1:n
    ]
    mapped = _map_chart_arb(vals, seg.chart, 0)
    return mapped[coord]
end

@inline function _check_disks_separated(ei::CDisk, ej::CDisk)
    (isfinite(ei) && isfinite(ej)) || return (:none, :none)
    re_i, im_i = real(ei.m), imag(ei.m)
    re_j, im_j = real(ej.m), imag(ej.m)
    if re_i + up(ei.r + 2 * BALL_U * abs(re_i)) < re_j - up(ej.r + 2 * BALL_U * abs(re_j))
        return (:real, :lt)
    elseif re_j + up(ej.r + 2 * BALL_U * abs(re_j)) < re_i - up(ei.r + 2 * BALL_U * abs(re_i))
        return (:real, :gt)
    elseif im_i + up(ei.r + 2 * BALL_U * abs(im_i)) < im_j - up(ej.r + 2 * BALL_U * abs(im_j))
        return (:imag, :lt)
    elseif im_j + up(ej.r + 2 * BALL_U * abs(im_j)) < im_i - up(ei.r + 2 * BALL_U * abs(im_i))
        return (:imag, :gt)
    end
    return (:none, :none)
end

@noinline function _check_acb_separated(ei::Acb, ej::Acb)
    (Bool(Arblib.isfinite(ei)) && Bool(Arblib.isfinite(ej))) || return (:none, :none)
    re_i = Arblib.realref(ei); re_j = Arblib.realref(ej)
    if Bool(Arblib.lt(re_i, re_j))
        return (:real, :lt)
    elseif Bool(Arblib.gt(re_i, re_j))
        return (:real, :gt)
    end
    im_i = Arblib.imagref(ei); im_j = Arblib.imagref(ej)
    if Bool(Arblib.lt(im_i, im_j))
        return (:imag, :lt)
    elseif Bool(Arblib.gt(im_i, im_j))
        return (:imag, :gt)
    end
    return (:none, :none)
end

function _tube_pair_precision(
        segs_i::Vector{CertifiedTubeSegment},
        segs_j::Vector{CertifiedTubeSegment},
    )
    prec = 128
    for s in segs_i
        s.t0_arb !== nothing && (prec = max(prec, precision(s.t0_arb)))
        s.t1_arb !== nothing && (prec = max(prec, precision(s.t1_arb)))
        s.tm_arb !== nothing && (prec = max(prec, precision(s.tm_arb[1].c0)))
    end
    for s in segs_j
        s.t0_arb !== nothing && (prec = max(prec, precision(s.t0_arb)))
        s.t1_arb !== nothing && (prec = max(prec, precision(s.t1_arb)))
        s.tm_arb !== nothing && (prec = max(prec, precision(s.tm_arb[1].c0)))
    end
    return prec
end

# Shared exact-Arb binary bisection finding the largest certified separation subinterval
# `[t_cur, t_hi]` within overlapping tube segments `(si, sj)` (mutates `t_hi` in place).
function _bisect_strand_separation!(
        si::CertifiedTubeSegment,
        sj::CertifiedTubeSegment,
        t_cur::Arblib.Arb,
        t_hi::Arblib.Arb,
        t_mid::Arblib.Arb,
        coordinate::Int,
        prec::Int,
        max_bisections::Int,
    )
    use_arb = (si.tm_arb !== nothing) || (sj.tm_arb !== nothing)
    for _ in 0:max_bisections
        ax, ord = if use_arb
            _check_acb_separated(
                _enclose_tube_subinterval_arb(si, t_cur, t_hi, coordinate, prec),
                _enclose_tube_subinterval_arb(sj, t_cur, t_hi, coordinate, prec),
            )
        else
            _check_disks_separated(
                _enclose_tube_subinterval_disk(si, t_cur, t_hi, coordinate, prec),
                _enclose_tube_subinterval_disk(sj, t_cur, t_hi, coordinate, prec),
            )
        end
        ax !== :none && return (true, ax, ord)
        Arblib.add!(t_mid, t_cur, t_hi)
        Arblib.mul_2exp!(t_mid, t_mid, -1)
        Arblib.get_mid!(t_mid, t_mid)
        (Bool(Arblib.le(t_mid, t_cur)) || Bool(Arblib.ge(t_mid, t_hi))) && break
        Arblib.set!(t_hi, t_mid)
    end
    return (false, :none, :none)
end

"""
    separate_pair_at(res_i::CertifiedPathResult, res_j::CertifiedPathResult, piece, t;
        coordinate = 1, max_bisections = 50)

Compute an interval `[t, t_end]` on which the two paths are separated. Here, `piece` is the index of the line segment. Both paths must be tracked with the option `save_tubes = true`.
Returns a [`StrandSeparation`](@ref). The options are those of [`separate_strands`](@ref).
"""
function separate_pair_at(
        res_i::CertifiedPathResult,
        res_j::CertifiedPathResult,
        piece::Int,
        t::Real;
        strand_a::Int = 1,
        strand_b::Int = 2,
        coordinate::Int = 1,
        max_bisections::Int = 50,
    )
    (res_i.tubes !== nothing && res_j.tubes !== nothing) ||
        throw(ArgumentError("separate_strands requires paths tracked with `save_tubes = true`"))
    segs_i = res_i.tubes[piece]
    segs_j = res_j.tubes[piece]
    prec = _tube_pair_precision(segs_i, segs_j)
    t isa Arblib.Arb && (prec = max(prec, precision(t)))

    t1_i = Arblib.Arb[_seg_endpoint_arb(s, true, prec) for s in segs_i]
    t1_j = Arblib.Arb[_seg_endpoint_arb(s, true, prec) for s in segs_j]
    one_a = Arblib.Arb(prec = prec); Arblib.one!(one_a)
    zero_a = Arblib.Arb(prec = prec); Arblib.zero!(zero_a)
    t_cur = if t isa Arblib.Arb
        a = Arblib.Arb(prec = max(prec, precision(t))); Arblib.set!(a, t); a
    elseif t isa Float64x2
        ModelKit.arb_from_dd_exact(t, prec)
    else
        a = Arblib.Arb(prec = prec); Arblib.set!(a, Float64(t)); a
    end
    (Bool(Arblib.ge(t_cur, zero_a)) && Bool(Arblib.le(t_cur, one_a))) ||
        throw(ArgumentError("t must lie in [0, 1], got $t"))

    ki = 1; nsi = length(segs_i)
    while ki < nsi && Bool(Arblib.ge(t_cur, t1_i[ki]))
        ki += 1
    end
    kj = 1; nsj = length(segs_j)
    while kj < nsj && Bool(Arblib.ge(t_cur, t1_j[kj]))
        kj += 1
    end
    t_hi = Arblib.Arb(prec = prec)
    Arblib.set!(t_hi, Bool(Arblib.le(t1_i[ki], t1_j[kj])) ? t1_i[ki] : t1_j[kj])
    Bool(Arblib.gt(t_hi, one_a)) && Arblib.set!(t_hi, one_a)
    t_mid = Arblib.Arb(prec = prec)
    found, ax, ord = _bisect_strand_separation!(
        segs_i[ki], segs_j[kj], t_cur, t_hi, t_mid, coordinate, prec, max_bisections
    )
    t_hi_f = Bool(Arblib.ge(t_hi, one_a)) ? 1.0 : Float64(t_hi)
    return StrandSeparation(found, piece, Float64(t_cur), t_hi_f, strand_a, strand_b, ax, ord)
end

"""
    separate_strands(paths; coordinate = 1, max_bisections = 50)
    separate_strands(loop::CertifiedMonodromyLoop; coordinate = 1, max_bisections = 50)

Certify that any two of the given paths are separated along the whole parameter interval. For this, the values of a single coordinate of the solutions are compared. This is useful for computing the
braid of a monodromy loop. All paths must be certified and tracked with the option `save_tubes = true`.

Returns a vector of [`StrandSeparation`](@ref)s. For each pair of paths the parameter interval is divided into parts on which either the real parts or the imaginary parts are
ordered. If this is not possible for some part, there is an entry with `certified = false`.

### Options

* `coordinate = 1`: The index of the coordinate.
* `max_bisections = 50`: The maximal number of times an interval is halved.
"""
function separate_strands(
        loop::CertifiedMonodromyLoop;
        coordinate::Int = 1,
        max_bisections::Int = 50,
    )
    return separate_strands(loop.path_results; coordinate, max_bisections)
end

function separate_strands(
        paths::AbstractVector{CertifiedPathResult};
        coordinate::Int = 1,
        max_bisections::Int = 50,
    )
    d = length(paths)
    d >= 2 || return StrandSeparation[]
    all(p -> p.certified && p.tubes !== nothing, paths) ||
        throw(ArgumentError("separate_strands requires all paths to be certified with `save_tubes = true`"))
    npieces = length(paths[1].tubes)
    events = StrandSeparation[]
    for piece in 1:npieces
        for i in 1:(d - 1), j in (i + 1):d
            segs_i = paths[i].tubes[piece]
            segs_j = paths[j].tubes[piece]
            prec = _tube_pair_precision(segs_i, segs_j)
            t1_i = Arblib.Arb[_seg_endpoint_arb(s, true, prec) for s in segs_i]
            t1_j = Arblib.Arb[_seg_endpoint_arb(s, true, prec) for s in segs_j]
            one_a = Arblib.Arb(prec = prec); Arblib.one!(one_a)
            t_cur = Arblib.Arb(prec = prec); Arblib.zero!(t_cur)
            t_hi = Arblib.Arb(prec = prec)
            t_mid = Arblib.Arb(prec = prec)
            ki = 1; nsi = length(segs_i)
            kj = 1; nsj = length(segs_j)
            while Bool(Arblib.lt(t_cur, one_a))
                while ki < nsi && Bool(Arblib.ge(t_cur, t1_i[ki]))
                    ki += 1
                end
                while kj < nsj && Bool(Arblib.ge(t_cur, t1_j[kj]))
                    kj += 1
                end
                Arblib.set!(t_hi, Bool(Arblib.le(t1_i[ki], t1_j[kj])) ? t1_i[ki] : t1_j[kj])
                Bool(Arblib.gt(t_hi, one_a)) && Arblib.set!(t_hi, one_a)
                if !Bool(Arblib.gt(t_hi, t_cur))
                    push!(events, StrandSeparation(false, piece, Float64(t_cur), Float64(t_hi), i, j, :none, :none))
                    break
                end
                found, ax_out, ord_out = _bisect_strand_separation!(
                    segs_i[ki], segs_j[kj], t_cur, t_hi, t_mid, coordinate, prec, max_bisections
                )
                t_lo_f = Float64(t_cur)
                t_hi_f = Bool(Arblib.ge(t_hi, one_a)) ? 1.0 : Float64(t_hi)
                if found && !isempty(events)
                    prev = events[end]
                    if prev.certified && prev.piece == piece &&
                            prev.strand_a == i && prev.strand_b == j &&
                            prev.axis === ax_out && prev.order === ord_out
                        events[end] = StrandSeparation(true, piece, prev.t_start, t_hi_f, i, j, ax_out, ord_out)
                    else
                        push!(events, StrandSeparation(true, piece, t_lo_f, t_hi_f, i, j, ax_out, ord_out))
                    end
                else
                    push!(events, StrandSeparation(found, piece, t_lo_f, t_hi_f, i, j, ax_out, ord_out))
                end
                found || break
                Arblib.set!(t_cur, t_hi)
            end
        end
    end
    return events
end

###############################################################################
## 5. Honest Parallel-Slice Trace Test (WP-CERT4)
###############################################################################

"""
    CertifiedTraceResult

The result of [`certify_parallel_trace`](@ref). The field `status` can have the following values:

* `:certified_incomplete`: It is proven that at least one solution is missing.
* `:certified_complete`: It is proven that all solutions are given. This is only the case if the number of distinct solutions is equal to the Bézout number.
* `:heuristic_complete`: The trace is zero up to the error bounds. This indicates that all solutions are given, but it is not a proof.
* `:inconclusive`: The solutions or the paths could not be certified, or the trace test is not applicable.

The fields `defect_lower_bound` and `defect_upper_bound` are bounds for the absolute value of the trace, and `bezout_bound` is the Bézout number.
The fields `certified_paths` and `total_paths` are the number of certified paths and the number of all paths.
"""
struct CertifiedTraceResult
    status::Symbol
    defect_enclosure::Vector{CDisk}
    defect_arb::Union{Nothing, Vector{Acb}}
    defect_lower_bound::Float64
    defect_upper_bound::Float64
    certified_paths::Int
    total_paths::Int
    bezout_bound::Union{Nothing, BigInt}
end

function Base.show(io::IO, r::CertifiedTraceResult)
    print(
        io, "CertifiedTraceResult(status=:", r.status,
        ", defect∈[", r.defect_lower_bound, ", ", r.defect_upper_bound, "]",
        ", paths=", r.certified_paths, "/", r.total_paths
    )
    r.bezout_bound !== nothing && print(io, ", bezout=", r.bezout_bound)
    return print(io, ")")
end

# Compute deterministic Bézout bound ∏ d_i for a square polynomial system (or nothing if non-polynomial)
function _bezout_bound(F_sys::ModelKit.System)
    m, n = size(F_sys)
    (m == n && ModelKit.is_polynomial(F_sys)) || return nothing
    degs = ModelKit.degrees(F_sys)
    any(d -> d < 0, degs) && return nothing
    return prod(BigInt(d) for d in degs; init = BigInt(1))
end

# Convert any finite scalar (Float64, Float64x2, Rational, Integer, BigFloat, Complex) to
# an exact `Complex{Rational{BigInt}}` so `p0 + δ * dir` has ZERO floating-point collinearity drift!
@inline function _to_exact_real_rat(x::Real)
    x isa Rational{BigInt} && return x
    x isa Rational && return Rational{BigInt}(numerator(x), denominator(x))
    x isa Integer && return Rational{BigInt}(BigInt(x), BigInt(1))
    x isa Float64x2 && return Rational{BigInt}(x._limbs[1]) + Rational{BigInt}(x._limbs[2])
    x isa AbstractFloat && return Rational{BigInt}(x)
    return Rational{BigInt}(BigFloat(x))
end
@inline function _to_exact_complex_rat(z::Number)
    return Complex{Rational{BigInt}}(_to_exact_real_rat(real(z)), _to_exact_real_rat(imag(z)))
end

# Rigorous enclosure of asymmetric affine trace slope difference:
#   Δ_slope(S) = (s(δ₁) - s(0)) / δ₁ - (s(δ₂) - s(0)) / δ₂,   s(δ) = ∑_{x ∈ S} x(δ)
# Computed at 128+ bit Arb precision so cancellation never masks a genuine missing root!
function _compute_asymmetric_trace_defect(
        boxes0::Vector{CertifiedBox},
        boxes1::Vector{CertifiedBox},
        boxes2::Vector{CertifiedBox},
        δ1::Number,
        δ2::Number,
    )
    d = length(boxes0)
    n = length(boxes0[1].center)
    prec = 128
    for b in (boxes0, boxes1, boxes2), bi in b
        if bi.center_arb !== nothing
            prec = max(prec, precision(bi.center_arb[1]))
        end
    end

    s0 = [Acb(prec = prec) for _ in 1:n]
    s1 = [Acb(prec = prec) for _ in 1:n]
    s2 = [Acb(prec = prec) for _ in 1:n]
    for j in 1:d
        e0, _ = _box_as_arb(boxes0[j], prec); e0 = _map_chart_arb(e0, boxes0[j].chart, 0)
        e1, _ = _box_as_arb(boxes1[j], prec); e1 = _map_chart_arb(e1, boxes1[j].chart, 0)
        e2, _ = _box_as_arb(boxes2[j], prec); e2 = _map_chart_arb(e2, boxes2[j].chart, 0)
        for i in 1:n
            Arblib.add!(s0[i], s0[i], e0[i])
            Arblib.add!(s1[i], s1[i], e1[i])
            Arblib.add!(s2[i], s2[i], e2[i])
        end
    end

    δ1_a = ModelKit.acb_from_exact(δ1, prec)
    δ2_a = ModelKit.acb_from_exact(δ2, prec)
    inv_δ1 = Acb(prec = prec); Arblib.inv!(inv_δ1, δ1_a)
    inv_δ2 = Acb(prec = prec); Arblib.inv!(inv_δ2, δ2_a)

    defect_arb = Vector{Acb}(undef, n)
    defect_cd = Vector{CDisk}(undef, n)
    max_lb = 0.0
    max_ub = 0.0
    tmp1 = Acb(prec = prec)
    tmp2 = Acb(prec = prec)
    abs_a = Arblib.Arb(prec = prec)
    lb_arf = Arblib.Arf(prec = prec)
    ub_arf = Arblib.Arf(prec = prec)
    proven_nonzero = false

    for i in 1:n
        Arblib.sub!(tmp1, s1[i], s0[i])
        Arblib.mul!(tmp1, tmp1, inv_δ1)
        Arblib.sub!(tmp2, s2[i], s0[i])
        Arblib.mul!(tmp2, tmp2, inv_δ2)
        Δi = Acb(prec = prec)
        Arblib.sub!(Δi, tmp1, tmp2)
        defect_arb[i] = Δi
        if !Bool(Arblib.contains_zero(Δi))
            proven_nonzero = true
        end
        Arblib.abs!(abs_a, Δi)
        Arblib.get_lbound!(lb_arf, abs_a)
        Arblib.get_ubound!(ub_arf, abs_a)
        lbi = max(0.0, Float64(lb_arf, RoundDown))
        ubi = Float64(ub_arf, RoundUp)
        lbi > max_lb && (max_lb = lbi)
        ubi > max_ub && (max_ub = ubi)
        defect_cd[i] = outer_ball(Δi)
    end
    return (proven_nonzero, defect_cd, defect_arb, max_lb, max_ub)
end

# Keep the original label order even when transport to the other slice fails.
struct _CertifiedPartitionTraces
    base::Vector{CertifiedBox}
    first::Vector{CertifiedBox}
    second::Vector{CertifiedBox}
    valid::BitVector
    tracked_paths::Int
end

function _certified_partition_traces(base, r1, r2; indices = eachindex(base), moved = 0)
    valid = falses(length(base))
    first, second = copy(base), copy(base)
    for (i, j) in enumerate(indices)
        valid[j] = r1[i].certified && r2[i].certified
        first[j], second[j] = r1[i].end_box, r2[i].end_box
    end
    return _CertifiedPartitionTraces(base, first, second, valid, moved + 2length(indices))
end

function _certified_trace_verdict(t::_CertifiedPartitionTraces, group, δ1, δ2, tol)
    all(j -> t.valid[j], group) || return (:inconclusive, NaN)
    nonzero, _, _, lb, ub = _compute_asymmetric_trace_defect(
        t.base[group], t.first[group], t.second[group], δ1, δ2
    )
    nonzero && return (:certified_incomplete, lb)
    return (ub < tol ? :heuristic_complete : :inconclusive, ub)
end

# Construct both translations in exact arithmetic so that they remain
# collinear when the tracker increases precision.
function _certified_trace_parameters(p, b_indices, scale, δ1, δ2, rng)
    p1, p2 = copy(p), copy(p)
    for j in b_indices
        d = _to_exact_complex_rat(scale * cis(2π * rand(rng)))
        p1[j] = p[j] + δ1 * d
        p2[j] = p[j] + δ2 * d
    end
    return p1, p2
end

function _certified_trace_moves(prob, points, boxes, p, p1, p2, workers)
    r1 = _certify_paths_compiled(
        prob, points, [_make_exact_segment(p, p1)];
        workers, start_boxes = boxes
    )
    r2 = _certify_paths_compiled(
        prob, points, [_make_exact_segment(p, p2)];
        workers, start_boxes = boxes
    )
    return r1, r2
end

function _certified_tilted_traces(prob, points, boxes, p, b_indices, scale, δ1, δ2, seed, workers)
    # Sampling another orientation must not change the sequence of monodromy loops.
    rng = Random.Xoshiro(UInt64(seed) ⊻ 0x8db43fa23ce913b7)
    L = HCCore.sample_scaled_subspace(prob.n, length(b_indices), scale, rng)
    # Move a quarter of the way to a random slice. Both row frames are
    # orthonormal, so σ_min((1-t)A + tB) ≥ 1 - 2t ≥ 1/2 along the move.
    # This changes the orientation without a long trip to a distant fiber.
    target = HCCore.subspace_to_params(L)
    q = Any[(3 * p[j] + _to_exact_complex_rat(target[j])) / 4 for j in eachindex(p)]
    moved = _certify_paths_compiled(
        prob, points, [_make_exact_segment(p, q)];
        workers, start_boxes = boxes
    )
    indices = findall(r -> r.certified, moved)
    base = CertifiedBox[r.end_box for r in moved]
    isempty(indices) && return _CertifiedPartitionTraces(base, base, base, falses(length(base)), length(base))

    # Both translations must start from the very boxes reached by the move.
    # Recertifying approximate centers alone could change the witness labels.
    starts = base[indices]
    xs = [b.center for b in starts]
    qscale = max(1.0, LinearAlgebra.norm(ComplexF64.(view(q, b_indices))))
    q1, q2 = _certified_trace_parameters(q, b_indices, qscale, δ1, δ2, rng)
    r1, r2 = _certified_trace_moves(prob, xs, starts, q, q1, q2, workers)
    return _certified_partition_traces(base, r1, r2; indices, moved = length(points))
end

# Symbolically verify that `F(x; p0 + δ * direction)` is a polynomial parallel affine-linear
# slice family: `F` is polynomial, and every equation depending on an active parameter `p_j`
# (`direction[j] != 0`) is affine-linear in `x` with active parameters entering only as
# additive constant shifts (no `x * p_j` or `p_j * p_k` coupling).
function _is_parallel_affine_slice_family(sys::ModelKit.System, direction::AbstractVector)
    ModelKit.is_polynomial(sys) || return false
    active_ids = Set{Int32}()
    for (j, d) in enumerate(direction)
        !iszero(d) && push!(active_ids, sys.parameters[j].expr_id)
    end
    isempty(active_ids) && return false
    var_ids = Set{Int32}(v.expr_id for v in sys.variables)
    all_vars = vcat(sys.variables, sys.parameters)
    eqs = isempty(ModelKit.definitions(sys)) ? ModelKit.expressions(sys) : ModelKit.inline_defs(sys)
    active_pvars = [sys.parameters[j] for (j, d) in enumerate(direction) if !iszero(d)]
    for eq in eqs
        vs = ModelKit.variables(eq)
        touches_active = any(v -> v.expr_id in active_ids, vs)
        touches_active || continue
        # Check ∂eq/∂p_j is independent of all variables `x` and all active parameters
        for pv in active_pvars
            dp = ModelKit.differentiate(eq, pv)
            iszero(dp) && continue
            for dv in ModelKit.variables(dp)
                (dv.expr_id in var_ids || dv.expr_id in active_ids) && return false
            end
        end
        # Check `eq` has degree <= 1 in `x` (all second partials ∂²eq/∂x_a∂x_b == 0)
        for a in eachindex(sys.variables)
            da = ModelKit.differentiate(eq, sys.variables[a])
            iszero(da) && continue
            any(v -> v.expr_id in var_ids, ModelKit.variables(da)) && return false
        end
    end
    return true
end

"""
    certify_parallel_trace(F, solutions, p0, direction; options...)
    certify_parallel_trace(F, solutions, L::LinearSubspace; direction = nothing, options...)

Perform a trace test to check whether `solutions` are all solutions of ``F(x; p₀) = 0``, where all paths are certified. Returns a [`CertifiedTraceResult`](@ref).

Here, the parameters ``p₀ + δv`` with the vector ``v`` given by `direction` must define a family of parallel linear subspaces. If all solutions are given, their sum ``s(δ)`` is an affine linear
function in ``δ``. To check this, we compute ``(s(δ₁) - s(0))/δ₁ - (s(δ₂) - s(0))/δ₂`` using interval arithmetic. If this is not zero, at least one solution is missing.

If a [`LinearSubspace`](@ref) `L` is given, the intersection of `L` with the variety of `F` is considered, and `L` is moved in the given `direction`. By default, a fixed generic direction is used.

### Options

* `δ1 = 0.13 + 0.17im` and `δ2 = -0.19 + 0.11im`: The two values for ``δ``. They must be different and nonzero, and their sum must not be zero.
* `threading = true`: Enable multithreading of the path tracking. The number of threads can be limited with `workers`.
* `projective = false`, `preconditioner = :taylor1`, `max_steps = 50_000` and `max_precision = 1024`: See [`certify_path`](@ref).
"""
function certify_parallel_trace(
        F,
        subset::AbstractVector{<:AbstractVector},
        p0::AbstractVector,
        direction::AbstractVector;
        δ1::Number = 0.13 + 0.17im,
        δ2::Number = -0.19 + 0.11im,
        threading::Bool = true, workers::Int = default_workers(threading),
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        assume_valid_pencil::Bool = false,
    )
    d = length(subset)
    d >= 1 || throw(ArgumentError("subset must contain at least one root"))
    δ1_f = ComplexF64(δ1); δ2_f = ComplexF64(δ2)
    (abs(δ1_f) > 0 && abs(δ2_f) > 0 && abs(δ1_f - δ2_f) > 0 && abs(δ1_f + δ2_f) > 1.0e-6 * max(abs(δ1_f), abs(δ2_f))) ||
        throw(ArgumentError("δ1 and δ2 must be distinct, nonzero, and asymmetric (δ1 + δ2 ≠ 0)"))
    prob = _prepare_certified_problem(F; projective = projective)
    k = prob.k
    length(p0) == k && length(direction) == k ||
        throw(DimensionMismatch("p0 and direction must have length $k"))

    # Construct exact collinear rational endpoints p1 = p0 + δ1*dir, p2 = p0 + δ2*dir so
    # Float64 rounding can NEVER break collinearity (p1-p0)/δ1 == (p2-p0)/δ2 when tracking
    # escalates to 128+ bit Arb!
    δ1_rat = _to_exact_complex_rat(δ1)
    δ2_rat = _to_exact_complex_rat(δ2)
    p0_rat = Complex{Rational{BigInt}}[_to_exact_complex_rat(p0[j]) for j in 1:k]
    dir_rat = Complex{Rational{BigInt}}[_to_exact_complex_rat(direction[j]) for j in 1:k]
    p0_ex = Any[p0_rat[j] for j in 1:k]
    p1_ex = Any[p0_rat[j] + δ1_rat * dir_rat[j] for j in 1:k]
    p2_ex = Any[p0_rat[j] + δ2_rat * dir_rat[j] for j in 1:k]

    # 1. Prove all d base solutions are certified and pairwise disjoint!
    ok_base, _, boxes0 = _certify_disjoint_base_fiber(prob, subset, p0_ex; workers, max_precision)
    bez = prob.is_overdetermined ? nothing : _bezout_bound(prob.charts[1].sys_exact)
    if !ok_base
        return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, 0, 2 * d, bez)
    end

    # 2. Deterministic global root-count saturation (ONLY source of `:certified_complete`!)
    if bez !== nothing && BigInt(d) == bez
        return CertifiedTraceResult(
            :certified_complete, zeros(CDisk, prob.n), nothing,
            0.0, 0.0, 0, 0, bez
        )
    end

    # 3. Track all d roots along 0 -> δ1 and 0 -> δ2 with certified polydisk tracker
    seg1 = _ExactSegment[_make_exact_segment(p0_ex, p1_ex)]
    seg2 = _ExactSegment[_make_exact_segment(p0_ex, p2_ex)]
    res1 = _certify_paths_compiled(
        prob, subset, seg1;
        workers, preconditioner, max_steps, max_precision, start_boxes = boxes0
    )
    res2 = _certify_paths_compiled(
        prob, subset, seg2;
        workers, preconditioner, max_steps, max_precision, start_boxes = boxes0
    )
    n_cert = count(r -> r.certified, res1) + count(r -> r.certified, res2)
    if n_cert < 2 * d
        return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, n_cert, 2 * d, bez)
    end

    boxes1 = CertifiedBox[r.end_box for r in res1]
    boxes2 = CertifiedBox[r.end_box for r in res2]
    proven_nonzero, def_cd, def_arb, lb, ub = _compute_asymmetric_trace_defect(
        boxes0, boxes1, boxes2, δ1_rat, δ2_rat
    )

    valid_slice = assume_valid_pencil || _is_parallel_affine_slice_family(prob.charts[1].sys_exact, direction)
    status = if proven_nonzero
        valid_slice ? :certified_incomplete : :inconclusive
    else
        valid_slice ? :heuristic_complete : :inconclusive
    end
    return CertifiedTraceResult(status, def_cd, def_arb, lb, ub, n_cert, 2 * d, bez)
end

# Convenience overload for `LinearSubspace` slices: shifts `b -> b + δ * v_b` in `A x = b`.
function certify_parallel_trace(
        F_orig,
        subset::AbstractVector{<:AbstractVector},
        L0::LinearSubspace;
        direction::Union{Nothing, AbstractVector} = nothing,
        δ1::Number = 0.13 + 0.17im,
        δ2::Number = -0.19 + 0.11im,
        threading::Bool = true, workers::Int = default_workers(threading),
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
    )
    c = codim(L0)
    n = ambient_dim(L0)
    F_slice = HCCore.build_slice_system(F_orig, c)
    p0 = HCCore.subspace_to_params(L0)
    b_scale = max(1.0, LinearAlgebra.norm(L0.b))
    dir_b = if direction === nothing
        # Deterministic complex generic direction in b-space (never purely real/axis-aligned)
        rng = Random.Xoshiro(0x9e3779b97f4a7c15)
        ComplexF64[b_scale * cis(2π * rand(rng)) for _ in 1:c]
    else
        length(direction) == c || throw(DimensionMismatch("expected slice direction of length $c"))
        ComplexF64.(direction)
    end
    full_dir = zeros(ComplexF64, length(p0))
    b_indices = (c * n + 1):(c * (n + 1))
    @inbounds for (k, idx) in enumerate(b_indices)
        full_dir[idx] = dir_b[k]
    end
    return certify_parallel_trace(
        F_slice, subset, p0, full_dir;
        δ1, δ2, workers, projective, preconditioner, max_steps, max_precision
    )
end
