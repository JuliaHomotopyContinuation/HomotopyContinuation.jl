# High-level multi-threaded, projective, and ResultIterator orchestration for `certify`.
# The core Krawczyk/Arb/KD-tree certification engine lives in `HomotopyContinuation.Certification`.

Base.@constprop :aggressive function certify(
        F::System, xs, p::Union{Nothing, AbstractVector} = nothing;
        summary::Bool = false, cache::Union{Nothing, CertifyCache} = nothing, kwargs...
    )
    G = isnothing(cache) ? InterpretedSystem(F) : Certification.checked_cache_system(F, cache)
    if summary
        return isnothing(cache) ?
            certify(G, xs, p; summary = true, kwargs...)::CertificationSummary :
            certify(G, xs, p; summary = true, cache, kwargs...)::CertificationSummary
    end
    return isnothing(cache) ?
        certify(G, xs, p; summary = false, kwargs...) :
        certify(G, xs, p; summary = false, cache, kwargs...)
end
Base.@constprop :aggressive certify(
    F::InterpretedSystem, xs::AbstractVector{<:AbstractVector},
    p::Union{Nothing, AbstractVector} = nothing;
    summary::Bool = false, kwargs...
) = _certify_inputs(F, xs, p; summary, kwargs...)
Base.@constprop :aggressive certify(
    F::InterpretedSystem, x::AbstractVector{<:Number},
    p::Union{Nothing, AbstractVector} = nothing;
    summary::Bool = false, kwargs...
) = _certify_inputs(F, [x], p; summary, kwargs...)
Base.@constprop :aggressive certify(
    F::Union{System, InterpretedSystem}, xs, p::Union{Nothing, AbstractVector}, cache::CertifyCache;
    summary::Bool = false, kwargs...
) = certify(F, xs, p; summary, cache, kwargs...)

Base.@constprop :aggressive function _certify_inputs(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        @nospecialize(workers = nothing), @nospecialize(threading = nothing),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing),
        @nospecialize(target_parameters = nothing), default_workers::Int = _default_workers(),
        summary::Bool = false, batch_size::Int = 256, extended_certificate::Bool = false,
        @nospecialize(cache::Union{Nothing, CertifyCache} = nothing),
        refine_solution::Bool = true, projective::Bool = size(F, 1) < size(F, 2),
        @nospecialize(variable_groups = nothing), kwargs...
    )
    _no_more_keywords(:certify, _certify_inputs, kwargs)
    if summary
        return _certify_inputs_run(
            F, xs, p, level, max_precision, workers, threading, progress, show_progress,
            target_parameters, default_workers, true, batch_size, cache, refine_solution,
            projective, variable_groups
        )::CertificationSummary
    end
    return _certify_inputs_run(
        F, xs, p, level, max_precision, workers, threading, progress, show_progress,
        target_parameters, default_workers, false, batch_size, cache, refine_solution,
        projective, variable_groups
    )::CertificationResult
end

Base.@nospecializeinfer @noinline function _certify_inputs_run(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, @nospecialize(workers), @nospecialize(threading),
        @nospecialize(progress), @nospecialize(show_progress),
        @nospecialize(target_parameters), default_workers::Int,
        summary::Bool, batch_size::Int, @nospecialize(cache),
        refine_solution::Bool, projective::Bool, @nospecialize(variable_groups)
    )
    F, chart = projective ? _certify_on_chart(F, variable_groups) : (F, nothing)
    # As in v2, show progress by default, but only on a live terminal and
    # never inside another computation with its own progress display.
    option = Progress.option(progress, show_progress)
    show = option === :auto ?
        !haskey(task_local_storage(), Progress.Observer) && Progress.live_terminal(stderr) :
        isnothing(option) ? false : option
    with_single_blas_thread() do
        _certify_inputs_impl(
            F, xs, p, level, max_precision, workers, threading, show,
            target_parameters, default_workers, summary, batch_size, cache, refine_solution, chart
        )
    end
end

Base.@nospecializeinfer @noinline function _certify_on_chart(@nospecialize(F), @nospecialize(groups))
    sys = _unwrap_modelkit_system(F)
    patched = _projective_input(sys, groups, 0)
    patched === sys && return F, nothing
    InterpretedSystem(patched), _chart_scaling(sys, patched, groups)
end

Base.@nospecializeinfer @noinline function _certify_inputs_impl(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, @nospecialize(workers), @nospecialize(threading),
        @nospecialize(show_progress), @nospecialize(target_parameters),
        default_workers::Int, summary::Bool, batch_size::Int, @nospecialize(cache),
        refine_solution::Bool, @nospecialize(chart)
    )
    isnothing(p) || isnothing(target_parameters) ||
        throw(ArgumentError("provide parameters either by position or with target_parameters"))
    q = isnothing(p) ? target_parameters : p
    nw = _worker_count(workers, threading, default_workers)
    show_progress === false && return _certify_points_impl(
        F, xs, q, level, max_precision, nw,
        summary, batch_size, false, cache, refine_solution, chart
    )
    Progress.with(show_progress, :certification, F, nothing, :solve) do
        Progress.solve_stage(:certification, length(xs))
        _certify_points_impl(
            F, xs, q, level, max_precision, nw, summary, batch_size,
            true, cache, refine_solution, chart
        )
    end
end

Base.@nospecializeinfer function _certify_points(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool = false, @nospecialize(cache = nothing),
        refine_solution::Bool = true
    )
    _certify_points_impl(
        F, xs, p, level, max_precision, workers, summary, batch_size,
        show_progress, cache, refine_solution
    )
end

Base.@nospecializeinfer @noinline function _certify_points_impl(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool, @nospecialize(chart = nothing)
    )
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    workers > 0 && batch_size > 0 || throw(ArgumentError("workers and batch_size must be positive"))
    if length(ModelKit.parameters(F)) != (isnothing(p) ? 0 : length(p))
        xs isa ResultIterator && throw(DimensionMismatch("invalid parameter count"))
        throw(ArgumentError("invalid parameter count"))
    end
    # Construct worker tapes only once, even when the input has many batches.
    nw = min(workers, Threads.nthreads(:default), batch_size, max(1, length(xs)))
    if !isnothing(cache)
        F = Certification.checked_cache_system(F, cache)
    end
    first_cache = isnothing(cache) ? certify_cache(F) : cache
    caches = [k == 1 ? first_cache : certify_cache(worker_system(F)) for k in 1:nw]
    options = (; level, max_precision, refine_solution, real_system = is_real_cert_system(F, p))
    if summary
        return @cold _certify_summary_batches(F, xs, p, caches, options, batch_size, show_progress, chart)::CertificationSummary
    end
    _certify_batches(xs, p, caches, options, batch_size, nothing, show_progress, chart)
end

# Keep one producer for ResultIterator. Its solver owns mutable workspaces.

@noinline function _certify_summary_batches(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        caches::Vector{CertifyCache}, @nospecialize(options), batch_size::Int,
        show_progress::Bool, @nospecialize(chart)
    )::CertificationSummary
    return mktemp() do _, io
        store = Certification.RootStore(io, size(F, 2), batch_size, Int64[], SolutionCertificate[])
        d = DistinctCertifiedSolutions(F, p, store, Certification.RootIndex(size(F, 2)), Int[], 0, 0, false)
        _certify_batches(xs, p, caches, options, batch_size, d, show_progress, chart)
    end
end
Certification.cert_candidates(it::ResultIterator) =
    (isnothing(r.x_ext) ? r.x : r.x_ext for r in it if is_nonsingular(r))

struct _CertBatchOpts
    level::Symbol
    max_precision::Int
    refine_solution::Bool
    real_system::Bool
end

mutable struct _CertBatchState
    const cs::Vector{SolutionCertificate}
    const real_ids::BitSet
    const nonreal_ids::BitSet
    const points::Vector{Any}
    const dim::Int
    const total::Int
    const is_iterator::Bool
    const show_progress::Bool
    ncert::Int
    nreal_cert::Int
    nnonreal_cert::Int
    nfailed::Int
    done::Int
    seen::Int
end

function _cert_batch_report(st::_CertBatchState, @nospecialize(d))
    Progress.observing(:monodromy) && return
    counts = (;
        certified = st.ncert, real_certified = st.nreal_cert,
        nonreal_certified = st.nnonreal_cert, failed = st.nfailed,
        paths = st.seen, iterator = Int(st.is_iterator),
        (
            isnothing(d) ? (;) : (;
                    distinct = length(d), distinct_real = length(st.real_ids),
                    distinct_nonreal = length(st.nonreal_ids),
                    spilled = length(d.roots.offsets), file_bytes = position(d.roots.io),
                )
        )...,
    )
    Progress.emit(:batch; stage = :certification, done = st.seen, total = st.total, leg = 1, legs = 1, counts)
    return nothing
end

struct _CertBatchTask{P}
    cs::Vector{SolutionCertificate}
    points::Vector{Any}
    p::P
    opts::_CertBatchOpts
    base::Int
    done::Int
    keep_candidate::Bool
end
function (t::_CertBatchTask)(cc::CertifyCache, j::Int)
    pt = t.points[j]
    o = t.opts
    c = certify_endpoint!(
        cc, pt, t.p, t.done + j;
        level = o.level, max_precision = o.max_precision,
        refine_solution = o.refine_solution, real_system = o.real_system
    )
    t.cs[t.base + j] = t.keep_candidate ? Certification.with_candidate(c, pt) : c
    return nothing
end

function _cert_batch_flush!(
        st::_CertBatchState, @nospecialize(p), caches::Vector{CertifyCache},
        opts::_CertBatchOpts, @nospecialize(d)
    )
    points = st.points
    n = length(points)
    n == 0 && return nothing
    dim = st.dim
    for x in points
        length(x) == dim || throw(DimensionMismatch("invalid point dimension"))
    end
    cs = st.cs
    base = isnothing(d) ? st.done : 0
    resize!(cs, base + n)
    task = _CertBatchTask(cs, points, p, opts, base, st.done, isnothing(d))
    each_path(task, view(caches, 1:min(n, length(caches))), n)
    st.done += n
    empty!(points)
    isnothing(d) && !st.show_progress && return nothing
    first_cache = caches[1]
    for j in (base + 1):(base + n)
        c = cs[j]
        if !is_certified(c)
            st.nfailed += 1
            continue
        end
        st.ncert += 1
        representative = 0
        if !isnothing(d)
            _, _, representative, _ = Certification.insert_certificate!(
                d, c;
                level = opts.level, max_precision = opts.max_precision, cache = first_cache
            )
        end
        if is_real(c)
            st.nreal_cert += 1
            isnothing(d) || push!(st.real_ids, representative)
        elseif Certification.proven_nonreal(c)
            st.nnonreal_cert += 1
            isnothing(d) || push!(st.nonreal_ids, representative)
        end
    end
    st.show_progress && _cert_batch_report(st, d)
    return nothing
end

Base.@nospecializeinfer @noinline function _certify_batches(
        @nospecialize(xs), @nospecialize(p),
        caches::Vector{CertifyCache}, @nospecialize(options), batch_size::Int, @nospecialize(d),
        show_progress::Bool, @nospecialize(chart)
    )
    opts = _CertBatchOpts(
        options.level, options.max_precision, options.refine_solution, options.real_system
    )
    dim = size(caches[1].F, 2)
    points = Any[]
    sizehint!(points, batch_size)
    st = _CertBatchState(
        SolutionCertificate[], BitSet(), BitSet(), points, dim, length(xs),
        xs isa ResultIterator, show_progress, 0, 0, 0, 0, 0, 0
    )
    if xs isa ResultIterator
        for r in xs
            st.seen += 1
            if is_nonsingular(r)
                raw = isnothing(r.x_ext) ? r.x : r.x_ext
                push!(points, isnothing(chart) ? raw : _normalize_start(chart, raw))
                length(points) == batch_size && _cert_batch_flush!(st, p, caches, opts, d)
            elseif show_progress && st.seen % batch_size == 0
                _cert_batch_report(st, d)
            end
        end
        _cert_batch_flush!(st, p, caches, opts, d)
        show_progress && _cert_batch_report(st, d)
    else
        for x in xs
            st.seen += 1
            push!(points, isnothing(chart) ? x : _normalize_start(chart, x))
            length(points) == batch_size && _cert_batch_flush!(st, p, caches, opts, d)
        end
        _cert_batch_flush!(st, p, caches, opts, d)
    end
    if isnothing(d)
        classes, undecided = distinct_classes(st.cs)
        if !isempty(undecided) && opts.level === :full
            classes, undecided = @cold Certification.tighten_undecided_certificates!(
                st.cs, undecided, caches[1], p, opts.real_system, opts.max_precision
            )::Tuple{Vector{Int}, Vector{Tuple{Int, Int}}}
        end
        return CertificationResult(st.cs, classes, undecided, caches[1].F.cache.f64.eval.sequence)
    end
    store = d.roots
    seekend(store.io)
    return CertificationSummary(
        st.ncert, st.nreal_cert, st.nnonreal_cert, st.nfailed, length(d),
        length(st.real_ids), length(st.nonreal_ids), d.undecided, length(store.offsets), position(store.io)
    )
end

function _projected_certificates(F::InterpretedSystem, p, R, points, workers)
    n = length(points)
    n > 0 && workers > 0 || return nothing
    nw = min(n, workers, Threads.nthreads(:default))
    caches = [certify_cache(k == 1 ? F : worker_system(F)) for k in 1:nw]
    real_system = all(isreal, R) && is_real_cert_system(F, p)
    cs = Vector{SolutionCertificate}(undef, n)
    each_path(caches, n) do c, i
        cert = Certification.projected_certificate!(c, points[i], p, R, i, real_system)
        cs[i] = isnothing(cert) ? SolutionCertificate(i, points[i]) : cert
    end
    all(is_certified, cs) || return nothing
    classes, undecided = distinct_classes(cs)
    isempty(undecided) || return nothing
    return CertificationResult(cs, classes, undecided)
end
