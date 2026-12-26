# High-level multi-threaded, projective, and ResultIterator orchestration for `certify`.
# The core Krawczyk/Arb/KD-tree certification engine lives in `HomotopyContinuation.Certification`.

Base.@constprop :aggressive function certify(
        F::System, xs, p = nothing; cache::Union{Nothing, CertifyCache} = nothing, kwargs...
    )
    isnothing(cache) && return certify(InterpretedSystem(F), xs, p; kwargs...)
    return certify(Certification.checked_cache_system(F, cache), xs, p; cache, kwargs...)
end
Base.@constprop :aggressive certify(
    F::InterpretedSystem, xs::AbstractVector{<:AbstractVector}, p = nothing; kwargs...
) = _certify_inputs(F, xs, p; kwargs...)
Base.@constprop :aggressive certify(
    F::InterpretedSystem, x::AbstractVector{<:Number}, p = nothing; kwargs...
) = _certify_inputs(F, [x], p; kwargs...)
Base.@constprop :aggressive certify(
    F::Union{System, InterpretedSystem}, xs, p, cache::CertifyCache; kwargs...
) = certify(F, xs, p; cache, kwargs...)

Base.@constprop :aggressive function _certify_inputs(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        default_projective::Bool = size(F, 1) < size(F, 2),
        @nospecialize(default_groups = nothing);
        level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        @nospecialize(workers = nothing), @nospecialize(threading = nothing),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing),
        @nospecialize(target_parameters = nothing), default_workers::Int = _default_workers(),
        summary::Bool = false, batch_size::Int = 256, extended_certificate::Bool = false,
        @nospecialize(cache::Union{Nothing, CertifyCache} = nothing),
        refine_solution::Bool = true, projective::Bool = default_projective,
        @nospecialize(variable_groups = default_groups), kwargs...
    )
    isempty(kwargs) || _no_more_keywords(:certify, _certify_inputs, kwargs)
    F, chart = projective ? _certify_on_chart(F, variable_groups) : (F, nothing)
    # As in v2, show progress by default, but only on a live terminal and
    # never inside another computation with its own progress display.
    option = Progress.option(progress, show_progress)
    show = option === :auto ?
        !haskey(task_local_storage(), Progress.Observer) && Progress.live_terminal(stderr) :
        isnothing(option) ? false : option
    if summary
        return with_single_blas_thread() do
            _certify_inputs_summary_impl(
                F, xs, p, level, max_precision, workers, threading, show,
                target_parameters, default_workers, batch_size, cache, refine_solution, chart
            )
        end
    end
    return with_single_blas_thread() do
        _certify_inputs_result_impl(
            F, xs, p, level, max_precision, workers, threading, show,
            target_parameters, default_workers, batch_size, cache, refine_solution, chart
        )
    end
end

Base.@nospecializeinfer @noinline function _certify_on_chart(@nospecialize(F), @nospecialize(groups))
    sys = _unwrap_modelkit_system(F)
    patched = _projective_input(sys, groups, 0)
    patched === sys && return F, nothing
    InterpretedSystem(patched), _chart_scaling(sys, patched, groups)
end

function _prepare_certify_inputs(
        @nospecialize(p), @nospecialize(target_parameters),
        @nospecialize(workers), @nospecialize(threading), default_workers::Int
    )
    isnothing(p) || isnothing(target_parameters) ||
        throw(ArgumentError("provide parameters either by position or with target_parameters"))
    q = isnothing(p) ? target_parameters : p
    nw = _worker_count(workers, threading, default_workers)
    return q, nw
end

Base.@nospecializeinfer @noinline function _certify_inputs_result_impl(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, @nospecialize(workers), @nospecialize(threading),
        @nospecialize(show_progress), @nospecialize(target_parameters),
        default_workers::Int, batch_size::Int, @nospecialize(cache),
        refine_solution::Bool, @nospecialize(chart)
    )::CertificationResult
    q, nw = _prepare_certify_inputs(p, target_parameters, workers, threading, default_workers)
    show_progress === false && return _certify_points_result(
        F, xs, q, level, max_precision, nw, batch_size, false, cache, refine_solution, chart
    )
    return Progress.with(show_progress, :certification, F, nothing; mode = :solve) do
        Progress.solve_stage(:certification, length(xs))
        _certify_points_result(
            F, xs, q, level, max_precision, nw, batch_size, true, cache, refine_solution, chart
        )
    end::CertificationResult
end

Base.@nospecializeinfer @noinline function _certify_inputs_summary_impl(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, @nospecialize(workers), @nospecialize(threading),
        @nospecialize(show_progress), @nospecialize(target_parameters),
        default_workers::Int, batch_size::Int, @nospecialize(cache),
        refine_solution::Bool, @nospecialize(chart)
    )::CertificationSummary
    q, nw = _prepare_certify_inputs(p, target_parameters, workers, threading, default_workers)
    show_progress === false && return _certify_points_summary(
        F, xs, q, level, max_precision, nw, batch_size, false, cache, refine_solution, chart
    )
    return Progress.with(show_progress, :certification, F, nothing; mode = :solve) do
        Progress.solve_stage(:certification, length(xs))
        _certify_points_summary(
            F, xs, q, level, max_precision, nw, batch_size, true, cache, refine_solution, chart
        )
    end::CertificationSummary
end

Base.@nospecializeinfer function _certify_points(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool = false, @nospecialize(cache = nothing),
        refine_solution::Bool = true
    )
    if summary
        return _certify_points_summary(
            F, xs, p, level, max_precision, workers, batch_size,
            show_progress, cache, refine_solution
        )
    end
    return _certify_points_result(
        F, xs, p, level, max_precision, workers, batch_size,
        show_progress, cache, refine_solution
    )
end

Base.@nospecializeinfer @noinline function _prepare_certify_points(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        @nospecialize(cache), refine_solution::Bool
    )
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    workers > 0 && batch_size > 0 || throw(ArgumentError("workers and batch_size must be positive"))
    if length(F.system.parameters) != (isnothing(p) ? 0 : length(p))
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
    return F, caches, options
end

Base.@nospecializeinfer @noinline function _certify_points_result(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool,
        @nospecialize(chart = nothing)
    )::CertificationResult
    _, caches, options = _prepare_certify_points(
        F, xs, p, level, max_precision, workers, batch_size, cache, refine_solution
    )
    cs, _, _, _, _, _, _ = _certify_batches_loop!(
        xs, p, caches, options, batch_size, nothing, show_progress, chart
    )
    classes, undecided = distinct_classes(cs)
    if !isempty(undecided) && options.level === :full
        classes, undecided = Certification.tighten_undecided_certificates!(
            cs, undecided, first(caches), p, options.real_system, options.max_precision
        )
    end
    return CertificationResult(cs, classes, undecided, first(caches).F.cache.f64.eval.sequence)
end

Base.@nospecializeinfer @noinline function _certify_points_summary(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool,
        @nospecialize(chart = nothing)
    )::CertificationSummary
    F_eff, caches, options = _prepare_certify_points(
        F, xs, p, level, max_precision, workers, batch_size, cache, refine_solution
    )
    return mktemp() do _, io
        store = Certification.RootStore(io, size(F_eff, 2), batch_size, Int64[], SolutionCertificate[])
        d = DistinctCertifiedSolutions(F_eff, p, store, Certification.RootIndex(size(F_eff, 2)), Int[], 0, 0, false)
        _, ncert, nreal_cert, nnonreal_cert, nfailed, real_ids, nonreal_ids = _certify_batches_loop!(
            xs, p, caches, options, batch_size, d, show_progress, chart
        )
        seekend(store.io)
        CertificationSummary(
            ncert, nreal_cert, nnonreal_cert, nfailed, length(d),
            length(real_ids), length(nonreal_ids), d.undecided,
            length(store.offsets), position(store.io)
        )
    end
end

# Keep one producer for ResultIterator. Its solver owns mutable workspaces.
Certification.cert_candidates(it::ResultIterator) =
    (isnothing(r.x_ext) ? r.x : r.x_ext for r in it if is_nonsingular(r))

Base.@nospecializeinfer @noinline function _certify_batches_loop!(
        @nospecialize(xs), @nospecialize(p),
        @nospecialize(caches), @nospecialize(options), batch_size::Int, @nospecialize(d),
        show_progress::Bool, @nospecialize(chart)
    )::Tuple{Vector{SolutionCertificate}, Int, Int, Int, Int, BitSet, BitSet}
    cs = SolutionCertificate[]
    real_ids, nonreal_ids = BitSet(), BitSet()
    ncert = nreal_cert = nnonreal_cert = nfailed = 0
    done = 0
    seen = 0
    total = length(xs)
    dim = size(first(caches).F, 2)
    points = Any[]
    sizehint!(points, batch_size)
    function flush_batch!()
        n = length(points)
        n == 0 && return
        all(x -> length(x) == dim, points) || throw(DimensionMismatch("invalid point dimension"))
        base = isnothing(d) ? done : 0
        resize!(cs, base + n)
        each_path(view(caches, 1:min(n, length(caches))), n) do cc, j
            c = certify_endpoint!(cc, points[j], p, done + j; options...)
            cs[base + j] = isnothing(d) ? Certification.with_candidate(c, points[j]) : c
        end
        done += n
        empty!(points)
        isnothing(d) && !show_progress && return
        for j in (base + 1):(base + n)
            c = cs[j]
            if !is_certified(c)
                nfailed += 1
                continue
            end
            ncert += 1
            representative = 0
            if !isnothing(d)
                _, _, representative, _ = Certification.insert_certificate!(
                    d, c;
                    level = options.level, max_precision = options.max_precision, cache = first(caches)
                )
            end
            if is_real(c)
                nreal_cert += 1
                isnothing(d) || push!(real_ids, representative)
            elseif Certification.proven_nonreal(c)
                nnonreal_cert += 1
                isnothing(d) || push!(nonreal_ids, representative)
            end
        end
        show_progress && report()
    end
    function report()
        Progress.observing(:monodromy) && return
        counts = (;
            certified = ncert, real_certified = nreal_cert,
            nonreal_certified = nnonreal_cert, failed = nfailed,
            paths = seen, iterator = Int(xs isa ResultIterator),
            (
                isnothing(d) ? (;) : (;
                        distinct = length(d), distinct_real = length(real_ids),
                        distinct_nonreal = length(nonreal_ids),
                        spilled = length(d.roots.offsets), file_bytes = position(d.roots.io),
                    )
            )...,
        )
        Progress.emit(:batch; stage = :certification, done = seen, total, leg = 1, legs = 1, counts)
    end
    # Normalize on the producer. Keep iterator order, skipped paths and memory bounds.
    candidate(x) = isnothing(chart) ? x : _normalize_start(chart, x)
    if xs isa ResultIterator
        for r in xs
            seen += 1
            if is_nonsingular(r)
                push!(points, candidate(isnothing(r.x_ext) ? r.x : r.x_ext))
                length(points) == batch_size && flush_batch!()
            elseif show_progress && seen % batch_size == 0
                report()
            end
        end
        flush_batch!()
        show_progress && report()
    else
        for x in xs
            seen += 1
            push!(points, candidate(x))
            length(points) == batch_size && flush_batch!()
        end
        flush_batch!()
    end
    return (cs, ncert, nreal_cert, nnonreal_cert, nfailed, real_ids, nonreal_ids)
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
