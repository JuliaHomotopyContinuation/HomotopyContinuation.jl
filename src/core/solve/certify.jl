# High-level multi-threaded, projective, and ResultIterator orchestration for `certify`.
# The core Krawczyk/Arb/KD-tree certification engine lives in `HomotopyContinuation.Certification`.

function certify(F::System, xs, p = nothing; cache::Union{Nothing,CertifyCache} = nothing, kwargs...)
    isnothing(cache) && return certify(InterpretedSystem(F), xs, p; kwargs...)
    certify(Certification.checked_cache_system(F, cache), xs, p; cache, kwargs...)
end
certify(F::InterpretedSystem, xs::AbstractVector{<:AbstractVector}, p = nothing; kwargs...) =
    _certify_inputs(F, xs, p; kwargs...)
certify(F::InterpretedSystem, x::AbstractVector{<:Number}, p = nothing; kwargs...) =
    _certify_inputs(F, [x], p; kwargs...)
certify(F::Union{System,InterpretedSystem}, xs, p, cache::CertifyCache; kwargs...) =
    certify(F, xs, p; cache, kwargs...)

Base.@nospecializeinfer function _certify_inputs(@nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        @nospecialize(workers = nothing), @nospecialize(threading = nothing),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing),
        @nospecialize(target_parameters = nothing), default_workers::Int = _default_workers(),
        summary::Bool = false, batch_size::Int = 256, extended_certificate::Bool = false,
        @nospecialize(cache::Union{Nothing,CertifyCache} = nothing),
        refine_solution::Bool = true, projective::Bool = size(F, 1) < size(F, 2),
        @nospecialize(variable_groups = nothing), kwargs...)
    _no_more_keywords(:certify, _certify_inputs, kwargs)
    F, chart = projective ? _certify_on_chart(F, variable_groups) : (F, nothing)
    # As in v2, show progress by default, but only on a live terminal and
    # never inside another computation with its own progress display.
    option = Progress.option(progress, show_progress)
    show = option === :auto ?
        !haskey(task_local_storage(), Progress.Observer) && Progress.live_terminal(stderr) :
        isnothing(option) ? false : option
    with_single_blas_thread() do
        _certify_inputs_impl(F, xs, p, level, max_precision, workers, threading, show,
            target_parameters, default_workers, summary, batch_size, cache, refine_solution, chart)
    end
end

Base.@nospecializeinfer @noinline function _certify_on_chart(@nospecialize(F), @nospecialize(groups))
    sys = _unwrap_modelkit_system(F)
    patched = _projective_input(sys, groups, 0)
    patched === sys && return F, nothing
    InterpretedSystem(patched), _chart_scaling(sys, patched, groups)
end

Base.@nospecializeinfer @noinline function _certify_inputs_impl(@nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, @nospecialize(workers), @nospecialize(threading),
        @nospecialize(show_progress), @nospecialize(target_parameters),
        default_workers::Int, summary::Bool, batch_size::Int, @nospecialize(cache),
        refine_solution::Bool, @nospecialize(chart))
    isnothing(p) || isnothing(target_parameters) ||
        throw(ArgumentError("provide parameters either by position or with target_parameters"))
    q = isnothing(p) ? target_parameters : p
    nw = _worker_count(workers, threading, default_workers)
    show_progress === false && return _certify_points_impl(F, xs, q, level, max_precision, nw,
        summary, batch_size, false, cache, refine_solution, chart)
    Progress.with(show_progress, :certification, F, nothing; mode = :solve) do
        Progress.solve_stage(:certification, length(xs))
        _certify_points_impl(F, xs, q, level, max_precision, nw, summary, batch_size,
            true, cache, refine_solution, chart)
    end
end

Base.@nospecializeinfer function _certify_points(@nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool = false, @nospecialize(cache = nothing),
        refine_solution::Bool = true)
    _certify_points_impl(F, xs, p, level, max_precision, workers, summary, batch_size,
        show_progress, cache, refine_solution)
end

Base.@nospecializeinfer @noinline function _certify_points_impl(@nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool, @nospecialize(chart = nothing))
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
    if summary
        return mktemp() do _, io
            store = Certification.RootStore(io, size(F, 2), batch_size, Int64[], SolutionCertificate[])
            d = DistinctCertifiedSolutions(F, p, store, Certification.RootIndex(size(F, 2)), Int[], 0, 0, false)
            _certify_batches(xs, p, caches, options, batch_size, d, show_progress, chart)
        end
    end
    _certify_batches(xs, p, caches, options, batch_size, nothing, show_progress, chart)
end

# Keep one producer for ResultIterator. Its solver owns mutable workspaces.
Certification.cert_candidates(it::ResultIterator) =
    (isnothing(r.x_ext) ? r.x : r.x_ext for r in it if is_nonsingular(r))

Base.@nospecializeinfer @noinline function _certify_batches(@nospecialize(xs), @nospecialize(p),
        @nospecialize(caches), @nospecialize(options), batch_size::Int, @nospecialize(d),
        show_progress::Bool, @nospecialize(chart))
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
        for j in base+1:base+n
            c = cs[j]
            if !is_certified(c)
                nfailed += 1
                continue
            end
            ncert += 1
            if !isnothing(d)
                _, _, representative, _ = Certification.insert_certificate!(d, c;
                    level = options.level, max_precision = options.max_precision, cache = first(caches))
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
        counts = (; certified = ncert, real_certified = nreal_cert,
            nonreal_certified = nnonreal_cert, failed = nfailed,
            paths = seen, iterator = Int(xs isa ResultIterator),
            (isnothing(d) ? (;) : (; distinct = length(d), distinct_real = length(real_ids),
                distinct_nonreal = length(nonreal_ids),
                spilled = length(d.roots.offsets), file_bytes = position(d.roots.io)))...)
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
    if isnothing(d)
        classes, undecided = distinct_classes(cs)
        if !isempty(undecided) && options.level === :full
            classes, undecided = Certification.tighten_undecided_certificates!(
                cs, undecided, first(caches), p, options.real_system, options.max_precision)
        end
        return CertificationResult(cs, classes, undecided, first(caches).F.cache.f64.eval.sequence)
    end
    store = d.roots
    seekend(store.io)
    CertificationSummary(ncert, nreal_cert, nnonreal_cert, nfailed, length(d),
        length(real_ids), length(nonreal_ids), d.undecided, length(store.offsets), position(store.io))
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
    CertificationResult(cs, classes, undecided)
end

# An evaluator, its parameters and the absolute values of the coefficients of each row.
struct _RowScaleSpec
    sys::System
    interp::InterpretedSystem
    p::Union{Nothing,Vector{ComplexF64}}
    terms::Union{Nothing,Vector{Tuple{Matrix{Int},Vector{Float64}}}}
end

_row_scale_spec(sys::System) = _RowScaleSpec(sys, _evaluator(sys), nothing, _row_terms(sys))

# The rows of `support` followed by those of the slice `L`.
function _row_scale_spec(support::System, L::LinearSubspace)
    F, p = _slice_equations(support, L)
    terms = _row_terms(support)
    if !isnothing(terms)
        n = ambient_dim(L)
        E = [Matrix{Int}(LinearAlgebra.I, n, n) zeros(Int, n)]
        terms = [terms; [(E, [abs.(ComplexF64.(L.A[i, :])); abs(ComplexF64(L.b[i]))]) for i in 1:codim(L)]]
    end
    _RowScaleSpec(F.system, F, p, terms)
end

_row_terms(sys::System) = something(ModelKit.solver_cache!(sys, :row_terms) do
    ModelKit.is_polynomial(sys) && ModelKit.estimate_expanded_terms(sys, 20_000) <= 20_000 || return Some(nothing)
    vars = variables(sys)
    try
        Some(Tuple{Matrix{Int},Vector{Float64}}[
            let (E, C) = ModelKit.exponents_coefficients(f, vars)
                (E, Float64[abs(ComplexF64(c)) for c in C])
            end for f in expressions(sys)
        ])
    catch err
        err isa ModelKit.PolynomialError || rethrow()
        Some(nothing)
    end
end)

function _row_scales_at(spec::_RowScaleSpec, x::AbstractVector)
    m, n = size(spec.sys)
    scales = Vector{Float64}(undef, m)
    if spec.terms !== nothing
        ax = Float64[max(1.0, Float64(abs(x[i]))) for i in 1:n]
        @inbounds for r in 1:m
            E, C = spec.terms[r]
            s = 0.0
            for j in eachindex(C)
                t = C[j]
                for i in 1:n
                    e = E[i, j]
                    e == 0 || (t *= ax[i]^e)
                end
                s += t
            end
            scales[r] = s
        end
        return scales
    end
    # Fallback for huge DAGs: scale by Jacobian row norm * max(1, ‖x‖_∞).
    u = Vector{ComplexF64}(undef, m)
    U = Matrix{ComplexF64}(undef, m, n)
    xf = ComplexF64[ComplexF64(z) for z in x]
    ModelKit.evaluate_and_jacobian!(u, U, spec.interp, xf, spec.p)
    xnorm = max(1.0, LinearAlgebra.norm(xf, Inf))
    @inbounds for r in 1:m
        rn = 0.0
        for c in 1:n
            rn += abs2(U[r, c])
        end
        scales[r] = max(1.0, sqrt(rn) * xnorm, abs(u[r]))
    end
    scales
end

function _dd_scaled_residual(spec::_RowScaleSpec, x_dd::Vector{ComplexDF64},
        u_dd::Vector{ComplexDF64} = Vector{ComplexDF64}(undef, size(spec.sys, 1)))
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) || return Inf
    ModelKit.evaluate!(u_dd, spec.interp, x_dd, spec.p)
    scales = _row_scales_at(spec, x_dd)
    worst = 0.0
    @inbounds for i in eachindex(u_dd)
        v = Float64(abs(u_dd[i]))
        iszero(v) && continue
        s = scales[i]
        isfinite(v) && isfinite(s) && s > 0.0 || return Inf
        r = v / s
        r > worst && (worst = r)
    end
    worst
end
