export ResultIterator, bitmask, bitmask_filter, solver, start_solutions

"""
    solve(F; iterator_only = true, bitmask = nothing, ...)
    solve(F, starts; start_parameters, target_parameters, iterator_only = true, ...)
    solve(F; stop_early_cb = record -> true, ...)

Track one start at a time with a reusable solver. A Boolean mask selects
start indices. The iterator retains no earlier path records. Individual
paths have no cross-path checks. Use `certify(F, iterator)` to compare
their regular endpoints. Use a single task for each iterator.

The callback receives each successful record. Return true to stop before
the next start. A result with untracked paths has `stopped == true` and
`is_complete(result) == false`.
"""
struct ResultIterator{S, A, M, F}
    solver::S
    starts::A
    mask::M
    run::F
    rtol::Float64
    seed::Union{Nothing, Int64, UInt64}
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
    function ResultIterator(
            solver::S, starts::A, mask::M, run::F, rtol::Float64,
            seed::Union{Nothing, Integer},
            projective_groups::Union{Nothing, Vector{Vector{Int}}}
        ) where {S, A, M, F}
        return new{S, A, M, F}(
            solver, starts, mask, run, rtol, _normalize_seed(seed), projective_groups
        )
    end
end
ResultIterator(S, starts, mask, run, rtol) =
    ResultIterator(S, starts, mask, run, rtol, nothing, nothing)
ResultIterator(S, starts, mask, run, rtol, seed) =
    ResultIterator(S, starts, mask, run, rtol, seed, nothing)
_with_seed(it::ResultIterator, seed) =
    ResultIterator(it.solver, it.starts, it.mask, it.run, it.rtol, seed, it.projective_groups)
_with_projective_groups(it::ResultIterator, groups::Union{Nothing, Vector{Vector{Int}}}) =
    isnothing(groups) ? it :
    ResultIterator(it.solver, it.starts, it.mask, it.run, it.rtol, it.seed, groups)

solver(it::ResultIterator) = it.solver
start_solutions(it::ResultIterator) = it.starts
bitmask(it::ResultIterator) = isnothing(it.mask) ? nothing : copy(it.mask)
bitmask(f, it::ResultIterator) = BitVector(f(r)::Bool for r in it)
Base.eltype(::Type{<:ResultIterator}) = PathRecord
Base.length(it::ResultIterator) = isnothing(it.mask) ? length(it.starts) : count(it.mask)
Base.show(io::IO, it::ResultIterator) = print(io, "ResultIterator(", length(it), " paths)")

function _start_solutions_name(starts)
    starts isa _StartPaths && return _start_solutions_name(starts.source)
    return string(nameof(typeof(starts)))
end

Base.show(io::IO, ::MIME"text/plain", it::ResultIterator) = _print_block(io) do io
    _print_header(io, "ResultIterator")
    println(io, "•  start solutions: ", _start_solutions_name(it.starts))
    S = it.solver
    if hasproperty(S, :base_H)
        H = try
            unwrap_homotopy(S.base_H)
        catch
            S.base_H
        end
        println(io, "•  homotopy: ", nameof(typeof(H)))
    end
    isnothing(it.mask) || println(io, "•  filtering bitmask")
    # Information that v2 did not have.
    n = length(it)
    println(io, "•  $n $(_plural("path", n))")
end

"""Evaluate the predicate once per selected path. Keep the original start indices."""
function bitmask_filter(f, it::ResultIterator)
    mask = falses(length(it.starts))
    for r in it
        mask[r.start] = f(r)::Bool
    end
    return ResultIterator(it.solver, it.starts, mask, it.run, it.rtol, it.seed, it.projective_groups)
end

function _next_path(it, i)
    n = length(it.starts)
    if !isnothing(it.mask)
        j = findnext(it.mask, i)
        isnothing(j) && return nothing
        i = j
    end
    i > n && return nothing
    R = it.run(i)
    rec = only(R.records)
    rec.start = i
    if !isnothing(it.projective_groups)
        rec.projective_groups = it.projective_groups
    end
    return R, i + 1
end

function Base.iterate(it::ResultIterator, i = 1)
    item = _next_path(it, i)
    isnothing(item) && return nothing
    R, next = item
    return only(R.records), next
end

function _stream_paths(run, S, starts, callback; bitmask, expected, rtol = S.rtol)
    if !isnothing(bitmask)
        bitmask isa AbstractVector{Bool} || throw(ArgumentError("expected a Boolean mask"))
        length(bitmask) == length(starts) || throw(DimensionMismatch("one mask entry per start required"))
    end
    it = ResultIterator(S, starts, isnothing(bitmask) ? nothing : BitVector(bitmask), run, rtol)
    return isnothing(callback) ? it : _solve_until(it, callback, expected)
end

function _stream_solve(
        F, alg::AbstractStartSystemAlgorithm, opts::SolveOptions,
        sopt::StartSystemOptions, callback; bitmask, fixed_rows::Int = sopt.fixed_rows
    )
    sys = _unwrap_modelkit_system(F)
    tp = sopt.target_parameters
    if !isempty(sys.parameters)
        isnothing(tp) && throw(ArgumentError("missing target_parameters"))
        F = fix_parameters(sys, tp)
    elseif !isnothing(tp) && !isempty(tp)
        throw(DimensionMismatch("invalid target_parameters"))
    end
    sopt_eff = StartSystemOptions(
        sopt.only_torus, sopt.balance, sopt.variable_groups,
        sopt.scaling, nothing, sopt.seed, fixed_rows
    )
    return _stream_auto(
        Solver(F, alg, opts; start_options = sopt_eff), callback;
        bitmask, expected = _expected_or_nothing(opts)
    )
end

function _stream_auto(S, callback; bitmask, expected = nothing, rtol = S.rtol)
    return _stream_paths(S, S.ab_initio.starts, callback; bitmask, expected, rtol) do i
        _solve_reusing(S; path_range = i:i, rtol)
    end
end

function _stream_parameters(
        S, starts, callback; bitmask, expected = nothing,
        start_parameters = nothing, target_parameters = nothing, rtol = S.rtol
    )
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    # A reusable solver can be retargeted between calls to iterate. Snapshot
    # both parameter vectors, including when they are already stored in S.
    p = copy(something(start_parameters, S.base_H.p))
    q = copy(something(target_parameters, S.base_H.q))
    length(p) == length(S.base_H.p) && length(q) == length(S.base_H.q) ||
        throw(DimensionMismatch("invalid parameter count"))
    return _stream_paths(S, starts, callback; bitmask, expected, rtol) do i
        _with_start(starts, i) do x
            _check_start(x, size(S.base_H, 2))
            _solve_reusing(S, [x]; start_parameters = p, target_parameters = q, rtol)
        end
    end
end

function _stream_homotopy_opts(
        H::ParameterHomotopy, starts, stop_early_cb, bitmask, opts::SolveOptions
    )
    return _stream_parameters(
        Solver(H, opts), starts, stop_early_cb;
        bitmask, expected = _expected_or_nothing(opts), rtol = opts.rtol
    )
end

function _stream_homotopy_opts(
        H::AbstractSolverHomotopy, starts, stop_early_cb, bitmask, opts::SolveOptions;
        prepare = identity, finish = identity
    )
    opts.workers > 0 || throw(ArgumentError("workers must be positive"))
    options, retrack, certify, endgame, deflation, detours = _resolve_solve_options(H, opts)
    pool = _build_solver_pool(H, options, retrack, opts.verify, certify, endgame, opts.workers)
    run_opts = (;
        targets = opts.targets, profile = opts.profile, options, retrack,
        verify = opts.verify, certify, endgame, deflation, detours,
        rtol = opts.rtol, workers = opts.workers, pool,
    )
    return _stream_paths(run_opts, starts, stop_early_cb; bitmask, expected = _expected_or_nothing(opts)) do i
        _with_start(starts, i) do x
            finish(_solve_core(H, [prepare(x)]; run_opts..., expected = nothing))
        end
    end
end

# Coefficient and slice homotopies have fixed endpoints. Keep their tracking
# workspaces across starts. A slice conversion must precede the user callback.
function _stream_homotopy(
        H, starts, callback; bitmask, expected = nothing,
        prepare = identity, finish = identity, targets = SolveTargets.Isolated,
        profile = SolveProfile.Default,
        options = nothing, retrack = nothing, verify = VerifyMode.Retracked,
        certify = CertifyMode.Auto,
        endgame = EndgameMode.Auto, deflation = nothing, detours = DetourMode.Default,
        rtol = 1.0e-6, workers = 1
    )
    opts = SolveOptions(;
        targets, profile, options, retrack, verify, certify,
        endgame, deflation, detours, expected, rtol, workers
    )
    return _stream_homotopy_opts(H, starts, callback, bitmask, opts; prepare, finish)
end

function _stream_slice(
        H, starts, L; iterator_only = false, bitmask = nothing,
        stop_early_cb = nothing, certify, profile, kwargs...
    )
    cert_m = _as_certify_mode(certify)
    prof_m = _as_solve_profile(profile)
    return _stream_homotopy(
        H, starts, stop_early_cb; bitmask, certify = cert_m, profile = prof_m,
        prepare = s -> start_coordinates(H, s),
        finish = r -> _ambient_result(r, H, L, cert_m, prof_m), kwargs...
    )
end

function _solve_until(it, callback, expected)
    S = it.solver
    R = _empty_solve_result(S.targets, S.certify, S.endgame; expected)
    cs = Certificate[]
    retracked = Int[]
    normalized = :none
    for i in 1:length(it)
        part = try
            first(_next_path(it, i))
        catch err
            _catch_interrupt(err) || rethrow()
            break
        end
        scope = get(task_local_storage(), _InterruptScope, nothing)
        (part.stopped || (!isnothing(scope) && scope.stopped)) && break
        r = only(part.records)
        push!(R.records, r)
        isempty(part.unsure) || push!(R.unsure, i)
        mergewith!(+, R.seconds, part.seconds)
        normalized = part.normalized
        for (k, n) in enumerate(part.retracked)
            k > length(retracked) && push!(retracked, 0)
            retracked[k] += n
        end
        is_success(r) || continue
        if !isnothing(part.certification)
            c = only(certificates(part.certification))
            push!(cs, _reindex_certificate(c, length(cs) + 1))
        end
        try
            callback(r) && break
        catch err
            _catch_interrupt(err) || rethrow()
            break
        end
    end
    ok = findall(is_success, R.records)
    C = if S.certify === CertifyMode.None
        append!(R.conflicts, clusters([r.x for r in R.records], ok; rtol = it.rtol))
        nothing
    else
        cert = CertificationResult(cs, distinct_classes(cs)...)
        _reconcile_cert_conflicts!(R.conflicts, R.unsure, cert, ok, R.records, S.endgame, S.certify, it.rtol)
        cert
    end
    groups = singular_clusters!(R.records, it.rtol)
    return SolveResult(
        R.records, R.conflicts, R.unsure, expected, retracked, R.seconds, C,
        S.endgame, groups, normalized, _to_symbol(S.targets), length(R.records) < length(it)
    )
end

function certify(F::InterpretedSystem, it::ResultIterator, p = nothing; kwargs...)
    return _certify_inputs(F, it, p; default_workers = it.solver.workers, kwargs...)
end

# For a chain of iterators the next stage requests one endpoint at a time.
# An unsuccessful start cannot silently change the path numbering.
struct _EndpointStarts{I, J, C} <: AbstractVector{Vector{ComplexF64}}
    source::I
    indices::J
    chart::C
end
_chart_starts(chart, a::_EndpointStarts) = _EndpointStarts(a.source, a.indices, chart)
Base.size(a::_EndpointStarts) = size(a.indices)
_with_start(f, starts, i) = f(starts[i])
function _with_start(f, a::_EndpointStarts, i)
    r = first(iterate(a.source, a.indices[i]))
    is_success(r) && return f(isnothing(a.chart) ? r.x : _normalize_start(a.chart, r.x))
    # No path was tracked on the new homotopy. Keep the failed slot, but
    # never use the previous stage's last iterate as a valid start.
    result = _empty_solve_result(SolveTargets.Regular, CertifyMode.None, nothing; expected = 1)
    push!(result.records, PathRecord(i, :invalid_start, copy(r.x), 0, PathResult[], :none))
    return result
end
function Base.getindex(a::_EndpointStarts, i::Int)
    x = _with_start(identity, a, i)
    x isa SolveResult && throw(ArgumentError("path $i has no regular endpoint"))
    return x
end

function solve(F::_StartSystemInput, it::ResultIterator; iterator_only = false, kwargs...)
    if iterator_only
        indices = isnothing(it.mask) ? eachindex(it.starts) : findall(it.mask)
        return solve(F, _EndpointStarts(it, indices, nothing); iterator_only, kwargs...)
    end
    return solve(F, collect(solutions(it)); kwargs...)
end
solve(F::_StartSystemInput, R::SolveResult; kwargs...) = solve(F, solutions(R); kwargs...)
solve(G::_StartSystemInput, F::_StartSystemInput, R::SolveResult; kwargs...) =
    solve(G, F, solutions(R); kwargs...)
