export ResultIterator, result_iterator, bitmask, bitmask_filter, solver, start_solutions

"""
    result_iterator(F, alg::AbstractStartSystemAlgorithm, opts::SolveOptions; ...)
    result_iterator(S::Solver, starts; ...)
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

@inline _normalize_bitmask(::Nothing, ::Int) = nothing
function _normalize_bitmask(mask::AbstractVector{Bool}, n::Int)::BitVector
    length(mask) == n || throw(DimensionMismatch("one mask entry per start required"))
    return BitVector(mask)
end
_normalize_bitmask(mask, ::Int) = throw(ArgumentError("expected a Boolean mask"))

function _make_result_iterator(
        run::Fn, S, starts, bitmask, rtol::Float64,
        seed = nothing,
        projective_groups::Union{Nothing, Vector{Vector{Int}}} = nothing
    ) where {Fn}
    mask = _normalize_bitmask(bitmask, length(starts))
    return ResultIterator(S, starts, mask, run, rtol, seed, projective_groups)
end

"""
    result_iterator(S::Solver, starts; start_parameters = nothing, target_parameters = nothing,
                    bitmask = nothing, rtol = S.rtol) -> ResultIterator
    result_iterator(S::Solver; target_parameters = nothing, bitmask = nothing,
                    rtol = S.rtol) -> ResultIterator
    result_iterator(H::AbstractSolverHomotopy, starts, opts = default_solve_options(H);
                    bitmask = nothing) -> ResultIterator
    result_iterator(F, alg::AbstractStartSystemAlgorithm, opts::SolveOptions;
                    start_options = StartSystemOptions(), bitmask = nothing,
                    target_subspace = nothing, projective = :auto,
                    intrinsic = :auto) -> ResultIterator
    result_iterator(F, alg::AbstractStartSystemAlgorithm; ...) -> ResultIterator

Construct a streaming [`ResultIterator`](@ref) that tracks one path at a time
without retaining earlier path records.
"""
function result_iterator(
        S::Solver, starts_in::AbstractVector;
        start_parameters = nothing, target_parameters = nothing,
        bitmask = nothing, rtol::Real = S.rtol
    )
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    starts = _prepare_reusing_starts(S, starts_in)
    # A reusable solver can be retargeted between calls to iterate. Snapshot
    # both parameter vectors, including when they are already stored in S.
    p = copy(something(start_parameters, S.base_H.p))
    q = copy(something(target_parameters, S.base_H.q))
    length(p) == length(S.base_H.p) && length(q) == length(S.base_H.q) ||
        throw(DimensionMismatch("invalid parameter count"))
    rtol_f = Float64(rtol)
    return _make_result_iterator(
        S, starts, bitmask, rtol_f, nothing, _solver_projective_groups(S)
    ) do i
        _with_start(starts, i) do x
            _check_start(x, size(S.base_H, 2))
            _solve_reusing(S, [x]; start_parameters = p, target_parameters = q, rtol = rtol_f)
        end
    end
end

function result_iterator(
        S::Solver;
        target_parameters = nothing, bitmask = nothing, rtol::Real = S.rtol
    )
    rtol_f = Float64(rtol)
    plan = S.ab_initio
    if plan !== nothing
        isnothing(target_parameters) || throw(
            ArgumentError("Nonparametric Solver has 0 parameters; do not pass `target_parameters`.")
        )
        return _make_result_iterator(
            S, plan.starts, bitmask, rtol_f, nothing, _solver_projective_groups(S)
        ) do i
            _solve_reusing(S; path_range = i:i, rtol = rtol_f)
        end
    end
    _ensure_bootstrapped!(S) && throw(InterruptException())
    q_eff = isnothing(target_parameters) ? copy(S.base_H.q) : target_parameters
    bo = S.bootstrap_opts
    bo_torus = bo !== nothing && bo.only_torus
    starts = S.base_starts::Vector{Vector{ComplexF64}}
    p = copy(S.base_p0::Vector{ComplexF64})
    q = Vector{ComplexF64}(q_eff)
    length(p) == length(S.base_H.p) && length(q) == length(S.base_H.q) ||
        throw(DimensionMismatch("invalid parameter count"))
    return _make_result_iterator(
        S, starts, bitmask, rtol_f, nothing, _solver_projective_groups(S)
    ) do i
        _with_start(starts, i) do x
            _check_start(x, size(S.base_H, 2))
            R = _solve_reusing(S, [x]; start_parameters = p, target_parameters = q, rtol = rtol_f)
            bo_torus ? _filter_torus_boundary!(R; F_cert = S.base_H.F, q_cert = q) : R
        end
    end
end

function _stream_homotopy_iter(
        H::AbstractSolverHomotopy, starts::AbstractVector, bitmask, opts::SolveOptions;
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
    return _make_result_iterator(run_opts, starts, bitmask, opts.rtol) do i
        _with_start(starts, i) do x
            finish(_solve_core(H, [prepare(x)]; run_opts..., expected = nothing))
        end
    end
end

function result_iterator(
        H::ParameterHomotopy, starts_in::AbstractVector,
        opts::SolveOptions = default_solve_options(H);
        bitmask = nothing
    )
    return result_iterator(Solver(H, opts), starts_in; bitmask, rtol = opts.rtol)
end

function result_iterator(
        H::AbstractSolverHomotopy, starts_in::AbstractVector,
        opts::SolveOptions = default_solve_options(H);
        bitmask = nothing
    )
    return _stream_homotopy_iter(H, _starts(starts_in), bitmask, opts)
end

function result_iterator(
        F_in::_StartSystemInput,
        alg::AbstractStartSystemAlgorithm,
        opts::SolveOptions;
        start_options::StartSystemOptions = StartSystemOptions(),
        bitmask = nothing,
        target_subspace = nothing,
        projective = :auto,
        intrinsic = :auto,
    )
    intrinsic === :auto || intrinsic isa Bool || throw(ArgumentError("invalid intrinsic option"))
    _many_targets(start_options.target_parameters, false) && throw(
        ArgumentError("result_iterator requires a single target; pass one target_parameters vector")
    )
    intrinsic === :auto || !isnothing(target_subspace) ||
        throw(ArgumentError("intrinsic requires a target subspace"))
    F = F_in
    if !isnothing(target_subspace)
        F = Base.inferencebarrier(_sliced_system)(_unwrap_modelkit_system(F), target_subspace)::ModelKit.System
    end
    F, n_fixed, proj_groups = _projective_patch_info(
        F, start_options.variable_groups, start_options.seed, projective
    )
    projective === false && size(F, 1) < size(F, 2) &&
        throw(ArgumentError("too few equations for an affine solve"))
    sys = _unwrap_modelkit_system(F)
    tp = start_options.target_parameters
    if !isempty(sys.parameters)
        isnothing(tp) && throw(ArgumentError("missing target_parameters"))
        F = fix_parameters(sys, tp)
    elseif !isnothing(tp) && !isempty(tp)
        throw(DimensionMismatch("invalid target_parameters"))
    end
    eff_fixed = start_options.fixed_rows > 0 ? start_options.fixed_rows : n_fixed
    sopt_eff = StartSystemOptions(
        start_options.only_torus, start_options.balance, start_options.variable_groups,
        start_options.scaling, nothing, start_options.seed, eff_fixed
    )
    S = Solver(F, alg, opts; start_options = sopt_eff)
    return _with_projective_groups(
        _with_seed(result_iterator(S; bitmask, rtol = opts.rtol), start_options.seed),
        proj_groups
    )
end

function result_iterator(
        F::_StartSystemInput,
        alg::AbstractStartSystemAlgorithm;
        only_torus::Bool = false,
        balance::Bool = false,
        variable_groups = nothing,
        scaling = ScalingMode.Auto,
        target_parameters = nothing,
        seed = nothing,
        fixed_rows::Integer = 0,
        targets = SolveTargets.Isolated,
        profile = SolveProfile.Default,
        options = _UNSET,
        tracker_options = nothing,
        retrack = nothing,
        verify = VerifyMode.Retracked,
        certify = CertifyMode.Auto,
        endgame = _UNSET,
        endgame_options = nothing,
        deflation = nothing,
        detours = DetourMode.Default,
        expected = _UNSET,
        rtol::Real = 1.0e-6,
        workers = nothing,
        threading = nothing,
        tearing = TearingMode.Safe,
        bitmask = nothing,
        target_subspace = nothing,
        projective = :auto,
        intrinsic = :auto,
    )
    opts = SolveOptions(;
        targets, profile, options, tracker_options, retrack, verify, certify,
        endgame, endgame_options, deflation, detours, expected, rtol,
        workers, threading, tearing
    )
    sopt = StartSystemOptions(;
        only_torus, balance, variable_groups, scaling, target_parameters, seed, fixed_rows
    )
    return result_iterator(
        F, alg, opts;
        start_options = sopt, bitmask, target_subspace, projective, intrinsic
    )
end

function _stream_slice(
        H, starts, L; iterator_only = false, bitmask = nothing,
        stop_early_cb = nothing, certify, profile, expected = _UNSET,
        targets = SolveTargets.Isolated, options = _UNSET, retrack = nothing,
        verify = VerifyMode.Retracked, endgame = _UNSET, deflation = nothing,
        detours = DetourMode.Default, rtol = 1.0e-6, workers = 1
    )
    cert_m = _as_certify_mode(certify)
    prof_m = _as_solve_profile(profile)
    opts = SolveOptions(;
        targets, profile = prof_m, options, retrack, verify, certify = cert_m,
        endgame, deflation, detours, expected, rtol, workers
    )
    it = _stream_homotopy_iter(
        H, starts, bitmask, opts;
        prepare = s -> start_coordinates(H, s),
        finish = r -> _ambient_result(r, H, L, cert_m, prof_m)
    )
    return isnothing(stop_early_cb) ? it : _solve_until(it, stop_early_cb, _expected_or_nothing(opts))
end

function _solve_until(it::ResultIterator, callback, expected)::SolveResult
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

Base.@constprop :aggressive function certify(
        F::InterpretedSystem, it::ResultIterator, p = nothing; kwargs...
    )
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
