export ResultIterator, bitmask, bitmask_filter, solver, start_solutions

"""
    solve(F; iterator_only = true, bitmask = nothing, ...)
    solve(F, starts; start_parameters, target_parameters, iterator_only = true, ...)
    solve(F; stop_early_cb = record -> true, ...)

Track one start at a time with a reusable solver. A Boolean mask selects
start indices. The iterator retains no earlier path records. Individual
paths have no cross-path checks. With the default start system tracking
options, the iterator uses the strict predictor and step rules. Use `certify(F, iterator)` to compare
their regular endpoints. Use a single task for each iterator.
The iterator retains the same seed and start system information as a
[`Result`](@ref), including after [`bitmask_filter`](@ref).

The callback receives each successful record. Return true to stop before
the next start. A result with untracked paths has `stopped == true` and
`is_complete(result) == false`.
"""
struct ResultIterator{S, A, M, F, TP}
    solver::S
    starts::A
    mask::M
    run::F
    rtol::Float64
    seed::_SeedType
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
    # A reusable solver can change its target between calls to iterate.
    target_parameters::TP
    start_system::Symbol
    seed_from_solver::Bool
    function ResultIterator(
            solver::S, starts::A, mask::M, run::F, rtol::Float64,
            seed::Union{Nothing, Integer},
            projective_groups::Union{Nothing, Vector{Vector{Int}}},
            target_parameters::TP,
            start_system::Symbol,
            seed_from_solver::Bool
        ) where {S, A, M, F, TP}
        return new{S, A, M, F, TP}(
            solver, starts, mask, run, rtol, _normalize_seed(seed),
            projective_groups, target_parameters, start_system, seed_from_solver
        )
    end
end
ResultIterator(S, starts, mask, run, rtol, seed = nothing, groups = nothing, target = nothing) =
    ResultIterator(S, starts, mask, run, rtol, seed, groups, target, :none, false)
function with_fields(
        it::ResultIterator; mask = it.mask, seed = it.seed,
        projective_groups = it.projective_groups, start_system = it.start_system,
        seed_from_solver = it.seed_from_solver
    )
    return ResultIterator(
        it.solver, it.starts, mask, it.run, it.rtol, seed, projective_groups,
        it.target_parameters, start_system, seed_from_solver
    )
end
_with_seed(it::ResultIterator, seed) =
    with_fields(it; seed, seed_from_solver = false)
_with_projective_groups(it::ResultIterator, groups::Union{Nothing, Vector{Vector{Int}}}) =
    isnothing(groups) ? it : with_fields(it; projective_groups = groups)

"""
    solver(it::ResultIterator)

The [`Solver`](@ref) of the iterator.
"""
solver(it::ResultIterator) = it.solver
"""
    start_solutions(it::ResultIterator)

The start solutions of the iterator.
"""
start_solutions(it::ResultIterator) = it.starts
"""
    bitmask(it::ResultIterator)
    bitmask(f, it::ResultIterator)

The Boolean vector that selects the paths of the iterator, or `nothing`. With a function `f`, track all
paths and return the vector of the values `f(r)`. See [`bitmask_filter`](@ref).
"""
bitmask(it::ResultIterator) = isnothing(it.mask) ? nothing : copy(it.mask)
bitmask(f, it::ResultIterator) = BitVector(f(r)::Bool for r in it)
Base.eltype(::Type{<:ResultIterator}) = PathResult
Base.length(it::ResultIterator) = isnothing(it.mask) ? length(it.starts) : count(it.mask)
Base.show(io::IO, it::ResultIterator) = print(io, "ResultIterator(", length(it), " paths)")

function _start_solutions_name(starts)
    starts isa _StartPaths && return _start_solutions_name(starts.source)
    return string(nameof(typeof(starts)))
end

Base.show(io::IO, ::MIME"text/plain", it::ResultIterator) = Printing.block(io) do io
    Printing.header(io, "ResultIterator")
    println(io, "• start solutions: ", _start_solutions_name(it.starts))
    S = it.solver
    if hasproperty(S, :base_H)
        H = try
            unwrap_homotopy(S.base_H)
        catch
            S.base_H
        end
        println(io, "• homotopy: ", nameof(typeof(H)))
    end
    isnothing(it.mask) || println(io, "• filtering bitmask")
    # Information that v2 did not have.
    n = length(it)
    println(io, "• $n $(Printing.plural("path", n))")
    _show_solve_settings(io, it)
end

"""Evaluate the predicate once per selected path. Keep the original start indices."""
function bitmask_filter(f, it::ResultIterator)
    mask = falses(length(it.starts))
    for r in it
        mask[r.start] = f(r)::Bool
    end
    return with_fields(it; mask)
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

function _stream_paths(run, S, starts, callback; bitmask, expected, rtol = S.rtol, target_parameters = nothing)
    if !isnothing(bitmask)
        bitmask isa AbstractVector{Bool} || throw(ArgumentError("expected a Boolean mask"))
        length(bitmask) == length(starts) || throw(DimensionMismatch("one mask entry per start required"))
    end
    it = ResultIterator(
        S, starts, isnothing(bitmask) ? nothing : BitVector(bitmask), run, rtol, nothing, nothing,
        isnothing(target_parameters) ? nothing : copy(target_parameters)
    )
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
    S = Solver(F, alg, opts; start_options = sopt_eff)
    R = _stream_auto(
        S, callback;
        bitmask, expected = _expected_or_nothing(opts), target_parameters = tp
    )
    return with_fields(R; start_system = S.start_system)
end

# Streaming cannot detect two paths that reach the same endpoint. Keep
# the normal work budgets and branch guards, but use the strict predictor
# and radius for the first pass. Do not change the reusable solver's pool.
function _stream_pool(pool::_SolverPool)
    T = first(pool.Ts_first)
    opts = with_options(T.options; regular = _STRICT_RULES)
    tracker = Tracker(T.homotopy, opts, T.boundary_forcing)
    return _SolverPool(
        pool.Hs, pool.Ws_ref, [tracker], pool.Ts_retrack, pool.Hs_rev,
        pool.Ts_rev, pool.Ws_rev_ref, pool.Es, pool.chart_templates, pool.ccs,
        pool.dcs, pool.scale_buf
    )
end
_stream_pool(::Nothing) = nothing

function _stream_auto(
        S, callback; bitmask, expected = nothing, rtol = S.rtol,
        target_parameters = nothing, path_range = nothing
    )
    starts = S.ab_initio.starts
    indices = isnothing(path_range) ? eachindex(starts) : path_range
    selected = isnothing(path_range) ? starts : view(starts, indices)
    pools = S.options === DEFAULT_FIRST_PASS ?
        (_stream_pool(S.pool), _stream_pool(S.ab_initio.pool_stage2)) : nothing
    return _stream_paths(S, selected, callback; bitmask, expected, rtol, target_parameters) do i
        j = indices[i]
        _solve_reusing(S; path_range = j:j, rtol, stream_pools = pools)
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
    return _stream_paths(S, starts, callback; bitmask, expected, rtol, target_parameters = q) do i
        _with_start(starts, i) do x
            _check_start(x, size(S.base_H, 2))
            _with_checked_starts(S.base_H, [x], p) do valid
                _solve_reusing(S, valid; start_parameters = p, target_parameters = q, rtol)
            end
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
        H::AbstractHomotopy, starts, stop_early_cb, bitmask, opts::SolveOptions;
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
            R = _with_checked_starts(H, [prepare(x)]) do valid
                _solve_core(H, valid; run_opts..., expected = nothing)
            end
            result = finish(R)
            only(result.records).start_solution = Vector{ComplexF64}(x)
            result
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
        stop_early_cb = nothing, certify, profile, rtol = 1.0e-6, kwargs...
    )
    cert_m = _as_certify_mode(certify)
    prof_m = _as_solve_profile(profile)
    return _stream_homotopy(
        H, starts, stop_early_cb; bitmask, certify = cert_m, profile = prof_m, rtol,
        prepare = s -> start_coordinates(H, s),
        finish = r -> _ambient_result(r, H, L, cert_m, prof_m; rtol), kwargs...
    )
end

function _solve_until(it, callback, expected)
    S = it.solver
    R = _empty_solve_result(S.targets, S.certify, S.endgame; expected)
    cs = SolutionCertificate[]
    retracked = Int[]
    normalized = :none
    i = 1
    while i <= length(it.starts)
        part = try
            item = _next_path(it, i)
            isnothing(item) && break
            i = last(item)
            first(item)
        catch err
            _catch_interrupt(err) || rethrow()
            break
        end
        scope = get(task_local_storage(), _InterruptScope, nothing)
        (part.stopped || (!isnothing(scope) && scope.stopped)) && break
        r = only(part.records)
        push!(R.records, r)
        isempty(part.unsure) || push!(R.unsure, length(R.records))
        mergewith!(+, R.seconds, part.seconds)
        normalized = part.normalized
        for (k, n) in enumerate(part.retracked)
            k > length(retracked) && push!(retracked, 0)
            retracked[k] += n
        end
        is_success(r) || continue
        if is_nonsingular(r) && !isnothing(part.certification)
            c = only(certificates(part.certification))
            push!(cs, Certification.reindex_certificate(c, length(cs) + 1))
        end
        isempty(part.unsure) || continue
        try
            callback(r) && break
        catch err
            _catch_interrupt(err) || rethrow()
            break
        end
    end
    ok = findall(is_nonsingular, R.records)
    C = if S.certify === CertifyMode.None
        append!(R.conflicts, clusters([r.x for r in R.records], ok; rtol = it.rtol))
        nothing
    else
        cert = CertificationResult(cs, distinct_classes(cs)...)
        _reconcile_cert_conflicts!(R.conflicts, R.unsure, cert, ok, R.records, S.endgame, S.certify, it.rtol)
        cert
    end
    groups = singular_clusters!(R.records, it.rtol)
    return Result(
        R.records, R.conflicts, R.unsure, expected, retracked, R.seconds, C,
        S.endgame, groups, normalized, _to_symbol(S.targets), length(R.records) < length(it)
    )
end

export IteratorCertificationResult, npaths, start_iterator_length, target_iterator_length

# Retain the actual path and endpoint counts. HomotopyContinuation uses its own spatial
# index and has no binary space partition to expose.
"""Certificates of the regular endpoints of an iterator, with its input and path counts."""
struct IteratorCertificationResult
    result::CertificationResult
    starts::Int
    paths::Int
end
Base.show(io::IO, R::IteratorCertificationResult) = print(
    io, "IteratorCertificationResult(",
    ncertified(R.result), " certified of ", R.paths, " paths)"
)
function Base.show(io::IO, ::MIME"text/plain", R::IteratorCertificationResult)
    return Printing.block(io) do io
        Printing.header(io, "IteratorCertificationResult")
        println(io, "• start iterator length: ", R.starts)
        println(io, "• tracked paths: ", R.paths)
        c, r = ncertified(R.result), nreal_certified(R.result)
        println(io, "• individually certified: ", c, " ", Certification.reality_counts(c, r, ncomplex_certified(R)))
        println(io, "• not certified: ", length(certificates(R.result)) - c)
        d, dr = ndistinct_certified(R.result), ndistinct_real_certified(R.result)
        distinctness_proven(R) || Printing.warnln(io, "• distinctness not proven")
        bound = distinctness_proven(R) ? "" : "at most "
        print(io, "• distinct certified: ", bound, d, " ", Certification.reality_counts(d, dr, ndistinct_complex_certified(R)))
    end
end
"""Number of starts before the iterator mask was applied."""
start_iterator_length(R::IteratorCertificationResult) = R.starts
"""Number of endpoints submitted for certification."""
target_iterator_length(R::IteratorCertificationResult) = length(certificates(R.result))
"""Number of selected paths, including unsuccessful paths."""
npaths(R::IteratorCertificationResult) = R.paths
nnotcertified(R::IteratorCertificationResult) = target_iterator_length(R) - ncertified(R)
for f in (
        :certificates, :ncertified, :ndistinct_certified, :nreal_certified,
        :ndistinct_real_certified, :ncomplex_certified, :ndistinct_complex_certified,
        :distinctness_proven, :duplicate_groups, :distinct_certificates, :distinct_solutions,
    )
    @eval $f(R::IteratorCertificationResult) = $f(R.result)
end
function certify(
        F::InterpretedSystem, it::ResultIterator, p = nothing;
        leaf_size_bound = 256, batch_size = leaf_size_bound, boundaries = nothing,
        coordinate = nothing, max_depth = nothing, certify_oversized_leaves = nothing, kwargs...
    )
    if !isnothing(boundaries) || !isnothing(coordinate) || !isnothing(max_depth) ||
            !isnothing(certify_oversized_leaves)
        Base.depwarn("Remove the v2 partition options. Iterator certification uses a spatial index and ignores these settings.", :certify)
    end
    if isnothing(p) && !haskey(kwargs, :target_parameters) && nparameters(F) > 0
        p = it.target_parameters
    end
    projective = size(F, 1) < size(F, 2) || !isnothing(it.projective_groups)
    C = _certify_inputs(
        F, it, p; projective, variable_groups = it.projective_groups,
        batch_size, default_workers = it.solver.workers, kwargs...
    )
    C isa CertificationSummary && return C
    return IteratorCertificationResult(C, length(start_solutions(it)), length(it))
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
    part = first(_next_path(a.source, a.indices[i]))
    r = only(part.records)
    isempty(part.unsure) && is_nonsingular(r) && return f(isnothing(a.chart) ? r.x : _normalize_start(a.chart, r.x))
    # No path was tracked on the new homotopy. Keep the failed slot, but
    # never use the previous stage's last iterate as a valid start.
    result = _empty_solve_result(SolveTargets.Regular, CertifyMode.None, nothing; expected = 1)
    push!(result.records, PathResult(i, :invalid_start, copy(r.x), 0, TrackerResult[], :none))
    return result
end
function Base.getindex(a::_EndpointStarts, i::Int)
    x = _with_start(identity, a, i)
    x isa Result && throw(ArgumentError("path $i has no regular endpoint"))
    return x
end

function solve(F::_StartSystemInput, it::ResultIterator; iterator_only = false, kwargs...)
    if !isnothing(it.target_parameters) && !haskey(kwargs, :start_parameters) &&
            !haskey(kwargs, :p₁) && (haskey(kwargs, :target_parameters) || haskey(kwargs, :p₀))
        kwargs = (; kwargs..., start_parameters = it.target_parameters)
    end
    if iterator_only
        indices = isnothing(it.mask) ? eachindex(it.starts) : findall(it.mask)
        return solve(F, _EndpointStarts(it, indices, nothing); iterator_only, kwargs...)
    end
    return solve(F, collect(solutions(it)); kwargs...)
end
solve(F::_StartSystemInput, R::Result; kwargs...) = solve(F, solutions(R); kwargs...)
solve(G::_StartSystemInput, F::_StartSystemInput, R::Result; kwargs...) =
    solve(G, F, solutions(R); kwargs...)

show_straight_line_program(io::IO, C::IteratorCertificationResult) = show_straight_line_program(io, C.result)
show_straight_line_program(C::IteratorCertificationResult) = show_straight_line_program(stdout, C)
