export ResultIterator, bitmask, bitmask_filter, solver, start_solutions

"""
    ResultIterator

A struct which represents a result. It is returned by [`solve`](@ref) with the option `iterator_only = true`.

Objects of this type can be treated
just like a [`Result`](@ref) object, i.e. you can iterate over it, get the length, etc. The distinction is that it does not store the results but rather computes them on-the-fly when iterated over. This is useful for large sets of results or when you want to apply a filter to the results without storing them all in memory.

Note that it is not checked whether two paths have the same endpoint. For this, use [`certify`](@ref).

## Example
```julia
julia> @var x y a[1:6];
julia> F = System(
        [
            (a[1] * x^2 + a[2] * y) * (a[3] * x + a[4] * y) + 1,
            (a[1] * x^2 + a[2] * y) * (a[5] * x + a[6] * y) + 1,
        ];
        parameters = a,
    )
julia> P = randn(ComplexF64,6)
julia> res = solve(
        F;
        iterator_only = true,
        target_parameters = P,
    )
```
You may collect `res` to obtain the results. Doing so actually tracks the paths.
```julia
collect(res)
```
Now, `res` may be passed along to [`solve`](@ref) as
a set of start solutions.
```julia
solve(F, res;
    iterator_only = true,
    target_parameters = randn(ComplexF64,6)
)
```
It is possible to pass a vector of booleans `B` directly to solve as bitmask:
```julia
solve(F;
    iterator_only = true,
    bitmask = B,
    target_parameters = P
)
```
"""
struct ResultIterator{S, A, M, F}
    solver::S
    starts::A
    mask::M
    run::F
    rtol::Float64
    seed::Union{Nothing, Integer}
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
    # A reusable solver can change its target between calls to iterate.
    target_parameters::Union{Nothing, AbstractVector}
    start_system::Symbol
    seed_from_solver::Bool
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
    solver(ri::ResultIterator)

Returns the [`Solver`](@ref) of `ri`.
"""
solver(it::ResultIterator) = it.solver
"""
    start_solutions(ri::ResultIterator)

Returns the start solutions of `ri`.
"""
start_solutions(it::ResultIterator) = it.starts
"""
    bitmask(ri::ResultIterator)

Returns the bitmask of `ri`, or `nothing` if all paths are selected.

    bitmask(f::Function, ri::ResultIterator)

Returns the vector of the values `f(r)` for all path results `r` of `ri`. Here, `f` is a boolean valued function. Note that this tracks all paths. See also [`bitmask_filter`](@ref).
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
    # Further information.
    n = length(it)
    println(io, "• $n $(Printing.plural("path", n))")
    _show_solve_settings(io, it)
end

"""
    bitmask_filter(f::Function, ri::ResultIterator)

Given a boolean valued function `f` and a [`ResultIterator`](@ref) `ri`, this function
returns a new [`ResultIterator`](@ref) which
represents the results for which `f` returns `true`.
It does this by iterating through `ri` and applying `f`
to each result to create a `BitVector` that serves to
cache the results of `f` for each solution in `ri`.

```julia
@var x y
F = System([x^3 + y^3 - 1, x + y - 1])
res = solve(F; iterator_only = true)
bm = bitmask_filter(is_real, res)
```
"""
function bitmask_filter(f, it::ResultIterator)
    mask = falses(length(it.starts))
    for r in it
        mask[r.start] = f(r)::Bool
    end
    return with_fields(it; mask)
end

function _next_path(it::ResultIterator, i::Int)
    n = length(it.starts)
    if !isnothing(it.mask)
        j = findnext(it.mask, i)
        isnothing(j) && return nothing
        i = j
    end
    i > n && return nothing
    R = (it.run(i))::Result
    rec = only(R.records)
    rec.start = i
    if !isnothing(it.projective_groups)
        rec.projective_groups = it.projective_groups
    end
    return R, i + 1
end

function Base.iterate(it::ResultIterator, i::Int = 1)::Union{Nothing, Tuple{PathResult, Int}}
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

function _stream_solve(F, callback; bitmask, expected = nothing, target_parameters = nothing, kwargs...)
    sys = _unwrap_modelkit_system(F)
    if !isempty(sys.parameters)
        isnothing(target_parameters) && throw(ArgumentError("missing target_parameters"))
        F = fix_parameters(sys, target_parameters)
    elseif !isnothing(target_parameters) && !isempty(target_parameters)
        throw(DimensionMismatch("invalid target_parameters"))
    end
    S = Solver(F; kwargs...)
    R = _stream_auto(S, callback; bitmask, expected, target_parameters)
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
    starts = ab_initio_starts(S.ab_initio)
    indices = isnothing(path_range) ? eachindex(starts) : path_range
    selected = isnothing(path_range) ? starts : view(starts, indices)
    pools = ab_initio_stream_pools(S, S.ab_initio)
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

function _stream_homotopy(
        H::ParameterHomotopy, starts, callback; bitmask,
        expected = nothing, kwargs...
    )
    return _stream_parameters(Solver(H; kwargs...), starts, callback; bitmask, expected)
end

# Coefficient and slice homotopies have fixed endpoints. Keep their tracking
# workspaces across starts. A slice conversion must precede the user callback.
function _stream_homotopy(
        H, starts, callback; bitmask, expected = nothing,
        prepare = identity, finish = identity, targets = :isolated, profile = :default,
        options = nothing, retrack = nothing, verify = :retracked, certify = nothing,
        endgame = :auto, deflation = nothing, detours = :default, rtol = 1.0e-6, workers = 1
    )
    workers > 0 || throw(ArgumentError("workers must be positive"))
    options, retrack, certify, endgame, deflation, detours =
        _resolve_solve_options(H, targets, profile, options, retrack, certify, endgame, deflation, detours)
    pool = _build_solver_pool(H, options, retrack, verify, certify, endgame, workers)
    opts = (;
        targets, profile, options, retrack, verify, certify, endgame, deflation, detours,
        rtol, workers, pool,
    )
    return _stream_paths(opts, starts, callback; bitmask, expected) do i
        _with_start(starts, i) do x
            R = _with_checked_starts(H, [prepare(x)]) do valid
                _solve_core(H, valid; opts..., expected = nothing)
            end
            result = finish(R)
            only(result.records).start_solution = Vector{ComplexF64}(x)
            result
        end
    end
end

function _stream_slice(
        H, starts, L; iterator_only = false, bitmask = nothing,
        stop_early_cb = nothing, certify, profile, rtol = 1.0e-6, kwargs...
    )
    return _stream_homotopy(
        H, starts, stop_early_cb; bitmask, certify, profile, rtol,
        prepare = s -> start_coordinates(H, s),
        finish = r -> _ambient_result(r, H, L, certify, profile; rtol), kwargs...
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
    C = if S.certify === :none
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
        S.endgame, groups, normalized, S.targets, length(R.records) < length(it)
    )
end

export IteratorCertificationResult, npaths, start_iterator_length, target_iterator_length

# Retain the actual path and endpoint counts. HomotopyContinuation uses its own spatial
# index and has no binary space partition to expose.
"""
    IteratorCertificationResult

The result of [`certify`](@ref) for a [`ResultIterator`](@ref). It contains the certificates for the non-singular solutions of the iterator and the numbers of its
start solutions and paths. The functions for a [`CertificationResult`](@ref), like [`certificates`](@ref) and [`ndistinct_certified`](@ref), can also be used here.
"""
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
"""
    start_iterator_length(R::IteratorCertificationResult)

Returns the number of start solutions of the iterator, including those which are not selected by its bitmask.
"""
start_iterator_length(R::IteratorCertificationResult) = R.starts
"""
    target_iterator_length(R::IteratorCertificationResult)

Returns the number of solutions for which a certification was attempted.
"""
target_iterator_length(R::IteratorCertificationResult) = length(certificates(R.result))
"""
    npaths(R::IteratorCertificationResult)

Returns the number of tracked paths, including paths which were not successful.
"""
npaths(R::IteratorCertificationResult) = R.paths
nnotcertified(R::IteratorCertificationResult) = target_iterator_length(R) - ncertified(R)
for f in (
        :certificates, :ncertified, :ndistinct_certified, :nreal_certified,
        :ndistinct_real_certified, :ncomplex_certified, :ndistinct_complex_certified,
        :distinctness_proven, :duplicate_groups, :distinct_certificates, :distinct_solutions,
    )
    @eval Certification.$f(R::IteratorCertificationResult) = Certification.$f(R.result)
end
function certify(
        F::InterpretedSystem, it::ResultIterator, p::Union{Nothing, AbstractVector} = nothing;
        leaf_size_bound = 256, batch_size = leaf_size_bound, boundaries = nothing,
        coordinate = nothing, max_depth = nothing, certify_oversized_leaves = nothing, kwargs...
    )
    if !isnothing(boundaries) || !isnothing(coordinate) || !isnothing(max_depth) ||
            !isnothing(certify_oversized_leaves)
        Base.depwarn("Remove the options boundaries, coordinate, max_depth and certify_oversized_leaves. Iterator certification uses a spatial index and ignores these settings.", :certify)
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
    result = _empty_solve_result(:regular, :none, nothing; expected = 1)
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
