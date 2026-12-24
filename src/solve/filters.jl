export path_results, path_number, ntracked, nresults, nfinite, nnonsingular,
    nonsingular, at_infinity, is_finite, is_failed, is_nonsingular, is_singular,
    is_at_infinity

const _PathVector = AbstractVector{<:PathResult}
const _PathResults = Union{Result,ResultIterator,_PathVector}

Base.length(R::Result) = length(R.records)
Base.iterate(R::Result, state...) = iterate(R.records, state...)
Base.eltype(::Type{Result}) = PathResult
Base.getindex(R::Result, i) = R.records[i]
Base.firstindex(R::Result) = firstindex(R.records)
Base.lastindex(R::Result) = lastindex(R.records)
"""
    path_results(R)

The results of all paths of `R`, including failed paths and paths to infinity. Use
[`results`](@ref) to get one result for each solution.
"""
path_results(R::Result) = R.records
path_results(R::_PathVector) = R
path_results(it::ResultIterator) = it
"""
    path_number(r)

The number of the path, that is the index of its start solution.
"""
path_number(r::PathResult) = r.start
"""
    ntracked(R)

The number of tracked paths.
"""
ntracked(R::_PathResults) = length(R)

"""
    is_nonsingular(r)

Returns `true` if the path `r` ends at a nonsingular solution.
"""
is_nonsingular(r::PathResult) = r.status === :success
"""
    is_singular(r)

Returns `true` if the path `r` ends at a singular solution.
"""
is_singular(r::PathResult) = r.kind === :singular
"""
    is_at_infinity(r)

Returns `true` if the path `r` goes to infinity.
"""
is_at_infinity(r::PathResult) = r.kind === :at_infinity
is_excess_solution(r::PathResult) = r.status === :excess_solution
"""
    is_finite(r)

Returns `true` if the path `r` ends at a finite solution, singular or not.
"""
is_finite(r::PathResult) = is_nonsingular(r) || is_singular(r)
Base.isfinite(r::PathResult) = is_finite(r)
"""
    is_failed(r)

Returns `true` if the tracking of the path `r` failed.
"""
is_failed(r::PathResult) = !(is_finite(r) || is_at_infinity(r) || is_excess_solution(r))

function _real_point(x, atol, rtol)
    atol >= 0 && rtol >= 0 || throw(ArgumentError("tolerances must be nonnegative"))
    all(isfinite, x) || return false
    bound = iszero(rtol) ? atol : max(atol, rtol * sum(abs, x))
    all(z -> abs(imag(z)) <= bound, x)
end

# Normalize each projective block by its max-magnitude coordinate so real projective
# solutions on complex charts are recognized and de-phased accurately.
function _real_projective_point(x, atol, rtol, groups::Vector{Vector{Int}})
    atol >= 0 && rtol >= 0 || throw(ArgumentError("tolerances must be nonnegative"))
    all(isfinite, x) || return false
    in_group = falses(length(x))
    for g in groups
        piv = 0
        m = 0.0
        for j in g
            in_group[j] = true
            aj = abs(x[j])
            if aj > m
                m = aj
                piv = j
            end
        end
        m == 0.0 && continue
        xp = x[piv]
        sum_abs = iszero(rtol) ? 0.0 : sum(j -> abs(x[j]) / m, g)
        bound = iszero(rtol) ? atol : max(atol, rtol * sum_abs)
        for j in g
            abs(imag(x[j] / xp)) <= bound || return false
        end
    end
    if !all(in_group)
        aff_sum = iszero(rtol) ? 0.0 : sum(j -> in_group[j] ? 0.0 : abs(x[j]), eachindex(x))
        bound = iszero(rtol) ? atol : max(atol, rtol * aff_sum)
        for j in eachindex(x)
            in_group[j] && continue
            abs(imag(x[j])) <= bound || return false
        end
    end
    true
end

function _real_representative(r::PathResult)
    groups = r.projective_groups
    isnothing(groups) && return real.(r.x)
    x = r.x
    y = Float64[real(z) for z in x]
    for g in groups
        piv = 0
        m = 0.0
        for j in g
            aj = abs(x[j])
            if aj > m
                m = aj
                piv = j
            end
        end
        m == 0.0 && continue
        xp = x[piv]
        for j in g
            y[j] = real(x[j] / xp)
        end
    end
    y
end

is_real(r::PathResult; atol = 1e-6, rtol = 0.0, tol = atol) =
    is_finite(r) && (isnothing(r.projective_groups) ?
        _real_point(r.x, tol, rtol) : _real_projective_point(r.x, tol, rtol, r.projective_groups))
is_real(r::PathResult, atol::Real, rtol::Real = 0.0) = is_real(r; atol, rtol)

# Clusters contain positions in the result. A singular cluster represents one
# numerical endpoint even when several paths have different winding numbers.
function _duplicate_positions(R::Result)
    dup = Set{Int}()
    for group in R.conflicts, i in Iterators.drop(group, 1)
        push!(dup, i)
    end
    for group in R.clusters, i in Iterators.drop(group.members, 1)
        push!(dup, i)
    end
    dup
end

function _selected_paths(R::_PathResults; only_success::Bool = false,
        only_real::Bool = false, real_atol::Real = 1e-6, real_rtol::Real = 0.0, real_tol = nothing,
        only_singular::Bool = false, only_nonsingular::Bool = false,
        only_finite::Bool = true, multiple_results::Bool = false)
    isnothing(real_tol) || (real_atol = real_tol)
    real_atol >= 0 && real_rtol >= 0 || throw(ArgumentError("tolerances must be nonnegative"))
    keep(r) = (!only_finite || is_finite(r)) &&
        (!only_success || is_success(r)) && (!only_nonsingular || is_nonsingular(r)) &&
        (!only_singular || is_singular(r)) &&
        (!only_real || is_real(r, real_atol, real_rtol))
    paths = path_results(R)
    if !(R isa Result) || multiple_results || (isempty(R.conflicts) && isempty(R.clusters))
        return Iterators.filter(keep, paths)
    end
    dup = _duplicate_positions(R)
    (r for (i, r) in enumerate(paths) if !(i in dup) && keep(r))
end

"""
    results([f,] R; only_real=false, only_nonsingular=false, only_singular=false,
            only_finite=true, multiple_results=false, real_atol=1e-6, real_rtol=0.0)

Select paths and optionally apply `f`. By default a stored result supplies one
record per finite endpoint. Use `path_results(R)` for every path. An iterator
applies filters lazily and keeps no history to identify repeated roots.
A vector of path results has no cluster information and retains repeated roots.
"""
results(R::_PathResults; kwargs...) = results(identity, R; kwargs...)
results(f, R::Union{Result,_PathVector}; kwargs...) = [f(r) for r in _selected_paths(R; kwargs...)]
results(f, it::ResultIterator; kwargs...) = (f(r) for r in _selected_paths(it; kwargs...))
"""
    nresults(R; only_real = false, only_nonsingular = false, only_singular = false, options...)

The number of [`results`](@ref) for the same options.
"""
nresults(R::_PathResults; kwargs...) = count(_ -> true, _selected_paths(R; kwargs...))
"""
    nsolutions(R; only_nonsingular = true, options...)

The number of [`solutions`](@ref) for the same options.
"""
nsolutions(R::_PathResults; only_singular = false, only_nonsingular = !only_singular, kwargs...) =
    nresults(R; only_singular, only_nonsingular, kwargs...)
solutions(it::Union{ResultIterator,_PathVector}; only_singular = false, only_nonsingular = !only_singular, kwargs...) =
    results(solution, it; only_singular, only_nonsingular, kwargs...)
"""
    nonsingular(R; options...)

The results with a nonsingular solution. The options are those of [`results`](@ref).
"""
nonsingular(R::_PathResults; kwargs...) = results(R; only_nonsingular = true, kwargs...)
"""
    singular(R; options...)

The results with a singular solution. The options are those of [`results`](@ref).
"""
singular(R::_PathResults; kwargs...) = results(R; only_singular = true, kwargs...)
"""
    failed(R)

The results of the paths where the tracking failed.
"""
failed(R::Result) = filter(is_failed, R.records)
"""
    at_infinity(R)

The results of the paths that go to infinity.
"""
at_infinity(R::Result) = filter(is_at_infinity, R.records)
failed(it::ResultIterator) = Iterators.filter(is_failed, it)
at_infinity(it::ResultIterator) = Iterators.filter(is_at_infinity, it)
failed(rs::_PathVector) = filter(is_failed, rs)
at_infinity(rs::_PathVector) = filter(is_at_infinity, rs)
"""
    nfinite(R)

The number of paths that end at a finite solution.
"""
nfinite(R::_PathResults) = count(is_finite, R)
"""
    nnonsingular(R)

The number of paths that end at a nonsingular solution.
"""
nnonsingular(R::_PathResults) = count(is_nonsingular, R)
nregular(it::Union{ResultIterator,_PathVector}) = nnonsingular(it)
nsingular(it::Union{ResultIterator,_PathVector}; counting_multiplicities = true, kwargs...) =
    nresults(it; only_singular = true, multiple_results = counting_multiplicities, kwargs...)
nfailed(it::Union{ResultIterator,_PathVector}) = count(is_failed, it)
nat_infinity(it::Union{ResultIterator,_PathVector}) = count(is_at_infinity, it)
nexcess_solutions(it::Union{ResultIterator,_PathVector}) = count(is_excess_solution, it)

"""Select numerically real solutions, including singular solutions as in v2.
Use `only_nonsingular = true` to select regular roots. Use certificates for a proof of reality."""
function real_solutions(R::_PathResults; atol::Real = 1e-6, tol::Real = atol, rtol::Real = 0.0,
        only_singular = false, only_nonsingular = false, kwargs...)
    results(_real_representative, R; only_real = true, real_atol = tol, real_rtol = rtol,
        only_singular, only_nonsingular, kwargs...)
end
function real_solutions(R::MonodromyResult; atol::Real = 1e-6, tol::Real = atol, rtol::Real = 0.0)
    [real.(x) for x in solutions(R) if _real_point(x, tol, rtol)]
end
"""
    nreal(R; atol = 1e-6, rtol = 0.0, options...)

The number of [`real_solutions`](@ref) for the same options.
"""
nreal(R::_PathResults; atol = 1e-6, tol = atol, rtol = 0.0, real_atol = tol, real_rtol = rtol,
        kwargs...) = nresults(R; only_real = true, real_atol, real_rtol, kwargs...)

certify(F::InterpretedSystem, R::Result, p = nothing; kwargs...) =
    certify(F, results(R), p; kwargs...)
certify(F::InterpretedSystem, R::MonodromyResult, ::Nothing = nothing; kwargs...) =
    certify(F, solutions(R), parameters(R); kwargs...)
certify(F::InterpretedSystem, R::MonodromyResult, cache::CertifyCache; kwargs...) =
    certify(F, solutions(R), parameters(R); cache, kwargs...)
certify(F::InterpretedSystem, r::PathResult, p = nothing; kwargs...) =
    certify(F, [r], p; kwargs...)
function certify(F::InterpretedSystem, records::AbstractVector{PathResult}, p = nothing; kwargs...)
    all(is_finite, records) || throw(ArgumentError("only finite endpoints can be certified"))
    points = [isnothing(r.x_ext) ? r.x : r.x_ext for r in records]
    projective = size(F, 1) < size(F, 2) || any(r -> !isnothing(r.projective_groups), records)
    _certify_inputs(F, points, p; projective, kwargs...)
end

export seed, trace

"""
    seed(R)

The random seed of the computation. Pass it as `seed` to repeat the computation.
"""
seed(R::Union{Result,ResultIterator}) = R.seed
"""
    trace(R)

The sum of all finite solutions of `R`. For a [`MonodromyResult`](@ref) this is the error of the
trace test, see [`trace_error`](@ref).
"""
trace(R::_PathResults) = sum(solution(r) for r in R if is_finite(r))
