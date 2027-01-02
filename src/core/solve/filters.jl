export path_results, path_number, ntracked, nresults, nfinite, nnonsingular,
    nonsingular, at_infinity, is_finite, is_failed, is_nonsingular, is_singular,
    is_at_infinity

const _PathVector = AbstractVector{<:PathResult}
const _PathResults = Union{Result, ResultIterator, _PathVector}

Base.length(R::Result) = length(R.records)
Base.iterate(R::Result, state...) = iterate(R.records, state...)
Base.eltype(::Type{Result}) = PathResult
Base.getindex(R::Result, i) = R.records[i]
Base.firstindex(R::Result) = firstindex(R.records)
Base.lastindex(R::Result) = lastindex(R.records)
"""
    path_results(R)

Returns the [`PathResult`](@ref)s of all paths, including failed paths and paths going to infinity.
To get only one result for each solution use [`results`](@ref).
"""
path_results(R::Result) = R.records
path_results(R::_PathVector) = R
path_results(it::ResultIterator) = it
"""
    path_number(r::PathResult)

Get the number of the path. This is the index of its start solution.
"""
path_number(r::PathResult) = r.start
"""
    ntracked(R)

Returns the total number of paths tracked.
"""
ntracked(R::_PathResults) = length(R)

"""
    is_nonsingular(r::PathResult)

Checks whether the path ends at a non-singular solution.
"""
is_nonsingular(r::PathResult) = r.status === :success
"""
    is_singular(r::PathResult)

Checks whether the path ends at a singular solution.
"""
is_singular(r::PathResult) = r.kind === :singular
"""
    is_at_infinity(r::PathResult)

Checks whether the path goes to infinity.
"""
is_at_infinity(r::PathResult) = r.kind === :at_infinity
is_excess_solution(r::PathResult) = r.status === :excess_solution
"""
    is_finite(r::PathResult)

Checks whether the path ends at a finite solution, singular or not.
"""
is_finite(r::PathResult) = is_nonsingular(r) || is_singular(r)
Base.isfinite(r::PathResult) = is_finite(r)
"""
    is_failed(r::PathResult)

Checks whether the path failed.
"""
is_failed(r::PathResult) = !(is_finite(r) || is_at_infinity(r) || is_excess_solution(r))

function _real_point(x, atol, rtol)
    atol >= 0 && rtol >= 0 || throw(ArgumentError("tolerances must be nonnegative"))
    all(isfinite, x) || return false
    bound = iszero(rtol) ? atol : max(atol, rtol * sum(abs, x))
    return all(z -> abs(imag(z)) <= bound, x)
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
    return true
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
    return y
end

is_real(r::PathResult; atol = 1.0e-6, rtol = 0.0, tol = atol) =
    is_finite(r) && (
    isnothing(r.projective_groups) ?
        _real_point(r.x, tol, rtol) : _real_projective_point(r.x, tol, rtol, r.projective_groups)
)
is_real(r::PathResult, atol::Real, rtol::Real = 0.0) = is_real(r; atol, rtol)

# Cluster members and unsure entries are positions, not start IDs. Keep the
# first decided member, even if the first path in a cluster was uncertain.
function _skip_group!(skip, unsure, group)
    kept = false
    for i in group
        i in unsure && continue
        kept && push!(skip, i)
        kept = true
    end
    return
end

function _eligible_paths(R::Result, finite, multiple)
    drop_unsure = finite && !isempty(R.unsure)
    deduplicate = !multiple && (!isempty(R.conflicts) || !isempty(R.clusters))
    !drop_unsure && !deduplicate && return R.records
    unsure = drop_unsure ? BitSet(R.unsure) : BitSet()
    skip = deduplicate ? copy(unsure) : unsure
    if deduplicate
        for group in R.conflicts
            _skip_group!(skip, unsure, group)
        end
        for cluster in R.clusters
            _skip_group!(skip, unsure, cluster.members)
        end
    end
    return (r for (i, r) in enumerate(R.records) if !(i in skip))
end

_eligible_paths(rs::_PathVector, finite, multiple) = rs
function _eligible_paths(it::ResultIterator, finite, multiple)
    finite || return it
    # Inspect the single-path result before iteration discards its uncertainty flag.
    parts = (
        first(_next_path(it, i)) for i in 1:length(it.starts)
            if isnothing(it.mask) || it.mask[i]
    )
    return (only(part.records) for part in parts if isempty(part.unsure))
end

function _selected_paths(
        R::_PathResults, selecting_solutions = false; only_success::Bool = false,
        only_real::Bool = false, real_atol::Real = 1.0e-6, real_rtol::Real = 0.0, real_tol = nothing,
        only_singular::Bool = false, only_nonsingular::Bool = false,
        only_finite::Bool = true, multiple_results::Bool = false
    )
    isnothing(real_tol) || (real_atol = real_tol)
    real_atol >= 0 && real_rtol >= 0 || throw(ArgumentError("tolerances must be nonnegative"))
    keep(r) = (!only_finite || is_finite(r)) &&
        (!only_success || is_success(r)) && (!only_nonsingular || is_nonsingular(r)) &&
        (!only_singular || is_singular(r)) &&
        (!only_real || is_real(r, real_atol, real_rtol))
    finite = selecting_solutions || only_finite || only_success || only_nonsingular || only_singular || only_real
    return Iterators.filter(keep, _eligible_paths(R, finite, multiple_results))
end

"""
    results(
        result;
        only_real = false,
        real_atol = 1e-6,
        real_rtol = 0.0,
        only_nonsingular = false,
        only_singular = false,
        only_finite = true,
        multiple_results = false,
    )
    results(f, result; options...)

Return all [`PathResult`](@ref)s which satisfy the given conditions and apply,
if provided, the function `f`.

By default, only one result is returned for every solution. With `multiple_results = true` all of them are returned. Results for which it
is uncertain whether the path converged are only included if `only_finite = false`. See also [`path_results`](@ref).
"""
results(R::_PathResults; kwargs...) = results(identity, R; kwargs...)
results(f, R::Union{Result, _PathVector}; kwargs...) = [f(r) for r in _selected_paths(R, f === solution; kwargs...)]
results(f, it::ResultIterator; kwargs...) = (f(r) for r in _selected_paths(it, f === solution; kwargs...))
"""
    nresults(
        result;
        only_real = false,
        real_atol = 1e-6,
        real_rtol = 0.0,
        only_nonsingular = false,
        only_singular = false,
        only_finite = true,
        multiple_results = false,
    )

Count the number of results which satisfy the corresponding conditions. See also
[`results`](@ref).
"""
nresults(R::_PathResults; kwargs...) = count(_ -> true, _selected_paths(R; kwargs...))
"""
    nsolutions(result; only_nonsingular = true, options...)

The number of solutions. See [`results`](@ref) for the possible options.
"""
nsolutions(R::_PathResults; only_singular = false, only_nonsingular = !only_singular, kwargs...) =
    count(_ -> true, _selected_paths(R, true; only_singular, only_nonsingular, kwargs...))
solutions(it::Union{ResultIterator, _PathVector}; only_singular = false, only_nonsingular = !only_singular, kwargs...) =
    results(solution, it; only_singular, only_nonsingular, kwargs...)
"""
    nonsingular(result; conditions...)

Return all [`PathResult`](@ref)s for which the solution is non-singular.
This is just a shorthand for `results(R; only_nonsingular = true, conditions...)`.
For the possible `conditions` see [`results`](@ref).
"""
nonsingular(R::_PathResults; kwargs...) = results(R; only_nonsingular = true, kwargs...)
"""
    singular(result; multiple_results = false, kwargs...)

Return all [`PathResult`](@ref)s for which the solution is singular.
If `multiple_results = false` only one point from each cluster of multiple solutions is
returned. If `multiple_results = true` all singular solutions are returned.
For the possible `kwargs` see [`results`](@ref).
"""
singular(R::_PathResults; kwargs...) = results(R; only_singular = true, kwargs...)
"""
    failed(result)

Get all results where the path tracking failed.
"""
failed(R::Result) = filter(is_failed, R.records)
"""
    at_infinity(result)

Get all results where the solution is at infinity.
"""
at_infinity(R::Result) = filter(is_at_infinity, R.records)
failed(it::ResultIterator) = Iterators.filter(is_failed, it)
at_infinity(it::ResultIterator) = Iterators.filter(is_at_infinity, it)
failed(rs::_PathVector) = filter(is_failed, rs)
at_infinity(rs::_PathVector) = filter(is_at_infinity, rs)
"""
    nfinite(result)

The number of paths which end at a finite solution.
"""
nfinite(R::_PathResults) = nresults(R; multiple_results = true)
"""
    nnonsingular(result)

The number of paths which end at a non-singular solution. See also [`is_nonsingular`](@ref).
"""
nnonsingular(R::_PathResults) = nresults(R; only_nonsingular = true, multiple_results = true)
nregular(it::Union{ResultIterator, _PathVector}) = nnonsingular(it)
nsingular(it::Union{ResultIterator, _PathVector}; counting_multiplicities = true, kwargs...) =
    nresults(it; only_singular = true, multiple_results = counting_multiplicities, kwargs...)
nfailed(it::Union{ResultIterator, _PathVector}) = count(is_failed, it)
nat_infinity(it::Union{ResultIterator, _PathVector}) = count(is_at_infinity, it)
nexcess_solutions(it::Union{ResultIterator, _PathVector}) = count(is_excess_solution, it)

"""
    real_solutions(result; atol = 1e-6, rtol = 0.0, conditions...)

Return all real solutions for which the given conditions apply.
For the possible `conditions` see [`results`](@ref).
Note that `only_real` is always `true`, `real_atol` is now `atol` and `real_rtol` is now `rtol`.

By default, singular solutions are included. Use `only_nonsingular = true` to get only the non-singular ones. Note that it is only checked numerically whether a solution is real.
For a proof, use [`certify`](@ref).

## Example
```julia
@var x y
F = System([(x - 2) * y, y + x + 3])
real_solutions(solve(F))
```
"""
function real_solutions(
        R::_PathResults; atol::Real = 1.0e-6, tol::Real = atol, rtol::Real = 0.0,
        only_singular = false, only_nonsingular = false, kwargs...
    )
    return results(
        _real_representative, R; only_real = true, real_atol = tol, real_rtol = rtol,
        only_singular, only_nonsingular, kwargs...
    )
end

"""
    nreal(result; atol = 1e-6, rtol = 0.0, kwargs...)

The number of real solutions. See also [`real_solutions`](@ref) and [`is_real`](@ref).
"""
nreal(
    R::_PathResults; atol = 1.0e-6, tol = atol, rtol = 0.0, real_atol = tol, real_rtol = rtol,
    kwargs...
) = nresults(R; only_real = true, real_atol, real_rtol, kwargs...)

Base.@constprop :aggressive function certify(
        F::InterpretedSystem, R::Result, p::Union{Nothing, AbstractVector} = nothing;
        summary::Bool = false, kwargs...
    )
    summary && return certify(F, results(R), p; summary = true, kwargs...)::CertificationSummary
    return certify(F, results(R), p; summary = false, kwargs...)::CertificationResult
end
Base.@constprop :aggressive function certify(
        F::InterpretedSystem, r::PathResult, p::Union{Nothing, AbstractVector} = nothing;
        summary::Bool = false, kwargs...
    )
    summary && return certify(F, [r], p; summary = true, kwargs...)::CertificationSummary
    return certify(F, [r], p; summary = false, kwargs...)::CertificationResult
end
Base.@constprop :aggressive function certify(
        F::InterpretedSystem, records::AbstractVector{PathResult},
        p::Union{Nothing, AbstractVector} = nothing;
        summary::Bool = false, kwargs...
    )
    all(is_finite, records) || throw(ArgumentError("only finite endpoints can be certified"))
    points = [isnothing(r.x_ext) ? r.x : r.x_ext for r in records]
    groups = isempty(records) ? nothing : first(records).projective_groups
    all(r -> r.projective_groups == groups, records) ||
        throw(ArgumentError("inconsistent projective variable groups"))
    projective = size(F, 1) < size(F, 2) || !isnothing(groups)
    summary && return _certify_inputs(
        F, points, p; projective, variable_groups = groups, summary = true, kwargs...
    )::CertificationSummary
    return _certify_inputs(
        F, points, p; projective, variable_groups = groups, summary = false, kwargs...
    )::CertificationResult
end

export seed, trace

"""
    seed(R::Result)

Returns the seed to replicate the result, or `nothing` if it is not known.

    seed(S::Solver)

Returns the seed that was used to construct the [`Solver`](@ref) `S`. If a result was computed with `solve(S)` or `solve(S, starts)`, then this is also the seed of the
result. To replicate such a result, the seed has to be passed to the constructor of `S`.
"""
seed(R::Union{Result, ResultIterator}) = R.seed
seed(S::Solver) = S.construction_seed
"""
    trace(R)

This function computes the coordinate-wise sum, or trace, of the finite solutions in a [`Result`](@ref) or a [`ResultIterator`](@ref). For a `ResultIterator` the
solutions are summed up one at a time.

For a [`MonodromyResult`](@ref HomotopyContinuation.Monodromy.MonodromyResult) this is the error of the
trace test, see [`trace_error`](@ref HomotopyContinuation.Monodromy.trace_error).

```julia
@var x y
F = System([x^3 + y^3 - 1, x + y - 1])
res = solve(F; iterator_only = true)
tr = trace(res) # approximately [1, 1]
```
"""
trace(rs::_PathVector) = sum(solution, Iterators.filter(is_finite, rs))
function trace(it::ResultIterator)
    # Determine the dimension without running a start twice, even if all paths are unsure.
    total = nothing
    i = 1
    while true
        item = _next_path(it, i)
        isnothing(item) && break
        part, i = item
        r = only(part.records)
        isnothing(total) && (total = zero(r.x))
        isempty(part.unsure) && is_finite(r) && (total .+= r.x)
    end
    return isnothing(total) ? ComplexF64[] : total
end
function trace(R::Result)
    n = isempty(R.records) ? 0 : length(first(R.records).x)
    return sum(solution, _selected_paths(R; multiple_results = true); init = zeros(ComplexF64, n))
end
