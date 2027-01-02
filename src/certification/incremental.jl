export DistinctCertifiedSolutions, add_solution!, nduplicates

_reindex_certificate(c, i) = SolutionCertificate(
    i, c.certified, c.real, c.precision,
    c.solution, c.enclosure, c.uniqueness, c.arb_enclosure, c.arb_uniqueness, c.candidate
)

"""
    DistinctCertifiedSolutions(F, parameters = nothing; thread_safe = false)

A struct to create on the fly a list of distinct certified solutions of `F` for the given `parameters`. Use [`add_solution!`](@ref) to add a solution.
Two lists for the same system and parameters can be combined with `merge!`.
If `thread_safe` is `true`, [`add_solution!`](@ref) can be called from several threads.

If it cannot be decided whether two solutions are equal, both are kept. In this case, [`distinctness_proven`](@ref) returns `false`.
"""
mutable struct DistinctCertifiedSolutions{P, R}
    system::InterpretedSystem
    parameters::P
    roots::R
    index::_RootIndex
    candidates::Vector{Int}
    duplicates::Int
    failed::Int
    undecided::Bool
    cache::Union{Nothing, CertifyCache}
    access_lock::Union{Nothing, ReentrantLock}
end
DistinctCertifiedSolutions(
    system::InterpretedSystem, parameters::P, roots::R,
    index::_RootIndex, candidates::Vector{Int}, duplicates::Int, failed::Int,
    undecided::Bool; thread_safe = false
) where {P, R} =
    DistinctCertifiedSolutions{P, R}(
    system, parameters, roots, index, candidates,
    duplicates, failed, undecided, nothing, thread_safe ? ReentrantLock() : nothing
)

@inline _cert_system(F::ModelKit.System) = F
@inline _cert_system(F::ModelKit.InterpretedSystem) = F.system
@inline _cert_system(F::SquaredSystem) = F.original.system

function DistinctCertifiedSolutions(
        F::Union{ModelKit.System, ModelKit.InterpretedSystem, SquaredSystem},
        p = nothing; thread_safe::Bool = false
    )
    sys = _cert_system(F)
    length(sys.parameters) == (isnothing(p) ? 0 : length(p)) ||
        throw(DimensionMismatch("invalid parameter count"))
    return DistinctCertifiedSolutions(
        InterpretedSystem(sys), deepcopy(p), SolutionCertificate[],
        _RootIndex(size(sys, 2)), Int[], 0, 0, false; thread_safe
    )
end

Base.length(d::DistinctCertifiedSolutions) = length(d.roots)
Base.show(io::IO, d::DistinctCertifiedSolutions) =
    print(
    io, "DistinctCertifiedSolutions with $(length(d)) distinct ",
    Printing.plural("solution", length(d))
)
"""
    nduplicates(d)

Returns the number of certified solutions that were equal to an earlier one.
"""
nduplicates(d::DistinctCertifiedSolutions) = d.duplicates
nfailed(d::DistinctCertifiedSolutions) = d.failed
distinctness_proven(d::DistinctCertifiedSolutions) = !d.undecided
solutions(d::DistinctCertifiedSolutions) = [copy(c.solution) for c in d.roots]
certificates(d::DistinctCertifiedSolutions) = copy(d.roots)

"""
    add_solution!(d::DistinctCertifiedSolutions, x, index = 0, tid = 1; options...)

Certify the solution `x` and add it to `d` if it is not a duplicate.
Returns `(added, status, representative_index, certified_solution)` where `status` is one of
`:certified_distinct`, `:duplicate`, `:undecided` or `:not_certified`. When `added` is `true`,
`certified_solution` is the midpoint of the certified interval; otherwise `nothing`. The status `:undecided` means that
`x` was certified and added, but that it could not be decided whether it is equal to another solution.

The argument `tid` has no effect. The options `level = :full`, `max_precision = 256` and
`refine_solution = true` are as in [`certify_solution`](@ref).
"""
function add_solution!(
        d::DistinctCertifiedSolutions, x::AbstractVector, index::Integer = 0,
        tid::Integer = 1; level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        refine_solution::Bool = true
    )
    tid > 0 || throw(ArgumentError("expected a positive worker number"))
    guard = d.access_lock
    isnothing(guard) && return _add_solution!(d, x, index, level, max_precision, refine_solution)
    return @lock guard _add_solution!(d, x, index, level, max_precision, refine_solution)
end

function _add_solution!(d, x, index, level, max_precision, refine_solution)
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    length(x) == size(d.system, 2) || throw(DimensionMismatch("invalid point dimension"))
    cc = isnothing(d.cache) ? (d.cache = certify_cache(d.system)) : d.cache::CertifyCache
    c = _with_candidate(certify_endpoint!(cc, x, d.parameters, Int(index); level, max_precision, refine_solution), x)
    if !is_certified(c)
        d.failed += 1
        return (false, :not_certified, 0, nothing)
    end
    return _insert_certificate!(d, c; level, max_precision, cache = cc)
end

function _insert_certificate!(
        d, c; level::Symbol = :full,
        max_precision::Int = CERTIFY_MAX_PRECISION,
        cache::Union{Nothing, CertifyCache} = d.cache
    )
    uncertain = false
    c_orig = c
    leaf_u = _kd_gather_cert_for_insert!(d.candidates, d.index, c.enclosure)
    real_sys = nothing
    for id in d.candidates
        other = d.roots[id]
        relation = _certificate_relation(c, other)
        if relation === :undecided && level === :full
            cc = isnothing(cache) ? (d.cache = certify_cache(d.system)) : cache
            real_sys === nothing && (real_sys = is_real_cert_system(d.system, d.parameters))
            relation, c_ref, _ = @cold _resolve_undecided_pair!(
                cc, c, other, d.parameters, real_sys::Bool, max_precision
            )::Tuple{Symbol, SolutionCertificate, SolutionCertificate}
            c = c_ref
        end
        if relation === :same
            d.duplicates += 1
            return (false, :duplicate, other.index, nothing)
        end
        uncertain |= relation === :undecided
    end
    push!(d.roots, c)
    if c === c_orig
        _kd_commit_cert_path!(d.index, d.roots, length(d.roots), c.enclosure, leaf_u)
    else
        _kd_insert_cert!(d.index, d.roots, length(d.roots), c.enclosure)
    end
    d.undecided |= uncertain
    return (true, uncertain ? :undecided : :certified_distinct, c.index, copy(c.solution))
end

function Base.merge!(dest::DistinctCertifiedSolutions, src::DistinctCertifiedSolutions)
    dest === src && throw(ArgumentError("cannot merge an accumulator with itself"))
    dest.system.system == src.system.system && dest.parameters == src.parameters ||
        throw(ArgumentError("certificates must belong to the same system and parameters"))
    for c in src.roots
        _insert_certificate!(dest, c)
    end
    dest.failed += src.failed
    dest.duplicates += src.duplicates
    return dest
end

export stats, distinct_certified_solutions, distinct_certified_solutions!, ncertified_distinct

"""
    stats(d::DistinctCertifiedSolutions)

Return a named tuple with counters for processed candidates (`processed`), certified-distinct
solutions (`certified_distinct`), duplicates (`duplicates`), and non-certified candidates (`not_certified`).
"""
stats(d::DistinctCertifiedSolutions) = (
    processed = length(d) + nduplicates(d) + nfailed(d),
    certified_distinct = length(d), duplicates = nduplicates(d), not_certified = nfailed(d),
)

"""
    ncertified_distinct(d)

Returns the number of distinct certified solutions.
"""
ncertified_distinct(d::DistinctCertifiedSolutions) = length(d)
"""
    distinct_certified_solutions(F, xs, p = nothing; options...)

Return a [`DistinctCertifiedSolutions`](@ref) struct containing the distinct certified solutions obtained from the solutions `xs` of the system `F`.
Here, `xs` can also be a [`ResultIterator`](@ref HomotopyContinuation.HCCore.ResultIterator).
Compared to [`certify`](@ref) this only keeps the distinct certified solutions and not all certificates. This is in particular
useful if you want to merge multiple large solution sets into one set of distinct certified solutions. The options are those of [`certify`](@ref).
"""
function distinct_certified_solutions(F, xs, p = nothing; kwargs...)
    return distinct_certified_solutions!(DistinctCertifiedSolutions(F, p), xs; kwargs...)
end
cert_candidates(xs) = xs

"""
    distinct_certified_solutions!(d::DistinctCertifiedSolutions, xs; options...)

Add the solutions `xs` to a [`DistinctCertifiedSolutions`](@ref) struct `d`. See also [`distinct_certified_solutions`](@ref).
"""
function distinct_certified_solutions!(
        d::DistinctCertifiedSolutions, xs;
        batch_size = 256, kwargs...
    )
    batch_size > 0 || throw(ArgumentError("expected a positive batch size"))
    offset = length(d) + nduplicates(d) + nfailed(d)
    for batch in Iterators.partition(cert_candidates(xs), batch_size)
        isempty(batch) && continue
        C = certify(d.system, batch, d.parameters; batch_size, kwargs...)
        for (j, c) in enumerate(certificates(C))
            if is_certified(c)
                _insert_certificate!(d, _reindex_certificate(c, offset + j))
            else
                d.failed += 1
            end
        end
        offset += length(batch)
    end
    return d
end

export nprocessed
"""The number of solutions that were processed by a [`DistinctCertifiedSolutions`](@ref) struct."""
nprocessed(d::DistinctCertifiedSolutions) = stats(d).processed
