export CertificationCache, certification_parameters, certify_solution

"""
    CertificationCache(F)

Contains the necessary data structures for [`certify`](@ref). This is useful for certifying solutions of the same system `F` several times.
It is used by `certify(F, points, p, cache)` or `certify(F, points; cache)`. Note that a cache must not be used by two calls at the same time.
"""
const CertificationCache = CertifyCache
CertifyCache(F::System) = CertifyCache(InterpretedSystem(F))

function _checked_cache_system(F, cache::CertifyCache)
    sys = _cert_system(F)
    (sys === cache.F.system || sys == cache.F.system) ||
        throw(ArgumentError("certification cache belongs to a different system"))
    return cache.F
end

const _CertificationSystem = Union{System, InterpretedSystem}

"""
    certification_parameters(p; prec = 256)

Prepare the parameters `p` for [`certify_solution`](@ref). Returns a copy of `p`, or `nothing` if `p` is `nothing`.
The argument `prec` has no effect.
"""
function certification_parameters(p::Union{Nothing, AbstractVector}; prec::Int = 256)
    prec > 0 || throw(ArgumentError("expected a positive precision"))
    return isnothing(p) ? nothing : collect(p)
end

"""
    certify_solution(F, x, p, cache, index = 1, check_real = true; options...)

Certify a single solution `x` of `F` for the parameters `p`. Returns a [`SolutionCertificate`](@ref) with the given `index`. Here, `cache` is a
[`CertificationCache`](@ref). If `check_real = false` it is not checked whether the solution is real.

### Options

* `max_precision = 256`: The maximal accuracy (in bits) that is used in the certification process.
* `refine_solution = true`: Whether to refine the solution with Newton's method before the certification.
* `level = :full`: Use `:mild` to not use arbitrary precision.
"""
function certify_solution(
        F::_CertificationSystem, x::AbstractVector,
        p::Union{Nothing, AbstractVector}, cache::CertifyCache, index::Integer = 1,
        check_real::Bool = true; level::Symbol = :full,
        max_precision::Int = CERTIFY_MAX_PRECISION, refine_solution::Bool = true,
        extended_certificate::Bool = false
    )
    f = _checked_cache_system(F, cache)
    length(x) == nvariables(f) || throw(DimensionMismatch("invalid point dimension"))
    (isnothing(p) ? 0 : length(p)) == nparameters(f) ||
        throw(DimensionMismatch("invalid parameter count"))
    Base.require_one_based_indexing(x)
    isnothing(p) || Base.require_one_based_indexing(p)
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    real_system = check_real && is_real_cert_system(f, p)
    return _with_candidate(certify_endpoint!(cache, x, p, Int(index); level, max_precision, refine_solution, real_system), x)
end
