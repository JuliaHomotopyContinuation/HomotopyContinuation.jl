export CertificationCache, certification_parameters, certify_solution

"""
    CertificationCache(F)

Allocate a reusable certification workspace for one system. Pass it to
`certify(F, points, p, cache)` or `certify(F, points; cache)`. One call
can use several workers. Use a separate workspace for each concurrent call.
"""
const CertificationCache = CertifyCache
CertifyCache(F::System) = CertifyCache(InterpretedSystem(F))

function _checked_cache_system(F, cache::CertifyCache)
    sys = _unwrap_modelkit_system(F)
    (sys === cache.F.system || sys == cache.F.system) ||
        throw(ArgumentError("certification cache belongs to a different system"))
    return cache.F
end

const _CertificationSystem = Union{System, InterpretedSystem}
certify(F::_CertificationSystem, xs, p, cache::CertifyCache; kwargs...) =
    certify(F, xs, p; cache, kwargs...)

"""
    certification_parameters(p; prec = 256)

Copy the parameter values for repeated calls to [`certify_solution`](@ref).
HomotopyContinuation keeps the input precision and constructs enclosures at each proof
precision. The v2 keyword `prec` does not round the input.
"""
function certification_parameters(p::Union{Nothing, AbstractVector}; prec::Int = 256)
    prec > 0 || throw(ArgumentError("expected a positive precision"))
    return isnothing(p) ? nothing : collect(p)
end

"""
    certify_solution(F, x, p, cache, index = 1, check_real = true; kwargs...)

Return one [`Certificate`](@ref) for the candidate `x`. Set `check_real` to
false to skip the reality test. A true value still requires a real system
and real parameters. Set `refine_solution = false` to skip initial Newton
refinement. HomotopyContinuation retains the proof boxes for every successful certificate.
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
    return certify_endpoint!(cache, x, p, Int(index); level, max_precision, refine_solution, real_system)
end
