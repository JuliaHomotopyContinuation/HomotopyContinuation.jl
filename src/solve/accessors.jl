# Accessors for the data of one path and of one certificate, as in v2.

export accuracy, residual, cond, winding_number, multiplicity, steps, accepted_steps,
    rejected_steps, last_path_point, solution_candidate, solution_approximation,
    certified_solution_interval, is_complex, distinct_certificates, distinct_solutions

import LinearAlgebra: cond

"""
    accuracy(r)

An estimate of the (relative) error of the solution of the path result `r`. For a singular
solution this is an estimate from the extrapolation in the endgame.
"""
accuracy(r::PathResult) = _record_accuracy(r)
accuracy(r::TrackerResult) = r.accuracy

"""
    residual(r)

The infinity norm of the target system at the solution of the path result `r`. The value is
`NaN` if the path has no finite solution.
"""
residual(r::PathResult) = r.residual

"""
    cond(r)

The condition number of the Jacobian of the target system at the solution of the path result
`r`. A large number indicates that the solution is singular or lies on a positive-dimensional
component. The value is `NaN` if it is not known, for example for a failed path.
"""
cond(r::PathResult) = _record_cond(r)

"""
    winding_number(r)

The winding number of the path at its solution. Returns `nothing` if it was not computed.
"""
winding_number(r::PathResult) = r.winding > 0 ? r.winding : nothing

"""
    multiplicity(r)

The number of paths that end at the solution of the path result `r`. Returns `nothing` if the
path has no finite solution.
"""
multiplicity(r::PathResult) = r.multiplicity > 0 ? r.multiplicity : nothing

"""
    accepted_steps(r)

The number of steps that the path tracker accepted.
"""
accepted_steps(r::PathResult) = sum(a -> a.accepted_steps, r.attempts; init = 0)
accepted_steps(r::TrackerResult) = r.accepted_steps

"""
    rejected_steps(r)

The number of steps that the path tracker rejected.
"""
rejected_steps(r::PathResult) = sum(a -> a.rejected_steps, r.attempts; init = 0)
rejected_steps(r::TrackerResult) = r.rejected_steps

"""
    steps(r)

The number of steps that the path tracker performed, accepted and rejected.
"""
steps(r::Union{PathResult,TrackerResult}) = accepted_steps(r) + rejected_steps(r)

"""
    last_path_point(r)

The tuple `(x, t)` with the last point of the path before the endgame. Here the path starts at
`t = 0` and ends at `t = 1`. Returns `nothing` if the endgame did not run.
"""
function last_path_point(r::PathResult)
    (isnothing(r.endgame) || isempty(r.attempts)) && return nothing
    a = last(r.attempts)
    (a.x, a.t)
end

"""
    real(R::Result; atol = 1e-6, rtol = 0.0)

All path results of `R` with a real solution. See also [`real_solutions`](@ref).
"""
Base.real(R::Result; atol::Real = 1e-6, tol::Real = atol, rtol::Real = 0.0, kwargs...) =
    results(R; only_real = true, real_atol = tol, real_rtol = rtol, kwargs...)

## Certificates

"""
    solution_candidate(c::SolutionCertificate)

The numerical solution that `c` belongs to.
"""
solution_candidate(c::SolutionCertificate) = c.solution

"""
    certified_solution_interval(c::SolutionCertificate)

An `Arblib.AcbMatrix` with a vector of complex intervals that contains exactly one zero of the
system. Returns `nothing` if `is_certified(c)` is `false`.
"""
function certified_solution_interval(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_enclosure) || return c.arb_enclosure
    n = length(c.enclosure)
    prec = max(c.precision, 64)
    v = _cball_to_acb!(AcbRefVector(n; prec), c.enclosure, Arblib.Mag())
    I = Arblib.AcbMatrix(n, 1; prec)
    for i in 1:n
        I[i, 1] = v[i]
    end
    I
end

"""
    solution_approximation(c::SolutionCertificate)

The midpoint of [`certified_solution_interval`](@ref) as a `Vector{ComplexF64}`. Returns
`nothing` if `is_certified(c)` is `false`.
"""
function solution_approximation(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_enclosure) || return vec(ComplexF64.(c.arb_enclosure))
    ComplexF64[d.m for d in c.enclosure]
end

"""
    is_complex(c::SolutionCertificate)

Returns `true` if `c` proves that the zero is not real. If `is_real(c)` and `is_complex(c)` are
both `false`, the certificate does not decide this.
"""
function is_complex(c::SolutionCertificate)
    is_certified(c) && !is_real(c) || return false
    I = certified_solution_interval(c)
    any(z -> !Arblib.contains_zero(Arblib.imagref(z)), I)
end

"""
    distinct_certificates(C::CertificationResult)

One certificate for each distinct certified zero.
"""
function distinct_certificates(C::CertificationResult)
    seen = Set{Int}()
    [c for (c, k) in zip(C.certificates, C.classes) if k != 0 && !(k in seen) && (push!(seen, k); true)]
end

"""
    distinct_solutions(C::CertificationResult)

One numerical solution for each distinct certified zero.
"""
distinct_solutions(C::CertificationResult) = solution_approximation.(distinct_certificates(C))
