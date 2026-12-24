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

The tuple `(x, t)` with the last point of the path before the endgame. The path starts at
`t = 1` and ends at `t = 0`. Returns `nothing` if the endgame did not run.
"""
function last_path_point(r::PathResult)
    (isnothing(r.endgame) || isempty(r.attempts)) && return nothing
    a = last(r.attempts)
    (a.x, isnan(r.boundary) ? a.r : r.boundary)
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
solution_candidate(c::SolutionCertificate) = c.candidate

export initial_solution, certified_solution, certified_solution_interval_after_krawczyk
"""The v2 name for [`solution_candidate`](@ref)."""
initial_solution(c::SolutionCertificate) = solution_candidate(c)
"""The v2 name for [`certified_solution_interval`](@ref)."""
certified_solution(c::SolutionCertificate) = certified_solution_interval(c)

"""
    certified_solution_interval(c::SolutionCertificate)

An `Arblib.AcbMatrix` with bounds on the uniqueness region. For the disk test,
uniqueness applies to the disks, not the corners of their rectangular bounds. Returns `nothing` if `is_certified(c)` is `false`.
"""
function certified_solution_interval(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_uniqueness) || return c.arb_uniqueness
    _interval_matrix(c.uniqueness, max(c.precision, 64))
end

"""
    certified_solution_interval_after_krawczyk(c::SolutionCertificate)

Return the tighter enclosure obtained by the Krawczyk step, or `nothing` on failure.
For the disk test, both interval functions give rectangular bounds on the proof disks.
"""
function certified_solution_interval_after_krawczyk(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_enclosure) || return c.arb_enclosure
    _interval_matrix(c.enclosure, max(c.precision, 64))
end

function _interval_matrix(disks, prec)
    n = length(disks)
    v = _cball_to_acb!(AcbRefVector(n; prec), disks, Arblib.Mag())
    I = Arblib.AcbMatrix(n, 1; prec)
    for i in 1:n
        I[i, 1] = v[i]
    end
    I
end

"""
    solution_approximation(c::SolutionCertificate)

The midpoint of [`certified_solution_interval_after_krawczyk`](@ref) as a `Vector{ComplexF64}`. Returns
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
is_complex(c::SolutionCertificate) = _proven_nonreal(c)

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

export start_solution, valuation, is_invalid_startvalue

"""
    start_solution(r::PathResult)

Return the start coordinates of this path or `nothing` if no start was recorded.
For a generated start system these are the coordinates in the start system.
"""
start_solution(r::PathResult) = r.start_solution

"""
    valuation(r::PathResult)

Return the estimated orders of the coordinates near the target. For a coordinate
that behaves like `a*t^v`, the logarithmic derivative `real(t*x′/x)` tends to `v`.
An undefined coordinate gives `NaN`. Return `nothing` without power series samples.
"""
valuation(r::PathResult) = r.valuation

"""Return true if the input point failed the start check."""
is_invalid_startvalue(r::PathResult) = r.status in (:invalid_start, :invalid_startvalue,
    :terminated_invalid_startvalue, :terminated_invalid_startvalue_singular_jacobian)

# V2 field names are views of the current record. No duplicate state.
function Base.getproperty(r::PathResult, name::Symbol)
    name === :solution && return r.x
    name === :path_number && return path_number(r)
    name === :return_code && return is_success(r) ? :success :
        (r.status === :invalid_start ? :terminated_invalid_startvalue : r.status)
    name === :singular && return is_singular(r)
    name === :accuracy && return accuracy(r)
    name === :condition_jacobian && return cond(r)
    name === :winding_number && return winding_number(r)
    name === :last_path_point && return last_path_point(r)
    name === :accepted_steps && return accepted_steps(r)
    name === :rejected_steps && return rejected_steps(r)
    name === :extended_precision && return !isnothing(r.x_ext)
    name === :extended_precision_used && return _extended_precision(r) ||
        any(a -> a.extended_precision_used, r.attempts)
    if name === :t
        (is_finite(r) || is_excess_solution(r)) && return 0.0
        isempty(r.attempts) && return 1.0
        return isnothing(r.endgame) || isnan(r.boundary) ? last(r.attempts).r : r.boundary
    end
    getfield(r, name)
end
Base.propertynames(::PathResult, private::Bool = false) =
    (fieldnames(PathResult)..., :solution, :path_number, :return_code, :singular,
        :accuracy, :condition_jacobian, :winding_number, :last_path_point,
        :accepted_steps, :rejected_steps, :extended_precision, :extended_precision_used, :t)
