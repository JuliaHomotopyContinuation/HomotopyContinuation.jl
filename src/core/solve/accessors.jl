# Accessors for the data of one path and of one certificate, as in v2.

export accuracy, residual, cond, winding_number, multiplicity, steps, accepted_steps,
    rejected_steps, last_path_point

import LinearAlgebra: cond

"""
    accuracy(r::PathResult)

Get the accuracy of the solution. This is an estimate of the (relative) distance to the true solution.
For a singular solution this is an estimate of the error of the extrapolation in the endgame.
"""
accuracy(r::PathResult) = _record_accuracy(r)
accuracy(r::TrackerResult) = r.accuracy

"""
    residual(r::PathResult)

Get the residual of the solution. This is the infinity norm of the target system at the solution. It is `NaN` if the path has
no finite solution.
"""
residual(r::PathResult) = r.residual

"""
    cond(r::PathResult)

Return the condition number of the Jacobian of the target system at the solution. A high condition number indicates
that the solution is singular or on a positive dimensional component. It is `NaN` if it is not known, for example if the path failed.
"""
cond(r::PathResult) = _record_cond(r)

"""
    winding_number(r::PathResult)

Get the winding number of the solution of the path. Returns `nothing` if it wasn't computed.
"""
winding_number(r::PathResult) = r.winding > 0 ? r.winding : nothing

"""
    multiplicity(r::PathResult)

Get the multiplicity of the solution of the path. This is the number of paths that end at the same solution.
Returns `nothing` if the path has no finite solution.
"""
multiplicity(r::PathResult) = r.multiplicity > 0 ? r.multiplicity : nothing

"""
    accepted_steps(r::PathResult)

Total number of steps the path tracker accepted.
"""
accepted_steps(r::PathResult) = sum(a -> a.accepted_steps, r.attempts; init = 0)
accepted_steps(r::TrackerResult) = r.accepted_steps

"""
    rejected_steps(r::PathResult)

Total number of steps the path tracker rejected.
"""
rejected_steps(r::PathResult) = sum(a -> a.rejected_steps, r.attempts; init = 0)
rejected_steps(r::TrackerResult) = r.rejected_steps

"""
    steps(r::PathResult)

Total number of steps the path tracker performed.
"""
steps(r::Union{PathResult, TrackerResult}) = accepted_steps(r) + rejected_steps(r)

"""
    last_path_point(r::PathResult)

Returns a tuple `(x, t)` containing the last zero of ``H(x, t)`` before the endgame was used. Here, the path starts at ``t = 1``
and ends at ``t = 0``. Returns `nothing` if the endgame was not used.
"""
function last_path_point(r::PathResult)
    (isnothing(r.endgame) || isempty(r.attempts)) && return nothing
    a = last(r.attempts)
    return (a.x, isnan(r.boundary) ? a.r : r.boundary)
end

"""
    real(result; atol = 1e-6, rtol = 0.0, kwargs...)

Get all results where the solutions are real with the given tolerances.
See [`is_real`](@ref) for details. The other options are those of [`results`](@ref). See also [`real_solutions`](@ref).
"""
Base.real(R::Result; atol::Real = 1.0e-6, tol::Real = atol, rtol::Real = 0.0, kwargs...) =
    results(R; only_real = true, real_atol = tol, real_rtol = rtol, kwargs...)

export start_solution, valuation, is_invalid_startvalue

"""
    start_solution(r::PathResult)

Get the start solution of the path. Returns `nothing` if it is not known.
"""
start_solution(r::PathResult) = r.start_solution

"""
    valuation(r::PathResult)

Get the computed valuation of the path. If the `i`-th coordinate behaves like ``a t^v`` for ``t \\to 0``, then the `i`-th entry is an approximation of ``v``.
It is `NaN` if it could not be computed. Returns `nothing` if no valuation was computed for the path.
"""
valuation(r::PathResult) = r.valuation

"""
    is_invalid_startvalue(r::PathResult)

Checks whether the given start solution was not valid.
"""
is_invalid_startvalue(r::PathResult) = r.status in (
    :invalid_start, :invalid_startvalue,
    :terminated_invalid_startvalue, :terminated_invalid_startvalue_singular_jacobian,
)

# These field names are views of the current record. No duplicate state.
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
    return getfield(r, name)
end
Base.propertynames(::PathResult, private::Bool = false) =
    (
    fieldnames(PathResult)..., :solution, :path_number, :return_code, :singular,
    :accuracy, :condition_jacobian, :winding_number, :last_path_point,
    :accepted_steps, :rejected_steps, :extended_precision, :extended_precision_used, :t,
)
