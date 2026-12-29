module HomotopyContinuationSemialgebraicSetsExt

Base.Experimental.@optlevel 1

import HomotopyContinuation
import SemialgebraicSets as SAS

struct HomotopyContinuationSolver{T} <: SAS.AbstractAlgebraicSolver
    real_tol::Float64
    real_rtol::Float64
    has_excess_tol::Bool
    excess_residual_tol::Float64
    options::T
end

function Base.show(io::IO, s::HomotopyContinuationSolver)
    print(io, "SemialgebraicSetsHCSolver(; ")
    if s.has_excess_tol
        print(io, "excess_residual_tol = ", s.excess_residual_tol, ", ")
    end
    print(io, "real_atol = ", s.real_tol, ", real_rtol = ", s.real_rtol)
    for (name, value) in pairs(s.options)
        print(io, ", ", name, " = ")
        show(io, value)
    end
    return print(io, ")")
end

SAS.default_gröbner_basis_algorithm(_, ::HomotopyContinuationSolver) = SAS.NoAlgorithm()
SAS.promote_for(::Type{T}, ::Type{<:HomotopyContinuationSolver}) where {T} = float(T)

function HomotopyContinuation.semialgebraic_solver(;
        real_tol::Real = 1.0e-8, real_rtol::Real = 0,
        excess_residual_tol::Union{Nothing, Real} = nothing, kwargs...
    )
    isfinite(real_tol) && real_tol >= 0 || throw(ArgumentError("invalid real tolerance"))
    isfinite(real_rtol) && real_rtol >= 0 || throw(ArgumentError("invalid relative tolerance"))
    has_tol = !isnothing(excess_residual_tol)
    tol = has_tol ? Float64(excess_residual_tol) : 0.0
    !has_tol || (isfinite(tol) && tol >= 0) || throw(ArgumentError("invalid excess residual tolerance"))
    return HomotopyContinuationSolver(Float64(real_tol), Float64(real_rtol), has_tol, tol, (; kwargs...))
end

HomotopyContinuation.ModelKit.System(V::SAS.AbstractAlgebraicSet; kwargs...) =
    HomotopyContinuation.System(SAS.equalities(V); kwargs...)

function SAS.solve(V::SAS.AbstractAlgebraicSet, solver::HomotopyContinuationSolver)
    F = HomotopyContinuation.System(V)
    size(F, 1) >= size(F, 2) > 0 || return nothing
    R = if isempty(solver.options)
        HomotopyContinuation.solve(F, HomotopyContinuation.AutoStartSystem(), HomotopyContinuation.SolveOptions())
    else
        HomotopyContinuation.solve(F; solver.options...)
    end
    R isa HomotopyContinuation.Result || return nothing
    return _real_solutions(F, R, solver)
end

function _real_solutions(F, R::HomotopyContinuation.Result, solver)
    HomotopyContinuation.is_complete(R) && iszero(HomotopyContinuation.nsingular(R)) &&
        iszero(HomotopyContinuation.nfailed(R)) || return nothing
    points = HomotopyContinuation.real_solutions(R; tol = solver.real_tol, rtol = solver.real_rtol)
    if solver.has_excess_tol && size(F, 1) > size(F, 2)
        tol = solver.excess_residual_tol
        # v2 permits approximate roots only on request. Check the original
        # equations, since the tracked square system has a different residual.
        seen = HomotopyContinuation.UniquePoints(zeros(size(F, 2)), 1)
        for (i, point) in enumerate(points)
            HomotopyContinuation.add!(seen, point, i)
        end
        for r in HomotopyContinuation.path_results(R)
            HomotopyContinuation.is_excess_solution(r) || continue
            isnothing(r.endgame) || r.endgame.kind === :regular || continue
            x = HomotopyContinuation.solution(r)
            HomotopyContinuation.HCCore.real_point(x, solver.real_tol, solver.real_rtol) || continue
            maximum(abs, F(x)) <= tol || continue
            point = real.(x)
            maximum(abs, F(point)) <= tol || continue
            _, inserted = HomotopyContinuation.add!(seen, point, length(points) + 1)
            inserted && push!(points, point)
        end
    end
    return points
end

end
