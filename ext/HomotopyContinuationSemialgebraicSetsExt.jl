module HomotopyContinuationSemialgebraicSetsExt

import HomotopyContinuation
import SemialgebraicSets as SAS

struct HomotopyContinuationSolver{T} <: SAS.AbstractAlgebraicSolver
    real_tol::Float64
    real_rtol::Float64
    options::T
end

Base.show(io::IO, s::HomotopyContinuationSolver) = print(io, "SemialgebraicSetsHCSolver(real_atol = ",
    s.real_tol, ", real_rtol = ", s.real_rtol, ", options = ", s.options, ")")

SAS.default_gröbner_basis_algorithm(_, ::HomotopyContinuationSolver) = SAS.NoAlgorithm()
SAS.promote_for(::Type{T}, ::Type{<:HomotopyContinuationSolver}) where {T} = float(T)

function HomotopyContinuation.semialgebraic_solver(; real_tol::Real = 1e-8, real_rtol::Real = 0, kwargs...)
    isfinite(real_tol) && real_tol >= 0 || throw(ArgumentError("invalid real tolerance"))
    isfinite(real_rtol) && real_rtol >= 0 || throw(ArgumentError("invalid relative tolerance"))
    HomotopyContinuationSolver(Float64(real_tol), Float64(real_rtol), (; kwargs...))
end

HomotopyContinuation.ModelKit.System(V::SAS.AbstractAlgebraicSet; kwargs...) =
    HomotopyContinuation.System(SAS.equalities(V); kwargs...)

function SAS.solve(V::SAS.AbstractAlgebraicSet, solver::HomotopyContinuationSolver)
    F = HomotopyContinuation.System(V)
    size(F, 1) >= size(F, 2) > 0 || return nothing
    R = HomotopyContinuation.solve(F; solver.options...)
    HomotopyContinuation.is_complete(R) && iszero(HomotopyContinuation.nsingular(R)) &&
        iszero(HomotopyContinuation.nfailed(R)) || return nothing
    HomotopyContinuation.real_solutions(R; tol = solver.real_tol, rtol = solver.real_rtol)
end

end
