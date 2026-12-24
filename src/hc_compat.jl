"""
    using HomotopyContinuation.HCCompat

Use v2 conventions for homogeneous coordinates, singular counts and
witness selection. Import this module in place of `using HomotopyContinuation`.
"""
module HCCompat
import ..HomotopyContinuation
import Random

# Keep one implementation of the APIs with identical semantics.
for name in names(HomotopyContinuation)
    name in (
        :HomotopyContinuation, :HCCompat, :solve, :nsingular, :paths_to_track, :bezout_number,
        :total_degree, :polyhedral, :solver_startsolutions, :nid, :witness_set,
        :witness_sets, :numerical_irreducible_decomposition, :WitnessSet, :EndgameOptions, :PathResult,
        :monodromy_solve, :permutations, :certify, :regeneration,
        :UniquePoints, :search_in_radius, :add!,
    ) && continue
    @eval import ..HomotopyContinuation: $name
    @eval export $name
end
export solve, nsingular, paths_to_track, bezout_number, FiniteException,
    total_degree, polyhedral, solver_startsolutions

struct FiniteException <: Exception
    dim::Int
end
Base.showerror(io::IO, err::FiniteException) =
    print(io, "expected isolated roots, dimension is at least ", err.dim)

function _coordinates(F, projective, variable_groups = nothing)
    sys = HomotopyContinuation._unwrap_modelkit_system(F)
    m, n = size(sys)
    groups = projective === false ? nothing : HomotopyContinuation._chart_groups(sys, variable_groups)
    use_chart = projective === :auto ? !isnothing(groups) && n > length(groups) : projective
    deficit = n - m - (use_chart === true && !isnothing(groups) ? length(groups) : 0)
    deficit > 0 && throw(FiniteException(deficit))
    return use_chart
end

solve(args...; kwargs...) = HomotopyContinuation.solve(args...; kwargs...)
function solve(F::HomotopyContinuation._StartSystemInput, args...; projective = :auto, kwargs...)
    if length(args) == 1 && args[1] isa AbstractVector && haskey(kwargs, :target_parameters) &&
            !haskey(kwargs, :start_parameters) && !haskey(kwargs, :p₁) && !haskey(kwargs, :start_subspace)
        # With no initial fiber v2 builds a new start system for the target.
        return solve(F; projective, kwargs...)
    end
    if !haskey(kwargs, :start_subspace) && !haskey(kwargs, :target_subspace)
        projective = _coordinates(F, projective, get(kwargs, :variable_groups, nothing))
    end
    if isempty(args) && !haskey(kwargs, :seed)
        return HomotopyContinuation.solve(F; projective, seed = rand(Random.RandomDevice(), UInt32), kwargs...)
    end
    return HomotopyContinuation.solve(F, args...; projective, kwargs...)
end
# A reverse solve must use the same path as the forward solve. v2 scripts
# often include the random phase in the supplied start system itself.
function solve(
        G::HomotopyContinuation._StartSystemInput, F::HomotopyContinuation._StartSystemInput, starts;
        projective = :auto, gamma = 1, kwargs...
    )
    projective = _coordinates(G, projective)
    return HomotopyContinuation.solve(G, F, starts; projective, gamma, kwargs...)
end
function solve(
        G::AbstractVector{<:Symbolic}, F::AbstractVector{<:Symbolic}, starts;
        variables = nothing, kwargs...
    )
    vars = isnothing(variables) ? ModelKit.variables([G; F]) : variables
    return solve(System(G, vars), System(F, vars), starts; kwargs...)
end
function solve(
        rows::AbstractVector{<:Symbolic}, args...;
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...
    )
    return solve(System(rows; variables, parameters, variable_groups), args...; kwargs...)
end
function solve(
        G::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike},
        F::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, starts;
        variable_ordering = nothing, variables = variable_ordering, kwargs...
    )
    vars = isnothing(variables) ? ModelKit._mp_variables([collect(G); collect(F)]) : variables
    return solve(System(G; variables = vars), System(F; variables = vars), starts; kwargs...)
end
function solve(
        rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, args...;
        parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
        variable_groups = nothing, kwargs...
    )
    return solve(System(rows; parameters, variables, variable_groups), args...; kwargs...)
end
nsingular(R::SolveResult; counting_multiplicities = false, kwargs...) =
    HomotopyContinuation.nsingular(R; counting_multiplicities, kwargs...)
nsingular(R; kwargs...) = HomotopyContinuation.nsingular(R; kwargs...)
function bezout_number(F; kwargs...)
    Base.depwarn("bezout_number is deprecated, use paths_to_track(F; start_system = :total_degree)", :bezout_number)
    return HomotopyContinuation.bezout_number(F; kwargs...)
end
function paths_to_track(
        F::HomotopyContinuation._StartSystemInput; target_parameters = nothing,
        projective = :auto, kwargs...
    )
    if isnothing(target_parameters) && nparameters(F) > 0
        target_parameters = HomotopyContinuation._generic_base_parameters(nparameters(F), get(kwargs, :seed, nothing))
    end
    projective = _coordinates(F, projective, get(kwargs, :variable_groups, nothing))
    return HomotopyContinuation.paths_to_track(F; projective, target_parameters, kwargs...)
end
function paths_to_track(
        rows::AbstractVector{<:Symbolic};
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...
    )
    return paths_to_track(System(rows; variables, parameters, variable_groups); kwargs...)
end
function paths_to_track(
        rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike};
        parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
        variable_groups = nothing, kwargs...
    )
    return paths_to_track(System(rows; parameters, variables, variable_groups); kwargs...)
end
paths_to_track(args...; kwargs...) = HomotopyContinuation.paths_to_track(args...; kwargs...)
function solver_startsolutions(F::HomotopyContinuation._StartSystemInput; projective = :auto, kwargs...)
    projective = _coordinates(F, projective, get(kwargs, :variable_groups, nothing))
    return HomotopyContinuation.solver_startsolutions(F; projective, kwargs...)
end
solver_startsolutions(rows::AbstractVector{<:Symbolic}; kwargs...) =
    solver_startsolutions(System(rows); kwargs...)
solver_startsolutions(
    rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike};
    parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
    variable_groups = nothing, kwargs...
) =
    solver_startsolutions(System(rows; parameters, variables, variable_groups); kwargs...)
total_degree(F; kwargs...) = solver_startsolutions(F; start_system = :total_degree, kwargs...)
polyhedral(F; kwargs...) = solver_startsolutions(F; start_system = :polyhedral, kwargs...)
polyhedral(support, coeffs; kwargs...) = HomotopyContinuation.polyhedral(support, coeffs; kwargs...)

solver_startsolutions(G::HomotopyContinuation.Slice, F::HomotopyContinuation.Slice; kwargs...) =
    HomotopyContinuation.solver_startsolutions(G, F; kwargs...)

const PathResult = HomotopyContinuation.PathRecord
export PathResult
include("geometry/hc_compat.jl")
include("monodromy/hc_compat.jl")

export permutations, certify, nnotcertified, start_iterator_length, target_iterator_length,
    npaths, IteratorCertificationResult

function permutations(R::MonodromyResult; reduced = true)
    # v2 removes repeated columns but keeps a recorded identity permutation.
    ps = reduced ? unique(R.permutations) : R.permutations
    return isempty(ps) ? zeros(Int, nsolutions(R), 0) : stack(ps)
end
# Retain the actual path and endpoint counts. HomotopyContinuation uses its own spatial
# index and has no binary space partition to expose.
struct IteratorCertificationResult
    result::CertificationResult
    starts::Int
    paths::Int
end
Base.show(io::IO, R::IteratorCertificationResult) = print(
    io, "IteratorCertificationResult(",
    ncertified(R.result), " certified of ", R.paths, " paths)"
)
function Base.show(io::IO, ::MIME"text/plain", R::IteratorCertificationResult)
    return HomotopyContinuation._print_block(io) do io
        HomotopyContinuation._print_header(io, "IteratorCertificationResult")
        println(io, "• start iterator length: ", R.starts)
        println(io, "• tracked paths: ", R.paths)
        c, r = ncertified(R.result), nreal_certified(R.result)
        println(io, "• individually certified: ", c, " (", r, " real, ", c - r, " complex)")
        println(io, "• not certified: ", length(certificates(R.result)) - c)
        d, dr = ndistinct_certified(R.result), ndistinct_real_certified(R.result)
        print(io, "• distinct certified: ", d, " (", dr, " real, ", d - dr, " complex)")
    end
end
start_iterator_length(R::IteratorCertificationResult) = R.starts
target_iterator_length(R::IteratorCertificationResult) = length(certificates(R.result))
npaths(R::IteratorCertificationResult) = R.paths
nnotcertified(R::IteratorCertificationResult) = target_iterator_length(R) - ncertified(R)
for f in (
        :certificates, :ncertified, :ndistinct_certified, :nreal_certified,
        :ndistinct_real_certified, :ncomplex_certified, :ndistinct_complex_certified,
        :distinctness_proven, :duplicate_groups,
    )
    @eval HomotopyContinuation.$f(R::IteratorCertificationResult) = HomotopyContinuation.$f(R.result)
end
# HomotopyContinuation retains the proof enclosures in every full certificate.
function certify(args...; extended_certificate::Bool = false, kwargs...)
    return HomotopyContinuation.certify(args...; kwargs...)
end
function certify(
        F, it::ResultIterator, p = nothing; leaf_size_bound = 256,
        batch_size = leaf_size_bound, boundaries = nothing, coordinate = nothing,
        certify_oversized_leaves = true, max_depth = nothing,
        extended_certificate::Bool = false, kwargs...
    )
    result = HomotopyContinuation.certify(F, it, p; batch_size, kwargs...)
    result isa CertificationSummary && return result
    return IteratorCertificationResult(result, length(start_solutions(it)), length(it))
end

end
