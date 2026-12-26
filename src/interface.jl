# User-facing interface layer preserving upstream's v2/v3 keyword & Symbol API
# (`start_system = :auto / :total_degree / :multihomogeneous / :polyhedral`) on top
# of the typed `AbstractStartSystemAlgorithm` dispatch in Core and PolyhedralHomotopy.

function _symbol_to_start_alg(s::Symbol)::AbstractStartSystemAlgorithm
    s === :auto && return AutoPolyhedral()
    s === :total_degree && return TotalDegree()
    s === :multihomogeneous && return MultiHomogeneous()
    s === :polyhedral && return Polyhedral()
    throw(
        ArgumentError(
            "start_system must be :auto, :total_degree, :multihomogeneous, or :polyhedral, got :$s"
        )
    )
end
_symbol_to_start_alg(alg::AbstractStartSystemAlgorithm) = alg

function paths_to_track(
        F::StartSystemInput;
        start_system::Union{Symbol, AbstractStartSystemAlgorithm} = :auto,
        projective = :auto,
        only_non_zero::Bool = false,
        only_torus::Bool = only_non_zero,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        tearing = TearingMode.Safe,
        threading::Bool = true,
        workers::Int = default_workers(threading),
        seed::Union{Nothing, Integer} = nothing,
    )
    return paths_to_track(
        F, _symbol_to_start_alg(start_system);
        projective, only_non_zero, only_torus, variable_groups,
        target_parameters, tearing, threading, workers, seed
    )
end

function solve(
        @nospecialize(F::StartSystemInput);
        start_system::Union{Symbol, AbstractStartSystemAlgorithm} = :auto,
        kw...
    )
    return solve(F, _symbol_to_start_alg(start_system); kw...)
end

function Solver(
        @nospecialize(F::StartSystemInput);
        start_parameters::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        path = PathKind.Linear,
        start_system::Union{Nothing, Symbol, AbstractStartSystemAlgorithm} = nothing,
        only_torus::Bool = false,
        balance::Bool = false,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        scaling = ScalingMode.Auto,
        seed::Union{Nothing, Integer} = nothing,
        projective = :auto,
        fixed_rows::Integer = 0, kw...
    )
    alg = start_system === nothing ? AutoPolyhedral() : _symbol_to_start_alg(start_system)
    return Solver(
        F, alg; start_parameters, target_parameters, path,
        eager_bootstrap = start_system !== nothing,
        only_torus, balance, variable_groups, scaling, seed, projective, fixed_rows, kw...
    )
end

function solver_startsolutions(
        F::StartSystemInput;
        start_system::Union{Symbol, AbstractStartSystemAlgorithm} = :auto, kwargs...
    )
    return solver_startsolutions(F, _symbol_to_start_alg(start_system); kwargs...)
end
function solver_startsolutions(
        G::Slice, F::Slice;
        start_system::Union{Symbol, AbstractStartSystemAlgorithm} = :auto, kwargs...
    )
    return solver_startsolutions(G, F, _symbol_to_start_alg(start_system); kwargs...)
end
