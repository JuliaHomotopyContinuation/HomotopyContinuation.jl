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
        tearing::Symbol = :safe,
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

Base.@nospecializeinfer function solve(
        @nospecialize(F::StartSystemInput);
        start_system::Union{Symbol, AbstractStartSystemAlgorithm} = :auto,
        @nospecialize(progress = :auto),
        @nospecialize(show_progress = nothing), iterator_only::Bool = false,
        @nospecialize(bitmask = nothing), @nospecialize(stop_early_cb = nothing),
        catch_interrupt::Bool = false, @nospecialize(target_subspace = nothing),
        @nospecialize(projective = :auto), @nospecialize(intrinsic = :auto), kw...
    )
    alg = _symbol_to_start_alg(start_system)
    solve_ab_initio_entry(
        F, alg, solve_options_dict(kw), Progress.option(progress, show_progress),
        iterator_only, bitmask, stop_early_cb, catch_interrupt, target_subspace,
        projective, intrinsic
    )
end

Base.@nospecializeinfer function Solver(
        @nospecialize(F::StartSystemInput);
        @nospecialize(start_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        path::Symbol = :linear,
        @nospecialize(start_system::Union{Nothing, Symbol, AbstractStartSystemAlgorithm} = nothing),
        only_torus::Bool = false,
        balance::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
        scaling::Symbol = :auto,
        @nospecialize(seed::Union{Nothing, Integer} = nothing),
        @nospecialize(projective = :auto),
        fixed_rows::Int = 0, kw...
    )
    alg = start_system === nothing ? AutoPolyhedral() : _symbol_to_start_alg(start_system)
    Solver(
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
