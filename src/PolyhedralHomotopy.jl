module PolyhedralHomotopy

import LinearAlgebra
import MixedSubdivisions: MixedSubdivisions, mixed_volume
using MultiFloats: Float64x2
import Random

using ..HomotopyContinuation: ModelKit, ComplexDF64, ComplexQD,
    AbstractHomotopy, ChordSegment, make_chord_segment, _chord_c_omc_dc,
    set_remaining!, Extended, DDResidualBuf, BatchWorkspace, _HomotopyBatch,
    _init_batch_work!, _batch_work, _width, BATCH_MAX_DENSE_N, batch_eval_system,
    schur_layout, HomotopySliceSystem, solver_homotopy, unwrap_homotopy, solver_lu, worker_system,
    SolverLU, factorize!, _probe_phases, probe_phase, wnorm, NewtonEstimate,
    is_converged, uf_find, uf_union!,
    Tracker, TrackerOptions, TrackerResult, _set_tracker_scale!, _track_segment, _try_local_bypass,
    DetourOptions, EndgameOptions, DeflationOptions,
    Result, PathResult, SingularCluster, is_nonsingular, is_success,
    _empty_solve_result, _stopped, first_pass, each_path, _solve_core,
    _resolve_solve_options, _check_known_kwargs, _SOLVE_HOMOTOPY_GENERIC_KWS,
    _default_workers, _worker_count,
    _StartSystemInput, TorusScaling, identity_torus_scaling, compute_torus_scaling,
    build_scaled_system, extract_polynomial_support, _check_polynomial_and_dims,
    _check_degree_zero, _unwrap_modelkit_system, _specialize_parameters, square_up,
    with_single_blas_thread, _ldexp_exact, _ldexp_complex, _ldexp_vec, _ldexp_vec!,
    _unscale_records_and_clusters, _recertify_on_original, CoefficientHomotopy,
    Solver, solver_startsolutions, _build_solver_pool,
    _StartSystemAlgorithm, _StartSystemBundle, _TotalDegreeAlg, _MultiHomogeneousAlg,
    _auto_core_short_circuit, _build_single_stage_start, _checked_bezout_product,
    mbezout_dp, multihomogeneous_bezout_number, group_degree_matrix,
    _checkpoint_hash, _count_string, _point_string, _plural, _td_pow, _td_pow_jet

import ..HomotopyContinuation: compute_scale!,
    worker_homotopy, can_reverse, supports_complex_detours, homotopy_is_linear_t,
    homotopy_param_dim, homotopy_lu, target_system_and_params, slice_system_and_params,
    chart_source_system, set_active_start!, set_active_path!, make_segment,
    make_extended_aux, homotopy_eval_and_jac!, homotopy_eval!,
    homotopy_prepare_taylor!, homotopy_taylor!, can_batch_track, batch_eval_target,
    batch_scaling, init_batch_homotopy!, set_batch_chord!, pack_batch_homotopy!,
    batch_eval_and_jac!, batch_taylor!, _has_reuse_homotopy_eval,
    supports_extended_precision,
    _solve_homotopy, _dispatch_solve_homotopy_dict, _start_data,
    _needs_unlimited_support, _choose_start_strategy, _count_strategy_paths,
    _build_start_for_chosen, _bundle_start_system_name, _build_bundle_solver_pools,
    _solve_bundle

export polyhedral, PolyhedralTracker

include("start_systems/binomial_hnf.jl")
include("start_systems/toric_homotopy.jl")
include("start_systems/toric_stage1.jl")
include("start_systems/polyhedral.jl")

# Core strategy & bundle hook implementations (dispatched strictly on PolyhedralHomotopy types)
struct _PolyhedralAlg <: _StartSystemAlgorithm end
struct _AutoPolyhedralAlg <: _StartSystemAlgorithm end

_needs_unlimited_support(::_PolyhedralAlg) = true

function _choose_start_strategy(::_PolyhedralAlg, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool)
    (; status = :ok, chosen = _PolyhedralAlg(), supports, coeffs, degs,
        groups = Vector{Int}[], D_mh = zeros(Int, 0, 0), is_large_dag = false)
end

function _choose_start_strategy(::_AutoPolyhedralAlg, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool)
    res, groups_mh = _auto_core_short_circuit(sys, n, supports, coeffs, degs,
        explicit_groups, has_explicit_kw)
    res === nothing || return res
    (; status = :ok, chosen = _PolyhedralAlg(), supports, coeffs, degs,
        groups = groups_mh, D_mh = group_degree_matrix(supports, groups_mh),
        is_large_dag = false)
end

function _count_strategy_paths(::_PolyhedralAlg, alg::_StartSystemAlgorithm, st;
        only_torus::Bool, workers::Int)
    prep = _prepare_polyhedral_supports(st.supports, st.coeffs; only_torus)
    prep === nothing && return 0
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    mv = Int(MixedSubdivisions.mixed_volume(prep[1]; show_progress = false, threads = use_threads))
    if alg isa _AutoPolyhedralAlg
        d_mh = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        return min(mv, d_mh)
    end
    mv
end

function _build_start_for_chosen(::_PolyhedralAlg, alg::_StartSystemAlgorithm,
        sys_work::ModelKit.System, st, sc::TorusScaling, scaled_coeffs;
        only_torus::Bool, balance::Bool, rng::Random.AbstractRNG, workers::Int)
    is_auto = alg isa _AutoPolyhedralAlg
    # In `:auto` affine mode with a multi-homogeneous partition (k >= 2, D_mH < D_TD),
    # switch immediately to 1-stage `:multihomogeneous` whenever MV >= D_mH!
    abort_mv = if is_auto && !only_torus && length(st.groups) >= 2
        D_mH_chk = mbezout_dp(st.D_mh, Int[length(g) for g in st.groups])
        D_TD_chk = _checked_bezout_product(st.degs)
        (D_mH_chk < D_TD_chk && D_mH_chk <= Int128(typemax(Int))) ? Int(D_mH_chk) : typemax(Int)
    else
        typemax(Int)
    end
    built, pstat = _build_polyhedral_components(sys_work, st.supports, scaled_coeffs;
        sc, raw_coeffs = st.coeffs, only_torus, abort_if_mv_ge = abort_mv, rng, workers, balance)
    if pstat === :zero_mv
        return (mode = :zero_mv, H = nothing, starts = Vector{ComplexF64}[],
            bundle = nothing, shifted_torus = false)
    elseif pstat === :ge_mh
        return _build_single_stage_start(_MultiHomogeneousAlg(), sys_work, st, sc, scaled_coeffs, rng)
    elseif pstat === :ok
        return (mode = :bundle, H = built.H_toric, starts = built.starts,
            bundle = built, shifted_torus = only_torus)
    elseif is_auto
        D_TD = _checked_bezout_product(st.degs)
        D_mH = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        fallback = D_mH < D_TD ? _MultiHomogeneousAlg() : _TotalDegreeAlg()
        return _build_single_stage_start(fallback, sys_work, st, sc, scaled_coeffs, rng)
    else
        error("MixedSubdivisions.fine_mixed_cells failed to compute a mixed subdivision.")
    end
end

_bundle_start_system_name(::_PolyhedralBundle) = :polyhedral

function _build_bundle_solver_pools(built::_PolyhedralBundle, opts_eff, retrack_eff,
        verify::Symbol, inner_cert::Symbol, eg_eff, workers::Int)
    pool1 = _build_solver_pool(built.H_toric, opts_eff, retrack_eff, :none, :none, nothing, workers)
    H_stage2 = CoefficientHomotopy(built.F_target_scaled, built.F_generic)
    pool2 = _build_solver_pool(H_stage2, opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers)
    (pool1, pool2)
end

_solve_bundle(bundle::_PolyhedralBundle; kwargs...) = _solve_polyhedral_core(bundle; kwargs...)

# ToricHomotopy pipeline & checkpoint hooks
Base.@nospecializeinfer @noinline function _dispatch_solve_homotopy_dict(H::ToricHomotopy,
        @nospecialize(starts::AbstractVector), d::Dict{Symbol,Any})
    _check_known_kwargs(_solve_homotopy, d, _SOLVE_HOMOTOPY_GENERIC_KWS)
    Base.inferencebarrier(_solve_homotopy_toric_impl)(H, starts,
        get(d, :targets, :regular)::Symbol,
        get(d, :profile, :default)::Symbol,
        get(d, :options, nothing),
        get(d, :retrack, nothing),
        get(d, :verify, :none)::Symbol,
        get(d, :certify, nothing),
        get(d, :endgame, nothing),
        get(d, :deflation, nothing),
        get(d, :detours, :default),
        get(d, :expected, length(starts)),
        Float64(get(d, :rtol, 1e-6)),
        Int(get(() -> _default_workers(H), d, :workers)))
end

_start_data(H::ToricHomotopy) = (:toric, H.table, H.cell_c_hat, H.cell_m_hat,
    H.cell_ρ, H.cell_e, H.has_cell_gauge, H.cell_of_path, _checkpoint_hash(H.F_generic.system))

"""The reusable solver for a polyhedral start system. See [`polyhedral`](@ref)."""
const PolyhedralTracker = Solver{ToricHomotopy}

"""
    polyhedral(F; options...)
    polyhedral(support, coefficients; options...)

A solver for the polyhedral start system and its start solutions. The same as
`solver_startsolutions(F; start_system = :polyhedral, options...)`.
"""
polyhedral(F; kwargs...) = solver_startsolutions(F; start_system = :polyhedral, kwargs...)
function polyhedral(support, coeffs; kwargs...)
    for row in coeffs, c in row
        z = ComplexF64(c)
        isfinite(z) && (!iszero(z) || iszero(c)) ||
            throw(ArgumentError("coefficient outside the range of ComplexF64"))
    end
    polyhedral(ModelKit.System(support, coeffs); kwargs...)
end

Base.show(io::IO, p::ToricStartPoint) = print(io, "Toric start in cell ", p.cell_id, " ", _point_string(p.y))
Base.show(io::IO, ::MIME"text/plain", p::ToricStartPoint) = show(io, p)
Base.show(io::IO, H::ToricHomotopy) = print(io, "ToricHomotopy(",
    _count_string(size(H, 2), "variable"), ", ", _count_string(length(H.cell_of_path), "path"), ")")

end # module PolyhedralHomotopy
