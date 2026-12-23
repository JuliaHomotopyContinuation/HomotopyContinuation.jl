module PolyhedralHomotopy

import LinearAlgebra
import MixedSubdivisions
import Random
using MultiFloats: Float64x2

using HomotopyContinuationCore:
    HomotopyContinuationCore, ModelKit,
    AbstractSolverHomotopy, AbstractStartSystemAlgorithm,
    AbstractStartSystemBundle, BATCH_MAX_DENSE_N, BATCH_W, BatchWorkspace,
    CertifyMode, ChordSegment, CoefficientHomotopy, ComplexDF64, ComplexQD,
    ComplexVec8, DDResidualBuf, DeflationOptions, DetourMode, DetourOptions,
    EndgameMode, EndgameOptions, Extended, HomotopySliceSystem,
    MultiHomogeneous, NewtonEstimate, PathRecord, SingularCluster,
    SolveOptions, SolveProfile, SolveResult, SolveTargets, SolverLU, System,
    TorusScaling, TotalDegree, Tracker, TrackerOptions, VerifyMode,
    _StartSystemInput,
    _analyze_start_strategy_auto_shortcircuit, _build_solver_pool,
    _check_degree_zero, _check_polynomial_and_dims,
    _checked_bezout_product, _checkpoint_hash, _chord_c_omc_dc,
    _default_workers,
    _empty_solve_result, _ldexp_complex, _ldexp_exact, _ldexp_vec,
    _ldexp_vec!, _plural, _probe_phases, _recertify_on_original,
    _resolve_expected, _resolve_solve_options, _solve_core,
    _specialize_parameters, _stopped,
    _td_pow, _td_pow_jet, _to_symbol, _try_local_bypass,
    _unscale_records_and_clusters,
    _unwrap_modelkit_system, _worker_count, batch_eval_system,
    build_scaled_system, compute_torus_scaling, each_path,
    endgame, extract_polynomial_support, factorize!, first_pass,
    identity_torus_scaling, is_converged, is_success, make_chord_segment,
    mbezout_dp, multihomogeneous_bezout_number, probe_phase, schur_layout,
    set_remaining!, solver_lu, solver_startsolutions, square_up, track,
    uf_find, uf_union!, unwrap_homotopy, with_single_blas_thread, wnorm,
    worker_system

import HomotopyContinuationCore:
    _build_bundle_solver_pools, _build_start_for_chosen,
    _choose_start_strategy, _count_strategy_paths,
    _dispatch_solve_homotopy, _has_reuse_homotopy_eval,
    _needs_unlimited_support, _solve_bundle,
    _start_data, batch_eval_and_jac!, batch_eval_target, batch_scaling,
    batch_taylor!, can_batch_track, can_reverse, chart_source_system,
    compute_scale!, default_solve_options, extended_aux_type, homotopy_eval!,
    homotopy_eval_and_jac!, homotopy_is_linear_t, homotopy_lu,
    homotopy_param_dim, homotopy_prepare_taylor!, homotopy_taylor!,
    init_batch_homotopy!, make_extended_aux, make_segment,
    pack_batch_homotopy!, set_active_path!, set_active_start!,
    set_batch_chord!, slice_system_and_params, supports_complex_detours,
    target_system_and_params, worker_homotopy

include("binomial_hnf.jl")
include("toric_homotopy.jl")
include("toric_stage1.jl")
include("polyhedral.jl")

end # module PolyhedralHomotopy
