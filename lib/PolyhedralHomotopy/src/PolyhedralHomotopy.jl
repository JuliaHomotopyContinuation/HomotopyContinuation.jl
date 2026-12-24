module PolyhedralHomotopy

import LinearAlgebra
import MixedSubdivisions
import Random
using MultiFloats: Float64x2

using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
import HomotopyContinuationCore:
    _build_bundle_solver_pools, _build_start_for_chosen,
    _choose_start_strategy, _count_strategy_paths,
    _dispatch_solve_homotopy_dict, _has_reuse_homotopy_eval,
    _needs_unlimited_support, _solve_bundle, _solve_homotopy,
    _start_data, batch_eval_and_jac!, batch_eval_target, batch_scaling,
    batch_taylor!, can_batch_track, can_reverse, chart_source_system,
    compute_scale!, homotopy_eval!,
    homotopy_eval_and_jac!, homotopy_is_linear_t, homotopy_lu,
    homotopy_param_dim, homotopy_prepare_taylor!, homotopy_taylor!,
    init_batch_homotopy!, make_extended_aux, make_segment,
    pack_batch_homotopy!, set_active_path!, set_active_start!,
    set_batch_chord!, slice_system_and_params, supports_complex_detours,
    target_system_and_params, worker_homotopy

using HomotopyContinuationCore:
    AbstractStartSystemBundle, BATCH_MAX_DENSE_N, BATCH_W, BatchWorkspace,
    ChordSegment, ComplexDF64, ComplexQD, ComplexVec8, DDResidualBuf,
    Extended, HomotopySliceSystem, NewtonEstimate, SolverLU, TorusScaling,
    _SOLVE_HOMOTOPY_GENERIC_KWS, _StartSystemInput,
    _analyze_start_strategy_auto_shortcircuit, _build_solver_pool,
    _check_degree_zero, _check_known_kwargs, _check_polynomial_and_dims,
    _checked_bezout_product, _checkpoint_hash, _chord_c_omc_dc,
    _default_workers,
    _empty_solve_result, _ldexp_complex, _ldexp_exact, _ldexp_vec,
    _ldexp_vec!, _plural, _probe_phases, _recertify_on_original,
    _resolve_solve_options, _solve_core, _specialize_parameters, _stopped,
    _td_pow, _td_pow_jet, _try_local_bypass, _unscale_records_and_clusters,
    _unwrap_modelkit_system, _worker_count, batch_eval_system,
    build_scaled_system, clusters, compute_torus_scaling, each_path,
    extract_polynomial_support, factorize!, first_pass,
    identity_torus_scaling, is_converged, make_chord_segment, mbezout_dp,
    probe_phase, schur_layout, set_remaining!, solver_lu, uf_find,
    uf_union!, unwrap_homotopy, with_single_blas_thread, wnorm,
    worker_system

include("binomial_hnf.jl")
include("toric_homotopy.jl")
include("toric_stage1.jl")
include("polyhedral.jl")

end # module PolyhedralHomotopy
