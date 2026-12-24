module HomotopyContinuation

using Reexport: @reexport
using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import MixedSubdivisions
import Random

@reexport using HomotopyContinuationCore
import ModelKit
using ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, ComplexVec, ComplexVec8, TaylorVector, _quick_evaluator,
    BALL_U, up, down, ddup, l1, rot_i,
    CDisk, DDDisk, NODISK, NODDDISK, abs_up, abs_down, dd_abs_up, dd_abs_down,
    _disk_dist_up, _disk_dist_down, disk_mag, dddisk_mag, TaylorModel3,
    mul_0_alpha, mul_01, mul_pm1, eval_tm_range, eval_tm_range_centered,
    eval_tm_at, arb_tm_interpreter,
    is_real, worker_system, certification_system

import HomotopyContinuationCore:
    Solver, _build_bundle_solver_pools, _build_start_for_chosen,
    _choose_start_strategy, _count_strategy_paths,
    _dispatch_solve_homotopy_dict, _emit_done!, _endpoint_copy!,
    _finish_solver_progress, _has_reuse_homotopy_eval,
    _kd_store_coord, _kd_store_rad, _needs_unlimited_support,
    _finish_progress_mode!, _resolve_start_alg, _slice_system, _sliced_system, _solve_bundle, _solve_homotopy, _start_data, _update_panel_mode!,
    ambient_dim, batch_eval_and_jac!, batch_eval_target, batch_scaling,
    batch_taylor!, can_batch_track, can_reverse, certification, certify,
    chart_source_system, codim, compute_scale!, dim, has_worker_homotopy,
    homotopy_eval!, homotopy_eval_and_jac!, homotopy_is_linear_t,
    homotopy_lu, homotopy_param_dim, homotopy_prepare_taylor!,
    homotopy_taylor!, init_batch_homotopy!, is_complete, is_success,
    make_extended_aux, make_segment, ncertified_distinct, nresults,
    nsolutions, orbits, pack_batch_homotopy!, paths_to_track,
    read_checkpoint, real_solutions, results, seed, set_active_path!,
    set_active_start!, set_batch_chord!, slice_system_and_params,
    solutions, solve, solver_startsolutions, supports_complex_detours,
    target_system_and_params, trace, with_fields, worker_homotopy,
    write_checkpoint!

using HomotopyContinuationCore:
    @endgame_route, @named_result, AbstractBatchSink,
    AbstractStartSystemBundle, BATCH_CHUNK, BATCH_MAX_DENSE_N,
    BATCH_MIN_PATHS, BATCH_W, BatchWorkspace, CERTIFY_MAX_PRECISION,
    CertifyCache, ChordSegment, DDResidualBuf, DOUBLE_DOUBLE,
    DuplicateCache, Endgame, ExtPoint, Extended, ExtendedLU,
    HomotopySliceSystem, IntrinsicSubspaceHomotopy,
    LAPACK_INV_MIN, MAX_LEVEL, NamedResult, NewtonEstimate, PackedKDTree,
    SegmentState, Slice, SolverDDLA, SolverLU, SolverSeg, SplitDDLU,
    SplitDDQR, SplitLU, TorusScaling, TrackState, WEYL_A,
    _BlockPermAction, _CheckpointDestination, _InverseBlock, _ProgressObserver,
    _ProgressPanel, _RowScaleSpec, _SOLVE_HOMOTOPY_GENERIC_KWS,
    _STRICT_RULES, _SparseRow, _StartSystemInput, _TornPlan,
    _acb_mid_to_qd, _ambient_result,
    _analyze_start_strategy_auto_shortcircuit, _box_excludes_zero,
    _box_table, _build_slice_system, _build_solver_pool, _cball_to_acb!,
    _cdiv_cached, _certificate_relation, _chart_groups, _chart_scaling,
    _chart_starts, _check_degree_zero, _check_known_kwargs,
    _check_polynomial_and_dims, _check_start, _checked_bezout_product,
    _checkpoint_hash, _checkpoint_store, _chord_c_omc_dc, _cond2,
    _count_string, _counts, _damped_svd_solve, _data, _dd_scaled_residual,
    _default_workers, _dense_qr, _emit_progress, _empty_solve_result,
    _estimate_expanded_terms, _evaluator, _extract_modelkit_system,
    _generic_base_parameters, _geometry_stage, _has_charts,
    _homogeneous_chart, _intrinsic_target_system, _inv_matrix_lapack!, _inverse_block,
    _inverse_columns!, _invert_split_lu!, _is_degree_bound_alg,
    _is_unconfirmed_infinity,
    _kd_collect_all!, _kd_enc_coord, _kd_find_first, _kd_gather_cert!,
    _kd_gather_scaled!, _kd_insert_id!, _kd_is_finite_enc, _kd_vec_coord,
    _label, _ldexp_complex, _ldexp_exact, _ldexp_vec, _ldexp_vec!,
    _least_squares_factor, _least_squares_solve, _lift_certificates,
    _lift_point_dd, _make_certify_caches, _maybe_tear_system, _meter,
    _normalize_start, _normalize_symmetry, _nullspace, _num,
    _numerical_rank, _observer, _observing, _only_interrupt,
    _open_rolling, _overdet_consistent_step,
    _parallel_trace_error, _params_to_subspace, _plural, _point_distance,
    _point_string, _print_block, _print_fieldname, _print_fieldnames,
    _print_header, _print_points, _print_warning, _println_warning,
    _probe_phases, _progress, _progress_batch, _progress_loop,
    _progress_option, _progress_units, _proves_row_rank, _qd_segment!,
    _quantity, _real_point, _recertify_on_original,
    _refine_dd_batch, _refresh_endgame_worker!,
    _refresh_tracker_log_ratios!, _regular_tracking_options,
    _reindex_certificate, _relative_trace_error, _remember_row!,
    _replace_noise_scales!, _resolve_solve_options, _row_scale_spec,
    _row_scales_at, _safety_only,
    _sample_scaled_subspace, _save_rolling!, _shared_evaluator,
    _short_list, _size_string, _size_summary, _slice_equations,
    _slice_rows,
    _solve_ab_initio_entry, _solve_core, _solve_options,
    _solve_options_dict, _specialize_parameters, _stopped,
    _subspace_to_params, _svd, _svdvals, _syzygy_row_basis, _td_pow,
    _td_pow_jet, _throughput, _torn_plan, _trace_defect,
    _trace_parameters, _trace_translate, _try_local_bypass,
    _unscale_records_and_clusters, _unwrap_interpreted_system,
    _unwrap_modelkit_system, _widen_krawczyk_matrix!, _with_progress,
    _worker_count, arb_certify!, ball_krawczyk_matrix!, batch_eval_system,
    batch_track_chunk!, build_scaled_system, cauchy_endgame, certifiable,
    certify_cache, certify_endpoint!, clusters, compute_torus_scaling,
    confirm, dd_buffer, dd_residual!, default_retrack, disjoint,
    distinct_classes, each_chunk, each_path, extended_newton_update!,
    extract_polynomial_support, factorize!, first_pass, first_pass_options,
    identity_torus_scaling, inside, is_converged, is_real_cert_system,
    jacobian_lu!, make_chord_segment, mbezout_dp, newton_estimate!,
    outer_ball, overlapping_pairs, probe_phase, projection_coefficients,
    projection_interval, refine!, retarget_homotopy!, retarget_subspaces!, schur_layout,
    set_remaining!, set_segment!, set_verdict!, singular_clusters!,
    solver_lu, start_coordinates,
    system_geometry, target_extrinsic, taylor_coefficients!,
    track_endgame, track_line,
    uf_find, uf_union!, unwrap_homotopy, update_weights!,
    weighted_krawczyk_rows!, with_options, with_single_blas_thread, wnorm

# Polyhedral start systems (`lib/PolyhedralHomotopy` candidate)
include("start_systems/binomial_hnf.jl")
include("start_systems/toric_homotopy.jl")
include("start_systems/toric_stage1.jl")
include("start_systems/polyhedral.jl")

# Certified polydisk path tracking, monodromy groups & honest trace verification
# (`lib/CertifiedPathTracking` candidate)
include("certification/certified_tracker.jl")
include("certification/certified_monodromy.jl")
include("certification/checkpointed_paths.jl")
include("certification/displays.jl")

# Parameterized monodromy solver (`lib/MonodromyHomotopy` candidate)
include("monodromy/options_and_result.jl")
include("monodromy/classes.jl")
include("monodromy/seed.jl")
include("monodromy/fiber_pool.jl")
include("monodromy/failure_log.jl")
include("monodromy/graph_and_scheduler.jl")
include("monodromy/checkpoints.jl")
include("monodromy/slice_family.jl")
include("monodromy/trace_partition.jl")
include("monodromy/conjugate_partition.jl")
include("monodromy/linear_subspace.jl")
include("monodromy/driver_and_verify.jl")
include("monodromy/progress.jl")
include("monodromy/displays.jl")

# Numerical algebraic geometry (`lib/NumericalAlgebraicGeometry` candidate)
include("geometry/progress.jl")
include("geometry/witness.jl")
include("geometry/verify.jl")
include("geometry/regeneration.jl")
include("geometry/decomposition.jl")
include("geometry/component_groups.jl")
include("geometry/operations.jl")
include("geometry/local.jl")
include("geometry/singular.jl")
include("geometry/diagnostics.jl")
include("geometry/audit.jl")
include("geometry/repair.jl")
include("geometry/verify_decomposition.jl")
include("geometry/pseudo_witness.jl")
include("geometry/pseudo_membership.jl")
include("geometry/pseudo_operations.jl")
include("geometry/multiproj_trace.jl")
include("geometry/newton_polytope.jl")
include("geometry/implicit_equations.jl")
include("geometry/displays.jl")

# User-facing interface layer & v2 compatibility
include("interface.jl")
include("hc_compat.jl")

# Native pkgimage precompilation workload
@static if !WASM_BUILD
    include("precompile.jl")
else
    using HomotopyContinuationCore: _ENDGAME_ROUTES
end

end # module
