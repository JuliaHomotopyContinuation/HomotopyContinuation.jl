module HomotopyContinuationCore

using Reexport: @reexport
using EnumX: @enumx
using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random

@reexport using ModelKit
import ModelKit: is_real, worker_system, certification_system
using ModelKit: ModelKit, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, _quick_evaluator,
    BALL_U, up, l1,
    CDisk, DDDisk, abs_up, abs_down, dd_abs_down,
    disk_dist_up, disk_dist_down, disk_mag, dddisk_mag,
    Expression, InterpretedSystem, Symbolic, System, Variable,
    degrees, exponents_coefficients, expressions, nparameters, nvariables,
    parameters, variable_groups, variables

# Printing & linear algebra
include("printing.jl")
include("la/svd.jl")
include("la/factorizations.jl")
include("la/dense_lu.jl")
include("la/extended_lu.jl")
include("la/qr.jl")
include("la/extended_qr.jl")
include("la/schur_lu.jl")
include("la/block_lu.jl")
include("la/const_row_lu.jl")
include("la/tri_schur_lu.jl")
include("la/banded_lu.jl")
include("la/batch_lu.jl")
include("la/schur_tape.jl")
include("la/batch_block_lu.jl")
include("la/batch_const_row_lu.jl")
include("la/batch_tri_schur_lu.jl")
include("la/batch_banded_lu.jl")
include("la/batch_qr.jl")

# Homotopy protocol & path tracking
include("homotopies/abstract_homotopy.jl")
include("tracking/factorization.jl")
include("tracking/state_and_options.jl")
include("tracking/regular_step.jl")
include("tracking/lu_determinants.jl")
include("tracking/qr_determinants.jl")
include("tracking/determinant_guard.jl")
include("tracking/remainder_probe.jl")
include("homotopies/parameter_homotopy.jl")
include("homotopies/linear_subspaces.jl")
include("tracking/step_kernels.jl")
include("tracking/precision_ladder.jl")
include("tracking/driver.jl")
include("tracking/restart.jl")
include("tracking/interactive.jl")
include("tracking/batch_workspace.jl")
include("homotopies/batch_parameters.jl")
include("tracking/batch_tracker.jl")
include("homotopies/subspace_homotopies.jl")

# Point sets, Krawczyk certification & duplicate detection (core subset)
include("certification/point_sets.jl")
include("certification/krawczyk.jl")
include("certification/row_relations.jl")
include("certification/square_up.jl")
include("certification/duplicates.jl")

# Endgames, multi-projective charts & LVZ deflation
include("endgame/charts.jl")
include("endgame/chart_certify.jl")
include("endgame/system_geometry.jl")
include("endgame/deflation_stages.jl")
include("endgame/deflation.jl")
include("endgame/regularity.jl")
include("endgame/batch_regularity.jl")
include("endgame/rational_poles.jl")
include("endgame/tangent_probe.jl")
include("endgame/chart_confirm.jl")
include("endgame/power_series.jl")
include("endgame/cauchy.jl")

# Checkpoints & generic progress engine
include("checkpoints.jl")
include("progress.jl")

# High-level solve pipeline & Core start systems
include("solve/interface.jl")
include("solve/result.jl")
include("options.jl")
include("solve/conflicts.jl")
include("solve/interrupts.jl")
include("solve/batch_sinks.jl")
include("solve/detours.jl")
include("solve/endgame_stage.jl")
include("solve/tearing.jl")
include("solve/pipeline.jl")

include("start_systems/scaling.jl")
include("start_systems/total_degree.jl")
include("start_systems/mbezout.jl")
include("start_systems/multihomogeneous.jl")
include("start_systems/coefficient_homotopy.jl")
include("start_systems/auto_solve.jl")

include("solve/solver.jl")
include("solve/iterator.jl")
include("certification/root_index.jl")
include("certification/incremental.jl")
include("certification/streaming.jl")
include("certification/cache_api.jl")
include("solve/checkpoints.jl")
include("homotopies/solver_homotopy.jl")
include("homotopies/slice_trace.jl")
include("solve/convenience.jl")
include("solve/filters.jl")
include("solve/solution_files.jl")
include("solve/point_search.jl")
include("solve/start_pairs.jl")
include("solve/progress.jl")
include("solve/displays.jl")

# Start-system extension protocol
public AbstractStartSystemBundle,
    resolve_start_algorithm, needs_unlimited_support, is_degree_bound_algorithm,
    choose_start_strategy, analyze_start_strategy_auto,
    count_strategy_paths, build_start_system,
    solve_start_bundle, build_bundle_solver_pools

# Homotopy, batch-tracking & solve-dispatch extension protocol
public ChordSegment, AbstractBatchSink, BatchWorkspace,
    BATCH_W, BATCH_MAX_DENSE_N, BATCH_CHUNK, BATCH_MIN_PATHS,
    has_reuse_homotopy_eval, chord_parameters, emit_done!,
    dispatch_solve_homotopy, start_data,
    make_chord_segment, make_segment, set_segment!, set_remaining!,
    has_worker_homotopy, worker_homotopy, can_reverse, supports_complex_detours,
    homotopy_is_linear_t, homotopy_param_dim, extended_aux_type, make_extended_aux,
    homotopy_eval!, homotopy_eval_and_jac!, homotopy_prepare_taylor!, homotopy_taylor!,
    homotopy_lu, target_system_and_params, slice_system_and_params,
    set_active_path!, set_active_start!, chart_source_system,
    can_batch_track, batch_eval_system, batch_eval_target, batch_scaling,
    init_batch_homotopy!, set_batch_chord!, pack_batch_homotopy!,
    batch_eval_and_jac!, batch_taylor!, batch_track_chunk!, unwrap_homotopy

# Progress-mode extension protocol
public update_progress_panel!, finish_progress_mode!, finish_solver_progress

# Linear algebra, tracking, certification, scaling & utility primitives
public @named_result,
    CERTIFY_MAX_PRECISION, DOUBLE_DOUBLE, MAX_LEVEL, WEYL_A,
    CertifyCache, DDResidualBuf, DuplicateCache, ExtPoint, Extended,
    HomotopySliceSystem, NewtonEstimate, PackedKDTree, SegmentState, Slice,
    SolverDDLA, SolverLU, SolverSeg, SplitDDLU, SplitDDQR, SplitLU,
    TorusScaling, TrackState,
    arb_certify!, ball_krawczyk_matrix!, build_scaled_system,
    certifiable, certify_cache, certify_endpoint!, clusters,
    compute_scale!, compute_torus_scaling, confirm,
    dd_buffer, dd_residual!, default_retrack, disjoint, distinct_classes,
    each_chunk, each_path, extended_newton_update!, extract_polynomial_support,
    factorize!, first_pass, first_pass_options,
    identity_torus_scaling, inside, is_converged, is_real_cert_system,
    jacobian_lu!, mbezout_dp, newton_estimate!, outer_ball, overlapping_pairs,
    probe_phase, projection_coefficients, projection_interval,
    refine!, retarget_homotopy!, schur_layout, set_verdict!,
    singular_clusters!, solver_lu,
    start_coordinates, system_geometry, target_extrinsic, taylor_coefficients!,
    uf_find, uf_union!, update_weights!,
    weighted_krawczyk_rows!, with_fields, with_options,
    with_single_blas_thread, wnorm

# Internal companion-package seam (PolyhedralHomotopy, CertifiedPathTracking,
# MonodromyHomotopy, NumericalAlgebraicGeometry)
public _AnyLinearSubspace, _BlockPermAction, _CheckpointDestination,
    _InverseBlock, _ProgressObserver, _ProgressPanel, _RowScaleSpec,
    _STRICT_RULES, _SparseRow, _StartSystemInput, _TornPlan,
    _acb_mid_to_qd, _ambient_result, _as_solve_profile,
    _box_excludes_zero, _box_table, _build_slice_system,
    _build_solver_pool, _cball_to_acb!, _certificate_relation, _chart_starts,
    _check_degree_zero, _check_polynomial_and_dims, _check_start,
    _checked_bezout_product, _checkpoint_hash, _checkpoint_store, _cond2,
    _count_string, _damped_svd_solve, _data, _dd_scaled_residual,
    _default_workers, _dense_qr, _emit_progress, _empty_solve_result,
    _endpoint_copy!, _estimate_expanded_terms, _evaluator,
    _extract_modelkit_system, _geometry_stage, _homogeneous_chart,
    _intrinsic_target_system, _inverse_block, _invert_split_lu!,
    _is_unconfirmed_infinity, _kd_collect_all!, _kd_enc_coord, _kd_find_first,
    _kd_gather_cert!, _kd_gather_scaled!, _kd_insert_id!, _kd_is_finite_enc,
    _kd_store_coord, _kd_store_rad, _kd_vec_coord,
    _label, _ldexp_complex, _ldexp_exact, _ldexp_vec, _ldexp_vec!,
    _lift_certificates, _lift_point_dd, _make_certify_caches,
    _maybe_tear_system, _normalize_symmetry, _nullspace, _num,
    _numerical_rank, _observer, _observing, _only_interrupt, _open_rolling,
    _overdet_consistent_step, _parallel_trace_error, _params_to_subspace,
    _plural, _point_distance, _point_string, _print_block, _print_fieldname,
    _print_fieldnames, _print_header, _print_points, _print_warning,
    _println_warning, _probe_phases, _progress, _progress_batch,
    _progress_loop, _progress_option, _proves_row_rank, _quantity,
    _real_point, _recertify_on_original, _refine_dd_batch,
    _refresh_endgame_worker!, _refresh_tracker_log_ratios!,
    _regular_tracking_options, _reindex_certificate, _replace_noise_scales!,
    _resolve_expected, _resolve_solve_options, _row_scale_spec,
    _row_scales_at, _safety_only, _sample_scaled_subspace, _save_rolling!,
    _short_list, _size_string, _slice_equations, _slice_rows, _slice_system,
    _sliced_system, _solve_core, _solve_options,
    _specialize_parameters, _stopped, _subspace_to_params, _svd, _svdvals,
    _syzygy_row_basis, _td_pow, _td_pow_jet, _throughput, _to_symbol,
    _torn_plan, _trace_defect, _trace_parameters, _trace_translate,
    _try_local_bypass, _unscale_records_and_clusters,
    _unwrap_interpreted_system, _unwrap_modelkit_system,
    _widen_krawczyk_matrix!, _with_progress, _worker_count

end # module HomotopyContinuationCore
