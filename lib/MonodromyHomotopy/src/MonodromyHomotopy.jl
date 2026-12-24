module MonodromyHomotopy

import Arblib
import LinearAlgebra
import Random

import HomotopyContinuationCore:
    Solver, _emit_done!, _endpoint_copy!, _finish_solver_progress,
    _kd_store_coord, _kd_store_rad, _slice_system, certification, certify, is_complete,
    is_success, ncertified_distinct, nresults, nsolutions, orbits,
    real_solutions, results, seed, solutions, solve, trace, with_fields

import CertifiedPathTracking: certify_monodromy_group

using HomotopyContinuationCore:
    HomotopyContinuationCore, ModelKit,
    @named_result, AbstractBatchSink, AbstractSolverHomotopy,
    AbstractSubspaceHomotopy, AutoStartSystem, BATCH_CHUNK,
    BATCH_MIN_PATHS, BATCH_W, BatchWorkspace, CDisk, CERTIFY_MAX_PRECISION,
    Certificate, CertificationResult, CertifyCache, CheckpointStore,
    ComplexDF64, DuplicateCache, ExtPoint, ExtrinsicSubspaceHomotopy,
    InterpretedSystem, LinearSubspace, MAX_LEVEL, NewtonEstimate,
    PackedKDTree, ParameterHomotopy, PathRecord, PathResult, SegmentState,
    SolverDDLA, SolverSeg, SplitDDQR, Symbolic, SymmetryGroup, System,
    Tracker, TrackerOptions, UniquePoints, WEYL_A, _AnyLinearSubspace,
    _BlockPermAction,
    _CheckpointDestination, _ProgressObserver, _STRICT_RULES,
    _StartSystemInput, _TornPlan, _acb_mid_to_qd, _box_table,
    _build_slice_system, _certificate_relation, _chart_starts, _check_start,
    _checkpoint_hash, _checkpoint_store, _cond2, _count_string,
    _damped_svd_solve, _dd_scaled_residual, _default_workers, _dense_qr,
    _disk_dist_up, _emit_progress, _evaluator, _extract_modelkit_system,
    _geometry_stage, _kd_collect_all!, _kd_enc_coord, _kd_find_first,
    _kd_gather_cert!, _kd_gather_scaled!, _kd_insert_id!,
    _kd_is_finite_enc, _kd_vec_coord, _lift_certificates, _lift_point_dd,
    _make_certify_caches, _maybe_tear_system, _normalize_symmetry,
    _nullspace, _num, _observer, _observing, _only_interrupt, _open_rolling,
    _overdet_consistent_step,
    _parallel_trace_error, _params_to_subspace, _plural, _point_distance,
    _print_block, _print_fieldname, _print_fieldnames, _print_header,
    _println_warning, _progress, _progress_loop, _progress_option,
    _real_point, _refine_dd_batch, _refresh_tracker_log_ratios!,
    _regular_tracking_options, _reindex_certificate, _row_scale_spec,
    _safety_only,
    _sample_scaled_subspace, _save_rolling!, _short_list, _solve_options,
    _subspace_to_params, _svdvals, _torn_plan,
    _trace_defect, _trace_parameters, _trace_translate,
    _unwrap_interpreted_system, _widen_krawczyk_matrix!, _with_progress,
    _worker_count, add!, ambient_dim, arb_certify!, ball_krawczyk_matrix!,
    batch_track_chunk!, can_batch_track, certifiable, certification_system,
    certify_cache, certify_endpoint!, checkpoint!, checkpoint_value, codim,
    compute_scale!, confirm, dd_residual!, default_retrack, degrees, dim,
    distinct_classes, distinctness_proven, each_chunk, each_path,
    factorize!, first_pass_options, homotopy_eval_and_jac!, homotopy_lu,
    init_batch_homotopy!, intrinsic, is_certified, is_converged,
    is_real_cert_system, jacobian_lu!, linear_subspace_homotopy,
    make_segment, ncertified, ndistinct_certified, newton_estimate!,
    nparameters, nvariables, parameters, rand_subspace, refine!,
    retarget_homotopy!, retarget_subspaces!, search_in_radius,
    set_scale!, set_segment!, square_up, start_coordinates, stats,
    system_geometry, target_extrinsic, track, uf_find, uf_union!,
    unwrap_homotopy, up, weighted_krawczyk_rows!, with_options,
    with_single_blas_thread, wnorm, worker_homotopy, worker_system

using CertifiedPathTracking:
    CertifiedPathTracking,
    CertifiedBox, CertifiedTraceResult, CertifiedTrackerWorkspace,
    _CertifiedPartitionTraces, _ExactSegment, _bezout_bound,
    _certified_partition_traces, _certified_tilted_traces,
    _certified_trace_moves, _certified_trace_parameters,
    _certified_trace_verdict, _certify_disjoint_base_fiber,
    _certify_paths_compiled, _certify_point_box!, _make_exact_segment,
    _match_end_box_to_base, _prepare_certified_problem,
    _to_exact_complex_rat, boxes_disjoint, certify_parallel_trace

include("options_and_result.jl")
include("classes.jl")
include("seed.jl")
include("fiber_pool.jl")
include("failure_log.jl")
include("graph_and_scheduler.jl")
include("checkpoints.jl")
include("slice_family.jl")
include("trace_partition.jl")
include("conjugate_partition.jl")
include("linear_subspace.jl")
include("driver_and_verify.jl")
include("progress.jl")
include("displays.jl")

end # module MonodromyHomotopy
