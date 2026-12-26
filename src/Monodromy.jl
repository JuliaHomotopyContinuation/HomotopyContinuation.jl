module Monodromy

import Arblib
import LinearAlgebra
import Random

using ..ModelKit: ModelKit, AbstractHomotopy, System, InterpretedSystem,
    Symbolic, Homotopy, InstructionSequence, DirectionalEvaluator,
    ComplexDF64, CDisk, DDDisk, up, _disk_dist_up,
    variables, parameters, nvariables, nparameters, degrees, degree,
    coefficients, evaluate, is_real, certification_system, worker_system

using ..LA: SolverDDLA, SplitDDQR, _cond2, _damped_svd_solve, _dense_qr,
    _nullspace, _svdvals, factorize!, with_single_blas_thread

using ..CertifiedPathTracking: CertifiedBox, CertifiedTraceResult,
    CertifiedTrackerWorkspace, _CertifiedPartitionTraces, _ExactSegment,
    _bezout_bound, _certified_partition_traces, _certified_tilted_traces,
    _certified_trace_moves, _certified_trace_parameters, _certified_trace_verdict,
    _certify_disjoint_base_fiber, _certify_paths_compiled, _certify_point_box!,
    _make_exact_segment, _match_end_box_to_base, _prepare_certified_problem,
    _to_exact_complex_rat, boxes_disjoint, certify_parallel_trace, certify_paths

using ..HomotopyContinuation:
    AbstractBatchSink, AbstractSubspaceHomotopy, BATCH_CHUNK, BATCH_W,
    BatchWorkspace, CERTIFY_MAX_PRECISION, CertificationResult, CertificationSummary,
    CertifyCache, CheckpointStore, DirectoryCheckpoints, DuplicateCache, ExtPoint,
    ExtrinsicSubspaceHomotopy, GroupActions, LinearSubspace, MAX_LEVEL,
    NewtonEstimate, PackedKDTree, ParameterHomotopy, PathResult, Result,
    SegmentState, Slice, SolutionCertificate, SymmetryGroup, Tracker,
    TrackerOptions, TrackerResult, UniquePoints, WEYL_A,
    _BlockPermAction, _CheckpointDestination, _ProgressMode, _ProgressObserver,
    _STRICT_RULES, _StartSystemInput, _TornPlan, _acb_mid_to_qd, _advance_paths!,
    _batch_group, _batch_width, _box_table, _build_slice_system,
    _certificate_relation, _chart, _chart_scaling, _chart_starts, _check_on_chart, _check_start,
    _checked_bezout_product, _checkpoint_hash, _checkpoint_store, _count_string,
    _dd_scaled_residual, _default_workers, _emit_progress, _evaluator,
    _extra_values!, _extract_modelkit_system, _finish_paths!, _geometry_stage, _is_charted,
    _kd_collect_all!, _kd_enc_coord, _kd_find_first, _kd_gather_cert!,
    _kd_gather_scaled!, _kd_insert_id!, _kd_is_finite_enc, _kd_vec_coord,
    _label, _lift_certificates, _lift_point_dd, _make_certify_caches,
    _maybe_tear_system, _no_more_keywords, _normalize_symmetry, _num,
    _observer, _observing, _only_interrupt, _open_rolling,
    _overdet_consistent_step, _parallel_trace_error, _params_to_subspace,
    _path_progress, _plural, _point_distance, _point_groups,
    _print_block, _print_fieldname, _print_fieldnames, _print_header,
    _println_warning, _progress, _progress_log, _progress_loop,
    _progress_option, _progress_values!, _projective_input,
    _projective_patch_info, _projective_slice_system, _projective_system, _real_representative, _refine_dd_batch,
    _refresh_tracker_log_ratios!, _register_progress_mode!,
    _regular_tracking_options, _reindex_certificate, _row_scale_spec,
    _safety_only, _sample_scaled_subspace, _save_rolling!, _short_list,
    _solve_options, _solve_stage, _subspace_to_params, _torn_plan,
    _trace_defect, _trace_parameters, _trace_translate, _track_segment,
    _unwrap_interpreted_system, _unwrap_modelkit_system, _v2_time,
    _widen_krawczyk_matrix!, _with_progress, _worker_count,
    @named_result,
    accuracy, add!, affine, ambient_dim, arb_certify!, ball_krawczyk!,
    ball_krawczyk_matrix!, batch_track_chunk!, can_batch_track, certifiable,
    certificates, certify_cache, certify_endpoint!, checkpoint!, checkpoint_value,
    codim, compose, compute_scale!, cond, dd_residual!, default_retrack, dim,
    disjoint, distance, distinct_classes, distinctness_proven, each_chunk,
    each_path, endgame, extrinsic, failed, first_pass_options, fixed, geodesic,
    homotopy_eval_and_jac!, homotopy_lu, init_batch_homotopy!, inside, intrinsic,
    is_certified, is_complex, is_converged, is_linear, is_nonsingular,
    is_real_cert_system, jacobian_lu!, linear_subspace_homotopy, make_segment,
    ncertified, ndistinct_certified, newton, newton_estimate!, nonsingular,
    rand_subspace, refine!, residual, retarget_homotopy!, retarget_subspaces!,
    search_in_radius, set_scale!, set_segment!, singular, slice, solution,
    solver, square_up, start_coordinates, start_solution, statistics, stats,
    system, system_geometry, target_extrinsic, track, uf_find, uf_union!,
    unwrap_homotopy, unwrap_segment, weighted_krawczyk_rows!, with_options,
    wnorm, worker_homotopy

import ..HomotopyContinuation:
    Solver, _emit_done!, _endpoint_copy!, _finish_solver_progress,
    _kd_store_coord, _kd_store_rad, _progress_finish, _progress_stage,
    _render_mode_lines!, _slice_system, _update_mode_panel!,
    _with_projective_groups, certification, certify, certify_monodromy_group,
    is_complete, is_success, ncertified_distinct, nreal, nresults, nsolutions,
    orbits, real_solutions, results, seed, solutions, solve, trace, with_fields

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

Base.show(io::IO, o::MonodromyOptions) = print(io, "MonodromyOptions(graph = :", o.graph,
    ", stopping = :", o.stopping, ")")
Base.show(io::IO, ::MIME"text/plain", o::MonodromyOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "MonodromyOptions"), io)

end # module Monodromy
