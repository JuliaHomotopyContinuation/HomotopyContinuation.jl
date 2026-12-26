module Monodromy

import Arblib
import LinearAlgebra
import Random

using ..ModelKit: ModelKit, AbstractHomotopy, System, InterpretedSystem,
    Symbolic, Homotopy, InstructionSequence, DirectionalEvaluator,
    ComplexDF64, CDisk, DDDisk, up, disk_dist_up,
    variables, parameters, nvariables, nparameters, degrees, degree,
    coefficients, evaluate, is_real, certification_system, worker_system

using ..LA: LA, SolverDDLA, SplitDDQR, factorize!, with_single_blas_thread
using ..Printing: Printing, @named_result
using ..Progress: Progress
using ..Checkpoints: Checkpoints, CheckpointStore, DirectoryCheckpoints,
    checkpoint!, checkpoint_value
using ..Slices: Slices

using ..CertifiedPathTracking: CertifiedPathTracking,
    CertifiedBox, CertifiedTraceResult, CertifiedTrackerWorkspace,
    boxes_disjoint, certify_parallel_trace, certify_paths
import ..CertifiedPathTracking: certify_monodromy_group

using ..HomotopyContinuation:
    AbstractBatchSink, AbstractSubspaceHomotopy, BATCH_CHUNK, BATCH_W,
    BatchWorkspace, CERTIFY_MAX_PRECISION, CertificationResult, CertificationSummary,
    CertifyCache, DuplicateCache, ExtPoint,
    ExtrinsicSubspaceHomotopy, GroupActions, LinearSubspace, MAX_LEVEL,
    NewtonEstimate, PackedKDTree, ParameterHomotopy, PathResult, Result,
    SegmentState, Slice, SolutionCertificate, SymmetryGroup, Tracker,
    TrackerOptions, TrackerResult, UniquePoints, WEYL_A,
    BlockPermAction, STRICT_RULES, StartSystemInput, TornPlan, acb_mid_to_qd,
    batch_group, batch_width, certificate_relation, chart_scaling, chart_starts,
    check_start, checked_bezout_product, default_workers, kd_collect_all!,
    kd_enc_coord, kd_find_first, kd_gather_cert!, kd_gather_scaled!, kd_insert_id!,
    kd_is_finite_enc, kd_vec_coord, lift_certificates, lift_point_dd,
    make_certify_caches, maybe_tear_system, no_more_keywords, normalize_symmetry,
    only_interrupt, overdet_consistent_step, point_distance, point_groups,
    projective_input, projective_patch_info, real_representative,
    refresh_tracker_log_ratios!, regular_tracking_options, reindex_certificate,
    safety_only, solve_options, torn_plan, track_segment,
    unwrap_interpreted_system, unwrap_modelkit_system, widen_krawczyk_matrix!,
    worker_count,
    accuracy, add!, affine, ambient_dim, arb_certify!, ball_krawczyk!,
    ball_krawczyk_matrix!, batch_track_chunk!, can_batch_track, certifiable,
    certificates, certify_cache, certify_endpoint!,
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
    Solver, emit_done!, endpoint_copy!,
    kd_store_coord, kd_store_rad, slice_system,
    with_projective_groups, certification, certify,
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
    Printing.block(io -> Printing.fieldnames_block(io, o; title = "MonodromyOptions"), io)

# Clean unexported module API (no `_` prefixes across module boundaries)
const SliceFamily = _SliceFamily
const LinearSlices = _LinearSlices
const PartitionTraces = _PartitionTraces
const call_param_sampler = _call_param_sampler
const slice_is_linear = _slice_is_linear
const slice_key = _slice_key
const slice_loop_template = _slice_loop_template
const slice_sample = _slice_sample
const slice_trace_indices = _slice_trace_indices
const slice_trace_point = _slice_trace_point
const family_decompose_impl! = _family_decompose_impl!
const is_linear_component = _is_linear_component
const monodromy_decompose_impl! = _monodromy_decompose!
const monodromy_decompose_dispatch! = _monodromy_decompose_dispatch!
const partition_trace_error = _partition_trace_error
const partition_traces = _partition_traces
const partition_translate = _partition_translate
const tilted_traces = _tilted_traces
# Used by wasm/src/
const prepare_candidate = _prepare_candidate
const commit_numerical_candidate! = _commit_numerical_candidate!
const clear_pool! = _clear_pool!
const make_petal_with_sampler = _make_petal_with_sampler
const wnorm_diff = _wnorm_diff

end # module Monodromy
