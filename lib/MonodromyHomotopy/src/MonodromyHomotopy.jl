module MonodromyHomotopy

import HomotopyContinuationCore

import Arblib
import LinearAlgebra
import Random

using ModelKit: ModelKit, AbstractHomotopy, System, InterpretedSystem,
    Symbolic, Homotopy, InstructionSequence, DirectionalEvaluator,
    ComplexDF64, CDisk, DDDisk, up, disk_dist_up,
    variables, parameters, nvariables, nparameters, degrees, degree,
    coefficients, evaluate, is_real, certification_system, worker_system

using HomotopyContinuationCore.LA: LA, SolverDDLA, SplitDDQR, factorize!, with_single_blas_thread
using HomotopyContinuationCore.Printing: Printing, @named_result
using HomotopyContinuationCore.Progress: Progress
using HomotopyContinuationCore.Checkpoints: Checkpoints, CheckpointStore, DirectoryCheckpoints,
    checkpoint!, checkpoint_value
using HomotopyContinuationCore.Certification: Certification, CERTIFY_MAX_PRECISION,
    CertificationResult, CertificationSummary, CertifyCache, DuplicateCache,
    NewtonEstimate, PackedKDTree, SolutionCertificate, WEYL_A,
    acb_mid_to_qd, arb_certify!, ball_krawczyk!, ball_krawczyk_matrix!,
    certifiable, certificate_relation, certificates, certify_cache,
    certify_endpoint!, dd_residual!, disjoint, distinct_classes,
    distinctness_proven, inside, is_certified, is_complex, is_converged,
    is_real_cert_system, jacobian_lu!, kd_collect_all!, kd_enc_coord,
    kd_find_first, kd_gather_cert!, kd_gather_scaled!, kd_insert_id!,
    kd_is_finite_enc, kd_vec_coord, ncertified, ndistinct_certified,
    newton_estimate!, refine!, reindex_certificate, square_up, uf_find,
    uf_union!, weighted_krawczyk_rows!, widen_krawczyk_matrix!, wnorm
import HomotopyContinuationCore.Certification: certify, kd_store_coord, kd_store_rad, ncertified_distinct
using HomotopyContinuationCore.Slices: Slices

using CertifiedPathTracking: CertifiedPathTracking,
    CertifiedBox, CertifiedTraceResult, CertifiedTrackerWorkspace,
    boxes_disjoint, certify_parallel_trace, certify_paths
import CertifiedPathTracking: certify_monodromy_group

using HomotopyContinuationCore:
    AbstractBatchSink, AbstractSubspaceHomotopy, AutoStartSystem, BATCH_CHUNK, BATCH_W,
    BatchWorkspace, ExtPoint,
    ExtrinsicSubspaceHomotopy, GroupActions, LinearSubspace, MAX_LEVEL,
    ParameterHomotopy, PathResult, Result,
    SegmentState, Slice, SymmetryGroup, TotalDegree, Tracker,
    TrackerOptions, TrackerResult, UniquePoints,
    BlockPermAction, STRICT_RULES, StartSystemInput, TornPlan,
    batch_group, batch_width, chart_scaling, chart_starts,
    check_start, checked_bezout_product, default_workers,
    lift_certificates, lift_point_dd,
    make_certify_caches, maybe_tear_system, no_more_keywords, normalize_symmetry,
    only_interrupt, point_distance, point_groups,
    projective_input, projective_patch_info, real_representative,
    refresh_tracker_log_ratios!, regular_tracking_options,
    safety_only, solve_options, torn_plan, track_segment,
    unwrap_interpreted_system, unwrap_modelkit_system,
    worker_count,
    accuracy, add!, affine, ambient_dim,
    batch_track_chunk!, can_batch_track,
    codim, compose, compute_scale!, cond, default_retrack, dim,
    distance, each_chunk,
    each_path, endgame, extrinsic, failed, first_pass_options, fixed, geodesic,
    homotopy_eval_and_jac!, homotopy_lu, init_batch_homotopy!, intrinsic,
    is_linear, is_nonsingular,
    linear_subspace_homotopy, make_segment,
    newton, nonsingular,
    rand_subspace, residual, retarget_homotopy!, retarget_subspaces!,
    search_in_radius, set_scale!, set_segment!, singular, slice, solution,
    solver, start_coordinates, start_solution, statistics, stats,
    system, system_geometry, target_extrinsic, track,
    unwrap_homotopy, unwrap_segment, with_options, worker_homotopy

import HomotopyContinuationCore:
    Solver, emit_done!, endpoint_copy!, slice_system,
    with_projective_groups, certification,
    is_complete, is_success, nreal, nresults, nsolutions,
    orbits, real_solutions, results, seed, solve, trace, with_fields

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

export find_start_pair, verify_solution_completeness, monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult, MonodromyDecomposition,
    block_permutation_classes, nclasses, nsolutions, norbits, orbit_representatives,
    certification, permutations, trace_error, verify_completeness, monodromy_decompose!,
    is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct,
    SymmetricGroup, independent_normal, weighted_normal

function __init__()
    _register_monodromy_progress_modes!()
    return nothing
end

end # module MonodromyHomotopy
