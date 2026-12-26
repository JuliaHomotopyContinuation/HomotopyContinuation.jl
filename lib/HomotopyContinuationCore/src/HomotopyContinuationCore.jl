module HomotopyContinuationCore

using EnumX: @enumx
using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: AcbRefVector
import LinearAlgebra
import Random

# Layer 0: Self-contained symbolic DAG & expression-evaluation kernel
import ModelKit
import ModelKit: compose, is_real, worker_system, certification_system
# Tools for the work on the expression graph stay in the module ModelKit.
const _MODEL_KIT_ONLY = (
    :Symbolic, :DAGBuilder, :DirectionalEvaluator, Symbol("let_var!"), :definitions,
    :inline_defs, :SystemAnalysis, :TornSystem, :TornElimination, :MatroidSquaring,
    :analyze_system, :arena_stats, :dag_node_count, :dag_prod, :dag_sum, :deflate_system,
    :exact_system, Symbol("jvp!"), :mahajan_vinay_det, :matroid_circuit_squaring,
    :rationalize_literals, :reconstruct, :sub_system, :symbolic_adjugate, :symbolic_det,
    :symbolic_gradient, :tear, :unique_variable, Symbol("vjp!"), :with_arena,
)
for name in names(ModelKit)
    Base.isexported(ModelKit, name) || continue
    name in _MODEL_KIT_ONLY && continue
    name === :ModelKit && continue
    name in (:compose, :is_real) || @eval using ModelKit: $name
    @eval export $name
end
using ModelKit: AbstractHomotopy, Expression, Homotopy, InterpretedHomotopy,
    InterpretedSystem, Symbolic, System, Variable, expressions, nparameters,
    nvariables, parameters, subs, variable_groups, variables,
    WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    quick_evaluator, with_exact_program,
    ComplexDF64, ComplexQD,
    up, CDisk, abs_up, abs_down, disk_dist_up

# Layer 1a: Self-contained linear algebra kernels (dense/structured/SIMD/extended LU, QR, SVD)
include("LA.jl")
import .LA: symbolic_system, batch_eval_system, batch_scaling,
    solver_lu, factorize!, ldiv_adjoint!, extract_lane!
using .LA:
    SplitLU, SchurLU, BlockSchurLU, ConstRowSchurLU, TriSchurLU, TriSchurSpec,
    BandedLU, SplitQR, SolverLU,
    LU_SPLIT, LU_SCHUR, LU_BLOCK_SCHUR, LU_BANDED, LU_CONST_ROW, LU_QR, LU_TRI_SCHUR,
    ExtLU, ExtendedLU, SplitDDLU, ExtQR, ExtendedQR, SplitDDQR, SolverDDLA, SolverExtLA,
    BatchSplitLU, BatchSchurLU, BatchBlockSchurLU, BatchConstRowSchurLU,
    BatchTriSchurLU, BatchBandedLU, BatchQR, BatchSolverLU,
    BLU_SPLIT, BLU_SCHUR, BLU_QR, BLU_BLOCK_SCHUR, BLU_CONST_ROW,
    BLU_TRI_SCHUR, BLU_BANDED, BLU_SLOT,
    SchurTapePlan, SchurTape, BlockSchurTapePlan, TriSchurTapePlan, BandedTapePlan,
    schur_layout, block_schur_layout, const_row_layout,
    tri_schur_layout, banded_layout,
    make_lu, condest_1norm!,
    batch_factorize!, batch_ldiv!, try_extract_lane!, with_single_blas_thread

# Layer 1b: Shared internal infrastructure (formatting, progress, checkpoints)
include("printing.jl")
using .Printing: Printing
include("progress.jl")
using .Progress
export TerminalProgress
include("checkpoints.jl")
using .Checkpoints
export CheckpointStore, MemoryCheckpoints, DirectoryCheckpoints, Checkpoint,
    CheckpointRejected, checkpoint!, checkpoint_value

# Layer 1c: Self-contained Krawczyk/Arb certification, point sets, row relations,
# square-up, Kantorovich duplicate detection & PackedKDTree spatial index
include("Certification.jl")
import .Certification:
    SquaredSystem, certifiable, certify, excess_solution_check, is_excess_solution,
    is_positive, certificates, ncertified, ncertified_distinct, ndistinct_certified,
    nreal_certified, ndistinct_real_certified, ncomplex_certified,
    ndistinct_complex_certified, distinctness_proven, duplicate_groups,
    distinct_certificates, distinct_solutions, nfailed, nnotcertified,
    show_straight_line_program, solutions
using .Certification
using .Certification: Certification,
    CERTIFY_MAX_PRECISION, CertifyCache, DuplicateCache, NewtonEstimate,
    PackedKDTree, WEYL_A, WEYL_B, arb_certify!,
    certify_cache, certify_endpoint!, dd_residual!, disjoint, distinct_classes,
    endpoint_weights, find_duplicates, inside,
    is_real_cert_system, is_real_system, jacobian_lu!, newton_estimate!, outer_ball,
    sigma_reldiff, sigma_reldist
export CertificationCache, CertificationResult, CertificationSummary,
    DistinctCertifiedSolutions, DuplicateResult, SolutionCertificate,
    add_solution!, certificate_index, certificates, certification_parameters,
    certified_solution, certified_solution_interval,
    certified_solution_interval_after_krawczyk, certify, certify_solution,
    distinct_certificates, distinct_certified_solutions,
    distinct_certified_solutions!, distinct_solutions, distinctness_proven,
    duplicate_groups, duplicates!, excess_solution_check, initial_solution,
    is_certified, is_complex, is_excess_solution, ncertified,
    ncertified_distinct, nclusters, ncomplex_certified, ndistinct_certified,
    ndistinct_complex_certified, ndistinct_real_certified, nduplicates,
    nnotcertified, nprocessed, nreal_certified, show_straight_line_program,
    solution_approximation, solution_candidate, square_up, stats

# Layer 1d: Core — Homotopy protocol, tracking, endgames, solve pipeline,
# and core start systems

# Homotopy protocol & path tracking
include("homotopies/abstract_homotopy.jl")
include("tracking/factorization.jl")
include("tracking/state_and_options.jl")
include("homotopies/parameter_homotopy.jl")
include("homotopies/vtable.jl")
include("homotopies/opaque_system.jl")
include("tracking/tracker.jl")
include("tracking/regular_step.jl")
include("tracking/lu_determinants.jl")
include("tracking/qr_determinants.jl")
include("tracking/determinant_guard.jl")
include("tracking/remainder_probe.jl")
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

# High-level solve pipeline & core ab-initio start systems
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
include("homotopies/interpreted_homotopy.jl")
include("start_systems/auto_solve.jl")

include("solve/checkpoints.jl")
include("solve/solver.jl")
include("solve/iterator.jl")
include("solve/certify.jl")
include("solve/point_search.jl")
include("solve/convenience.jl")
include("solve/filters.jl")
include("solve/accessors.jl")
include("solve/solution_files.jl")
include("solve/start_validation.jl")
include("solve/start_pairs.jl")
include("tracking/endgame_tracker.jl")
include("solve/system_constructors.jl")
include("homotopies/composed.jl")
include("solve/progress.jl")
include("core_api.jl")

export AbstractStartSystemAlgorithm, TotalDegree, MultiHomogeneous, AutoStartSystem
export solutions, nsolutions, certification, orbits
function orbits end

# Shared slice-system, projective chart, row-scaling, DD polish & parallel-trace module
include("Slices.jl")
using .Slices: Slices

# Text displays for Core types
include("displays.jl")

public AbstractBatchSink, AbstractSubspaceHomotopy, AnyLinearSubspace,
    BATCH_CHUNK, BATCH_MAX_DENSE_N, BATCH_W, BatchWorkspace, BlockPermAction,
    CheckedBatchSink, ChordSegment, DDResidualBuf, ExtPoint, Extended,
    HomotopyBatch, HomotopySliceSystem, MAX_LEVEL, STRICT_RULES, SegmentState,
    Slice, StartSystemBundle, StartSystemInput, TornPlan, TorusScaling,
    TrackState, ambient_result, auto_core_short_circuit, batch_eval_and_jac!,
    batch_eval_target, batch_group, batch_lanes, batch_scaling, batch_taylor!,
    batch_track_chunk!, batch_width, batch_work, build_bundle_solver_pools,
    build_scaled_system, build_single_stage_start, build_solver_pool,
    build_start_for_chosen, bundle_start_system_name, can_batch_track,
    can_reverse, chart_scaling, chart_source_system, chart_starts,
    check_degree_zero, check_polynomial_and_dims, check_start,
    checked_bezout_product, choose_start_strategy, chord_c_omc_dc, clusters,
    compute_scale!, compute_torus_scaling, count_strategy_paths,
    default_retrack, default_workers, dispatch_solve_homotopy, each_chunk,
    each_path, emit_done!, empty_solve_result, endpoint_copy!,
    extract_polynomial_support, first_pass, first_pass_chunks,
    first_pass_options, get_batch_workspaces, group_degree_matrix,
    has_reuse_homotopy_eval, homotopy_eval!, homotopy_eval_and_jac!,
    homotopy_is_linear_t, homotopy_lu, homotopy_param_dim,
    homotopy_prepare_taylor!, homotopy_taylor!, identity_torus_scaling,
    init_batch_homotopy!, init_batch_work!, initial_rung,
    intrinsic_target_system, is_degree_bound_algorithm,
    is_unconfirmed_infinity, large_subspace_shift, ldexp_complex, ldexp_exact,
    ldexp_vec, ldexp_vec!, legacy_compile, lift_certificates, lift_point_dd,
    make_certify_caches, make_chord_segment, make_extended_aux, make_segment,
    maybe_tear_system, mbezout_dp, needs_unlimited_support, no_more_keywords,
    normalize_symmetry, only_interrupt, pack_batch_homotopy!, point_distance,
    point_groups, projected_certificates, projective_input,
    projective_patch_info, real_point, real_representative, recertify_on_original,
    refresh_endgame_worker!, refresh_tracker_log_ratios!,
    regular_tracking_options, replace_noise_scales!, resolve_expected,
    resolve_solve_options, resolve_start_algorithm, retarget_homotopy!,
    retarget_subspaces!, safety_only, set_active_path!, set_active_start!,
    set_batch_chord!, set_remaining!, set_scale!, set_segment!, set_verdict!,
    singular_clusters!, slice_system, slice_system_and_params, solve_bundle,
    solve_core, solve_options, solve_seed, solver_homotopy,
    specialize_parameters, start_coordinates, start_data, stopped,
    supports_complex_detours, supports_extended_precision, system_geometry,
    target_extrinsic, target_system_and_params, td_pow, td_pow_jet, to_symbol,
    torn_plan, track_first_batches!, track_segment, try_local_bypass,
    unscale_records_and_clusters, unwrap_homotopy, unwrap_interpreted_system,
    unwrap_modelkit_system, unwrap_segment, with_fields, with_options,
    with_path_point, with_projective_groups, worker_count, worker_homotopy

end # module HomotopyContinuationCore
