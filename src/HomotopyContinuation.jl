module HomotopyContinuation

using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
using DynamicPolynomials: @polyvar
export @polyvar
import Random

# Layer 0: Self-contained symbolic DAG & expression-evaluation kernel
include("ModelKit.jl")
import .ModelKit: is_real, worker_system, certification_system
using .ModelKit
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
    name in _MODEL_KIT_ONLY || @eval export $name
end
using .ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    quick_evaluator, with_exact_program,
    ComplexDF64, ComplexQD,
    BALL_U, up, down, ddup, l1, rot_i,
    CDisk, DDDisk, NODISK, NODDDISK, abs_up, abs_down, dd_abs_up, dd_abs_down,
    disk_dist_up, disk_dist_down, disk_mag, dddisk_mag, TaylorModel3,
    mul_0_alpha, mul_01, mul_pm1, eval_tm_range, eval_tm_range_centered,
    eval_tm_at, arb_tm_interpreter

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
    schur_model, schur_layout, block_schur_layout, const_row_layout,
    tri_schur_layout, banded_layout,
    make_lu, tracker_lu, inv_matrix!, condest_1norm!, condest_1norm, orth_residual,
    batch_factorize!, batch_ldiv!, try_extract_lane!, with_single_blas_thread

# Layer 1b: Shared internal infrastructure (formatting, progress, checkpoints)
include("printing.jl")
using .Printing: Printing, NamedResult, @named_result
include("progress.jl")
using .Progress
export TerminalProgress
include("checkpoints.jl")
import .Checkpoints: read_checkpoint, write_checkpoint!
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
    show_straight_line_program, solutions, kd_store_coord, kd_store_rad
using .Certification
using .Certification: Certification,
    CERTIFY_MAX_PRECISION, CertifyCache, DuplicateCache, NewtonEstimate,
    PackedKDTree, WEYL_A, WEYL_B, arb_certify!, ball_krawczyk!, ball_krawczyk_matrix!,
    certify_cache, certify_endpoint!, dd_residual!, disjoint, distinct_classes,
    endpoint_weights, find_duplicates, inside, is_converged,
    is_real_cert_system, is_real_system, jacobian_lu!, newton_estimate!, newton_estimates!, outer_ball,
    overlapping_pairs, probe_phase, projection_coefficients,
    projection_interval, refine!, sigma_reldiff, sigma_reldist, uf_find, uf_union!,
    weighted_krawczyk_rows!, wnorm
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
include("core/homotopies/abstract_homotopy.jl")
include("core/tracking/factorization.jl")
include("core/tracking/state_and_options.jl")
include("core/homotopies/parameter_homotopy.jl")
include("core/homotopies/vtable.jl")
include("core/homotopies/opaque_system.jl")
include("core/tracking/tracker.jl")
include("core/tracking/regular_step.jl")
include("core/tracking/lu_determinants.jl")
include("core/tracking/qr_determinants.jl")
include("core/tracking/determinant_guard.jl")
include("core/tracking/remainder_probe.jl")
include("core/homotopies/linear_subspaces.jl")
include("core/tracking/step_kernels.jl")
include("core/tracking/precision_ladder.jl")
include("core/tracking/driver.jl")
include("core/tracking/restart.jl")
include("core/tracking/interactive.jl")
include("core/tracking/batch_workspace.jl")
include("core/homotopies/batch_parameters.jl")
include("core/tracking/batch_tracker.jl")
include("core/homotopies/subspace_homotopies.jl")

# Endgames, multi-projective charts & LVZ deflation
include("core/endgame/charts.jl")
include("core/endgame/chart_certify.jl")
include("core/endgame/system_geometry.jl")
include("core/endgame/deflation_stages.jl")
include("core/endgame/deflation.jl")
include("core/endgame/regularity.jl")
include("core/endgame/batch_regularity.jl")
include("core/endgame/rational_poles.jl")
include("core/endgame/tangent_probe.jl")
include("core/endgame/chart_confirm.jl")
include("core/endgame/power_series.jl")
include("core/endgame/cauchy.jl")

# High-level solve pipeline & core ab-initio start systems
include("core/solve/interface.jl")
include("core/solve/result.jl")
include("core/solve/conflicts.jl")
include("core/solve/interrupts.jl")
include("core/solve/batch_sinks.jl")
include("core/solve/detours.jl")
include("core/solve/endgame_stage.jl")
include("core/solve/tearing.jl")
include("core/solve/pipeline.jl")

include("core/start_systems/scaling.jl")
include("core/start_systems/total_degree.jl")
include("core/start_systems/mbezout.jl")
include("core/start_systems/multihomogeneous.jl")
include("core/start_systems/coefficient_homotopy.jl")
include("core/homotopies/interpreted_homotopy.jl")
include("core/start_systems/auto_solve.jl")

include("core/solve/checkpoints.jl")
include("core/solve/solver.jl")
include("core/solve/iterator.jl")
include("core/solve/certify.jl")
include("core/solve/point_search.jl")
include("core/solve/convenience.jl")
include("core/solve/filters.jl")
include("core/solve/accessors.jl")
include("core/solve/solution_files.jl")
include("core/solve/start_validation.jl")
include("core/solve/start_pairs.jl")
include("core/tracking/endgame_tracker.jl")
include("core/solve/system_constructors.jl")
include("core/homotopies/composed.jl")
include("core/solve/progress.jl")
include("core/api.jl")

export orbits
function orbits end

# Shared slice-system, projective chart, row-scaling, DD polish & parallel-trace module
include("slices.jl")
using .Slices: Slices

# Layer 2: Polyhedral start-system submodule (isolates MixedSubdivisions)
include("PolyhedralHomotopy.jl")
using .PolyhedralHomotopy
using .PolyhedralHomotopy: ToricHomotopy, ToricStartPoint, polyhedral_start_system
include("core/start_systems/polyhedral_solve.jl")
export PolyhedralStartSolutionsIterator, mixed_volume, polyhedral, PolyhedralTracker

function _resolve_start_system(s::Symbol)::_StartSystemAlgorithm
    s === :total_degree && return _TotalDegreeAlg()
    s === :multihomogeneous && return _MultiHomogeneousAlg()
    s === :polyhedral && return _PolyhedralAlg()
    s === :auto && return _AutoPolyhedralAlg()
    throw(ArgumentError(
        "start_system must be :auto, :total_degree, :multihomogeneous, or :polyhedral, got :$s"))
end

# Layer 3: Certified polydisk path tracking, monodromy groups & honest trace verification
include("CertifiedPathTracking.jl")
using .CertifiedPathTracking
using .CertifiedPathTracking: CertifiedTrackerWorkspace, boxes_disjoint
export CertifiedBox, CertifiedTubeSegment, CertifiedPathResult, CertifiedPaths,
    certify_path, certify_paths, CertifiedMonodromyLoop, certify_monodromy_loop,
    CertifiedMonodromyGroup, certify_monodromy_group, group_order, is_transitive,
    is_primitive, minimal_block_systems, StrandSeparation, separate_strands,
    CertifiedTraceResult, certify_parallel_trace, checkpointed_certify_paths

# Layer 4: Parameterized & slice monodromy solver
include("Monodromy.jl")
using .Monodromy
using .Monodromy: FiberPool # Used by src/core/solve/point_search.jl and wasm/src/workspace.jl
export find_start_pair, verify_solution_completeness, monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult, MonodromyDecomposition,
    block_permutation_classes, nclasses, nsolutions, norbits, orbit_representatives,
    certification, permutations, trace_error, verify_completeness, monodromy_decompose!,
    is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct,
    SymmetricGroup, independent_normal, weighted_normal

# Layer 5: Numerical algebraic geometry (witness sets, NID, projections, implicitization)
include("NumericalAlgebraicGeometry.jl")
using .NumericalAlgebraicGeometry
using .NumericalAlgebraicGeometry: index_subsets # Used by wasm/src/deflation.jl
export AbstractProjectionMap, AuditFinding, AuditReport, CrossCheckResult,
    DecompositionComparison, DecompositionUpdate, DeflatedWitness, EDCriticalPoints,
    EvidenceCard, ImageDimension, ImplicitEquationsResult, Implicitization,
    LVZDeflation, LinearProjection, LocalAlgebra, LocalBranches, MultidegreeWitness,
    MultiprojectiveMembership, MultiprojectiveWitnessCollection, NewtonPolytopeOracle,
    NewtonPolytopeResult, NumericalInterpolationTable, NumericalIrreducibleDecomposition,
    PathAccounting, PathReplayHandle, PolynomialMap, PolytopeOracleResult,
    ProjectedDecomposition, ProjectedWitness, ProjectiveDecomposition,
    PseudoMembershipResult, PseudoVerificationReport, PseudoWitnessCollection,
    PseudoWitnessSet, RationalMap, RealPointsPerComponent, RecoveryReport,
    RepairAction, RepairReport, RepairStep, TraceTestResult, TropicalMembershipResult,
    VerificationReport, WitnessSet, audit, certify_component_group,
    certify_component_groups, compare_decompositions, component_groups, components,
    cross_check, decompose, deflate_lvz, deflate_witness, diagnose,
    diagonal_intersection, ed_critical_points, evidence_cards,
    extract_image_equations, fiber_degree, fiber_dim, fiber_slice, fiber_trace_test,
    image_dim, image_dimension, image_points, image_slice, implicitize,
    intersect_hypersurface, intersect_pseudo_witness_sets, intersect_witness_sets,
    is_irreducible, lifts, linear_subspace, local_algebra, local_branches, membership,
    move_slice, multiprojective_membership, multiprojective_trace_test,
    multiprojective_witness_collection, n_components, ncomponents, newton_polytope,
    newton_polytope_oracle, nid, numerical_hilbert_function,
    numerical_irreducible_decomposition, path_accounting, polytope_lattice_points,
    project_decomposition, project_witness, projected_trace_test, projection_boundary,
    projection_fiber, projection_map, projective_nid, projective_witness_sets,
    pseudo_membership, pseudo_witness_set, query_newton_polytope,
    real_points_per_component, reduced_support, refine_partition, regenerate,
    regeneration, repair_decomposition, resolve_singular, retrack, retry_stage,
    sample, sample_points, singular_locus, slice_pseudo_witness, source_dim, system,
    tangent_space, target_dim, trace_test, tropical_membership, verify_decomposition,
    verify_pseudo_witness, witness_set, witness_sets, witness_superset,
    witness_supersets

# Layer 6: Text displays & pkgimage precompilation workload
include("core/displays.jl")
!WASM_BUILD && include("precompile.jl")

end # module
