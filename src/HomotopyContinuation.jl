module HomotopyContinuation

import LinearAlgebra # Referenced by wasm/src/
import Random        # Referenced by wasm/src/solve.jl
using MultiFloats: Float64x2 # Referenced by wasm/src/systems.jl
using DynamicPolynomials: @polyvar
export @polyvar

# Layer 0: Self-contained symbolic DAG & expression-evaluation kernel
include("ModelKit.jl")
using .ModelKit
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
    ComplexDF64, ComplexQD, worker_system

# Layer 1: Self-contained linear algebra kernels (dense/structured/SIMD/extended LU, QR, SVD)
include("LA.jl")
using .LA: LA, SplitLU, ExtendedLU, factorize!

# Layers 2–4: Shared internal infrastructure (formatting, progress, checkpoints)
include("printing.jl")
using .Printing: Printing
include("progress.jl")
using .Progress
export TerminalProgress
include("checkpoints.jl")
using .Checkpoints
export CheckpointStore, MemoryCheckpoints, DirectoryCheckpoints, Checkpoint,
    CheckpointRejected, checkpoint!, checkpoint_value

# Layer 5: Self-contained Krawczyk/Arb certification, point sets, row relations,
# square-up, Kantorovich duplicate detection & PackedKDTree spatial index
include("Certification.jl")
using .Certification
using .Certification: Certification, SquaredSystem, DuplicateCache,
    NewtonEstimate, newton_estimate!, newton_estimates!, find_duplicates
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

# Layer 6: Core — Homotopy protocol, tracking, endgames, and solve pipeline
include("HCCore.jl")
using .HCCore
using .HCCore: HCCore,
    OpaqueHomotopy, AnonymousHomotopy, set_scale!,
    FactorizationWorkspace, factorization_workspace, factorize_jacobian!,
    SliceSolver, SubspaceGeodesic, DeflationResult,
    TrackState, ExtPoint, DenseLUOnly, retarget_homotopy!, set_segment!, track_line
@static if WASM_BUILD
    using .HCCore: ENDGAME_ROUTES
end
for name in names(HCCore)
    name === :HCCore && continue
    @eval export $name
end

# Layer 7: Start systems (MixedSubdivisions-free: scaling, total-degree, multi-homogeneous, ab-initio solve)
include("StartSystems.jl")
using .StartSystems
using .StartSystems:
    TotalDegreeHomotopy, TotalDegreeStartSolutionsIterator,
    MultiHomogeneousHomotopy, MultiHomogeneousStartSolutionsIterator,
    LinearProductStartSystem, total_degree_start_system,
    multihomogeneous_start_system, find_optimal_partition
export AutoStartSystem, MultiHomogeneous, TotalDegree,
    bezout_number, multihomogeneous_bezout_number, paths_to_track,
    total_degree, total_degree_start_solutions

# Layer 8: Polyhedral start-system submodule (isolates MixedSubdivisions)
include("PolyhedralHomotopy.jl")
using .PolyhedralHomotopy
using .PolyhedralHomotopy: ToricHomotopy, ToricStartPoint, polyhedral_start_system
export Polyhedral, PolyhedralStartSolutionsIterator, mixed_volume, polyhedral, PolyhedralTracker

# Layer 9: Certified polydisk path tracking, monodromy groups & honest trace verification
include("CertifiedPathTracking.jl")
using .CertifiedPathTracking
export CertifiedBox, CertifiedTubeSegment, CertifiedPathResult, CertifiedPaths,
    CertifiedTrackOptions, PreconditionerMode,
    certify_path, certify_paths, CertifiedMonodromyLoop, certify_monodromy_loop,
    CertifiedMonodromyGroup, certify_monodromy_group, group_order, is_transitive,
    is_primitive, minimal_block_systems, StrandSeparation, separate_strands,
    CertifiedTraceResult, certify_parallel_trace, checkpointed_certify_paths

# Layer 10: Parameterized & slice monodromy solver
include("Monodromy.jl")
using .Monodromy
using .Monodromy: FiberPool # Used by wasm/src/workspace.jl
export find_start_pair, verify_solution_completeness, monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult, MonodromyDecomposition,
    block_permutation_classes, nclasses, nsolutions, norbits, orbit_representatives,
    certification, permutations, trace_error, verify_completeness, monodromy_decompose!,
    is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct,
    SymmetricGroup, independent_normal, weighted_normal

# Layer 11: Numerical algebraic geometry (witness sets, NID, projections, implicitization)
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

# Layer 12: Pictures of real varieties and related objects, as HTML files or (with
# the Makie extension) figures.
@static if !WASM_BUILD
    include("Visualization.jl")
    using .Visualization
    export visualize, save_html, visualize_real_count, visualize_amoeba, visualize_tropical,
        visualize_newton_polytopes, visualize_mixed_cells
end

# Pkgimage precompilation workload
!WASM_BUILD && include("precompile.jl")

end # module
