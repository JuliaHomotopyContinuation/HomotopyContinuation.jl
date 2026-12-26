module HomotopyContinuation

using MultiFloats: Float64x2
import LinearAlgebra
import Random
using DynamicPolynomials: @polyvar
export @polyvar
using Reexport: @reexport

import ModelKit
using ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, quick_evaluator, with_exact_program

import HomotopyContinuationCore
@reexport using HomotopyContinuationCore
using HomotopyContinuationCore:
    LA, Printing, Progress, Checkpoints, Certification, Slices,
    Slice, SliceSolver,
    SplitLU, factorize!, DuplicateCache, TrackState, ExtPoint,
    retarget_homotopy!, set_segment!, set_scale!,
    StartSystemInput, default_workers, solve_ab_initio_entry, solve_options_dict
@static if WASM_BUILD
    using HomotopyContinuationCore: ENDGAME_ROUTES
end
import HomotopyContinuationCore:
    paths_to_track, solve, Solver, solver_startsolutions

# Layer 2: Polyhedral start-system subpackage (isolates MixedSubdivisions)
import PolyhedralHomotopy
@reexport using PolyhedralHomotopy
using PolyhedralHomotopy: ToricHomotopy, ToricStartPoint, polyhedral_start_system
include("interface.jl")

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
using .Monodromy: FiberPool # Used by wasm/src/workspace.jl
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

function __init__()
    CertifiedPathTracking.register_progress_modes!()
    Monodromy.register_progress_modes!()
    NumericalAlgebraicGeometry.register_progress_modes!()
    return nothing
end

# Layer 6: pkgimage precompilation workload
!WASM_BUILD && include("precompile.jl")

end # module
