module NumericalAlgebraicGeometry

using MultiFloats: Float64x2
import Arblib
using Arblib: Acb, AcbRefVector
import LinearAlgebra
import Random

using ModelKit: ModelKit, AbstractHomotopy, Basic, CDisk, ComplexDF64,
    Expression, InterpretedSystem, Symbolic, System, Variable,
    quick_evaluator, with_exact_program, abs_down, certification_system,
    coefficients, degrees, denominator, disk_mag, expand,
    exponents_coefficients, expression, expressions, is_homogeneous, is_real,
    monomials, parameters, subs, unique_variable, variable_groups,
    worker_system, @var
import ModelKit: degree, nparameters, nvariables, variables

using HomotopyContinuationCore.LA: LA, SolverDDLA, SplitDDLU, SplitDDQR, factorize!, with_single_blas_thread
using HomotopyContinuationCore.Printing: Printing, @named_result
using HomotopyContinuationCore.Progress: Progress, TerminalProgress
using HomotopyContinuationCore.Checkpoints: Checkpoints, CheckpointRejected, MemoryCheckpoints
using HomotopyContinuationCore.Certification: Certification, CertificationResult, CertifyCache,
    SolutionCertificate, cball_to_acb!, certificates, certify, certify_cache,
    certify_endpoint!, disjoint, distinctness_proven, excess_solution_check,
    inside, is_certified, overlapping_pairs, projection_coefficients,
    projection_interval, reindex_certificate, syzygy_row_basis, uf_find,
    uf_union!
import HomotopyContinuationCore.Certification: ncertified, ndistinct_certified, solutions
using HomotopyContinuationCore.Slices: Slices

using CertifiedPathTracking: CertifiedPathTracking, CertifiedMonodromyGroup,
    CertifiedPaths, CertifiedTrackerWorkspace, boxes_disjoint,
    certify_monodromy_group, certify_path, certify_paths,
    checkpointed_certify_paths
import CertifiedPathTracking: group_order

using MonodromyHomotopy: MonodromyHomotopy,
     LinearSlices, PartitionTraces, SliceFamily,
    family_decompose_impl!, is_linear_component, monodromy_decompose!,
    monodromy_decompose_dispatch!, monodromy_decompose_impl!, monodromy_solve,
    partition_trace_error, partition_traces, partition_translate, permutations,
    tilted_traces, trace_error
import MonodromyHomotopy: call_param_sampler, slice_is_linear, slice_key,
    slice_loop_template, slice_sample, slice_trace_indices, slice_trace_point

using HomotopyContinuationCore: HomotopyContinuationCore,
    AbstractStartSystemAlgorithm, AutoStartSystem, MultiHomogeneous, TotalDegree,
    is_degree_bound_algorithm, resolve_start_algorithm,
    BATCH_W, Endgame,
    EndgameOptions, ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    LinearSubspace, ParameterHomotopy, PathResult, Result,
    SingularCluster, Slice, Tracker,
    TrackerOptions, TrackerResult,
    CheckedBatchSink, ambient_result, batch_group, build_solver_pool,
    check_start, checked_bezout_product, default_workers,
    first_pass_chunks, get_batch_workspaces, intrinsic_target_system,
    is_unconfirmed_infinity, large_subspace_shift, legacy_compile,
    no_more_keywords, projected_certificates, refresh_endgame_worker!,
    replace_noise_scales!, resolve_solve_options,
    solve_core, solve_seed, specialize_parameters,
    track_first_batches!, track_segment, with_path_point, worker_count,
    affine, at_infinity, can_batch_track, cauchy_endgame,
    clusters, distance,
    each_chunk, each_path, endgame, failed,
    fixed, geodesic, initial_rung, intrinsic, is_at_infinity,
    is_linear, is_nonsingular, is_success, linear_subspace_homotopy,
    multiplicities, multiplicity, newton, nonsingular, nsolutions, orbits,
    paths_to_track, rand_subspace, residual, retarget_homotopy!,
    retarget_subspaces!, set_verdict!, singular, singular_clusters!, slice,
    solution, solve, solver, solver_startsolutions, start_coordinates, steps, target_extrinsic,
    target_system_and_params, total_degree, trace, track_endgame,
    unwrap_homotopy, with_fields, worker_homotopy
import HomotopyContinuationCore:
    add!, ambient_dim, certification, codim, dim, linear_subspace,
    results, seed, slice_system, system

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
    _register_geometry_progress_modes!()
    _register_pseudo_witness_progress_modes!()
    return nothing
end

end # module NumericalAlgebraicGeometry
