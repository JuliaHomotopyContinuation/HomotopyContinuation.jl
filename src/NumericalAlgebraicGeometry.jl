module NumericalAlgebraicGeometry

using MultiFloats: Float64x2
import Arblib
using Arblib: Acb, AcbRefVector
import LinearAlgebra
import Random

using ..ModelKit: ModelKit, AbstractHomotopy, Basic, CDisk, ComplexDF64,
    Expression, InterpretedSystem, Symbolic, System, Variable,
    quick_evaluator, with_exact_program, abs_down, certification_system,
    coefficients, degrees, denominator, disk_mag, expand,
    exponents_coefficients, expression, expressions, is_homogeneous, is_real,
    monomials, parameters, subs, unique_variable, variable_groups,
    worker_system, @var
import ..ModelKit: degree, nparameters, nvariables, variables

using ..LA: LA, SolverDDLA, SplitDDLU, SplitDDQR, factorize!, with_single_blas_thread
using ..Printing: Printing, @named_result
using ..Progress: Progress, TerminalProgress
using ..Checkpoints: Checkpoints, CheckpointRejected, MemoryCheckpoints
using ..Certification: CertificationResult, CertifyCache,
    SolutionCertificate, cball_to_acb!, certificates, certify, certify_cache,
    certify_endpoint!, disjoint, distinctness_proven, excess_solution_check,
    inside, is_certified, overlapping_pairs, projection_coefficients,
    projection_interval, reindex_certificate, syzygy_row_basis, uf_find,
    uf_union!
import ..Certification: ncertified, ndistinct_certified, solutions
using ..Slices: Slices
using ..StartSystems: checked_bezout_product, paths_to_track, total_degree

using ..CertifiedPathTracking: CertifiedPathTracking, CertifiedMonodromyGroup,
    CertifiedPaths, CertifiedTrackerWorkspace, boxes_disjoint,
    certify_monodromy_group, certify_path, certify_paths,
    checkpointed_certify_paths
import ..CertifiedPathTracking: group_order

using ..Monodromy: Monodromy, LinearSlices, SliceFamily,
    family_decompose_impl!, is_linear_component, monodromy_decompose!,
    monodromy_decompose_dispatch!, monodromy_decompose_impl!, monodromy_solve,
    partition_trace_error, partition_traces, partition_translate, permutations,
    tilted_traces, trace_error
import ..Monodromy: call_param_sampler, slice_is_linear, slice_key,
    slice_loop_template, slice_sample, slice_trace_indices, slice_trace_point

using ..HomotopyContinuation: HomotopyContinuation,
    BATCH_W, Endgame,
    EndgameOptions, ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    LinearSubspace, ParameterHomotopy, PathResult, Result,
    SingularCluster, Slice, Tracker,
    TrackerOptions, TrackerResult,
    CheckedBatchSink, ambient_result, batch_group, build_solver_pool,
    check_start, default_workers,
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
    rand_subspace, residual, retarget_homotopy!,
    retarget_subspaces!, set_verdict!, singular, singular_clusters!, slice,
    solution, solve, solver, start_coordinates, steps, target_extrinsic,
    target_system_and_params, trace, track_endgame,
    unwrap_homotopy, with_fields, worker_homotopy
import ..HomotopyContinuation:
    add!, ambient_dim, certification, codim, dim, linear_subspace,
    results, seed, slice_system, system

include("numerical_algebraic_geometry/progress.jl")
include("numerical_algebraic_geometry/witness.jl")
include("numerical_algebraic_geometry/verify.jl")
include("numerical_algebraic_geometry/regeneration.jl")
include("numerical_algebraic_geometry/decomposition.jl")
include("numerical_algebraic_geometry/component_groups.jl")
include("numerical_algebraic_geometry/operations.jl")
include("numerical_algebraic_geometry/local.jl")
include("numerical_algebraic_geometry/singular.jl")
include("numerical_algebraic_geometry/diagnostics.jl")
include("numerical_algebraic_geometry/audit.jl")
include("numerical_algebraic_geometry/repair.jl")
include("numerical_algebraic_geometry/verify_decomposition.jl")
include("numerical_algebraic_geometry/pseudo_witness.jl")
include("numerical_algebraic_geometry/pseudo_membership.jl")
include("numerical_algebraic_geometry/pseudo_operations.jl")
include("numerical_algebraic_geometry/multiproj_trace.jl")
include("numerical_algebraic_geometry/newton_polytope.jl")
include("numerical_algebraic_geometry/implicit_equations.jl")
include("numerical_algebraic_geometry/displays.jl")

end # module NumericalAlgebraicGeometry
