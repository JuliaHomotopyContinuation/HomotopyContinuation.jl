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
using ..Slices: Slices

using ..CertifiedPathTracking: CertifiedPathTracking, CertifiedMonodromyGroup,
    CertifiedPaths, CertifiedTrackerWorkspace, boxes_disjoint,
    certify_monodromy_group, certify_path, certify_paths,
    checkpointed_certify_paths
import ..CertifiedPathTracking: group_order

using ..Monodromy: Monodromy, LinearSlices, PartitionTraces, SliceFamily,
    family_decompose_impl!, is_linear_component, monodromy_decompose!,
    monodromy_decompose_dispatch!, monodromy_decompose_impl!, monodromy_solve,
    partition_trace_error, partition_traces, partition_translate, permutations,
    tilted_traces, trace_error
import ..Monodromy: call_param_sampler, slice_is_linear, slice_key,
    slice_loop_template, slice_sample, slice_trace_indices, slice_trace_point

using ..HomotopyContinuation: HomotopyContinuation,
    BATCH_W, CertificationResult, CertifyCache, Endgame,
    EndgameOptions, ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    LinearSubspace, ParameterHomotopy, PathResult, Result,
    SingularCluster, Slice, SolutionCertificate, Tracker,
    TrackerOptions, TrackerResult,
    CheckedBatchSink, ambient_result, batch_group, build_solver_pool,
    cball_to_acb!, check_start, checked_bezout_product, default_workers,
    first_pass_chunks, get_batch_workspaces, intrinsic_target_system,
    is_unconfirmed_infinity, large_subspace_shift, legacy_compile,
    no_more_keywords, projected_certificates, refresh_endgame_worker!,
    reindex_certificate, replace_noise_scales!, resolve_solve_options,
    solve_core, solve_seed, specialize_parameters, syzygy_row_basis,
    track_first_batches!, track_segment, with_path_point, worker_count,
    affine, at_infinity, can_batch_track, cauchy_endgame, certificates,
    certify, certify_cache, certify_endpoint!, clusters, disjoint, distance,
    distinctness_proven, each_chunk, each_path, endgame, excess_solution_check, failed,
    fixed, geodesic, initial_rung, inside, intrinsic, is_at_infinity,
    is_certified, is_linear, is_nonsingular, is_success, linear_subspace_homotopy,
    multiplicities, multiplicity, newton, nonsingular, nsolutions, orbits,
    overlapping_pairs, paths_to_track, projection_coefficients,
    projection_interval, rand_subspace, residual, retarget_homotopy!,
    retarget_subspaces!, set_verdict!, singular, singular_clusters!, slice,
    solution, solve, solver, start_coordinates, steps, target_extrinsic,
    target_system_and_params, total_degree, trace, track_endgame, uf_find,
    uf_union!, unwrap_homotopy, with_fields, worker_homotopy
import ..HomotopyContinuation:
    add!, ambient_dim, certification, codim, dim, linear_subspace, ncertified,
    ndistinct_certified, results, seed, slice_system, solutions, system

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

end # module NumericalAlgebraicGeometry
