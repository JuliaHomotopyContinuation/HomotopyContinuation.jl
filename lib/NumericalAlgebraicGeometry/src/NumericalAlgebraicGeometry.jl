module NumericalAlgebraicGeometry

Base.Experimental.@optlevel 1

using MultiFloats: Float64x2
import Arblib
using Arblib: Acb, AcbRefVector
import LinearAlgebra
import Random

import HomotopyContinuationCore
using HomotopyContinuationCore.ModelKit: ModelKit, AbstractHomotopy, CDisk, ComplexDF64,
    Expression, InterpretedSystem, Symbolic, System, Variable,
    quick_evaluator, with_exact_program, abs_down, certification_system,
    degrees, denominator, disk_mag,
    exponents_coefficients, expressions, is_homogeneous, is_real,
    subs, unique_variable,
    worker_system
import HomotopyContinuationCore.ModelKit: degree, nparameters, nvariables, variables

using HomotopyContinuationCore.LA: LA, SolverDDLA, SplitDDLU, SplitDDQR, factorize!, with_single_blas_thread
using HomotopyContinuationCore.Printing: Printing, @named_result
using HomotopyContinuationCore.Progress: Progress
using HomotopyContinuationCore.Checkpoints: Checkpoints, CheckpointRejected, MemoryCheckpoints
using HomotopyContinuationCore.Certification: Certification, CertificationResult, CertifyCache,
    SolutionCertificate, cball_to_acb!, certificates, certify, certify_cache,
    certify_endpoint!, disjoint, distinctness_proven, excess_solution_check,
    inside, is_certified, overlapping_pairs, projection_coefficients,
    projection_interval, reindex_certificate, syzygy_row_basis, uf_find,
    uf_union!
import HomotopyContinuationCore.Certification: ncertified, ndistinct_certified, row_scale_spec, solutions
using HomotopyContinuationCore.StartSystems: checked_bezout_product, paths_to_track

using CertifiedPathTracking: CertifiedPathTracking, CertifiedMonodromyGroup,
    CertifiedPaths, CertifiedTrackerWorkspace,
    certify_monodromy_group, certify_paths,
    checkpointed_certify_paths
import CertifiedPathTracking: group_order

import MonodromyHomotopy as Monodromy
using MonodromyHomotopy: LinearSlices, SliceFamily,
    family_decompose_impl!, is_linear_component,
    monodromy_decompose_dispatch!, monodromy_decompose_impl!, monodromy_solve,
    partition_trace_error, partition_traces, partition_translate,
    tilted_traces
import MonodromyHomotopy: call_param_sampler, slice_is_linear, slice_key,
    slice_loop_template, slice_sample, slice_trace_indices, slice_trace_point

using HomotopyContinuationCore.HCCore: HCCore,
    BATCH_W, Endgame,
    EndgameOptions, ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    LinearSubspace, ParameterHomotopy, PathResult, Result,
    SingularCluster, Tracker,
    TrackerOptions, TrackerResult,
    CheckedBatchSink, ambient_result, batch_group, build_solver_pool,
    check_start, default_workers,
    first_pass_chunks, get_batch_workspaces, intrinsic_target_system,
    is_unconfirmed_infinity, large_subspace_shift, legacy_compile,
    no_more_keywords, projected_certificates, refresh_endgame_worker!,
    replace_noise_scales!, resolve_solve_options,
    solve_core, solve_seed, specialize_parameters,
    track_first_batches!, track_segment, with_path_point, worker_count,
    can_batch_track,
    clusters,
    each_chunk, each_path, endgame,
    initial_rung, intrinsic, is_at_infinity,
    is_linear, is_nonsingular, is_success, linear_subspace_homotopy,
    nsolutions, orbits,
    rand_subspace, retarget_homotopy!,
    retarget_subspaces!, set_verdict!, singular_clusters!,
    solution, solve, start_coordinates, target_extrinsic,
    target_system_and_params, track_endgame,
    unwrap_homotopy, with_fields, worker_homotopy
import HomotopyContinuationCore.HCCore:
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

function __init__()
    Progress.register_mode!(:geometry, _GeometryProgress())
    Progress.register_mode!(:intersect, _IntersectProgress())
    Progress.register_mode!(:membership, _IntersectProgress())
    Progress.register_mode!(:pseudo_witness, _PseudoWitnessProgress())
    return nothing
end

end # module NumericalAlgebraicGeometry
