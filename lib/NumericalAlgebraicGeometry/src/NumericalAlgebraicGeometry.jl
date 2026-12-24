module NumericalAlgebraicGeometry

import Arblib
using Arblib: Acb, AcbRefVector
import LinearAlgebra
import Random
using MultiFloats: Float64x2

import ModelKit: degree, degrees
import HomotopyContinuationCore:
    _sliced_system, finish_progress_mode!, update_progress_panel!, ambient_dim,
    certification, codim, dim, seed, solutions

import CertifiedPathTracking: group_order

import MonodromyHomotopy:
    sample_parameters, slice_is_linear, slice_key, slice_loop_template,
    slice_sample, slice_system, slice_trace_indices, slice_trace_point

using ModelKit:
    ModelKit, CDisk, ComplexDF64, Expression, InterpretedSystem, Symbolic,
    System, Variable, _quick_evaluator, evaluate_and_jacobian!,
    exponents_coefficients, expressions, is_real, nparameters, nvariables,
    subs, unique_variable, variables, worker_system

using HomotopyContinuationCore:
    HomotopyContinuationCore,
    @named_result, AbstractSolverHomotopy, AbstractStartSystemAlgorithm,
    Certificate, CertificationResult, CertifyMode, CheckpointRejected,
    DetourMode, Endgame, EndgameMode, EndgameOptions,
    ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    LinearSubspace, MemoryCheckpoints, ParameterHomotopy, PathRecord,
    PathResult, SingularCluster, SolveProfile, SolveResult, SolveTargets,
    SolverDDLA, SplitDDLU, SplitDDQR, TotalDegree, Tracker,
    TrackerOptions, VerifyMode,
    _AnyLinearSubspace, _CheckpointDestination, _ProgressPanel, _RowScaleSpec,
    _ambient_result, _as_solve_profile, _box_table, _build_slice_system,
    _build_solver_pool, _cball_to_acb!, _checkpoint_hash,
    _count_string, _data, _dd_scaled_residual, _default_workers,
    _estimate_expanded_terms, _evaluator, _extract_modelkit_system,
    _geometry_stage, _homogeneous_chart, _intrinsic_target_system,
    _is_unconfirmed_infinity, _label, _nullspace,
    _num, _numerical_rank, _parallel_trace_error, _plural,
    _point_string, _print_block, _print_fieldname, _print_header,
    _print_points, _print_warning, _println_warning, _progress,
    _progress_batch, _progress_option, _quantity,
    _refine_dd_batch, _refresh_endgame_worker!, _reindex_certificate,
    _replace_noise_scales!, _resolve_solve_options, _row_scale_spec,
    _row_scales_at, _sample_scaled_subspace, _short_list, _size_string,
    _slice_equations, _slice_rows, _slice_system, _solve_core,
    _specialize_parameters, _subspace_to_params, _svd, _svdvals,
    _syzygy_row_basis, _throughput, _trace_parameters, _trace_translate,
    _with_progress, _worker_count, add!, certificates, certify, clusters,
    disjoint, distinctness_proven, each_path, endgame,
    excess_solution_check, factorize!,
    inside, intrinsic, is_certified,
    is_degree_bound_algorithm, is_success, linear_subspace_homotopy,
    ncertified, ndistinct_certified, nregular, nsolutions, orbits,
    overlapping_pairs, paths_to_track, projection_coefficients,
    projection_interval, rand_subspace, resolve_start_algorithm,
    retarget_homotopy!, retarget_subspaces!, set_verdict!,
    singular_clusters!, solve, start_coordinates, target_extrinsic,
    target_system_and_params, track, track_endgame,
    uf_find, uf_union!, unwrap_homotopy, with_fields,
    with_single_blas_thread, worker_homotopy

using CertifiedPathTracking:
    CertifiedPathTracking,
    CertifiedMonodromyGroup, CertifiedPaths, CertifiedTrackerWorkspace,
    StabilizerLevel, bezout_bound, certify_disjoint_base_fiber, in_group,
    match_end_box_to_base, perm_orbits, prepare_certified_problem,
    schreier_sims, certify_monodromy_group, certify_paths,
    checkpointed_certify_paths

using MonodromyHomotopy:
    MonodromyHomotopy, LinearSlices, AbstractSliceFamily, _family_decompose_impl!,
    _monodromy_decompose!, _monodromy_decompose_dispatch!,
    _partition_trace_error, _partition_traces, _partition_translate,
    _tilted_traces, monodromy_solve

include("progress.jl")
include("witness.jl")
include("verify.jl")
include("regeneration.jl")
include("decomposition.jl")
include("component_groups.jl")
include("operations.jl")
include("local.jl")
include("singular.jl")
include("diagnostics.jl")
include("audit.jl")
include("repair.jl")
include("verify_decomposition.jl")
include("pseudo_witness.jl")
include("pseudo_membership.jl")
include("pseudo_operations.jl")
include("multiproj_trace.jl")
include("newton_polytope.jl")
include("implicit_equations.jl")
include("displays.jl")

end # module NumericalAlgebraicGeometry
