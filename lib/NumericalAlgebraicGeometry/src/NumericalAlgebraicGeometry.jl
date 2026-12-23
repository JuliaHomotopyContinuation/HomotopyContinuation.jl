module NumericalAlgebraicGeometry

import Arblib
using Arblib: Acb, AcbRefVector
import LinearAlgebra
import Random
using MultiFloats: Float64x2

import HomotopyContinuationCore.ModelKit: degree, degrees
import HomotopyContinuationCore:
    _finish_progress_mode!, _slice_system, _sliced_system, _update_panel_mode!,
    ambient_dim, certification, codim, dim, seed, solutions

import CertifiedPathTracking: group_order

import MonodromyHomotopy:
    _call_param_sampler, _slice_is_linear, _slice_key, _slice_loop_template,
    _slice_sample, _slice_trace_indices, _slice_trace_point

using HomotopyContinuationCore:
    HomotopyContinuationCore, ModelKit,
    @named_result, AbstractSolverHomotopy, AbstractStartSystemAlgorithm,
    CDisk, Certificate, CertificationResult, CertifyMode, CheckpointRejected,
    ComplexDF64, DetourMode, Endgame, EndgameMode, EndgameOptions, Expression,
    ExtrinsicSubspaceHomotopy, InterpretedSystem, IntrinsicSubspaceHomotopy,
    LinearSubspace, MemoryCheckpoints, ParameterHomotopy, PathRecord,
    PathResult, SingularCluster, SolveProfile, SolveResult, SolveTargets,
    SolverDDLA, SplitDDLU, SplitDDQR, Symbolic, System, TotalDegree, Tracker,
    TrackerOptions, Variable, VerifyMode, _AnyLinearSubspace,
    _CheckpointDestination, _ProgressPanel, _RowScaleSpec, _ambient_result,
    _as_solve_profile, _box_table, _build_slice_system,
    _build_solver_pool, _cball_to_acb!, _checkpoint_hash,
    _count_string, _data, _dd_scaled_residual, _default_workers,
    _estimate_expanded_terms, _evaluator, _extract_modelkit_system,
    _geometry_stage, _homogeneous_chart, _intrinsic_target_system,
    _is_degree_bound_alg,
    _is_unconfirmed_infinity, _label, _nullspace,
    _num, _numerical_rank, _parallel_trace_error, _plural,
    _point_string, _print_block, _print_fieldname, _print_header,
    _print_points, _print_warning, _println_warning, _progress,
    _progress_batch, _progress_option, _quantity, _quick_evaluator,
    _refine_dd_batch, _refresh_endgame_worker!,
    _reindex_certificate, _replace_noise_scales!,
    _resolve_solve_options, _resolve_start_alg, _row_scale_spec,
    _row_scales_at, _sample_scaled_subspace, _short_list, _size_string,
    _slice_equations, _slice_rows, _solve_core,
    _specialize_parameters, _subspace_to_params, _svd, _svdvals,
    _syzygy_row_basis, _throughput, _trace_parameters, _trace_translate,
    _with_progress, _worker_count, add!, certificates, certify, clusters,
    disjoint, distinctness_proven, each_path, endgame,
    evaluate_and_jacobian!,
    excess_solution_check, exponents_coefficients, expressions, factorize!,
    inside, intrinsic, is_certified, is_real,
    is_success, linear_subspace_homotopy, ncertified, ndistinct_certified,
    nparameters, nregular, nsolutions, nvariables, orbits,
    overlapping_pairs, paths_to_track, projection_coefficients,
    projection_interval, rand_subspace, retarget_homotopy!,
    retarget_subspaces!, set_verdict!,
    singular_clusters!, solve, start_coordinates, subs, target_extrinsic,
    target_system_and_params, track, track_endgame,
    uf_find, uf_union!, unique_variable, unwrap_homotopy, variables,
    with_fields, with_single_blas_thread, worker_homotopy,
    worker_system

using CertifiedPathTracking:
    CertifiedPathTracking,
    CertifiedMonodromyGroup, CertifiedPaths, CertifiedTrackerWorkspace,
    _StabLevel, _bezout_bound, _certify_disjoint_base_fiber, _in_group,
    _match_end_box_to_base, _perm_orbits, _prepare_certified_problem,
    _schreier_sims, certify_monodromy_group, certify_paths,
    checkpointed_certify_paths

using MonodromyHomotopy:
    MonodromyHomotopy, _LinearSlices, _SliceFamily, _family_decompose_impl!,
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
