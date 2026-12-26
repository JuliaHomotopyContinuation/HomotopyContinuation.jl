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
    _quick_evaluator, _with_exact_program,
    ComplexDF64, ComplexQD,
    BALL_U, up, down, ddup, l1, rot_i,
    CDisk, DDDisk, NODISK, NODDDISK, abs_up, abs_down, dd_abs_up, dd_abs_down,
    _disk_dist_up, _disk_dist_down, disk_mag, dddisk_mag, TaylorModel3,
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
    batch_factorize!, batch_ldiv!, try_extract_lane!, with_single_blas_thread,
    _svd, _svd!, _svdvals, _svdvals!, _cond2, _nullspace,
    _numerical_rank, _SVDWorkspace, _get_svd_workspace, _damped_svd_solve,
    _dense_qr, _least_squares_factor, _least_squares_solve,
    _dense_lu, _dense_lu!, _dense_det, _dense_inv,
    _solve_adjoint_upper, _dense_cholesky!, _dense_solve,
    _blas_guard_enter!, _blas_guard_exit!,
    _InverseBlock, _inverse_block, _inverse_columns!, _invert_split_lu!,
    _condest_1norm_with_anorm!, _ext_get, _qr_apply_vec!, _batch_qr_apply_vec!,
    _factor_batch_split!, _factor_schur_tape!, _factor_block_schur_tape!,
    _factor_const_row_tape!, _factor_tri_schur_tape!, _factor_banded_tape!,
    _factorize_batch_qr_inplace!, _ldiv_split_in_place!

# Layer 1b: Core — Homotopy protocol, tracking, Krawczyk certification,
# endgames, checkpoints, progress engine, solve pipeline, and core start systems
include("printing.jl")
export LocalAlgebra, LocalBranches, ProjectedWitness,
    ProjectiveDecomposition, MultidegreeWitness, EDCriticalPoints, RealPointsPerComponent,
    DeflatedWitness, LVZDeflation, DecompositionUpdate, CertifiedPaths, ImageDimension,
    TraceTestResult, PseudoWitnessCollection, MultiprojectiveMembership, Implicitization,
    MonodromyDecomposition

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

# Point sets, Krawczyk certification & duplicate detection
include("certification/point_sets.jl")
include("certification/krawczyk.jl")
include("certification/row_relations.jl")
include("certification/square_up.jl")
include("certification/duplicates.jl")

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

# Checkpoints & core progress engine
include("checkpoints.jl")
include("progress.jl")

# High-level solve pipeline & core ab-initio start systems
include("solve/interface.jl")
include("solve/result.jl")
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
include("homotopies/slice_trace.jl")
include("start_systems/auto_solve.jl")

include("solve/checkpoints.jl")
include("solve/solver.jl")
include("solve/iterator.jl")
include("certification/root_index.jl")
include("certification/incremental.jl")
include("certification/streaming.jl")
include("certification/cache_api.jl")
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

# Layer 2: Polyhedral start-system submodule (isolates MixedSubdivisions)
include("PolyhedralHomotopy.jl")
using .PolyhedralHomotopy
using .PolyhedralHomotopy: ToricHomotopy, ToricStartPoint, polyhedral_start_system
export PolyhedralStartSolutionsIterator, mixed_volume, polyhedral, PolyhedralTracker

function _resolve_start_system(s::Symbol)::_StartSystemAlgorithm
    s === :total_degree && return _TotalDegreeAlg()
    s === :multihomogeneous && return _MultiHomogeneousAlg()
    s === :polyhedral && return PolyhedralHomotopy._PolyhedralAlg()
    s === :auto && return PolyhedralHomotopy._AutoPolyhedralAlg()
    throw(ArgumentError(
        "start_system must be :auto, :total_degree, :multihomogeneous, or :polyhedral, got :$s"))
end

# Layer 3: Certified polydisk path tracking, monodromy groups & honest trace verification
include("CertifiedPathTracking.jl")
import .CertifiedPathTracking: certify_monodromy_group, group_order
using .CertifiedPathTracking
using .CertifiedPathTracking: CertifiedTrackerWorkspace, _CertifiedPartitionTraces,
    _ExactSegment, _StabLevel, _bezout_bound, _certified_partition_traces,
    _certified_tilted_traces, _certified_trace_moves, _certified_trace_parameters,
    _certified_trace_verdict, _certify_disjoint_base_fiber, _certify_paths_compiled,
    _certify_point_box!, _in_group, _make_exact_segment, _match_end_box_to_base,
    _perm_orbits, _prepare_certified_problem, _schreier_sims, _to_exact_complex_rat,
    boxes_disjoint
export CertifiedBox, CertifiedTubeSegment, CertifiedPathResult,
    certify_path, certify_paths, CertifiedMonodromyLoop, certify_monodromy_loop,
    CertifiedMonodromyGroup, certify_monodromy_group, group_order, is_transitive,
    is_primitive, minimal_block_systems, StrandSeparation, separate_strands,
    CertifiedTraceResult, certify_parallel_trace, checkpointed_certify_paths

# Layer 4: Parameterized & slice monodromy solver
include("Monodromy.jl")
import .Monodromy: _call_param_sampler, _slice_is_linear, _slice_key,
    _slice_loop_template, _slice_sample, _slice_trace_indices, _slice_trace_point
using .Monodromy
using .Monodromy: _LinearSlices, _PartitionTraces, _SliceFamily,
    _family_decompose_impl!, _is_linear_component,
    _monodromy_decompose!, _monodromy_decompose_dispatch!,
    _partition_trace_error, _partition_traces, _partition_translate,
    _tilted_traces,
    # Used by wasm/src/
    FiberPool, _prepare_candidate, _commit_numerical_candidate!,
    _clear_pool!, _make_petal_with_sampler, _wnorm_diff
export find_start_pair, verify_solution_completeness, monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult,
    block_permutation_classes, nclasses, nsolutions, norbits, orbit_representatives,
    certification, permutations, trace_error, verify_completeness, monodromy_decompose!,
    is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct,
    SymmetricGroup, independent_normal, weighted_normal

# Layer 5: Numerical algebraic geometry (witness sets, NID, projections, implicitization)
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

# Layer 6: Text displays & pkgimage precompilation workload
include("displays.jl")
!WASM_BUILD && include("precompile.jl")

end # module
