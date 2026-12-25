module HomotopyContinuation

using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
using DynamicPolynomials: @polyvar
export @polyvar
import MixedSubdivisions: MixedSubdivisions, mixed_volume
import Preferences
import Random

# Keep the browser settings in the build projects. Preferences records these
# choices in Julia's cache key. A direct include has no package UUID.
_build_option(key, default) = Base.PkgId(@__MODULE__).uuid === nothing ?
    default : Preferences.load_preference(@__MODULE__, key, default)

const WASM_PROFILE = _build_option("wasm_profile", "native")
WASM_PROFILE in ("native", "float64", "adaptive") ||
    throw(ArgumentError("wasm_profile must be native, float64 or adaptive"))
const WASM_BUILD = WASM_PROFILE != "native"
const EXTENDED_TRACKING = WASM_PROFILE != "float64"
const USE_LAPACK = !WASM_BUILD && _build_option("lapack", true)::Bool

include("la/svd.jl")
include("la/factorizations.jl")

# ModelKit and HomotopyContinuation define methods of the same `is_real` function.
function is_real end

include("printing.jl")
export LocalAlgebra, LocalBranches, ProjectedWitness,
    ProjectiveDecomposition, MultidegreeWitness, EDCriticalPoints, RealPointsPerComponent,
    DeflatedWitness, LVZDeflation, DecompositionUpdate, CertifiedPaths, ImageDimension,
    TraceTestResult, PseudoWitnessCollection, MultiprojectiveMembership, Implicitization,
    MonodromyDecomposition
include("ModelKit.jl")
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
using .ModelKit: ComplexDF64, ComplexQD,
    BALL_U, up, down, ddup, l1, rot_i,
    CDisk, DDDisk, NODISK, NODDDISK, abs_up, abs_down, dd_abs_up, dd_abs_down,
    _disk_dist_up, _disk_dist_down, disk_mag, dddisk_mag, TaylorModel3,
    mul_0_alpha, mul_01, mul_pm1, eval_tm_range, eval_tm_range_centered,
    eval_tm_at, arb_tm_interpreter

# Linear algebra
include("la/dense_lu.jl")
include("la/extended_lu.jl")
include("la/qr.jl")
include("la/extended_qr.jl")
include("la/schur_lu.jl")
include("la/block_lu.jl")
include("la/const_row_lu.jl")
include("la/tri_schur_lu.jl")
include("la/banded_lu.jl")
include("la/batch_lu.jl")
include("la/schur_tape.jl")
include("la/batch_block_lu.jl")
include("la/batch_const_row_lu.jl")
include("la/batch_tri_schur_lu.jl")
include("la/batch_banded_lu.jl")
include("la/batch_qr.jl")

# Homotopy protocol & path tracking
include("homotopies/abstract_homotopy.jl")
include("tracking/factorization.jl")
include("tracking/state_and_options.jl")
include("tracking/regular_step.jl")
include("tracking/lu_determinants.jl")
include("tracking/qr_determinants.jl")
include("tracking/determinant_guard.jl")
include("tracking/remainder_probe.jl")
include("homotopies/parameter_homotopy.jl")
include("homotopies/linear_subspaces.jl")
include("tracking/step_kernels.jl")
!WASM_BUILD && include("homotopies/anonymous_homotopy.jl")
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

# High-level solve pipeline
include("solve/interface.jl")
include("solve/result.jl")
include("solve/conflicts.jl")
include("solve/interrupts.jl")
include("solve/batch_sinks.jl")
include("solve/detours.jl")
include("solve/endgame_stage.jl")
include("solve/tearing.jl")
include("solve/pipeline.jl")

# Black-box ab-initio start systems (WP-SS1 .. WP-SS5)
include("start_systems/scaling.jl")
include("start_systems/total_degree.jl")
include("start_systems/mbezout.jl")
include("start_systems/multihomogeneous.jl")
include("start_systems/binomial_hnf.jl")
include("start_systems/toric_homotopy.jl")
include("start_systems/toric_stage1.jl")
include("start_systems/coefficient_homotopy.jl")
include("start_systems/polyhedral.jl")
include("start_systems/auto_solve.jl")

include("solve/solver.jl")
include("solve/iterator.jl")
include("certification/root_index.jl")
include("certification/incremental.jl")
include("certification/streaming.jl")
include("certification/cache_api.jl")

# Parameterized monodromy solver
include("checkpoints.jl")
include("solve/checkpoints.jl")
include("monodromy/options_and_result.jl")
include("monodromy/classes.jl")
include("monodromy/seed.jl")
include("homotopies/solver_homotopy.jl")
include("monodromy/fiber_pool.jl")
include("monodromy/failure_log.jl")
include("monodromy/graph_and_scheduler.jl")
include("monodromy/checkpoints.jl")
include("monodromy/slice_family.jl")
include("monodromy/trace_partition.jl")
include("monodromy/conjugate_partition.jl")
include("monodromy/linear_subspace.jl")
include("monodromy/driver_and_verify.jl")
include("solve/point_search.jl")
include("solve/convenience.jl")
include("solve/filters.jl")
include("solve/accessors.jl")
include("solve/solution_files.jl")

# Certified polydisk path tracking, monodromy groups & honest trace verification
include("certification/certified_tracker.jl")
include("certification/certified_monodromy.jl")

include("certification/checkpointed_paths.jl")

include("geometry/progress.jl")
include("solve/progress.jl")
include("certification/progress.jl")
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

include("solve/start_validation.jl")
include("solve/start_pairs.jl")
include("displays.jl")
include("tracking/endgame_tracker.jl")
include("solve/system_constructors.jl")

# Native pkgimage precompilation workload
!WASM_BUILD && include("precompile.jl")

end # module
