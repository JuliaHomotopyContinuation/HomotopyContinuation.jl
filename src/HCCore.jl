module HCCore

Base.Experimental.@optlevel 1

using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: AcbRefVector
import LinearAlgebra
import Random

import ..ModelKit: is_real, worker_system, certification_system
using ..ModelKit: ModelKit, AbstractHomotopy, Expression, Homotopy,
    InterpretedHomotopy, InterpretedSystem, Symbolic, System, Variable,
    expressions, is_homogeneous, nparameters, nvariables, parameters,
    subs, variable_groups, variables,
    WASM_BUILD, USE_LAPACK, @cold, @native_nospecializeinfer,
    quick_evaluator, with_exact_program,
    ComplexDF64, ComplexQD, up, CDisk, abs_up, abs_down, disk_dist_up

import ..LA: symbolic_system, batch_eval_system, batch_scaling,
    solver_lu, factorize!, ldiv_adjoint!, extract_lane!
using ..LA: LA,
    SplitLU, SchurLU, BlockSchurLU, ConstRowSchurLU, TriSchurLU, TriSchurSpec,
    BandedLU, SplitQR, SolverLU,
    LU_SPLIT, LU_SCHUR, LU_BLOCK_SCHUR, LU_BANDED, LU_CONST_ROW, LU_QR, LU_TRI_SCHUR,
    ExtLU, ExtendedLU, SplitDDLU, ExtQR, ExtendedQR, SplitDDQR, SolverDDLA, SolverExtLA,
    BatchSplitLU, BatchSchurLU, BatchBlockSchurLU, BatchConstRowSchurLU,
    BatchTriSchurLU, BatchBandedLU, BatchQR, BatchSolverLU,
    BLU_SPLIT, BLU_SCHUR, BLU_QR, BLU_BLOCK_SCHUR, BLU_CONST_ROW,
    BLU_TRI_SCHUR, BLU_BANDED, BLU_SLOT,
    SchurTapePlan, SchurTape, BlockSchurTapePlan, TriSchurTapePlan, BandedTapePlan,
    schur_layout, block_schur_layout, const_row_layout,
    tri_schur_layout, banded_layout,
    make_lu, condest_1norm!,
    batch_factorize!, batch_ldiv!, try_extract_lane!, with_single_blas_thread

using ..Printing: Printing
using ..Progress: Progress
using ..Checkpoints: Checkpoints, checkpoint!, checkpoint_value

import ..Certification:
    SquaredSystem, certifiable, certify, excess_solution_check, is_excess_solution,
    is_positive, certificates, ncertified, ndistinct_certified,
    nreal_certified, ndistinct_real_certified, ncomplex_certified,
    ndistinct_complex_certified, distinctness_proven, duplicate_groups,
    nfailed, nnotcertified,
    show_straight_line_program, solutions
using ..Certification: Certification,
    CertificationResult, CertificationSummary,
    DistinctCertifiedSolutions, SolutionCertificate,
    CERTIFY_MAX_PRECISION, CertifyCache, DuplicateCache, NewtonEstimate,
    PackedKDTree, WEYL_A, WEYL_B,
    certify_cache, certify_endpoint!, dd_residual!, disjoint, distinct_classes,
    endpoint_weights, find_duplicates, inside,
    is_real_cert_system, is_real_system, jacobian_lu!, newton_estimate!, outer_ball,
    sigma_reldiff, sigma_reldist, duplicates!, is_certified

# Homotopy protocol & path tracking
include("core/homotopies/abstract_homotopy.jl")
include("core/tracking/factorization.jl")
include("core/tracking/state_and_options.jl")
include("core/homotopies/parameter_homotopy.jl")
include("core/homotopies/vtable.jl")
include("core/homotopies/opaque_system.jl")
include("core/tracking/tracker.jl")
include("core/tracking/regular_step.jl")
include("core/tracking/lu_determinants.jl")
include("core/tracking/qr_determinants.jl")
include("core/tracking/determinant_guard.jl")
include("core/tracking/remainder_probe.jl")
include("core/homotopies/linear_subspaces.jl")
include("core/tracking/step_kernels.jl")
include("core/tracking/precision_ladder.jl")
include("core/tracking/driver.jl")
include("core/tracking/restart.jl")
include("core/tracking/interactive.jl")
include("core/tracking/batch_workspace.jl")
include("core/homotopies/batch_parameters.jl")
include("core/tracking/batch_tracker.jl")
include("core/homotopies/subspace_homotopies.jl")

# Endgames, multi-projective charts & LVZ deflation
include("core/endgame/charts.jl")
function chart_boundary_residual end
function _chart_boundary_is_positive_dim end
function _chart_boundary_is_singular end
function _dd_polish_target! end
function _ext_points_match end
function _qd_confirm_tracker end
function _restart_finish! end
function _try_dd_polish_regular! end
function _try_qd_confirm_failed_pos end
function certify_chart_endpoint! end
function try_chart_confirm! end
function _try_chart_certify_huge_endpoint end
function _try_rational_pole_result end
function _singular_residual_fallback end
function _confirm_segment! end
const CHART_BLOWUP_THRESH = 1.0e3
const FINISH_BLOWUP_THRESH = 1.0e10
const FINISH_DD_LIMIT = 25

function confirm end
function _confirm_impl end
include("core/endgame/system_geometry.jl")
include("core/endgame/deflation_stages.jl")
include("core/endgame/deflation.jl")
include("core/endgame/regularity.jl")
include("core/endgame/batch_regularity.jl")
include("core/endgame/rational_poles.jl")
include("core/endgame/tangent_probe.jl")
include("core/endgame/power_series.jl")
include("core/endgame/cauchy.jl")

# High-level solve pipeline & Core homotopy primitives
include("core/solve/interface.jl")
include("core/solve/result.jl")
include("core/solve/conflicts.jl")
include("core/solve/interrupts.jl")
include("core/solve/batch_sinks.jl")
include("core/solve/detours.jl")
include("core/solve_frontend.jl")
include("core/solve/endgame_stage.jl")
include("core/solve/tearing.jl")
include("core/solve/pipeline.jl")

include("core/solve/system_inputs.jl")
include("core/solve/charts_and_slices.jl")
include("core/homotopies/linear_blend.jl")
include("core/homotopies/coefficient_homotopy.jl")
include("core/homotopies/interpreted_homotopy.jl")

include("core/solve/checkpoints.jl")
include("core/solve/solver.jl")
include("core/solve/iterator.jl")
include("core/solve/certify.jl")
include("core/solve/point_search.jl")
include("core/solve/convenience.jl")
include("core/solve/filters.jl")
include("core/solve/accessors.jl")
include("core/solve/solution_files.jl")
include("core/solve/start_validation.jl")
include("core/solve/start_pairs.jl")
include("core/solve/typed_api.jl")
include("core/tracking/endgame_tracker.jl")
include("core/solve/system_constructors.jl")
include("core/homotopies/composed.jl")
include("core/solve/progress.jl")
include("core/displays.jl")
include("core/api.jl")

export orbits
function orbits end

end # module HCCore
