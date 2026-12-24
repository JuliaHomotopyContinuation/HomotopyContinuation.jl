module HomotopyContinuationCore

using Reexport: @reexport
using EnumX: @enumx
using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random

@reexport using ModelKit
import ModelKit: is_real, worker_system, certification_system
using ModelKit: ModelKit, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, _quick_evaluator,
    BALL_U, up, l1,
    CDisk, DDDisk, abs_up, abs_down, dd_abs_down,
    _disk_dist_up, _disk_dist_down, disk_mag, dddisk_mag,
    Expression, InterpretedSystem, Symbolic, System, Variable,
    degrees, exponents_coefficients, expressions, nparameters, nvariables,
    parameters, variable_groups, variables

# Printing & linear algebra
include("printing.jl")
include("la/svd.jl")
include("la/factorizations.jl")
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
include("tracking/precision_ladder.jl")
include("tracking/driver.jl")
include("tracking/restart.jl")
include("tracking/interactive.jl")
include("tracking/batch_workspace.jl")
include("homotopies/batch_parameters.jl")
include("tracking/batch_tracker.jl")
include("homotopies/subspace_homotopies.jl")

# Point sets, Krawczyk certification & duplicate detection (core subset)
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

# Checkpoints & generic progress engine
include("checkpoints.jl")
include("progress.jl")

# High-level solve pipeline & Core start systems
include("solve/interface.jl")
include("solve/result.jl")
include("options.jl")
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
include("start_systems/auto_solve.jl")

include("solve/solver.jl")
include("solve/iterator.jl")
include("certification/root_index.jl")
include("certification/incremental.jl")
include("certification/streaming.jl")
include("certification/cache_api.jl")
include("solve/checkpoints.jl")
include("homotopies/solver_homotopy.jl")
include("homotopies/slice_trace.jl")
include("solve/convenience.jl")
include("solve/filters.jl")
include("solve/solution_files.jl")
include("solve/point_search.jl")
include("solve/start_pairs.jl")
include("solve/progress.jl")
include("solve/displays.jl")

end # module HomotopyContinuationCore
