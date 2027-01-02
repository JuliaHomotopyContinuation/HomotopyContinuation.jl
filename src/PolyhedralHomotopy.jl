module PolyhedralHomotopy

import LinearAlgebra
import MixedSubdivisions: MixedSubdivisions, mixed_volume
using MultiFloats: Float64x2
import Random

using ..ModelKit: ModelKit, ComplexDF64, ComplexQD
using ..LA: SolverLU, factorize!, schur_layout,
    solver_lu, batch_eval_system, with_single_blas_thread
using ..Printing: Printing
using ..Checkpoints: Checkpoints
using ..Certification: probe_phases, probe_phase, wnorm, NewtonEstimate,
    is_converged, uf_find, uf_union!, square_up

using ..HCCore:
    AbstractHomotopy, AbstractStartSystem, ChordSegment, make_chord_segment, chord_c_omc_dc,
    set_remaining!, Extended, DDResidualBuf, BatchWorkspace, HomotopyBatch,
    init_batch_work!, batch_work, batch_lanes, BATCH_MAX_DENSE_N,
    HomotopySliceSystem, worker_system,
    Tracker, TrackerOptions, track_segment, try_local_bypass,
    DeflationOptions, DetourOptions, EndgameOptions, PathResult, Result,
    SingularCluster, SolveOptions, Solver, is_nonsingular, is_success,
    StartSystemInput, check_polynomial_and_dims, unwrap_modelkit_system,
    specialize_parameters, CoefficientHomotopy,
    SOLVE_HOMOTOPY_GENERIC_KWS, build_solver_pool, check_known_kwargs,
    default_workers, each_path, empty_solve_result, first_pass,
    recertify_on_original, resolve_solve_options, solve_core,
    solve_options_certify_sym, solve_options_deflation_arg, solve_options_detours_arg,
    solve_options_endgame_arg, solve_options_profile_sym, solve_options_targets_sym,
    solve_options_tracker_arg, solve_options_verify_sym, solve_options_workers,
    solver_homotopy, solver_startsolutions, stopped_result,
    unwrap_homotopy, worker_count

import ..HCCore: compute_scale!,
    worker_homotopy, can_reverse, supports_complex_detours, homotopy_is_linear_t,
    homotopy_param_dim, homotopy_lu, target_system_and_params, slice_system_and_params,
    chart_source_system, set_active_start!, set_active_path!, make_segment,
    make_extended_aux, homotopy_eval_and_jac!, homotopy_eval!,
    homotopy_prepare_taylor!, homotopy_taylor!, can_batch_track, batch_eval_target,
    batch_scaling, init_batch_homotopy!, set_batch_chord!, pack_batch_homotopy!,
    batch_eval_and_jac!, batch_taylor!, has_reuse_homotopy_eval,
    supports_extended_precision, dispatch_solve_homotopy, dispatch_solve_homotopy_typed,
    checkpoint_start_data, homotopy_progress_label

using ..StartSystems: StartSystems,
    AbstractStartBundle, MultiHomogeneousAlg, TotalDegreeAlg,
    TorusScaling, auto_core_short_circuit, build_scaled_system,
    build_single_stage_start, check_degree_zero, checked_bezout_product,
    compute_torus_scaling, extract_polynomial_support, group_degree_matrix,
    identity_torus_scaling, ldexp_complex, ldexp_exact, ldexp_vec, ldexp_vec!,
    mbezout_dp, multihomogeneous_bezout_number, td_pow, td_pow_jet,
    unscale_records_and_clusters

import ..StartSystems:
    needs_unlimited_support, choose_start_strategy, count_strategy_paths,
    build_start, bundle_name, build_bundle_pools, solve_bundle, start_system_symbol

# The mixed cells of a fine mixed subdivision, for the Visualization submodule
subdivision_cells(support, rng) =
    MixedSubdivisions.fine_mixed_cells(support; rng, show_progress = false)

include("polyhedral/binomial_hnf.jl")
include("polyhedral/toric_homotopy.jl")
include("polyhedral/toric_stage1.jl")
include("polyhedral/polyhedral.jl")
include("polyhedral/solve.jl")

function count_mixed_volume(supports; workers::Int = 1)
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    return Int(MixedSubdivisions.mixed_volume(supports; show_progress = false, threads = use_threads))
end

Base.show(io::IO, p::ToricStartPoint) =
    print(io, "Toric start in cell ", p.cell_id, " ", Printing.point_string(p.y))
Base.show(io::IO, ::MIME"text/plain", p::ToricStartPoint) = show(io, p)
Base.show(io::IO, H::ToricHomotopy) = print(
    io, "ToricHomotopy(",
    Printing.count_string(size(H, 2), "variable"), ", ",
    Printing.count_string(length(H.cell_of_path), "path"), ")"
)

# Plug polyhedral start system into StartSystems's open registry (zero method overwrites).
StartSystems.register_start_system!(:polyhedral, PolyhedralAlg())
StartSystems.register_start_system!(:auto, AutoPolyhedralAlg())

end # module PolyhedralHomotopy
