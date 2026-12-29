module PolyhedralHomotopy

Base.Experimental.@optlevel 1

import LinearAlgebra
import MixedSubdivisions: MixedSubdivisions, mixed_volume
using MultiFloats: Float64x2
import Random

import PolyhedralSubdivision: PolyhedralSubdivision,
    fine_lifting as _fine_lifting,
    refinement_lifting as _refinement_lifting,
    compute_fine_mixed_cells as _compute_fine_mixed_cells,
    run_fine_refinement as _run_fine_refinement,
    mixed_volume_fast_check as _mixed_volume_fast_check,
    unified_archimedean_subdivision as _unified_archimedean_subdivision,
    count_mixed_volume

using ..ModelKit: ModelKit, ComplexDF64, ComplexQD, @cold
using ..LA: LA, SolverLU, factorize!, schur_layout,
    solver_lu, batch_eval_system, with_single_blas_thread
using ..Printing: Printing
using ..Checkpoints: Checkpoints
using ..Certification: probe_phases, probe_phase, wnorm, NewtonEstimate,
    is_converged, uf_find, uf_union!, square_up

using ..HCCore: HCCore,
    AbstractHomotopy, AbstractStartSystem, ChordSegment, make_chord_segment,
    BatchWorkspace, HomotopyBatch,
    init_batch_work!, BATCH_MAX_DENSE_N,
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
    unwrap_homotopy, worker_count, solve

import ..HCCore: compute_scale!,
    worker_homotopy, can_reverse, supports_complex_detours, homotopy_is_linear_t,
    homotopy_param_dim, homotopy_lu, target_system_and_params, slice_system_and_params,
    chart_source_system, set_active_start!, set_active_path!, make_segment,
    make_extended_aux, can_batch_track, batch_eval_target,
    batch_scaling, init_batch_homotopy!, set_batch_chord!, has_reuse_homotopy_eval,
    has_chord_kernel, static_linear_t, static_reuse_eval, static_has_eval_res,
    segment_type_hint,
    supports_extended_precision, dispatch_solve_homotopy, dispatch_solve_homotopy_typed,
    checkpoint_start_data, homotopy_progress_label

using ..StartSystems: StartSystems,
    AbstractStartBundle, MultiHomogeneousAlg, TotalDegreeAlg,
    TorusScaling, auto_core_short_circuit, build_scaled_system,
    build_single_stage_start, check_degree_zero, checked_bezout_product,
    compute_torus_scaling, extract_polynomial_support, group_degree_matrix,
    identity_torus_scaling, ldexp_complex, ldexp_exact, ldexp_vec, ldexp_vec!,
    mbezout_dp, multihomogeneous_bezout_number, td_pow,
    unscale_records_and_clusters

import ..StartSystems:
    needs_unlimited_support, choose_start_strategy, count_strategy_paths,
    build_start, bundle_name, build_bundle_pools, solve_bundle, start_system_symbol

include("polyhedral/binomial_hnf.jl")
include("polyhedral/toric_homotopy.jl")
include("polyhedral/toric_stage1.jl")
include("polyhedral/kernels.jl")
include("polyhedral/polyhedral.jl")
include("polyhedral/solve.jl")

Base.show(io::IO, p::ToricStartPoint) =
    print(io, "Toric start in cell ", p.cell_id, " ", Printing.point_string(p.y))
Base.show(io::IO, ::MIME"text/plain", p::ToricStartPoint) = show(io, p)
Base.show(io::IO, H::ToricHomotopy) = print(
    io, "ToricHomotopy(",
    Printing.count_string(size(H, 2), "variable"), ", ",
    Printing.count_string(length(H.cell_of_path), "path"), ")"
)

function _register_polyhedral!()
    StartSystems.register_start_system!(:polyhedral, PolyhedralAlg())
    StartSystems.register_start_system!(:auto, AutoPolyhedralAlg())
    return nothing
end

_register_polyhedral!()

function __init__()
    _register_polyhedral!()
    return nothing
end

end # module PolyhedralHomotopy
