module PolyhedralHomotopy

import LinearAlgebra
import MixedSubdivisions: MixedSubdivisions, mixed_volume
using MultiFloats: Float64x2
import Random

using ModelKit: ModelKit, ComplexDF64, ComplexQD, worker_system
using HomotopyContinuationCore.LA: LA, SolverLU, factorize!, with_single_blas_thread, schur_layout,
    solver_lu, batch_eval_system
using HomotopyContinuationCore.Printing: Printing
using HomotopyContinuationCore.Checkpoints: Checkpoints
using HomotopyContinuationCore.Certification: probe_phases, probe_phase, wnorm, NewtonEstimate,
    is_converged, uf_find, uf_union!, square_up

using HomotopyContinuationCore:
    AbstractHomotopy, ChordSegment, make_chord_segment, chord_c_omc_dc,
    set_remaining!, Extended, DDResidualBuf, BatchWorkspace, HomotopyBatch,
    init_batch_work!, batch_work, batch_lanes, BATCH_MAX_DENSE_N,
    HomotopySliceSystem, solver_homotopy, unwrap_homotopy,
    Tracker, TrackerOptions, track_segment, try_local_bypass,
    DetourMode, DetourOptions, EndgameMode, PathResult, is_nonsingular, is_success,
    SolveOptions, SolveProfile, SolveTargets, VerifyMode, CertifyMode,
    StartSystemBundle, StartSystemInput, TorusScaling, identity_torus_scaling,
    compute_torus_scaling, build_scaled_system, extract_polynomial_support,
    check_polynomial_and_dims, check_degree_zero, unwrap_modelkit_system,
    specialize_parameters,
    ldexp_exact, ldexp_complex, ldexp_vec, ldexp_vec!,
    CoefficientHomotopy, td_pow, td_pow_jet,
    default_workers, worker_count,
    AbstractStartSystemAlgorithm, TotalDegree, MultiHomogeneous,
    EndgameOptions, DeflationOptions, Result, SingularCluster, Solver,
    solver_startsolutions,
    auto_core_short_circuit, group_degree_matrix, multihomogeneous_bezout_number,
    mbezout_dp, checked_bezout_product, build_single_stage_start,
    solve_core, empty_solve_result, stopped, recertify_on_original,
    build_solver_pool, resolve_solve_options, resolve_expected, to_symbol,
    unscale_records_and_clusters, each_path, first_pass,
    HomotopyContinuationCore

import HomotopyContinuationCore: compute_scale!,
    worker_homotopy, can_reverse, supports_complex_detours, homotopy_is_linear_t,
    homotopy_param_dim, homotopy_lu, target_system_and_params, slice_system_and_params,
    chart_source_system, set_active_start!, set_active_path!, make_segment,
    make_extended_aux, homotopy_eval_and_jac!, homotopy_eval!,
    homotopy_prepare_taylor!, homotopy_taylor!, can_batch_track, batch_eval_target,
    batch_scaling, init_batch_homotopy!, set_batch_chord!, pack_batch_homotopy!,
    batch_eval_and_jac!, batch_taylor!, has_reuse_homotopy_eval,
    supports_extended_precision,
    needs_unlimited_support, choose_start_strategy, count_strategy_paths,
    build_start_for_chosen, build_bundle_solver_pools, solve_bundle,
    bundle_start_system_name, dispatch_solve_homotopy, default_solve_options, start_data

include("start_systems/binomial_hnf.jl")
include("start_systems/toric_homotopy.jl")
include("start_systems/toric_stage1.jl")
include("start_systems/polyhedral.jl")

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

# Clean unexported module API (no `_` prefixes across module boundaries)
const PolyhedralBundle = _PolyhedralBundle
const STAGE2_EXTREME_GAUGE_BITS = _STAGE2_EXTREME_GAUGE_BITS
const prepare_polyhedral_supports = _prepare_polyhedral_supports
const build_polyhedral_components = _build_polyhedral_components
const build_gauged_stage2_homotopy = _build_gauged_stage2_homotopy
const ToricCellDupCache = _ToricCellDupCache
const toric_gauged_duplicates! = _toric_gauged_duplicates!
const retrack_toric_path! = _retrack_toric_path!
const polish_and_unscale_toric_records! = _polish_and_unscale_toric_records!

include("start_systems/polyhedral_solve.jl")

export Polyhedral, AutoPolyhedral, PolyhedralStartSolutionsIterator,
    mixed_volume, polyhedral, PolyhedralTracker

public polyhedral_start_system

end # module PolyhedralHomotopy
