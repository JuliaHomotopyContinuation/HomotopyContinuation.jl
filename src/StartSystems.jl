module StartSystems

import Arblib
import LinearAlgebra
using MultiFloats: Float64x2, Float64x4
import Random

using ..ModelKit: ModelKit, sort!, ComplexDF64,
    TapeBuilder, NO_REF, append_program!, attach_programs!, blend_ref!, blend_variable,
    constant_ref!, emit!, finish_program, output_refs, parameter_ref, power_ref!, variable_ref,
    OP_MUL, OP_MULMULSUB, OP_MULSUB, OP_SUB, OP_SUBMUL
using ..LA: LA, with_single_blas_thread
using ..Printing: Printing
using ..Progress: Progress
using ..Checkpoints: Checkpoints
using ..Certification: CertificationResult, SolutionCertificate, SquaredSystem,
    certifiable, is_certified, square_up

using ..HCCore:
    AbstractAbInitioPlan, AbstractLinearBlendHomotopy, AbstractStartSystem,
    AbstractTapeBlendHomotopy, ChartSpec, CHART_VALUATION_MIN, DEFAULT_FIRST_PASS,
    DeflationOptions, DetourOptions, EndgameOptions, EndgameResult,
    InterruptTask, ParameterHomotopy, PathResult, Result, ResultIterator,
    SingularCluster, SolveOptions, Solver,
    StartPaths, StartSystemInput, TrackerOptions, TrackerResult,
    SOLVE_ENTRY_KWS,
    box_excludes_zero, build_chart_system_with_degs, build_solver_pool,
    certify_records!, check_known_kwargs, check_polynomial_and_dims,
    default_workers, empty_solve_result, fill_residuals!,
    filter_excess_solutions!, generic_base_parameters, is_nonsingular,
    is_weighted, lift_certificates, lift_torn_records_and_clusters,
    map_records_and_clusters, maybe_tear_system, no_more_keywords,
    projective_input_with_fixed, projective_patch_info,
    prune_dropped_records!, recertify_on_original,
    reconcile_cert_conflicts!, resolve_solve_options,
    resolve_variable_groups, sliced_system, solutions, solve_core, solve_options,
    solve_options_certify_sym, solve_options_deflation_arg, solve_options_detours_arg,
    solve_options_dict, solve_options_endgame_arg, solve_options_expected_arg,
    solve_options_for_nested_sweep, solve_options_profile_sym, solve_options_progress_opt,
    solve_options_projective_arg, solve_options_scaling_sym, solve_options_seed,
    solve_options_targets_sym, solve_options_tearing_sym, solve_options_tracker_arg,
    solve_options_verify_sym, solve_options_workers, solve_seed, specialize_parameters,
    stream_pool, stream_requested, stream_solve, throw_underdetermined,
    torn_plan, unwrap_interpreted_system, unwrap_modelkit_system,
    with_fields, with_interrupt_recovery, with_run_info, worker_kernel

import ..HCCore:
    ab_initio_starts, ab_initio_stream_pools, ab_initio_system,
    blend_eval_and_jac!, blend_taylor!, blend_taylor_buf,
    bootstrap_generic_fiber, build_ab_initio_solver,
    chart_homotopy, checkpoint_start_data, compute_scale!,
    filter_torus_boundary!, homotopy_chart_spec, homotopy_work_type,
    is_chart_homotopy, make_homotopy_work, result_iterator, solve,
    solve_ab_initio_plan, solve_many, solver_startsolutions, worker_homotopy

export AutoStartSystem, MultiHomogeneous, TotalDegree,
    bezout_number, multihomogeneous_bezout_number, paths_to_track,
    total_degree, total_degree_start_solutions

include("start_systems/protocol.jl")
include("start_systems/scaling.jl")
include("start_systems/total_degree.jl")
include("start_systems/mbezout.jl")
include("start_systems/multihomogeneous.jl")
include("start_systems/ab_initio.jl")

# Register built-in MixedSubdivisions-free start systems (zero method overwrites when
# PolyhedralHomotopy registers :polyhedral and upgrades :auto at Layer 9).
register_start_system!(:total_degree, TotalDegreeAlg())
register_start_system!(:multihomogeneous, MultiHomogeneousAlg())
register_start_system!(:auto, AutoStartAlg())

# Clean unexported module API for upper submodules (`PolyhedralHomotopy`, `NumericalAlgebraicGeometry`)
const checked_bezout_product = _checked_bezout_product
const check_degree_zero = _check_degree_zero
const ldexp_exact = _ldexp_exact
const ldexp_complex = _ldexp_complex
const ldexp_vec = _ldexp_vec
const ldexp_vec! = _ldexp_vec!
const td_pow = _td_pow
const td_pow_jet = _td_pow_jet
const unscale_records_and_clusters = _unscale_records_and_clusters
const auto_core_short_circuit = _auto_core_short_circuit
const build_single_stage_start = _build_single_stage_start

end # module StartSystems
