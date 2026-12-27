# Package-internal Core API (unexported).
#
# This file is the single, explicit contract between `HCCore` and upper submodules
# (`StartSystems`, `PolyhedralHomotopy`, `CertifiedPathTracking`,
# `Monodromy`, `NumericalAlgebraicGeometry`) plus `ext/`, `src/precompile.jl`, and `wasm/src/`.
# Submodules import ONLY non-underscore bindings from `HCCore` (enforced by
# `test/submodule_boundaries_test.jl`).

# 1. Homotopy, batch tracking, chart & endgame hooks
const HomotopyBatch = _HomotopyBatch
const init_batch_work! = _init_batch_work!
const batch_work = _batch_work
const batch_lanes = _width
const batch_width = _batch_width
const batch_group = _batch_group
const chord_c_omc_dc = _chord_c_omc_dc
const has_reuse_homotopy_eval = _has_reuse_homotopy_eval
const track_segment = _track_segment
const try_local_bypass = _try_local_bypass
const track_first_batches! = _track_first_batches!
const first_pass_chunks = _first_pass_chunks
const get_batch_workspaces = _get_batch_workspaces
const CheckedBatchSink = _CheckedBatchSink
const emit_done! = _emit_done!
const endpoint_copy! = _endpoint_copy!
const STRICT_RULES = _STRICT_RULES
const safety_only = _safety_only
const refresh_tracker_log_ratios! = _refresh_tracker_log_ratios!
const refresh_endgame_worker! = _refresh_endgame_worker!
const replace_noise_scales! = _replace_noise_scales!
const with_path_point = _with_path_point
const large_subspace_shift = _large_subspace_shift
const intrinsic_target_system = _intrinsic_target_system
const make_projective_frame = _make_projective_frame
const build_extrinsic_target_system = _build_extrinsic_target_system
const build_chart_system_with_degs = _build_chart_system_with_degs
const box_excludes_zero = _box_excludes_zero
@static if WASM_BUILD
    const ENDGAME_ROUTES = _ENDGAME_ROUTES
end

# 2. System-input, parameter & chart/slice primitives
const StartSystemInput = _StartSystemInput
const StartPaths = _StartPaths
const check_polynomial_and_dims = _check_polynomial_and_dims
const unwrap_modelkit_system = _unwrap_modelkit_system
const unwrap_interpreted_system = _unwrap_interpreted_system
const specialize_parameters = _specialize_parameters
const resolve_variable_groups = _resolve_variable_groups
const generic_base_parameters = _generic_base_parameters
const throw_underdetermined = _throw_underdetermined
const extract_modelkit_system = _extract_modelkit_system
const homogeneous_chart = _homogeneous_chart
const chart = _chart
const is_charted = _is_charted
const original_system = _original_system
const charted_system = _charted_system
const replace_equations = _replace_equations
const equation_rows = _equation_rows
const projective_system = _projective_system
const projective_slice_system = _projective_slice_system
const affine_slice_error = _affine_slice_error
const chart_options = _chart_options
const on_chart = _on_chart
const check_on_chart = _check_on_chart
const slice_rows = _slice_rows
const sliced_system = _sliced_system
const subspace_to_params = _subspace_to_params
const params_to_subspace = _params_to_subspace
const evaluator = _evaluator
const shared_evaluator = _shared_evaluator
const build_slice_system = _build_slice_system
const sample_scaled_subspace = _sample_scaled_subspace
const slice_equations = _slice_equations

# 3. Certification, DD polish, trace-test & result postprocessing hooks
const refine_dd_batch = _refine_dd_batch
const RowScaleSpec = _RowScaleSpec
const row_scale_spec = _row_scale_spec
const row_terms = _row_terms
const row_scales_at = _row_scales_at
const dd_scaled_residual = _dd_scaled_residual
const trace_parameters = _trace_parameters
const trace_defect = _trace_defect
const trace_translate = _trace_translate
const parallel_trace_error = _parallel_trace_error
const relative_trace_error = _relative_trace_error
const projected_certificates = _projected_certificates
const make_certify_caches = _make_certify_caches
const recertify_on_original = _recertify_on_original
const certify_records! = _certify_records!
const reconcile_cert_conflicts! = _reconcile_cert_conflicts!
const filter_excess_solutions! = _filter_excess_solutions!
const fill_residuals! = _fill_residuals!
const prune_dropped_records! = _prune_dropped_records!
const map_records_and_clusters = _map_records_and_clusters
const empty_solve_result = _empty_solve_result
const stopped_result = _stopped
const real_point = _real_point

# 4. Tearing protocol
const TornPlan = _TornPlan
const torn_plan = _torn_plan
const maybe_tear_system = _maybe_tear_system
const lift_point_dd = _lift_point_dd
const lift_certificates = _lift_certificates
const lift_torn_records_and_clusters = _lift_torn_records_and_clusters

# 5. Symmetry & projective chart-start helpers
const BlockPermAction = _BlockPermAction
const normalize_symmetry = _normalize_symmetry
const point_distance = _point_distance
const point_groups = _point_groups
const chart_starts = _chart_starts
const with_projective_groups = _with_projective_groups
const with_run_info = _with_run_info
const chart_scaling = _chart_scaling
const projective_input = _projective_input
const projective_input_with_fixed = _projective_input_with_fixed
const projective_patch_info = _projective_patch_info
const real_representative = _real_representative

# 6. Solve options, pools, streaming & dispatch hooks
const SOLVE_ENTRY_KWS = _SOLVE_ENTRY_KWS
const SOLVE_HOMOTOPY_GENERIC_KWS = _SOLVE_HOMOTOPY_GENERIC_KWS
const default_workers = _default_workers
const worker_count = _worker_count
const no_more_keywords = _no_more_keywords
const check_known_kwargs = _check_known_kwargs
const check_start = _check_start
const solve_options = _solve_options
const solve_options_dict = _solve_options_dict
const resolve_solve_options = _resolve_solve_options
const solve_core = _solve_core
const solve_seed = _solve_seed
const build_solver_pool = _build_solver_pool
const stream_requested = _stream_requested
const stream_solve = _stream_solve
const stream_pool = _stream_pool
const with_interrupt_recovery = _with_interrupt_recovery
const ambient_result = _ambient_result
const is_unconfirmed_infinity = _is_unconfirmed_infinity
const regular_tracking_options = _regular_tracking_options
const only_interrupt = _only_interrupt
const legacy_compile = _legacy_compile
const slice_system = _slice_system

# 7. PrecompileTools DD warmup helpers (keeps src/precompile.jl free of `_` cross-module calls)
function precompile_warm_dd!(H::AbstractHomotopy, x0::AbstractVector)
    T_w = Tracker(H)
    st_w = TrackState(x0, 1.0)
    set_segment!(T_w.seg, H, 1.0, 0.0)
    update_weights!(T_w, x0)
    D_w = dd_buffer(T_w)
    D_w.x̂ .= x0
    T_w.rung[] = DOUBLE_DOUBLE
    extended_newton_update!(T_w, D_w, D_w.x̂, 1.0, st_w)
    taylor_coefficients!(T_w, D_w.x̂, 1.0, st_w)
    _rule_a_violated(T_w)
    _refresh_tau_cold!(T_w, st_w, 1.0, 0.0, 1.0, 0.0, 1)
    _dd_escalate!(T_w, st_w.x, 1.0, st_w)
    _det_init!(st_w, D_w.LU, length(x0))
    nothing
end

function precompile_warm_homotopy_dd!(H::AbstractHomotopy, start_pt)
    T_w = Tracker(H)
    set_active_start!(T_w.homotopy, start_pt)
    st_w = TrackState(Vector{ComplexF64}(start_pt), 1.0)
    set_segment!(T_w.seg, T_w.homotopy, 1.0, 0.0)
    update_weights!(T_w, st_w.x)
    D_w = dd_buffer(T_w)
    D_w.x̂ .= st_w.x
    T_w.rung[] = DOUBLE_DOUBLE
    extended_newton_update!(T_w, D_w, D_w.x̂, 1.0, st_w)
    taylor_coefficients!(T_w, D_w.x̂, 1.0, st_w)
    nothing
end
