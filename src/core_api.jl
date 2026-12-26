# Package-internal Core API (unexported).
#
# This file is the single, explicit contract between Core (`HomotopyContinuation`)
# and its submodules (`Slices`, `PolyhedralHomotopy`, `CertifiedPathTracking`,
# `Monodromy`, `NumericalAlgebraicGeometry`) plus `wasm/src/`. Submodules import ONLY non-underscore
# bindings from Core (enforced by `test/submodule_boundaries_test.jl`).

# 1. Homotopy, batch tracking & endgame hooks
const HomotopyBatch = _HomotopyBatch
const init_batch_work! = _init_batch_work!
const batch_work = _batch_work
const batch_lanes = _width
const batch_width = _batch_width
const batch_group = _batch_group
const chord_c_omc_dc = _chord_c_omc_dc
const has_reuse_homotopy_eval = _has_reuse_homotopy_eval
const probe_phases = _probe_phases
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
const overdet_consistent_step = _overdet_consistent_step
const refresh_tracker_log_ratios! = _refresh_tracker_log_ratios!
const refresh_endgame_worker! = _refresh_endgame_worker!
const replace_noise_scales! = _replace_noise_scales!
const with_path_point = _with_path_point
const large_subspace_shift = _large_subspace_shift
const intrinsic_target_system = _intrinsic_target_system
const make_projective_frame = _make_projective_frame
const build_extrinsic_target_system = _build_extrinsic_target_system
@static if WASM_BUILD
    const ENDGAME_ROUTES = _ENDGAME_ROUTES
end

# 2. Start-system, scaling & power helpers
const StartSystemBundle = _StartSystemBundle
const StartSystemInput = _StartSystemInput
const check_polynomial_and_dims = _check_polynomial_and_dims
const check_degree_zero = _check_degree_zero
const unwrap_modelkit_system = _unwrap_modelkit_system
const unwrap_interpreted_system = _unwrap_interpreted_system
const specialize_parameters = _specialize_parameters
const checked_bezout_product = _checked_bezout_product
const ldexp_exact = _ldexp_exact
const ldexp_complex = _ldexp_complex
const ldexp_vec = _ldexp_vec
const ldexp_vec! = _ldexp_vec!
const td_pow = _td_pow
const td_pow_jet = _td_pow_jet

# 3. PackedKDTree spatial-index protocol
const kd_insert_id! = _kd_insert_id!
const kd_collect_all! = _kd_collect_all!
const kd_gather_cert! = _kd_gather_cert!
const kd_gather_scaled! = _kd_gather_scaled!
const kd_find_first = _kd_find_first
const kd_store_coord = _kd_store_coord
const kd_store_rad = _kd_store_rad
const kd_enc_coord = _kd_enc_coord
const kd_vec_coord = _kd_vec_coord
const kd_is_finite_enc = _kd_is_finite_enc

# 4. Certification & row-relation hooks
const certificate_relation = _certificate_relation
const reindex_certificate = _reindex_certificate
const projected_certificates = _projected_certificates
const widen_krawczyk_matrix! = _widen_krawczyk_matrix!
const make_certify_caches = _make_certify_caches
const cball_to_acb! = _cball_to_acb!
const SparseRow = _SparseRow
const proves_row_rank = _proves_row_rank
const syzygy_row_basis = _syzygy_row_basis
const acb_mid_to_qd = _acb_mid_to_qd

# 5. Tearing protocol
const TornPlan = _TornPlan
const torn_plan = _torn_plan
const maybe_tear_system = _maybe_tear_system
const lift_point_dd = _lift_point_dd
const lift_certificates = _lift_certificates

# 6. Symmetry & projective chart-start helpers
const BlockPermAction = _BlockPermAction
const normalize_symmetry = _normalize_symmetry
const point_distance = _point_distance
const point_groups = _point_groups
const chart_starts = _chart_starts
const with_projective_groups = _with_projective_groups
const chart_scaling = _chart_scaling
const projective_input = _projective_input
const projective_patch_info = _projective_patch_info
const real_representative = _real_representative

# 7. Solve options, pools & dispatch hooks
const default_workers = _default_workers
const worker_count = _worker_count
const no_more_keywords = _no_more_keywords
const check_start = _check_start
const solve_options = _solve_options
const resolve_solve_options = _resolve_solve_options
const solve_core = _solve_core
const solve_seed = _solve_seed
const build_solver_pool = _build_solver_pool
const ambient_result = _ambient_result
const is_unconfirmed_infinity = _is_unconfirmed_infinity
const regular_tracking_options = _regular_tracking_options
const only_interrupt = _only_interrupt
const legacy_compile = _legacy_compile
const slice_system = _slice_system
