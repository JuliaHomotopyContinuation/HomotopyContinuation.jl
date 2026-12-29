module SolveFrontend

Base.Experimental.@optlevel 1

import LinearAlgebra
using ...ModelKit:
    ModelKit, CDisk, ComplexDF64, ComplexQD, WASM_BUILD, @cold,
    @native_nospecializeinfer, disk_dist_up, up
using ...LA: LA, factorize!
using ...Certification:
    CertifyCache, SolutionCertificate, arb_certify!, certify_cache,
    certify_endpoint!, is_certified, sigma_reldist
using ..HCCore:
    @endgame_route,
    BoundaryProofCache, CONFIRM_DISTANCE, CONFIRM_RADIUS_RATIO,
    ChartBundle, ChartSpec, Endgame, EndgameResult, ParameterHomotopy,
    TrackState, Tracker, TrackerResult,
    _box_excludes_zero, _box_interior_contains_zero, _can_extend,
    _chart_arena_gen, _chart_cert_cache!, _chart_target_params,
    _check_pre_refined, _dd_linear_singular_check!, _ensure_chart_cert_sys!,
    _has_certsys, _has_charts, _homotopy_eval_and_jac!,
    _is_straight_reanchor_candidate, _is_symbolic_endgame, _line_segment,
    _make_dd_eval_fn, _path_steps, _polynomial_target,
    _record_chart_arena_growth!, _safety_only,
    _track_straight_reanchor, _tracker_tangent_j, _with_path_point,
    affine_to_chart, chart_key, chart_to_affine, check_regular,
    compute_row_ref!, dd_buffer, drive_line, get_chart!,
    homotopy_chart_spec, is_rational_denom_collapse, is_success, is_weighted,
    probe_positive_dim_branch!, residual_ratio, seg!, segment_endpoints,
    set_segment!, supports_complex_detours, track_line, unwrap_homotopy,
    with_fields, with_options
import ..HCCore:
    _chart_boundary_is_positive_dim, _chart_boundary_is_singular,
    _confirm_impl, _confirm_segment!, _dd_polish_target!, _ext_points_match,
    _qd_confirm_tracker, _restart_finish!, _singular_residual_fallback,
    _try_chart_certify_huge_endpoint, _try_dd_polish_regular!,
    _try_qd_confirm_failed_pos, _try_rational_pole_result,
    certify_chart_endpoint!, chart_boundary_residual, confirm,
    try_chart_confirm!

include("endgame/chart_certify.jl")
include("endgame/chart_confirm.jl")

end # module SolveFrontend
