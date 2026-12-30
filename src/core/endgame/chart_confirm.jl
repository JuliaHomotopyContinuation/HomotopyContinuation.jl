# Scaled coordinate blowup threshold where affine `confirm` switches to a valuation-guided
# multi-projective chart (`src/charts.jl`) on polynomial systems.
const CHART_BLOWUP_THRESH = 1.0e3
const FINISH_BLOWUP_THRESH = 1.0e10
# Cap DD steps taken during the speculative `finish_budget` prefix of F64-boundary paths:
# regular paths finish in F64 or ≤ 25 DD steps, while singular/infinity paths pause cleanly
# into PS/Cauchy/chart-confirm without burning 100+ DD steps crawling toward t = 1.
const FINISH_DD_LIMIT = 25
const CHART_EARLY_PAUSE_DD = 35
const CHART_SING_PROBE_DD = 50
const CONFIRM_EARLY_PAUSE_DD = 60

function _chart_to_affine_valuations(
        z::Vector{ComplexF64}, T::Tracker,
        r::Float64, spec::ChartSpec
    )
    n = length(z)
    vz = Float64[abs(z[j]) > 0 ? real(-r * _tracker_tangent_j(T, j) / z[j]) : 0.0 for j in 1:n]
    vx = Vector{Float64}(undef, n)
    @inbounds for j in 1:n
        g = spec.group_of[j]
        if g == 0
            vx[j] = vz[j]
        elseif j == spec.pivots[g]
            vx[j] = -spec.weights[j] * vz[j]
        else
            vx[j] = vz[j] - spec.weights[j] * vz[spec.pivots[g]]
        end
    end
    return vx
end

# Attempt chart-based confirmation from a paused diverging `TrackState` (`st_bl`).
# Returns an `EndgameResult` when the chart decides the endpoint (`:certified_infinity`,
# `:regular` via `:finite_certified`, or `:chart_infinity`), or `nothing` if inconclusive.
# If a weighted-projective chart is selected and fails to certify, automatically falls back
# to the unweighted projective chart so weighted charts can never regress existing verdicts.
# Scale-invariant check whether the chart Jacobian at the infinity boundary projection
# `zb` (pivots `P₀` set to 0) is numerically rank-deficient (`sv_min / sv_max ≤ 1e-12`).
# Used to avoid futile 126-step DD chart crawls and 512-bit Arb Krawczyk attempts on
# singular / positive-dimensional components at infinity while never triggering on simple
# finite zeros near the hyperplane at infinity (e.g. #414).
function _chart_boundary_is_singular(
        bundle::ChartBundle, z::AbstractVector{ComplexF64},
        P₀::Vector{Int}, q::Union{Nothing, Vector{ComplexF64}}
    )
    m, n = size(bundle.F)
    zb = Vector{ComplexF64}(z)
    @inbounds for p in P₀
        zb[p] = zero(ComplexF64)
    end
    u = bundle.tracker.u
    J = copy(bundle.tracker.U)
    ModelKit.evaluate_and_jacobian!(u, J, bundle.F, zb, q)
    all(isfinite, J) || return false
    # Two-sided (column then row) equilibration so huge coefficient/coordinate scale spreads
    # (e.g. 1e-32..1e7 in #414) never mimic algebraic rank deficiency.
    @inbounds for j in 1:n
        cmax = 0.0
        for i in 1:m
            a = abs(J[i, j])
            a > cmax && (cmax = a)
        end
        (cmax == 0.0 || !isfinite(cmax)) && return true
        invc = inv(cmax)
        isfinite(invc) || return true
        for i in 1:m
            J[i, j] *= invc
        end
    end
    @inbounds for i in 1:m
        rmax = 0.0
        for j in 1:n
            a = abs(J[i, j])
            a > rmax && (rmax = a)
        end
        !isfinite(rmax) && return true
        if rmax == 0.0
            m == n && return true
            continue
        end
        invr = inv(rmax)
        isfinite(invr) || return true
        for j in 1:n
            J[i, j] *= invr
        end
    end
    all(isfinite, J) || return true
    sv = LA.svdvals!(J)
    isempty(sv) && return false
    return sv[1] == 0.0 || sv[end] ≤ 1.0e-12 * sv[1]
end

@native_nospecializeinfer @noinline function try_chart_confirm!(
        E::Endgame, st_bl::TrackState, c_start::Real,
        R::EndgameResult, s₀::Int
    )
    _has_charts(E) || return nothing
    d = E.coord_scale
    y_bl = st_bl.x
    x_bl = d === nothing ? y_bl : d .* y_bl
    σ_x = d === nothing ? E.σ : d .* E.σ
    v = Float64[
        abs(y_bl[j]) > 0 ? real(-st_bl.r * _tracker_tangent_j(E.confirm, j) / y_bl[j]) : 0.0
            for j in eachindex(y_bl)
    ]
    c_sw = Float64(c_start) * st_bl.r
    c_sw > 0.0 || return nothing
    spec = homotopy_chart_spec(E.homotopy, x_bl, σ_x; v, min_scaled = 100.0, allow_weighted = true)
    spec === nothing && return nothing
    used_weighted = Ref(is_weighted(spec))
    res = _run_chart_confirm!(
        E, spec, x_bl, σ_x, c_sw, d, R, s₀;
        allow_weighted = true, used_weighted, v_entry = v
    )
    if used_weighted[] && res === nothing
        spec_unw = homotopy_chart_spec(E.homotopy, x_bl, σ_x; v, min_scaled = 100.0, allow_weighted = false)
        if spec_unw !== nothing
            res_unw = _run_chart_confirm!(
                E, spec_unw, x_bl, σ_x, c_sw, d, R, s₀;
                allow_weighted = false, used_weighted = Ref(false), v_entry = v
            )
            res_unw === nothing || return res_unw
        end
    end
    res
end

@inline _nonpivs_bounded(z::AbstractVector, P::Vector{Int}, thresh::Float64) =
    all(j -> (j in P) || abs(z[j]) < thresh, eachindex(z))

# Try re-pivoting to a different chart from `x_mid` at remaining time `c_mid`.
function _try_chart_repivot!(
        E::Endgame, spec::ChartSpec, z_cur::Vector{ComplexF64},
        c_mid::Float64, σ_x::Vector{Float64}, allow_weighted::Bool,
        used_weighted::Union{Nothing, Base.RefValue{Bool}};
        v_mid::Union{Nothing, Vector{Float64}} = nothing
    )
    x_mid = chart_to_affine(z_cur, spec)
    (all(isfinite, x_mid) && c_mid > 0.0) || return nothing
    spec2 = homotopy_chart_spec(E.homotopy, x_mid, σ_x; v = v_mid, min_scaled = 100.0, allow_weighted)
    (spec2 !== nothing && chart_key(spec2) != chart_key(spec)) || return nothing
    bundle2 = get_chart!(E, spec2)
    bundle2 === nothing && return nothing
    used_weighted !== nothing && is_weighted(spec2) && (used_weighted[] = true)
    return (spec2, bundle2, affine_to_chart(x_mid, spec2))
end

# Certify a chart endpoint and convert `:certified_infinity` / `:finite_certified` /
# `:near_infinity` into an `EndgameResult` (or `nothing` if uncertified / rejected).
function _chart_cert_to_result(
        E::Endgame, bundle::ChartBundle, z::Vector{ComplexF64},
        q_c, spec::ChartSpec, d, R::EndgameResult, steps::Int;
        prove_boundary::Bool = true, max_precision::Int = 512
    )
    v, c, _ = certify_chart_endpoint!(bundle, z, q_c; max_precision, prove_boundary)
    v === :certified_infinity &&
        return with_fields(R; kind = :at_infinity, steps, confirmation = :certified_infinity)
    if v === :finite_certified
        out = _chart_lift_regular(E, c, spec, d, steps)
        out === nothing || return out
    end
    v === :near_infinity &&
        return with_fields(R; kind = :at_infinity, steps, confirmation = :chart_infinity)
    return nothing
end

# Certify a converged huge-coordinate affine endpoint directly in a projective chart.
function _try_chart_certify_huge_endpoint(
        E::Endgame, r_x::Vector{ComplexF64}, steps::Int;
        prove_boundary::Bool = true, return_inf::Bool = false
    )
    (_has_charts(E) && all(isfinite, r_x) && any(j -> abs(r_x[j]) > 100.0 * E.σ[j], eachindex(E.σ))) ||
        return nothing
    d = E.coord_scale
    x_aff = d === nothing ? r_x : d .* r_x
    σ_x = d === nothing ? E.σ : d .* E.σ
    spec = homotopy_chart_spec(E.homotopy, x_aff, σ_x; min_scaled = 100.0)
    bundle = spec === nothing ? nothing : get_chart!(E, spec)
    bundle === nothing && return nothing
    verdict, cert_c, _ = certify_chart_endpoint!(
        bundle, affine_to_chart(x_aff, spec),
        _chart_target_params(bundle); max_precision = 512, prove_boundary
    )
    if verdict === :finite_certified
        x_cert_dd = chart_to_affine(ComplexDF64.(cert_c.solution), spec)
        y_cert = d === nothing ? ComplexF64.(x_cert_dd) : ComplexF64.(x_cert_dd ./ d)
        if all(isfinite, y_cert) && sigma_reldist(y_cert, r_x, E.σ) < 0.25
            ok2, y2, acc2, κ2 = check_regular(
                E, y_cert; pre_refined = true,
                pre_acc = 0.0, max_cert_precision = 1024
            )
            ok2 && return EndgameResult(:regular, y2, 1, acc2, κ2, 0.0, steps, :success)
            return EndgameResult(:regular, y_cert, 1, 0.0, Inf, 0.0, steps, :success)
        end
    elseif return_inf && verdict in (:certified_infinity, :near_infinity)
        return EndgameResult(:at_infinity, copy(r_x), 1, NaN, NaN, 0.0, steps, :chart_infinity)
    end
    return nothing
end

# Re-track a chart path with a tight per-coordinate `:start_set` floor.
function _chart_retrack_tight!(
        E::Endgame, bundle::ChartBundle, spec::ChartSpec,
        z_start::Vector{ComplexF64}, c_start::Float64, z_ref::Vector{ComplexF64};
        max_steps::Int = max(bundle.tracker.options.max_steps, 500),
        max_dd_steps::Int = bundle.tracker.options.max_dd_steps,
        check_shrink::Bool = false
    )
    T_tight = Tracker(
        bundle.H;
        options = with_options(
            bundle.tracker.options;
            floor = :start_set, max_steps, max_dd_steps
        )
    )
    for j in eachindex(z_start)
        aj = abs(z_start[j])
        rj = abs(z_ref[j])
        shrunk = check_shrink && rj < 1.0e-8 * max(aj, bundle.tracker.s[j])
        if (j in spec.pivots) || (aj > 0.0 && aj < 1.0e-4) || shrunk
            base = check_shrink ? min(aj > 0.0 ? aj : 1.0, max(rj, 1.0e-24)) : max(rj, 1.0e-24)
            T_tight.s[j] = clamp(1.0e-6 * base, 1.0e-30, 1.0e-4)
        else
            T_tight.s[j] = 1.0
        end
    end
    return seg!(E, T_tight, z_start, c_start, 0.0)
end

function _chart_lift_regular(
        E::Endgame, cert_c::SolutionCertificate, spec::ChartSpec,
        d::Union{Nothing, Vector{Float64}}, steps::Int
    )
    x_aff_dd = chart_to_affine(ComplexDF64.(cert_c.solution), spec)
    y_aff = d === nothing ? ComplexF64.(x_aff_dd) : ComplexF64.(x_aff_dd ./ d)
    all(isfinite, y_aff) || return nothing
    ok, y, acc, κ = check_regular(
        E, y_aff; pre_refined = true, pre_acc = 0.0,
        max_cert_precision = 1024
    )
    ok && return EndgameResult(:regular, y, 1, acc, κ, 0.0, steps, :success)
    size(E.homotopy, 1) > size(E.homotopy, 2) && return nothing
    return EndgameResult(:regular, y_aff, 1, 0.0, Inf, 0.0, steps, :success)
end

# Algebraic multi-projective chart classifier over `chart_homotopy(H, spec, F_chart)`:
# 1. Bounded chart tracking pass (≤ 250 steps, 60 DD pause, ≤ 1 re-pivot on non-pivot blowup,
#    early abort once pivots collapse onto a verified/singular boundary).
# 2. Algebraic endpoint classification:
#    (i)  `certify_chart_endpoint!` (:finite_certified -> regular root, :certified_infinity /
#         :near_infinity -> infinity, skipping `BoundaryProofCache` when `prove_boundary == false`),
#    (ii) Rank-deficient equilibrated boundary J_F̃(z|_{P₀=0}) with small boundary residual
#         -> `:singular_infinity`.
@native_nospecializeinfer @noinline function _run_chart_confirm!(
        E::Endgame, spec::ChartSpec, x_bl::Vector{ComplexF64},
        σ_x::Vector{Float64}, c_sw::Float64, @nospecialize(d::Union{Nothing, Vector{Float64}}),
        R::EndgameResult, s₀::Int; allow_weighted::Bool = true,
        used_weighted::Base.RefValue{Bool} = Ref(false),
        v_entry::Vector{Float64} = Float64[]
    )
    bundle = get_chart!(E, spec)
    bundle === nothing && return nothing
    prove_boundary = E.options.chart_mode === :full
    rescue_only = E.options.chart_mode === :rescue_only
    blowup_thresh = E.options.chart_blowup_thresh
    step_cap = min(bundle.tracker.options.max_steps, 250)

    z₀ = affine_to_chart(x_bl, spec)
    # Zero-step check when already at c_sw < 1e-9 with tiny pivots and bounded non-pivots
    if c_sw < 1.0e-9 && all(isfinite, z₀)
        P_pre = Int[p for p in spec.pivots if abs(z₀[p]) < 1.0e-3]
        if !isempty(P_pre) && _nonpivs_bounded(z₀, P_pre, blowup_thresh)
            q_pre = _chart_target_params(bundle)
            v_pre, _, _ = certify_chart_endpoint!(
                bundle, z₀, q_pre;
                level = :mild, prove_boundary
            )
            if v_pre === :certified_infinity ||
                    (!prove_boundary && v_pre === :near_infinity && all(p -> abs(z₀[p]) < 1.0e-25, P_pre))
                return with_fields(
                    R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                    confirmation = v_pre === :certified_infinity ? :certified_infinity : :chart_infinity
                )
            elseif v_pre === :uncertified && c_sw < 1.0e-16 && !isempty(v_entry) &&
                    maximum(p -> abs(z₀[p]), P_pre) < 1.0e-7 &&
                    all(p -> -v_entry[p] / Float64(spec.weights[p]) > 0.1, P_pre) &&
                    (@cold chart_boundary_residual(bundle, z₀, P_pre, q_pre)::Float64) < 1.0e-9 &&
                    (@cold _chart_boundary_is_singular(bundle, z₀, P_pre, q_pre)::Bool)
                return with_fields(
                    R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                    confirmation = :singular_infinity
                )
            end
        end
    end

    # Bounded pass with at most 1 re-pivot on non-pivot blowup
    local rc::TrackerResult
    for attempt in 1:2
        all_tiny = maximum(abs, z₀) < 1.0e-4
        for j in eachindex(z₀)
            aj = abs(z₀[j])
            bundle.tracker.s[j] = ((j in spec.pivots) || (all_tiny && aj > 0.0)) ?
                clamp(aj, 1.0e-30, 1.0e-4) : 1.0
        end
        set_segment!(bundle.tracker.seg, bundle.H, c_sw, 0.0)
        chart_blowup_σ = Float64[j in spec.pivots ? Inf : 1.0 for j in eachindex(z₀)]
        res_c = track_line(
            bundle.tracker, z₀, step_cap, true,
            chart_blowup_σ, blowup_thresh, CHART_EARLY_PAUSE_DD
        )
        if res_c isa TrackState
            E.steps += res_c.accepted + res_c.rejected
            hit_nonpiv = !_nonpivs_bounded(res_c.x, spec.pivots, blowup_thresh)
            if attempt == 1 && hit_nonpiv
                c_mid = c_sw * res_c.r
                v_mid = _chart_to_affine_valuations(res_c.x, bundle.tracker, res_c.r, spec)
                rp = @cold _try_chart_repivot!(E, spec, res_c.x, c_mid, σ_x, allow_weighted, used_weighted; v_mid)::Union{Nothing, Tuple{ChartSpec, ChartBundle, Vector{ComplexF64}}}
                if rp !== nothing
                    spec, bundle, z₀ = rp
                    c_sw = c_mid
                    continue
                end
            end
            q_c = _chart_target_params(bundle)
            c_rem_p = c_sw * res_c.r
            Δs_p = bundle.tracker.options.trust_region ?
                min(res_c.Δt, res_c.β_eff * bundle.tracker.τ[]) : res_c.Δt
            stalling_p = res_c.r > 0.0 && Δs_p < 0.05 * res_c.r
            if stalling_p && all(isfinite, res_c.x) && c_rem_p < 1.0e-16 && res_c.r > 0.0
                if res_c.rejected ≥ 10
                    P_chk = Int[
                        p for p in spec.pivots if abs(res_c.x[p]) < 1.0e-7 &&
                            abs(res_c.x[p]) < 0.05 * abs(z₀[p]) &&
                            (
                                iszero(res_c.x[p]) ||
                                real(-res_c.r * _tracker_tangent_j(bundle.tracker, p) / res_c.x[p]) > 0.1
                            )
                    ]
                    if !isempty(P_chk) && _nonpivs_bounded(res_c.x, P_chk, blowup_thresh)
                        v_p, _, _ = certify_chart_endpoint!(
                            bundle, res_c.x, q_c;
                            level = :mild, prove_boundary
                        )
                        if v_p === :certified_infinity ||
                                (!prove_boundary && v_p === :near_infinity && all(p -> abs(res_c.x[p]) < 1.0e-25, P_chk))
                            return with_fields(
                                R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                                confirmation = v_p === :certified_infinity ? :certified_infinity : :chart_infinity
                            )
                        elseif v_p === :uncertified &&
                                (@cold chart_boundary_residual(bundle, res_c.x, P_chk, q_c)::Float64) < 1.0e-7 &&
                                (@cold _chart_boundary_is_singular(bundle, res_c.x, P_chk, q_c)::Bool)
                            return with_fields(
                                R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                                confirmation = :singular_infinity
                            )
                        end
                    end
                end
                P_sing = Int[]
                for p in spec.pivots
                    az = abs(res_c.x[p])
                    az > 0.0 || (push!(P_sing, p); continue)
                    shrunk = (az < 1.0e-3 && az < 0.05 * abs(z₀[p])) ||
                        (az < 1.0e-6 && az < 0.75 * abs(z₀[p]))
                    if shrunk && real(-res_c.r * _tracker_tangent_j(bundle.tracker, p) / res_c.x[p]) > 0.1
                        push!(P_sing, p)
                    end
                end
                if !isempty(P_sing) && _nonpivs_bounded(res_c.x, P_sing, blowup_thresh) &&
                        (@cold chart_boundary_residual(bundle, res_c.x, P_sing, q_c)::Float64) < 1.0e-6 &&
                        (@cold _chart_boundary_is_singular(bundle, res_c.x, P_sing, q_c)::Bool)
                    return with_fields(
                        R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                        confirmation = :singular_infinity
                    )
                end
            end
            # Resume bounded continuation (handles huge finite roots like #414 needing >60 DD steps)
            prev_c = res_c.accepted + res_c.rejected
            rc = drive_line(bundle.tracker, res_c, bundle.tracker.options.max_steps, false)
            E.steps += rc.accepted_steps + rc.rejected_steps - prev_c
        else
            E.steps += res_c.accepted_steps + res_c.rejected_steps
            rc = res_c
            # Re-pivot once if tracking ended early with a large non-pivot coordinate
            if attempt == 1 && !is_success(rc) && rc.t < 1.0 && all(isfinite, rc.x) &&
                    any(j -> !(j in spec.pivots) && abs(rc.x[j]) > blowup_thresh, eachindex(rc.x))
                c_mid = c_sw * (1.0 - rc.t)
                rp = @cold _try_chart_repivot!(E, spec, rc.x, c_mid, σ_x, allow_weighted, used_weighted)::Union{Nothing, Tuple{ChartSpec, ChartBundle, Vector{ComplexF64}}}
                if rp !== nothing
                    spec, bundle, z₀ = rp
                    c_sw = c_mid
                    continue
                end
            end
        end
        break
    end

    all(isfinite, rc.x) || return nothing
    q_c = _chart_target_params(bundle)
    c_rem = c_sw * (1.0 - rc.t)
    steps = R.steps + E.steps - s₀

    # (i) Simple chart root certification vs certified infinity
    if is_success(rc) || c_rem < 1.0e-10
        verdict, cert_c, P₀ = certify_chart_endpoint!(
            bundle, rc.x, q_c;
            level = :mild, prove_boundary
        )
        nonpiv_ok = _nonpivs_bounded(rc.x, P₀, blowup_thresh)
        if verdict === :near_infinity
            if prove_boundary || any(p -> abs(rc.x[p]) > 1.0e-25, P₀)
                verdict, cert_c, P₀ = certify_chart_endpoint!(
                    bundle, rc.x, q_c;
                    level = :full, max_precision = 512, prove_boundary
                )
            end
        elseif verdict === :uncertified && (is_success(rc) || c_rem < 1.0e-10)
            piv_dd_zero = !isempty(P₀) && maximum(p -> abs(rc.x[p]), P₀) < 1.0e-25
            stalled_sing = !is_success(rc) && !isempty(P₀) &&
                maximum(p -> abs(rc.x[p]), P₀) < 1.0e-6 &&
                !(rc.status === :max_steps && isfinite(rc.accuracy) && rc.accuracy < 1.0e-10)
            bdry_sing = nonpiv_ok && (piv_dd_zero || stalled_sing) &&
                (@cold chart_boundary_residual(bundle, rc.x, P₀, q_c)::Float64) < 1.0e-6 &&
                (@cold _chart_boundary_is_singular(bundle, rc.x, P₀, q_c)::Bool)
            if !bdry_sing && (is_success(rc) || c_rem < 1.0e-16)
                verdict, cert_c, P₀ = certify_chart_endpoint!(
                    bundle, rc.x, q_c;
                    level = :full, max_precision = 512, prove_boundary
                )
            end
        end
        if verdict === :certified_infinity
            return with_fields(R; kind = :at_infinity, steps, confirmation = :certified_infinity)
        elseif verdict === :finite_certified &&
                (
                is_success(rc) || all(
                    j -> abs(cert_c.solution[j] - rc.x[j]) ≤
                        0.25 * max(abs(rc.x[j]), bundle.tracker.s[j]), eachindex(rc.x)
                )
            )
            out_reg = @cold _chart_lift_regular(E, cert_c, spec, d, steps)::Union{Nothing, EndgameResult}
            out_reg === nothing || return out_reg
        elseif verdict === :near_infinity
            return with_fields(R; kind = :at_infinity, steps, confirmation = :chart_infinity)
        elseif is_success(rc) && c_sw > 0.0 &&
                (
                !nonpiv_ok || any(
                    j -> !(j in spec.pivots) &&
                        abs(rc.x[j]) < 1.0e-8 * max(abs(z₀[j]), bundle.tracker.s[j]), eachindex(rc.x)
                )
            )
            rc2 = @cold _chart_retrack_tight!(E, bundle, spec, z₀, c_sw, rc.x; check_shrink = true)::TrackerResult
            if is_success(rc2) || (all(isfinite, rc2.x) && c_sw * (1.0 - rc2.t) < 1.0e-10)
                out2 = @cold _chart_cert_to_result(
                    E, bundle, rc2.x, q_c, spec, d, R,
                    R.steps + E.steps - s₀; prove_boundary
                )::Union{Nothing, EndgameResult}
                out2 === nothing || return out2
            end
        elseif is_success(rc) && isempty(P₀)
            out_fin = @cold _chart_lift_uncertified_finite(E, rc.x, spec, d, steps)::Union{Nothing, EndgameResult}
            out_fin === nothing || return out_fin
        end
    end

    # (ii) Algebraic boundary classification (only after Section (i) did not certify a finite root):
    smooth_live = !is_success(rc) && rc.status === :max_steps && isfinite(rc.accuracy) &&
        rc.accuracy < 1.0e-10 && rc.rejected_steps < 30 &&
        !any(p -> abs(rc.x[p]) < 1.0e-25, spec.pivots) &&
        !(rc.t > 0.99 && any(p -> abs(rc.x[p]) < 1.0e-9 && abs(rc.x[p]) < 1.0e-4 * abs(z₀[p]), spec.pivots))
    smooth_live && return nothing

    return @cold _run_chart_algebraic_fallback!(
        E, bundle, spec, z₀, rc, q_c, d, R, s₀, c_rem, steps, blowup_thresh, prove_boundary
    )::Union{Nothing, EndgameResult}
end

@native_nospecializeinfer @noinline function _chart_lift_uncertified_finite(
        E::Endgame, z::Vector{ComplexF64}, spec::ChartSpec,
        @nospecialize(d::Union{Nothing, Vector{Float64}}), steps::Int
    )
    x_aff_dd = chart_to_affine(ComplexDF64.(z), spec)
    y_aff = d === nothing ? ComplexF64.(x_aff_dd) : ComplexF64.(x_aff_dd ./ d)
    if all(isfinite, y_aff)
        ok, y, acc, κ = check_regular(E, y_aff; max_cert_precision = 1024)
        ok && return EndgameResult(:regular, y, 1, acc, κ, 0.0, steps, :success)
    end
    return nothing
end

@native_nospecializeinfer @noinline function _run_chart_algebraic_fallback!(
        E::Endgame, bundle::ChartBundle, spec::ChartSpec, z₀::Vector{ComplexF64},
        rc::TrackerResult, @nospecialize(q_c), @nospecialize(d::Union{Nothing, Vector{Float64}}),
        R::EndgameResult, s₀::Int, c_rem::Float64, steps::Int,
        blowup_thresh::Float64, prove_boundary::Bool
    )

    shrink_lim = (is_success(rc) || rc.t > 0.5) ? 0.25 : 0.5
    P_alg = Int[
        p for p in spec.pivots if abs(rc.x[p]) < 1.0e-15 ||
            (abs(rc.x[p]) < 1.0e-3 && abs(rc.x[p]) < shrink_lim * abs(z₀[p]))
    ]
    if !isempty(P_alg) && _nonpivs_bounded(rc.x, P_alg, blowup_thresh)
        max_piv = maximum(p -> abs(rc.x[p]), P_alg)
        bres = chart_boundary_residual(bundle, rc.x, P_alg, q_c)
        if is_success(rc)
            if max_piv < 1.0e-8 && bres < 1.0e-6
                is_sing = _chart_boundary_is_singular(bundle, rc.x, P_alg, q_c)
                return with_fields(
                    R; kind = :at_infinity, steps,
                    confirmation = is_sing ? :singular_infinity : :chart_infinity
                )
            end
        elseif rc.t > 0.3 || max_piv < 1.0e-20
            if bres < 1.0e-4 && (rc.t > 0.8 || c_rem < 1.0e-4 || max_piv < 1.0e-10)
                is_sing = _chart_boundary_is_singular(bundle, rc.x, P_alg, q_c)
                if is_sing || max_piv < 1.0e-25 || rc.status !== :max_steps
                    return with_fields(
                        R; kind = :at_infinity, steps,
                        confirmation = is_sing ? :singular_infinity : :chart_infinity
                    )
                elseif c_rem > 0.0
                    rc_c = _chart_retrack_tight!(
                        E, bundle, spec, rc.x, c_rem, rc.x;
                        max_steps = 500, max_dd_steps = 400
                    )
                    if is_success(rc_c) || (all(isfinite, rc_c.x) && c_rem * (1.0 - rc_c.t) < 1.0e-10)
                        out_c = _chart_cert_to_result(
                            E, bundle, rc_c.x, q_c, spec, d, R,
                            R.steps + E.steps - s₀; prove_boundary
                        )
                        out_c === nothing || return out_c
                    end
                    if all(isfinite, rc_c.x)
                        P_c = Int[p for p in P_alg if abs(rc_c.x[p]) < 1.0e-8]
                        if !isempty(P_c) && _nonpivs_bounded(rc_c.x, P_c, blowup_thresh) &&
                                chart_boundary_residual(bundle, rc_c.x, P_c, q_c) < 1.0e-4
                            is_sing_c = _chart_boundary_is_singular(bundle, rc_c.x, P_c, q_c)
                            return with_fields(
                                R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                                confirmation = is_sing_c ? :singular_infinity : :chart_infinity
                            )
                        end
                    end
                end
            elseif rc.t > 0.5 && bres < 1.0e-3 && _chart_boundary_is_singular(bundle, rc.x, P_alg, q_c)
                return with_fields(R; kind = :at_infinity, steps, confirmation = :singular_infinity)
            elseif rc.status === :max_steps && c_rem > 1.0e-4
                T_sg = Tracker(
                    bundle.H;
                    options = with_options(
                        bundle.tracker.options;
                        newton_tol = 1.0e-12, max_newton = 4,
                        max_steps = 300, max_dd_steps = 300, max_qd_steps = 40
                    )
                )
                copyto!(T_sg.s, bundle.tracker.s)
                rc_sg = seg!(E, T_sg, rc.x, c_rem, 0.0)
                c_rem_sg = c_rem * (1.0 - rc_sg.t)
                if all(isfinite, rc_sg.x)
                    P_sg = Int[
                        p for p in P_alg if abs(rc_sg.x[p]) < 1.0e-4 &&
                            abs(rc_sg.x[p]) < 0.2 * abs(rc.x[p])
                    ]
                    if !isempty(P_sg) && _nonpivs_bounded(rc_sg.x, P_sg, blowup_thresh) &&
                            chart_boundary_residual(bundle, rc_sg.x, P_sg, q_c) < max(1.0e-3, 2.0 * c_rem_sg)
                        is_sing = _chart_boundary_is_singular(bundle, rc_sg.x, P_sg, q_c)
                        return with_fields(
                            R; kind = :at_infinity, steps = R.steps + E.steps - s₀,
                            confirmation = is_sing ? :singular_infinity : :chart_infinity
                        )
                    end
                end
            end
        end
    end
    if !is_success(rc) && rc.status === :step_size_too_small && c_rem < 1.0e-4
        P_pre = Int[p for p in spec.pivots if abs(rc.x[p]) < 2.0e-3]
        if !isempty(P_pre) && _nonpivs_bounded(rc.x, P_pre, blowup_thresh) &&
                chart_boundary_residual(bundle, rc.x, P_pre, q_c) < 1.0e-6 &&
                _chart_boundary_is_singular(bundle, rc.x, P_pre, q_c)
            return with_fields(R; kind = :at_infinity, steps, confirmation = :singular_infinity)
        end
    end
    nothing
end

@native_nospecializeinfer @noinline function confirm_from_blowup!(
        E::Endgame, st_bl::TrackState, c_start::Real,
        R::EndgameResult, s₀::Int
    )
    out = try_chart_confirm!(E, st_bl, c_start, R, s₀)
    out === nothing || return out
    prev_bl = st_bl.accepted + st_bl.rejected
    r = drive_line(E.confirm, st_bl, E.options.confirm_budget, false)
    E.steps += r.accepted_steps + r.rejected_steps - prev_bl
    r
end

"""
    confirm(E::Endgame, x, r_e, R::EndgameResult) -> EndgameResult

Track from the boundary point `x` (remaining time `r_e`) to `r = 0` with at most
`confirm_budget` steps: if the endpoint passes the regularity test the path is regular,
otherwise `R` (with the steps added). On polynomial systems, diverging blowups switch
into a valuation-guided multi-projective chart (`src/charts.jl`) to either prove
infinity rigorously (`:certified_infinity` / `:chart_infinity`) or recover huge finite
regular zeros.
"""
@noinline function _dd_polish_target!(
        E::Endgame, x_start::Vector{ComplexF64};
        max_dist::Float64 = 1.0e-3, max_iters::Int = 12
    )
    T = E.tracker
    D = dd_buffer(T)
    set_segment!(T.seg, E.homotopy, 1.0, 0.0)
    @inbounds for i in eachindex(D.x)
        D.x[i] = ComplexDF64(x_start[i])
    end
    prev_step = Inf
    stall_cnt = 0
    for it in 1:max_iters
        _homotopy_eval_and_jac!(D.u, D.U, E.homotopy, T.seg, D.x, 0.0, D, it > 1)
        factorize!(D.LU, D.U)
        LinearAlgebra.issuccess(D.LU) || return nothing
        LinearAlgebra.ldiv!(D.Δx, D.LU, D.u)
        all(isfinite, D.Δx) || return nothing
        step_σ = 0.0
        dist_σ = 0.0
        @inbounds for i in eachindex(D.x)
            D.x[i] -= D.Δx[i]
            denom = max(abs(x_start[i]), E.σ[i])
            s = abs(ComplexF64(D.Δx[i])) / denom
            s > step_σ && (step_σ = s)
            d = abs(ComplexF64(D.x[i]) - x_start[i]) / denom
            d > dist_σ && (dist_σ = d)
        end
        dist_σ ≤ max_dist || return nothing
        step_σ < 1.0e-20 && return copy(D.x)
        if step_σ ≥ 0.9 * prev_step
            stall_cnt += 1
            stall_cnt ≥ 4 && return nothing
        else
            stall_cnt = 0
        end
        prev_step = step_σ
    end
    return nothing
end

function _try_dd_polish_regular!(
        E::Endgame, x_ref::Vector{ComplexF64}, steps::Int,
        confirmation::Symbol
    )
    xd = _dd_polish_target!(E, x_ref)
    xd === nothing && return (nothing, nothing)
    ok_dd, y_dd2, acc_dd, κ_dd = check_regular(
        E, ComplexF64.(xd); pre_refined = true,
        pre_acc = 0.0, x_ext = xd, max_cert_precision = 512
    )
    res = ok_dd && sigma_reldist(y_dd2, x_ref, E.σ) ≤ 1.0e-2 ?
        EndgameResult(:regular, y_dd2, 1, acc_dd, κ_dd, 0.0, steps, confirmation, xd) : nothing
    return (res, xd)
end

@inline function _try_rational_pole_result(
        E::Endgame, r::TrackerResult, r_e::Float64,
        winding::Int, steps::Int; thresh::Float64 = 1.0e-7
    )
    if !_polynomial_target(E) && all(isfinite, r.x) &&
            r.status in (:step_size_too_small, :max_steps, :success) &&
            is_rational_denom_collapse(E, r.x; thresh)
        return EndgameResult(
            :at_infinity, copy(r.x), max(winding, 1), NaN, NaN,
            r_e * max(0.0, 1.0 - r.t), steps, :rational_pole
        )
    end
    return nothing
end

@noinline function _singular_residual_fallback(
        E::Endgame, r::TrackerResult, R::EndgameResult,
        steps::Int
    )
    R.kind === :failed && all(isfinite, r.x) &&
        (
        is_success(r) || (
            r.t > 1.0 - 1.0e-7 &&
                r.status in (:max_steps, :step_size_too_small)
        )
    ) &&
        all(j -> abs(r.x[j]) ≤ 100.0 * E.σ[j], eachindex(E.σ)) || return nothing
    @endgame_route E singular_residual
    best_x = r.x
    best_res = residual_ratio(E, r.x)
    if R.radius < 1.0e-6 && all(isfinite, R.x) &&
            all(j -> abs(R.x[j]) ≤ 100.0 * E.σ[j], eachindex(E.σ)) &&
            sigma_reldist(R.x, r.x, E.σ) ≤ 0.25
        res_R = residual_ratio(E, R.x)
        if res_R < best_res
            best_x = R.x
            best_res = res_R
        end
    end
    best_res < 1.0e-6 || return nothing
    ok_s, y_s, acc_s, κ_s = check_regular(E, best_x)
    ok_s && sigma_reldist(y_s, best_x, E.σ) ≤ 1.0e-2 &&
        return EndgameResult(:regular, y_s, 1, acc_s, κ_s, 0.0, steps, r.status)
    if _can_extend(E) && _has_certsys(E)
        res_dd, _ = _try_dd_polish_regular!(E, best_x, steps, r.status)
        res_dd === nothing || return res_dd
    end
    _is_symbolic_endgame(E) || return nothing
    return EndgameResult(:singular, copy(best_x), max(R.winding, 1), best_res, κ_s, 0.0, steps, r.status)
end

_qd_confirm_tracker(T::Tracker) = Tracker(
    T.homotopy;
    options = with_options(
        T.options;
        regular = _safety_only(T.options.regular), β_τ = min(T.options.β_τ, 0.4),
        max_precision = :quad_double, max_steps = 1_500,
        max_dd_steps = 800, max_qd_steps = 400
    )
)
_qd_tight_tracker(T::Tracker) = Tracker(
    T.homotopy;
    options = with_options(T.options; β_τ = min(T.options.β_τ, 0.1))
)

@inline function _ext_points_match(a::AbstractVector, b::AbstractVector)
    length(a) == length(b) || return false
    both_qd = (a isa AbstractVector{ComplexQD}) && (b isa AbstractVector{ComplexQD})
    tol = both_qd ? 1.0e-24 : 1.0e-18
    nd = 0.0
    nr = 1.0
    @inbounds for j in eachindex(a)
        d = abs(ComplexF64(a[j] - b[j]))
        r = max(abs(ComplexF64(a[j])), abs(ComplexF64(b[j])))
        d > nd && (nd = d)
        r > nr && (nr = r)
    end
    return isfinite(nd) && nd <= tol * nr
end

# Preserve the assignment from the boundary. A certified root reached by a
# different path can belong to another start, even if its reverse check passed.
@noinline function _restart_finish!(E::Endgame, stop::TrackerResult, from::Float64)
    H = unwrap_homotopy(E.homotopy)
    H isa ParameterHomotopy && H.path === :linear || return nothing
    o = E.confirm.options
    # A fresh clock can recover a lost increment. It cannot resolve a true
    # endpoint singularity or override the requested minimum step.
    4eps() * stop.r >= o.min_step || return nothing
    steps = min(o.max_steps, E.options.confirm_budget) - stop.accepted_steps - stop.rejected_steps
    cost = min(o.max_cost_units - stop.cost_units, E.options.max_total_cost - E.cost_units)
    steps > 0 && cost > 0 || return nothing
    strict = with_options(
        o; regular = _safety_only(o.regular), max_steps = steps,
        max_cost_units = cost
    )
    r = _track_straight_reanchor(H, stop, strict, E.confirm.s, _line_segment(from, 0.0))
    E.steps += r.accepted_steps + r.rejected_steps
    E.cost_units += r.cost_units
    is_success(r) || return nothing
    ok, y, acc, κ = check_regular(E, r.x; x_ext = r.x_ext)
    ok || return nothing
    return EndgameResult(:regular, y, 1, acc, κ, 0.0, E.steps, :success, r.x_ext)
end

# A failed confirmation after a clock stop cannot establish a regular assignment.
@inline function _unconfirmed_result(R, stop, steps)
    unresolved = R.kind === :regular && _is_straight_reanchor_candidate(stop)
    return with_fields(R; kind = unresolved ? :failed : R.kind, steps, confirmation = stop.status)
end

@native_nospecializeinfer @noinline function _try_qd_confirm_failed(
        E::Endgame, @nospecialize(x_in::AbstractVector),
        r_e::Float64, R::EndgameResult, r_last::TrackerResult, s₀::Int; allow_detour::Bool = true
    )
    is_ext_in = x_in isa AbstractVector{ComplexDF64} || x_in isa AbstractVector{ComplexQD}
    suspect_inf_only = R.kind === :at_infinity && R.confirmation === :none &&
        !is_ext_in && R.accuracy ≤ 1.0e-6 && E.suspect
    allow_unconf_inf = R.kind === :at_infinity && R.confirmation === :none &&
        all(isfinite, r_last.x) &&
        (
        (r_last.t > 0.5 && (is_ext_in || R.accuracy > 1.0e-6)) ||
            (suspect_inf_only && r_last.t > 1.0 - 1.0e-8)
    )
    unresolved_regular = R.kind === :regular && _is_straight_reanchor_candidate(r_last)
    (
        R.kind === :failed || (R.kind === :singular && R.winding == 1) ||
            unresolved_regular || allow_unconf_inf
    ) || return nothing
    _can_extend(E) || return nothing
    r_last.status in (:step_size_too_small, :max_steps) || return nothing
    is_ext_or_huge = is_ext_in ||
        (all(isfinite, r_last.x) && any(j -> abs(r_last.x[j]) > 1.0e4 * E.σ[j], eachindex(E.σ)))
    is_ext_or_huge || return nothing
    # A suspected infinity gets only the conservative first retry.
    retries = min(E.options.max_qd_retries, suspect_inf_only ? 1 : 2)
    detours = allow_detour && !suspect_inf_only && supports_complex_detours(E.homotopy) ?
        E.options.max_qd_detours : 0
    retries <= 0 && detours <= 0 && return nothing
    T_qd = if suspect_inf_only
        Tracker(
            E.confirm.homotopy; options = with_options(
                E.confirm.options;
                regular = E.segment.options.regular,
                β_τ = min(E.confirm.options.β_τ, 0.4), max_precision = :quad_double,
                max_steps = 400, max_dd_steps = 250, max_qd_steps = 80
            )
        )
    else
        _qd_confirm_tracker(E.confirm)
    end
    copyto!(T_qd.s, E.confirm.s)
    for it_q in 1:retries
        T_q = if it_q == 1
            @endgame_route E confirm_retry
            T_qd
        else
            @endgame_route E tight_retry
            tight = _qd_tight_tracker(T_qd)
            copyto!(tight.s, E.confirm.s)
            tight
        end
        rq = seg!(E, T_q, x_in, r_e, 0.0)
        if is_success(rq)
            ok, y, acc, κ = check_regular(E, rq.x; x_ext = rq.x_ext)
            ok && return EndgameResult(
                :regular, y, 1, acc, κ, 0.0,
                R.steps + E.steps - s₀, :success, rq.x_ext
            )
        end
    end
    detours > 0 || return nothing
    # If a nearby pole/branch point still obstructed [r_e, 0] in QD, try tight symmetric
    # local complex doglegs inside the endgame disk and verify each candidate by reverse
    # tracking along the exact same 2-chord path `0 → cm → r_e` back to `x_in`.
    @endgame_route E detour
    re_f = Float64(r_e)
    x_in_f64 = x_in isa Vector{ComplexF64} ? x_in : ComplexF64.(x_in)
    offsets = (0.05, -0.05, 0.12, -0.12, 0.25, -0.25)
    for k in 1:min(detours, length(offsets))
        cm = ComplexF64(0.5 * re_f, offsets[k] * re_f)
        r1 = seg!(E, T_qd, x_in, ComplexF64(re_f), cm)
        is_success(r1) || continue
        r2 = _with_path_point(r1) do xm
            seg!(E, T_qd, xm, cm, ComplexF64(0.0))
        end
        is_success(r2) || continue
        ok, y, acc, κ = check_regular(E, r2.x; x_ext = r2.x_ext)
        if ok
            rev_ok = false
            rb1 = seg!(E, T_qd, y, ComplexF64(0.0), cm, r2.x_ext)
            if is_success(rb1)
                rb2 = _with_path_point(rb1) do xmb
                    seg!(E, T_qd, xmb, cm, ComplexF64(re_f))
                end
                if is_success(rb2) && sigma_reldist(rb2.x, x_in_f64, E.σ) ≤ 1.0e-6
                    rev_ok = (is_ext_in && rb2.x_ext !== nothing) ?
                        _ext_points_match(rb2.x_ext, x_in) : true
                end
            end
            if rev_ok
                return EndgameResult(
                    :regular, y, 1, acc, κ, 0.0,
                    R.steps + E.steps - s₀, :success, r2.x_ext
                )
            end
            E.last_cert = nothing
        end
    end
    nothing
end

@native_nospecializeinfer @noinline function _confirm_handle_pause!(
        E::Endgame, st::TrackState, c_start::Float64,
        R::EndgameResult, s₀::Int, blowup_σ::Union{Nothing, Vector{Float64}}, blowup_thresh::Float64
    )
    hit_blowup = blowup_σ !== nothing && (
        !all(isfinite, st.x) ||
            any(j -> abs(st.x[j]) ≥ blowup_thresh * blowup_σ[j], eachindex(blowup_σ))
    )
    if hit_blowup
        return confirm_from_blowup!(E, st, c_start, R, s₀)
    end
    # Paused at the 60-DD checkpoint during confirmation: only stop early when `R` already
    # holds a converged singular verdict (`R.kind === :singular`) and confirmation is tightly
    # near t = 1 (`st.r < 1e-8`, `rr < 1e-10`), after scale-invariant DD homogeneous
    # contraction proves singularity — preserving exact endpoints for 0D clustering.
    if R.kind === :singular && st.r < 1.0e-8 && all(isfinite, st.x) &&
            all(j -> abs(st.x[j]) ≤ 100.0 * E.σ[j], eachindex(E.σ))
        rr = residual_ratio(E, st.x)
        if rr < 1.0e-10
            ok_r, y_r, acc_r, κ_r = check_regular(E, st.x; max_cert_precision = 512)
            ok_r && sigma_reldist(y_r, st.x, E.σ) ≤ 1.0e-2 &&
                return EndgameResult(
                :regular, y_r, 1, acc_r, κ_r, 0.0,
                R.steps + E.steps - s₀, :success
            )
            if _can_extend(E) && _dd_linear_singular_check!(E, st.x)
                return with_fields(
                    R; steps = R.steps + E.steps - s₀,
                    confirmation = :singular_verified
                )
            end
        end
    end
    res = _confirm_segment!(
        E, st, c_start, false, blowup_σ, blowup_thresh,
        E.confirm.options.max_dd_steps
    )
    res isa TrackState ? confirm_from_blowup!(E, res, c_start, R, s₀) : res
end

# A resumed state already includes the work done before the pause. Snapshot
# the count before drive_line mutates that state, even if it pauses again.
@native_nospecializeinfer function _confirm_segment!(
        E::Endgame, @nospecialize(start), c_start,
        pause, blowup_σ, blowup_thresh, dd_limit
    )
    previous = start isa TrackState ? _path_steps(start) : 0
    res = if start isa TrackState
        drive_line(E.confirm, start, E.options.confirm_budget, pause, blowup_σ, blowup_thresh, dd_limit)
    else
        set_segment!(E.confirm.seg, E.homotopy, c_start, 0.0)
        track_line(E.confirm, start, E.options.confirm_budget, pause, blowup_σ, blowup_thresh, dd_limit)
    end
    E.steps += _path_steps(res) - previous
    res
end

@native_nospecializeinfer @noinline function _confirm_track_or_drive!(
        E::Endgame, @nospecialize(x_or_st), c_start::Float64,
        R::EndgameResult, s₀::Int, blowup_σ::Union{Nothing, Vector{Float64}},
        blowup_thresh::Float64, dd_pause::Int
    )
    x_or_st isa TrackState && (@endgame_route E resume)
    res = _confirm_segment!(E, x_or_st, c_start, true, blowup_σ, blowup_thresh, dd_pause)
    res isa TrackState || return res
    _confirm_handle_pause!(E, res, c_start, R, s₀, blowup_σ, blowup_thresh)
end

@native_nospecializeinfer @noinline _try_qd_confirm_failed_pos(
    E::Endgame,
    @nospecialize(x_in::AbstractVector), r_e::Float64, R::EndgameResult,
    r_last::TrackerResult, s₀::Int, allow_detour::Bool
) =
    _try_qd_confirm_failed(E, x_in, r_e, R, r_last, s₀; allow_detour)

@native_nospecializeinfer @noinline function confirm(
        E::Endgame, @nospecialize(x_in::AbstractVector), r_e_in::Real, R::EndgameResult;
        @nospecialize(prefix::Union{Nothing, TrackerResult, TrackState} = nothing),
        allow_detour::Bool = true
    )
    _confirm_impl(E, x_in, Float64(r_e_in), R, prefix, allow_detour)
end

@native_nospecializeinfer @noinline function _confirm_impl(
        E::Endgame, @nospecialize(x_in::AbstractVector), r_e::Float64,
        R::EndgameResult, @nospecialize(prefix::Union{Nothing, TrackerResult, TrackState}),
        allow_detour::Bool
    )
    @endgame_route E confirm
    s₀ = E.steps
    E.last_cert = nothing
    use_chart = _has_charts(E)
    blowup_σ = use_chart ? E.σ : nothing
    blowup_thresh = use_chart ? E.options.chart_blowup_thresh : Inf
    confirm_dd_pause = min(E.confirm.options.max_dd_steps, CONFIRM_EARLY_PAUSE_DD)
    ρ = R.radius / CONFIRM_RADIUS_RATIO
    r = if R.kind === :singular && R.winding == 1 && 0 < ρ < r_e
        r1 = seg!(E, E.confirm, x_in, r_e, ρ)
        if is_success(r1) && sigma_reldist(r1.x, R.x, E.σ) > CONFIRM_DISTANCE
            return with_fields(
                R; kind = :failed, steps = R.steps + E.steps - s₀,
                confirmation = :contradicted
            )
        end
        if is_success(r1)
            if R.accuracy < 1.0e-10 && all(isfinite, R.x) &&
                    all(j -> abs(R.x[j]) ≤ 100.0 * E.σ[j], eachindex(E.σ)) &&
                    residual_ratio(E, R.x) < 1.0e-6
                ok_w1, y_w1, acc_w1, κ_w1 = check_regular(E, R.x; max_cert_precision = 512)
                ok_w1 && sigma_reldist(y_w1, R.x, E.σ) ≤ 1.0e-2 &&
                    return EndgameResult(
                    :regular, y_w1, 1, acc_w1, κ_w1, 0.0,
                    R.steps + E.steps - s₀, :success
                )
                if _can_extend(E) && _dd_linear_singular_check!(E, R.x)
                    return with_fields(
                        R; steps = R.steps + E.steps - s₀,
                        confirmation = :singular_verified
                    )
                end
            end
            out = _with_path_point(r1) do x1_in
                _confirm_track_or_drive!(E, x1_in, ρ, R, s₀, blowup_σ, blowup_thresh, confirm_dd_pause)
            end
            out isa EndgameResult && return out
            out
        else
            r1
        end
    elseif isnothing(prefix) || prefix isa TrackState
        out = _confirm_track_or_drive!(
            E, prefix === nothing ? x_in : prefix, r_e, R, s₀,
            blowup_σ, blowup_thresh, confirm_dd_pause
        )
        out isa EndgameResult && return out
        out
    else
        # `prefix isa TrackerResult`: replay with blowup pause hook if huge coordinates appeared
        if use_chart && all(isfinite, prefix.x) &&
                any(j -> abs(prefix.x[j]) > 100.0 * E.σ[j], eachindex(E.σ))
            res = _confirm_segment!(
                E, x_in, r_e, false, blowup_σ, blowup_thresh,
                E.confirm.options.max_dd_steps
            )
            if res isa TrackState
                out = confirm_from_blowup!(E, res, r_e, R, s₀)
                out isa EndgameResult && return out
                out
            else
                res
            end
        else
            if R.kind === :failed
                rp = @cold _try_rational_pole_result(E, prefix, r_e, R.winding, R.steps)::Union{Nothing, EndgameResult}
                rp === nothing || return rp
            end
            fb = @cold _singular_residual_fallback(E, prefix, R, R.steps)::Union{Nothing, EndgameResult}
            fb === nothing || return fb
            qd_res = @cold _try_qd_confirm_failed_pos(
                E, x_in, r_e, R, prefix, s₀,
                allow_detour
            )::Union{Nothing, EndgameResult}
            qd_res === nothing || return qd_res
            # A failed retry still consumed tracker steps.
            return _unconfirmed_result(R, prefix, R.steps + E.steps - s₀)
        end
    end
    if _is_straight_reanchor_candidate(r)
        # Only a full segment ending at zero can use the endgame restart.
        ca, cb = segment_endpoints(E.confirm.seg)
        if cb == 0 && isreal(ca) && 0 < real(ca) <= r_e
            recovered = @cold _restart_finish!(E, r, Float64(real(ca)))::Union{Nothing, EndgameResult}
            recovered === nothing || return recovered
        end
    end
    steps = R.steps + E.steps - s₀
    if is_success(r)
        pre_refined, pre_acc = _check_pre_refined(E.confirm, r, E.σ)
        ok, y, acc, κ = check_regular(E, r.x; pre_refined, pre_acc, x_ext = r.x_ext)
        ok && return EndgameResult(:regular, y, 1, acc, κ, 0.0, steps, :success, r.x_ext)
        ch = @cold _try_chart_certify_huge_endpoint(E, r.x, steps)::Union{Nothing, EndgameResult}
        ch === nothing || return ch
    end
    if R.kind === :failed
        rp = @cold _try_rational_pole_result(E, r, r_e, R.winding, steps)::Union{Nothing, EndgameResult}
        rp === nothing || return rp
    end
    fb = @cold _singular_residual_fallback(E, r, R, steps)::Union{Nothing, EndgameResult}
    fb === nothing || return fb
    qd_res = @cold _try_qd_confirm_failed_pos(
        E, x_in, r_e, R, r, s₀,
        allow_detour
    )::Union{Nothing, EndgameResult}
    qd_res === nothing || return qd_res
    # Include unsuccessful direct retries and detours in the final count.
    _unconfirmed_result(R, r, R.steps + E.steps - s₀)
end
