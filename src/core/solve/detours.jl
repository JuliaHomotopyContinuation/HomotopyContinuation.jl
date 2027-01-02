@inline function _combine_bypass_result(
        r_last::TrackerResult,
        acc::Int, rej::Int, fac::Int, sol::Int, cost::Int
    )
    return TrackerResult(
        :success, copy(r_last.x), 1.0, r_last.accuracy,
        acc + r_last.accepted_steps, rej + r_last.rejected_steps,
        fac + r_last.factorizations, sol + r_last.solves,
        r_last.x_ext, :ok, cost + r_last.cost_units, NaN, nothing
    )
end

# Local 2-chord checkpoint bypass: `c_chk -> c_star + i*δ_im -> c_re -> r_e` where
# `c_re = max(r_e, c_star - |δ_im|)`. If `c_re -> r_e` encounters a second mid-path pinch
# and `max_chords ≥ 4`, chains at most one additional local bypass around the second pinch.
# Returns `(TrackerResult, waypoints)` where `waypoints` are the exact intermediate c-points
# between `1.0` and `r_e` so `reverse_check!` can trace the identical bypass backward.
Base.@nospecializeinfer @noinline function _try_local_bypass(
        Td::Tracker, @nospecialize(x_chk::AbstractVector), c_chk::Float64,
        c_star::Float64, δ_im::Float64, re_f::Float64; max_chords::Int = 4
    )
    span = 1.0 - re_f
    δ_mag = abs(δ_im)
    c_det = ComplexF64(c_star, δ_im)
    c_re = c_star - δ_mag
    c_re ≤ re_f + 1.0e-4 * span && (c_re = re_f)
    r1 = _track_segment(Td, x_chk; from = ComplexF64(c_chk), to = c_det)
    is_success(r1) || return nothing
    x1 = r1.x_ext !== nothing ? r1.x_ext : r1.x
    wps_base = ComplexF64[]
    c_chk < 1.0 - 1.0e-12 && push!(wps_base, ComplexF64(c_chk))
    push!(wps_base, c_det)
    # Try local snap-back `c_det -> c_re -> r_e` first (keeps the detour tight around the
    # single obstacle); if `c_re` lies in a real-axis pole corridor, reuse `x1` and exit
    # smoothly off the real axis via direct `c_det -> r_e`.
    if c_re > re_f + 1.0e-12
        r2 = _track_segment(Td, x1; from = c_det, to = ComplexF64(c_re))
        if is_success(r2)
            tot_acc = r1.accepted_steps + r2.accepted_steps
            tot_rej = r1.rejected_steps + r2.rejected_steps
            tot_fac = r1.factorizations + r2.factorizations
            tot_sol = r1.solves + r2.solves
            tot_cost = r1.cost_units + r2.cost_units
            x2 = r2.x_ext !== nothing ? r2.x_ext : r2.x
            r3 = _track_segment(Td, x2; from = ComplexF64(c_re), to = ComplexF64(re_f))
            if is_success(r3)
                wps = push!(copy(wps_base), ComplexF64(c_re))
                return (_combine_bypass_result(r3, tot_acc, tot_rej, tot_fac, tot_sol, tot_cost), wps)
            end
            # Optional second local hop if `c_re -> r_e` stalled at a second mid-path pinch.
            if max_chords ≥ 4 && r3.t > 0.02 && r3.t < 0.98
                span3 = c_re - re_f
                c_star2 = clamp(re_f + (1.0 - r3.t) * span3, re_f + 1.0e-4 * span, c_re - 1.0e-4 * span)
                c_chk2, x_chk2 = if r3.chk_x !== nothing && isfinite(r3.chk_t)
                    cc2 = re_f + (1.0 - r3.chk_t) * span3
                    (c_star2 + 1.0e-4 * span < cc2 ≤ c_re + 1.0e-12) ? (min(c_re, cc2), r3.chk_x) : (c_re, x2)
                else
                    (c_re, x2)
                end
                δ2 = clamp(max(c_chk2 - c_star2, 0.5 * δ_mag), 5.0e-4 * span, 0.08 * span)
                for sgn2 in (sign(δ_im), -sign(δ_im))
                    c_det2 = ComplexF64(c_star2, sgn2 * δ2)
                    r4 = _track_segment(Td, x_chk2; from = ComplexF64(c_chk2), to = c_det2)
                    is_success(r4) || continue
                    x4 = r4.x_ext !== nothing ? r4.x_ext : r4.x
                    r5 = _track_segment(Td, x4; from = c_det2, to = ComplexF64(re_f))
                    is_success(r5) || continue
                    wps = push!(copy(wps_base), ComplexF64(c_re))
                    c_chk2 < c_re - 1.0e-12 && push!(wps, ComplexF64(c_chk2))
                    push!(wps, c_det2)
                    pr = _combine_bypass_result(
                        r5, tot_acc + r4.accepted_steps,
                        tot_rej + r4.rejected_steps, tot_fac + r4.factorizations,
                        tot_sol + r4.solves, tot_cost + r4.cost_units
                    )
                    return (pr, wps)
                end
            end
        end
    end
    # Direct 2-chord exit `c_chk -> c_det -> r_e` (reusing `x1` at `c_det`)
    r_dir = _track_segment(Td, x1; from = c_det, to = ComplexF64(re_f))
    is_success(r_dir) || return nothing
    pr = _combine_bypass_result(
        r_dir, r1.accepted_steps, r1.rejected_steps,
        r1.factorizations, r1.solves, r1.cost_units
    )
    (pr, wps_base)
end

# Rescue mid-path stalled/failed paths via a local 2-chord complex checkpoint bypass
# `c_chk -> c_star ± i*δ -> max(r_e, c_star - |δ|) -> r_e` around the stall point in c-space.
# Uses the clean pre-stall checkpoint `(chk_t, chk_x)` from `TrackerResult` (or a single cheap
# F64 advance to `c_pre` when batch tracking crawled into the pinch without a scalar checkpoint).
# If a bypass lands in conflict with another path (crossed a branch cut), retries on the
# opposite half-plane (homotopic to the real segment) and tighter/wider scales, reverting
# any conflict that remains after the exact audit so straight-line fallback runs.
Base.@nospecializeinfer function recover_midpath_detours!(
        records::Vector{PathResult}, @nospecialize(Hs),
        @nospecialize(starts), @nospecialize(retrack), r_e::Float64, @nospecialize(params),
        rtol::Float64, seconds::Dict{Symbol, Float64};
        @nospecialize(scale::Union{Nothing, Vector{Float64}} = nothing),
        @nospecialize(detour_waypoints::Union{Nothing, Dict{Int, Vector{ComplexF64}}} = nothing),
        detours::DetourOptions = DetourOptions()
    )
    _recover_midpath_detours_impl!(
        records, Hs, starts, retrack, r_e, params, rtol, seconds,
        scale, detour_waypoints, detours
    )
end

Base.@nospecializeinfer @noinline function _recover_midpath_detours_impl!(
        records::Vector{PathResult}, @nospecialize(Hs),
        @nospecialize(starts), @nospecialize(retrack), r_e::Float64, @nospecialize(params),
        rtol::Float64, seconds::Dict{Symbol, Float64}, @nospecialize(scale),
        @nospecialize(detour_waypoints), detours::DetourOptions,
        retry::Union{Nothing, BitSet} = nothing
    )
    H = Hs[1]
    (
        detours.mode !== :none && !isempty(retrack) &&
            supports_complex_detours(H) && r_e < 1.0
    ) || return false
    o1 = retrack[1]
    o1.max_steps ≥ 100 || return false
    stalled = Int[]
    anchors = TrackerResult[]
    for r in records
        isempty(r.attempts) && continue
        a = r.attempts[end]
        if retry === nothing
            is_success(r) && continue
            a.reason in (:pinched_singularity, :divisor_blowup, :accuracy_limit) ||
                a.x_ext !== nothing || a.accepted_steps + a.rejected_steps ≥ 100 || continue
        else
            is_success(r) && r.start in retry || continue
            haskey(detour_waypoints, r.start) && continue
            if is_success(a)
                length(r.attempts) ≥ 2 || continue
                a = r.attempts[end - 1]
            end
            a.reason === :pinched_singularity && _is_straight_reanchor_candidate(a) || continue
        end
        push!(stalled, r.start)
        push!(anchors, a)
    end
    isempty(stalled) && return false
    t0 = time()
    re_f = Float64(r_e)
    span = 1.0 - re_f
    scales = detours.max_radii ≤ 1 ? (1.0,) :
        detours.max_radii == 2 ? (1.0, 2.5) :
        detours.max_radii == 3 ? (0.5, 1.0, 2.5) :
        (0.5, 1.0, 2.5, 5.0)
    o_det_fast = with_options(
        o1;
        max_steps = min(o1.max_steps, 1_200),
        max_dd_steps = min(o1.max_dd_steps, 250),
        max_qd_steps = min(o1.max_qd_steps, 10),
        max_cost_units = min(o1.max_cost_units, 8_000)
    )
    o_det_deep = with_options(
        o1;
        max_steps = min(o1.max_steps, 2_500),
        max_dd_steps = min(o1.max_dd_steps, 1_500),
        max_qd_steps = min(o1.max_qd_steps, 80),
        max_cost_units = max(o1.max_cost_units, 40_000)
    )
    nw = min(length(Hs), length(stalled))
    Tds = _make_scaled_trackers(Hs, o_det_fast, starts, scale, nw)
    n_st = length(stalled)
    c_stars = Vector{Float64}(undef, n_st)
    c_chks = Vector{Float64}(undef, n_st)
    x_chks = Vector{Any}(undef, n_st)
    δ0s = Vector{Float64}(undef, n_st)
    used_δ = zeros(Float64, n_st)
    used_wps = Vector{Union{Nothing, Vector{ComplexF64}}}(nothing, n_st)
    saved = Vector{Tuple{Symbol, Vector{ComplexF64}, ExtPoint, Int}}(undef, n_st)
    results = Vector{Union{Nothing, TrackerResult}}(nothing, n_st)
    for j in 1:n_st
        rec = records[stalled[j]]
        saved[j] = (rec.status, rec.x, rec.x_ext, rec.stage)
        a = anchors[j]
        c_stall = re_f + (1.0 - a.t) * span
        c_stars[j] = clamp(c_stall, re_f + 1.0e-4 * span, 1.0 - 1.0e-4 * span)
        c_chks[j] = 1.0
        x_chks[j] = starts[stalled[j]]
        δ0s[j] = clamp(0.02 * span, 1.0e-4 * span, 0.08 * span)
    end
    each_path(Tds, n_st) do Td, j
        i = stalled[j]
        a = anchors[j]
        cs = c_stars[j]
        # Obtain clean local launch checkpoint `(c_chk, x_chk)` right before `c_star`.
        have_chk = false
        d_end = min(1.0 - cs, cs - re_f)
        if a.chk_x !== nothing && isfinite(a.chk_t) && a.chk_t > 0.0
            cc = re_f + (1.0 - a.chk_t) * span
            if cs + 1.0e-4 * span < cc ≤ min(1.0 + 1.0e-12, cs + 0.15 * span)
                c_chks[j] = min(1.0, cc)
                x_chks[j] = a.chk_x
                δ0s[j] = clamp(c_chks[j] - cs, 5.0e-4 * span, 0.025 * span)
                have_chk = true
            end
        end
        if !have_chk
            d_up = 1.0 - cs
            if d_up > 0.05 * span
                c_pre = cs + min(0.03 * span, 0.5 * d_up)
                r_pre = _track_segment(Td, starts[i]; from = 1.0, to = c_pre)
                if is_success(r_pre)
                    c_chks[j] = c_pre
                    x_chks[j] = r_pre.x_ext !== nothing ? r_pre.x_ext : r_pre.x
                    δ0s[j] = clamp(c_pre - cs, 5.0e-4 * span, 0.025 * span)
                    have_chk = true
                elseif r_pre.chk_x !== nothing && isfinite(r_pre.chk_t) && r_pre.chk_t > 0.0
                    sp_pre = 1.0 - c_pre
                    cs_e = clamp(c_pre + (1.0 - r_pre.t) * sp_pre, re_f + 1.0e-4 * span, 1.0 - 1.0e-4 * span)
                    cc_e = min(1.0, c_pre + (1.0 - r_pre.chk_t) * sp_pre)
                    if cc_e > cs_e + 1.0e-4 * span
                        c_stars[j] = cs = cs_e
                        c_chks[j] = cc_e
                        x_chks[j] = r_pre.chk_x
                        δ0s[j] = clamp(cc_e - cs_e, 5.0e-4 * span, 0.025 * span)
                        have_chk = true
                    end
                end
            end
            if !have_chk
                c_chks[j] = 1.0
                x_chks[j] = starts[i]
                δ0s[j] = clamp(
                    d_end < 0.02 * span ? 0.2 * d_end : 0.008 * span,
                    1.0e-5 * span, 0.02 * span
                )
            end
        end
        cc = c_chks[j]
        xc = x_chks[j]
        δ0 = δ0s[j]
        for sc in scales, sgn in (1.0, -1.0)
            δ_im = sgn * min(sc * δ0, 0.25 * span)
            res = _try_local_bypass(Td, xc, cc, cs, δ_im, re_f; max_chords = detours.max_chords)
            if res !== nothing
                results[j], used_wps[j] = res
                used_δ[j] = δ_im
                break
            end
        end
    end
    # Deep pass with expanded DD/QD budgets ONLY on paths where every fast local bypass failed
    Tds_deep = nothing
    deep_j = Int[j for j in 1:n_st if results[j] === nothing]
    if !isempty(deep_j) && detours.max_chords > 2
        nw_d = min(nw, length(deep_j))
        Tds_deep = _make_scaled_trackers(Hs, o_det_deep, starts, Tds[1].s, nw_d)
        each_path(Tds_deep, length(deep_j)) do Td, k
            j = deep_j[k]
            i = stalled[j]
            cs = c_stars[j]
            cc = c_chks[j]
            xc = x_chks[j]
            δ0 = δ0s[j]
            mags_d = Float64[]
            for sc in scales
                push!(mags_d, min(sc * δ0, 0.25 * span))
            end
            for f in (0.005, 0.02, 0.06, 0.15)
                m = f * span
                all(x -> abs(x - m) > 0.25 * m, mags_d) && push!(mags_d, m)
            end
            for m in mags_d, sgn in (1.0, -1.0)
                δ_im = sgn * m
                res = _try_local_bypass(Td, xc, cc, cs, δ_im, re_f; max_chords = detours.max_chords)
                if res !== nothing
                    results[j], used_wps[j] = res
                    used_δ[j] = δ_im
                    break
                end
            end
            # Fallback from t = 0 if checkpoint launch itself was too tight inside a wide basin
            if results[j] === nothing && cc < 1.0 - 1.0e-12
                for f in (0.02, 0.06, 0.15), sgn in (1.0, -1.0)
                    δ_im = sgn * f * span
                    res = _try_local_bypass(
                        Td, starts[i], 1.0, cs, δ_im, re_f;
                        max_chords = detours.max_chords
                    )
                    if res !== nothing
                        results[j], used_wps[j] = res
                        used_δ[j] = δ_im
                        c_chks[j] = 1.0
                        x_chks[j] = starts[i]
                        break
                    end
                end
            end
        end
    end
    any_ok = false
    for j in 1:n_st
        pr = results[j]
        pr === nothing && continue
        rec = records[stalled[j]]
        push!(rec.attempts, pr)
        rec.status, rec.x, rec.x_ext, rec.stage = :success, copy(pr.x), pr.x_ext, 1
        any_ok = true
    end
    if !any_ok
        seconds[:retrack] += time() - t0
        return false
    end
    # Sheet-safety check: if any bypassed path collided with another path, retry on the
    # opposite side (homotopic to straight-line), tighter offsets inside the branch point,
    # and wider opposite-side offsets. In a detour-only conflict cluster, keep cl[1] fixed
    # and flip only cl[2:end] so sheets don't swap.
    function _ext_close(a, b)
        nrm_d = 0.0
        nrm_r = 1.0
        @inbounds for m in eachindex(a)
            d = abs(ComplexF64(a[m] - b[m]))
            r = max(abs(ComplexF64(a[m])), abs(ComplexF64(b[m])))
            d > nrm_d && (nrm_d = d)
            r > nrm_r && (nrm_r = r)
        end
        tol_e = (a isa Vector{ComplexQD} && b isa Vector{ComplexQD}) ? 1.0e-45 : 1.0e-24
        nrm_d < tol_e * nrm_r
    end
    function _detour_bad_fast(recs, det_s)
        ok = Int[r.start for r in recs if is_success(r)]
        length(ok) < 2 && return Set{Int}()
        xs_all = [r.x for r in recs]
        w_med = _median_scale([xs_all[i] for i in ok])
        cfl = clusters(xs_all, ok; rtol = max(rtol, 1.0e-6), σ = w_med)
        b = Set{Int}()
        for cl in cfl
            any(in(det_s), cl) || continue
            for idx_a in 1:(length(cl) - 1), idx_b in (idx_a + 1):length(cl)
                ia, ib = cl[idx_a], cl[idx_b]
                (ia in det_s || ib in det_s) || continue
                ea, eb = recs[ia].x_ext, recs[ib].x_ext
                coll = (ea !== nothing && eb !== nothing) ? _ext_close(ea, eb) : true
                if coll
                    if (ia in det_s) && !(ib in det_s)
                        push!(b, ia)
                    elseif (ib in det_s) && !(ia in det_s)
                        push!(b, ib)
                    else
                        push!(b, max(ia, ib))
                    end
                end
            end
        end
        b
    end
    function _detour_bad_exact(recs, det_s)
        cfl, _, prd = endpoint_conflicts(Hs, recs, rtol, params, r_e)
        b = Set{Int}(i for i in prd if i in det_s)
        for cl in cfl
            if any(i -> !(i in det_s), cl)
                for i in cl
                    i in det_s && push!(b, i)
                end
            else
                for idx_k in 2:length(cl)
                    push!(b, cl[idx_k])
                end
            end
        end
        b
    end
    det_set = Set{Int}(stalled[j] for j in 1:n_st if used_δ[j] != 0.0)
    orig_δ = copy(used_δ)
    bad = _detour_bad_fast(records, det_set)
    retry_spec = (
        (:opp_same, 1.0),
        (:same_scale, 0.5), (:opp_scale, 0.5),
        (:same_scale, 0.25), (:opp_scale, 0.25),
        (:same_scale, 0.1), (:opp_scale, 0.1),
        (:opp_scale, 2.5),
        (:opp_abs, 0.005), (:opp_abs, 0.02), (:opp_abs, 0.06),
    )
    for (kind, val) in retry_spec
        isempty(bad) && break
        retry_j = Int[j for j in 1:n_st if orig_δ[j] != 0.0 && (stalled[j] in bad)]
        isempty(retry_j) && break
        if Tds_deep === nothing || length(Tds_deep) < min(nw, length(retry_j))
            nw_r = min(nw, length(retry_j))
            Tds_deep = _make_scaled_trackers(Hs, o_det_deep, starts, Tds[1].s, nw_r)
        end
        retry_res = Vector{Union{Nothing, TrackerResult}}(nothing, length(retry_j))
        retry_wps = Vector{Union{Nothing, Vector{ComplexF64}}}(nothing, length(retry_j))
        retry_δ = zeros(Float64, length(retry_j))
        each_path(view(Tds_deep, 1:min(length(Tds_deep), length(retry_j))), length(retry_j)) do Td, k
            j = retry_j[k]
            cs = c_stars[j]
            cc = c_chks[j]
            xc = x_chks[j]
            u = orig_δ[j]
            sgn_opp = u > 0.0 ? -1.0 : 1.0
            δ_im = if kind === :opp_same
                -u
            elseif kind === :same_scale
                u * val
            elseif kind === :opp_scale
                -u * val
            else
                sgn_opp * val * span
            end
            abs(δ_im) ≥ 1.0e-6 * span || return
            res = _try_local_bypass(Td, xc, cc, cs, δ_im, re_f; max_chords = detours.max_chords)
            if res !== nothing
                retry_res[k], retry_wps[k] = res
                retry_δ[k] = δ_im
            end
        end
        for (k, j) in enumerate(retry_j)
            pr = retry_res[k]
            pr === nothing && continue
            rec = records[stalled[j]]
            rec.attempts[end] = pr
            rec.status, rec.x, rec.x_ext, rec.stage = :success, copy(pr.x), pr.x_ext, 1
            used_δ[j] = retry_δ[k]
            used_wps[j] = retry_wps[k]
        end
        bad = _detour_bad_fast(records, det_set)
    end
    # Final exact conflict audit: revert any still-conflicting detour so straight-line fallback runs
    bad = _detour_bad_exact(records, det_set)
    for j in 1:n_st
        if used_δ[j] != 0.0 && (stalled[j] in bad)
            rec = records[stalled[j]]
            pop!(rec.attempts)
            rec.status, rec.x, rec.x_ext, rec.stage = saved[j]
            used_δ[j] = 0.0
            used_wps[j] = nothing
        elseif used_δ[j] != 0.0 && detour_waypoints !== nothing && used_wps[j] !== nothing
            detour_waypoints[stalled[j]] = used_wps[j]
        end
    end
    seconds[:retrack] += time() - t0
    any(!=(0.0), used_δ)
end

# Rescue paths that still failed after all `retrack` stages due to a mid-path blowup
# before `r_e`, by switching through a valuation-guided multi-projective chart.
Base.@nospecializeinfer @noinline function recover_midpath_blowups!(
        records::Vector{PathResult},
        @nospecialize(H), @nospecialize(starts), r_e::Float64, @nospecialize(retrack),
        @nospecialize(options), seconds::Dict{Symbol, Float64}
    )
    failed = [r.start for r in records if !is_success(r)]
    isempty(failed) && return false
    sc = batch_scaling(H)
    d = sc === nothing ? nothing : Float64[Float64(dj) for dj in sc[2]]
    poly_sys = chart_source_system(H)
    poly_sys === nothing && return false
    o = isempty(retrack) ? (options === nothing ? TrackerOptions() : options) : last(retrack)
    Tk = set_scale!(Tracker(H; options = o), starts)
    σ = [Tk.s[j] > 0 ? Tk.s[j] : 1.0 for j in eachindex(Tk.s)]
    σ_x = d === nothing ? σ : d .* σ
    charts = Dict{ChartKey, Union{Nothing, ChartBundle}}()
    recovered = false
    t0 = time()
    for i in failed
        last_att = records[i].attempts[end]
        (
            last_att.reason === :divisor_blowup ||
                (
                all(isfinite, last_att.x) &&
                    any(j -> abs(last_att.x[j]) > 100.0 * σ[j], eachindex(σ))
            )
        ) || continue
        set_segment!(Tk.seg, H, 1.0, r_e)
        res = track_line(
            Tk, starts[i], Tk.options.max_steps, false,
            σ, CHART_BLOWUP_THRESH
        )
        res isa TrackState || continue
        y_bl = res.x
        x_bl = d === nothing ? y_bl : d .* y_bl
        v = Float64[
            abs(y_bl[j]) > 0 ? real(-res.r * _tracker_tangent_j(Tk, j) / y_bl[j]) : 0.0
                for j in eachindex(y_bl)
        ]
        c_sw = Float64(r_e) + res.r * (1.0 - Float64(r_e))
        spec = homotopy_chart_spec(H, x_bl, σ_x; v, min_scaled = 100.0)
        spec === nothing && continue
        key = chart_key(spec)
        bundle = get!(charts, key) do
            make_chart_bundle(poly_sys, H, spec, o; max_steps = o.max_steps)
        end
        bundle === nothing && continue
        z₀ = affine_to_chart(x_bl, spec)
        rc = _track_segment(bundle.tracker, z₀; from = c_sw, to = r_e)
        is_success(rc) || continue
        x_end_dd = chart_to_affine(ComplexDF64.(rc.x), spec)
        x_end = d === nothing ? ComplexF64.(x_end_dd) : ComplexF64.(x_end_dd ./ d)
        all(isfinite, x_end) || continue
        set_segment!(Tk.seg, H, 1.0, 0.0)
        Tk.rung[] = F64_DD_RESIDUAL
        update_weights!(Tk, x_end)
        st_ref = TrackState(Tk.x̂, 0.0)
        ok_ref = true
        for _ in 1:3
            if newton_update!(Tk, x_end, PathTime(r_e), st_ref)
                x_end .-= Tk.Δx
            else
                ok_ref = false
                break
            end
        end
        if ok_ref && all(isfinite, x_end)
            rec = records[i]
            pr = TrackerResult(
                :success, x_end, 1.0, weighted_norm(Tk.Δx, Tk.w),
                res.accepted + rc.accepted_steps, res.rejected + rc.rejected_steps,
                res.factorizations + rc.factorizations, res.solves + rc.solves,
                nothing, :ok, res.cost_units + rc.cost_units, NaN, nothing
            )
            push!(rec.attempts, pr)
            rec.status, rec.x, rec.x_ext, rec.stage = :success, x_end, pr.x_ext, length(retrack) + 1
            recovered = true
        end
    end
    recovered && (seconds[:retrack] += time() - t0)
    recovered
end
