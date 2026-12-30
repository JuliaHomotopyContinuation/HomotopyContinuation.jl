_qd_segment_tracker(T::Tracker) = Tracker(
    T.homotopy;
    options = with_options(
        T.options; β_τ = min(T.options.β_τ, 0.4),
        max_precision = :quad_double, max_qd_steps = 200
    )
)

@noinline function _qd_segment!(E::Endgame, current)
    current === nothing || return current
    @endgame_route E cauchy_retry
    T = _qd_segment_tracker(E.segment)
    copyto!(T.s, E.segment.s)
    return T
end

# For a Puiseux monomial the sheet-to-sheet displacements rotate by a fixed root of
# unity. Use this only to buy extra chords: the measured closure still decides m.
function try_more_turns(xs, n, w)
    i = argmax(i -> abs(xs[n + 1][i] - xs[1][i]) / w[i], eachindex(w))
    Δ = xs[n + 1][i] - xs[1][i]
    iszero(Δ) && return false
    q = (xs[2n + 1][i] - xs[n + 1][i]) / Δ
    abs(abs(q) - 1) < CLOSURE_SEPARATION || return false
    any(m -> abs(q^m - 1) < CLOSURE_SEPARATION, (WINDING_BASE + 1):2WINDING_BASE) || return false
    return all(
        j -> abs((xs[j * n + 1][i] - xs[(j - 1) * n + 1][i]) / Δ - q^(j - 1)) < CLOSURE_SEPARATION,
        3:(WINDING_BASE - 1)
    )
end

# One loop set at radius ρ from x (at c = ρ).
# Returns (m, samples) with m the winding number, 0 if the loop did not close, -1 if
# tracking failed.
# One loop set at radius ρ from x (at c = ρ) collecting both DD points `xs_dd` and
# cancellation-free scaled derivatives `c_dxs_dd[k] = c_k * dx_k/dc` via zero-extra-LU
# Taylor reuse on each completed chord. Returns `(m, xs, xs_dd, c_dxs_dd, derivs_ok)`.
function cauchy_loops_hermite!(
        E::Endgame, x, ρ; seg_T::Tracker = E.segment,
        x_ext = nothing
    )
    @endgame_route E cauchy
    n, max_m = E.options.cauchy_points, something(E.options.max_winding, 2WINDING_BASE)
    ρf = Float64(ρ)
    w = [max(abs(x[i]), LOOP_WEIGHT_FLOOR * E.σ[i]) for i in eachindex(x)]
    dist(a, b) = maximum(abs(a[i] - b[i]) / w[i] for i in eachindex(a))
    xs = [copy(x)]
    xs_dd = Vector{ComplexDF64}[ComplexDF64.(x)]
    c_dxs_dd = Vector{ComplexDF64}[zeros(ComplexDF64, length(x))]
    derivs_ok = true
    keep_ext = seg_T !== E.segment || ρf ≥ 1.0e-3
    y_cur, y_ext = copy(x), x_ext
    for k in 1:(n * max_m)
        E.cost_units ≥ E.options.max_total_cost && return (-1, xs, xs_dd, c_dxs_dd, false)
        c_prev = ρf * cis(2π * mod(k - 1, n) / n)
        c_k = ρf * cis(2π * mod(k, n) / n)
        r = seg!(E, seg_T, y_cur, c_prev, c_k, keep_ext ? y_ext : nothing)
        is_success(r) || return (-1, xs, xs_dd, c_dxs_dd, false)
        y = r.x
        y_cur, y_ext = y, r.x_ext
        seg_rung = max(_ENDGAME_RESIDUAL, seg_T.rung[])
        reuse_lu = isfinite(r.accuracy) && r.accuracy < 1.0e-12 && all(isfinite, y)
        L = scaled_derivative_dd!(
            seg_T, y, c_k; rung = seg_rung,
            use_buffer = seg_T.rung[] ≥ DOUBLE_DOUBLE, reuse_lu
        )
        if k % n == 0
            d = dist(y, x)
            others = [dist(xs[j], x) for j in (n + 1):n:length(xs)]
            if d < CLOSURE_DISTANCE && all(o -> d < CLOSURE_SEPARATION * o, others)
                if L !== nothing
                    xs_dd[1] = L[2]
                    c_dxs_dd[1] = L[3]
                else
                    derivs_ok = false
                end
                return (k ÷ n, xs, xs_dd, c_dxs_dd, derivs_ok)
            end
            if k == n * WINDING_BASE && isnothing(E.options.max_winding) && !try_more_turns(xs, n, w)
                return (0, xs, xs_dd, c_dxs_dd, false)
            end
        end
        if k < n * max_m
            push!(xs, copy(y))
            if L !== nothing
                push!(xs_dd, L[2])
                push!(c_dxs_dd, L[3])
            else
                derivs_ok = false
                push!(xs_dd, ComplexDF64.(y))
                push!(c_dxs_dd, zeros(ComplexDF64, length(y)))
            end
        end
    end
    return (0, xs, xs_dd, c_dxs_dd, false)
end

function cauchy_loops!(E::Endgame, x, ρ)
    m, xs, _, _, _ = cauchy_loops_hermite!(E, x, ρ)
    return (m, xs)
end

# negative-mode ("pole") mass over positive-mode mass of loop samples (equally spaced in
# s = c^(1/m), dimensionless coordinates), maximized over coordinates. A coordinate whose
# modes are all at the noise floor e carries no evidence; otherwise neg / (pos + 10e), so
# a pure negative mode (a pole, pos ≈ 0) counts as one.
function pole_fraction(xs)
    N = length(xs)
    N <= 2 && return 0.0
    m = (N - 1) ÷ 2
    invN = 1.0 / N
    # Precompute the N roots of unity once (N sincos calls instead of n * N^2).
    tw_r = Vector{Float64}(undef, N)
    tw_i = Vector{Float64}(undef, N)
    θ = 2π * invN
    @inbounds for k in 0:(N - 1)
        s, c = sincos(θ * k)
        tw_r[k + 1] = c
        tw_i[k + 1] = s
    end
    η = 0.0
    @inbounds for i in eachindex(xs[1])
        neg = 0.0
        pos = 0.0
        xmax = 1.0
        for k in 1:N
            a = abs(xs[k][i])
            a > xmax && (xmax = a)
        end
        for j in 1:m
            pr = 0.0; pi = 0.0
            nr = 0.0; ni = 0.0
            idx = 0
            for k in 1:N
                z = xs[k][i]
                xr, xi = real(z), imag(z)
                c = tw_r[idx + 1]; s = tw_i[idx + 1]
                ac = xr * c; bs = xi * s
                as = xr * s; bc = xi * c
                # z * cis(-θ) = (ac + bs) + i (bc - as); z * cis(+θ) = (ac - bs) + i (bc + as)
                pr += ac + bs; pi += bc - as
                nr += ac - bs; ni += bc + as
                idx += j
                idx >= N && (idx -= N)
            end
            pos += hypot(pr, pi)
            neg += hypot(nr, ni)
        end
        pos *= invN
        neg *= invN
        e = POLE_NOISE * xmax
        pos + neg > 10e && (η = max(η, neg / (pos + 10e)))
    end
    return η
end

function _cauchy_ray_start_index(
        E::Endgame, ray_cs::Vector{Float64},
        ray_xs::Vector{Vector{ComplexF64}}
    )
    L = length(ray_cs)
    L ≥ 4 || return 1
    # Project ray points to unit-normalized projective coordinates (1, x ./ σ) so both
    # finite and diverging Puiseux branches decay smoothly inside their operating zone,
    # while pre-operating-zone wild swings show large or non-monotone projective jumps.
    n = length(E.σ)
    Zs = Vector{Vector{ComplexF64}}(undef, L)
    @inbounds for j in 1:L
        xj = ray_xs[j]
        z = Vector{ComplexF64}(undef, n + 1)
        z[1] = 1.0
        s2 = 1.0
        for i in 1:n
            u = xj[i] / E.σ[i]
            z[i + 1] = u
            s2 += abs2(u)
        end
        invs = isfinite(s2) && s2 > 0 ? inv(sqrt(s2)) : 1.0
        for i in 1:(n + 1)
            z[i] *= invs
        end
        Zs[j] = z
    end
    δs = Float64[reldiff(Zs[j + 1], Zs[j]) for j in 1:(L - 1)]
    j_wild = 0
    max_j = L - 3
    calmed = L ≥ 6 && δs[end] < 0.05
    jump_thresh = calmed ? 0.1 : 0.25
    for j in 1:max_j
        if !calmed && ray_cs[j + 1] < 1.0e-8
            break
        end
        if δs[j] > jump_thresh || (j ≥ 2 && δs[j] > 1.5 * δs[j - 1] && δs[j] > 0.05)
            j_wild = j
        end
    end
    return j_wild > 0 ? min(j_wild + 1, max(1, L - 3)) : 1
end

# Compute projective (or affine when `a_patch === nothing`) Cauchy loop mean with optional
# Hermite derivative correction `Z_plain - (m / N²) Σ c_j dZ_j/dc`.
function _cauchy_loop_means(
        E::Endgame, xs_dd::Vector{Vector{ComplexDF64}},
        c_dxs_dd::Vector{Vector{ComplexDF64}}, m::Int,
        a_patch::Union{Nothing, Vector{ComplexF64}}, use_herm::Bool;
        collect_f64::Bool = false
    )
    N = length(xs_dd)
    n_out = a_patch === nothing ? length(xs_dd[1]) : length(E.σ) + 1
    Z_sum = zeros(ComplexDF64, n_out)
    dZ_sum = zeros(ComplexDF64, n_out)
    Zs_f64 = collect_f64 ? Vector{Vector{ComplexF64}}(undef, N) : nothing
    @inbounds for j in 1:N
        Zj, c_dZj = a_patch === nothing ? (xs_dd[j], c_dxs_dd[j]) :
            projective_dd(E, xs_dd[j], c_dxs_dd[j], a_patch)
        Zs_f64 === nothing || (Zs_f64[j] = ComplexF64.(Zj))
        for i in 1:n_out
            Z_sum[i] += Zj[i]
            dZ_sum[i] += c_dZj[i]
        end
    end
    invN = inv(Float64x2(N))
    Z_plain = ComplexDF64[Z_sum[i] * invN for i in 1:n_out]
    Z_herm = if use_herm
        coeff = Float64x2(m) * invN * invN
        ComplexDF64[Z_plain[i] - dZ_sum[i] * coeff for i in 1:n_out]
    else
        Z_plain
    end
    return (Z_plain, Z_herm, Zs_f64)
end

@noinline function _cauchy_radial_qd_retry!(
        E::Endgame, x_from, ρ_from::Float64, ρ_mid::Float64, x_from_ext, qd_seg_T
    )
    seg_T = _qd_segment!(E, qd_seg_T)
    r_b = seg!(E, seg_T, x_from, ρ_from, ρ_mid, x_from_ext)
    return (r_b, seg_T)
end

# Track a single bisected radial chord `ρ_from -> ρ_mid`, escalating once to non-sticky QD
# if DD hits `:step_size_too_small` at moderate radius `ρ_mid ≥ 1e-3`.
function _cauchy_radial_step_qd!(
        E::Endgame, x_from, ρ_from::Float64, ρ_mid::Float64,
        x_from_ext, allow_qd_retry::Bool, qd_seg_T, qd_radii_left::Int
    )
    seg_T = E.segment
    r_b = seg!(E, seg_T, x_from, ρ_from, ρ_mid, x_from_ext)
    if !is_success(r_b) && allow_qd_retry && qd_radii_left > 0 &&
            ρ_mid ≥ 1.0e-3 && r_b.status === :step_size_too_small
        qd_radii_left -= 1
        r_b, seg_T = @cold _cauchy_radial_qd_retry!(
            E, x_from, ρ_from, ρ_mid, x_from_ext, qd_seg_T
        )::Tuple{TrackerResult, typeof(E.segment)}
        qd_seg_T = seg_T
    end
    return (r_b, seg_T, qd_seg_T, qd_radii_left)
end

# Replay from `(x_in, r_e)` with blowup pause hook so chart switching can resolve it at clean
# scale. Returns `(endgame_result_or_nothing, path_result_or_nothing)`.
@native_nospecializeinfer @noinline function _replay_chart_blowup!(
        E::Endgame, @nospecialize(x_in::AbstractVector), r_e::Float64,
        blowup_thresh::Float64; return_seed_on_fail::Bool = false
    )
    r_bl = _confirm_segment!(E, x_in, r_e, false, E.σ, blowup_thresh, E.confirm.options.max_dd_steps)
    if r_bl isa TrackState
        seed_R = EndgameResult(:at_infinity, copy(r_bl.x), 1, Inf, NaN, r_e * r_bl.r, E.steps)
        out = try_chart_confirm!(E, r_bl, r_e, seed_R, E.steps)
        return (out !== nothing ? out : (return_seed_on_fail ? seed_R : nothing), nothing)
    end
    (nothing, r_bl)
end

@native_nospecializeinfer @noinline function cauchy_endgame(
        E::Endgame, x::Vector{ComplexF64}, ρ_in::Real;
        ray_cs::Vector{Float64} = Float64[],
        ray_xs::Vector{Vector{ComplexF64}} = Vector{ComplexF64}[],
        @nospecialize(ray_xs_ext::Union{Nothing, Vector{ExtPoint}, Vector{Any}} = nothing)
    )
    o = E.options
    ρ = Float64(ρ_in)
    ray_idx = 0
    x_ext = nothing
    if !isempty(ray_cs) && abs(ray_cs[1] - ρ) ≤ 4 * eps(ρ)
        ray_idx = _cauchy_ray_start_index(E, ray_cs, ray_xs)
        ρ = ray_cs[ray_idx]
        x = copy(ray_xs[ray_idx])
        ray_xs_ext !== nothing && ray_idx ≤ length(ray_xs_ext) && ρ ≥ 1.0e-3 && (x_ext = ray_xs_ext[ray_idx])
    end
    prev = nothing
    prev_loop = nothing # (xs_dd, c_dxs_dd, m, derivs_ok) for consistent re-projection on patch switch
    a_patch = E.a
    m_prev = 0
    best = (Inf, ComplexDF64[], 1, ρ)
    poles = Float64[]
    norms = Float64[]
    pole = nothing
    nstable = k = consec_unclosed = 0
    x_ok = copy(x)
    x_ok_ext = x_ext
    ρ_ok = ρ
    has_ok = false
    bisect_left = 3
    qd_radii_left = 8
    seg_T = E.segment
    qd_seg_T = nothing
    allow_qd_retry = o.allow_cauchy_qd && _can_extend(E)
    while ρ ≥ o.min_radius && k < MAX_LOOP_RADII &&
            consec_unclosed < o.max_unclosed_radii && E.cost_units < o.max_total_cost
        k += 1
        m, xs, xs_dd, c_dxs_dd, derivs_ok = cauchy_loops_hermite!(E, x, ρ; seg_T, x_ext)
        # Never keep QD sticky across further radii once a bisected radius finishes
        used_qd_here = seg_T !== E.segment
        seg_T = E.segment
        if m > 0
            x_ok = copy(x)
            x_ok_ext = x_ext
            ρ_ok = ρ
            has_ok = true
            bisect_left = 2
            consec_unclosed = 0
            push!(poles, pole_fraction([y ./ E.σ for y in xs]))
            M_ρ = maximum(y -> maximum(i -> abs(y[i]) / E.σ[i], eachindex(y)), xs)
            push!(norms, M_ρ)
            N = length(xs)
            nZ = length(E.σ) + 1
            if any(xj -> _patch_cancelled(a_patch, xj), xs_dd)
                a_patch = _safe_patch(E, sum(xs) ./ N)
                best = (Inf, ComplexDF64[], 1, ρ)
                nstable = 0
                if prev_loop !== nothing
                    pxs_dd, pcdxs_dd, pm, pdok = prev_loop
                    _, prev, _ = _cauchy_loop_means(E, pxs_dd, pcdxs_dd, pm, a_patch, pdok)
                end
            end
            Z_plain, Z_herm, Zs_f64 = _cauchy_loop_means(
                E, xs_dd, c_dxs_dd, m, a_patch,
                derivs_ok; collect_f64 = true
            )
            used_herm = false
            Zc = if derivs_ok
                if reldiff(Z_herm, Z_plain) > 1.0e-12 &&
                        Float64(abs(Z_plain[1])) > 1.0e-6 * Float64(maximum(abs, Z_plain)) &&
                        residual_ratio(E, affine(E, Z_plain)) < 0.1 * residual_ratio(E, affine(E, Z_herm))
                    Z_plain
                else
                    used_herm = true
                    Z_herm
                end
            else
                Z_plain
            end
            prev_loop = (xs_dd, c_dxs_dd, m, used_herm)
            zone = pole_fraction(Zs_f64) < ZONE_POLE_FRACTION
            if prev !== nothing && m == m_prev
                d = reldiff(Zc, prev)
                nstable += 1
                zone || (nstable = 0)
                # a finite estimate that is no zero (merged sheets, #574: m = 4 with
                # d = 1e-16 down to r = 2e-11, the 3-cycle from 6e-12) is never the best
                d < best[1] && nstable ≥ 2 && !junk(E, Zc, d) && (best = (d, Zc, m, ρ))
                if zone && d < o.tol
                    R = classify(E, Zc, m, d, ρ, x)
                    # after a deferred pole the samples may predate the paths' motion (#414:
                    # they move at r ≈ 1e-31; at 1e-4 pairs of paths to regular zeros at
                    # 1e15 and 1e18 wind as a 2-cycle at |x| ≈ 1, residual 1e-8 relative):
                    # the confirmation decides
                    pole === nothing || (E.suspect = true)
                    R.kind === :failed || return R
                end
                if looks_regular(Zc, m, d)
                    f = finish_attempt(E, x, ρ)
                    f === nothing || return f
                end
                # dominant negative modes at two radii in a row AND actual scaled norm growth
                # as ρ shrinks: a pole at c = 0 (infinity), not a bounded loop enclosing a
                # nearby finite branch point / perturbation (e.g. Zeng empirical Ex. 1).
                if length(poles) ≥ 2 && poles[end] > 1 && poles[end - 1] > 1 &&
                        norms[end] > 1.05 * norms[end - 1] && norms[end] > 1.05 * norms[1]
                    pole = EndgameResult(:at_infinity, copy(x), m, d, NaN, ρ, E.steps)
                    zone && (E.suspect = true; return pole)
                end
            end
            m != m_prev && (nstable = 0)
            prev, m_prev = Zc, m
        elseif m < 0
            # Loop tracking failed at ρ: on smooth m=1 high-multiplicity roots that hit the
            # DD cancellation wall at moderate ρ ≥ 1e-3 (e.g. Bethe ansatz at u = ±1), try
            # one non-sticky bounded QD pass at ρ first, then bisect halfway in log-space.
            # Skip for m_prev > 1 or tiny ρ < 1e-3 (shattered empirical clusters like Zeng).
            if allow_qd_retry && !used_qd_here && qd_radii_left > 0 && ρ ≥ 1.0e-3 &&
                    has_ok && m_prev == 1
                qd_radii_left -= 1
                seg_T = qd_seg_T = @cold _qd_segment!(E, qd_seg_T)
                continue
            elseif has_ok && m_prev == 1 && ρ ≥ 1.0e-3 && bisect_left > 0
                ρ_mid = sqrt(ρ_ok * ρ)
                bisect_left -= 1
                ray_idx = 0
                r_b, seg_T, qd_seg_T, qd_radii_left = _cauchy_radial_step_qd!(
                    E, x_ok, ρ_ok, ρ_mid,
                    x_ok_ext, allow_qd_retry, qd_seg_T, qd_radii_left
                )
                if is_success(r_b)
                    x, x_ext, ρ = r_b.x, r_b.x_ext, ρ_mid
                    continue
                end
                seg_T = E.segment
            end
            break
        else
            consec_unclosed += 1
        end
        step_k = consec_unclosed ≥ 2 ? 2 : 1
        ρ_next = step_k == 2 ? ρ * o.sample_ratio * o.sample_ratio : ρ * o.sample_ratio
        if ray_idx > 0 && ray_idx + step_k ≤ length(ray_cs) &&
                abs(ray_cs[ray_idx + step_k] - ρ_next) ≤ 8 * eps(ρ_next)
            ray_idx += step_k
            x = copy(ray_xs[ray_idx])
            x_ext = (ray_xs_ext !== nothing && ray_idx ≤ length(ray_xs_ext) && ρ_next ≥ 1.0e-3) ? ray_xs_ext[ray_idx] : nothing
            ρ = ρ_next
        else
            ray_idx = 0
            r = seg!(E, E.segment, x, ρ, ρ_next, x_ext)
            if !is_success(r) && has_ok && m_prev == 1 && ρ ≥ 1.0e-3 && bisect_left > 0
                ρ_try = ρ_next
                advanced = false
                while bisect_left > 0
                    ρ_mid = sqrt(ρ * ρ_try)
                    bisect_left -= 1
                    r_b, seg_T, qd_seg_T, qd_radii_left = _cauchy_radial_step_qd!(
                        E, x, ρ, ρ_mid,
                        x_ext, allow_qd_retry, qd_seg_T, qd_radii_left
                    )
                    if is_success(r_b)
                        x, x_ext, ρ = r_b.x, r_b.x_ext, ρ_mid
                        advanced = true
                        break
                    end
                    seg_T = E.segment
                    ρ_try = ρ_mid
                end
                advanced || break
            elseif is_success(r)
                x = r.x
                x_ext = ρ_next ≥ 1.0e-3 ? r.x_ext : nothing
                ρ = ρ_next
            else
                break
            end
        end
    end
    d, Zc, mb, ρb = best
    if d < BEST_AGREEMENT
        R = classify(E, Zc, mb, d, ρb, x)
        pole === nothing || (E.suspect = true)
        R.kind === :failed || return R
    end
    if pole !== nothing
        E.suspect = true
        return with_fields(pole; steps = E.steps)
    end
    EndgameResult(:failed, copy(x), mb, d, NaN, ρ, E.steps)
end

"""
    rewind(E::Endgame, x, r_e, R::EndgameResult, k) -> EndgameResult

The singular verdict `R` of a path from the boundary point `x` (remaining time `r_e`)
in a cluster of `k` paths whose windings are not complete cycles. Sheets of a cycle and
of nearby zeros can merge into one larger cycle down to a small radius (#574: a 3-cycle
and a regular zero 7e-4 apart wind as a 4-cycle down to r ≈ 1e-10, as 3 and 1 from
1e-12 on), so the estimate of `R` came from the merged cycle. Cauchy loops at radii
`r_e`/10, `r_e`/100, … down to `min_radius`: a winding m > 1 that divides `k` at two
successive radii gives the verdict (the last loop mean as the endpoint, the agreement of
the two means as its accuracy); otherwise `R`.
"""
@native_nospecializeinfer @noinline function rewind(E::Endgame, @nospecialize(x::AbstractVector), r_e::Real, R::EndgameResult, k::Int)
    o = E.options
    ρ = r_e
    y, c = Vector{ComplexF64}(x), r_e
    m_prev, x_prev = 0, y
    unclosed = 0
    while (ρ /= REWIND_RATIO) ≥ o.min_radius
        E.cost_units ≥ o.max_total_cost && break
        r = seg!(E, E.segment, y, c, ρ)
        is_success(r) || break
        y, c = r.x, ρ
        m, xs, xs_dd, c_dxs_dd, derivs_ok = cauchy_loops_hermite!(E, y, ρ)
        if m > 0
            unclosed = 0
            _, x_dd_est, _ = _cauchy_loop_means(E, xs_dd, c_dxs_dd, m, nothing, derivs_ok)
            x̂ = ComplexF64.(x_dd_est)
            diff = sigma_reldiff(x̂, x_prev, E.σ)
            m > 1 && m == m_prev && k % m == 0 &&
                return EndgameResult(:singular, x̂, m, diff, R.cond, ρ, R.steps + E.steps)
            # Converged winding-1 loop can never yield m > 1 dividing k: stop early
            m == 1 && m_prev == 1 && diff < 1.0e-10 && break
            m_prev, x_prev = m, x̂
        else
            m_prev = m
            unclosed += 1
            unclosed ≥ o.max_unclosed_radii && break
        end
    end
    R
end

@native_nospecializeinfer @noinline function _regular_only_result(
        E::Endgame, @nospecialize(x_in::AbstractVector), x::Vector{ComplexF64},
        r_e::Float64, res::TrackerResult, allow_endgame_detour::Bool; check_reg::Bool = true,
        confirm_valid::Bool = true
    )
    o = E.options
    use_chart = _has_charts(E)
    blowup_σ = use_chart ? E.σ : nothing
    blowup_thresh = use_chart ? o.chart_blowup_thresh : Inf
    if check_reg && o.confirm !== :none && _is_straight_reanchor_candidate(res)
        recovered = _restart_finish!(E, res, r_e)
        recovered === nothing || return recovered
    end
    if is_success(res)
        if check_reg
            f = regular_finish(E, res, E.confirm)
            f === nothing || return f
        end
        ch = _try_chart_certify_huge_endpoint(
            E, res.x, E.steps;
            prove_boundary = false, return_inf = true
        )
        ch === nothing || return ch
        if _has_certsys(E) && all(isfinite, res.x) &&
                (!isfinite(res.accuracy) || res.accuracy < 1.0e-5) &&
                residual_ratio(E, res.x) < 1.0e-6
            _, q_t = target_system_and_params(E.homotopy)
            if _try_certify_regular!(E, res.x, q_t; level = :full, max_precision = 512) === :certified
                return EndgameResult(
                    :regular, copy(E.last_cert.solution), 1, 0.0, NaN,
                    0.0, E.steps, :success
                )
            end
        end
        rp = _try_rational_pole_result(E, res, r_e, 1, E.steps; thresh = 1.0e-4)
        rp === nothing || return with_fields(rp; radius = 0.0)
        return EndgameResult(:singular, copy(res.x), 1, res.accuracy, Inf, 0.0, E.steps, :regular_drop)
    end
    # Failed to reach t = 1: first check blowup -> chart rescue / infinity classification
    if use_chart && all(isfinite, res.x) && _above_scale(res.x, E.σ, 100.0)
        out_bl, r_bl = _replay_chart_blowup!(E, x_in, r_e, blowup_thresh; return_seed_on_fail = true)
        out_bl === nothing || return out_bl
        if is_success(r_bl)
            f = regular_finish(E, r_bl, E.confirm)
            f === nothing || return f
        end
        res = r_bl
        confirm_valid = true
    end
    # Rational denominator pole or diverging rational infinity drop (BEFORE QD escalation!)
    if !_polynomial_target(E) && all(isfinite, res.x) &&
            res.status in (:step_size_too_small, :max_steps)
        rp = _try_rational_pole_result(E, res, r_e, 1, E.steps; thresh = 1.0e-4)
        rp === nothing || return rp
        is_ext_in = x_in isa AbstractVector{ComplexDF64} || x_in isa AbstractVector{ComplexQD}
        if !is_ext_in && res.t > 0.5
            r_rem = max(0.0, 1.0 - res.t)
            if (
                    res.reason === :divisor_blowup &&
                        _above_scale(res.x, E.σ, 1.0e5)
                ) ||
                    (
                    confirm_valid && r_rem > 0.0 &&
                        _hit_diverging_blowup(E.confirm, res.x, r_rem, E.σ, 1.0e5)
                ) ||
                    (
                    _above_scale(res.x, E.σ, 1.0e6) &&
                        residual_ratio(E, res.x) > 1.0e-4
                )
                return EndgameResult(
                    :at_infinity, copy(res.x), 1, NaN, NaN,
                    Float64(r_e) * max(0.0, 1.0 - res.t), E.steps, :projective_infinity
                )
            end
        end
    end
    seed_fail = EndgameResult(
        :failed, copy(res.x), 1, res.accuracy, NaN,
        Float64(r_e) * max(0.0, 1.0 - res.t), E.steps, res.status
    )
    # Bounded stall at a finite zero of F(x; q) = 0 -> drop as singular without burning QD
    fb = _singular_residual_fallback(E, res, seed_fail, E.steps)
    fb === nothing || return fb
    # Only escalate to QD rescue if the path entered in extended precision or reached a
    # genuinely huge regular-candidate coordinate (never run 12 complex QD doglegs on a
    # diverging F64 rational blowup in `:regular`).
    allow_qd_detour = allow_endgame_detour &&
        (
        _polynomial_target(E) || x_in isa AbstractVector{ComplexDF64} ||
            x_in isa AbstractVector{ComplexQD}
    )
    qd_res = @cold _try_qd_confirm_failed_pos(
        E, x_in, r_e, seed_fail, res, E.steps,
        allow_qd_detour
    )::Union{Nothing, EndgameResult}
    qd_res === nothing || return qd_res
    seed_fail
end

@native_nospecializeinfer @noinline function _regular_handle_pause!(
        E::Endgame, @nospecialize(x_in::AbstractVector), x::Vector{ComplexF64},
        r_e::Float64, st::TrackState, blowup_σ::Union{Nothing, Vector{Float64}}, blowup_thresh::Float64,
        allow_endgame_detour::Bool; allow_second_pause::Bool = true
    )
    o = E.options
    use_chart = _has_charts(E)
    hit_blowup = blowup_σ !== nothing && (
        !all(isfinite, st.x) ||
            any(j -> abs(st.x[j]) ≥ blowup_thresh * blowup_σ[j], eachindex(blowup_σ))
    )
    if hit_blowup
        seed_R = EndgameResult(
            :at_infinity, copy(st.x), 1, Inf, NaN,
            Float64(r_e) * st.r, E.steps, :projective_infinity
        )
        if use_chart
            out = try_chart_confirm!(E, st, r_e, seed_R, E.steps)
            out === nothing || return out
        end
        return seed_R
    end
    # Paused at the regular DD checkpoint: drop bounded singular crawls near t = 1 early
    # (after verifying via check_regular + DD polish + scale-invariant DD homogeneous
    # contraction that the point is genuinely singular and not a tightly-clustered regular zero).
    if st.r < 1.0e-2 && all(isfinite, st.x) &&
            all(j -> abs(st.x[j]) ≤ 100.0 * E.σ[j], eachindex(E.σ))
        rr = residual_ratio(E, st.x)
        if rr < 1.0e-4
            ok_r, y_r, acc_r, κ_r = check_regular(E, st.x; max_cert_precision = 512)
            ok_r && sigma_reldist(y_r, st.x, E.σ) ≤ 1.0e-2 &&
                return EndgameResult(:regular, y_r, 1, acc_r, κ_r, 0.0, E.steps, :success)
            if _can_extend(E) && _has_certsys(E)
                if _dd_linear_singular_check!(E, st.x)
                    return EndgameResult(
                        :singular, copy(st.x), 1, rr, Inf,
                        Float64(r_e) * st.r, E.steps, :regular_drop
                    )
                end
                res_dd, xd = _try_dd_polish_regular!(E, st.x, E.steps, :success)
                res_dd === nothing || return res_dd
                if xd !== nothing && _dd_linear_singular_check!(E, xd)
                    return EndgameResult(
                        :singular, copy(st.x), 1, rr, Inf,
                        Float64(r_e) * st.r, E.steps, :regular_drop
                    )
                end
            end
            if st.r < 1.0e-12 && rr < 1.0e-10 && (!isfinite(κ_r) || κ_r > 1.0e12)
                return EndgameResult(
                    :singular, copy(st.x), 1, rr, Inf,
                    Float64(r_e) * st.r, E.steps, :regular_drop
                )
            end
        end
    end
    # Still progressing mid-path or on a pinched/large regular branch: if still far from
    # t = 1 at the first checkpoint, allow one second checkpoint at 90 DD steps (catches
    # slower high-multiplicity crawls like cyclic9) before granting the full DD budget.
    if _path_steps(st) ≥ o.confirm_budget
        x_ext_max = _copy_extended_point(E.confirm)
        chk_t = isfinite(st.chk_t2) ? st.chk_t2 : st.chk_t1
        chk_x = isfinite(st.chk_t2) ? copy(st.chk_x2) :
            isfinite(st.chk_t1) ? copy(st.chk_x1) : nothing
        res_max = TrackerResult(
            :max_steps, copy(st.x), 1.0 - st.r, NaN,
            st.accepted, st.rejected, st.factorizations, st.solves,
            x_ext_max, :budget_progressing, st.cost_units, chk_t, chk_x
        )
        return _regular_only_result(
            E, x_in, x, r_e, res_max, allow_endgame_detour;
            check_reg = true, confirm_valid = true
        )
    end
    next_dd = (allow_second_pause && st.r ≥ 1.0e-2 && st.dd_steps < 90) ?
        min(E.confirm.options.max_dd_steps, 90) : E.confirm.options.max_dd_steps
    res2 = _confirm_segment!(
        E, st, r_e, next_dd < E.confirm.options.max_dd_steps,
        blowup_σ, blowup_thresh, next_dd
    )
    if res2 isa TrackState
        if next_dd < E.confirm.options.max_dd_steps
            return _regular_handle_pause!(
                E, x_in, x, r_e, res2, blowup_σ, blowup_thresh,
                allow_endgame_detour; allow_second_pause = false
            )
        end
        seed_R = EndgameResult(
            :at_infinity, copy(res2.x), 1, Inf, NaN,
            Float64(r_e) * res2.r, E.steps, :projective_infinity
        )
        if use_chart
            out = try_chart_confirm!(E, res2, r_e, seed_R, E.steps)
            out === nothing || return out
        end
        return seed_R
    end
    _regular_only_result(E, x_in, x, r_e, res2, allow_endgame_detour; check_reg = true)
end

# Keep the mutable prefix and result bindings out of the comparison closures.
# Otherwise Julia boxes them and loses the path and endpoint types.
_above_scale(x, σ, factor) = any(j -> abs(x[j]) > factor * σ[j], eachindex(σ))
_within_scale(x, σ, factor) = all(j -> abs(x[j]) ≤ factor * σ[j], eachindex(σ))

# For isolated targets, test a stable finite limit for regularity before
# dropping it as a point on a positive-dimensional component.
function _check_positive_dimensional_ray(E, R, cs, xs)
    failed = R.kind === :failed
    y = if failed && length(xs) ≥ 2 && all(isfinite, xs[end]) &&
            _within_scale(xs[end], E.σ, 100.0) && sigma_reldist(xs[end], xs[end - 1], E.σ) < 1.0e-4
        xs[end]
    elseif R.kind === :singular && R.winding == 1 && all(isfinite, R.x) &&
            _within_scale(R.x, E.σ, 100.0)
        R.x
    else
        return nothing
    end
    rr = residual_ratio(E, y)
    rr < 1.0e-8 || return nothing
    ok, root, acc, κ = check_regular(E, y)
    ok && return EndgameResult(:regular, root, 1, acc, κ, 0.0, E.steps, :success)
    (@cold _probe_endgame_posdim(E, y))[1]::Bool || return nothing
    return EndgameResult(
        :singular, copy(y), 1, failed ? rr : R.accuracy, Inf,
        failed ? cs[end] : R.radius, E.steps, :positive_dim_drop
    )
end

_ray_size(x, σ) = all(isfinite, x) ? maximum(j -> abs(x[j]) / σ[j], eachindex(σ)) : Inf

# Cauchy loops cannot close on a diverging pole. For moderate growth,
# try a chart first and keep Cauchy as a fallback if confirmation fails.
function _series_fallback(E, R, xs)
    R.kind === :failed || return :none
    o = E.options
    if _has_charts(E) && !isempty(xs)
        first_size = _ray_size(first(xs), E.σ)
        last_size = _ray_size(last(xs), E.σ)
        limit = o.chart_blowup_thresh
        if !isfinite(last_size) || last_size > 10 * limit ||
                (last_size > limit && last_size > 1.5 * first_size)
            return :none
        elseif last_size > 100 && last_size > 50 * first_size
            return o.confirm === :none ? :none : :confirm_first
        end
    end
    return o.method === :auto && o.run_cauchy ? :cauchy : :none
end

function _needs_confirmation(E, R, defer_singular)
    E.suspect && return true
    R.kind === :singular && return !defer_singular && R.winding ≤ 1
    R.kind === :at_infinity || return true
    R.confirmation in (
        :certified_infinity, :singular_infinity, :chart_infinity,
        :rational_pole, :projective_infinity,
    ) && return false
    o = E.options
    reliable = R.winding > 1 && R.accuracy < 0.1 && o.confirm_budget ≥ o.finish_budget &&
        (
        (!_polynomial_target(E) && R.accuracy < 1.0e-8) ||
            _within_scale(R.x, E.σ, o.chart_blowup_thresh)
    )
    return !reliable
end

@native_nospecializeinfer @noinline function _endgame_regular_only!(
        E::Endgame, @nospecialize(x_in::AbstractVector), x::Vector{ComplexF64}, r_e::Float64,
        @nospecialize(prefix), confirm_valid::Bool, allow_endgame_detour::Bool
    )::EndgameResult
    prefix isa TrackerResult && return _regular_only_result(
        E, x_in, x, r_e, prefix,
        allow_endgame_detour; check_reg = false, confirm_valid
    )
    o = E.options
    use_chart = _has_charts(E)
    is_ext_in = x_in isa AbstractVector{ComplexDF64} || x_in isa AbstractVector{ComplexQD}
    blowup_σ = (use_chart || (!is_ext_in && !_polynomial_target(E))) ? E.σ : nothing
    blowup_thresh = blowup_σ === nothing ? Inf : (use_chart ? o.chart_blowup_thresh : 1.0e12)
    reg_dd_pause = min(E.confirm.options.max_dd_steps, 45)
    start = prefix isa TrackState ? prefix : x_in
    res = _confirm_segment!(E, start, r_e, true, blowup_σ, blowup_thresh, reg_dd_pause)
    if res isa TrackState
        return _regular_handle_pause!(
            E, x_in, x, r_e, res, blowup_σ, blowup_thresh,
            allow_endgame_detour
        )
    end
    return _regular_only_result(E, x_in, x, r_e, res, allow_endgame_detour; check_reg = true)
end

@native_nospecializeinfer @noinline _cauchy_endgame_cold(
    E::Endgame, x::Vector{ComplexF64}, r_e::Float64
)::EndgameResult = cauchy_endgame(E, x, r_e)

@native_nospecializeinfer @noinline _cauchy_endgame_ray_cold(
    E::Endgame, x::Vector{ComplexF64}, r_e::Float64,
    ray_cs::Vector{Float64}, ray_xs::Vector{Vector{ComplexF64}}, ray_xs_ext::Vector{ExtPoint}
)::EndgameResult = cauchy_endgame(E, x, r_e; ray_cs, ray_xs, ray_xs_ext)

@native_nospecializeinfer @noinline _power_series_endgame_cold(
    E::Endgame, x::Vector{ComplexF64}, r_e::Float64,
    ray_cs::Vector{Float64}, ray_xs::Vector{Vector{ComplexF64}}, ray_xs_ext::Vector{ExtPoint}
)::EndgameResult = power_series_endgame(E, x, r_e; ray_cs, ray_xs, ray_xs_ext)

@native_nospecializeinfer @noinline function _endgame_nonregular!(
        E::Endgame,
        @nospecialize(x_in::AbstractVector), x::Vector{ComplexF64}, r_e::Float64,
        @nospecialize(prefix), confirm_valid::Bool, defer_singular::Bool,
        allow_endgame_detour::Bool
    )::EndgameResult
    o = E.options
    if prefix isa TrackerResult
        if o.confirm !== :none && _is_straight_reanchor_candidate(prefix)
            recovered = @cold _restart_finish!(E, prefix, r_e)::Union{Nothing, EndgameResult}
            recovered === nothing || return recovered
        end
        if o.method === :auto && o.confirm !== :none && _has_charts(E) &&
                all(isfinite, prefix.x) && _above_scale(prefix.x, E.σ, 100.0)
            out_bl, _ = @cold _replay_chart_blowup!(E, x_in, r_e, CHART_BLOWUP_THRESH)::Tuple{Union{Nothing, EndgameResult}, Union{Nothing, TrackerResult}}
            out_bl === nothing || return out_bl
        end
        if o.method === :auto && prefix.t > 1.0 - 1.0e-4
            rp = @cold _try_rational_pole_result(E, prefix, r_e, 1, E.steps)::Union{Nothing, EndgameResult}
            rp === nothing || return rp
        end
    elseif prefix isa TrackState
        if o.method === :auto && o.confirm !== :none && _has_charts(E) &&
                prefix.r > 0.0 && _hit_diverging_blowup(
                E.confirm, prefix.x,
                prefix.r, E.σ, CHART_BLOWUP_THRESH
            )
            seed_R = EndgameResult(
                :at_infinity, copy(prefix.x), 1, Inf, NaN,
                Float64(r_e) * prefix.r, E.steps
            )
            out = @cold try_chart_confirm!(E, prefix, r_e, seed_R, E.steps)::Union{Nothing, EndgameResult}
            out === nothing || return out
            # A second search from the boundary is reserved for full confirmation.
            if o.confirm === :all && _above_scale(prefix.x, E.σ, 10.0 * CHART_BLOWUP_THRESH)
                out2, _ = @cold _replay_chart_blowup!(E, x, r_e, CHART_BLOWUP_THRESH)::Tuple{Union{Nothing, EndgameResult}, Union{Nothing, TrackerResult}}
                out2 === nothing || return out2
                prefix = nothing
            end
        end
        # On non-polynomial (rational) systems, check live denominator collapse with path
        # valuation v(D_k) = Re(c * Ḋ_k / D_k) > +0.15 right after the Stage 3A prefix.
        if o.method === :auto && !_polynomial_target(E) && prefix isa TrackState &&
                all(isfinite, prefix.x) && prefix.r > 0.0
            c_now = Float64(r_e) * prefix.r
            inv_re = inv(Float64(r_e))
            dx_dc = E.y2buf
            @inbounds for j in eachindex(dx_dc)
                dx_dc[j] = -_tracker_tangent_j(E.confirm, j) * inv_re
            end
            if @cold is_rational_denom_collapse(E, prefix.x; dx_dc, c = c_now, thresh = 1.0e-4)::Bool
                return EndgameResult(
                    :at_infinity, copy(prefix.x), 1, NaN, NaN,
                    c_now, E.steps, :rational_pole
                )
            end
        end
    end
    # Regular-only mode (`!o.run_puiseux && !o.run_cauchy`, i.e. `targets = :regular`):
    # skip Puiseux and Cauchy endgames completely; only allow a bounded regular finish /
    # chart rescue so huge or tightly-clustered regular roots are NEVER lost while singular
    # and diverging paths drop immediately.
    if !o.run_puiseux && !o.run_cauchy
        return @cold _endgame_regular_only!(
            E, x_in, x, r_e, prefix, confirm_valid, allow_endgame_detour
        )::EndgameResult
    end
    R = if o.method === :cauchy || !o.run_puiseux
        @cold _cauchy_endgame_cold(E, x, r_e)::EndgameResult
    else
        ray_cs = Float64[]
        ray_xs = Vector{ComplexF64}[]
        ray_xs_ext = ExtPoint[]
        R = @cold _power_series_endgame_cold(E, x, r_e, ray_cs, ray_xs, ray_xs_ext)::EndgameResult
        if _is_symbolic_endgame(E) && o.drop_positive_dim && _polynomial_target(E)
            result = @cold _check_positive_dimensional_ray(E, R, ray_cs, ray_xs)::Union{Nothing, EndgameResult}
            result === nothing || return result
        end
        fallback = _series_fallback(E, R, ray_xs)
        if fallback === :cauchy
            @endgame_route E series_to_cauchy
            @cold _cauchy_endgame_ray_cold(E, x, r_e, ray_cs, ray_xs, ray_xs_ext)::EndgameResult
        elseif fallback === :confirm_first
            R_try = @cold _confirm_impl(
                E, x_in, r_e, with_fields(R; steps = E.steps), prefix,
                allow_endgame_detour
            )::EndgameResult
            prefix = nothing
            if R_try.kind === :failed && o.method === :auto && o.run_cauchy
                R_c = @cold _cauchy_endgame_ray_cold(E, x, r_e, ray_cs, ray_xs, ray_xs_ext)::EndgameResult
                R_c.kind === :failed ? (return with_fields(R_c; steps = E.steps)) : R_c
            else
                return R_try
            end
        else
            R
        end
    end
    o.confirm === :none && return R
    R = with_fields(R; steps = E.steps)
    _needs_confirmation(E, R, defer_singular) || return R
    if o.confirm === :finite && R.kind === :at_infinity && R.confirmation === :none
        return with_fields(R; confirmation = :unconfirmed_infinity)
    end
    return @cold _confirm_impl(E, x_in, r_e, R, prefix, allow_endgame_detour)::EndgameResult
end

_can_resume_finish(o) = o.confirm !== :none && o.finish_budget ≤ o.confirm_budget

# The first part of the endgame runs on the confirmation tracker. The same
# pause criteria apply whether the path starts in a scalar or a batch.
function _finish_limits(E, extended::Bool)
    max_dd = E.confirm.options.max_dd_steps
    dd_cap = extended ? max_dd : min(FINISH_DD_LIMIT, max_dd)
    watch = E.options.method === :auto && !extended
    return (watch ? E.σ : nothing, watch ? FINISH_BLOWUP_THRESH : Inf, dd_cap)
end

# Only track_endgame can hand off the factors directly. Separate calls
# and batch lanes do not own the last Newton step on E.tracker.
struct _BoundaryStart
    state::TrackState
end

function _boundary_start!(E::Endgame, r::TrackerResult)
    B, T, H = E.tracker, E.confirm, E.homotopy
    H_raw = unwrap_homotopy(H)
    c = E.options.boundary
    # A chord solve can leave the Jacobian at an earlier iterate.
    # The DD residual buffer records the input to the last full Newton step.
    _can_resume_finish(E.options) && E.options.max_total_cost > 0 && 0 < c < 1 &&
        H === B.homotopy === T.homotopy &&
        (H_raw isa ParameterHomotopy || H_raw isa AbstractSubspaceHomotopy) &&
        B.current === r && is_success(r) && r.x_ext === nothing &&
        segment_endpoints(B.seg) == (1, c) && r.accuracy <= B.options.newton_tol &&
        B.rung[] == F64_DD_RESIDUAL && B.options.final_newton > 0 &&
        length(r.x) < CHORD_CORRECT_MIN_N && initial_rung(T.options) == F64 &&
        B.LU isa SolverLU && T.LU isa SolverLU && B.LU.tag == T.LU.tag == LU_SPLIT &&
        LinearAlgebra.issuccess(B.LU) || return :compute
    buf = B.dd_res[]
    buf !== nothing && all(i -> isequal(ComplexF64(buf.x[i]), r.x[i]), eachindex(r.x)) ||
        return :compute
    set_segment!(T.seg, H, c, 0.0)
    if H_raw isa ParameterHomotopy
        set_remaining!(T.seg, H, 1.0)
        isequal(
            (unwrap_segment(T.seg)::SegmentState).pt,
            (unwrap_segment(B.seg)::SegmentState).pt
        ) || return :compute
    else
        st_c = unwrap_segment(T.seg)::ChordSegment
        sb_c = unwrap_segment(B.seg)::ChordSegment
        isequal(st_c.c, sb_c.c) && isequal(st_c.omc, sb_c.omc) ||
            return :compute
    end
    # Keep the new segment independent. A paused finish needs its own
    # factors while the boundary tracker takes derivative samples.
    src, dst = B.LU.split, T.LU.split
    (src.use_lapack || dst.use_lapack) && return :compute
    copyto!(T.U, B.U)
    copyto!(dst.re, src.re)
    copyto!(dst.im, src.im)
    copyto!(dst.ipiv, src.ipiv)
    copyto!(dst.inv_re, src.inv_re)
    copyto!(dst.inv_im, src.inv_im)
    dst.nonsingular[] = true
    # Recreate the first Float64 correction used by the remainder test.
    # The boundary correction itself used a DD residual.
    LinearAlgebra.ldiv!(T.Δx, T.LU, B.ẋ)
    all(isfinite, T.Δx) || return :compute
    st = reset_track_state!(T.scratch_st, r.x, T.options)
    st.solves = 1
    fill!(T.M, 0.0)
    T.rung[] = F64
    update_weights!(T, st.x)
    # The new chord has a different time scale. Rebuild the derivatives,
    # trust region and step proposal, then apply the usual branch checks.
    taylor_coefficients!(T, st.x, st.r, st) || return :compute
    return _BoundaryStart(st)
end

"""
    endgame(E::Endgame, x, r_e = E.options.boundary; defer_singular = false) -> EndgameResult

Endgame from the point `x` of a path at remaining time `r_e` (see [`EndgameOptions`](@ref)).
With `defer_singular`, a singular verdict the endgame does not doubt is returned without
the confirmation (`solve` confirms it if its cluster is not complete).
"""
@native_nospecializeinfer function endgame(
        E::Endgame, @nospecialize(x_arg::AbstractVector), r_e_in::Real = E.options.boundary;
        defer_singular::Bool = false, @nospecialize(prefix_in = :compute),
        skip_regular_finish::Bool = false, allow_endgame_detour::Bool = true
    )
    r_e = Float64(r_e_in)
    E.valuation = nothing
    E.steps = 0
    E.cost_units = 0
    E.suspect = false
    E.last_cert = nothing
    x_in = x_arg
    x = Vector{ComplexF64}(x_arg)
    o = E.options
    iszero(o.max_total_cost) &&
        return EndgameResult(:failed, x, 0, Inf, NaN, r_e, 0, :budget_exhausted)
    # Run the finish prefix on the otherwise idle confirmation tracker. Sampling uses
    # E.finish for its own probes, so this tracker keeps its own SegmentState and can
    # later resume the identical chord without touching E.homotopy.
    prefix = if prefix_in isa _BoundaryStart
        drive_line(E.confirm, prefix_in.state, o.finish_budget, true, _finish_limits(E, false)...)
    elseif prefix_in !== :compute
        prefix_in::Union{Nothing, TrackerResult, TrackState}
    elseif _can_resume_finish(o)
        set_segment!(E.confirm.seg, E.homotopy, r_e, 0.0)
        extended = x_in isa AbstractVector{ComplexDF64} || x_in isa AbstractVector{ComplexQD}
        track_line(E.confirm, x_in, o.finish_budget, true, _finish_limits(E, extended)...)
    else
        nothing
    end
    if prefix === nothing
        f = finish_attempt(E, x_in, r_e)
        f === nothing || return f
    else
        E.steps += _path_steps(prefix)
        if prefix isa TrackerResult && !skip_regular_finish
            f = regular_finish(E, prefix, E.confirm)
            if f !== nothing
                @endgame_route E finish
                return f
            end
        end
    end
    # A completed batch lane no longer owns the confirmation tracker's factors.
    confirm_valid = prefix_in === :compute || prefix_in isa _BoundaryStart
    return @cold _endgame_nonregular!(
        E, x_in, x, r_e, prefix, confirm_valid,
        defer_singular, allow_endgame_detour
    )::EndgameResult
end

"""
    track_endgame(E::Endgame, x₀) -> (TrackerResult, EndgameResult or nothing)

Track the start solution `x₀` to the boundary and run the endgame from there (`nothing`
if tracking to the boundary failed).
"""
@native_nospecializeinfer function track_endgame(E::Endgame, @nospecialize(x₀::AbstractVector))
    @static if WASM_BUILD
        E.routes = 0
    end
    r = track(E.tracker, x₀; to = E.options.boundary)
    is_success(r) || return (r, nothing)
    @endgame_route E boundary
    prefix_in = _is_symbolic_endgame(E) ? _boundary_start!(E, r) : :compute
    # Subsequent derivative probes use the same workspace as the boundary track.
    E.tracker.rung[] = initial_rung(E.tracker.options)
    x_ext = r.x_ext
    r_e = E.options.boundary
    result = if x_ext isa Vector{ComplexQD}
        endgame(E, x_ext, r_e; prefix_in)
    elseif x_ext isa Vector{ComplexDF64}
        endgame(E, x_ext, r_e; prefix_in)
    else
        endgame(E, r.x, r_e; prefix_in)
    end
    result.x === E.confirm.scratch_st.x && (result = with_fields(result; x = copy(result.x)))
    (r, result)
end
