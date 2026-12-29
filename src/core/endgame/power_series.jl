const PATCH_CANCEL_TOL = 1.0e-3

@inline function _patch_cancelled(a::Vector{ComplexF64}, x::AbstractVector)
    s = zero(ComplexF64)
    abssum = 1.0
    @inbounds for i in eachindex(x)
        t = a[i] * ComplexF64(x[i])
        s += t
        abssum += abs(t)
    end
    return abs(1.0 + s) < PATCH_CANCEL_TOL * abssum
end

# Deterministically construct a scale-invariant safe patch aligned constructively with `x`
# so 1 + a_safe·x = 1 + Σ |a_safe[i]·x[i]| ≥ 1 (zero spurious patch cancellation).
@noinline function _safe_patch(E::Endgame, x::AbstractVector)
    n = length(E.σ)
    a_safe = Vector{ComplexF64}(undef, n)
    @inbounds for i in 1:n
        mag = (1 + i / (2n)) / n / E.σ[i]
        xi = ComplexF64(x[i])
        axi = abs(xi)
        if axi > 0.0 && isfinite(axi)
            a_safe[i] = mag * (conj(xi) / axi)
        else
            a_safe[i] = E.a[i]
        end
    end
    return a_safe
end

# Z = (z₀, z₀ u) with u = x ./ σ and z₀ = 1 / (1 + a·x), and dZ/dc from ẋ = dx/dc.
# Dimensionless: |z₀| / ‖Z‖∞ = 1 / max(1, ‖x ./ σ‖∞), so the infinity test compares
# |xᵢ / σᵢ| with `infinity_threshold` (not the raw size of x).
function projective_dd(
        E::Endgame, x::AbstractVector{ComplexDF64},
        ẋ::AbstractVector{ComplexDF64}, a_patch::Vector{ComplexF64} = E.a
    )
    σ = E.σ
    s = zero(ComplexDF64)
    ds = zero(ComplexDF64)
    @inbounds for i in eachindex(x)
        ai = ComplexDF64(a_patch[i])
        s += ai * x[i]
        ds += ai * ẋ[i]
    end
    z₀ = inv(one(ComplexDF64) + s)
    dz₀ = -(z₀ * z₀) * ds
    n = length(x)
    Z = Vector{ComplexDF64}(undef, n + 1)
    dZ = Vector{ComplexDF64}(undef, n + 1)
    Z[1] = z₀
    dZ[1] = dz₀
    @inbounds for i in 1:n
        invσ = inv(Float64x2(σ[i]))
        Z[i + 1] = z₀ * x[i] * invσ
        dZ[i + 1] = (dz₀ * x[i] + z₀ * ẋ[i]) * invσ
    end
    return (Z, dZ)
end

# the affine point of a projective estimate (preserves DD ratio accuracy before rounding)
affine(E::Endgame, Z) =
    ComplexF64[ComplexF64(Z[i + 1] / Z[1]) * E.σ[i] for i in eachindex(E.σ)]

# Hermite interpolation of values X[k] and derivatives D[k] at nodes s[k], evaluated at s₀
# coordinatewise (divided differences with doubled nodes). Works in ComplexF64 or ComplexDF64.
function hermite(s, X, D, s₀)
    N = 2 * length(s)
    T = promote_type(eltype(X[1]), eltype(D[1]), typeof(s₀))
    z = [s[(j + 1) ÷ 2] for j in 1:N]
    out = Vector{T}(undef, length(X[1]))
    coef = Vector{T}(undef, N)
    @inbounds for i in eachindex(out)
        for j in 1:N
            coef[j] = X[(j + 1) ÷ 2][i]
        end
        for l in 1:(N - 1), j in N:-1:(l + 1)
            coef[j] = l == 1 && iseven(j) ? D[j ÷ 2][i] : (coef[j] - coef[j - 1]) / (z[j] - z[j - l])
        end
        v = coef[N]
        for j in (N - 1):-1:1
            v = coef[j] + (s₀ - z[j]) * v
        end
        out[i] = v
    end
    return out
end

function s_of_dd(c::Float64, m::Int)
    m == 1 && return Float64x2(c)
    c_dd = Float64x2(c)
    m == 2 && return sqrt(c_dd)
    s = Float64x2(c^(1 / m))
    inv_m = inv(Float64x2(m))
    # 2 Newton steps for s^m = c lift 53-bit seed to full 106-bit accuracy
    for _ in 1:2
        sm1 = s^(m - 1)
        s = s - (sm1 * s - c_dd) * inv_m / sm1
    end
    return s
end
function dds_dd(dZ::Vector{ComplexDF64}, c::Float64, m::Int, s::Float64x2)
    scale = (Float64x2(m) * Float64x2(c)) / s
    return ComplexDF64[dZ[i] * scale for i in eachindex(dZ)]
end

# For the winding test there are always two Hermite nodes. Use the same
# divided differences and nested evaluation as hermite, one coordinate at
# a time. This avoids allocating node, coefficient and prediction vectors.
function _winding_error!(
        work::Vector{ComplexDF64}, cs::Vector{Float64}, Zs::Vector{Vector{ComplexDF64}},
        dZs::Vector{Vector{ComplexDF64}}, j::Int, Δ::Int, μ::Int
    )
    a, b = j - 2 * Δ, j - Δ
    s₁, s₂, s = s_of_dd(cs[a], μ), s_of_dd(cs[b], μ), s_of_dd(cs[j], μ)
    h = s₂ - s₁
    t₁, t₂ = s - s₁, s - s₂
    f₁ = (Float64x2(μ) * Float64x2(cs[a])) / s₁
    f₂ = (Float64x2(μ) * Float64x2(cs[b])) / s₂
    x, y, z = Zs[a], Zs[b], Zs[j]
    dx, dy = dZs[a], dZs[b]
    @inbounds for i in eachindex(work, x, y, z, dx, dy)
        d₁, d₂ = dx[i] * f₁, dy[i] * f₂
        slope = (y[i] - x[i]) / h
        c₂ = (slope - d₁) / h
        c₃ = ((d₂ - slope) / h - c₂) / h
        pred = x[i] + t₁ * (d₁ + t₁ * (c₂ + t₂ * c₃))
        work[i] = pred - z[i]
    end
    return Float64(maximum(abs, work))
end

function _hermite_dd_eval(
        cs::Vector{Float64}, Xs::Vector{Vector{ComplexDF64}},
        dXs::Vector{Vector{ComplexDF64}}, idxs, μ::Int, s_target::Float64x2
    )
    s_nodes = Float64x2[s_of_dd(cs[i], μ) for i in idxs]
    D_nodes = [dds_dd(dXs[i], cs[i], μ, s_nodes[k]) for (k, i) in enumerate(idxs)]
    return hermite(s_nodes, [Xs[i] for i in idxs], D_nodes, s_target)
end
reldiff(a, b) = Float64(maximum(abs, a .- b) / max(maximum(abs, a), 1.0e-300))

# Adaptive radial stride for winding μ across `L` samples and `n_steps` intervals:
# Δk = clamp(cld(μ, 8), 1, (L - 1) ÷ n_steps) keeps λ^{Δk/μ} ∈ [0.70, 0.84] up to μ ≤ 128.
@inline _adaptive_stride(μ::Int, L::Int, n_steps::Int) =
    clamp(cld(μ, 8), 1, max(1, (L - 1) ÷ n_steps))

# Unified candidate proposer for high windings μ ∈ (WINDING_BASE, max_w]:
# Combines (1) cRATIO logarithmic derivative ratios ρ → k₁/m AND (2) coordinate decay slope
# denominators α_i = log(|x_i(c_k)|/|x_i(c_{k-1})|) / log(λ) (including pairwise lcm),
# returning `(candidates::Vector{Int}, α_max::Float64)` where `α_max` informs Hermite order.
function _propose_high_winding_candidates(
        E::Endgame, cs::Vector{Float64},
        xs_dd::Vector{Vector{ComplexDF64}}, dxs_dd::Vector{Vector{ComplexDF64}},
        max_w::Int
    )
    L = length(cs)
    (L ≥ 5 && max_w > WINDING_BASE) || return (Int[], 0.0)
    σ = E.σ
    extra = Int[]
    α_max = 0.0

    # (1) cRATIO logarithmic derivative ratio ρ = ‖(c_L ẋ_L - c_{L-1} ẋ_{L-1})/σ‖_∞ / ‖(x_L - x_{L-1})/σ‖_∞
    function _rho_at(idx::Int)
        c1, c2 = Float64x2(cs[idx - 1]), Float64x2(cs[idx])
        X1, X2 = xs_dd[idx - 1], xs_dd[idx]
        dX1, dX2 = dxs_dd[idx - 1], dxs_dd[idx]
        num = 0.0
        den = 0.0
        @inbounds for i in eachindex(σ)
            invσ = inv(σ[i])
            a = Float64(abs(c2 * dX2[i] - c1 * dX1[i])) * invσ
            b = Float64(abs(X2[i] - X1[i])) * invσ
            a > num && (num = a)
            b > den && (den = b)
        end
        return (den > 0.0 && isfinite(num) && isfinite(den)) ? num / den : NaN
    end

    ρ = _rho_at(L)
    ρ_prev = _rho_at(L - 1)
    if 0.0 < ρ < 0.5 && isfinite(ρ) && isfinite(ρ_prev) && abs(ρ - ρ_prev) ≤ 0.1 * ρ
        ρ > α_max && (α_max = ρ)
        q_rat = rationalize(Int, ρ; tol = 0.005)
        dq = denominator(q_rat)
        if WINDING_BASE < dq ≤ max_w
            for δ in (-1, 0, 1)
                μ = dq + δ
                (WINDING_BASE < μ ≤ max_w && !(μ in extra)) && push!(extra, μ)
            end
        end
        for k1 in 1:5
            μ0 = round(Int, k1 / ρ)
            if k1 == 1
                for δ in (-1, 0, 1)
                    μ = μ0 + δ
                    (WINDING_BASE < μ ≤ max_w && !(μ in extra)) && push!(extra, μ)
                end
            elseif WINDING_BASE < μ0 ≤ max_w && !(μ0 in extra)
                push!(extra, μ0)
            end
        end
    end

    # (2) Coordinate decay slope denominators (handles multi-exponent Puiseux branches like
    #     x₁ ~ c^{8/49}, x₂ ~ c^{3/49} directly with true integer winding m = 49).
    logλ = log(cs[L] / cs[L - 1])
    if isfinite(logλ) && logλ < -0.1
        uniform = true
        for j in (L - 3):L
            if abs(log(cs[j] / cs[j - 1]) - logλ) > 0.05 * abs(logλ)
                uniform = false
                break
            end
        end
        if uniform
            dens = Int[]
            for i in eachindex(σ)
                σi = σ[i]
                a0 = Float64(abs(xs_dd[L - 4][i]))
                a1 = Float64(abs(xs_dd[L - 3][i]))
                a2 = Float64(abs(xs_dd[L - 2][i]))
                a3 = Float64(abs(xs_dd[L - 1][i]))
                a4 = Float64(abs(xs_dd[L][i]))
                if a0 > 0.0 && a1 > 0.0 && a2 > 0.0 && a3 > 0.0 && a4 > 1.0e-12 * σi &&
                        a4 < 0.96 * a0
                    α1 = log(a1 / a0) / logλ
                    α2 = log(a2 / a1) / logλ
                    α3 = log(a3 / a2) / logλ
                    α4 = log(a4 / a3) / logλ
                    αmin = min(α1, α2, α3, α4)
                    αmax_i = max(α1, α2, α3, α4)
                    if αmin > 0.01 && αmax_i < 2.0 && (αmax_i - αmin) ≤ 0.12 * αmax_i
                        α4 > α_max && (α_max = α4)
                        q_i = rationalize(Int, α4; tol = 0.004)
                        di = denominator(q_i)
                        if 1 < di ≤ max_w
                            di in dens || push!(dens, di)
                            if di > WINDING_BASE && !(di in extra)
                                push!(extra, di)
                            end
                        end
                        if α4 < 0.3
                            for k1 in 1:8
                                μ0 = round(Int, k1 / α4)
                                if WINDING_BASE < μ0 ≤ max_w &&
                                        abs(α4 * μ0 - k1) ≤ 0.03 && !(μ0 in extra)
                                    push!(extra, μ0)
                                end
                            end
                        end
                    end
                end
            end
            # Pairwise lcm across coordinate denominators (e.g. c^{1/5}, c^{1/7} -> m = 35)
            for a in 1:length(dens), b in (a + 1):length(dens)
                L_ab = lcm(dens[a], dens[b])
                if WINDING_BASE < L_ab ≤ max_w && !(L_ab in extra)
                    push!(extra, L_ab)
                end
            end
        end
    end

    sort!(extra)
    length(extra) > 12 && resize!(extra, 12)
    return (extra, α_max)
end

# Unified Adaptive-Stride DD Hermite high-winding estimator for μ ∈ (WINDING_BASE, max_w]:
# Subsamples `cs[L - K*Δk : Δk : L]` with `Δk = clamp(cld(μ, 8), 1, (L - 1) ÷ K)` so
# `λ^{Δk/μ} ∈ [0.70, 0.84]` stays well-conditioned up to μ ≤ 128, and returns true integer
# winding `m_hi` (replacing both `_cratio_high_winding_check` and `_power_law_singular_limit`).
function _adaptive_stride_high_winding(
        E::Endgame, cs::Vector{Float64},
        xs_dd::Vector{Vector{ComplexDF64}}, dxs_dd::Vector{Vector{ComplexDF64}},
        x::Vector{ComplexF64}, c::Float64, max_w::Int; tol::Float64 = E.options.tol
    )
    L = length(cs)
    (L ≥ 5 && max_w > WINDING_BASE) || return nothing
    σ = E.σ
    x_scale = 0.0
    @inbounds for i in eachindex(σ)
        ai = Float64(abs(xs_dd[L][i])) / σ[i]
        isfinite(ai) || return nothing
        ai > x_scale && (x_scale = ai)
    end
    x_scale < 1.0e4 || return nothing

    @endgame_route E high_winding
    extra, α_max = _propose_high_winding_candidates(E, cs, xs_dd, dxs_dd, max_w)
    isempty(extra) && return nothing

    # Fair 3-node (degree-5) affine DD Hermite prediction error test:
    # Compare `1:WINDING_BASE` against `extra` (each using its adaptive stride Δk(μ)
    # capped at `(L - 1) ÷ 3`).
    function _aff_pred_err(μ::Int, stride::Int)
        idxs = (L - 3 * stride):stride:(L - stride)
        pred = _hermite_dd_eval(cs, xs_dd, dxs_dd, idxs, μ, s_of_dd(cs[L], μ))
        em = 0.0
        @inbounds for i in eachindex(σ)
            ei = Float64(abs(pred[i] - xs_dd[L][i])) / σ[i]
            ei > em && (em = ei)
        end
        return em
    end

    min_base = Inf
    for μ in 1:min(WINDING_BASE, max_w)
        e = _aff_pred_err(μ, 1)
        e < min_base && (min_base = e)
    end
    noise = WINDING_NOISE * max(1.0, x_scale)
    passing = Int[]
    for μ in extra
        Δp = _adaptive_stride(μ, L, 3)
        e_str = _aff_pred_err(μ, Δp)
        e_loc = Δp > 1 ? _aff_pred_err(μ, 1) : e_str
        e_best = min(e_str, e_loc)
        if e_best + noise < 0.1 * min_base
            push!(passing, μ)
        end
    end
    isempty(passing) && return nothing

    # Upgrade strided nodes to native 106-bit DOUBLE_DOUBLE (cached by sample index `idx`)
    # so both winding disambiguation and s = 0 extrapolation stay clean well past 1e-12.
    dd_cache = Dict{Int, Tuple{Vector{ComplexDF64}, Vector{ComplexDF64}}}()
    function _get_dd_node(idx::Int)
        haskey(dd_cache, idx) && return dd_cache[idx]
        L_dd = local_derivative_dd!(
            E, ComplexF64.(xs_dd[idx]), cs[idx];
            rung = DOUBLE_DOUBLE, use_buffer = false
        )
        L_dd === nothing && return nothing
        pair = (L_dd[2], L_dd[3])
        dd_cache[idx] = pair
        return pair
    end

    best_d = Inf
    best_idx = 0
    best_est = ComplexDF64[]
    d_list = fill(Inf, length(passing))
    est_list = Vector{Vector{ComplexDF64}}(undef, length(passing))

    for (pos_m, μ) in enumerate(passing)
        # Match Hermite degree 2K-1 to observed leading exponent p_est = α_max * μ (up to K=6)
        p_est = α_max > 0.0 ? round(Int, α_max * μ) : 0
        K_want = max(4, E.options.n_samples, p_est ≥ 8 ? min(6, cld(p_est + 1, 2)) : 4)
        K = min(K_want, L - 1)
        Δk = _adaptive_stride(μ, L, K)
        idx_rng = (L - K * Δk):Δk:L
        n_hi = length(idx_rng)
        n_hi ≥ 3 || continue
        xs_hi = Vector{Vector{ComplexDF64}}(undef, n_hi)
        dxs_hi = Vector{Vector{ComplexDF64}}(undef, n_hi)
        cs_hi = Float64[cs[i] for i in idx_rng]
        ok_nodes = true
        for (pos, idx) in enumerate(idx_rng)
            pair = _get_dd_node(idx)
            if pair === nothing
                ok_nodes = false
                break
            end
            xs_hi[pos], dxs_hi[pos] = pair
        end
        ok_nodes || continue

        est1 = _hermite_dd_eval(cs_hi, xs_hi, dxs_hi, 1:(n_hi - 1), μ, zero(Float64x2))
        est2 = _hermite_dd_eval(cs_hi, xs_hi, dxs_hi, 2:n_hi, μ, zero(Float64x2))

        di_max = 0.0
        @inbounds for i in eachindex(σ)
            di = Float64(abs(est2[i] - est1[i])) / max(Float64(abs(est2[i])), σ[i])
            if !isfinite(di)
                di_max = Inf
                break
            end
            di > di_max && (di_max = di)
        end
        d_list[pos_m] = di_max
        est_list[pos_m] = est2
        if di_max < best_d
            best_d = di_max
            best_idx = pos_m
            best_est = est2
        end
    end
    (best_idx > 0 && best_d < tol) || return nothing

    # Prefer an exact proper divisor if it also agrees within WINDING_TRIAL * best_d
    noise_dd = 1.0e-24
    for idx in 1:(best_idx - 1)
        if passing[best_idx] % passing[idx] == 0 &&
                d_list[idx] ≤ WINDING_TRIAL * best_d + noise_dd
            best_idx = idx
            best_d = d_list[idx]
            best_est = est_list[idx]
            break
        end
    end
    m_hi = passing[best_idx]
    x_est = ComplexF64[ComplexF64(best_est[i]) for i in eachindex(σ)]
    all(isfinite, x_est) || return nothing
    if residual_ratio(E, x_est) > 10 * best_d + RESIDUAL_FLOOR
        return nothing
    end
    return EndgameResult(:singular, x_est, m_hi, best_d, NaN, c, E.steps)
end

@noinline function _adaptive_stride_high_winding_cold(
        E::Endgame, cs::Vector{Float64},
        xs_dd::Vector{Vector{ComplexDF64}}, dxs_dd::Vector{Vector{ComplexDF64}},
        x::Vector{ComplexF64}, c::Float64, max_w::Int, tol::Float64
    )::Union{Nothing, EndgameResult}
    return _adaptive_stride_high_winding(E, cs, xs_dd, dxs_dd, x, c, max_w; tol)
end

function power_series_endgame(
        E::Endgame, x, c;
        ray_cs::Union{Nothing, Vector{Float64}} = nothing,
        ray_xs::Union{Nothing, Vector{Vector{ComplexF64}}} = nothing,
        ray_xs_ext::Union{Nothing, Vector{ExtPoint}, Vector{Any}} = nothing
    )
    o = E.options
    @endgame_route E power_series
    λ = o.sample_ratio
    c = Float64(c)
    max_w = something(o.max_winding, o.max_winding_search)
    base_max = min(WINDING_BASE, max_w)
    fail(x, c, m = 0, acc = NaN) = EndgameResult(:failed, copy(x), m, acc, NaN, c, E.steps)
    L = local_derivative_dd!(E, x, c)
    L === nothing && return fail(x, c)
    x, x_dd, ẋ_dd = L
    if ray_cs !== nothing
        push!(ray_cs, c)
        push!(ray_xs, copy(x))
        ray_xs_ext === nothing || push!(ray_xs_ext, nothing)
    end
    cs = [c]
    xs_dd_buf = [x_dd]
    dxs_dd_buf = [ẋ_dd]
    a_patch = _patch_cancelled(E.a, x_dd) ? _safe_patch(E, x_dd) : E.a
    Z, dZ = projective_dd(E, x_dd, ẋ_dd, a_patch)
    Zs, dZs = [Z], [dZ]
    winding_work = similar(Z)
    m = m_prev = 1
    est_prev = nothing
    best = (Inf, Z, 1, c)
    d_best_m = Inf
    worse = nstable = 0
    last_finish = c
    last_seg_steps = 0
    last_seg_ok = true
    k = 0
    while k < MAX_SAMPLES && E.cost_units < o.max_total_cost
        min_r_eff = (m ≥ 4 && last_seg_steps ≤ 8) ?
            max(o.min_radius * 1.0e-16, 1.0e-30) : o.min_radius
        c * λ ≥ min_r_eff || break
        k += 1
        r = seg!(E, E.segment, x, c, c * λ)
        if !is_success(r)
            last_seg_ok = false
            if ray_cs !== nothing && (
                    !all(isfinite, r.x) ||
                        any(j -> abs(r.x[j]) > o.chart_blowup_thresh * E.σ[j], eachindex(E.σ))
                )
                push!(ray_cs, c * (1.0 - r.t + r.t * λ))
                push!(ray_xs, copy(r.x))
                ray_xs_ext === nothing || push!(ray_xs_ext, r.x_ext)
            end
            break
        end
        last_seg_steps = r.accepted_steps + r.rejected_steps
        c *= λ
        seg_rung = max(_ENDGAME_RESIDUAL, E.segment.rung[])
        L = local_derivative_dd!(
            E, r.x, c; rung = seg_rung,
            use_buffer = E.segment.rung[] ≥ DOUBLE_DOUBLE
        )
        if L === nothing
            if ray_cs !== nothing
                push!(ray_cs, c)
                push!(ray_xs, copy(r.x))
                ray_xs_ext === nothing || push!(ray_xs_ext, r.x_ext)
            end
            break
        end
        x, x_dd, ẋ_dd = L
        # Use the derivative in remaining time, before projective scaling.
        isnothing(E.valuation) && (E.valuation = similar(x, Float64))
        for j in eachindex(x)
            E.valuation[j] = iszero(x_dd[j]) ? NaN : Float64(real(c * ẋ_dd[j] / x_dd[j]))
        end
        # Scale-safe rational denominator collapse check on every radial sample (never gated
        # by |x_j| ≤ 1e4 σ_j): catches denominator poles in <15 steps without burning Cauchy.
        if !_polynomial_target(E) && E.denom_state !== nothing && all(isfinite, x) &&
                is_rational_denom_collapse(E, x; dx_dc = ẋ_dd, c = c, thresh = 1.0e-4)
            return EndgameResult(:at_infinity, copy(x), max(m, 1), NaN, NaN, c, E.steps, :rational_pole)
        end
        if ray_cs !== nothing
            push!(ray_cs, c)
            push!(ray_xs, copy(x))
            ray_xs_ext === nothing || push!(ray_xs_ext, r.x_ext)
        end
        push!(xs_dd_buf, x_dd)
        push!(dxs_dd_buf, ẋ_dd)
        if _patch_cancelled(a_patch, x_dd)
            a_patch = _safe_patch(E, x_dd)
            for idx in 1:(length(xs_dd_buf) - 1)
                Zs[idx], dZs[idx] = projective_dd(E, xs_dd_buf[idx], dxs_dd_buf[idx], a_patch)
            end
            est_prev = nothing
            best = (Inf, Zs[end], 1, c)
            d_best_m = Inf
            nstable = worse = 0
        end
        Z, dZ = projective_dd(E, x_dd, ẋ_dd, a_patch)
        push!(cs, c); push!(Zs, Z); push!(dZs, dZ)
        L_cs = length(cs)
        L_cs ≥ 3 || continue
        errs = map(1:base_max) do μ
            Δp = _adaptive_stride(μ, L_cs, 2)
            _winding_error!(winding_work, cs, Zs, dZs, L_cs, Δp, μ)
        end
        noise = WINDING_NOISE * Float64(maximum(abs, Zs[end]))
        m = something(findfirst(e -> e ≤ WINDING_TRIAL * minimum(errs) + noise, errs), 1)
        K = min(o.n_samples, L_cs)
        Δk_m = K > 1 ? _adaptive_stride(m, L_cs, K - 1) : 1
        J = (L_cs - (K - 1) * Δk_m):Δk_m:L_cs
        est = _hermite_dd_eval(cs, Zs, dZs, J, m, zero(Float64x2))
        try_hi = max_w > WINDING_BASE && L_cs ≥ 5 && (L_cs == 6 || L_cs % 5 == 0)
        if est_prev !== nothing && m == m_prev
            d = reldiff(est, est_prev)
            nstable += 1
            if nstable ≥ 2
                if d < d_best_m
                    d_best_m = d
                    worse = 0
                else
                    worse += 1
                end
                if d < best[1] && !junk(E, est, d)
                    best = (d, est, m, c)
                end
            end
            if d < o.tol
                R = classify(E, est, m, d, c, x)
                R.kind === :failed || return R
            end
            # looks regular: finish by plain tracking (at most once per FINISH_SPACING
            # decrease of c)
            if looks_regular(est, m, d) && c < FINISH_SPACING * last_finish
                last_finish = c
                f = finish_attempt(E, x, c)
                f === nothing || return f
            end
            try_hi && (m == WINDING_BASE || nstable < 2 || d ≥ 1.0e-6) || (try_hi = false)
            worse ≥ 3 && (best[1] < 1.0e-3 || k ≥ 18) && break
        elseif m != m_prev
            nstable = 0
            worse = 0
            d_best_m = Inf
        else
            try_hi = false
        end
        if try_hi
            R_hi = @cold _adaptive_stride_high_winding_cold(
                E, cs, xs_dd_buf, dxs_dd_buf, x, c, max_w, o.tol
            )::Union{Nothing, EndgameResult}
            R_hi === nothing || return R_hi
        end
        est_prev, m_prev = est, m
    end
    d, est, mb, cb = best
    if d < BEST_AGREEMENT
        R = classify(E, est, mb, d, cb, x)
        R.kind === :failed || return R
    end
    if max_w > WINDING_BASE && length(cs) ≥ 5
        R_hi = @cold _adaptive_stride_high_winding_cold(
            E, cs, xs_dd_buf, dxs_dd_buf, x, c, max_w, BEST_AGREEMENT
        )::Union{Nothing, EndgameResult}
        R_hi === nothing || return R_hi
    end
    # exhausted without a converged estimate: a stable positive valuation of z₀ with a
    # decrease of |z₀| / ‖Z‖ by 20× says infinity
    if length(cs) ≥ 4
        l = [log(Float64(abs(Z[1]) / maximum(abs, Z))) for Z in Zs[(end - 3):end]]
        v = [(l[j + 1] - l[j]) / log(λ) for j in 1:3]
        if all(>(VALUATION_MIN), v) && maximum(v) - minimum(v) < VALUATION_SPREAD * maximum(v) &&
                Float64(abs(Zs[end][1]) / maximum(abs, Zs[end])) <
                VALUATION_DECREASE * Float64(abs(Zs[1][1]) / maximum(abs, Zs[1]))
            clean_frac_inf = (c * λ < o.min_radius || (c ≤ 1.0e-9 && d < 1.0e-4)) &&
                mb > 1 && d < 0.1 &&
                minimum(v) > 0.05 &&
                all(vi -> abs(vi - round(vi)) > 0.08, v) &&
                maximum(v) - minimum(v) < 0.1 * maximum(v)
            clean_frac_inf || (E.suspect = true)
            return EndgameResult(:at_infinity, copy(x), mb, d, NaN, c, E.steps)
        end
    end
    # On non-polynomial (rational) systems, detect a finite denominator pole D(x) → 0
    # directly before burning Cauchy loops around a pole outside the domain.
    if !_polynomial_target(E) && length(cs) ≥ 4 && all(isfinite, x) &&
            (c ≤ 1.0e-4 || !last_seg_ok) &&
            is_rational_denom_collapse(E, x; dx_dc = dxs_dd_buf[end], c = c, thresh = 1.0e-4)
        return EndgameResult(:at_infinity, copy(x), max(mb, 1), NaN, NaN, c, E.steps, :rational_pole)
    end
    return fail(x, c, mb, d)
end
