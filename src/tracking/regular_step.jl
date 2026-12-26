# Step control of the tracker (square LU, rectangular QR, and SquaredSystem), on every
# segment: whole paths, the way to the endgame boundary, the endgame, and charts.
# The rules need the Padé predictor and its trust region, and a system that is not
# underdetermined.
# Significance guard of `pole_distance` and `_regular_step_fast`, and τ when no
# coordinate passes it.
const POLE_NEGLIGIBLE = 1e-14
const NO_POLE = 1.0

# The tests below contain products of four magnitudes. Change units
# before squaring when the coordinate scale is extreme.
@inline function _pole_terms(X, i, wi)
    @inbounds x, a, b, c = X[1, i], X[2, i], X[3, i], X[4, i]
    s = max(_cmax(x), wi)
    if !(0x1p-100 <= s <= 0x1p100) && 0 < s < Inf
        e = -Base.Math.exponent(s)
        return _ldexp_c(x, e), _ldexp_c(a, e), _ldexp_c(b, e), _ldexp_c(c, e), ldexp(wi, e)
    end
    x, a, b, c, wi
end

@inline function _pole_scale(x0, c1, wi)
    s2 = max(abs2(x0), wi > 0 ? wi * wi : zero(wi))
    s2 > 0 || (s2 = one(s2))
    λ2 = c1 > 1e-28 * s2 ? c1 : s2
    (s2, λ2)
end

@inline _pole_significant(c1, c2, c3, λ2) =
    c2 > POLE_NEGLIGIBLE^2 * max(c1 * λ2, c2, c3 / λ2)

function _active_rules(H, opts)
    rules = opts.regular
    opts.trust_region && _pade_predictor(opts) && 0.0 < opts.β_τ <= 0.8 &&
        size(H, 1) >= size(H, 2) >= 1 || return _REGULAR_OFF
    _use_probe(rules) && !_can_probe(H) ? _without_probe(rules) : rules
end

@inline _ldexp_c(z::ComplexF64, e::Int) = ComplexF64(ldexp(real(z), e), ldexp(imag(z), e))

@inline function _div_scaled(z::ComplexF64, wi::Float64, e::Int)
    ew = (0.0 < wi < Inf) ? Base.Math.exponent(wi) : 0
    _ldexp_c(z, -(e + ew)) / ldexp(wi, -ew)
end

# Overflow/underflow-safe power-of-2 rescaled moment ratios for `_regular_step_fast`
# (cold path, hit only when weighted Taylor magnitudes exceed ~2^200 or fall below ~2^-200,
# e.g. DD/QD tracking near a singularity at r ≪ 1e-60).
@noinline function _regular_moments_scaled(X, w)
    ea = eb = ec = typemin(Int)
    @inbounds for i in eachindex(w)
        wi = w[i]
        (0.0 < wi < Inf) || continue
        ew = Base.Math.exponent(wi)
        ma = _cmax(X[2, i]); (0.0 < ma < Inf) && (ea = max(ea, Base.Math.exponent(ma) - ew))
        mb = _cmax(X[3, i]); (0.0 < mb < Inf) && (eb = max(eb, Base.Math.exponent(mb) - ew))
        mc = _cmax(X[4, i]); (0.0 < mc < Inf) && (ec = max(ec, Base.Math.exponent(mc) - ew))
    end
    aa = bb = cc = 0.0
    ab = bc = zero(ComplexF64)
    @inbounds for i in eachindex(w)
        wi = w[i]
        (0.0 < wi < Inf) || continue
        a = ea == typemin(Int) ? zero(ComplexF64) : _div_scaled(X[2, i], wi, ea)
        b = eb == typemin(Int) ? zero(ComplexF64) : _div_scaled(X[3, i], wi, eb)
        c = ec == typemin(Int) ? zero(ComplexF64) : _div_scaled(X[4, i], wi, ec)
        aa += abs2(a)
        bb += abs2(b)
        cc += abs2(c)
        ab += conj(a) * b
        bc += conj(b) * c
    end
    x2_x1 = (ea != typemin(Int) && eb != typemin(Int) && 0.0 < aa < Inf && 0.0 < bb < Inf) ?
        _ldexp_c(ab / aa, eb - ea) : ComplexF64(NaN, NaN)
    x3_x2 = (eb != typemin(Int) && ec != typemin(Int) && 0.0 < bb < Inf && 0.0 < cc < Inf) ?
        _ldexp_c(bc / bb, ec - eb) : ComplexF64(NaN, NaN)
    δ = (eb != typemin(Int) && ec != typemin(Int) && 0.0 < bb < Inf && 0.0 < cc < Inf) ?
        ldexp(sqrt(bb / cc), eb - ec) : NaN
    has_bc = eb != typemin(Int) && ec != typemin(Int) && 0.0 < bb < Inf && 0.0 < cc < Inf && isfinite(x3_x2)
    cancelled = eb != typemin(Int) && ec != typemin(Int) && bb > 0 && cc > 0 && abs2(bc) <= eps() * bb * cc
    (x2_x1, x3_x2, δ, has_bc, cancelled)
end

# Minimize ||c - q*b||_w in the weighted Euclidean norm. Preserve the
# original cap for individual poles inside the forward cone, including
# small components that a norm ratio alone would miss.
# Keep the complex inverse distance for the target check. Its magnitude alone
# cannot distinguish a singularity on the path from one beside the path.
function _regular_step_fast(X, w, st, τ, rules = _REGULAR_DEFAULT)
    aa = bb = cc = speed² = 0.0
    ab = bc = zero(ComplexF64)
    forward² = Inf
    fwd_half² = Inf
    need_half = rules.forward_small_radius || rules.triggered_probe
    @inbounds for i in eachindex(w)
        wi = w[i]
        a, b, c = X[2, i] / wi, X[3, i] / wi, X[4, i] / wi
        # Only speeds above 1000 affect the step. At least one component
        # must then exceed 700 in magnitude. Keep the original division
        # for that case, including weights close to the Float64 limits.
        if rules.dimless_speed && _cmax(X[2, i]) > 700 * wi
            speed² = max(speed², abs2(a))
        end
        aa += abs2(a)
        bb += abs2(b)
        cc += abs2(c)
        ab += conj(a) * b
        bc += conj(b) * c
        x0, x1, u, v, weight = _pole_terms(X, i, wi)
        z = real(conj(u) * v)
        if z > 0
            u2, v2 = abs2(u), abs2(v)
            q2 = u2 / v2
            if rules.expand_radius && z * z > 0.64 * u2 * v2
                forward² = min(forward², q2)
            end
            if need_half && v2 > 0
                if q2 < fwd_half²
                    # Apply the shared pole_distance significance filter plus a scale-free
                    # coherent algebraic-pole check (x2^2 / (x1*x3) ∈ [0.5, 2], forward cone,
                    # |x3| > 1e-13*s) so sharp tiny-amplitude poles are never dropped at the
                    # c1 > 1e-28*s2 cliff while roundoff noise remains filtered out.
                    c1 = abs2(x1)
                    s2, λ2 = _pole_scale(x0, c1, weight)
                    if _pole_significant(c1, u2, v2, λ2) ||
                            (rules.forward_small_radius && v2 > 1e-26 * s2 &&
                             u2 > 4.0 * c1 && v2 > 4.0 * u2 &&
                             real(conj(x1) * u) > 0.0 &&
                             0.25 * c1 * v2 <= u2 * u2 <= 4.0 * c1 * v2)
                        fwd_half² = q2
                    end
                end
            end
        end
    end
    τ_fwd = isfinite(fwd_half²) ? sqrt(fwd_half²) : Inf
    τ_eff = (rules.forward_small_radius && τ_fwd < τ) ? τ_fwd : τ
    moments_safe = (0x1p-400 < aa < 0x1p400 || aa == 0.0) &&
                   (0x1p-400 < bb < 0x1p400 || bb == 0.0) &&
                   (0x1p-400 < cc < 0x1p400 || cc == 0.0) &&
                   isfinite(ab) && isfinite(bc)
    if moments_safe
        x2_x1 = ab / aa
        x3_x2 = bc / bb
        has_bc = 0.0 < bb < Inf && 0.0 < cc < Inf && isfinite(x3_x2)
        δ = has_bc ? sqrt(bb / cc) : NaN
        cancelled = bb > 0 && cc > 0 && abs2(bc) <= eps() * bb * cc
    else
        x2_x1, x3_x2, δ, has_bc, cancelled = _regular_moments_scaled(X, w)
    end
    z = 3 * x3_x2 - 2 * x2_x1
    ρ = _singularity_distance(z, τ)
    # Opposite poles can cancel in the projection. Keep the forward component
    # cap when the projection loses its direction.
    if isfinite(τ_fwd) && cancelled
        ρ = min(ρ, τ_fwd / 3)
        z = zero(ComplexF64)
    end
    base = min(st.Δt, st.β_eff * τ_eff)
    if rules.limit_growth
        # The projected tangent is 1 + 2h Re⟨a,b⟩/‖a‖². If it changes
        # sign in the first quarter of even the τ/3 floor, sample the
        # turn with a half step. Do not chase a zero tangent indefinitely.
        if real(x2_x1) < 0
            h = min(base, st.r, τ / 3)
            h * real(x2_x1) < -2 && return 0.5h, zero(ComplexF64), false, τ_fwd, ρ, z
        end
        # At a flat start neither velocity nor curvature gives a radius.
        # Sample at most 1% of the segment before using fresh derivatives.
        if st.accepted == 0 && τ == NO_POLE && max(aa, bb) <= eps()^2
            return min(base, 0.01), zero(ComplexF64), false, τ_fwd, ρ, z
        end
    end
    # Dimensionless speed guard: only intervene when the predicted weighted
    # linear displacement over the step is genuinely large (not merely because
    # τ and r are both small in a smooth narrow corridor).
    if rules.dimless_speed && speed² > 1e6
        spd = sqrt(speed²)
        disp = base * spd
        if disp > 1.0
            return min(base, max(0.3τ_eff, 1.0 / spd)), zero(ComplexF64), false, τ_fwd, ρ, z
        elseif disp > 0.5
            return base, zero(ComplexF64), false, τ_fwd, ρ, z
        end
    end
    has_bc || return base, zero(ComplexF64), false, τ_fwd, ρ, z
    use_q = rules.shared_predictor
    q = use_q ? x3_x2 : zero(ComplexF64)
    if use_q && !isfinite(q)
        return base, zero(ComplexF64), false, τ_fwd, ρ, z
    end
    if rules.expand_radius
        if isfinite(δ) && δ > τ_eff > 1e-9
            radius = max(τ_eff, min(2τ_eff, 0.6δ, sqrt(forward²)))
            return min(st.Δt, st.β_eff * radius), q, use_q, τ_fwd, ρ, z
        end
    end
    base, q, use_q, τ_fwd, ρ, z
end

# Distance to an algebraic singularity a + b (s - s₀)^α from three Taylor coefficients:
# 1/s₀ = 3 x₃/x₂ - 2 x₂/x₁ holds for every α (Chang and Corliss 1980), while τ = |x₂/x₃|
# is 3/(2-α) times |s₀| and so overshoots a square root by 2. The ratios are weighted
# projections over all coordinates. Ignore the backward cone (>120° from the forward ray,
# covering both singularities behind the step and smooth inflection points x₂ → 0 ahead
# where x₃/x₂ → -1/(3 s_inf) < 0) and do not upper-clamp at τ, so `expand_radius` keeps
# its headroom on smooth paths while keeping the τ/3 floor for forward/transverse breakdowns.
@inline function _singularity_distance(x₂_x₁::ComplexF64, x₃_x₂::ComplexF64, τ::Float64)
    _singularity_distance(3x₃_x₂ - 2x₂_x₁, τ)
end

@inline function _singularity_distance(z::ComplexF64, τ::Float64)
    a = abs(z)
    (a > 0.0 && isfinite(a)) || return Inf
    real(z) < -0.5 * a && return Inf
    max(1 / a, τ / 3)
end

# Require the estimated complex position 1/z to be within r/4 of the target.
@inline _singular_target(z::ComplexF64, r, at_target::Bool) =
    at_target && abs2(1 - r * z) < 0.0625 * abs2(r * z)

# Near a smooth inflection x₂/x₃ tends to zero although the tangent
# remains finite. On the elapsed-time clock, test a local linear step.
# Limit the displacement to sqrt(eps) of the coordinate scale and both
# higher terms to eps of the linear term. Never override a rejected step.
@noinline function _linear_step_bound(X, w, limit)
    h = limit
    @inbounds for i in eachindex(w)
        a, b, c = abs(X[2, i]), abs(X[3, i]), abs(X[4, i])
        if iszero(a)
            iszero(b) && iszero(c) && continue
            return 0.0
        end
        h = min(h, sqrt(eps()) * (w[i] / a))
        b > 0 && (h = min(h, eps() * (a / b)))
        c > 0 && (h = min(h, sqrt(eps() * (a / c))))
    end
    isfinite(h) ? h : 0.0
end

# Both drivers use the same proposal, including on the last step of a segment.
@inline function _step_plan(X, w, st, τ, opts, rules, at_target, rung, poles = nothing)
    step = opts.trust_region ? min(st.Δt, st.β_eff * τ) : st.Δt
    q = z = zero(ComplexF64)
    has_q = false
    τ_fwd = τ
    if _use_fit(rules)
        fitted, q_fit, use_fit, τ_fwd, ρ, z = _regular_step_fast(X, w, st, τ, rules)
        if rung == F64 && !st.start_clock
            step, q, has_q = fitted, q_fit, use_fit
        elseif rules.forward_small_radius && τ_fwd < τ
            step = min(step, st.β_eff * τ_fwd)
        end
        step = min(step, max(0.9 * ρ, τ / 3))
    end
    τ_res = rules.forward_small_radius ? τ_fwd : τ
    promote = rules.adaptive_residual && rung == F64 && _guarded_residual(τ_res, opts, X, w)
    if rules.forward_small_radius && !_singular_target(z, st.r, at_target)
        step = _guarded_limit_fwd(step, τ_fwd, opts.newton_tol)
    end
    if st.start_clock && step < 4eps() * st.r && step < st.Δt && opts.trust_region
        step = max(step, _linear_step_bound(X, w, st.Δt))
    end
    rules.det_slope && (step = _det_step_cap(st, step, rules))
    if poles !== nothing
        for (r, t) in poles
            d = st.start_clock ? t - st.t : st.r - r
            real(d) >= 0 && (step = min(step, 0.8abs(d)))
        end
    end
    step, q, has_q, τ_fwd, promote
end

@inline _need_start_clock(step, st, from, H) =
    !st.start_clock && step < 4eps() * st.r && st.r > 0.5 && from == 1 && homotopy_is_linear_t(H)

@inline _step_too_small(step, st, opts) =
    !(step >= max(opts.min_step, 4eps() * (st.start_clock ? st.t : st.r))) ||
    (opts.mode !== :main && st.r < 1e-10 && step < min(1e-12, 1e-8 * st.r) && st.failures >= 12)

@inline _limit_cost(opts, cost) =
    cost < opts.max_cost_units ? with_options(opts; max_cost_units = cost) : opts

@inline _work_limit(st, opts, limit) =
    st.accepted + st.rejected >= limit || st.cost_units >= opts.max_cost_units

@inline function _reject_step!(st, opts, h, τ, f64, noise_at_limit)
    _clear_trial_state!(st)
    st.clean_steps = 0
    st.rejected += 1
    # Only rounding noise at the highest allowed precision counts as an accuracy stall.
    if noise_at_limit && (st.stalls += 1) ≥ opts.accuracy_stalls
        return :accuracy_limit
    end
    st.failures += 1
    st.successes = 0
    if f64 && opts.trust_region && st.β_eff * τ <= st.Δt * 1.01
        st.β_eff = max(0.5 * opts.β_τ, st.β_eff * 0.8)
    end
    st.Δt = 0.5h
    :retry
end

# Compatibility wrapper for unit tests inspecting `_regular_step`.
function _regular_step(X, w, st, τ, rules = _REGULAR_DEFAULT)
    step, q, has_q = _regular_step_fast(X, w, st, τ, rules)
    step, (has_q ? q : nothing)
end

# Match the entire cubic jet, even when b and c are not collinear.
function _regular_predict!(x, X, h, q::ComplexF64, has_q::Bool)
    if !has_q || !(abs(h * q) < 0.96)
        return _predict_vec!(x, nothing, X, 3, true, h)
    end
    den = 1 - h * q
    @inbounds for i in eachindex(x)
        x[i] = X[1, i] + h * (X[2, i] + h * (X[3, i] + _pade_div(h * X[4, i], den)))
        isfinite(x[i]) || return _predict_vec!(x, nothing, X, 3, true, h)
    end
    x
end
_regular_predict!(x, X, h, q::Nothing) = _predict_vec!(x, nothing, X, 3, true, h)
_regular_predict!(x, X, h, q::ComplexF64) = _regular_predict!(x, X, h, q, true)

# The local residual budget applies only to interior points. This extends
# the existing boundary forcing rule to the last correction as well.
@inline _regular_converged(nrm, prev, θ, tol) =
    θ <= 1 / 32 && θ / (1 - θ) * nrm <= min(prev * 1e-3, sqrt(tol))

# =========================================================================
# Small-radius, adaptive-residual, and retry helpers
# =========================================================================

@inline _small_radius(τ, tol) = τ <= 128tol
@inline _guarded_limit_fwd(step, τ, tol) = τ <= 256tol ? min(step, 0.35τ) : step

# Cancellation in the residual can hide the separation of two roots.
# A smaller step alone cannot recover the missing digits.
function _guarded_residual(τ, opts, X, w)
    EXTENDED_TRACKING && opts.residual === :adaptive && _small_radius(τ, opts.newton_tol) ||
        return false
    @inbounds for i in eachindex(w)
        τ * abs(X[2, i]) <= (128 * opts.newton_tol) * w[i] || return false
    end
    true
end

@inline function _regular_history!(st)
    st.history === nothing && (st.history = _RegularHistory())
    st.history::_RegularHistory
end

function _regular_retry!(st, factor, h)
    _clear_trial_state!(st)
    st.Δt = h * factor
    st.rejected += 1
    st.successes = 0
    st.clean_steps = 0
    nothing
end
