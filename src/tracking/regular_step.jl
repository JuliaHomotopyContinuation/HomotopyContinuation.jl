# Step control of the tracker (square LU, rectangular QR, and SquaredSystem), on every
# segment: whole paths, the way to the endgame boundary, the endgame, and charts.
# The rules need the Padé predictor and its trust region, and a system that is not
# underdetermined.
function _active_rules(H, opts)
    rules = opts.regular
    opts.trust_region && _pade_predictor(opts) && 0.0 < opts.β_τ <= 0.8 &&
        size(H, 1) >= size(H, 2) >= 1 || return _REGULAR_OFF
    _use_probe(rules) && !_can_probe(H) ? _without_probe(rules) : rules
end

# The nonlinear remainder probe evaluates the system at the parameters of the segment.
function _can_probe(H)
    _is_param_homotopy(H) || return false
    F = unwrap_homotopy(H).F
    batch_eval_system(F) isa ModelKit.InterpretedSystem && batch_scaling(F) === nothing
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
        u, v = X[3, i], X[4, i]
        z = real(conj(u) * v)
        if z > 0
            u2, v2 = abs2(u), abs2(v)
            q2 = u2 / v2
            if rules.expand_radius && z * z > 0.64 * u2 * v2
                forward² = min(forward², q2)
            end
            if need_half && v2 > 0
                if q2 < fwd_half²
                    # Apply the pole_distance significance filter plus a scale-free coherent
                    # algebraic-pole check (x2^2 / (x1*x3) ∈ [0.5, 2], forward cone, |x3| > 1e-13*s)
                    # so sharp tiny-amplitude poles (e.g. shifted narrow turns) are never dropped
                    # at the c1 > 1e-28*s2 cliff while roundoff noise remains filtered out.
                    c1 = abs2(X[2, i])
                    s2 = max(abs2(X[1, i]), wi > 0 ? wi * wi : 0.0)
                    s2 > 0.0 || (s2 = 1.0)
                    λ2 = c1 > 1e-28 * s2 ? c1 : s2
                    if u2 > POLE_NEGLIGIBLE^2 * max(c1 * λ2, u2, v2 / λ2) ||
                            (rules.forward_small_radius && v2 > 1e-26 * s2 &&
                             u2 > 4.0 * c1 && v2 > 4.0 * u2 &&
                             real(conj(X[2, i]) * u) > 0.0 &&
                             0.25 * c1 * v2 <= u2 * u2 <= 4.0 * c1 * v2)
                        fwd_half² = q2
                    end
                end
            end
        end
    end
    τ_fwd = isfinite(fwd_half²) ? sqrt(fwd_half²) : Inf
    τ_eff = (rules.forward_small_radius && τ_fwd < τ) ? τ_fwd : τ
    z = 3 * (bc / bb) - 2 * (ab / aa)
    ρ = _singularity_distance(z, τ)
    # Opposite poles can cancel in the projection. Keep the forward component
    # cap when the projection loses its direction.
    if isfinite(τ_fwd) && bb > 0 && cc > 0 && abs2(bc) <= eps() * bb * cc
        ρ = min(ρ, τ_fwd / 3)
        z = zero(ComplexF64)
    end
    base = min(st.Δt, st.β_eff * τ_eff)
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
    (0 < bb < Inf && 0 < cc < Inf && isfinite(bc)) ||
        return base, zero(ComplexF64), false, τ_fwd, ρ, z
    use_q = rules.shared_predictor
    q = use_q ? bc / bb : zero(ComplexF64)
    if use_q && !isfinite(q)
        return base, zero(ComplexF64), false, τ_fwd, ρ, z
    end
    if rules.expand_radius
        δ = sqrt(bb / cc)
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
# projections over all coordinates. Ignore clean single singularities squarely behind the
# step (>120° from the forward ray, where ρ/τ = |2-α|/3 ≥ 1/3 for all α ≤ 1) and do not
# upper-clamp at τ, so `expand_radius` keeps its headroom on smooth paths while keeping
# the τ/3 floor for forward, near-axis, and multi-pole breakdowns.
@inline function _singularity_distance(x₂_x₁::ComplexF64, x₃_x₂::ComplexF64, τ::Float64)
    _singularity_distance(3x₃_x₂ - 2x₂_x₁, τ)
end

@inline function _singularity_distance(z::ComplexF64, τ::Float64)
    a = abs(z)
    (a > 0.0 && isfinite(a)) || return Inf
    ρ = 1 / a
    (real(z) < -0.5 * a && ρ >= τ / 3) && return Inf
    max(ρ, τ / 3)
end

# Require the estimated complex position 1/z to be within r/4 of the target.
@inline _singular_target(z::ComplexF64, r, at_target::Bool) =
    at_target && abs2(1 - r * z) < 0.0625 * abs2(r * z)

# Both drivers use the same proposal, including on the last step of a segment.
@inline function _step_plan(X, w, st, τ, opts, rules, at_target, rung)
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
        step = min(step, ρ)
    end
    τ_res = rules.forward_small_radius ? τ_fwd : τ
    promote = rules.adaptive_residual && rung == F64 && _guarded_residual(τ_res, opts, X, w)
    if rules.forward_small_radius && !_singular_target(z, st.r, at_target)
        step = _guarded_limit_fwd(step, τ_fwd, opts.newton_tol)
    end
    rules.det_slope && (step = _det_step_cap(st, step, rules))
    step, q, has_q, τ_fwd, promote
end

@inline _need_start_clock(step, st, from, H) =
    !st.start_clock && step < 4eps() * st.r && st.r > 0.5 && from == 1 && homotopy_is_linear_t(H)

@inline _step_too_small(step, st, opts) =
    !(step >= max(opts.min_step, 4eps() * (st.start_clock ? st.t : st.r))) ||
    (opts.mode !== :main && st.r < 1e-10 && step < min(1e-12, 1e-8 * st.r) && st.failures >= 12)

@inline _work_limit(st, cost, opts, limit, dd_limit) =
    st.accepted + st.rejected >= limit ||
    (cost >= opts.max_cost_units && (dd_limit >= opts.max_dd_steps || st.r > 1e-12))

@inline function _reject_step!(st, opts, h, τ, f64)
    st.clean_steps = 0
    st.rejected += 1
    st.failures += 1
    st.successes = 0
    if f64 && opts.trust_region && st.β_eff * τ <= st.Δt * 1.01
        st.β_eff = max(0.5 * opts.β_τ, st.β_eff * 0.8)
    end
    st.Δt = 0.5h
    nothing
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
    st.Δt = h * factor
    st.rejected += 1
    st.successes = 0
    st.clean_steps = 0
    nothing
end
