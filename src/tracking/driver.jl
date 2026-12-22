# Only the solve pipeline can request one extension of a scalar retry. All
# numerical settings and the route stay fixed. Preserve the original stop for
# the attempt log and for conflict checks before the expanded-budget stage.
mutable struct RetryExtension{Tag}
    limits::TrackerOptions{Tag}
    stop::Union{Nothing,TrackerResult}
end

_can_extend(r::TrackerResult) = r.reason === :budget_progressing && r.t ≥ 0.5

# Test each coordinate separately. A large coordinate must not hide a bad
# start in another variable. Allow absolute errors near a zero coordinate.
function _valid_start_correction(x, Δx)
    for i in eachindex(x, Δx)
        isfinite(x[i]) && abs(Δx[i]) <= 1e-6 * max(1.0, abs(x[i])) || return false
    end
    true
end

# For more equations than variables a least-squares correction can vanish
# even if the residual is large. Check the original rows in this case.
function _consistent_start(T::Tracker, x)
    length(T.u) == length(x) && return true
    _homotopy_eval_and_jac!(T.u, T.U, T.homotopy, T.seg, x, 1.0, nothing, false)
    for i in eachindex(T.u)
        scale = 0.0
        for j in eachindex(x)
            scale += abs(T.U[i, j]) * max(1.0, abs(x[j]))
        end
        abs(T.u[i]) <= 1e-6 * scale || return false
    end
    true
end

# With a supplied workspace, the result borrows workspace.x until the next
# call. Public track() keeps its usual independent result for each path.
Base.@nospecializeinfer function track_line(T::Tracker{L,Tag},
        @nospecialize(x₀::AbstractVector),
        limit::Int = T.options.max_steps,
        pause::Bool = false,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T.options.max_dd_steps,
        @nospecialize(extension::Union{Nothing,RetryExtension{Tag}} = nothing);
        @nospecialize(workspace::Union{Nothing,TrackState} = nothing), check_start::Bool = false,
        cost_limit::Int = T.options.max_cost_units) where {L,Tag}
    _track_line_impl(T, x₀, limit, pause, blowup_σ, blowup_thresh, dd_limit, extension, workspace, check_start, cost_limit)
end

Base.@nospecializeinfer @noinline function _track_line_impl(T::Tracker,
        @nospecialize(x₀::AbstractVector), limit::Int, pause::Bool,
        @nospecialize(blowup_σ), blowup_thresh::Float64, dd_limit::Int,
        @nospecialize(extension), @nospecialize(workspace), check_start::Bool, cost_limit::Int)
    _check_scale(T)
    set_active_start!(T.homotopy, x₀)
    opts = T.options
    st = if workspace === nothing
        TrackState(Vector{ComplexF64}(x₀), opts.initial_step, opts.β_τ)
    else
        ws = workspace::TrackState
        length(x₀) == length(ws.x) == length(T.x̂) ||
            throw(DimensionMismatch("invalid path workspace"))
        reset_track_state!(ws, x₀, opts)
    end
    T.M .= 0
    T.rung[] = initial_rung(opts)

    # derivative at the current point; recomputed only after accepted steps
    update_weights!(T, st.x)
    init_ok = if x₀ isa AbstractVector{ComplexDF64}
        @static WASM_BUILD ? _init_ext_start!(T, x₀, st) :
            Base.inferencebarrier(_init_ext_start!)(T, x₀, st)::Bool
    elseif x₀ isa AbstractVector{ComplexQD}
        Base.inferencebarrier(_init_ext_start_qd!)(T, x₀, st)::Bool
    else
        ok = newton_update!(T, st.x, st.r, st) && taylor_coefficients!(T, st.x, st.r, st)
        ok || (@static WASM_BUILD ? _init_escalate!(T, st) :
            Base.inferencebarrier(_init_escalate!)(T, st)::Bool)
    end
    if check_start
        # The Taylor solves leave the initial Newton correction in T.Δx.
        # A large correction can be rounding error on an ill-conditioned start.
        valid = init_ok && _valid_start_correction(st.x, T.Δx)
        if init_ok && !valid && precision_level(T) == 0 && supports_extended_precision(T.homotopy) &&
                T.options.max_precision !== :float64
            init_ok = @static WASM_BUILD ? _init_escalate!(T, st) :
                Base.inferencebarrier(_init_escalate!)(T, st)::Bool
            valid = init_ok && _valid_start_correction(st.x, T.Δx)
        end
        if !valid || !_consistent_start(T, st.x)
            singular = !init_ok && st.solves == 0 && all(isfinite, st.x) && all(isfinite, T.U)
            code = singular ? :terminated_invalid_startvalue_singular_jacobian :
                :terminated_invalid_startvalue
            return TrackerResult(code, st.x, 0.0, NaN, 0, 0, st.factorizations, st.solves,
                nothing, :invalid_start, 0, NaN, nothing)
        end
    elseif !init_ok
        return TrackerResult(:terminated_nonfinite, st.x, 0.0, NaN, 0, 0,
            st.factorizations, st.solves)
    end
    drive_line(T, st, limit, pause, blowup_σ, blowup_thresh, dd_limit, extension; cost_limit)
end
Base.@nospecializeinfer @inline track_line(T::Tracker, @nospecialize(x₀::AbstractVector),
        limit::Int, ::Val{P}, args...; kw...) where {P} =
    track_line(T, x₀, limit, P::Bool, args...; kw...)


@inline _rung_cost_weight(rung::Int) =
    rung == F64 ? 1 : (rung == F64_DD_RESIDUAL ? 2 : (rung == DOUBLE_DOUBLE ? 15 : 150))

@inline function _coords_blew_up(x::Vector{ComplexF64}, s::Vector{Float64})
    @inbounds for j in eachindex(x)
        sj = s[j] > 0.0 ? s[j] : 1.0
        abs(x[j]) > 1e4 * sj && return true
    end
    false
end

# Use the proposed point and the previous step size, before growth or a
# precision change. Both drivers must take this decision at the same time.
@inline _tau_scales(st, r, t) = (min(st.Δt, r), t > 0.0 ? min(t, r) : r)

@inline function _needs_tau_refresh(rung, max_level, τ, τ_prev, scale_t, t_end_min)
    if rung == F64
        max_level ≥ 1 && (τ < 1e-6 * scale_t || τ < 1e-6 * t_end_min)
    elseif rung == F64_DD_RESIDUAL
        max_level ≥ 1 && (τ < 1e-5 * scale_t || τ < 1e-5 * t_end_min)
    else
        τ < 1e-4 * scale_t ||
            (isfinite(τ_prev) && τ_prev > 0.0 && τ < 0.05 * τ_prev) ||
            τ < 1e-4 * t_end_min
    end
end

@inline function _commit_history!(st, h, rules)
    rules.triggered_probe && _commit_probe!(st, rules)
    _use_det(rules) && _det_commit!(st, h, rules)
    nothing
end

@inline function _advance_step!(st, t_now, opts, τ, iters, nrm, Θ, rung, h,
        rules, in_endgame_seg, κ̂)
    _record_accepted!(st, t_now, opts, τ, iters, nrm, rung)
    # Continuous Θ-based step recovery (Float64 rung only; escalated DD/QD rungs
    # keep the conservative successes_to_grow cadence for extreme cancellation peaks).
    if rung == F64
        apply_f64_step_growth!(st, iters, Θ, opts)
        rules.limit_growth && (st.Δt = min(st.Δt, 2h))
    elseif st.successes ≥ opts.successes_to_grow
        # On well-conditioned extended rungs during main tracking (κ̂ ≤ 1e10), avoid
        # blindly doubling Δt into a tight curvature wall when Newton needed ≥3 iters
        # AND contracted poorly (Θ ≥ 0.2) near β·τ; never permanently freeze Δt when
        # contraction is fast (Θ < 0.05, even at iters == 3 on DD/QD) or Δt ≪ β·τ.
        grow = if rung < DOUBLE_DOUBLE || in_endgame_seg || κ̂ > 1e10 || iters == 1 ||
                !isfinite(Θ) || Θ < 0.05
            2.0
        elseif Θ < 0.2 || (opts.trust_region && st.Δt < 0.25 * st.β_eff * τ)
            1.25
        else
            1.0
        end
        if grow > 1.0
            st.Δt = min(1.0, st.Δt * grow)
            st.β_eff < opts.β_τ && (st.β_eff = min(opts.β_τ, st.β_eff * 1.08))
        end
        st.successes = 0
    end
    nothing
end

# Cold out-of-line trust-region τ refresh / DD-QD probe helper so `drive_line`'s hot
# Float64 loop stays compact in LLVM IR and instruction cache.
@noinline function _refresh_tau_cold!(T::Tracker, st::TrackState, at, r′::Float64,
        scale_t::Float64, t_end_min::Float64, max_level::Int)::Bool
    rung_t = T.rung[]
    if st.tau_refresh_skip > 0
        st.tau_refresh_skip -= 1
        return true
    end
    if rung_t == F64 || rung_t == F64_DD_RESIDUAL
        _probe_tau_dd!(T, T.x̂, at, st)
        return true
    end
    τ_before = T.τ[]
    if rung_t == DOUBLE_DOUBLE
        D = dd_buffer(T)
        ok_p = _polish_ext_point!(T, D, D.x̂, at, st, 4, 1e-28; reuse_at = true, sync_xhat = true)
        accepted_ok = ok_p && taylor_coefficients!(T, D.x̂, at, st; reuse_at = true)
        if accepted_ok && T.τ[] ≥ 1.5 * τ_before
            st.tau_refresh_backoff = 8
            st.tau_refresh_skip = 0
        elseif max_level ≥ 2 && accepted_ok &&
                (T.τ[] < 1e-4 * scale_t || T.τ[] < 1e-4 * t_end_min)
            # Probe QD if DD Taylor is itself cancelling on an extreme cluster.
            T.rung[] = QUAD_DOUBLE
            st.mixed_predictor = false
            if Base.inferencebarrier(_qd_probe_refresh!)(T, D, at, st)::Bool && T.τ[] ≥ 4.0 * τ_before
                st.last_change = st.accepted
                st.clean_steps = 0
                st.tau_refresh_backoff = 8
                st.tau_refresh_skip = 0
            else
                T.rung[] = DOUBLE_DOUBLE
                accepted_ok = taylor_coefficients!(T, D.x̂, at, st)
                st.tau_refresh_skip = st.tau_refresh_backoff
                st.tau_refresh_backoff = min(st.tau_refresh_backoff * 2, 64)
            end
        else
            st.tau_refresh_skip = st.tau_refresh_backoff
            st.tau_refresh_backoff = min(st.tau_refresh_backoff * 2, 64)
        end
        return accepted_ok
    end
    st.mixed_predictor = false
    accepted_ok = Base.inferencebarrier(_qd_refresh_taylor!)(T, qd_buffer(T), at, st)::Bool
    if accepted_ok && T.τ[] ≥ 1.5 * τ_before
        st.tau_refresh_backoff = 8
        st.tau_refresh_skip = 0
    else
        st.tau_refresh_skip = st.tau_refresh_backoff
        st.tau_refresh_backoff = min(st.tau_refresh_backoff * 2, 64)
    end
    accepted_ok
end

@noinline function _dd_escalate!(T::Tracker, x::Vector{ComplexF64}, here, st::TrackState)::Bool
    D = dd_buffer(T)
    D.x .= x
    if extended_newton_update!(T, D, D.x, here, st) &&
            taylor_coefficients!(T, D.x, here, st; reuse_at = true)
        _det_reanchor!(st, D.LU, 1)
        return true
    end
    false
end

@noinline function _drive_line_start_clock!(T::Tracker, st::TrackState, opts::TrackerOptions,
        limit::Int, pause::Bool, @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}}),
        blowup_thresh::Float64, dd_limit::Int, @nospecialize(extension::Union{Nothing,RetryExtension}),
        steps_entry::Int)
    _drive_line_core!(T, st, opts, limit, pause, blowup_σ, blowup_thresh, dd_limit,
        extension, steps_entry, Val(true))
end

# Build a trial expansion in separate storage. On acceptance it is already
# active. On rejection restore both the native and the Float64 coefficients.
@inline _exchange_tx!(B) = ((B.tx, B.spare_tx) = (B.spare_tx, B.tx); nothing)
@inline function _exchange_expansion!(T::Tracker, rung)
    _exchange_tx!(T)
    if rung == DOUBLE_DOUBLE
        _exchange_tx!(dd_buffer(T))
    elseif rung == QUAD_DOUBLE
        Base.inferencebarrier(_exchange_tx!)(qd_buffer(T))
    end
    nothing
end

@inline function _check_deescalation!(T, st, at_now, opts, iters, nrm, Θ, κ̂, τ_prev)
    rung = T.rung[]
    cond_lim = rung == QUAD_DOUBLE ? DEESC_QD_COND : DEESC_DD_COND
    # A small Newton correction alone does not justify reducing precision
    # while the trust radius is shrinking towards a cancellation peak.
    clean = (!opts.trust_region || T.τ[] >= min(τ_prev, st.r)) &&
        iters ≤ 2 && nrm ≤ opts.newton_tol &&
        (isnan(Θ) || Θ < DEESC_CONTRACTION) && κ̂ < cond_lim &&
        (rung == DOUBLE_DOUBLE || !opts.trust_region || st.mixed_predictor)
    if clean
        st.clean_steps += 1
        if st.clean_steps ≥ st.deesc_threshold
            @static if WASM_BUILD
                try_deescalate!(T, at_now, st)
            else
                Base.inferencebarrier(try_deescalate!)(T, at_now, st)
            end
        end
    else
        st.clean_steps = 0
    end
    nothing
end

# The caller owns the tracker until resumption: its SegmentState, Taylor coefficients,
# precision, weights and trust region stay on T alongside the TrackState checkpoint `st`.
Base.@nospecializeinfer function drive_line(T::Tracker, st::TrackState, limit::Int, pause::Bool = false,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T.options.max_dd_steps,
        @nospecialize(extension::Union{Nothing,RetryExtension} = nothing);
        cost_limit::Int = T.options.max_cost_units)
    opts = _limit_cost(T.options, cost_limit)
    x = st.x
    t_entry = st.start_clock ? st.t : 1.0 - st.r
    T.rung[] <= F64_DD_RESIDUAL && _initial_checkpoint!(st, opts, T.τ[], t_entry)
    if blowup_σ !== nothing && st.r > 0.0 &&
            _hit_diverging_blowup(T, x, st.r, blowup_σ::Vector{Float64}, blowup_thresh)
        return st
    end
    steps_entry = st.accepted + st.rejected
    if st.start_clock
        @static if WASM_BUILD
            return _drive_line_start_clock!(T, st, opts, limit, pause, blowup_σ,
                blowup_thresh, dd_limit, extension, steps_entry)
        else
            return Base.inferencebarrier(_drive_line_start_clock!)(T, st, opts, limit, pause,
                blowup_σ, blowup_thresh, dd_limit, extension, steps_entry)
        end
    end
    _drive_line_core!(T, st, opts, limit, pause, blowup_σ, blowup_thresh, dd_limit,
        extension, steps_entry, Val(false))
end

Base.@nospecializeinfer @noinline function _drive_line_core!(T::Tracker, st::TrackState, opts::TrackerOptions,
        limit::Int, pause::Bool, @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}}),
        blowup_thresh::Float64, dd_limit::Int, @nospecialize(extension::Union{Nothing,RetryExtension}),
        steps_entry::Int,
        ::Val{SC}) where {SC}
    status = :success
    max_level = max(MAX_LEVEL[opts.max_precision], precision_level(T))
    x = st.x
    in_endgame_seg = opts.mode !== :main
    rules = _active_rules(T.homotopy, opts)
    at_target = _segment_ends_at_target(T.seg)
    poles = segment_poles(T.homotopy, T.seg)
    use_det = _use_det(rules)
    if st.accepted == st.rejected == 0
        if use_det && (st.history === nothing || !st.history.det_has_curr)
            _det_init_scalar!(st, T)
            (rules.det_slope || rules.triggered_probe) && _had_record_scalar!(st, T, true)
        end
        rules.triggered_probe && !_has_probe(st) && _freeze_probe!(st, T.w)
        _use_probe(rules) && !_has_probe(st) && _scalar_probe!(T, st, true)
    end
    while st.r > 0.0
        rung_now = T.rung[]
        if _work_limit(st, opts, limit) ||
                _rung_cost_weight(rung_now) > opts.max_cost_units - st.cost_units ||
                (rung_now == DOUBLE_DOUBLE && st.dd_steps ≥ dd_limit &&
                    (dd_limit ≥ opts.max_dd_steps || st.r > 1e-12 || st.dd_steps ≥ dd_limit + 15)) ||
                (rung_now == QUAD_DOUBLE && st.qd_steps ≥ opts.max_qd_steps)
            pause && return st
            status = :max_steps
            if extension !== nothing
                ext = extension::RetryExtension
                if ext.stop === nothing
                    stop = _line_result(T, st, status, steps_entry)
                    _can_extend(stop) || return stop
                    ext.stop = stop
                    # The result owns the old x. All other mutable result data was
                    # copied by _line_result. Keep the progress window, even if the
                    # second limit is less than 25 steps away.
                    x = st.x = copy(x)
                    opts = ext.limits
                    limit = opts.max_steps
                    dd_limit = opts.max_dd_steps
                    status = :success
                    continue
                end
            end
            break
        end
        regular_f64 = rung_now == F64 && !st.start_clock
        Δs, q, has_q, τ_fwd, promote = _step_plan(T.tx.data, T.w, st, T.τ[], opts,
            rules, at_target, rung_now, poles)
        if promote && _rung_cost_weight(F64_DD_RESIDUAL) > opts.max_cost_units - st.cost_units
            pause && return st
            status = :max_steps
            break
        end
        if promote
            T.rung[] = rung_now = F64_DD_RESIDUAL
            regular_f64 = false
            st.last_change = st.accepted
            st.clean_steps = 0
        end
        if _need_start_clock(Δs, st, segment_endpoints(T.seg)[1], T.homotopy)
            st.t = 1 - st.r
            st.start_clock = true
            if !SC
                @static if WASM_BUILD
                    return _drive_line_start_clock!(T, st, opts, limit, pause, blowup_σ,
                        blowup_thresh, dd_limit, extension, steps_entry)
                else
                    return Base.inferencebarrier(_drive_line_start_clock!)(T, st, opts, limit, pause,
                        blowup_σ, blowup_thresh, dd_limit, extension, steps_entry)
                end
            end
        end
        if rung_now == DOUBLE_DOUBLE
            st.dd_steps += 1
        elseif rung_now == QUAD_DOUBLE
            st.qd_steps += 1
        end
        use_sc = SC && st.start_clock
        if _step_too_small(Δs, st, opts)
            status = :step_size_too_small
            break
        end
        st.cost_units += _rung_cost_weight(rung_now)
        t′ = use_sc ? min(st.t + Δs, 0.5) : 0.0
        r′ = use_sc ? 1 - t′ : max(0.0, st.r - Δs)
        at = SC ? (st.start_clock ? StartTime(t′) : r′) : r′
        h = use_sc ? t′ - st.t : st.r - r′
        # Record the limited trial for path_info, even if the corrector rejects it.
        st.last_trial_step = h
        if regular_f64 && rules.shared_predictor
            _regular_predict!(T.x̂, T.tx.data, h, q, has_q)
        else
            predict!(T, h)
        end
        converged, nrm, Θ, iters = correct!(T, at, st, rules)
        if rung_now < DOUBLE_DOUBLE
            Θ = _record_contraction!(st, nrm, Θ, opts)
        else
            st.last_contraction = Θ
        end
        if converged && (use_det || _use_probe(rules))
            factor = 1.0
            danger = false
            if use_det
                (rules.det_slope || rules.triggered_probe) && _had_record_scalar!(st, T, false)
                factor, danger = _det_trial_check(st, h, length(T.w), τ_fwd, rules, opts.newton_tol)
            end
            action = factor == 1 ? _probe_action(rules, st, danger) : :skip
            if action !== :skip
                hit = _scalar_probe!(T, st, false, action === :arm)
                factor = _probe_factor!(rules, st, danger, hit)
            end
            if factor < 1
                _regular_retry!(st, factor, h)
                continue
            end
        end
        if !converged && st.mixed_predictor
            # Rebuild at the unmodified native QD accepted point: correct! overwrote the QD LU.
            # Retry with the full predictor before shrinking the step or declaring a stall,
            # and back off mixed_predictor exponentially to avoid alternating fail/retry loops.
            _clear_trial_state!(st)
            st.mixed_predictor = false
            st.mixed_skip = st.mixed_backoff
            st.mixed_backoff = min(st.mixed_backoff * 2, 16)
            st.clean_steps = 0
            st.rejected += 1
            here = SC ? (st.start_clock ? StartTime(st.t) : st.r) : st.r
            if !Base.inferencebarrier(_qd_retry_mixed!)(T, qd_buffer(T), here, st)::Bool
                status = :terminated_nonfinite
                break
            end
            st.Δt = h
            continue
        end
        κ̂ = 0.0
        if converged
            rung = T.rung[]
            if rung == DOUBLE_DOUBLE
                κ̂ = cond_lower_bound(T, nrm)
                polish_extended!(T, dd_buffer(T), at, nrm, κ̂, Θ, st)
            elseif rung == QUAD_DOUBLE
                κ̂ = cond_lower_bound(T, nrm)
                Base.inferencebarrier(polish_extended!)(T, qd_buffer(T), at, nrm, κ̂, Θ, st)
            elseif opts.polish_cond < Inf
                @static if WASM_BUILD
                    polish!(T, at, nrm, st)
                else
                    Base.inferencebarrier(polish!)(T, at, nrm, st)
                end
            end
        end
        # Taylor coefficients at the accepted point with the last Newton factorization,
        # taken one converged update (≤ newton_tol in the weighted norm) before x̂, as v2
        # does; no refactor at the accepted point
        trial_rung = T.rung[]
        trial_expansion = converged && r′ > 0
        τ_prev = T.τ[]
        trial_expansion && _exchange_expansion!(T, trial_rung)
        was_mixed = st.mixed_predictor
        st.mixed_predictor = false
        if converged && was_mixed
            st.mixed_backoff = 2
        end
        if converged && T.rung[] == QUAD_DOUBLE && opts.trust_region && r′ > 0 &&
                κ̂ < QD_MIXED_TAYLOR_COND
            if st.mixed_skip > 0
                st.mixed_skip -= 1
            else
                # Only the Taylor RHS uses DD; Jacobian, solves and verification stay QD, and
                # Q.tx keeps the full 212-bit base point Q.x̂. Bypassed once κ̂ >= 1e12 because
                # x_3 loses up to 4*log10(κ) digits against ε_DD ≈ 5e-32.
                Base.inferencebarrier(_qd_mixed_taylor!)(T, qd_buffer(T), at, h, r′, st)
            end
        end
        accepted_ok = if converged
            if r′ == 0.0 || st.mixed_predictor
                true
            elseif T.rung[] == DOUBLE_DOUBLE
                taylor_coefficients!(T, dd_buffer(T).x̂, at, st; reuse_at = true)
            elseif T.rung[] == QUAD_DOUBLE
                Base.inferencebarrier(_qd_full_taylor!)(T, qd_buffer(T), at, st)::Bool
            else
                taylor_coefficients!(T, T.x̂, at, st; reuse_at = true)
            end
        else
            false
        end
        # When trust region τ collapses orders of magnitude below min(Δt, r′) or suddenly
        # drops relative to the previous step / distance to segment ends, a stale Jacobian
        # (or Float64/DD Taylor cancellation) can collapse τ by 10^5× on tight root clusters
        # (e.g. Imbach-Pan-Yap) even though Newton still accepts tiny steps. Refresh at the
        # converged point (or probe DD/QD with bit-exact rollback) and back off exponentially
        # if τ is a genuine nearby pole/singularity.
        if accepted_ok && opts.trust_region && r′ > 0
            rung_t = T.rung[]
            scale_t, t_end_min = _tau_scales(st, r′, use_sc ? t′ : 1.0 - r′)
            if _needs_tau_refresh(rung_t, max_level, T.τ[], τ_prev, scale_t, t_end_min)
                accepted_ok = @static WASM_BUILD ?
                    _refresh_tau_cold!(T, st, at, r′, scale_t, t_end_min, max_level) :
                    Base.inferencebarrier(_refresh_tau_cold!)(T, st, at, r′, scale_t, t_end_min, max_level)::Bool
            end
        end
        if trial_expansion && !accepted_ok
            _exchange_expansion!(T, trial_rung)
            T.rung[] = trial_rung
            T.τ[] = τ_prev
            st.mixed_predictor = was_mixed
        end
        if accepted_ok
            rung = T.rung[]
            if rung == DOUBLE_DOUBLE
                D = dd_buffer(T)
                D.x .= D.x̂
                @inbounds for i in eachindex(x); x[i] = ComplexF64(D.x[i]); end
            elseif rung == QUAD_DOUBLE
                Base.inferencebarrier(_qd_accept_x!)(x, qd_buffer(T))
            else
                x .= T.x̂
            end
            st.r = r′
            st.t = t′
            SC && (st.start_clock &= st.t < 0.5)
            update_weights!(T, x)
            _commit_history!(st, h, rules)
            if use_det
                if rung != rung_now
                    _det_reanchor!(st, rung == DOUBLE_DOUBLE ? dd_buffer(T).LU :
                        (rung == QUAD_DOUBLE ? qd_buffer(T).LU : T.LU), 1)
                elseif r′ > 0.0
                    if rung <= F64_DD_RESIDUAL
                        _qr_maybe_reanchor!(st, T.LU, 1)
                    elseif rung == DOUBLE_DOUBLE
                        _qr_maybe_reanchor!(st, dd_buffer(T).LU, 1)
                    else
                        Base.inferencebarrier(_qr_maybe_reanchor!)(st, qd_buffer(T).LU, 1)
                    end
                end
            end
            t_now = (SC && st.start_clock) ? st.t : 1.0 - st.r
            _advance_step!(st, t_now, opts, T.τ[], iters, nrm, Θ, rung, h,
                regular_f64 ? rules : _REGULAR_OFF, in_endgame_seg, κ̂)
            if rung ≥ DOUBLE_DOUBLE && r′ > 0.0
                at_now = SC && st.start_clock ? StartTime(st.t) : st.r
                _check_deescalation!(T, st, at_now, opts, iters, nrm, Θ, κ̂, τ_prev)
            end
            if blowup_σ !== nothing && r′ > 0.0 &&
                    _hit_diverging_blowup(T, x, st.r, blowup_σ::Vector{Float64}, blowup_thresh)
                return st
            end
        else
            here = SC && st.start_clock ? StartTime(st.t) : st.r
            retry = _retry_step!(T, st, opts, h, here, nrm, Θ, converged, max_level)
            if retry !== :retry
                status = retry
                break
            end
        end
    end
    _line_result(T, st, status, steps_entry)
end
@inline drive_line(T::Tracker, st::TrackState, limit::Int, ::Val{P}, args...) where {P} =
    drive_line(T, st, limit, P::Bool, args...)

@inline function _stall_test(st, opts, nrm, Θ)
    noise = nrm <= opts.stall_factor * opts.newton_tol && Θ >= NOISE_CONTRACTION
    noise, noise || st.failures + 1 >= opts.stall_rejections
end

# Only inspect the factorization if the cheaper stall tests cannot decide.
@inline _ill_conditioned(T) = @static WASM_BUILD ? _rule_a_violated(T) :
    Base.inferencebarrier(_rule_a_violated)(T)::Bool

function _retry_rung(T, st, opts, max_level)
    rung = T.rung[]
    if rung == F64 && opts.residual === :adaptive
        # A more accurate residual cannot repair a singular Float64 factorization.
        return max_level ≥ 1 && _ill_conditioned(T) ? DOUBLE_DOUBLE : F64_DD_RESIDUAL
    end
    level = precision_level(T)
    level ≥ max_level && return rung
    if st.accepted > st.last_change ||
            (rung >= F64_DD_RESIDUAL && st.failures + 1 ≥ opts.stall_rejections) ||
            _ill_conditioned(T)
        return level + 2 # Next precision level with its own residual.
    end
    rung
end

@noinline function _retry_step!(T::Tracker, st::TrackState, opts, h, here, nrm, Θ,
        converged, max_level)
    noise, stalled = _stall_test(st, opts, nrm, Θ)
    old = T.rung[]
    # A well-conditioned DD path in the main segment can need several smaller steps.
    if !converged && opts.mode === :main && old == DOUBLE_DOUBLE &&
            extended_cond_lower_bound(dd_buffer(T), T.w, nrm) ≤ 1e10
        stalled = (noise && st.failures ≥ 1 && nrm ≤ 1e-12) || st.failures + 1 ≥ 6
    end
    next = stalled ? _retry_rung(T, st, opts, max_level) : old
    if next == old
        return _reject_step!(st, opts, h, T.τ[], old == F64, noise && precision_level(T) == max_level)
    end

    # Retry the same step from the accepted point. Rebuild Taylor coefficients
    # only if the precision of the factorization changes.
    _clear_trial_state!(st)
    T.rung[] = next
    st.β_eff = opts.β_τ
    st.last_change = st.accepted
    st.clean_steps = 0
    st.rejected += 1
    st.successes = st.failures = 0
    st.Δt = h
    next == F64_DD_RESIDUAL && return :retry
    if st.last_deesc ≥ 0 && st.accepted - st.last_deesc ≤ 2 * st.deesc_threshold
        st.deesc_threshold = min(st.deesc_threshold * 2, DEESC_MAX)
    end
    ok = if next == DOUBLE_DOUBLE
        @static WASM_BUILD ? _dd_escalate!(T, st.x, here, st) :
            Base.inferencebarrier(_dd_escalate!)(T, st.x, here, st)::Bool
    else
        Base.inferencebarrier(_qd_escalate!)(T, qd_buffer(T), old, st.x, here, st)::Bool
    end
    ok ? :retry : :terminated_nonfinite
end

@inline function _initial_checkpoint!(st, opts, τ, t)
    if isnan(st.chk_t1) && all(isfinite, st.x) && (!opts.trust_region || τ >= 1e-3)
        st.chk_t1 = t
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@inline function _record_accepted!(st, t, opts, τ, iters, nrm, rung)
    st.accepted += 1
    st.successes += 1
    st.stalls = st.failures = 0
    steps = st.accepted + st.rejected
    if steps - st.step_mark >= 25
        st.t_win_prev = st.t_win_cur
        st.t_win_cur = t
        st.step_mark = steps
    end
    if st.r > 0 && rung <= F64_DD_RESIDUAL && iters <= 2 && nrm <= opts.newton_tol &&
            (!opts.trust_region || τ >= 1e-3) && (isnan(st.chk_t1) || t - st.chk_t1 >= 0.02)
        if !isnan(st.chk_t1)
            st.chk_t2 = st.chk_t1
            copyto!(st.chk_x2, st.chk_x1)
        end
        st.chk_t1 = t
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@inline function _budget_stalled(st, opts, τ, t, rung, steps_entry)
    steps = st.accepted + st.rejected
    progress = t - (steps - st.step_mark >= 15 ? st.t_win_cur : st.t_win_prev)
    (((opts.trust_region && τ < 1e-4) || st.Δt < 1e-4) && progress < 1e-3) ||
        (rung >= DOUBLE_DOUBLE && progress < 5e-4 && t < 0.9 && steps - steps_entry >= 25)
end

@inline function _classify_exit_reason(status::Symbol, x::Vector{ComplexF64},
        s::Vector{Float64}, stalled_now::Bool)
    if status === :success
        return :ok
    elseif status === :terminated_nonfinite
        return :nonfinite
    elseif status === :accuracy_limit
        return :accuracy_limit
    elseif status === :step_size_too_small
        return _coords_blew_up(x, s) ? :divisor_blowup : :pinched_singularity
    elseif status === :max_steps
        return !stalled_now ? :budget_progressing :
            (_coords_blew_up(x, s) ? :divisor_blowup : :pinched_singularity)
    end
    _default_exit_reason(status)
end

@inline function _pick_checkpoint(st::TrackState, status::Symbol, t_end::Float64)
    status === :success && return (NaN, nothing)
    if !isnan(st.chk_t1) && t_end - st.chk_t1 ≥ 0.005
        return (st.chk_t1, copy(st.chk_x1))
    elseif !isnan(st.chk_t2) && t_end - st.chk_t2 ≥ 0.005
        return (st.chk_t2, copy(st.chk_x2))
    elseif !isnan(st.chk_t1) && t_end - st.chk_t1 ≥ 1e-4
        return (st.chk_t1, copy(st.chk_x1))
    end
    (NaN, nothing)
end

# A new segment can overwrite the active buffer during initialization.
function _copy_extended_point(T::Tracker)
    if EXTENDED_TRACKING && T.rung[] == DOUBLE_DOUBLE
        copy(dd_buffer(T).x)
    elseif EXTENDED_TRACKING && T.rung[] == QUAD_DOUBLE
        Base.inferencebarrier(_qd_copy_x)(qd_buffer(T))::ExtPoint
    else
        nothing
    end
end

function _line_result(T::Tracker, st::TrackState, status, steps_entry)
    opts, x = T.options, st.x
    # last Newton update of the final (rejected) attempt if tracking stopped
    status, accuracy = status === :success ? refine_endpoint!(T, x, st) :
        (status, weighted_norm(T.Δx, T.w))
    x_ext = _copy_extended_point(T)
    t_end = st.start_clock ? st.t : 1.0 - st.r
    r_end = st.start_clock ? 1.0 - st.t : st.r
    stalled_now = status === :max_steps &&
        _budget_stalled(st, opts, T.τ[], t_end, T.rung[], steps_entry)
    reason = _classify_exit_reason(status, x, T.s, stalled_now)
    chk_t, chk_x = _pick_checkpoint(st, status, t_end)
    TrackerResult(status, x, t_end, accuracy, st.accepted,
        st.rejected, st.factorizations, st.solves, x_ext,
        reason, st.cost_units, chk_t, chk_x, r_end)
end
