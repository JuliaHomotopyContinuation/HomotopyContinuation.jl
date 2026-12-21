# Only the solve pipeline can request one extension of a scalar retry. All
# numerical settings and the route stay fixed. Preserve the original stop for
# the attempt log and for conflict checks before the expanded-budget stage.
mutable struct RetryExtension{Tag}
    limits::TrackerOptions{Tag}
    stop::Union{Nothing,PathResult}
end

_can_extend(r::PathResult) = r.reason === :budget_progressing && r.t ≥ 0.5

# With a supplied workspace, the result borrows workspace.x until the next
# call. Public track() keeps its usual independent result for each path.
Base.@nospecializeinfer function track_line(T::Tracker{H,Seg,L,Tag},
        @nospecialize(x₀::AbstractVector),
        limit::Int = T.options.max_steps,
        pause::Bool = false,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T.options.max_dd_steps,
        @nospecialize(extension::Union{Nothing,RetryExtension{Tag}} = nothing);
        @nospecialize(workspace::Union{Nothing,TrackState} = nothing)) where {H,Seg,L,Tag}
    _track_line_impl(T, x₀, limit, pause, blowup_σ, blowup_thresh, dd_limit, extension, workspace)
end

Base.@nospecializeinfer @noinline function _track_line_impl(T::Tracker,
        @nospecialize(x₀::AbstractVector), limit::Int, pause::Bool,
        @nospecialize(blowup_σ), blowup_thresh::Float64, dd_limit::Int,
        @nospecialize(extension), @nospecialize(workspace))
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
    opts.floor === :start_set && all(iszero, T.s) &&
        throw(ArgumentError("floor = :start_set needs set_scale!(tracker, starts)"))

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
    if !init_ok
        return PathResult(:terminated_nonfinite, st.x, 0.0, NaN, 0, 0,
            st.factorizations, st.solves)
    end
    drive_line(T, st, limit, pause, blowup_σ, blowup_thresh, dd_limit, extension)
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
        steps_entry::Int, step_mark::Int, t_win_prev::Float64, t_win_cur::Float64)
    _drive_line_core!(T, st, opts, limit, pause, blowup_σ, blowup_thresh, dd_limit,
        extension, steps_entry, step_mark, t_win_prev, t_win_cur, Val(true))
end

# The caller owns the tracker until resumption: its SegmentState, Taylor coefficients,
# precision, weights and trust region stay on T alongside the TrackState checkpoint `st`.
Base.@nospecializeinfer function drive_line(T::Tracker, st::TrackState, limit::Int, pause::Bool = false,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T.options.max_dd_steps,
        @nospecialize(extension::Union{Nothing,RetryExtension} = nothing))
    opts = T.options
    x = st.x
    if st.cost_units == 0 && (st.accepted + st.rejected) > 0
        # Batch tracker runs pure F64 (weight 1/step) and hands off before escalating.
        st.cost_units = st.accepted + st.rejected
    end
    t_entry = st.start_clock ? st.t : 1.0 - st.r
    if isnan(st.chk_t1) && T.rung[] ≤ F64_DD_RESIDUAL && all(isfinite, x) &&
            (!opts.trust_region || T.τ[] ≥ 1e-3)
        st.chk_t1 = t_entry
        copyto!(st.chk_x1, x)
    end
    if blowup_σ !== nothing && st.r > 0.0 &&
            _hit_diverging_blowup(T, x, st.r, blowup_σ::Vector{Float64}, blowup_thresh)
        return st
    end
    steps_entry = st.accepted + st.rejected
    if st.start_clock
        @static if WASM_BUILD
            return _drive_line_start_clock!(T, st, opts, limit, pause, blowup_σ,
                blowup_thresh, dd_limit, extension, steps_entry, steps_entry, t_entry, t_entry)
        else
            return Base.inferencebarrier(_drive_line_start_clock!)(T, st, opts, limit, pause,
                blowup_σ, blowup_thresh, dd_limit, extension, steps_entry, steps_entry, t_entry, t_entry)
        end
    end
    _drive_line_core!(T, st, opts, limit, pause, blowup_σ, blowup_thresh, dd_limit,
        extension, steps_entry, steps_entry, t_entry, t_entry, Val(false))
end

Base.@nospecializeinfer @noinline function _drive_line_core!(T::Tracker, st::TrackState, opts::TrackerOptions,
        limit::Int, pause::Bool, @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}}),
        blowup_thresh::Float64, dd_limit::Int, @nospecialize(extension::Union{Nothing,RetryExtension}),
        steps_entry::Int, step_mark::Int, t_win_prev::Float64, t_win_cur::Float64,
        ::Val{SC}) where {SC}
    status = :success
    max_level = max(MAX_LEVEL[opts.max_precision], precision_level(T))
    x = st.x
    in_endgame_seg = opts.mode !== :main
    active = _regular_active(T.homotopy, opts, T.boundary_forcing, segment_endpoints(T.seg)...)
    rules = active ? _selected_regular(opts) : _REGULAR_OFF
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
        if st.accepted + st.rejected ≥ limit ||
                (st.cost_units ≥ opts.max_cost_units &&
                    (dd_limit ≥ opts.max_dd_steps || st.r > 1e-12)) ||
                (rung_now == DOUBLE_DOUBLE && st.dd_steps ≥ dd_limit &&
                    (dd_limit ≥ opts.max_dd_steps || st.r > 1e-12 || st.dd_steps ≥ dd_limit + 15)) ||
                (rung_now == QUAD_DOUBLE && st.qd_steps ≥ opts.max_qd_steps)
            pause && return st
            status = :max_steps
            if extension !== nothing
                ext = extension::RetryExtension
                if ext.stop === nothing
                    stop = _line_result(T, st, status, steps_entry, step_mark, t_win_prev, t_win_cur)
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
        Δs = opts.trust_region ? min(st.Δt, st.β_eff * T.τ[]) : st.Δt
        regular_f64 = rung_now == F64 && !st.start_clock
        q = zero(ComplexF64)
        has_q = false
        τ_fwd = T.τ[]
        if _use_fit(rules)
            if regular_f64
                Δs, q, has_q, τ_fwd = _regular_step_fast(T.tx.data, T.w, st, T.τ[], rules)
            elseif rules.forward_small_radius || rules.triggered_probe
                _, _, _, τ_fwd = _regular_step_fast(T.tx.data, T.w, st, T.τ[], rules)
                rules.forward_small_radius && τ_fwd < T.τ[] && (Δs = min(Δs, st.β_eff * τ_fwd))
            end
        end
        τ_res = rules.forward_small_radius ? τ_fwd : T.τ[]
        if rules.adaptive_residual && rung_now == F64 && _guarded_residual(τ_res, opts, T.tx.data, T.w)
            T.rung[] = rung_now = F64_DD_RESIDUAL
            st.last_change = st.accepted
            st.clean_steps = 0
        end
        if rules.forward_small_radius
            Δs = _guarded_limit_fwd(Δs, τ_fwd, opts.newton_tol)
        end
        rules.det_slope && (Δs = _det_step_cap(st, Δs, rules))
        if (!SC || !st.start_clock) && Δs < 4 * eps() * st.r && st.r > 0.5 &&
                homotopy_is_linear_t(T.homotopy) && segment_endpoints(T.seg)[1] == 1
            st.t = 1 - st.r
            st.start_clock = true
            if !SC
                @static if WASM_BUILD
                    return _drive_line_start_clock!(T, st, opts, limit, pause, blowup_σ,
                        blowup_thresh, dd_limit, extension, steps_entry, step_mark, t_win_prev, t_win_cur)
                else
                    return Base.inferencebarrier(_drive_line_start_clock!)(T, st, opts, limit, pause,
                        blowup_σ, blowup_thresh, dd_limit, extension, steps_entry, step_mark, t_win_prev, t_win_cur)
                end
            end
        end
        if rung_now == DOUBLE_DOUBLE
            st.dd_steps += 1
        elseif rung_now == QUAD_DOUBLE
            st.qd_steps += 1
        end
        use_sc = SC && st.start_clock
        if !(Δs >= max(opts.min_step, 4 * eps() * (use_sc ? st.t : st.r))) ||
                (in_endgame_seg && st.r < 1e-10 && Δs < min(1e-12, 1e-8 * st.r) && st.failures ≥ 12)
            status = :step_size_too_small
            break
        end
        st.cost_units += _rung_cost_weight(rung_now)
        t′ = use_sc ? min(st.t + Δs, 0.5) : 0.0
        r′ = use_sc ? 1 - t′ : max(0.0, st.r - Δs)
        at = SC ? (st.start_clock ? StartTime(t′) : r′) : r′
        h = use_sc ? t′ - st.t : st.r - r′
        if regular_f64 && rules.shared_predictor
            _regular_predict!(T.x̂, T.tx.data, h, q, has_q)
        else
            predict!(T, h)
        end
        converged, nrm, Θ, iters = correct!(T, at, st, rules)
        if converged && (use_det || _use_probe(rules))
            factor = 1.0
            danger = false
            if use_det
                (rules.det_slope || rules.triggered_probe) && _had_record_scalar!(st, T, false)
                factor, danger = _det_trial_check(st, h, length(T.w), τ_fwd, rules)
            end
            if factor == 1
                if _check_probe(rules, st)
                    if _scalar_probe!(T, st, false)
                        factor = 0.5
                    elseif rules.triggered_probe && danger && st.accepted == 0 &&
                            st.history !== nothing && !st.history.probe_armed
                        # Step-1 probe already computed f.trial at t_1; hand it off to
                        # arm W for step 2 with zero extra evaluations or solves!
                        st.history.probe_pending_arm = true
                    end
                elseif rules.triggered_probe && danger
                    _scalar_probe!(T, st, false, true)
                end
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
        # rounding noise (see NOISE_CONTRACTION), or too many rejections in a row.
        # On DOUBLE_DOUBLE during main tracking (not endgame `c → 0` spirals) with moderate
        # condition number (κ̂ ≤ 1e10, e.g. tight rational-denominator basins like dpp_n4),
        # halve Δt in DD up to 6 times rather than escalating immediately into slow QD.
        noise = nrm ≤ opts.stall_factor * opts.newton_tol && Θ ≥ NOISE_CONTRACTION
        well_cond_dd = !converged && !in_endgame_seg && T.rung[] == DOUBLE_DOUBLE &&
            extended_cond_lower_bound(dd_buffer(T), T.w, nrm) ≤ 1e10
        stalled = if well_cond_dd
            (noise && st.failures ≥ 1 && nrm ≤ 1e-12) || st.failures + 1 ≥ 6
        else
            noise || st.failures + 1 ≥ opts.stall_rejections
        end
        # Taylor coefficients at the accepted point with the last Newton factorization,
        # taken one converged update (≤ newton_tol in the weighted norm) before x̂, as HC.jl
        # does; no refactor at the accepted point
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
        τ_prev = T.τ[]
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
            scale_t = min(st.Δt, r′)
            t_prog = use_sc ? t′ : (1.0 - r′)
            t_end_min = t_prog > 0.0 ? min(t_prog, r′) : r′
            need_tau_refresh = if rung_t == F64
                max_level ≥ 1 && (T.τ[] < 1e-6 * scale_t || T.τ[] < 1e-6 * t_end_min)
            elseif rung_t == F64_DD_RESIDUAL
                max_level ≥ 1 && (T.τ[] < 1e-5 * scale_t || T.τ[] < 1e-5 * t_end_min)
            else
                T.τ[] < 1e-4 * scale_t ||
                    (isfinite(τ_prev) && τ_prev > 0.0 && T.τ[] < 0.05 * τ_prev) ||
                    T.τ[] < 1e-4 * t_end_min
            end
            if need_tau_refresh
                accepted_ok = @static WASM_BUILD ?
                    _refresh_tau_cold!(T, st, at, r′, scale_t, t_end_min, max_level) :
                    Base.inferencebarrier(_refresh_tau_cold!)(T, st, at, r′, scale_t, t_end_min, max_level)::Bool
            end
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
            rules.triggered_probe && _commit_probe!(st, rules)
            use_det && _det_commit!(st, h, rules)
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
            st.accepted += 1
            st.successes += 1
            st.stalls = 0
            st.failures = 0
            t_now = (SC && st.start_clock) ? st.t : 1.0 - st.r
            if (st.accepted + st.rejected) - step_mark ≥ 25
                t_win_prev = t_win_cur
                t_win_cur = t_now
                step_mark = st.accepted + st.rejected
            end
            if r′ > 0.0 && rung ≤ F64_DD_RESIDUAL &&
                    iters ≤ 2 && nrm ≤ opts.newton_tol &&
                    (!opts.trust_region || T.τ[] ≥ 1e-3) &&
                    (isnan(st.chk_t1) || t_now - st.chk_t1 ≥ 0.02)
                if !isnan(st.chk_t1)
                    st.chk_t2 = st.chk_t1
                    copyto!(st.chk_x2, st.chk_x1)
                end
                st.chk_t1 = t_now
                copyto!(st.chk_x1, x)
            end
            # Continuous Θ-based step recovery (Float64 rung only; escalated DD/QD rungs
            # keep the conservative successes_to_grow cadence for extreme cancellation peaks).
            if rung == F64
                apply_f64_step_growth!(st, iters, Θ, opts)
                regular_f64 && rules.limit_growth && (st.Δt = min(st.Δt, 2h))
            elseif st.successes ≥ opts.successes_to_grow
                # On well-conditioned extended rungs during main tracking (κ̂ ≤ 1e10), avoid
                # blindly doubling Δt into a tight curvature wall when Newton needed ≥3 iters
                # AND contracted poorly (Θ ≥ 0.2) near β·τ; never permanently freeze Δt when
                # contraction is fast (Θ < 0.05, even at iters == 3 on DD/QD) or Δt ≪ β·τ.
                grow = if rung < DOUBLE_DOUBLE || in_endgame_seg || κ̂ > 1e10 || iters == 1 ||
                        !isfinite(Θ) || Θ < 0.05
                    2.0
                elseif Θ < 0.2 || (opts.trust_region && st.Δt < 0.25 * st.β_eff * T.τ[])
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
            if rung ≥ DOUBLE_DOUBLE && r′ > 0.0
                cond_lim = rung == QUAD_DOUBLE ? DEESC_QD_COND : DEESC_DD_COND
                clean = iters ≤ 2 && nrm ≤ opts.newton_tol &&
                    (isnan(Θ) || Θ < DEESC_CONTRACTION) && κ̂ < cond_lim &&
                    (rung == DOUBLE_DOUBLE || !opts.trust_region || st.mixed_predictor)
                if clean
                    st.clean_steps += 1
                    if st.clean_steps ≥ st.deesc_threshold
                        at_now = SC ? (st.start_clock ? StartTime(st.t) : st.r) : st.r
                        @static if WASM_BUILD
                            try_deescalate!(T, at_now, st)
                        else
                            Base.inferencebarrier(try_deescalate!)(T, at_now, st)
                        end
                    end
                else
                    st.clean_steps = 0
                end
            end
            if blowup_σ !== nothing && r′ > 0.0 &&
                    _hit_diverging_blowup(T, x, st.r, blowup_σ::Vector{Float64}, blowup_thresh)
                return st
            end
        elseif stalled && opts.residual === :adaptive && T.rung[] == F64
            rule_a = max_level ≥ 1 && (@static WASM_BUILD ? _rule_a_violated(T) :
                Base.inferencebarrier(_rule_a_violated)(T)::Bool)
            if rule_a
                # Rule A violated: Float64 Jacobian/LU is singular or corrupted (κ̂ > 1e12).
                # Bypass futile F64_DD_RESIDUAL and jump straight to DOUBLE_DOUBLE.
                if st.last_deesc ≥ 0 && st.accepted - st.last_deesc ≤ 2 * st.deesc_threshold
                    st.deesc_threshold = min(st.deesc_threshold * 2, DEESC_MAX)
                end
                T.rung[] = DOUBLE_DOUBLE
                st.β_eff = opts.β_τ
                st.last_change = st.accepted
                st.clean_steps = 0
                st.rejected += 1
                st.successes = st.failures = 0
                st.Δt = h
                here = SC ? (st.start_clock ? StartTime(st.t) : st.r) : st.r
                ok_dd = @static WASM_BUILD ? _dd_escalate!(T, x, here, st) :
                    Base.inferencebarrier(_dd_escalate!)(T, x, here, st)::Bool
                if !ok_dd
                    status = :terminated_nonfinite
                    break
                end
            else
                # Newton stalled at the Float64 rounding level: retry the same step with a
                # double-double residual, and keep it for the rest of the path
                T.rung[] = F64_DD_RESIDUAL
                st.β_eff = opts.β_τ
                st.last_change = st.accepted
                st.clean_steps = 0
                st.rejected += 1
                st.successes = st.failures = 0
                st.Δt = h
            end
        elseif stalled && precision_level(T) < max_level &&
                (st.accepted > st.last_change ||
                 (T.rung[] == F64_DD_RESIDUAL && st.failures + 1 ≥ opts.stall_rejections) ||
                 (@static WASM_BUILD ? _rule_a_violated(T) :
                    Base.inferencebarrier(_rule_a_violated)(T)::Bool))
            # still stalled with an exact residual: the Jacobian, LU and Taylor coefficients
            # need more precision. Raise it one level (preserving 106-bit state on DD → QD),
            # recompute the Taylor coefficients at the accepted point and retry the same step.
            old_rung = T.rung[]
            new_rung = precision_level(T) + 2 # the next level, with its own residual
            if st.last_deesc ≥ 0 && st.accepted - st.last_deesc ≤ 2 * st.deesc_threshold
                st.deesc_threshold = min(st.deesc_threshold * 2, DEESC_MAX)
            end
            T.rung[] = new_rung
            st.β_eff = opts.β_τ
            st.last_change = st.accepted
            st.clean_steps = 0
            st.rejected += 1
            st.successes = st.failures = 0
            st.Δt = h
            here = SC ? (st.start_clock ? StartTime(st.t) : st.r) : st.r
            ok_up = if new_rung == DOUBLE_DOUBLE
                @static WASM_BUILD ? _dd_escalate!(T, x, here, st) :
                    Base.inferencebarrier(_dd_escalate!)(T, x, here, st)::Bool
            else
                Base.inferencebarrier(_qd_escalate!)(T, qd_buffer(T), old_rung, x, here, st)::Bool
            end
            if !ok_up
                status = :terminated_nonfinite
                break
            end
        elseif noise && precision_level(T) == max_level && (st.stalls += 1) ≥ opts.accuracy_stalls
            # Newton keeps ending at rounding noise above the tolerance at the highest
            # precision allowed: tracking cannot continue. (Rejections in a row alone
            # are no evidence for this; they also come from too long steps.)
            st.clean_steps = 0
            st.rejected += 1
            status = :accuracy_limit
            break
        else
            pole_capped = iters != _MOTION_REJECTED && T.rung[] == F64 &&
                opts.trust_region && st.β_eff * T.τ[] ≤ st.Δt * 1.01
            st.clean_steps = 0
            st.rejected += 1
            st.failures += 1
            st.successes = 0
            if pole_capped
                # Rejection occurred at the trust-region ceiling: damp β_eff locally
                # (capped at 0.5 * β_τ) so high-curvature pinches stop bouncing off β_τ*τ.
                st.β_eff = max(0.5 * opts.β_τ, st.β_eff * 0.8)
            end
            st.Δt = h * 0.5
        end
    end
    _line_result(T, st, status, steps_entry, step_mark, t_win_prev, t_win_cur)
end
@inline drive_line(T::Tracker, st::TrackState, limit::Int, ::Val{P}, args...) where {P} =
    drive_line(T, st, limit, P::Bool, args...)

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

function _line_result(T::Tracker, st::TrackState, status, steps_entry, step_mark, t_win_prev, t_win_cur)
    opts, x = T.options, st.x
    # last Newton update of the final (rejected) attempt if tracking stopped
    status, accuracy = status === :success ? refine_endpoint!(T, x, st) :
        (status, weighted_norm(T.Δx, T.w))
    x_ext = if T.rung[] == DOUBLE_DOUBLE
        copy(dd_buffer(T).x)
    elseif T.rung[] == QUAD_DOUBLE
        Base.inferencebarrier(_qd_copy_x)(qd_buffer(T))::ExtPoint
    else
        nothing
    end
    t_end = st.start_clock ? st.t : 1.0 - st.r
    r_end = st.start_clock ? 1.0 - st.t : st.r
    stalled_now = if status === :max_steps
        tot_steps = st.accepted + st.rejected
        Δt_win = (tot_steps - step_mark ≥ 15) ? (t_end - t_win_cur) : (t_end - t_win_prev)
        ((opts.trust_region && T.τ[] < 1e-4) && Δt_win < 1e-3) ||
            (st.Δt < 1e-4 && Δt_win < 1e-3) ||
            (T.rung[] ≥ DOUBLE_DOUBLE && Δt_win < 5e-4 && t_end < 0.9 &&
             tot_steps - steps_entry ≥ 25)
    else
        false
    end
    reason = _classify_exit_reason(status, x, T.s, stalled_now)
    chk_t, chk_x = _pick_checkpoint(st, status, t_end)
    PathResult(status, x, t_end, accuracy, st.accepted,
        st.rejected, st.factorizations, st.solves, x_ext,
        reason, st.cost_units, chk_t, chk_x, r_end)
end
