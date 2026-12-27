@inline function _is_straight_reanchor_candidate(a::TrackerResult)
    return a.status === :step_size_too_small &&
        a.accepted_steps > 0 && a.r > 0.0 && a.t > 0.0 && all(isfinite, a.x)
end

@noinline function _track_straight_reanchor(
        H_raw::ParameterHomotopy, a::TrackerResult,
        o0::TrackerOptions, @nospecialize(scale), anchor::_LinearRestart
    )
    n_vars = length(a.x)
    o_sub = with_options(
        o0;
        β_τ = min(0.25, o0.β_τ),
        max_steps = min(1_000, o0.max_steps),
        max_dd_steps = min(n_vars <= 8 ? 300 : 25, o0.max_dd_steps),
        # A restart near a pole can require more than 40 quad-double trials
        # before the tracker can continue in double precision.
        max_qd_steps = min(n_vars <= 8 ? 64 : 2, o0.max_qd_steps)
    )
    cur = a
    accepted = rejected = factorizations = solves = cost = 0
    for attempt in 1:2
        anchor = _advance_restart(anchor, cur.t, cur.r)
        if attempt > 1
            o_sub = with_options(
                o_sub; max_steps = o_sub.max_steps - accepted - rejected,
                max_cost_units = o_sub.max_cost_units - cost
            )
        end
        T_sub = Tracker(H_raw; options = o_sub)
        _set_restart!(T_sub.seg, H_raw, anchor)
        if scale !== nothing && length(scale) == length(T_sub.s)
            copyto!(T_sub.s, scale)
        else
            set_scale!(T_sub, [cur.x])
        end
        # track() would reset the segment and discard the restart clock.
        res = if cur.x_ext isa Vector{ComplexQD}
            track_line(T_sub, cur.x_ext)::TrackerResult
        elseif cur.x_ext isa Vector{ComplexDF64}
            track_line(T_sub, cur.x_ext)::TrackerResult
        else
            track_line(T_sub, cur.x)::TrackerResult
        end
        accepted += res.accepted_steps
        rejected += res.rejected_steps
        factorizations += res.factorizations
        solves += res.solves
        cost += res.cost_units
        cur = res
        _is_straight_reanchor_candidate(res) || break
        accepted + rejected < o_sub.max_steps && cost < o_sub.max_cost_units || break
    end
    return TrackerResult(
        cur.status, cur.x, cur.t, cur.accuracy, accepted, rejected,
        factorizations, solves, cur.x_ext, cur.reason, cost, cur.chk_t, cur.chk_x, cur.r
    )
end
