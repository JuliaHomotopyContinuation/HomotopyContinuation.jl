@inline function _is_straight_reanchor_candidate(a::PathResult)
    a.status === :step_size_too_small &&
        a.accepted_steps > 0 && a.r > 0.0 && a.t > 0.0 && all(isfinite, a.x)
end

# Both endpoints use remaining time on the original line. Subtract in the
# higher precision so a short distance at either endpoint survives a restart.
function _line_segment(from::Real, to::Real)
    r = Float64x4(from)
    _LinearRestart(1 - r, r, r - Float64x4(to))
end

@noinline function _track_straight_reanchor(H_raw::ParameterHomotopy, a::PathResult,
        o0::TrackerOptions, @nospecialize(scale), anchor::_LinearRestart)
    n_vars = length(a.x)
    o_sub = with_options(o0;
        β_τ = min(0.25, o0.β_τ),
        max_steps = min(1_000, o0.max_steps),
        max_dd_steps = min(n_vars <= 8 ? 300 : 25, o0.max_dd_steps),
        max_qd_steps = min(n_vars <= 8 ? 40 : 2, o0.max_qd_steps))
    cur = a
    accepted = rejected = factorizations = solves = cost = 0
    for attempt = 1:2
        anchor = _advance_restart(anchor, cur.t, cur.r)
        if attempt > 1
            o_sub = with_options(o_sub; max_steps = o_sub.max_steps - accepted - rejected,
                max_cost_units = o_sub.max_cost_units - cost)
        end
        T_sub = Tracker(H_raw; options = o_sub)
        seg = T_sub.seg isa SolverSeg ? T_sub.seg.param::SegmentState : T_sub.seg
        _set_restart!(seg, H_raw, anchor)
        if scale !== nothing && length(scale) == length(T_sub.s)
            copyto!(T_sub.s, scale)
        else
            set_scale!(T_sub, [cur.x])
        end
        x_start = cur.x_ext === nothing ? cur.x : cur.x_ext
        # track() would reset the segment and discard the restart clock.
        res = track_line(T_sub, x_start)::PathResult
        accepted += res.accepted_steps
        rejected += res.rejected_steps
        factorizations += res.factorizations
        solves += res.solves
        cost += res.cost_units
        cur = res
        _is_straight_reanchor_candidate(res) || break
        accepted + rejected < o_sub.max_steps && cost < o_sub.max_cost_units || break
    end
    PathResult(cur.status, cur.x, cur.t, cur.accuracy, accepted, rejected,
        factorizations, solves, cur.x_ext, cur.reason, cost, cur.chk_t, cur.chk_x, cur.r)
end
