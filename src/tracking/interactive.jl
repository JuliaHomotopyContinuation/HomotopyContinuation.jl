export PathStepper, init!, step!, path_info, is_finished

"""State of a paused scalar path. The path has exclusive use of its tracker."""
mutable struct PathStepper{T<:Tracker}
    tracker::T
    state::Union{TrackState,PathResult}
end

"""Initialize one path. Inspect the returned path with `path_info` and advance it with `step!`."""
function init!(T::Tracker, x::AbstractVector; from::Number = 1.0, to::Number = 0.0)
    from == to && throw(ArgumentError("from and to must differ"))
    length(x) == size(T.homotopy, 2) || throw(DimensionMismatch("invalid point dimension"))
    set_segment!(T.seg, T.homotopy, from, to)
    PathStepper(T, track_line(T, x, 0, true))
end

is_finished(path::PathStepper) = path.state isa PathResult
is_success(path::PathStepper) = is_finished(path) && is_success(path.state)

"""Attempt one step. The regular tracking limits also apply to paused paths."""
function step!(path::PathStepper)
    s = path.state
    s isa PathResult && return path
    T = path.tracker
    steps = s.accepted + s.rejected
    if steps + 1 >= T.options.max_steps
        path.state = drive_line(T, s, T.options.max_steps, false)
    else
        path.state = drive_line(T, s, steps+1, true)
        # A cost or precision budget can stop a path before the next step.
        if !is_finished(path) && s.accepted + s.rejected == steps
            path.state = drive_line(T, s, steps, false)
        end
    end
    path
end

"""Return a snapshot. The value of t is the fraction of the segment completed."""
function path_info(path::PathStepper)
    s = path.state
    if s isa PathResult
        status, t, accepted, rejected = s.status, s.t, s.accepted_steps, s.rejected_steps
    else
        status, t = :tracking, s.start_clock ? s.t : 1.0-s.r
        accepted, rejected = s.accepted, s.rejected
    end
    (; status, t, x = copy(s.x), accepted, rejected, weights = copy(path.tracker.w),
        factorizations = s.factorizations, solves = s.solves)
end
