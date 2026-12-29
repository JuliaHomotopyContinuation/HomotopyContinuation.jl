export EndgameTracker

"""
    EndgameTracker(H; tracker_options = TrackerOptions(), options = EndgameOptions())
    EndgameTracker(tracker::Tracker; options = EndgameOptions())

Combine a [`Tracker`](@ref) with an endgame for singular endpoints and diverging
paths. Track a start with `track(T, x, t₁)` to get a [`PathResult`](@ref).
Use [`solve`](@ref) for checks that compare different paths.
"""
mutable struct EndgameTracker{T <: Tracker} <: AbstractPathTracker
    tracker::T
    options::EndgameOptions
    result::Union{Nothing, PathResult}
end
function EndgameTracker(T::Tracker; options = EndgameOptions())
    opts = options isa NamedTuple ? last(_endgame_options(:all, :default; options...)) : options
    0 <= opts.boundary < 1 || throw(ArgumentError("the endgame boundary must be in [0, 1)"))
    return EndgameTracker(T, opts, nothing)
end
function EndgameTracker(H; tracker_options = TrackerOptions(), options = EndgameOptions(), kwargs...)
    return EndgameTracker(Tracker(H; options = tracker_options, kwargs...); options)
end
Base.show(io::IO, T::EndgameTracker) = print(
    io, "EndgameTracker(", T.tracker,
    ", boundary = ", T.options.boundary, ", method = :", T.options.method, ")"
)

function _finish_endgame!(T::EndgameTracker)
    r = T.result::PathResult
    prefix = T.tracker.current::TrackerResult
    push!(r.attempts, prefix)
    r.status, r.x, r.x_ext = prefix.status, prefix.x, prefix.x_ext
    if !is_success(prefix)
        r.kind = :failed
        return r
    end
    H = T.tracker.homotopy
    if r.boundary > 0
        E = Endgame(H, [r.start_solution]; options = T.tracker.options, endgame = T.options)
        result = _with_path_point(prefix) do x
            endgame(E, x, r.boundary)
        end
        set_verdict!(r, result)
        r.valuation = E.valuation
    else
        r.kind, r.winding = :regular, 1
    end
    r.multiplicity = Int(is_nonsingular(r))
    F, q = target_system_and_params(H)
    _fill_residuals!([r], certifiable(F), q)
    return r
end

function init!(T::EndgameTracker, x::AbstractVector, t₁::Real = 1.0; path_number = nothing)
    isfinite(t₁) && t₁ > 0 || throw(ArgumentError("the start parameter must be finite and positive"))
    t = Float64(t₁)
    b = T.options.boundary
    # If the supplied start is already inside the endgame, shorten the prefix.
    boundary = b < t ? b : t / 2
    path = init!(T.tracker, x; from = t, to = boundary)
    r = PathResult(something(path_number, 1), :tracking, path.state.x, 0, TrackerResult[], :none)
    r.start_solution = Vector{ComplexF64}(x)
    r.boundary = boundary
    T.result = r
    is_finished(path) && _finish_endgame!(T)
    return T
end
function status(T::EndgameTracker)
    r = T.result
    isnothing(r) && throw(ArgumentError("initialize the tracker with init! or track first"))
    r.status === :tracking && return TrackerCode.tracking
    is_finite(r) && return TrackerCode.success
    r.kind === :at_infinity && return TrackerCode.at_infinity
    return isnothing(r.endgame) ? status(last(r.attempts)) : TrackerCode.endgame_failed
end
is_finished(T::EndgameTracker) = !is_tracking(status(T))
is_success(T::EndgameTracker) = is_success(status(T))
solution(T::EndgameTracker) = is_finished(T) ? copy(T.result.x) : solution(T.tracker)
function step!(T::EndgameTracker)
    is_finished(T) && return false
    accepted = step!(T.tracker)
    is_finished(T.tracker) && _finish_endgame!(T)
    return accepted
end

"""
    track(T::EndgameTracker, x, t₁ = 1.0; path_number = 1)
    track(T::EndgameTracker, r::PathResult, t₁ = 1.0; path_number = 1)

Track the given solution from `t₁ > 0` to `0` and return a [`PathResult`](@ref).
A previous path result supplies its point in extended precision when available.
"""
function track(T::EndgameTracker, x::AbstractVector, t₁::Real = 1.0; path_number = nothing)
    init!(T, x, t₁; path_number)
    while is_tracking(status(T))
        step!(T)
    end
    return T.result::PathResult
end
track(T::EndgameTracker, r::PathResult, args...; kwargs...) =
    track(T, something(r.x_ext, r.x), args...; kwargs...)
function track!(T::EndgameTracker, x, t₁::Real = 1.0; kwargs...)
    track(T, x, t₁; kwargs...)
    return status(T)
end
for f in (:start_parameters!, :target_parameters!)
    @eval function $f(T::EndgameTracker, p)
        $f(T.tracker, p)
        T.result = nothing
        return T
    end
end

# V2 accepted a positional debug flag. Report the state after the step.
function step!(T::Union{Tracker, EndgameTracker}, debug::Bool)
    accepted = step!(T)
    debug && println(stderr, status(T), " ", solution(T))
    return accepted
end
