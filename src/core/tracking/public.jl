export TrackerCode, status, state, is_tracking, is_terminated, is_invalid_startvalue, track!

@doc """
    TrackerCode

The possible states a [`Tracker`](@ref) or an [`EndgameTracker`](@ref) can have are of type `TrackerCode.codes` and can be

* `TrackerCode.success`: Indicates a successful tracking.
* `TrackerCode.tracking`: The tracking is still in progress.
* `TrackerCode.terminated_accuracy_limit`: Tracking terminated since the accuracy was insufficient.
* `TrackerCode.terminated_invalid_startvalue`: Tracking terminated since the provided start value was invalid.
* `TrackerCode.terminated_invalid_startvalue_singular_jacobian`: Tracking terminated since the Jacobian at the provided start value is singular.
* `TrackerCode.terminated_ill_conditioned`: Tracking terminated since a value was not finite.
* `TrackerCode.terminated_max_steps`: Tracking terminated since a limit for the number of steps was reached.
* `TrackerCode.terminated_step_size_too_small`: Tracking terminated since the step size was too small.
* `TrackerCode.terminated_unknown`: Tracking terminated for another reason. For overdetermined systems this includes endpoints that do not satisfy all equations.
* `TrackerCode.at_infinity`: The path diverges. This is only used by an [`EndgameTracker`](@ref).
* `TrackerCode.endgame_failed`: The endgame was not successful. This is only used by an [`EndgameTracker`](@ref).

See also [`is_success`](@ref HomotopyContinuation.HCCore.is_success), [`is_tracking`](@ref HomotopyContinuation.HCCore.is_tracking), [`is_terminated`](@ref HomotopyContinuation.HCCore.is_terminated) and [`is_invalid_startvalue`](@ref HomotopyContinuation.HCCore.is_invalid_startvalue).
"""
module TrackerCode
@enum codes begin
    tracking
    success
    terminated_max_steps
    terminated_accuracy_limit
    terminated_ill_conditioned
    terminated_invalid_startvalue
    terminated_invalid_startvalue_singular_jacobian
    terminated_step_size_too_small
    terminated_unknown
    at_infinity
    endgame_failed
end
Base.show(io::IO, c::codes) = print(io, "TrackerCode.", Symbol(c))
Base.show(io::IO, ::MIME"text/plain", c::codes) = show(io, c)
end

is_success(c::TrackerCode.codes) = c == TrackerCode.success
"""Returns `true` if the given [`TrackerCode`](@ref) indicates that the path tracking is not yet finished."""
is_tracking(c::TrackerCode.codes) = c == TrackerCode.tracking
"""Returns `true` if the given [`TrackerCode`](@ref) indicates that the path tracking stopped without success."""
is_terminated(c::TrackerCode.codes) = !is_tracking(c) && !is_success(c)

"""
    is_invalid_startvalue(code::TrackerCode.codes)
    is_invalid_startvalue(result::TrackerResult)

Returns `true` if the path tracking failed since the start value was invalid.
You can inspect `result.return_code` to get the exact return code. Possible values
if `is_invalid_startvalue(result) == true` are
* `:terminated_invalid_startvalue_singular_jacobian` indicates that the Jacobian of the homotopy at
  the provided start value is singular.
* `:terminated_invalid_startvalue` indicates that the provided start value is not sufficiently
  close to a solution of the homotopy. This is the case if Newton's method changes a coordinate `x[i]` by more than `1e-6 * max(1, abs(x[i]))`. For
  overdetermined systems the residual is checked, too.
"""
is_invalid_startvalue(c::TrackerCode.codes) =
    c == TrackerCode.terminated_invalid_startvalue ||
    c == TrackerCode.terminated_invalid_startvalue_singular_jacobian
is_invalid_startvalue(r::TrackerResult) = is_invalid_startvalue(status(r))

"""
    status(T::Tracker)
    status(r::TrackerResult)

Get the current [`TrackerCode`](@ref) of the tracker `T` resp. the [`TrackerCode`](@ref) of the result `r`.
"""
function status(r::TrackerResult)
    s = r.status
    s === :success && return TrackerCode.success
    s === :max_steps && return TrackerCode.terminated_max_steps
    s === :accuracy_limit && return TrackerCode.terminated_accuracy_limit
    s === :step_size_too_small && return TrackerCode.terminated_step_size_too_small
    s === :terminated_nonfinite && return TrackerCode.terminated_ill_conditioned
    s === :terminated_invalid_startvalue && return TrackerCode.terminated_invalid_startvalue
    s === :terminated_invalid_startvalue_singular_jacobian &&
        return TrackerCode.terminated_invalid_startvalue_singular_jacobian
    return TrackerCode.terminated_unknown
end
function _current_path(T::Tracker)
    isnothing(T.current) && throw(ArgumentError("initialize the tracker with init! or track first"))
    return T.current
end
function status(T::Tracker)
    s = _current_path(T)
    return s isa TrackerResult ? status(s) : TrackerCode.tracking
end
is_finished(T::Tracker) = _current_path(T) isa TrackerResult
is_success(T::Tracker) = is_success(status(T))

function Base.getproperty(r::TrackerResult, name::Symbol)
    name === :solution && return r.x
    name === :return_code && return Symbol(status(r))
    name === :extended_precision && return !isnothing(r.x_ext)
    if name === :extended_precision_used
        return !isnothing(r.x_ext) || r.cost_units > r.accepted_steps + r.rejected_steps
    end
    return getfield(r, name)
end
Base.propertynames(::TrackerResult, private::Bool = false) =
    (fieldnames(TrackerResult)..., :solution, :return_code, :extended_precision, :extended_precision_used)

# Preserve the small distance to either endpoint during continuation.
function _path_parameter(T::Tracker, s)
    a, b = segment_endpoints(T.seg)
    return s isa TrackState && s.start_clock ? a + s.t * (b - a) : b + s.r * (a - b)
end

struct TrackerState
    x::Vector{ComplexF64}
    t::ComplexF64
    code::TrackerCode.codes
    accepted_steps::Int
    rejected_steps::Int
    segment_fraction::Float64
end
TrackerState(x, t, code, accepted, rejected) = TrackerState(x, t, code, accepted, rejected, NaN)
steps(s::TrackerState) = s.accepted_steps + s.rejected_steps
function Base.show(io::IO, s::TrackerState)
    print(io, "TrackerState(", s.code, ", t = ", Printing.preview_number(s.t, 7))
    isnan(s.segment_fraction) || print(io, ", fraction = ", Printing.preview_number(s.segment_fraction, 7))
    return print(io, ")")
end
Base.show(io::IO, ::MIME"text/plain", s::TrackerState) = Printing.block(io) do io
    println(io, "TrackerState:")
    Printing.fieldname(io, :code, s.code)
    Printing.fieldname(io, "path parameter t", Printing.preview_number(s.t, 7))
    isnan(s.segment_fraction) || Printing.fieldname(io, "segment fraction", s.segment_fraction)
    Printing.steps(io, s.accepted_steps, s.rejected_steps)
    Printing.print_coordinates(io, "point", s.x, "s.x")
end

"""
    state(T::Tracker)

Return the state of the tracker. It has the following fields:

* `x`: The current solution.
* `t`: The current value of ``t``.
* `code`: The [`TrackerCode`](@ref).
* `accepted_steps` and `rejected_steps`: The number of accepted and rejected steps.
* `segment_fraction`: The fraction of the path that has been tracked.

Note that the returned value does not change if the tracking is continued.
"""
function state(T::Tracker)
    s = _current_path(T)
    accepted, rejected = s isa TrackerResult ?
        (s.accepted_steps, s.rejected_steps) : (s.accepted, s.rejected)
    fraction = (s isa TrackerResult || s.start_clock) ? s.t : 1.0 - s.r
    return TrackerState(copy(s.x), _path_parameter(T, s), status(T), accepted, rejected, fraction)
end
solution(T::Tracker) = copy(_current_path(T).x)

_resume_point(T::Tracker, s::TrackerResult) = something(s.x_ext, s.x)
_resume_point(T::Tracker, s::TrackState) = something(_copy_extended_point(T), s.x)

init!(T::Tracker, x::AbstractVector, t₁::Number, t₀::Number = 0.0) =
    !is_finished(init!(T, x; from = t₁, to = t₀))
init!(T::Tracker, r::TrackerResult, t₁::Number = 1.0, t₀::Number = 0.0) =
    init!(T, _resume_point(T, r), t₁, t₀)
function init!(T::Tracker, t₀::Number)
    s = _current_path(T)
    init!(T, _resume_point(T, s), _path_parameter(T, s), t₀)
    return T
end

function step!(T::Tracker)
    s = _current_path(T)
    s isa TrackerResult && return false
    n = s.accepted
    p = step!(PathStepper(T, s))
    return (is_finished(p) ? p.state.accepted_steps : s.accepted) > n
end

"""
    track!(T::Tracker, x, t₁ = 1.0, t₀ = 0.0)

The same as [`track`](@ref) but only returns the final [`TrackerCode`](@ref). Use `solution(T)` to obtain the solution.

    track!(T::Tracker, t₀)

Track with `T` the current solution to `t₀`.
"""
function track!(
        T::Tracker, x::Union{AbstractVector, TrackerResult},
        t₁::Number = 1.0, t₀::Number = 0.0
    )
    return status(track(T, x, t₁, t₀))
end
function track!(T::Tracker, t₀::Number)
    s = _current_path(T)
    return track!(T, _resume_point(T, s), _path_parameter(T, s), t₀)
end
track(T::Tracker, r::TrackerResult, args...; kwargs...) = track(T, _resume_point(T, r), args...; kwargs...)

@static if WASM_BUILD
    Tracker(H::InterpretedHomotopy; kwargs...) = Tracker(H.homotopy; kwargs...)
else
    Tracker(H::InterpretedHomotopy; parameters = ComplexF64[], options = TrackerOptions()) =
        Tracker(
        InterpretedHomotopyWrapper(H; parameters);
        options = options isa NamedTuple ? _tracker_options(; options...) : options
    )
end

function _retarget_tracker!(T, p, q)
    H = unwrap_homotopy(T.homotopy)
    H isa ParameterHomotopy || throw(ArgumentError("expected a parameter homotopy"))
    retarget_homotopy!(H, something(p, H.p), something(q, H.q))
    _refresh_tracker_log_ratios!(T)
    T.current = nothing
    return T
end
start_parameters!(T::Tracker, p) = _retarget_tracker!(T, p, nothing)
target_parameters!(T::Tracker, q) = _retarget_tracker!(T, nothing, q)
