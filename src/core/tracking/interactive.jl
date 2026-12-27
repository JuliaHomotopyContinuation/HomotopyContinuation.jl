export PathStepper, init!, step!, iterator, path_info, is_finished, PathInfo, path_table

"""State of a paused scalar path. The path has exclusive use of its tracker."""
mutable struct PathStepper{T <: Tracker}
    tracker::T
    state::Union{TrackState, TrackerResult}
end

"""
    init!(T::Tracker, x; from = 1, to = 0)
    init!(T::Tracker, x, t₁, t₀ = 0)
    init!(T::Tracker, t₀)

Initialize a path from `x` at `t₁` to `t₀`. With keyword bounds the result is a
[`PathStepper`](@ref). With positional bounds the result is `true` if tracking can
start. Use [`status`](@ref) to inspect the tracker and [`step!`](@ref) to advance it.
With only `t₀`, continue from the current point on a new segment.
"""
function init!(T::Tracker, x::AbstractVector; from::Number = 1.0, to::Number = 0.0)
    from == to && throw(ArgumentError("from and to must differ"))
    _check_start(x, length(T.x̂))
    set_segment!(T.seg, T.homotopy, from, to)
    T.current = track_line(T, x, 0, true; check_start = true)
    return PathStepper(T, T.current)
end

"""Return `true` when a [`PathStepper`](@ref) has reached a final status, including a failure."""
is_finished(path::PathStepper) = path.state isa TrackerResult
is_success(path::PathStepper) = is_finished(path) && is_success(path.state)

"""
    step!(path::PathStepper)
    step!(T::Tracker)

Attempt one step. The first form returns the path. The second returns `true` if
the tracker accepted the step. The regular tracking limits also apply to paused paths.
"""
function step!(path::PathStepper)
    s = path.state
    s isa TrackerResult && return path
    T = path.tracker
    T.current === s || throw(ArgumentError("another path now uses this tracker"))
    steps = s.accepted + s.rejected
    if steps + 1 >= T.options.max_steps
        path.state = drive_line(T, s, T.options.max_steps, false)
    else
        path.state = drive_line(T, s, steps + 1, true)
        # A cost or precision budget can stop a path before the next step.
        if !is_finished(path) && s.accepted + s.rejected == steps
            path.state = drive_line(T, s, steps, false)
        end
    end
    T.current = path.state
    return path
end

"""Return a snapshot. The value of t is the fraction of the segment completed."""
function path_info(path::PathStepper)
    s = path.state
    if s isa TrackerResult
        status, t, accepted, rejected = s.status, s.t, s.accepted_steps, s.rejected_steps
    else
        status, t = :tracking, s.start_clock ? s.t : 1.0 - s.r
        accepted, rejected = s.accepted, s.rejected
    end
    return (;
        status, t, x = copy(s.x), accepted, rejected, weights = copy(path.tracker.w),
        factorizations = s.factorizations, solves = s.solves,
    )
end

"""
    PathInfo

Step-by-step record of one tracked path, returned by [`path_info`](@ref).
Show it, or print its table with [`path_table`](@ref).
"""
struct PathInfo
    # per step
    t::Vector{ComplexF64}
    Δt::Vector{Float64}
    accepted::Vector{Bool}
    norm_x::Vector{Float64}
    precision::Vector{Int}
    contraction::Vector{Float64}
    # the whole path
    result::TrackerResult
end

# Records constructed without correction data retain their original meaning.
PathInfo(t, Δt, accepted, norm_x, precision, result) =
    PathInfo(t, Δt, accepted, norm_x, precision, fill(NaN, length(accepted)), result)

const _PRECISION_NAMES = ("F64", "DD", "QD")

"""
    path_info(T::Tracker, x₀, t₁ = 1.0, t₀ = 0.0)
    path_info(S::Solver, x₀, t₁ = 1.0, t₀ = 0.0)
    path_info(S::Solver, starts, i)

Track the path from `x₀` at `t₁` to `t₀` one step at a time and return a
[`PathInfo`](@ref) with one row per attempted step: whether it was accepted,
the time `t` where it started, its step size `Δt`, the norm `|x|` after the
step and the precision of the step (`F64`, `DD` or `QD`).
`info.contraction[i]` gives the last available ratio of successive weighted Newton
correction norms on trial `i`, or `NaN` when no estimate is available. The ratio
describes convergence at one parameter value. It does not certify path identity.
For a solver, track the path of the `i`-th start solution with a fresh tracker
for the solver's homotopy and tracker options.
"""
function path_info(T::Tracker, x₀::AbstractVector, t₁::Number = 1.0, t₀::Number = 0.0)
    path = init!(T, x₀; from = t₁, to = t₀)
    t = ComplexF64[]
    Δt = Float64[]
    accepted = Bool[]
    norm_x = Float64[]
    precision = Int[]
    contraction = Float64[]
    while !is_finished(path)
        s = path.state
        n, rejected = s.accepted, s.rejected
        start = _path_parameter(T, s)
        step!(path)
        st = path.state
        a = st isa TrackerResult ? st.accepted_steps : st.accepted
        st isa TrackerResult && a == n && st.rejected_steps == rejected && break
        push!(t, start)
        push!(Δt, s.last_trial_step * abs(t₀ - t₁))
        push!(accepted, a > n)
        push!(norm_x, maximum(abs, st.x; init = 0.0))
        push!(precision, precision_level(T))
        push!(contraction, s.last_contraction)
    end
    return PathInfo(t, Δt, accepted, norm_x, precision, contraction, path.state)
end

path_table(info::PathInfo) = path_table(stdout, info)
"""
    path_table([io,] info::PathInfo)

Print the table of steps of a [`PathInfo`](@ref).
"""
function path_table(io::IO, info::PathInfo)
    fmt(x) = isfinite(x) ? string(round(x; sigdigits = 3)) : string(x)
    tfmt(z) = abs(imag(z)) < 1.0e-14 * max(1, abs(z)) ? fmt(real(z)) : fmt(real(z)) * (imag(z) < 0 ? " - " : " + ") * fmt(abs(imag(z))) * "im"
    rows = [
        Any[
            info.accepted[i] ? "✓" : "✗", tfmt(info.t[i]), fmt(info.Δt[i]), fmt(info.norm_x[i]),
            _PRECISION_NAMES[min(info.precision[i], 2) + 1],
        ] for i in eachindex(info.accepted)
    ]
    highlight(i, j) = j == 1 ? (info.accepted[i] ? :green : :red) :
        j == 5 && info.precision[i] > 0 ? :blue : nothing
    return Printing.box_table(
        io, ["", "t", "Δt", "|x|", "precision"], rows;
        align = [:center, :right, :right, :right, :center], highlight
    )
end

function Base.show(io::IO, info::PathInfo)
    return print(io, "PathInfo(:", info.result.status, ", ", length(info.accepted), " steps)")
end

function Base.show(io::IO, ::MIME"text/plain", info::PathInfo)
    r = info.result
    println(io, "PathInfo:")
    Printing.fieldname(io, "# return code", r.status)
    Printing.fieldname(
        io, "# steps (✓/✗)",
        "$(length(info.accepted)) ( $(count(info.accepted)) / $(count(!, info.accepted)) )"
    )
    Printing.fieldname(io, "# factorizations", r.factorizations)
    Printing.fieldname(io, "# ldivs", r.solves)
    ext = count(>(0), info.precision)
    ext > 0 && Printing.fieldname(io, "# extended precision steps", ext)
    return isempty(info.accepted) || path_table(io, info)
end

Base.broadcastable(T::Tracker) = Ref(T)

struct _PathIterator{T, R, P}
    tracker::T
    x::Vector{P}
    t₁::R
    t₀::R
end
Base.IteratorSize(::Type{<:_PathIterator}) = Base.SizeUnknown()
Base.eltype(::Type{_PathIterator{T, R, P}}) where {T, R, P} = Tuple{Vector{P}, R}
Base.show(io::IO, it::_PathIterator) =
    print(io, "PathIterator(", it.t₁, " → ", it.t₀, ", ", it.tracker, ")")

"""
    iterator(T::Tracker, x₁, t₁ = 1.0, t₀ = 0.0)

Iterate over the points `(x, t)` of the path from `x₁` at `t₁` to `t₀`, one for each accepted step.
For double-double or quad-double complex starts, the points keep the input precision.
If the path fails, the last value of `t` is not `t₀`.

```julia
for (x, t) in iterator(T, x₁, 1.0, 0.25)
    println("x at t = \$t: \$x")
end
```
"""
function iterator(T::Tracker, x₁::AbstractVector, t₁::Number = 1.0, t₀::Number = 0.0)
    R = t₁ isa Real && t₀ isa Real ? Float64 : ComplexF64
    P = eltype(x₁) in (ComplexDF64, ComplexQD) ? eltype(x₁) : ComplexF64
    return _PathIterator(T, Vector{P}(x₁), R(t₁), R(t₀))
end

function Base.iterate(it::_PathIterator)
    path = init!(it.tracker, it.x; from = it.t₁, to = it.t₀)
    return (copy(it.x), it.t₁), path
end
function Base.iterate(it::_PathIterator{T, R, P}, path) where {T, R, P}
    accepted(s) = s isa TrackerResult ? s.accepted_steps : s.accepted
    while !is_finished(path)
        n = accepted(path.state)
        step!(path)
        s = path.state
        if s isa TrackerResult
            is_success(s) || break
            t = it.t₀
        else
            accepted(s) > n || continue
            t = R(_path_parameter(it.tracker, s))
        end
        x = P === ComplexF64 ? copy(s.x) : Vector{P}(_resume_point(it.tracker, s))
        return (x, t), path
    end
    return nothing
end

include("public.jl")
