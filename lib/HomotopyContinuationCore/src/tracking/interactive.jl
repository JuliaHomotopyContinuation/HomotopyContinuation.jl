export PathStepper, init!, step!, path_info, is_finished, PathInfo, path_table

"""State of a paused scalar path. The path has exclusive use of its tracker."""
mutable struct PathStepper{T <: Tracker}
    tracker::T
    state::Union{TrackState, PathResult}
end

"""Initialize one path. Inspect the returned path with `path_info` and advance it with `step!`."""
function init!(T::Tracker, x::AbstractVector; from::Number = 1.0, to::Number = 0.0)
    from == to && throw(ArgumentError("from and to must differ"))
    length(x) == size(T.homotopy, 2) || throw(DimensionMismatch("invalid point dimension"))
    set_segment!(T.seg, T.homotopy, from, to)
    return PathStepper(T, track_line(T, x, 0, true))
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
        path.state = drive_line(T, s, steps + 1, true)
        # A cost or precision budget can stop a path before the next step.
        if !is_finished(path) && s.accepted + s.rejected == steps
            path.state = drive_line(T, s, steps, false)
        end
    end
    return path
end

"""Return a snapshot. The value of t is the fraction of the segment completed."""
function path_info(path::PathStepper)
    s = path.state
    if s isa PathResult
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
    # the whole path
    result::PathResult
end

const _PRECISION_NAMES = ("F64", "DD", "QD")

"""
    path_info(T::Tracker, x₀, t₁ = 1.0, t₀ = 0.0)
    path_info(S::Solver, x₀, t₁ = 1.0, t₀ = 0.0)
    path_info(S::Solver, starts, i)

Track the path from `x₀` at `t₁` to `t₀` one step at a time and return a
[`PathInfo`](@ref) with one row per attempted step: whether it was accepted,
the time `t` where it started, its step size `Δt`, the norm `|x|` after the
step and the precision of the step (`F64`, `DD` or `QD`).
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
    while !is_finished(path)
        s = path.state
        frac = s.start_clock ? s.t : 1.0 - s.r
        n = s.accepted
        push!(t, t₁ + frac * (t₀ - t₁))
        push!(Δt, min(s.Δt, 1.0 - frac) * abs(t₀ - t₁))
        step!(path)
        st = path.state
        a = st isa PathResult ? st.accepted_steps : st.accepted
        st isa PathResult && a == n && st.rejected_steps == s.rejected && (pop!(t); pop!(Δt); break)
        push!(accepted, a > n)
        push!(norm_x, maximum(abs, st.x; init = 0.0))
        push!(precision, precision_level(T))
    end
    return PathInfo(t, Δt, accepted, norm_x, precision, path.state)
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
    return _box_table(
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
    _print_fieldname(io, "# return code", r.status)
    _print_fieldname(
        io, "# steps (✓/✗)",
        "$(length(info.accepted)) ( $(count(info.accepted)) / $(count(!, info.accepted)) )"
    )
    _print_fieldname(io, "# factorizations", r.factorizations)
    _print_fieldname(io, "# ldivs", r.solves)
    ext = count(>(0), info.precision)
    ext > 0 && _print_fieldname(io, "# extended precision steps", ext)
    return isempty(info.accepted) || path_table(io, info)
end
