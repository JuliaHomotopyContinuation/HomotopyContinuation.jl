module Progress

using ..Printing: Printing

export TerminalProgress

"""
    TerminalProgress(io=stderr; live=..., color=..., interval=0.1)

Display solve, tracking, monodromy, certification or decomposition progress.
Live mode redraws a small panel in place.
Redirected streams receive plain text. Set `interval` in seconds between
intermediate frames. The ETA covers the current phase, leg, target or trace
test. The display shows `--:--` when no estimate is available. A resize
starts a new panel to avoid erasing earlier terminal output.
"""
struct TerminalProgress{IOType <: IO}
    io::IOType
    live::Bool
    color::Bool
    interval::Float64
end

_live_terminal(io) = get(io, :live, io isa Base.TTY) && get(ENV, "TERM", "") != "dumb"

function TerminalProgress(
        io::IO = stderr; live::Bool = _live_terminal(io),
        color::Bool = get(io, :color, live) && !haskey(ENV, "NO_COLOR"), interval::Real = 0.1
    )
    isfinite(interval) && interval >= 0 || throw(ArgumentError("invalid refresh interval"))
    return TerminalProgress(io, live, live && color, Float64(interval))
end

# Mode-specific progress hooks registered by Core, Certification, Monodromy, and NumericalAlgebraicGeometry.
abstract type _ProgressMode end
struct _DefaultProgress <: _ProgressMode end

const _PROGRESS_MODES = Dict{Symbol, _ProgressMode}()

function _register_progress_mode!(mode::Symbol, handler::_ProgressMode)
    _PROGRESS_MODES[mode] = handler
    return nothing
end

_progress_mode(mode::Symbol)::_ProgressMode = get(_PROGRESS_MODES, mode, _DefaultProgress())

_progress_initial_delay(::_ProgressMode, automatic::Bool) = automatic ? 0.4 : 0.0
function _progress_start_event(::_ProgressMode, mode::Symbol, method::Symbol, F, seed)
    m, n = size(F)
    return _progress(:start; mode, method, equations = m, variables = n, seed)
end
_progress_finish(::_ProgressMode, ::Symbol, D) = D
_on_progress_start!(::_ProgressMode, p, e) = nothing
_progress_stage(::_ProgressMode, p) = p.finished ? "done" : (isempty(p.stage) ? "preparing" : p.stage)
_update_mode_panel!(::_ProgressMode, p, e, width::Int) = ""
_render_mode_lines!(::_ProgressMode, add, p, e, width::Int) = _generic_lines!(add, p, e)

# A target is local to one phase, path leg, discovery run or trace test.
# Never extrapolate a path rate across a change of homotopy or a restart.
Base.@kwdef mutable struct _ProgressEstimate
    scope::Symbol = :none
    start::Float64 = 0.0
    initial::Int = 0
    previous::Int = 0
    reused::Bool = false
    seconds::Union{Nothing, Float64} = nothing
end

function _estimate!(a, scope, elapsed, done, total; restart = false, stalled = false)
    if restart || a.reused || a.scope !== scope || done < a.previous
        a.start, a.initial = elapsed, done
        a.reused = false
    end
    a.scope, a.previous = scope, done
    a.seconds = if isnothing(total) || total <= 0
        nothing
    elseif done >= total
        0.0
    elseif stalled || done <= a.initial || elapsed <= a.start
        nothing
    else
        (elapsed - a.start) * (total - done) / (done - a.initial)
    end
    return nothing
end

function _update_estimate!(a, e)
    if e.kind === :batch
        # A regeneration leg contains many short solves. Their counters
        # start at zero on every chunk and must not reset the leg timer.
        inner = e.stage in (:tracking, :endgame, :certification)
        a.scope === :leg && inner && return
        scope = inner || e.stage === :singular ? :phase : :leg
        _estimate!(a, scope, e.elapsed, e.done, e.total; restart = e.done == 0)
    elseif e.kind === :discovery
        done, target = isnothing(e.expected_orbits) ? (e.solutions, e.expected) :
            (e.orbits, e.expected_orbits)
        _estimate!(
            a, :target, e.elapsed, done, target;
            stalled = e.stagnant > 0 && done == a.previous
        )
    elseif e.kind === :loop
        _estimate!(
            a, :trace, e.elapsed, e.verified, e.total;
            restart = e.resumed, stalled = e.verified == a.previous
        )
    elseif e.kind === :checkpoint
        if e.source === :reused
            a.reused = true
            a.seconds = nothing
        end
    elseif e.kind !== :retry || e.action in (:new_slice, :cofactor_cut, :square_system, :new_loops)
        a.scope, a.seconds, a.reused = :none, nothing, false
    end
    return nothing
end

# One observer per top-level calculation. A checkpoint never includes it.
struct _ProgressObserver{F}
    emit::F
    start::UInt64
    mode::Symbol
    estimate::_ProgressEstimate
    lock::ReentrantLock
end
_ProgressObserver(emit, start::UInt64, mode::Symbol, estimate::_ProgressEstimate) =
    _ProgressObserver(emit, start, mode, estimate, ReentrantLock())
_observer() = get(task_local_storage(), _ProgressObserver, nothing)
_observing(mode) = (o = _observer(); !isnothing(o) && o.mode === mode)

Base.@nospecializeinfer @noinline function _emit_progress_active(@nospecialize(observer), @nospecialize(kind), @nospecialize(fields))
    lock(observer.lock) do
        elapsed = (time_ns() - observer.start) / 1.0e9
        e = (; kind, elapsed, fields...)
        a = observer.estimate
        _update_estimate!(a, e)
        observer.emit((; e..., eta_scope = a.scope, eta_seconds = a.seconds))
    end
    nothing
end
Base.@nospecializeinfer function _progress(@nospecialize(kind); fields...)
    observer = _observer()
    isnothing(observer) && return nothing
    Base.inferencebarrier(_emit_progress_active)(observer, kind, fields)
end
Base.@nospecializeinfer function _emit_progress(@nospecialize(observer), @nospecialize(kind); fields...)
    isnothing(observer) && return nothing
    Base.inferencebarrier(_emit_progress_active)(observer, kind, fields)
end

Base.@nospecializeinfer @noinline function _progress_enter!(
        @nospecialize(option),
        automatic::Bool, method::Symbol, @nospecialize(F), @nospecialize(seed), mode::Symbol
    )::Nothing
    option === true && (option = TerminalProgress())
    option isa IO && (option = TerminalProgress(option))
    handler = _progress_mode(mode)
    emit = if option isa TerminalProgress
        panel = _ProgressPanel(option)
        delay = _progress_initial_delay(handler, automatic)
        event -> _display_progress!(panel, event, delay)
    elseif option isa Function
        # A calculation started by the callback must not publish to this
        # observer. Its workers would wait for the lock held by the callback.
        event -> task_local_storage(() -> option(event), _ProgressObserver, nothing)
    else
        throw(ArgumentError("progress must be :auto, a Bool, an IO, TerminalProgress or a function"))
    end
    task_local_storage()[_ProgressObserver] = _ProgressObserver(emit, time_ns(), mode, _ProgressEstimate())
    _progress_start_event(handler, mode, method, F, seed)
    return nothing
end

Base.@nospecializeinfer @noinline function _progress_stopped!(@nospecialize(err))::Nothing
    _progress(:stopped; error = nameof(typeof(err)))
    return nothing
end

Base.@nospecializeinfer @noinline function _progress_finish!(mode::Symbol, method::Symbol, @nospecialize(D))::Nothing
    _progress_finish(_progress_mode(mode), method, D)
    return nothing
end

Base.@nospecializeinfer function _with_progress(
        @nospecialize(f), @nospecialize(option), method::Symbol,
        @nospecialize(F), @nospecialize(seed); mode::Symbol = :geometry
    )
    option === nothing && return f()  # Nested stages inherit the active observer.
    automatic = option === :auto
    if automatic
        # A nested solve must not start a second panel, even under progress=false.
        haskey(task_local_storage(), _ProgressObserver) && return f()
        _live_terminal(stderr) || return f()
        option = true
    end
    tls = task_local_storage()
    has_old = haskey(tls, _ProgressObserver)
    old = has_old ? tls[_ProgressObserver] : nothing
    if option === false
        tls[_ProgressObserver] = nothing
        try
            return f()
        finally
            has_old ? (tls[_ProgressObserver] = old) : delete!(tls, _ProgressObserver)
        end
    end
    try
        Base.inferencebarrier(_progress_enter!)(option, automatic, method, F, seed, mode)
        D = try
            f()
        catch err
            Base.inferencebarrier(_progress_stopped!)(err)
            rethrow()
        end
        Base.inferencebarrier(_progress_finish!)(mode, method, D)
        return D
    finally
        has_old ? (tls[_ProgressObserver] = old) : delete!(tls, _ProgressObserver)
    end
end

struct _ProgressSnapshot
    # certification fields
    certified::Union{Nothing, Int}
    ncertified::Union{Nothing, Int}
    real::Int
    nonreal::Union{Nothing, Int}
    failed::Int
    distinct::Union{Nothing, Int}
    distinct_real::Int
    distinct_nonreal::Union{Nothing, Int}
    undecided::Int
    undecided_flag::Bool
    spilled::Int
    file_bytes::Int
    # parameter sweep / solve fields
    has_outputs::Bool
    regular::Int
    real_regular::Int
    singular::Int
    real_singular::Int
    unsure::Int
    paths::Int
    status::Symbol
    # monodromy fields
    solutions::Int
    orbits::Int
    current_loop::Int
    last_loop::Int
    cycles::Int
    no_change::Int
    estimate::Float64
    failures::Int
    trace_error::Float64
    # certified tracking / monodromy proof fields
    loops::Int
    certified_loops::Int
    matched::Int
    inferred::Int
    cancelled::Int
    return_code::Symbol
    has_steps::Bool
    steps::Int
    rejections::Int
end

@inline function _snap_int(e::NamedTuple, k::Symbol)::Int
    v = get(e, k, 0)
    return v === nothing ? 0 : Int(v)
end
@inline function _snap_opt_int(e::NamedTuple, k::Symbol)::Union{Nothing, Int}
    v = get(e, k, nothing)
    return v === nothing ? nothing : Int(v)
end
@inline function _snap_float(e::NamedTuple, k::Symbol)::Float64
    v = get(e, k, NaN)
    return v === nothing ? NaN : Float64(v)
end

function _progress_snapshot(e::NamedTuple)
    return _ProgressSnapshot(
        _snap_opt_int(e, :certified),
        _snap_opt_int(e, :ncertified),
        _snap_int(e, :real),
        _snap_opt_int(e, :nonreal),
        _snap_int(e, :failed),
        _snap_opt_int(e, :distinct),
        _snap_int(e, :distinct_real),
        _snap_opt_int(e, :distinct_nonreal),
        _snap_int(e, :undecided),
        get(e, :undecided, 0) isa Bool,
        _snap_int(e, :spilled),
        _snap_int(e, :file_bytes),
        haskey(e, :outputs),
        _snap_int(e, :regular),
        _snap_int(e, :real_regular),
        _snap_int(e, :singular),
        _snap_int(e, :real_singular),
        _snap_int(e, :unsure),
        _snap_int(e, :paths),
        Symbol(get(e, :status, :none)),
        _snap_int(e, :solutions),
        _snap_int(e, :orbits),
        _snap_int(e, :current_loop),
        _snap_int(e, :last_loop),
        _snap_int(e, :cycles),
        _snap_int(e, :no_change),
        _snap_float(e, :estimate),
        _snap_int(e, :failures),
        _snap_float(e, :trace_error),
        _snap_int(e, :loops),
        _snap_int(e, :certified_loops),
        _snap_int(e, :matched),
        _snap_int(e, :inferred),
        _snap_int(e, :cancelled),
        Symbol(get(e, :return_code, :none)),
        haskey(e, :steps),
        _snap_int(e, :steps),
        _snap_int(e, :rejections),
    )
end
Base.convert(::Type{_ProgressSnapshot}, e::NamedTuple) = _progress_snapshot(e)

Base.@kwdef mutable struct _ProgressPanel{IOType <: IO}
    output::TerminalProgress{IOType}
    mode::Symbol = :geometry
    lines::Int = 0
    last_size::Tuple{Int, Int} = (0, 0)
    last_frame::Float64 = -Inf
    method::String = ""
    homotopy::String = ""
    # Panels without a v2 counterpart (pseudo witness sets).
    input::String = ""
    layer::String = ""
    stage::String = ""
    reason::String = ""
    activity::String = ""
    detail::String = ""
    preview::String = ""
    phase_start::Float64 = 0.0
    phase_paths::Int = 0
    summary::String = ""
    completed::Vector{String} = String[]
    warning::Bool = false
    # Counters for every mode.
    saved::Int = 0
    reused::Int = 0
    repaired::Int = 0
    retries::Int = 0
    finished::Bool = false
    stopped::String = ""
    # solve, certify and solving for many parameters
    phase::Symbol = :none
    done::Int = 0
    total::Int = 0
    tracked::Int = 0
    counts::Dict{Symbol, Int} = Dict{Symbol, Int}()
    final::Union{Nothing, _ProgressSnapshot} = nothing
    # monodromy_solve
    discovery::Union{Nothing, _ProgressSnapshot} = nothing
    # Decomposition: the witness set block and the decomposition block.
    layer_label::String = ""
    layer_value::String = ""
    task_label::String = ""
    task_value::String = ""
    witness_points::Vector{Pair{Int, Int}} = Pair{Int, Int}[]
    witness_time::Float64 = NaN
    decomposing::Bool = false
    nsets::Int = 0
    set_index::Int = 0
    points_left::Int = 0
    decomposition_status::String = "partitioning points"
    current_dim::Int = -1
    degrees::Vector{Pair{Int, Vector{Int}}} = Pair{Int, Vector{Int}}[]
    geometry_status::Symbol = :none
    issues::Int = 0
    reasons::Vector{String} = String[]
end
_ProgressPanel(output::TerminalProgress{IOType}) where {IOType <: IO} =
    _ProgressPanel{IOType}(; output)

_label(s) = replace(string(s), '_' => ' ')
_method_label(m) = m === :u_regeneration ? "u-regeneration" : _label(m)

# The first line of every panel: `method  /  stage`.
_progress_title(p) = p.method * (isempty(p.homotopy) ? "" : " · " * p.homotopy) *
    "  /  " * _progress_stage(p)

function _progress_stage(p)
    isempty(p.stopped) || return "stopped"
    return _progress_stage(_progress_mode(p.mode), p)
end

function _duration(seconds)
    t = floor(Int, seconds)
    minutes, s = divrem(t, 60)
    h, m = divrem(minutes, 60)
    return string(h == 0 ? "" : "$h:", lpad(m, 2, '0'), ":", lpad(s, 2, '0'))
end

function _eta_text(e, width = 98)
    scope = e.eta_scope
    scope === :none && return ""
    seconds = e.eta_seconds
    duration = if isnothing(seconds) || !isfinite(seconds)
        "--:--"
    elseif seconds >= 1000 * 86400
        ">999d"
    elseif 0 < seconds < 1
        "<1s"
    else
        _duration(ceil(seconds))
    end
    label = uppercasefirst(string(scope)) * " ETA " * duration
    textwidth(label) <= width && return label
    return textwidth(duration) + 4 <= width ? "ETA " * duration : duration
end

_progress_units(done, total, units) = total <= 0 ? 0 :
    Int(fld(widemul(units, clamp(done, 0, total)), total))

# Bound the number of intermediate observations for a path batch.
_progress_stride(total) = max(1, cld(total, 500))

function _meter(done, total, width; show_counts = true)
    counts = show_counts ? "$done/$total" : ""
    width -= max(0, length(counts) - 9)
    width < 6 && return counts
    slots = min(width, 16)
    n = _progress_units(done, total, slots)
    bar = repeat("━", n) * repeat("─", slots - n)
    return show_counts ? bar * "  " * counts : bar
end

# All panels with a known target use the same line, including timing and color.
# For an adaptive path only the segment position is known, not its step count.
function _progress_meter!(add, p, e, width, desc; show_counts = true)
    done = p.finished ? p.total : p.done
    finished = p.finished || (p.total > 0 && done >= p.total)
    timing = _v2_timing(e, e.elapsed - p.phase_start; finished, phase = p.mode === :solve)
    line = desc
    if p.total > 0
        percent = string(_progress_units(done, p.total, 100), "%")
        space = width - textwidth(desc) - textwidth(timing) - textwidth(percent) - 6
        bar = _meter(done, p.total, space - (show_counts ? 11 : 0); show_counts)
        isempty(bar) || (line *= "  " * bar)
        line *= "  " * percent
        # On narrow screens retain the position before the label or the clock.
        if textwidth(line) > width
            short = bar * "  " * percent
            line = !isempty(bar) && textwidth(short) <= width ? short : percent
        end
    end
    textwidth(line) + 2 + textwidth(timing) <= width && (line *= "  " * timing)
    return add(line, p.warning ? "33" : p.finished ? "32" : "1")
end

_progress_values!(add, vals) = foreach(line -> add(line), Printing.label_value_lines(vals))
_progress_log(vals) = join((a * ": " * b for (a, b) in vals), "   ")

function _counts(panel)
    return join(
        (
            "$n $name" for (n, name) in (
                    (panel.saved, "saved"), (panel.reused, "reused"),
                    (panel.repaired, "repaired"), (panel.retries, panel.retries == 1 ? "retry" : "retries"),
                ) if n > 0
        ), "   "
    )
end

_quantity(n, noun) = "$n " * noun * (n == 1 ? "" : endswith(noun, "witness") ? "es" : "s")

function _size_summary(sizes)
    length(sizes) <= 10 && return join(sizes, ", ")
    # Keep large layers readable when many orbits are singletons.
    counts = Dict{Int, Int}()
    for d in sizes
        counts[d] = get(counts, d, 0) + 1
    end
    return join(("$(counts[d]) of size $d" for d in sort!(collect(keys(counts)))), "   ")
end

function _remember_row!(p, row)
    p.output.live || return
    length(p.completed) >= 7 && popfirst!(p.completed)
    return push!(p.completed, row)
end

# v2 durations: h:mm:ss.
function _v2_time(seconds)
    t = isfinite(seconds) ? max(0, floor(Int, seconds)) : 0
    minutes, sec = divrem(t, 60)
    h, m = divrem(minutes, 60)
    return string(h, ":", lpad(m, 2, '0'), ":", lpad(sec, 2, '0'))
end

# `ETA: h:mm:ss` while an estimate exists, otherwise the elapsed time.
function _v2_timing(e, elapsed; finished::Bool = false, phase::Bool = false)
    s = e.eta_seconds
    !finished && e.eta_scope !== :none && !isnothing(s) && isfinite(s) &&
        return "ETA: " * _v2_time(ceil(s))
    return (phase ? "Phase time: " : "Time: ") * _v2_time(elapsed)
end

_is_final(p) = p.finished || !isempty(p.stopped) || !isempty(p.summary)

function _set_entry!(v::Vector{Pair{Int, T}}, d::Int, x::T) where {T}
    i = findfirst(q -> first(q) == d, v)
    isnothing(i) ? push!(v, d => x) : (v[i] = d => x)
    return v
end

# Counters added in v3: retries and checkpoints.
function _extra_values!(vals, p)
    p.retries > 0 && push!(vals, "Retries" => string(p.retries))
    if p.saved + p.reused + p.repaired > 0
        push!(
            vals, "Checkpoints (saved / reused)" => "$(p.saved) / $(p.reused)" *
                (p.repaired > 0 ? " ($(p.repaired) repaired)" : "")
        )
    end
    return vals
end

const _SPINNER = ('◐', '◓', '◑', '◒')
_spinner(elapsed) = _SPINNER[mod(floor(Int, 4 * max(elapsed, 0.0)), 4) + 1]

# Return the line for a redirected log. Suppress transient batch updates.
function _update_panel!(p, e, width)
    k = e.kind
    if k === :start
        p.mode = e.mode
        p.method = _method_label(e.method)
        _on_progress_start!(_progress_mode(p.mode), p, e)
        return _progress_title(p)
    elseif k === :stopped
        p.stopped = "Stopped ($(e.error))"
        p.warning = true
        return p.stopped
    elseif k === :checkpoint
        e.source === :reused ? (p.reused += 1) :
            e.source === :repaired ? (p.repaired += 1) : (p.saved += 1)
        return ""
    end
    return _update_mode_panel!(_progress_mode(p.mode), p, e, width)
end

# Pseudo witness set panels have no v2 counterpart.
function _generic_lines!(add, p, e)
    final = _is_final(p)
    add(p.layer, "1")
    if !final
        add(p.activity)
        add(p.detail, "36")
        add(p.preview, "1;36")
    end
    for row in last(p.completed, 7)
        add("  " * row, occursin("partial", row) || occursin("unresolved", row) ? "33" : "")
    end
    add(_counts(p), "2")
    add(p.reason, "33")
    return add(p.summary, p.warning ? "1;33" : "1;32")
end

# Count terminal cells. A character can occupy two columns or be part of a
# combining sequence. Reserve the final column to avoid automatic wrapping.
function _clip_progress(s, width)
    s = replace(s, r"[\x00-\x1f\x7f-\x9f]" => " ")
    textwidth(s) <= width && return s
    cells = 0
    stop = 0
    for cluster in Base.Unicode.graphemes(s)
        cells += textwidth(cluster)
        cells >= width && break
        stop += ncodeunits(cluster)
    end
    return SubString(s, 1, prevind(s, stop + 1)) * "…"
end

function _display_progress!(p, e, delay = 0.0)
    # Keep the counter and ETA on the same scale while a leg solves a chunk.
    e.kind === :batch && e.eta_scope === :leg &&
        e.stage in (:tracking, :endgame, :certification) && return
    out = p.output
    # Check live-TTY delay and frame-interval throttle BEFORE displaysize/formatting on
    # high-frequency `:batch` events so hot loops never pay terminal ioctls per batch.
    # The finish event uses the last batch counts for parameter sweeps and
    # iterators. Always apply those counts, even when we skip the redraw.
    if out.live && (e.kind === :step || (e.kind === :batch && e.done < e.total)) && !_is_final(p)
        (e.elapsed < delay || e.elapsed - p.last_frame < out.interval) && return
    end
    height, columns = out.live ? displaysize(out.io) : (24, 100)
    # A resize can reflow or discard the old rows. Do not move the cursor
    # back into output that we can no longer identify as our own.
    if p.last_size != (height, columns)
        p.lines = 0
        p.last_size = (height, columns)
    end
    log = _update_panel!(p, e, clamp(columns, 1, 100))
    if !out.live
        isempty(log) || println(out.io, "[", _duration(e.elapsed), "] ", rstrip(log))
        return
    end
    final = _is_final(p)
    e.elapsed < delay && return
    final || e.elapsed - p.last_frame >= out.interval || return
    p.last_frame = e.elapsed
    height >= 2 && columns >= 2 || return
    width = min(columns - 1, 98)
    lines = String[]
    function add(s, color = "")
        isempty(s) && return
        text = _clip_progress(s, width)
        return push!(lines, out.color && !isempty(color) ? "\e[" * color * "m" * text * "\e[0m" : text)
    end
    # The method line of v3, then the blocks of v2.
    title = _progress_title(p)
    add(textwidth(title) > width ? _progress_stage(p) : title, "1;36")
    _render_mode_lines!(_progress_mode(p.mode), add, p, e, width)
    isempty(p.stopped) || add(p.stopped * "   " * _counts(p), "1;33")
    # Leave the cursor visible. Erase only the rows owned by this panel.
    # Keep the stage visible on short screens. A stop message takes priority.
    if length(lines) >= height
        if !isempty(p.stopped)
            lines = last(lines, height - 1)
        elseif p.warning
            lines = [first(lines); last(lines, height - 2)]
        else
            resize!(lines, height - 1)
        end
    end
    frame = IOBuffer()
    for _ in 1:p.lines
        print(frame, "\e[1A\r\e[2K")
    end
    for s in lines
        println(frame, s)
    end
    write(out.io, take!(frame))
    flush(out.io)
    return p.lines = length(lines)
end

function _progress_batch(stage, done, total; leg = 1, legs = 1)
    _observing(:monodromy) && return
    return _progress(:batch; stage, done, total, leg, legs)
end

function _progress_loop(parent, verified, loop, paths; resumed = false)
    isnothing(_observer()) && return
    # Compress paths on a copy so solver and checkpoint state stay untouched.
    roots = copy(parent)
    sizes = zeros(Int, length(parent))
    for i in eachindex(parent)
        r = i
        while roots[r] != r
            r = roots[r]
        end
        j = i
        while roots[j] != r
            nxt = roots[j]
            roots[j] = r
            j = nxt
        end
        sizes[r] += 1
    end
    sort!(filter!(!iszero, sizes))
    return _progress(
        :loop; loop, paths, resumed, total = length(parent), verified = count(verified),
        groups = length(sizes), sizes
    )
end

function _progress_option(progress, show_progress, default = nothing)
    isnothing(progress) && return isnothing(show_progress) ? default : show_progress
    isnothing(show_progress) && return progress
    progress === :auto || throw(ArgumentError("use either progress or show_progress"))
    return show_progress
end

# Running counts that v2 showed below its progress bars.
const _PROGRESS_COUNTS = (
    :regular, :real_regular, :singular, :real_singular, :certified,
    :real_certified, :failed, :paths, :results,
)

struct _PathProgress{O <: _ProgressObserver}
    observer::O
    stage::Symbol
    total::Int
    done::Threads.Atomic{Int}
    lock::ReentrantLock
    reported::Base.RefValue{Int}
    counts::NTuple{9, Threads.Atomic{Int}}
end

function _path_progress(stage, total)
    observer = _observer()
    (
        isnothing(observer) || observer.mode === :monodromy ||
            (total <= 1 && stage !== :base_fiber) ||
            (stage === :certification && observer.mode !== :solve) ||
            observer.estimate.scope === :leg
    ) && return nothing
    return _PathProgress(
        observer, stage, total, Threads.Atomic{Int}(0), ReentrantLock(), Ref(0),
        ntuple(_ -> Threads.Atomic{Int}(0), length(_PROGRESS_COUNTS))
    )
end

_count_snapshot(c::_PathProgress) =
    NamedTuple{_PROGRESS_COUNTS}(ntuple(i -> c.counts[i][], length(_PROGRESS_COUNTS)))

_advance_paths!(::Nothing, n = 1; kwargs...) = nothing
Base.@nospecializeinfer @noinline function _advance_paths_active!(c::_PathProgress, n::Int)
    n > 0 || return
    old = Threads.atomic_add!(c.done, n)
    # Bound callback volume and serialize observations in completion order.
    step = _progress_stride(c.total)
    div(old, step) == div(old + n, step) && return
    trylock(c.lock) || return
    try
        done = c.done[]
        c.reported[] < done < c.total || return
        c.reported[] = done
        _emit_progress(
            c.observer, :batch; stage = c.stage, done, total = c.total, leg = 1,
            legs = 1, counts = _count_snapshot(c)
        )
    finally
        unlock(c.lock)
    end
end
function _advance_paths!(c::_PathProgress, n = 1; kwargs...)
    for (k, v) in kwargs
        i = findfirst(==(k), _PROGRESS_COUNTS)
        i === nothing || iszero(v) || Threads.atomic_add!(c.counts[i], Int(v))
    end
    return Base.inferencebarrier(_advance_paths_active!)(c, Int(n))
end

# Emit the final counts of a stage. The batch counter skips the last update.
function _finish_paths!(c::_PathProgress)
    return _emit_progress(
        c.observer, :batch; stage = c.stage, done = c.total, total = c.total,
        leg = 1, legs = 1, counts = _count_snapshot(c)
    )
end
_finish_paths!(::Nothing) = nothing

function _solve_stage(stage, total)
    _observing(:solve) && _progress(:stage; stage, total)
    return nothing
end

function _throughput(done, elapsed, unit)
    elapsed >= 0.1 && done > 0 || return ""
    rate = done / elapsed
    value = rate < 10 ? round(rate; digits = 1) :
        rate >= typemax(Int) ? round(rate; sigdigits = 4) : round(Int, rate)
    return "Average   $value $unit/s"
end

Base.show(io::IO, t::TerminalProgress) = print(
    io, "TerminalProgress(",
    t.live ? "live" : "log", t.color ? ", color" : "", ")"
)

# Clean unexported module API (no `_` prefixes across module boundaries)
const Mode = _ProgressMode
const Observer = _ProgressObserver
const Panel = _ProgressPanel
const PathProgress = _PathProgress
const register_mode! = _register_progress_mode!
const with = _with_progress
const emit = _progress
const emit_to = _emit_progress
const option = _progress_option
const observer = _observer
const observing = _observing
const live_terminal = _live_terminal
const stage = _progress_stage
const finish = _progress_finish
const initial_delay = _progress_initial_delay
const start_event = _progress_start_event
const on_start! = _on_progress_start!
const update_panel! = _update_mode_panel!
const render_lines! = _render_mode_lines!
const batch = _progress_batch
const loop = _progress_loop
const log = _progress_log
const meter! = _progress_meter!
const title = _progress_title
const stride = _progress_stride
const values! = _progress_values!
const extra_values! = _extra_values!
const label = _label
const quantity = _quantity
const spinner = _spinner
const method_label = _method_label
const v2_time = _v2_time
const v2_timing = _v2_timing
const set_entry! = _set_entry!
const generic_lines! = _generic_lines!
const remember_row! = _remember_row!
const size_summary = _size_summary
const is_final = _is_final
const counts = _counts
const duration = _duration
const path_progress = _path_progress
const advance_paths! = _advance_paths!
const finish_paths! = _finish_paths!
const solve_stage = _solve_stage
const throughput = _throughput

end # module Progress
