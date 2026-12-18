export TerminalProgress

"""
    TerminalProgress(io=stderr; live=..., color=..., interval=0.1)

Display solve, monodromy or decomposition progress. Live mode redraws a small panel in place.
Redirected streams receive plain text. Set `interval` in seconds between
intermediate frames. The ETA covers the current phase, leg, target or trace
test. The display shows `--:--` when no estimate is available. A resize
starts a new panel to avoid erasing earlier terminal output.
"""
struct TerminalProgress
    io::IO
    live::Bool
    color::Bool
    interval::Float64
end

_live_terminal(io) = get(io, :live, io isa Base.TTY) && get(ENV, "TERM", "") != "dumb"

function TerminalProgress(io::IO = stderr; live::Bool = _live_terminal(io),
    color::Bool = get(io, :color, live) && !haskey(ENV, "NO_COLOR"), interval::Real = 0.1)
    isfinite(interval) && interval >= 0 || throw(ArgumentError("invalid refresh interval"))
    TerminalProgress(io, live, live && color, Float64(interval))
end

# A target is local to one phase, path leg, discovery run or trace test.
# Never extrapolate a path rate across a change of homotopy or a restart.
Base.@kwdef mutable struct _ProgressEstimate
    scope::Symbol = :none
    start::Float64 = 0.0
    initial::Int = 0
    previous::Int = 0
    reused::Bool = false
    seconds::Union{Nothing,Float64} = nothing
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
    nothing
end

function _update_estimate!(a, e)
    if e.kind === :batch
        # A regeneration leg contains many short solves. Their counters
        # start at zero on every chunk and must not reset the leg timer.
        inner = e.stage in (:tracking, :endgame, :certification)
        a.scope === :leg && inner && return
        scope = inner || e.stage === :singular ? :phase : :leg
        _estimate!(a, scope, e.elapsed, e.done, e.total; restart = e.done == 0)
    elseif e.kind === :complement_batch
        _estimate!(a, :phase, e.elapsed, e.done, e.total; restart = e.done == 0)
    elseif e.kind === :discovery
        done, target = isnothing(e.expected_orbits) ? (e.solutions, e.expected) :
            (e.orbits, e.expected_orbits)
        _estimate!(a, :target, e.elapsed, done, target;
            stalled = e.stagnant > 0 && done == a.previous)
    elseif e.kind === :loop
        _estimate!(a, :trace, e.elapsed, e.verified, e.total;
            restart = e.resumed, stalled = e.verified == a.previous)
    elseif e.kind === :checkpoint
        if e.source === :reused
            a.reused = true
            a.seconds = nothing
        end
    elseif e.kind !== :retry || e.action in (:new_slice, :cofactor_cut, :square_system, :new_loops)
        a.scope, a.seconds, a.reused = :none, nothing, false
    end
    nothing
end

# One observer per top-level calculation. A checkpoint never includes it.
struct _ProgressObserver
    emit::Function
    start::UInt64
    mode::Symbol
    estimate::_ProgressEstimate
    lock::ReentrantLock
end
_ProgressObserver(emit::Function, start::UInt64, mode::Symbol, estimate::_ProgressEstimate) =
    _ProgressObserver(emit, start, mode, estimate, ReentrantLock())
_observer() = get(task_local_storage(), _ProgressObserver, nothing)
_observing(mode) = (o = _observer(); !isnothing(o) && o.mode === mode)

Base.@nospecializeinfer @noinline function _emit_progress_active(@nospecialize(observer), @nospecialize(kind), @nospecialize(fields))
    lock(observer.lock) do
        elapsed = (time_ns() - observer.start) / 1e9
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

Base.@nospecializeinfer @noinline function _with_progress_active(@nospecialize(f), @nospecialize(option),
        automatic::Bool, method::Symbol, @nospecialize(F), @nospecialize(seed), mode::Symbol)
    option === true && (option = TerminalProgress())
    option isa IO && (option = TerminalProgress(option))
    emit = if option isa TerminalProgress
        panel = _ProgressPanel(option)
        delay = automatic && mode !== :geometry ? 0.4 : 0.0
        event -> _display_progress!(panel, event, delay)
    elseif option isa Function
        option
    else
        throw(ArgumentError("progress must be :auto, a Bool, an IO, TerminalProgress or a function"))
    end
    task_local_storage(_ProgressObserver, _ProgressObserver(emit, time_ns(), mode, _ProgressEstimate())) do
        if mode === :complement
            _progress(:start; mode, method, ambient_dim = F.ambient_dim, degree = F.degree,
                components = F.components, workers = F.workers, seed)
        elseif mode === :pseudo_witness
            _progress(:start; mode, method, source_dim = F.source_dim, target_dim = F.target_dim,
                workers = F.workers, seed)
        else
            m, n = size(mode === :geometry ? _extract_modelkit_system(F) : F)
            _progress(:start; mode, method, equations = m, variables = n, seed)
        end
        D = try
            f()
        catch err
            _progress(:stopped; error = nameof(typeof(err)))
            rethrow()
        end
        mode === :complement && return _finish_complement_progress(D)
        mode === :pseudo_witness && return _finish_pseudo_witness_progress(D)
        mode === :geometry || return _finish_solver_progress(D)
        report = diagnose(D)
        issues = [e.reason for e in report.events if e.outcome === :unresolved]
        _progress(:finish; status = report.status, issues = length(issues), reasons = unique(issues),
            witnesses = sum(degree, D.sets; init = 0), components = length(D.components))
        D
    end
end

Base.@nospecializeinfer function _with_progress(@nospecialize(f), @nospecialize(option), method::Symbol,
        @nospecialize(F), @nospecialize(seed); mode::Symbol = :geometry)
    option === nothing && return f()  # Nested stages inherit the active observer.
    automatic = option === :auto
    if automatic
        # A nested solve must not start a second panel, even under progress=false.
        haskey(task_local_storage(), _ProgressObserver) && return f()
        _live_terminal(stderr) || return f()
        option = true
    end
    option === false && return task_local_storage(f, _ProgressObserver, nothing)
    Base.inferencebarrier(_with_progress_active)(f, option, automatic, method, F, seed, mode)
end

Base.@kwdef mutable struct _ProgressPanel
    output::TerminalProgress
    mode::Symbol = :geometry
    lines::Int = 0
    last_size::Tuple{Int,Int} = (0, 0)
    last_frame::Float64 = -Inf
    method::String = ""
    input::String = ""
    layer::String = ""
    stage::String = ""
    reason::String = ""
    split::Bool = false
    activity::String = ""
    detail::String = ""
    preview::String = ""
    phase_start::Float64 = 0.0
    phase_paths::Int = 0
    summary::String = ""
    completed::Vector{String} = String[]
    saved::Int = 0
    reused::Int = 0
    repaired::Int = 0
    retries::Int = 0
    warning::Bool = false
end
_ProgressPanel(output) = _ProgressPanel(; output)

_label(s) = replace(string(s), '_' => ' ')
function _duration(seconds)
    t = floor(Int, seconds)
    minutes, s = divrem(t, 60)
    h, m = divrem(minutes, 60)
    string(h == 0 ? "" : "$h:", lpad(m, 2, '0'), ":", lpad(s, 2, '0'))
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
    textwidth(duration) + 4 <= width ? "ETA " * duration : duration
end

_progress_units(done, total, units) = total <= 0 ? 0 :
    Int(fld(widemul(units, clamp(done, 0, total)), total))

function _meter(done, total, width)
    width -= max(0, length("$done/$total") - 9)
    width < 6 && return "$done/$total"
    slots = min(width, 16)
    n = _progress_units(done, total, slots)
    repeat("━", n) * repeat("─", slots - n) * "  $done/$total"
end

function _counts(panel)
    join(("$n $name" for (n,name) in ((panel.saved,"saved"), (panel.reused,"reused"),
        (panel.repaired,"repaired"), (panel.retries, panel.retries == 1 ? "retry" : "retries")) if n > 0), "   ")
end

_quantity(n, noun) = "$n " * noun * (n == 1 ? "" : endswith(noun, "witness") ? "es" : "s")

function _size_summary(sizes)
    length(sizes) <= 10 && return join(sizes, ", ")
    # Keep large layers readable when many orbits are singletons.
    counts = Dict{Int,Int}()
    for d in sizes
        counts[d] = get(counts, d, 0) + 1
    end
    join(("$(counts[d]) of size $d" for d in sort!(collect(keys(counts)))), "   ")
end

function _remember_row!(p, row)
    p.output.live || return
    length(p.completed) >= 7 && popfirst!(p.completed)
    push!(p.completed, row)
end

# Return the line for a redirected log. Suppress transient batch updates.
function _update_panel!(p, e, width)
    k = e.kind
    k in (:loop, :checkpoint) || (p.preview = "")
    if k === :start
        p.mode = e.mode
        p.method = _label(e.method)
        if p.mode === :complement
            p.input = "ambient dim $(e.ambient_dim)   degree $(e.degree)   " *
                _quantity(e.workers, "worker")
            isnothing(e.seed) || (p.input *= "   seed $(e.seed)")
            p.stage = "INITIALIZATION"
            return "HomotopyContinuation   $(p.method)   $(p.input)"
        elseif p.mode === :pseudo_witness
            p.input = "ℂ^$(e.source_dim) -> ℂ^$(e.target_dim)   " *
                _quantity(e.workers, "worker")
            isnothing(e.seed) || (p.input *= "   seed $(e.seed)")
            p.stage = "INITIALIZATION"
            return "HomotopyContinuation   $(p.method)   $(p.input)"
        end
        p.input = _quantity(e.equations, "equation") * "   " * _quantity(e.variables, "variable")
        isnothing(e.seed) || (p.input *= "   seed $(e.seed)")
        p.mode === :solve && (p.stage = "PREPARATION")
        p.mode === :monodromy && (p.stage = "START SOLUTIONS")
        return "HomotopyContinuation   $(p.method)   $(p.input)"
    elseif k === :stopped
        p.warning = true
        p.summary = "STOPPED   $(e.error)"
        return p.summary * "   " * _counts(p)
    elseif p.mode === :complement && k !== :checkpoint
        return _update_complement_panel!(p, e, width)
    elseif p.mode === :pseudo_witness && k !== :checkpoint
        return _update_pseudo_witness_panel!(p, e, width)
    elseif p.mode !== :geometry && k !== :checkpoint
        return _update_solver_panel!(p, e, width)
    elseif k === :layer
        what = e.stage === :equation ? "Equation $(e.index)   degree $(e.degree)" :
            "$(_label(e.stage))   dim $(e.dimension)"
        p.stage = "WITNESS SETS"
        p.layer = "Layer $(e.step)/$(e.total)   $what"
        p.detail = p.activity = ""
        return p.layer
    elseif k === :singular
        p.activity = "Dim $(e.dimension)   checking " * _quantity(e.count, "singular cluster")
        p.detail = ""
        return p.activity
    elseif k === :resolution
        p.activity = "Dim $(e.dimension)   " * _quantity(e.recovered, "regularized witness") *
            "   " * _quantity(e.higher, "path") * " on larger components   $(e.unresolved) unresolved"
        p.detail = ""
        return p.activity
    elseif k === :containment
        p.activity = "Dim $(e.dimension)   $(e.kept) retained   $(e.cut) to intersect"
        p.detail = ""
        return p.activity
    elseif k === :paths
        p.activity = "$(_label(e.stage))   dim $(e.dimension)   " * _quantity(e.total, "path")
        p.detail = ""
        return p.activity
    elseif k === :batch
        leg = e.legs > 1 ? "   leg $(e.leg)/$(e.legs)" : ""
        label = "$(_label(e.stage))$leg   "
        width < 42 && !isempty(leg) && (label = strip(leg) * "   ")
        p.detail = label * _meter(e.done, e.total, width - length(label) - 12)
        return e.done == e.total && !(e.stage in (:tracking, :endgame)) ?
            "$(_label(e.stage))$leg   $(e.done)/$(e.total)" : ""
    elseif k === :checkpoint
        e.source === :reused ? (p.reused += 1) :
            e.source === :repaired ? (p.repaired += 1) : (p.saved += 1)
    elseif k === :retry
        p.retries += 1
        p.detail = "Retry   $(_label(e.action))"
        haskey(e, :limit) && (p.detail *= "   loop limit $(e.limit) without progress")
        return p.detail
    elseif k === :witnesses
        more = isnothing(e.remaining) ? "" : "   $(e.remaining) continue"
        p.warning |= e.coverage === :partial
        label = "Dim $(e.dimension)   " * _quantity(e.count, "witness")
        row = rpad(label, 23) * _label(e.coverage) * more
        _remember_row!(p, row)
        p.detail = p.activity = ""
        return row
    elseif k === :partition
        if e.step == 1
            empty!(p.completed)
        end
        p.split = true
        p.stage = "COMPONENTS"
        p.layer = "Partition $(e.step)/$(e.total)   dim $(e.dimension)   " * _quantity(e.count, "witness")
        p.detail = p.activity = ""
        return p.layer
    elseif k === :loop
        state = e.resumed ? "Resume" : "Monodromy"
        p.activity = "$state   loop $(e.loop)   $(e.paths) path legs   " * _quantity(e.groups, "part")
        p.detail = "Trace   " * _meter(e.verified, e.total, width - 30) * " witnesses"
        p.preview = "Provisional sizes   " * _size_summary(e.sizes)
        return e.resumed || e.loop == 1 || e.loop % 10 == 0 ? p.activity * "   " * p.preview : ""
    elseif k === :components
        verdict = e.tested ? (e.passed ? "trace passed" : "trace unresolved") : "no trace needed"
        p.warning |= !e.passed
        label = "Dim $(e.dimension)   " * _quantity(length(e.degrees), "component")
        degrees = if p.output.live && length(e.degrees) > 10
            _size_summary(e.degrees)
        else
            join(sort(e.degrees), width < 72 ? "," : ", ")
        end
        row = if width < 72
            short = "Dim $(e.dimension)   deg $degrees   $verdict"
            textwidth(short) < width ? short : "Dim $(e.dimension)   $verdict   deg $degrees"
        else
            rpad(label, 24) * rpad(verdict, 20) * "degrees " * degrees
        end
        _remember_row!(p, row)
        p.detail = p.activity = ""
        return row
    elseif k === :finish
        p.warning = e.status === :partial
        p.layer = ""
        p.summary = uppercase(string(e.status)) * "   " * _quantity(e.witnesses, "witness")
        p.split && (p.summary *= "   " * _quantity(e.components, "component"))
        if p.warning
            p.summary *= "   $(e.issues) unresolved"
            p.reason = "Check " * join(_label.(e.reasons), ", ") * "   ·   diagnose(D)"
            return p.summary * "   " * _counts(p) * "   " * join(_label.(e.reasons), ", ")
        end
        return p.summary * "   " * _counts(p)
    end
    ""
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
    SubString(s, 1, prevind(s, stop + 1)) * "…"
end

function _display_progress!(p, e, delay = 0.0)
    # Keep the counter and ETA on the same scale while a leg solves a chunk.
    e.kind === :batch && e.eta_scope === :leg &&
        e.stage in (:tracking, :endgame, :certification) && return
    out = p.output
    # Check live-TTY delay and frame-interval throttle BEFORE displaysize/formatting on
    # high-frequency `:batch` events so hot loops never pay terminal ioctls per batch.
    if out.live && (e.kind === :batch || e.kind === :complement_batch || e.kind === :complement_wave) && isempty(p.summary)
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
    final = !isempty(p.summary)
    e.elapsed < delay && return
    final || e.elapsed - p.last_frame >= out.interval || return
    p.last_frame = e.elapsed
    height >= 2 && columns >= 2 || return
    width = min(columns - 1, 98)
    lines = String[]
    function line(s, color = "")
        isempty(s) && return
        text = _clip_progress(s, width)
        push!(lines, out.color && !isempty(color) ? "\e[" * color * "m" * text * "\e[0m" : text)
    end
    title = (width < 40 ? "HC  /  " : "HomotopyContinuation  /  ") * p.method
    clock = _duration(e.elapsed)
    eta = final ? "" : _eta_text(e, width)
    timing = isempty(eta) ? clock : eta * "   Elapsed " * clock
    if textwidth(title) + textwidth(timing) >= width && !isempty(eta)
        timing = eta
        textwidth(title) + textwidth(eta) >= width && (title = "")
    end
    line(title * repeat(" ", max(0, width - textwidth(title) - textwidth(timing))) * timing, "1;36")
    width >= 46 && height >= 12 && line(p.input, "2")
    prefix = isempty(p.stage) ? "" : p.stage * "  "
    line(prefix * repeat("─", max(0,width-textwidth(prefix))), "2;36")
    line(p.layer, "1")
    if e.kind !== :finish
        line(p.activity)
        line(p.detail, "36")
        line(p.preview, "1;36")
    end
    counts = _counts(p)
    limit = min(7, max(0, height - length(lines) - 4))
    for row in last(p.completed, limit)
        line("  " * row, occursin("partial", row) || occursin("unresolved", row) ? "33" : "")
    end
    line(counts, "2")
    line(p.reason, "33")
    line(p.summary, p.warning ? "1;33" : "1;32")
    # Leave the cursor visible. Erase only the rows owned by this panel.
    if !final && height <= length(lines) && !isempty(eta)
        # In a short terminal keep the active counter and ETA together.
        empty!(lines)
        metric = e.kind === :discovery ? p.layer : p.mode === :geometry ? p.detail : p.activity
        height > 2 && line(metric, "1")
        line(eta, "36")
    end
    lines = last(lines, height - 1)
    frame = IOBuffer()
    for _ in 1:p.lines
        print(frame, "\e[1A\r\e[2K")
    end
    for s in lines
        println(frame, s)
    end
    write(out.io, take!(frame))
    flush(out.io)
    p.lines = length(lines)
end

function _progress_batch(stage, done, total; leg = 1, legs = 1)
    _observing(:monodromy) && return
    _progress(:batch; stage, done, total, leg, legs)
end

function _progress_loop(parent, verified, loop, paths; resumed = false)
    isnothing(_observer()) && return
    # uf_find compresses paths. Leave the solver and checkpoint state untouched.
    roots = copy(parent)
    sizes = zeros(Int, length(parent))
    for i in eachindex(parent)
        sizes[uf_find(roots, i)] += 1
    end
    sort!(filter!(!iszero, sizes))
    _progress(:loop; loop, paths, resumed, total = length(parent), verified = count(verified),
        groups = length(sizes), sizes)
end
