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
        # A calculation started by the callback must not publish to this
        # observer. Its workers would wait for the lock held by the callback.
        event -> task_local_storage(() -> option(event), _ProgressObserver, nothing)
    else
        throw(ArgumentError("progress must be :auto, a Bool, an IO, TerminalProgress or a function"))
    end
    task_local_storage(_ProgressObserver, _ProgressObserver(emit, time_ns(), mode, _ProgressEstimate())) do
        if mode === :pseudo_witness
            _progress(:start; mode, method, source_dim = F.source_dim, target_dim = F.target_dim,
                workers = F.workers, seed)
        else
            m, n = size(mode === :geometry || _proof_mode(mode) ? _extract_modelkit_system(F) : F)
            _progress(:start; mode, method, equations = m, variables = n, seed)
        end
        D = try
            f()
        catch err
            _progress(:stopped; error = nameof(typeof(err)))
            rethrow()
        end
        mode === :pseudo_witness && return _finish_pseudo_witness_progress(D)
        _proof_mode(mode) && return _finish_proof_progress(D)
        if mode === :intersect || mode === :membership
            _progress(:finish; status = :done)
            return D
        end
        mode === :geometry || return _finish_solver_progress(D)
        if method === :move_slice
            _progress(:witnesses; dimension = dim(D), count = degree(D), D.coverage, remaining = nothing)
            _progress(:finish; status = D.coverage === :partial ? :partial : :done,
                issues = 0, reasons = Symbol[],
                witnesses = degree(D), components = 0)
            return D
        end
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
    counts::Dict{Symbol,Int} = Dict{Symbol,Int}()
    final::Union{Nothing,NamedTuple} = nothing
    # monodromy_solve
    discovery::Union{Nothing,NamedTuple} = nothing
    # Decomposition: the witness set block and the decomposition block.
    layer_label::String = ""
    layer_value::String = ""
    task_label::String = ""
    task_value::String = ""
    witness_points::Vector{Pair{Int,Int}} = Pair{Int,Int}[]
    witness_time::Float64 = NaN
    decomposing::Bool = false
    nsets::Int = 0
    set_index::Int = 0
    points_left::Int = 0
    decomposition_status::String = "partitioning points"
    current_dim::Int = -1
    degrees::Vector{Pair{Int,Vector{Int}}} = Pair{Int,Vector{Int}}[]
    geometry_status::Symbol = :none
    issues::Int = 0
    reasons::Vector{String} = String[]
end
_ProgressPanel(output) = _ProgressPanel(; output)

_label(s) = replace(string(s), '_' => ' ')
_method_label(m) = m === :u_regeneration ? "u-regeneration" : _label(m)

# The first line of every panel: `method  /  stage`.
_progress_title(p) = p.method * (isempty(p.homotopy) ? "" : " · " * p.homotopy) *
    "  /  " * _progress_stage(p)

function _progress_stage(p)
    isempty(p.stopped) || return "stopped"
    _proof_mode(p.mode) && p.warning && return "incomplete"
    p.finished && return "done"
    _proof_mode(p.mode) && return isempty(p.stage) ? "preparing" : p.stage
    p.mode === :pseudo_witness && return p.stage
    p.mode === :monodromy && return "finding solutions"
    p.mode === :membership && return "checking points"
    p.mode === :geometry && return p.decomposing ? "decomposing witness sets" :
        p.method == "decomposition" ? "preparing" : "computing witness sets"
    if p.mode === :intersect
        return p.phase === :membership ? "membership test" :
            p.phase === :decomposing ? "decomposing witness sets" : "computing witness sets"
    end
    p.phase === :none ? "preparing" :
        p.phase === :parameters ? "solving for parameters" :
        p.phase === :certification ? "certifying" : _label(p.phase)
end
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

# Bound the number of intermediate observations for a path batch.
_progress_stride(total) = max(1, cld(total, 500))

function _meter(done, total, width; show_counts = true)
    counts = show_counts ? "$done/$total" : ""
    width -= max(0, length(counts) - 9)
    width < 6 && return counts
    slots = min(width, 16)
    n = _progress_units(done, total, slots)
    bar = repeat("━", n) * repeat("─", slots - n)
    show_counts ? bar * "  " * counts : bar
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
    add(line, p.warning ? "33" : p.finished ? "32" : "1")
end

_progress_values!(add, vals) = foreach(line -> add(line), _label_value_lines(vals))
_progress_log(vals) = join((a * ": " * b for (a, b) in vals), "   ")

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

# v2 durations: h:mm:ss.
function _v2_time(seconds)
    t = isfinite(seconds) ? max(0, floor(Int, seconds)) : 0
    minutes, sec = divrem(t, 60)
    h, m = divrem(minutes, 60)
    string(h, ":", lpad(m, 2, '0'), ":", lpad(sec, 2, '0'))
end

# `ETA: h:mm:ss` while an estimate exists, otherwise the elapsed time.
function _v2_timing(e, elapsed; finished::Bool = false, phase::Bool = false)
    s = e.eta_seconds
    !finished && e.eta_scope !== :none && !isnothing(s) && isfinite(s) &&
        return "ETA: " * _v2_time(ceil(s))
    (phase ? "Phase time: " : "Time: ") * _v2_time(elapsed)
end

_is_final(p) = p.finished || !isempty(p.stopped) || !isempty(p.summary)

# Return the line for a redirected log. Suppress transient batch updates.
function _update_panel!(p, e, width)
    k = e.kind
    if k === :start
        p.mode = e.mode
        p.method = _method_label(e.method)
        if p.mode === :pseudo_witness
            p.stage = "preparing"
        end
        return _progress_title(p)
    elseif k === :stopped
        p.stopped = "Stopped ($(e.error))"
        p.warning = true
        return p.stopped
    elseif k === :checkpoint
        e.source === :reused ? (p.reused += 1) :
            e.source === :repaired ? (p.repaired += 1) : (p.saved += 1)
        return ""
    elseif p.mode === :pseudo_witness
        return _update_pseudo_witness_panel!(p, e, width)
    elseif _proof_mode(p.mode)
        return _update_proof_panel!(p, e)
    elseif p.mode === :geometry
        return _update_geometry_panel!(p, e)
    elseif p.mode === :intersect || p.mode === :membership
        return _update_intersect_panel!(p, e)
    end
    _update_solver_panel!(p, e, width)
end

function _set_entry!(v::Vector{Pair{Int,T}}, d::Int, x::T) where {T}
    i = findfirst(q -> first(q) == d, v)
    isnothing(i) ? push!(v, d => x) : (v[i] = d => x)
    v
end

_trace_verdict(e) = e.tested ? (e.passed ? "trace test passed" : "trace test unresolved") :
    "no trace test needed"

# Numerical decomposition: v2's blocks "Computing witness sets..." and
# "Decomposing N witness sets".
function _update_geometry_panel!(p, e)
    k = e.kind
    if k === :layer
        if e.stage === :equation
            p.layer_label = "Intersect with hypersurface"
            p.layer_value = "$(e.step) / $(e.total) (equation $(e.index), degree $(e.degree))"
        else
            p.layer_label = "Slice of dimension"
            p.layer_value = "$(e.dimension) ($(e.step) / $(e.total))"
        end
        p.task_label = p.task_value = ""
        return "$(p.layer_label): $(p.layer_value)"
    elseif k === :paths
        p.task_label, p.task_value = "Track paths", "0 / $(e.total)"
        return ""
    elseif k === :batch
        label = e.stage === :singular ? "Resolve singular endpoints" :
            e.stage === :certified_paths ? "Certify paths" : "Track paths"
        e.legs > 1 && (label *= " (segment $(e.leg)/$(e.legs))")
        p.task_label, p.task_value = label, "$(e.done) / $(e.total)"
        return e.done == e.total && e.legs > 1 ? "$label: $(p.task_value)" : ""
    elseif k === :singular
        p.task_label, p.task_value = "Resolve singular endpoints", "0 / $(e.count)"
        return "Dimension $(e.dimension): resolve " * _quantity(e.count, "singular cluster")
    elseif k === :resolution
        p.task_label = "Resolve singular endpoints"
        p.task_value = "$(e.recovered) regularized, $(e.higher) on larger components, " *
            "$(e.unresolved) unresolved"
        return "Dimension $(e.dimension): $(p.task_value)"
    elseif k === :containment
        p.task_label, p.task_value = "Membership test", "$(e.kept) retained, $(e.cut) to intersect"
        return "Dimension $(e.dimension): $(p.task_value)"
    elseif k === :retry
        p.retries += 1
        p.task_label = "Retry"
        p.task_value = _label(e.action) *
            (haskey(e, :limit) ? " (loop limit $(e.limit) without progress)" : "")
        return "Retry: $(p.task_value)"
    elseif k === :witnesses
        _set_entry!(p.witness_points, e.dimension, e.count)
        partial = e.coverage === :partial
        p.warning |= partial
        p.task_label = p.task_value = ""
        return "Dimension $(e.dimension): " * _quantity(e.count, "witness point") *
            (partial ? " (partial)" : "")
    elseif k === :partition
        if !p.decomposing
            p.decomposing = true
            p.witness_time = e.elapsed
            p.layer_label = p.layer_value = p.task_label = p.task_value = ""
        end
        p.nsets, p.set_index, p.current_dim = e.total, e.step, e.dimension
        p.points_left = e.count
        p.decomposition_status = "partitioning points"
        return "Decomposing witness set: $(e.step)/$(e.total) (dimension $(e.dimension), " *
            _quantity(e.count, "point") * ")"
    elseif k === :loop
        p.points_left = e.total - e.verified
        p.decomposition_status = (e.resumed ? "resuming monodromy" : "running monodromy") *
            " ($(e.loop) loops generated, " * _quantity(e.groups, "group") * ")"
        return e.resumed || e.loop == 1 || e.loop % 10 == 0 ?
            "Status: $(p.decomposition_status)" : ""
    elseif k === :components
        degs = sort!(collect(Int, e.degrees); rev = true)
        _set_entry!(p.degrees, e.dimension, degs)
        p.points_left = 0
        p.decomposition_status = e.tested ? _trace_verdict(e) : "partitioning points"
        p.warning |= !e.passed
        return "Degrees of components of dim. $(e.dimension): $(join(degs, ',')) ($(_trace_verdict(e)))"
    elseif k === :finish
        p.finished = true
        p.geometry_status = e.status
        p.issues = e.issues
        p.reasons = String[_label(r) for r in e.reasons]
        p.current_dim = -1
        p.decomposition_status = "done"
        isnan(p.witness_time) && (p.witness_time = e.elapsed)
        p.warning |= e.status in (:partial, :blocked)
        if e.status === :partial && p.method == _method_label(:move_slice)
            return "Status: partial slice   " * _quantity(e.witnesses, "witness point")
        end
        line = "Status: done   " * _quantity(e.witnesses, "witness point")
        p.decomposing && (line *= "   " * _quantity(e.components, "component"))
        if e.status in (:partial, :blocked)
            line *= "   $(e.status): $(e.issues) unresolved ($(join(p.reasons, ", ")))"
        end
        return line
    end
    ""
end

# v2's "Intersecting..." block, and the membership test of several points.
function _update_intersect_panel!(p, e)
    k = e.kind
    if k === :batch && e.stage === :membership
        p.phase, p.done, p.total = :membership, e.done, e.total
        p.layer_label = p.task_label = ""
        return e.done == e.total ? "Membership test: $(e.done) / $(e.total)" : ""
    elseif k === :finish
        p.finished = true
        return "Status: done"
    elseif p.mode === :intersect && k in (:layer, :paths, :batch, :singular, :resolution,
            :containment, :retry, :witnesses)
        p.phase = :solving
        return _update_geometry_panel!(p, e)
    elseif p.mode === :intersect && k in (:partition, :loop, :components)
        p.phase = :decomposing
        p.layer_label = p.task_label = ""
        if k === :loop
            p.task_label = "Fill up points"
            p.task_value = "$(e.loop) loops generated, " * _quantity(e.groups, "group")
        end
        return ""
    end
    ""
end

function _intersect_lines!(add, p, e)
    title = p.mode === :intersect ? "Intersecting..." : "Membership test"
    add((p.finished ? "✓ " : string(_spinner(e.elapsed), " ")) * title * "    " *
        "Time: " * _v2_time(e.elapsed), p.finished ? "32" : "1")
    vals = Pair{String,String}["Status" => p.finished ? "done" : ""]
    if !p.finished
        isempty(p.layer_label) || push!(vals, p.layer_label => p.layer_value)
        isempty(p.task_label) || push!(vals, p.task_label => p.task_value)
        p.phase === :membership && push!(vals,
            (p.mode === :intersect ? "Membership test" : "Points checked") => "$(p.done) / $(p.total)")
    elseif p.mode === :membership
        push!(vals, "Points checked" => "$(p.total) / $(p.total)")
    end
    _extra_values!(vals, p)
    _progress_values!(add, vals)
end

# Counters added in v3: retries and checkpoints.
function _extra_values!(vals, p)
    p.retries > 0 && push!(vals, "Retries" => string(p.retries))
    if p.saved + p.reused + p.repaired > 0
        push!(vals, "Checkpoints (saved / reused)" => "$(p.saved) / $(p.reused)" *
            (p.repaired > 0 ? " ($(p.repaired) repaired)" : ""))
    end
    vals
end

const _SPINNER = ('◐', '◓', '◑', '◒')
_spinner(elapsed) = _SPINNER[mod(floor(Int, 4 * max(elapsed, 0.0)), 4) + 1]

function _geometry_lines!(add, p, e)
    witnesses_done = p.decomposing || p.finished
    spin = string(_spinner(e.elapsed), " ")
    head = (witnesses_done ? "✓ " : spin) * "Computing witness sets...    " *
        _v2_timing(e, witnesses_done ? p.witness_time : e.elapsed;
            finished = witnesses_done, phase = p.decomposing)
    add(head, witnesses_done ? "32" : "1")
    vals = Pair{String,String}[]
    partial_slice = p.geometry_status === :partial && p.method == _method_label(:move_slice)
    if partial_slice
        push!(vals, "Status" => "partial slice")
    elseif witnesses_done
        push!(vals, "Status" => "done")
    else
        push!(vals, "Status" => "")
        isempty(p.layer_label) || push!(vals, p.layer_label => p.layer_value)
        isempty(p.task_label) || push!(vals, p.task_label => p.task_value)
    end
    push!(vals, "Current number of witness points" => " ")
    for (d, n) in sort(p.witness_points; by = first, rev = true)
        n > 0 && push!(vals, "Dimension $d" => string(n))
    end
    p.decomposing || _extra_values!(vals, p)
    _progress_values!(add, vals)
    if p.decomposing
        t = e.elapsed - p.witness_time
        head = (p.finished ? "✓ " : spin) * "Decomposing $(p.nsets) witness " *
            _plural("set", p.nsets) * "    Phase time: " * _v2_time(t)
        add(head, p.finished ? "32" : "1")
        left = p.points_left > 0 && !p.finished ? " ($(p.points_left) points left to classify)" : ""
        vals = Pair{String,String}["Decomposing witness set" => "$(p.set_index)/$(p.nsets)$left",
            "Status" => p.decomposition_status]
        dims = sort!(unique([first.(p.degrees); p.current_dim >= 0 ? [p.current_dim] : Int[]]); rev = true)
        for d in dims
            i = findfirst(q -> first(q) == d, p.degrees)
            s = isnothing(i) ? "" : join(last(p.degrees[i]), ',')
            if d == p.current_dim && !p.finished
                s = isempty(s) ? "..." : s * ",..."
            end
            push!(vals, "Degrees of components of dim. $d" => s)
        end
        _extra_values!(vals, p)
        _progress_values!(add, vals)
    end
    if p.finished && !partial_slice && p.geometry_status in (:partial, :blocked)
        add("Status: $(p.geometry_status) ($(p.issues) unresolved), see diagnose(D)", "1;33")
        isempty(p.reasons) || add("Check " * join(p.reasons, ", "), "33")
    end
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
    add(p.summary, p.warning ? "1;33" : "1;32")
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
        push!(lines, out.color && !isempty(color) ? "\e[" * color * "m" * text * "\e[0m" : text)
    end
    # The method line of v3, then the blocks of v2.
    title = _progress_title(p)
    add(textwidth(title) > width ? _progress_stage(p) : title, "1;36")
    if p.mode === :geometry
        _geometry_lines!(add, p, e)
    elseif p.mode === :intersect || p.mode === :membership
        _intersect_lines!(add, p, e)
    elseif p.mode === :solve || p.mode === :monodromy
        _solver_lines!(add, p, e, width)
    elseif _proof_mode(p.mode)
        _proof_lines!(add, p, e, width)
    else
        _generic_lines!(add, p, e)
    end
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
