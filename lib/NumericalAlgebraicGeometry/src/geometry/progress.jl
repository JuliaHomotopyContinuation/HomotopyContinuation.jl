# Numerical decomposition, intersection, and membership progress modes.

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
        return "Dimension $(e.dimension): resolve " * Progress.quantity(e.count, "singular cluster")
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
        p.task_value = Progress.label(e.action) *
            (haskey(e, :limit) ? " (loop limit $(e.limit) without progress)" : "")
        return "Retry: $(p.task_value)"
    elseif k === :witnesses
        Progress.set_entry!(p.witness_points, e.dimension, e.count)
        partial = e.coverage === :partial
        p.warning |= partial
        p.task_label = p.task_value = ""
        return "Dimension $(e.dimension): " * Progress.quantity(e.count, "witness point") *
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
            Progress.quantity(e.count, "point") * ")"
    elseif k === :loop
        p.points_left = e.total - e.verified
        p.decomposition_status = (e.resumed ? "resuming monodromy" : "running monodromy") *
            " ($(e.loop) loops generated, " * Progress.quantity(e.groups, "group") * ")"
        return e.resumed || e.loop == 1 || e.loop % 10 == 0 ?
            "Status: $(p.decomposition_status)" : ""
    elseif k === :components
        degs = sort!(collect(Int, e.degrees); rev = true)
        Progress.set_entry!(p.degrees, e.dimension, degs)
        p.points_left = 0
        p.decomposition_status = e.tested ? _trace_verdict(e) : "partitioning points"
        p.warning |= !e.passed
        return "Degrees of components of dim. $(e.dimension): $(join(degs, ',')) ($(_trace_verdict(e)))"
    elseif k === :finish
        p.finished = true
        p.geometry_status = e.status
        p.issues = e.issues
        p.reasons = String[Progress.label(r) for r in e.reasons]
        p.current_dim = -1
        p.decomposition_status = "done"
        isnan(p.witness_time) && (p.witness_time = e.elapsed)
        p.warning |= e.status in (:partial, :blocked)
        if e.status === :partial && p.method == Progress.method_label(:move_slice)
            return "Status: partial slice   " * Progress.quantity(e.witnesses, "witness point")
        end
        line = "Status: done   " * Progress.quantity(e.witnesses, "witness point")
        p.decomposing && (line *= "   " * Progress.quantity(e.components, "component"))
        if e.status in (:partial, :blocked)
            line *= "   $(e.status): $(e.issues) unresolved ($(join(p.reasons, ", ")))"
        end
        return line
    end
    return ""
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
    elseif p.mode === :intersect && k in (
            :layer, :paths, :batch, :singular, :resolution,
            :containment, :retry, :witnesses,
        )
        p.phase = :solving
        return _update_geometry_panel!(p, e)
    elseif p.mode === :intersect && k in (:partition, :loop, :components)
        p.phase = :decomposing
        p.layer_label = p.task_label = ""
        if k === :loop
            p.task_label = "Fill up points"
            p.task_value = "$(e.loop) loops generated, " * Progress.quantity(e.groups, "group")
        end
        return ""
    end
    return ""
end

function _intersect_lines!(add, p, e)
    title = p.mode === :intersect ? "Intersecting..." : "Membership test"
    add(
        (p.finished ? "✓ " : string(Progress.spinner(e.elapsed), " ")) * title * "    " *
            "Time: " * Progress.v2_time(e.elapsed), p.finished ? "32" : "1"
    )
    vals = Pair{String, String}["Status" => p.finished ? "done" : ""]
    if !p.finished
        isempty(p.layer_label) || push!(vals, p.layer_label => p.layer_value)
        isempty(p.task_label) || push!(vals, p.task_label => p.task_value)
        p.phase === :membership && push!(
            vals,
            (p.mode === :intersect ? "Membership test" : "Points checked") => "$(p.done) / $(p.total)"
        )
    elseif p.mode === :membership
        push!(vals, "Points checked" => "$(p.total) / $(p.total)")
    end
    Progress.extra_values!(vals, p)
    return Progress.values!(add, vals)
end

function _geometry_lines!(add, p, e)
    witnesses_done = p.decomposing || p.finished
    spin = string(Progress.spinner(e.elapsed), " ")
    head = (witnesses_done ? "✓ " : spin) * "Computing witness sets...    " *
        Progress.v2_timing(
        e, witnesses_done ? p.witness_time : e.elapsed;
        finished = witnesses_done, phase = p.decomposing
    )
    add(head, witnesses_done ? "32" : "1")
    vals = Pair{String, String}[]
    partial_slice = p.geometry_status === :partial && p.method == Progress.method_label(:move_slice)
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
    p.decomposing || Progress.extra_values!(vals, p)
    Progress.values!(add, vals)
    if p.decomposing
        t = e.elapsed - p.witness_time
        head = (p.finished ? "✓ " : spin) * "Decomposing $(p.nsets) witness " *
            Printing.plural("set", p.nsets) * "    Phase time: " * Progress.v2_time(t)
        add(head, p.finished ? "32" : "1")
        left = p.points_left > 0 && !p.finished ? " ($(p.points_left) points left to classify)" : ""
        vals = Pair{String, String}[
            "Decomposing witness set" => "$(p.set_index)/$(p.nsets)$left",
            "Status" => p.decomposition_status,
        ]
        dims = sort!(unique([first.(p.degrees); p.current_dim >= 0 ? [p.current_dim] : Int[]]); rev = true)
        for d in dims
            i = findfirst(q -> first(q) == d, p.degrees)
            s = isnothing(i) ? "" : join(last(p.degrees[i]), ',')
            if d == p.current_dim && !p.finished
                s = isempty(s) ? "..." : s * ",..."
            end
            push!(vals, "Degrees of components of dim. $d" => s)
        end
        Progress.extra_values!(vals, p)
        Progress.values!(add, vals)
    end
    return if p.finished && !partial_slice && p.geometry_status in (:partial, :blocked)
        add("Status: $(p.geometry_status) ($(p.issues) unresolved), see diagnose(D)", "1;33")
        isempty(p.reasons) || add("Check " * join(p.reasons, ", "), "33")
    end
end

struct _GeometryProgress <: Progress.Mode end
struct _IntersectProgress <: Progress.Mode end
function _register_geometry_progress_modes!()
    Progress.register_mode!(:geometry, _GeometryProgress())
    Progress.register_mode!(:intersect, _IntersectProgress())
    Progress.register_mode!(:membership, _IntersectProgress())
    return nothing
end

Progress.initial_delay(::_GeometryProgress, ::Bool) = 0.0
function Progress.start_event(::_GeometryProgress, mode::Symbol, method::Symbol, F, seed)
    m, n = size(Slices.extract_modelkit_system(F))
    return Progress.emit(:start; mode, method, equations = m, variables = n, seed)
end
function Progress.finish(::_GeometryProgress, method::Symbol, D)
    if method === :move_slice
        Progress.emit(:witnesses; dimension = dim(D), count = degree(D), D.coverage, remaining = nothing)
        Progress.emit(
            :finish; status = D.coverage === :partial ? :partial : :done,
            issues = 0, reasons = Symbol[],
            witnesses = degree(D), components = 0
        )
        return D
    end
    report = diagnose(D)
    issues = [e.reason for e in report.events if e.outcome === :unresolved]
    Progress.emit(
        :finish; status = report.status, issues = length(issues), reasons = unique(issues),
        witnesses = sum(degree, D.sets; init = 0), components = length(D.components)
    )
    return D
end
function Progress.stage(::_GeometryProgress, p)
    p.finished && return "done"
    return p.decomposing ? "decomposing witness sets" :
        p.method == "decomposition" ? "preparing" : "computing witness sets"
end
Progress.update_panel!(::_GeometryProgress, p, e, ::Int) = _update_geometry_panel!(p, e)
Progress.render_lines!(::_GeometryProgress, add, p, e, ::Int) = _geometry_lines!(add, p, e)

function Progress.finish(::_IntersectProgress, ::Symbol, D)
    Progress.emit(:finish; status = :done)
    return D
end
function Progress.stage(::_IntersectProgress, p)
    p.finished && return "done"
    p.mode === :membership && return "checking points"
    return p.phase === :membership ? "membership test" :
        p.phase === :decomposing ? "decomposing witness sets" : "computing witness sets"
end
Progress.update_panel!(::_IntersectProgress, p, e, ::Int) = _update_intersect_panel!(p, e)
Progress.render_lines!(::_IntersectProgress, add, p, e, ::Int) = _intersect_lines!(add, p, e)
