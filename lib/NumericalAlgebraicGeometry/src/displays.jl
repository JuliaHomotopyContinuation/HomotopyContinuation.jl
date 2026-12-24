# Displays for numerical algebraic geometry result, diagnostic, and repair types.

Base.show(io::IO, h::PathReplayHandle) = print(
    io, "PathReplayHandle(stage ", h.stage_id,
    " :", h.stage, ", path ", h.path_index, ", :", h.status, ")"
)

function Base.show(io::IO, ::MIME"text/plain", h::PathReplayHandle)
    return _print_block(io) do io
        println(io, "PathReplayHandle:")
        println(io, " • stage → ", h.stage_id, " (", h.stage, ", dimension ", h.dimension, ")")
        isnothing(h.leg) || println(io, " • segment → ", h.leg)
        println(io, " • path → ", h.path_index)
        println(io, " • status → ", h.status, " (", h.reason, ")")
        println(io, " • stopped at t → ", _num(h.t_stop))
        isnothing(h.x_stop) || println(io, " • point → ", _point_string(h.x_stop))
        h.endgame_confirmation === :none || println(io, " • endgame confirmation → ", h.endgame_confirmation)
        println(io, " • residual → ", _num(h.residual_inf))
        print(io, " • condition number → ", _num(h.cond_2))
    end
end

Base.show(io::IO, c::EvidenceCard) = print(
    io, "EvidenceCard(component ", c.component_index,
    ", dimension ", c.dimension, ", degree ", c.degree, ", ", c.evidence_level, ")"
)

function Base.show(io::IO, ::MIME"text/plain", c::EvidenceCard)
    return _print_block(io) do io
        println(io, "EvidenceCard for component ", c.component_index, ":")
        println(io, " • dimension → ", c.dimension)
        println(io, " • degree → ", c.degree)
        isnothing(c.multiplicity) || println(io, " • multiplicity → ", c.multiplicity)
        println(io, " • evidence level → ", c.evidence_level)
        println(io, " • equations → ", c.equations, " (worst residual ", _num(c.worst_dd_residual), ")")
        println(io, " • distinctness → ", c.distinctness)
        println(io, " • merges → ", c.merges, " (", _count_string(c.merge_loop_count, "loop"), ")")
        println(io, " • trace test → ", c.trace_status, " (error ", _num(c.trace_error), ")")
        print(io, " • cross-checks → ", isempty(c.cross_checks) ? "none" : join(c.cross_checks, ", "))
    end
end

Base.show(io::IO, a::RepairAction) = print(io, "RepairAction(:", a.verb, ")")
Base.show(io::IO, ::MIME"text/plain", a::RepairAction) =
    print(io, "RepairAction :", a.verb, ": ", a.description)

Base.show(io::IO, f::AuditFinding) = print(io, "AuditFinding(:", f.kind, ", :", f.severity, ")")

function Base.show(io::IO, ::MIME"text/plain", f::AuditFinding)
    return _print_block(io) do io
        line = "AuditFinding " * string(f.kind) * " (" * string(f.severity) * ")"
        f.severity in (:weak_evidence, :info) ? println(io, line) : _println_warning(io, line)
        println(io, " • stage → ", f.stage, isnothing(f.stage_id) ? "" : " [$(f.stage_id)]")
        _print_fieldname(io, "dimension", f.dimension)
        _print_fieldname(io, "witness set", f.witness_set_index)
        isempty(f.path_indices) || println(io, " • paths → ", _short_list(f.path_indices))
        isempty(f.handles) || println(io, " • path handles → ", length(f.handles))
        if !isempty(f.actions)
            println(io, " • repair actions:")
            for a in f.actions
                println(io, "     ", a.verb, ": ", a.description)
            end
        end
        print(io, " • details → ", isempty(f.details) ? "none" : join(keys(f.details), ", "))
    end
end

Base.show(io::IO, s::RepairStep) = print(
    io, "RepairStep(round ", s.round, ", :", s.verb,
    ", ", s.improved ? "improved" : "no-op", ")"
)
Base.show(io::IO, ::MIME"text/plain", s::RepairStep) =
    print(
    io, "RepairStep round ", s.round, " [", s.improved ? "improved" : "no-op", "] ",
    s.finding_kind, " → ", s.verb, ": ", s.summary
)

function Base.show(io::IO, ::MIME"text/plain", W::WitnessSet)
    return _print_block(io) do io
        _print_header(io, sprint(show, W))
        vars = variables(W.system)
        println(
            io, "• system: ", _count_string(length(W.system), "equation"), " in ",
            _count_string(length(vars), "variable"), " (", _short_list(string.(vars)), ")"
        )
        println(io, "• slice: ", _count_string(dim(W), "linear equation"))
        W.coverage === :partial &&
            _println_warning(io, "• some paths failed: witness points may be missing")
        println(io, "• trace test: ", W.trace_status)
        C = W.certification
        isnothing(C) || println(
            io, "• certified: ", ncertified(C), " of ", length(W.points),
            " points, ", ndistinct_certified(C), " distinct"
        )
        isnothing(W.square) || println(io, "• overdetermined: certified on a square subsystem")
        println(io, "• witness points:")
        _print_points(io, W.points)
    end
end

function Base.show(io::IO, ::MIME"text/plain", PW::PseudoWitnessSet)
    return _print_block(io) do io
        _print_header(io, "Pseudo-witness set of dimension $(PW.image_dim) and degree $(degree(PW))")
        println(io, "• map: ", sprint(show, PW.map))
        println(io, "• source dimension: ", PW.source_dim)
        println(
            io, "• fiber dimension: ", PW.fiber_dim, isnothing(PW.fiber_degree) ? "" :
                ", fiber degree $(PW.fiber_degree)"
        )
        println(io, "• lifts: ", PW.lift_mode, " (", sum(length, PW.lifts; init = 0), " points)")
        PW.coverage === :partial &&
            _println_warning(io, "• some paths failed: witness points may be missing")
        println(
            io, "• trace test: ", PW.trace_status,
            isfinite(PW.trace_error) ? " (error $(_num(PW.trace_error)))" : ""
        )
        C = PW.certification
        isnothing(C) || println(io, "• certified lifts: ", ncertified(C), " of ", length(certificates(C)))
        println(io, "• image points:")
        _print_points(io, PW.images)
    end
end

function Base.show(io::IO, ::MIME"text/plain", PD::ProjectedDecomposition)
    return _print_block(io) do io
        n = length(PD.components)
        _print_header(io, "Projected decomposition with $n $(_plural("component", n))")
        println(io, "• map: ", sprint(show, PD.map))
        if n > 0
            println(io, "\n degree table of images:")
            _degree_table(
                io, [(PW.image_dim, degree(PW)) for PW in PD.components];
                title = "degrees of images"
            )
            println(io)
        end
        isempty(PD.pruned) || println(
            io, "• pruned components: ", length(PD.pruned),
            " (", _short_list(unique(string(get(p, :reason, "")) for p in PD.pruned)), ")"
        )
        print(io, "• source: ", sprint(show, PD.source))
    end
end

function Base.show(io::IO, ::MIME"text/plain", P::NewtonPolytopeResult)
    return _print_block(io) do io
        _print_header(io, "Newton polytope of dimension $(P.affine_dim) in ℝ^$(P.ambient_dim)")
        println(io, "• degree: ", P.degree)
        println(io, "• vertices: ", length(P.vertices))
        for v in Iterators.take(P.vertices, 8)
            println(io, "   ", v)
        end
        length(P.vertices) > 8 && println(io, "   ⋮ (", length(P.vertices) - 8, " more)")
        println(io, "• facets: ", length(P.b_ineq))
        println(io, "• oracle queries: ", P.queries)
        line = "• all facets confirmed: " * string(P.all_facets_confirmed)
        P.all_facets_confirmed ? print(io, line) : _print_warning(io, line)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::TropicalMembershipResult)
    return _print_block(io) do io
        println(io, "TropicalMembershipResult:")
        println(io, " • status → ", r.status)
        println(io, " • in tropical variety → ", ismissing(r.in_trop) ? "undecided" : r.in_trop)
        println(io, " • direction → ", _point_string(r.direction; maxlen = 10))
        print(io, " • coordinate projections tested → ", length(r.projection_results))
    end
end

function Base.show(io::IO, ::MIME"text/plain", MC::MultiprojectiveWitnessCollection)
    return _print_block(io) do io
        k = length(MC.groups)
        _print_header(io, "Multiprojective witness collection of dimension $(MC.dim)")
        println(io, "• factors: ", join(("ℙ^$(length(g) - 1)" for g in MC.groups), " × "))
        degs = sort!(collect(MC.multidegrees); by = first)
        rows = [[string(e), d] for (e, d) in degs]
        _box_table(io, ["multidegree entry", "degree"], rows)
    end
end
