# Displays for result and option types that had none: a one-line `show` and,
# where the type carries more information, a v2-style `text/plain` block.

## Solve results

function Base.show(io::IO, c::SingularCluster)
    print(io, "SingularCluster(", _count_string(length(c.members), "path"), " at ",
        _point_string(c.point), ", multiplicity ", c.multiplicity, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::SingularCluster)
    _print_block(io) do io
        println(io, "SingularCluster:")
        println(io, " • point → ", _point_string(c.point; maxlen = 10))
        println(io, " • multiplicity → ", c.multiplicity)
        println(io, " • paths → ", _short_list(c.members))
        println(io, " • winding numbers → ", _short_list(c.windings))
        c.consistent || _println_warning(io, " • the paths disagree on the winding number")
        _print_fieldname(io, "dimension", c.dim)
        print(io, " • isolated → ", isnothing(c.isolated) ? "undecided" : c.isolated)
    end
end

Base.show(io::IO, e::EndgameResult) = print(io, "EndgameResult(:", e.kind,
    e.winding > 1 ? ", winding $(e.winding)" : "", ")")

function Base.show(io::IO, ::MIME"text/plain", e::EndgameResult)
    _print_block(io) do io
        println(io, "EndgameResult:")
        println(io, " • kind → ", e.kind)
        println(io, " • solution → ", _point_string(e.x; maxlen = 10))
        println(io, " • winding_number → ", e.winding)
        println(io, " • accuracy → ", _num(e.accuracy))
        isnan(e.cond) || println(io, " • condition_jacobian → ", _num(e.cond))
        println(io, " • radius → ", _num(e.radius))
        println(io, " • steps → ", e.steps)
        e.confirmation === :none || println(io, " • confirmation → ", e.confirmation)
        print(io, " • extended_precision → ", !isnothing(e.x_ext))
    end
end

Base.show(io::IO, D::DuplicateResult) = print(io, "DuplicateResult(",
    _count_string(nclusters(D), "cluster"), " of ", _count_string(length(D.cluster), "point"), ")")

function Base.show(io::IO, ::MIME"text/plain", D::DuplicateResult)
    _print_block(io) do io
        println(io, "DuplicateResult:")
        println(io, " • points → ", length(D.cluster))
        println(io, " • clusters → ", nclusters(D))
        groups = Dict{Int,Vector{Int}}()
        for (i, c) in enumerate(D.cluster)
            push!(get!(groups, c, Int[]), i)
        end
        dups = sort!([g for g in values(groups) if length(g) > 1]; by = first)
        isempty(dups) || println(io, " • duplicate groups → ", _short_list(dups; max = 6))
        isempty(D.unsure) || _println_warning(io, " • undecided pairs → " * _short_list(D.unsure; max = 6))
        print(io, " • unconverged points → ", isempty(D.unconverged) ? "none" : _short_list(D.unconverged))
    end
end

## Certified tracking

Base.show(io::IO, s::StrandSeparation) = print(io, "StrandSeparation(strands ", s.strand_a,
    " and ", s.strand_b, " on piece ", s.piece, ", ", s.certified ? "certified" : "not certified", ")")

function Base.show(io::IO, ::MIME"text/plain", s::StrandSeparation)
    _print_block(io) do io
        println(io, "StrandSeparation:")
        _print_fieldname(io, "certified", s.certified)
        _print_fieldname(io, "strands", "$(s.strand_a) and $(s.strand_b)")
        _print_fieldname(io, "piece", s.piece)
        _print_fieldname(io, "interval", "[$(s.t_start), $(s.t_end)]")
        if s.certified
            axis = s.axis === :real ? "real" : "imaginary"
            order = s.order === :lt ? "<" : ">"
            _print_fieldname(io, "$axis parts", "strand $(s.strand_a) $order strand $(s.strand_b)")
        end
    end
end

function Base.show(io::IO, s::CertifiedTubeSegment)
    print(io, "CertifiedTubeSegment(t ∈ [", _num(Float64(s.t0)), ", ", _num(Float64(s.t1)),
        "], radius ", _num(maximum(s.tube_radius; init = 0.0)), ")")
end

## Audit and repair

Base.show(io::IO, h::PathReplayHandle) = print(io, "PathReplayHandle(stage ", h.stage_id,
    " :", h.stage, ", path ", h.path_index, ", :", h.status, ")")

function Base.show(io::IO, ::MIME"text/plain", h::PathReplayHandle)
    _print_block(io) do io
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

Base.show(io::IO, c::EvidenceCard) = print(io, "EvidenceCard(component ", c.component_index,
    ", dimension ", c.dimension, ", degree ", c.degree, ", ", c.evidence_level, ")")

function Base.show(io::IO, ::MIME"text/plain", c::EvidenceCard)
    _print_block(io) do io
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
    _print_block(io) do io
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

Base.show(io::IO, s::RepairStep) = print(io, "RepairStep(round ", s.round, ", :", s.verb,
    ", ", s.improved ? "improved" : "no-op", ")")
Base.show(io::IO, ::MIME"text/plain", s::RepairStep) =
    print(io, "RepairStep round ", s.round, " [", s.improved ? "improved" : "no-op", "] ",
        s.finding_kind, " → ", s.verb, ": ", s.summary)

## Options, caches and checkpoint stores

Base.show(io::IO, o::MonodromyOptions) = print(io, "MonodromyOptions(graph = :", o.graph,
    ", stopping = :", o.stopping, ")")
Base.show(io::IO, ::MIME"text/plain", o::MonodromyOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "MonodromyOptions"), io)
Base.show(io::IO, ::MIME"text/plain", o::DeflationOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "DeflationOptions"), io)
Base.show(io::IO, ::MIME"text/plain", o::DetourOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "DetourOptions"), io)

Base.show(io::IO, c::CertifyCache) = print(io, "CertificationCache(",
    size(c.F, 1), "×", size(c.F, 2), " system)")
Base.show(io::IO, c::MemoryCheckpoints) = print(io, "MemoryCheckpoints(",
    _count_string(length(c.records), "record"), ")")
Base.show(io::IO, c::DirectoryCheckpoints) = print(io, "DirectoryCheckpoints(", repr(c.path), ")")
Base.show(io::IO, t::TerminalProgress) = print(io, "TerminalProgress(",
    t.live ? "live" : "log", t.color ? ", color" : "", ")")
function Base.show(io::IO, T::Tracker)
    H = T.homotopy isa SolverHomotopy ? unwrap_homotopy(T.homotopy) : T.homotopy
    print(io, "Tracker(", size(T.homotopy, 1), "×", size(T.homotopy, 2), " ", nameof(typeof(H)), ")")
end
Base.show(io::IO, p::PathStepper) = print(io, "PathStepper(",
    is_finished(p) ? ":" * string(p.state.status) : "tracking", ")")

## Full displays for types with a one-line summary

function Base.show(io::IO, ::MIME"text/plain", W::WitnessSet)
    _print_block(io) do io
        _print_header(io, sprint(show, W))
        n = ambient_dim(W)
        println(io, "• ambient dimension: ", n - W.projective)
        println(io, "• system: ", _count_string(length(system(W)), "equation"), " in ",
            _count_string(n, W.projective ? "homogeneous coordinate" : "variable"))
        W.projective && println(io, "• chart: random affine chart")
        println(io, "• slice: ", _count_string(dim(W), "linear equation"))
        W.coverage === :partial &&
            _println_warning(io, "• partial coverage: the point count can be below the generic degree")
        println(io, "• trace test: ", W.trace_status)
        C = W.certification
        isnothing(C) || println(io, "• certified: ", ncertified(C), " of ", length(W.points),
            " points, ", ndistinct_certified(C), " distinct")
        isnothing(W.square) || println(io, "• overdetermined: certified on a square subsystem")
        println(io, "• witness points:")
        _print_points(io, W.points)
    end
end

function Base.show(io::IO, ::MIME"text/plain", PW::PseudoWitnessSet)
    _print_block(io) do io
        _print_header(io, "Pseudo-witness set of dimension $(PW.image_dim) and degree $(degree(PW))")
        println(io, "• map: ", sprint(show, PW.map))
        println(io, "• source dimension: ", PW.source_dim)
        println(io, "• fiber dimension: ", PW.fiber_dim, isnothing(PW.fiber_degree) ? "" :
            ", fiber degree $(PW.fiber_degree)")
        println(io, "• lifts: ", PW.lift_mode, " (", sum(length, PW.lifts; init = 0), " points)")
        PW.coverage === :partial &&
            _println_warning(io, "• some paths failed: witness points may be missing")
        println(io, "• trace test: ", PW.trace_status,
            isfinite(PW.trace_error) ? " (error $(_num(PW.trace_error)))" : "")
        C = PW.certification
        isnothing(C) || println(io, "• certified lifts: ", ncertified(C), " of ", length(certificates(C)))
        println(io, "• image points:")
        _print_points(io, PW.images)
    end
end

function Base.show(io::IO, ::MIME"text/plain", PD::ProjectedDecomposition)
    _print_block(io) do io
        n = length(PD.components)
        _print_header(io, "Projected decomposition with $n $(_plural("component", n))")
        println(io, "• map: ", sprint(show, PD.map))
        if n > 0
            println(io, "\n degree table of images:")
            _degree_table(io, [(PW.image_dim, degree(PW)) for PW in PD.components];
                title = "degrees of images")
            println(io)
        end
        isempty(PD.pruned) || println(io, "• pruned components: ", length(PD.pruned),
            " (", _short_list(unique(string(get(p, :reason, "")) for p in PD.pruned)), ")")
        print(io, "• source: ", sprint(show, PD.source))
    end
end

function _show_enclosure(io, label, b::CertifiedBox)
    println(io, " • ", label, " → ", _box_precision(b), ", chart ", b.chart)
    radius = maximum(b.radius; init = 0.0)
    bound = maximum(b.uniqueness_radius; init = 0.0)
    println(io, "   largest radius (Float64) → ", _preview_number(radius, 6))
    if iszero(bound) && !isempty(b.uniqueness_radius) && !isnothing(b.uniqueness_arb)
        println(io, "   The Float64 uniqueness bound rounded down to zero.")
        println(io, "   See uniqueness_arb for the Arb enclosure.")
    else
        println(io, "   largest uniqueness bound (Float64) → ", _preview_number(bound, 6))
    end
end

function Base.show(io::IO, ::MIME"text/plain", b::CertifiedBox)
    _print_block(io) do io
        println(io, "CertifiedBox:")
        _print_fieldname(io, "dimension", length(b.center))
        _show_enclosure(io, "enclosure", b)
        println(io, _point_preview(io, b.center; prefix = " • center (Float64) → "))
    end
end

_tracking_arithmetic(tier) = tier === :cdisk ? "Float64" :
    tier === :mixed_dd ? "Mixed double-double" :
    tier === :dddisk ? "Double-double" : tier === :arb ? "Arb" : string(tier)

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedPathResult)
    _print_block(io) do io
        println(io, "CertifiedPathResult:")
        line = " • return_code → " * string(r.return_code)
        r.certified ? println(io, line) : _println_warning(io, line)
        println(io, " • certified → ", r.certified)
        _print_steps(io, r.steps, r.rejections)
        r.return_code === :start_uncertified && return
        if r.steps + r.rejections > 0
            println(io, " • peak tracking arithmetic → ", _tracking_arithmetic(r.max_tier),
                " (", r.max_precision_bits, " bits)")
        end
        r.chart_switches > 0 && println(io, " • chart switches → ", r.chart_switches)
        _print_fieldname(io, "dimension", length(r.start_box.center))
        _show_enclosure(io, "start enclosure", r.start_box)
        (r.certified || r.steps > 0) &&
            _show_enclosure(io, r.certified ? "endpoint enclosure" : "last enclosure", r.end_box)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedMonodromyLoop)
    _print_block(io) do io
        println(io, "CertifiedMonodromyLoop:")
        _print_fieldname(io, "return_code", r.return_code)
        _print_fieldname(io, "degree", length(r.base_boxes))
        counts = _loop_counts(r)
        _print_fieldname(io, "certified paths", counts.certified)
        _print_fieldname(io, "endpoints matched", counts.matched)
        if r.inferred_last_root > 0
            i = r.inferred_last_root
            _print_fieldname(io, "inferred destination", "path $i → $(r.permutation[i])")
        end
        r.certified && println(io, _point_preview(io, r.permutation; prefix = " • permutation → ", maxlen = 8))
        _print_steps(io, r.total_steps, r.total_rejections)
    end
end

# The indices refer to the displayed collection. Individual records do not
# carry a batch number, and can be reused in other collections.
function Base.show(io::IO, ::MIME"text/plain", records::Union{Vector{CertifiedPathResult},Vector{CertifiedMonodromyLoop}})
    loops = eltype(records) === CertifiedMonodromyLoop
    isempty(records) && return print(io, eltype(records), "[]")
    labels = loops ? ["Loop", "Degree", "Status", "Paths certified", "Endpoints matched"] :
                     ["Path", "Status", "Accepted steps", "Rejected steps"]
    count = length(records)
    n = get(io, :limit, true) ? min(count, max(1, displaysize(io)[1] - 6)) : count
    rows = map(1:n) do i
        r = records[i]
        status = uppercasefirst(replace(string(r.return_code), '_' => ' '))
        if loops
            r.inferred_last_root > 0 && (status *= "*")
            counts = _loop_counts(r)
            Any[i, length(r.base_boxes), status, counts.certified, counts.matched]
        else
            Any[i, status, r.steps, r.rejections]
        end
    end
    _box_table(io, labels, rows; align = :right)
    loops && any(i -> records[i].inferred_last_root > 0, 1:n) &&
        print(io, "\n* One destination was inferred.")
    n < count && print(io, "\n⋮ (", count - n, " more)")
end

function Base.show(io::IO, ::MIME"text/plain", G::CertifiedMonodromyGroup)
    _print_block(io) do io
        _print_header(io, "Monodromy group of degree $(G.degree)" * (G.certified ? " (certified)" : ""))
        println(io, "• order: ", G.order)
        println(io, "• generators: ", length(G.generators), " from ", _count_string(length(G.loops), "loop"))
        println(io, "• transitive: ", G.transitive, G.transitive ? "" :
            " (" * _count_string(length(G.orbits), "orbit") * " of sizes " *
            _short_list(sort(length.(G.orbits); rev = true)) * ")")
        if G.transitive
            println(io, "• primitive: ", G.primitive)
            G.primitive || isempty(G.minimal_blocks) ||
                println(io, "• minimal block systems: ", length(G.minimal_blocks), " (block sizes ",
                    _short_list(unique(length(first(b)) for b in G.minimal_blocks)), ")")
        end
        G.certified || _print_warning(io, "• not every loop is certified")
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedTraceResult)
    _print_block(io) do io
        println(io, "CertifiedTraceResult:")
        println(io, " • status → ", r.status)
        println(io, " • trace defect ∈ [", _num(r.defect_lower_bound), ", ", _num(r.defect_upper_bound), "]")
        println(io, " • certified paths → ", r.certified_paths, " of ", r.total_paths)
        isnothing(r.bezout_bound) || println(io, " • Bézout bound → ", r.bezout_bound)
    end
end

function Base.show(io::IO, ::MIME"text/plain", P::NewtonPolytopeResult)
    _print_block(io) do io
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
    _print_block(io) do io
        println(io, "TropicalMembershipResult:")
        println(io, " • status → ", r.status)
        println(io, " • in tropical variety → ", ismissing(r.in_trop) ? "undecided" : r.in_trop)
        println(io, " • direction → ", _point_string(r.direction; maxlen = 10))
        print(io, " • coordinate projections tested → ", length(r.projection_results))
    end
end

function Base.show(io::IO, ::MIME"text/plain", MC::MultiprojectiveWitnessCollection)
    _print_block(io) do io
        k = length(MC.groups)
        _print_header(io, "Multiprojective witness collection of dimension $(MC.dim)")
        println(io, "• factors: ", join(("ℙ^$(length(g) - 1)" for g in MC.groups), " × "))
        degs = sort!(collect(MC.multidegrees); by = first)
        rows = [[string(e), d] for (e, d) in degs]
        _box_table(io, ["multidegree entry", "degree"], rows)
    end
end

function Base.show(io::IO, ::MIME"text/plain", S::Solver)
    _print_block(io) do io
        m, n = size(S.base_H)
        println(io, "Solver:")
        println(io, " • system → ", _count_string(m, "equation"), " in ", _count_string(n, "variable"))
        println(io, " • homotopy → ", nameof(typeof(unwrap_homotopy(S.base_H))))
        S.base_H isa ParameterHomotopy && println(io, " • parameters → ", length(S.base_H.p))
        S.start_system === :none || println(io, " • start system → ", S.start_system)
        isnothing(seed(S)) || println(io, " • construction seed → ", sprint(show, seed(S)))
        println(io, " • targets → ", S.targets)
        println(io, " • profile → ", S.profile)
        println(io, " • endgame → ", isnothing(S.endgame) ? "none" : "yes")
        println(io, " • verify → ", S.verify)
        println(io, " • certify → ", S.certify)
        S.torn === nothing || println(io, " • tearing → ", length(S.torn.core_var_indices), " of ",
            n, " variables in the core")
        print(io, " • workers → ", S.workers)
    end
end

# Keep nested displays short. In particular, never print the tracker's work arrays.
Base.show(io::IO, ::EuclideanNorm) = print(io, "EuclideanNorm()")
Base.show(io::IO, ::InfNorm) = print(io, "InfNorm()")
Base.show(io::IO, w::WeightedNorm) = print(io, "WeightedNorm([", _short_list(w.weights), "], ", w.norm, ")")
Base.show(io::IO, ::MIME"text/plain", n::Union{EuclideanNorm,InfNorm}) = show(io, n)
Base.show(io::IO, ::MIME"text/plain", w::WeightedNorm) = _print_block(io) do io
    println(io, w)
    _print_fieldname(io, :scale_min, w.scale_min)
    _print_fieldname(io, :scale_abs_min, w.scale_abs_min)
    _print_fieldname(io, :scale_max, w.scale_max)
end
Base.show(io::IO, ::Intrinsic) = print(io, "Intrinsic()")
Base.show(io::IO, ::Extrinsic) = print(io, "Extrinsic()")
Base.show(io::IO, g::SubspaceGeodesic) = print(io, "SubspaceGeodesic(", dim(g.V),
    " in ", ambient_dim(g.V), g.projective ? ", projective)" : ", affine)")
Base.show(io::IO, X::TaylorVector{N}) where {N} =
    print(io, "TaylorVector{", N, "}(", _count_string(length(X), "coordinate"), ")")
Base.show(io::IO, o::TrackerOptions) = print(io, "TrackerOptions(max_steps = ", o.max_steps,
    ", max_precision = :", o.max_precision, ")")
Base.show(io::IO, o::EndgameOptions) = print(io, "EndgameOptions(method = :", o.method,
    ", boundary = ", o.boundary, ")")
Base.show(io::IO, o::DeflationOptions) = print(io, "DeflationOptions(enabled = ", o.enabled,
    ", max_stages = ", o.max_stages, ")")
Base.show(io::IO, o::DetourOptions) = print(io, "DetourOptions(mode = :", o.mode,
    ", max_chords = ", o.max_chords, ")")
Base.show(io::IO, E::Endgame) = print(io, "Endgame(", E.tracker, ", ", E.options, ")")
Base.show(io::IO, S::SliceSolver) = print(io, "SliceSolver(", only(S.trackers).tracker,
    ", target = ", S.target, ")")
Base.show(io::IO, e::CheckpointRejected) = showerror(io, e)
Base.show(io::IO, r::NewtonResult) = print(io, "NewtonResult(:", r.return_code, ", ",
    _point_string(r.x), ", residual = ", _num(r.residual), ")")
function Base.show(io::IO, s::ResultStatistics)
    print(io, "ResultStatistics(", _count_string(s.paths, "path"), ", ",
        _count_string(s.solutions, "nonsingular solution"))
    iszero(s.singular) || print(io, ", ", s.singular, " singular")
    iszero(s.unsure) || print(io, ", ", s.unsure, " unsure")
    iszero(s.failed) || print(io, ", ", s.failed, " failed")
    s.stopped && print(io, ", stopped")
    print(io, ")")
end
function Base.show(io::IO, H::Union{ParameterHomotopy,CoefficientHomotopy,AbstractSubspaceHomotopy})
    m, n = size(H)
    print(io, nameof(typeof(H)), "(", m, "×", n)
    H isa ParameterHomotopy && print(io, ", :", H.path, ", ", _count_string(length(H.p), "parameter"))
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", H::ParameterHomotopy)
    show(io, H)
    print(io, "\n • start parameters → ", _point_string(H.p),
        "\n • target parameters → ", _point_string(H.q))
end

# Indexed starts and lazy starts must not cause another solve when displayed.
Base.show(io::IO, p::_StartPath) = print(io, "Start ", p.index, " ", _point_string(p.source[p.index]))
Base.show(io::IO, ::MIME"text/plain", p::_StartPath) = show(io, p)
Base.show(io::IO, p::ToricStartPoint) = print(io, "Toric start in cell ", p.cell_id, " ", _point_string(p.y))
Base.show(io::IO, ::MIME"text/plain", p::ToricStartPoint) = show(io, p)
Base.show(io::IO, a::_EndpointStarts) = print(io, "Start solutions from ",
    _count_string(length(a), "path"), " (computed on demand)")
Base.show(io::IO, ::MIME"text/plain", a::_EndpointStarts) = show(io, a)
Base.show(io::IO, H::ToricHomotopy) = print(io, "ToricHomotopy(",
    _count_string(size(H, 2), "variable"), ", ", _count_string(length(H.cell_of_path), "path"), ")")
Base.show(io::IO, H::TotalDegreeHomotopy) =
    print(io, "TotalDegreeHomotopy(degrees = ", _short_list(H.degrees), ")")
Base.show(io::IO, H::MultiHomogeneousHomotopy) = print(io, "MultiHomogeneousHomotopy(",
    _count_string(H.G.n, "variable"), ", ", _count_string(length(H.G.groups), "group"), ")")
Base.show(io::IO, r::DeflationResult) = print(io, "DeflationResult(",
    r.converged ? "converged" : "not converged", ", ", _count_string(r.stages, "stage"),
    ", residual = ", _num(r.residual), ")")
Base.show(io::IO, e::NewtonEstimate) = print(io, "NewtonEstimate(β = ", _num(e.β),
    ", ω = ", _num(e.ω), ", r₋ = ", _num(e.r₋), ", r₊ = ", _num(e.r₊), ")")
