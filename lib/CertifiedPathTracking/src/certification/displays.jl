# Text displays for CertifiedPathTracking types (moved out of src/displays.jl).

Base.show(io::IO, s::StrandSeparation) = print(
    io, "StrandSeparation(strands ", s.strand_a,
    " and ", s.strand_b, " on piece ", s.piece, ", ", s.certified ? "certified" : "not certified", ")"
)

function Base.show(io::IO, ::MIME"text/plain", s::StrandSeparation)
    return Printing.block(io) do io
        println(io, "StrandSeparation:")
        Printing.fieldname(io, "certified", s.certified)
        Printing.fieldname(io, "strands", "$(s.strand_a) and $(s.strand_b)")
        Printing.fieldname(io, "piece", s.piece)
        Printing.fieldname(io, "interval", "[$(s.t_start), $(s.t_end)]")
        if s.certified
            axis = s.axis === :real ? "real" : "imaginary"
            order = s.order === :lt ? "<" : ">"
            Printing.fieldname(io, "$axis parts", "strand $(s.strand_a) $order strand $(s.strand_b)")
        end
    end
end

function Base.show(io::IO, s::CertifiedTubeSegment)
    return print(
        io, "CertifiedTubeSegment(t ∈ [", Printing.num(Float64(s.t0)), ", ", Printing.num(Float64(s.t1)),
        "], radius ", Printing.num(maximum(s.tube_radius; init = 0.0)), ")"
    )
end

function _show_enclosure(io, label, b::CertifiedBox)
    println(io, " • ", label, " → ", _box_precision(b), ", chart ", b.chart)
    radius = maximum(b.radius; init = 0.0)
    bound = maximum(b.uniqueness_radius; init = 0.0)
    println(io, "   largest radius (Float64) → ", Printing.preview_number(radius, 6))
    return if iszero(bound) && !isempty(b.uniqueness_radius) && !isnothing(b.uniqueness_arb)
        println(io, "   The Float64 uniqueness bound rounded down to zero.")
        println(io, "   See uniqueness_arb for the Arb enclosure.")
    else
        println(io, "   largest uniqueness bound (Float64) → ", Printing.preview_number(bound, 6))
    end
end

function Base.show(io::IO, ::MIME"text/plain", b::CertifiedBox)
    return Printing.block(io) do io
        println(io, "CertifiedBox:")
        Printing.fieldname(io, "dimension", length(b.center))
        _show_enclosure(io, "enclosure", b)
        println(io, Printing.point_preview(io, b.center; prefix = " • center (Float64) → "))
    end
end

_tracking_arithmetic(tier) = tier === :cdisk ? "Float64" :
    tier === :mixed_dd ? "Mixed double-double" :
    tier === :dddisk ? "Double-double" : tier === :arb ? "Arb" : string(tier)

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedPathResult)
    return Printing.block(io) do io
        println(io, "CertifiedPathResult:")
        line = " • return_code → " * string(r.return_code)
        r.certified ? println(io, line) : Printing.warnln(io, line)
        println(io, " • certified → ", r.certified)
        Printing.steps(io, r.steps, r.rejections)
        r.return_code === :start_uncertified && return
        if r.steps + r.rejections > 0
            println(
                io, " • peak tracking arithmetic → ", _tracking_arithmetic(r.max_tier),
                " (", r.max_precision_bits, " bits)"
            )
        end
        r.chart_switches > 0 && println(io, " • chart switches → ", r.chart_switches)
        Printing.fieldname(io, "dimension", length(r.start_box.center))
        _show_enclosure(io, "start enclosure", r.start_box)
        (r.certified || r.steps > 0) &&
            _show_enclosure(io, r.certified ? "endpoint enclosure" : "last enclosure", r.end_box)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedMonodromyLoop)
    return Printing.block(io) do io
        println(io, "CertifiedMonodromyLoop:")
        Printing.fieldname(io, "return_code", r.return_code)
        Printing.fieldname(io, "degree", length(r.base_boxes))
        counts = _loop_counts(r)
        Printing.fieldname(io, "certified paths", counts.certified)
        Printing.fieldname(io, "endpoints matched", counts.matched)
        if r.inferred_last_root > 0
            i = r.inferred_last_root
            Printing.fieldname(io, "inferred destination", "path $i → $(r.permutation[i])")
        end
        r.certified && println(io, Printing.point_preview(io, r.permutation; prefix = " • permutation → ", maxlen = 8))
        Printing.steps(io, r.total_steps, r.total_rejections)
    end
end

# The indices refer to the displayed collection. Individual records do not
# carry a batch number, and can be reused in other collections.
function Base.show(io::IO, ::MIME"text/plain", records::Union{Vector{CertifiedPathResult}, Vector{CertifiedMonodromyLoop}})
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
    Printing.box_table(io, labels, rows; align = :right)
    loops && any(i -> records[i].inferred_last_root > 0, 1:n) &&
        print(io, "\n* One destination was inferred.")
    return n < count && print(io, "\n⋮ (", count - n, " more)")
end

function Base.show(io::IO, ::MIME"text/plain", G::CertifiedMonodromyGroup)
    return Printing.block(io) do io
        Printing.header(io, "Monodromy group of degree $(G.degree)" * (G.certified ? " (certified)" : ""))
        println(io, "• order: ", G.order)
        println(io, "• generators: ", length(G.generators), " from ", Printing.count_string(length(G.loops), "loop"))
        println(
            io, "• transitive: ", G.transitive, G.transitive ? "" :
                " (" * Printing.count_string(length(G.orbits), "orbit") * " of sizes " *
                Printing.short_list(sort(length.(G.orbits); rev = true)) * ")"
        )
        if G.transitive
            println(io, "• primitive: ", G.primitive)
            G.primitive || isempty(G.minimal_blocks) ||
                println(
                io, "• minimal block systems: ", length(G.minimal_blocks), " (block sizes ",
                Printing.short_list(unique(length(first(b)) for b in G.minimal_blocks)), ")"
            )
        end
        G.certified || Printing.warning(io, "• not every loop is certified")
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedTraceResult)
    return Printing.block(io) do io
        println(io, "CertifiedTraceResult:")
        println(io, " • status → ", r.status)
        println(io, " • trace defect ∈ [", Printing.num(r.defect_lower_bound), ", ", Printing.num(r.defect_upper_bound), "]")
        println(io, " • certified paths → ", r.certified_paths, " of ", r.total_paths)
        isnothing(r.bezout_bound) || println(io, " • Bézout bound → ", r.bezout_bound)
    end
end
