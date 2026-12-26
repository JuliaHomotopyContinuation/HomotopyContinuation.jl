# Text displays for CertifiedPathTracking types (moved out of src/displays.jl).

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
