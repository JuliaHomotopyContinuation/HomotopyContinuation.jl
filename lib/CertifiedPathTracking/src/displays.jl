# Displays for certified tracking, monodromy group, and trace result types.

Base.show(io::IO, s::StrandSeparation) = print(
    io, "StrandSeparation(strands ", s.strand_a,
    " and ", s.strand_b, " on piece ", s.piece, ", ", s.certified ? "certified" : "not certified", ")"
)

function Base.show(io::IO, s::CertifiedTubeSegment)
    return print(
        io, "CertifiedTubeSegment(t ∈ [", _num(Float64(s.t0)), ", ", _num(Float64(s.t1)),
        "], radius ", _num(maximum(s.tube_radius; init = 0.0)), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedPathResult)
    return _print_block(io) do io
        println(io, "CertifiedPathResult:")
        line = " • return_code → " * string(r.return_code)
        r.certified ? println(io, line) : _println_warning(io, line)
        println(io, " • certified → ", r.certified)
        println(io, " • steps → ", r.steps, " (", r.rejections, " rejected)")
        println(io, " • arithmetic → ", r.max_tier, " (", r.max_precision_bits, " bits)")
        r.chart_switches > 0 && println(io, " • chart switches → ", r.chart_switches)
        println(io, " • start → ", sprint(show, r.start_box))
        print(io, " • end → ", sprint(show, r.end_box))
    end
end

function Base.show(io::IO, ::MIME"text/plain", G::CertifiedMonodromyGroup)
    return _print_block(io) do io
        _print_header(io, "Monodromy group of degree $(G.degree)" * (G.certified ? " (certified)" : ""))
        println(io, "• order: ", G.order)
        println(io, "• generators: ", length(G.generators), " from ", _count_string(length(G.loops), "loop"))
        println(
            io, "• transitive: ", G.transitive, G.transitive ? "" :
                " (" * _count_string(length(G.orbits), "orbit") * " of sizes " *
                _short_list(sort(length.(G.orbits); rev = true)) * ")"
        )
        if G.transitive
            println(io, "• primitive: ", G.primitive)
            G.primitive || isempty(G.minimal_blocks) ||
                println(
                io, "• minimal block systems: ", length(G.minimal_blocks), " (block sizes ",
                _short_list(unique(length(first(b)) for b in G.minimal_blocks)), ")"
            )
        end
        G.certified || _print_warning(io, "• not every loop is certified")
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::CertifiedTraceResult)
    return _print_block(io) do io
        println(io, "CertifiedTraceResult:")
        println(io, " • status → ", r.status)
        println(io, " • trace defect ∈ [", _num(r.defect_lower_bound), ", ", _num(r.defect_upper_bound), "]")
        println(io, " • certified paths → ", r.certified_paths, " of ", r.total_paths)
        isnothing(r.bezout_bound) || println(io, " • Bézout bound → ", r.bezout_bound)
    end
end
