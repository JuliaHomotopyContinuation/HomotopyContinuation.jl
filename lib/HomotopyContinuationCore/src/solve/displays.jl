# Displays for core solver, tracker, certification, checkpoint, and option types.

function Base.show(io::IO, c::SingularCluster)
    return print(
        io, "SingularCluster(", _count_string(length(c.members), "path"), " at ",
        _point_string(c.point), ", multiplicity ", c.multiplicity, ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", c::SingularCluster)
    return _print_block(io) do io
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

Base.show(io::IO, e::EndgameResult) = print(
    io, "EndgameResult(:", e.kind,
    e.winding > 1 ? ", winding $(e.winding)" : "", ")"
)

function Base.show(io::IO, ::MIME"text/plain", e::EndgameResult)
    return _print_block(io) do io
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

Base.show(io::IO, D::DuplicateResult) = print(
    io, "DuplicateResult(",
    _count_string(nclusters(D), "cluster"), " of ", _count_string(length(D.cluster), "point"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", D::DuplicateResult)
    return _print_block(io) do io
        println(io, "DuplicateResult:")
        println(io, " • points → ", length(D.cluster))
        println(io, " • clusters → ", nclusters(D))
        groups = Dict{Int, Vector{Int}}()
        for (i, c) in enumerate(D.cluster)
            push!(get!(groups, c, Int[]), i)
        end
        dups = sort!([g for g in values(groups) if length(g) > 1]; by = first)
        isempty(dups) || println(io, " • duplicate groups → ", _short_list(dups; max = 6))
        isempty(D.unsure) || _println_warning(io, " • undecided pairs → " * _short_list(D.unsure; max = 6))
        print(io, " • unconverged points → ", isempty(D.unconverged) ? "none" : _short_list(D.unconverged))
    end
end

Base.show(io::IO, ::MIME"text/plain", o::DeflationOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "DeflationOptions"), io)
Base.show(io::IO, ::MIME"text/plain", o::DetourOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "DetourOptions"), io)

Base.show(io::IO, c::CertifyCache) = print(
    io, "CertificationCache(",
    size(c.F, 1), "×", size(c.F, 2), " system)"
)
Base.show(io::IO, c::MemoryCheckpoints) = print(
    io, "MemoryCheckpoints(",
    _count_string(length(c.records), "record"), ")"
)
Base.show(io::IO, c::DirectoryCheckpoints) = print(io, "DirectoryCheckpoints(", repr(c.path), ")")
Base.show(io::IO, t::TerminalProgress) = print(
    io, "TerminalProgress(",
    t.live ? "live" : "log", t.color ? ", color" : "", ")"
)
function Base.show(io::IO, T::Tracker)
    H = T.homotopy isa SolverHomotopy ? unwrap_homotopy(T.homotopy) : T.homotopy
    return print(io, "Tracker(", size(T.homotopy, 1), "×", size(T.homotopy, 2), " ", nameof(typeof(H)), ")")
end
Base.show(io::IO, p::PathStepper) = print(
    io, "PathStepper(",
    is_finished(p) ? ":" * string(p.state.status) : "tracking", ")"
)

function Base.show(io::IO, ::MIME"text/plain", S::Solver)
    return _print_block(io) do io
        m, n = size(S.base_H)
        println(io, "Solver:")
        println(io, " • system → ", _count_string(m, "equation"), " in ", _count_string(n, "variable"))
        println(io, " • homotopy → ", nameof(typeof(unwrap_homotopy(S.base_H))))
        S.base_H isa ParameterHomotopy && println(io, " • parameters → ", length(S.base_H.p))
        S.ab_initio === nothing || println(io, " • start system → ", S.ab_initio.mode)
        println(io, " • targets → ", _to_symbol(S.targets))
        println(io, " • profile → ", _to_symbol(S.profile))
        println(io, " • endgame → ", isnothing(S.endgame) ? "none" : "yes")
        println(io, " • verify → ", _to_symbol(S.verify))
        println(io, " • certify → ", _to_symbol(S.certify))
        S.torn === nothing || println(
            io, " • tearing → ", length(S.torn.core_var_indices), " of ",
            n, " variables in the core"
        )
        print(io, " • workers → ", S.workers)
    end
end
