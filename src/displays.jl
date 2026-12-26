# Displays for result and option types that had none: a one-line `show` and,
# where the type carries more information, a v2-style `text/plain` block.

## Solve results

function Base.show(io::IO, c::SingularCluster)
    print(io, "SingularCluster(", Printing.count_string(length(c.members), "path"), " at ",
        Printing.point_string(c.point), ", multiplicity ", c.multiplicity, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::SingularCluster)
    Printing.block(io) do io
        println(io, "SingularCluster:")
        println(io, " • point → ", Printing.point_string(c.point; maxlen = 10))
        println(io, " • multiplicity → ", c.multiplicity)
        println(io, " • paths → ", Printing.short_list(c.members))
        println(io, " • winding numbers → ", Printing.short_list(c.windings))
        c.consistent || Printing.warnln(io, " • the paths disagree on the winding number")
        Printing.fieldname(io, "dimension", c.dim)
        print(io, " • isolated → ", isnothing(c.isolated) ? "undecided" : c.isolated)
    end
end

Base.show(io::IO, e::EndgameResult) = print(io, "EndgameResult(:", e.kind,
    e.winding > 1 ? ", winding $(e.winding)" : "", ")")

function Base.show(io::IO, ::MIME"text/plain", e::EndgameResult)
    Printing.block(io) do io
        println(io, "EndgameResult:")
        println(io, " • kind → ", e.kind)
        println(io, " • solution → ", Printing.point_string(e.x; maxlen = 10))
        println(io, " • winding_number → ", e.winding)
        println(io, " • accuracy → ", Printing.num(e.accuracy))
        isnan(e.cond) || println(io, " • condition_jacobian → ", Printing.num(e.cond))
        println(io, " • radius → ", Printing.num(e.radius))
        println(io, " • steps → ", e.steps)
        e.confirmation === :none || println(io, " • confirmation → ", e.confirmation)
        print(io, " • extended_precision → ", !isnothing(e.x_ext))
    end
end

Base.show(io::IO, D::DuplicateResult) = print(io, "DuplicateResult(",
    Printing.count_string(nclusters(D), "cluster"), " of ", Printing.count_string(length(D.cluster), "point"), ")")

function Base.show(io::IO, ::MIME"text/plain", D::DuplicateResult)
    Printing.block(io) do io
        println(io, "DuplicateResult:")
        println(io, " • points → ", length(D.cluster))
        println(io, " • clusters → ", nclusters(D))
        groups = Dict{Int,Vector{Int}}()
        for (i, c) in enumerate(D.cluster)
            push!(get!(groups, c, Int[]), i)
        end
        dups = sort!([g for g in values(groups) if length(g) > 1]; by = first)
        isempty(dups) || println(io, " • duplicate groups → ", Printing.short_list(dups; max = 6))
        isempty(D.unsure) || Printing.warnln(io, " • undecided pairs → " * Printing.short_list(D.unsure; max = 6))
        print(io, " • unconverged points → ", isempty(D.unconverged) ? "none" : Printing.short_list(D.unconverged))
    end
end

## Options, caches and checkpoint stores

Base.show(io::IO, ::MIME"text/plain", o::DeflationOptions) =
    Printing.block(io -> Printing.fieldnames_block(io, o; title = "DeflationOptions"), io)
Base.show(io::IO, ::MIME"text/plain", o::DetourOptions) =
    Printing.block(io -> Printing.fieldnames_block(io, o; title = "DetourOptions"), io)

Base.show(io::IO, c::CertifyCache) = print(io, "CertificationCache(",
    size(c.F, 1), "×", size(c.F, 2), " system)")
function Base.show(io::IO, T::Tracker)
    H = unwrap_homotopy(T.homotopy)
    print(io, "Tracker(", size(T.homotopy, 1), "×", size(T.homotopy, 2), " ", nameof(typeof(H)), ")")
end
Base.show(io::IO, p::PathStepper) = print(io, "PathStepper(",
    is_finished(p) ? ":" * string(p.state.status) : "tracking", ")")

## Full displays for types with a one-line summary

function Base.show(io::IO, ::MIME"text/plain", S::Solver)
    Printing.block(io) do io
        m, n = size(S.base_H)
        println(io, "Solver:")
        println(io, " • system → ", Printing.count_string(m, "equation"), " in ", Printing.count_string(n, "variable"))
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
Base.show(io::IO, w::WeightedNorm) = print(io, "WeightedNorm([", Printing.short_list(w.weights), "], ", w.norm, ")")
Base.show(io::IO, ::MIME"text/plain", n::Union{EuclideanNorm,InfNorm}) = show(io, n)
Base.show(io::IO, ::MIME"text/plain", w::WeightedNorm) = Printing.block(io) do io
    println(io, w)
    Printing.fieldname(io, :scale_min, w.scale_min)
    Printing.fieldname(io, :scale_abs_min, w.scale_abs_min)
    Printing.fieldname(io, :scale_max, w.scale_max)
end
Base.show(io::IO, ::Intrinsic) = print(io, "Intrinsic()")
Base.show(io::IO, ::Extrinsic) = print(io, "Extrinsic()")
Base.show(io::IO, g::SubspaceGeodesic) = print(io, "SubspaceGeodesic(", dim(g.V),
    " in ", ambient_dim(g.V), g.projective ? ", projective)" : ", affine)")
Base.show(io::IO, X::TaylorVector{N}) where {N} =
    print(io, "TaylorVector{", N, "}(", Printing.count_string(length(X), "coordinate"), ")")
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
Base.show(io::IO, r::NewtonResult) = print(io, "NewtonResult(:", r.return_code, ", ",
    Printing.point_string(r.x), ", residual = ", Printing.num(r.residual), ")")
function Base.show(io::IO, s::ResultStatistics)
    print(io, "ResultStatistics(", Printing.count_string(s.paths, "path"), ", ",
        Printing.count_string(s.solutions, "nonsingular solution"))
    iszero(s.singular) || print(io, ", ", s.singular, " singular")
    iszero(s.unsure) || print(io, ", ", s.unsure, " unsure")
    iszero(s.failed) || print(io, ", ", s.failed, " failed")
    s.stopped && print(io, ", stopped")
    print(io, ")")
end
function Base.show(io::IO, H::Union{ParameterHomotopy,CoefficientHomotopy,AbstractSubspaceHomotopy})
    m, n = size(H)
    print(io, nameof(typeof(H)), "(", m, "×", n)
    H isa ParameterHomotopy && print(io, ", :", H.path, ", ", Printing.count_string(length(H.p), "parameter"))
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", H::ParameterHomotopy)
    show(io, H)
    print(io, "\n • start parameters → ", Printing.point_string(H.p),
        "\n • target parameters → ", Printing.point_string(H.q))
end

# Indexed starts and lazy starts must not cause another solve when displayed.
Base.show(io::IO, p::_StartPath) = print(io, "Start ", p.index, " ", Printing.point_string(p.source[p.index]))
Base.show(io::IO, ::MIME"text/plain", p::_StartPath) = show(io, p)
Base.show(io::IO, a::_EndpointStarts) = print(io, "Start solutions from ",
    Printing.count_string(length(a), "path"), " (computed on demand)")
Base.show(io::IO, ::MIME"text/plain", a::_EndpointStarts) = show(io, a)
Base.show(io::IO, H::TotalDegreeHomotopy) =
    print(io, "TotalDegreeHomotopy(degrees = ", Printing.short_list(H.degrees), ")")
Base.show(io::IO, H::MultiHomogeneousHomotopy) = print(io, "MultiHomogeneousHomotopy(",
    Printing.count_string(H.G.n, "variable"), ", ", Printing.count_string(length(H.G.groups), "group"), ")")
Base.show(io::IO, r::DeflationResult) = print(io, "DeflationResult(",
    r.converged ? "converged" : "not converged", ", ", Printing.count_string(r.stages, "stage"),
    ", residual = ", Printing.num(r.residual), ")")
Base.show(io::IO, e::NewtonEstimate) = print(io, "NewtonEstimate(β = ", Printing.num(e.β),
    ", ω = ", Printing.num(e.ω), ", r₋ = ", Printing.num(e.r₋), ", r₊ = ", Printing.num(e.r₊), ")")
