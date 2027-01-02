# Guard against load-time method invalidations and pkgimage `verify_methods`
# rejections introduced by `HomotopyContinuation` itself.
#
# Must be run in a fresh Julia session before `HomotopyContinuation` is loaded.

using Test: @test, @testset
using SnoopCompileCore: @snoop_invalidations

const REPO_ROOT = dirname(dirname(@__DIR__))

function preload_dependencies(proj::Dict{String, Any})::Nothing
    for section in ("deps", "weakdeps")
        haskey(proj, section) || continue
        for (name, uuid) in sort!(collect(proj[section]); by = first)
            # Makie is not preloaded: its dependencies invalidate compiled methods of this
            # package, which the package cannot prevent.
            name == "Makie" && continue
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
    end
    return nothing
end

const ROOT_PROJ = Base.parsed_toml(joinpath(REPO_ROOT, "Project.toml"))
const HC_PKGID = Base.PkgId(Base.UUID(ROOT_PROJ["uuid"]), ROOT_PROJ["name"])
haskey(Base.loaded_modules, HC_PKGID) && error(
    "HomotopyContinuation is already loaded; run test/quality/invalidations.jl in a fresh Julia session",
)

preload_dependencies(ROOT_PROJ)

const INVS = @snoop_invalidations using HomotopyContinuation

function _in_module_root(m::Module, roots::Tuple{Vararg{Module}})::Bool
    return Base.moduleroot(m) in roots
end

function _method_invalidation_triggers(logmeths::Vector{Any})
    triggers = Method[]
    i = 1
    n = length(logmeths)
    while i < n
        if logmeths[i] isa Method && logmeths[i + 1] isa AbstractString
            push!(triggers, logmeths[i])
            i += 2
        else
            i += 1
        end
    end
    return triggers
end

function _verify_methods_rejections(logedges::Vector{Any}, hc_roots::Tuple{Vararg{Module}})
    rejected = Core.MethodInstance[]
    i = 1
    n = length(logedges)
    while i < n
        if logedges[i] isa Core.CodeInstance && logedges[i + 1] == "verify_methods"
            mi = logedges[i].def
            if mi isa Core.MethodInstance && mi.def isa Method &&
                    _in_module_root(mi.def.module, hc_roots)
                push!(rejected, mi)
            end
            i += 2
        else
            i += 1
        end
    end
    return rejected
end

@testset "Load-time invalidations & pkgimage verification" begin
    ext = Base.get_extension(HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt)
    @test ext isa Module
    hc_roots = (HomotopyContinuation, ext)

    @testset "Zero pkgimage verify_methods rejections" begin
        rejected = _verify_methods_rejections(INVS.logedges, hc_roots)
        if !isempty(rejected)
            println("  Rejected pkgimage CodeInstances ($(length(rejected))):")
            for mi in rejected[1:min(15, end)]
                println("    ", mi)
            end
        end
        @test isempty(rejected)
    end

    @testset "Only allowlisted HC-owned method-table invalidations" begin
        triggers = filter(m -> _in_module_root(m.module, hc_roots), _method_invalidation_triggers(INVS.logmeths))
        # Allowlisted:
        # - `ModelKit`: `convert(::Type{T}, ::Symbolic)` (part of the public Symbolic <: Number API)
        # - `HomotopyContinuationSemialgebraicSetsExt`: `System(::AbstractAlgebraicSet; kwargs...)`
        unexpected = filter(triggers) do m
            is_symbolic_convert = (m.module === HomotopyContinuation.ModelKit && m.name === :convert)
            is_ext_system = (m.module === ext && (m.name === :System || m.name === :kwcall))
            !(is_symbolic_convert || is_ext_system)
        end
        if !isempty(unexpected)
            println("  Unexpected HC-owned invalidation triggers:")
            for m in unexpected
                println("    ", m, " @ ", m.file, ":", m.line)
            end
        end
        @test isempty(unexpected)
    end
end
