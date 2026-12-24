# Gate on method invalidations triggered by loading `HomotopyContinuation`
# and its subpackages.
#
# All external dependencies are preloaded first so the measurement isolates
# invalidations caused by the workspace packages themselves without adding a
# dependency on `SnoopCompileCore`.

using Test: @test, @testset

const REPO_ROOT = dirname(dirname(@__DIR__))
const SUBPACKAGES = (
    "ModelKit",
    "HomotopyContinuationCore",
    "PolyhedralHomotopy",
    "CertifiedPathTracking",
    "MonodromyHomotopy",
    "NumericalAlgebraicGeometry",
)

# Recorded ceiling: ModelKit (`sort!(::AbstractVector{Variable})`,
# `convert(::Type{T}, ::Symbolic)`) plus `HomotopyContinuationSemialgebraicSetsExt`
# (`System(::AbstractAlgebraicSet; kwargs...)`).
const MAX_TOTAL_INVALIDATIONS = 25

struct InvalidationGroup
    method::Method
    reason::String
    roots::Vector{Core.MethodInstance}
    backedges::Vector{Core.MethodInstance}
end

function is_core_owned(m::Method, core_modules::Tuple{Vararg{Module}})::Bool
    return Base.moduleroot(m.module) in core_modules
end

function parse_invalidations(raw::Vector{Any})
    groups = InvalidationGroup[]
    pending_roots = Core.MethodInstance[]
    pending_backedges = Core.MethodInstance[]
    i = 1
    n = length(raw)
    while i <= n
        item = raw[i]
        if i < n
            tag = raw[i + 1]
            if item isa Core.MethodInstance && tag isa Integer
                push!(pending_backedges, item)
                i += 2
                continue
            elseif item isa Core.MethodInstance && tag isa AbstractString
                push!(pending_roots, item)
                i += 2
                continue
            elseif item isa Method && tag isa AbstractString
                if !isempty(pending_roots) || !isempty(pending_backedges)
                    push!(
                        groups,
                        InvalidationGroup(
                            item, String(tag), copy(pending_roots), copy(pending_backedges),
                        ),
                    )
                    empty!(pending_roots)
                    empty!(pending_backedges)
                end
                i += 2
                continue
            elseif tag isa AbstractString
                i += 2
                continue
            end
        end
        i += 1
    end
    return (; groups, unattributed_roots = pending_roots, unattributed_backedges = pending_backedges)
end

function preload_dependencies(proj::Dict{String, Any}; skip::Set{String})::Nothing
    for section in ("deps", "weakdeps")
        haskey(proj, section) || continue
        for (name, uuid) in sort!(collect(proj[section]); by = first)
            name in skip && continue
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
    end
    return nothing
end

function capture_load_invalidations()::Vector{Any}
    root_proj = Base.parsed_toml(joinpath(REPO_ROOT, "Project.toml"))
    hc_id = Base.PkgId(Base.UUID(root_proj["uuid"]), root_proj["name"])
    haskey(Base.loaded_modules, hc_id) && error(
        "HomotopyContinuation is already loaded; run test/quality/invalidations.jl in a fresh Julia session",
    )
    skip = Set(["HomotopyContinuation", SUBPACKAGES...])
    for pkg in SUBPACKAGES
        preload_dependencies(Base.parsed_toml(joinpath(REPO_ROOT, "lib", pkg, "Project.toml")); skip)
    end
    preload_dependencies(root_proj; skip)
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using HomotopyContinuation
    finally
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
    end
    return raw::Vector{Any}
end

const RAW_INVALIDATIONS = capture_load_invalidations()
const PARSED = parse_invalidations(RAW_INVALIDATIONS)

@testset "Load-time method invalidation ceiling" begin
    core_modules = (
        HomotopyContinuation,
        HomotopyContinuation.HomotopyContinuationCore,
        HomotopyContinuation.PolyhedralHomotopy,
        HomotopyContinuation.CertifiedPathTracking,
        HomotopyContinuation.MonodromyHomotopy,
        HomotopyContinuation.NumericalAlgebraicGeometry,
    )
    core_groups = filter(g -> is_core_owned(g.method, core_modules), PARSED.groups)
    total_invalidations =
        sum(g -> length(g.backedges), PARSED.groups; init = 0) +
        length(PARSED.unattributed_backedges)

    if !isempty(core_groups) || total_invalidations > MAX_TOTAL_INVALIDATIONS
        for g in PARSED.groups
            @info "load invalidation group" method = string(g.method) file = string(g.method.file) roots = length(g.roots) backedges = length(g.backedges)
        end
    end

    @test isempty(core_groups)
    @test isempty(PARSED.unattributed_backedges)
    @test isempty(PARSED.unattributed_roots)
    @test total_invalidations <= MAX_TOTAL_INVALIDATIONS
end

@testset "Load-order: PolyhedralHomotopy after HomotopyContinuationCore" begin
    probe = """
    using HomotopyContinuationCore
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using PolyhedralHomotopy
    finally
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
    end
    core_mis = count(raw) do item
        item isa Core.MethodInstance && item.def isa Method &&
            item.def.module === HomotopyContinuationCore
    end
    println("CORE_INVALIDATED=", core_mis)
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $probe`
    out = read(cmd, String)
    m = match(r"CORE_INVALIDATED=(\d+)", out)
    @test m !== nothing
    @test parse(Int, m.captures[1]) == 0
end
