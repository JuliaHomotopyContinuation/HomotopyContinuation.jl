# Open start-system extension protocol & pkgimage-safe registry.
#
# Built-in algorithms (`TotalDegree`, `MultiHomogeneous`, `AutoStartSystem`) and
# upper-layer start systems (such as `Polyhedral` in `PolyhedralHomotopy`) plug into the
# shared ab-initio `solve` / `result_iterator` / `solve_many` / `paths_to_track` / `Solver`
# pipeline through this protocol with zero method overwrites and zero closed dispatch tables.

"""
    TotalDegree()

Typed total-degree start-system algorithm (`start_system = :total_degree`).
Pass to [`solve`](@ref), [`result_iterator`](@ref), [`solve_many`](@ref), or
[`paths_to_track`](@ref).
"""
struct TotalDegree <: AbstractStartSystem end

"""
    MultiHomogeneous()

Typed multi-homogeneous start-system algorithm (`start_system = :multihomogeneous`).
Pass to [`solve`](@ref), [`result_iterator`](@ref), [`solve_many`](@ref), or
[`paths_to_track`](@ref).
"""
struct MultiHomogeneous <: AbstractStartSystem end

"""
    AutoStartSystem()

Typed automatic start-system selector (`start_system = :auto`).
Pass to [`solve`](@ref), [`result_iterator`](@ref), [`solve_many`](@ref), or
[`paths_to_track`](@ref).
"""
struct AutoStartSystem <: AbstractStartSystem end

Base.show(io::IO, ::TotalDegree) = print(io, "TotalDegree()")
Base.show(io::IO, ::MIME"text/plain", x::TotalDegree) = show(io, x)
Base.show(io::IO, ::MultiHomogeneous) = print(io, "MultiHomogeneous()")
Base.show(io::IO, ::MIME"text/plain", x::MultiHomogeneous) = show(io, x)
Base.show(io::IO, ::AutoStartSystem) = print(io, "AutoStartSystem()")
Base.show(io::IO, ::MIME"text/plain", x::AutoStartSystem) = show(io, x)

const TotalDegreeAlg = TotalDegree
const MultiHomogeneousAlg = MultiHomogeneous
const AutoStartAlg = AutoStartSystem

start_system_symbol(::TotalDegree) = :total_degree
start_system_symbol(::MultiHomogeneous) = :multihomogeneous
start_system_symbol(::AutoStartSystem) = :auto

abstract type AbstractStartBundle end

const _START_SYSTEMS = Dict{Symbol, AbstractStartSystem}()

"""
    register_start_system!(name::Symbol, alg::AbstractStartSystem)

Register a start-system algorithm under `name` (used by `solve(F; start_system = name)`
and `paths_to_track(F; start_system = name)`). Re-registering `:auto` upgrades the default
automatic strategy without method overwrites.
"""
function register_start_system!(name::Symbol, alg::AbstractStartSystem)
    _START_SYSTEMS[name] = alg
    return nothing
end

@noinline function _throw_unknown_start_system(s::Symbol)
    names = sort!(collect(keys(_START_SYSTEMS)))
    ordered = Symbol[]
    for pref in (:auto, :total_degree, :multihomogeneous, :polyhedral)
        pref in names && push!(ordered, pref)
    end
    for nm in names
        nm in ordered || push!(ordered, nm)
    end
    opts = length(ordered) == 1 ? ":$(ordered[1])" :
        join([":$k" for k in ordered[1:(end - 1)]], ", ") * ", or :$(ordered[end])"
    throw(ArgumentError("start_system must be $opts, got :$s"))
end

function resolve_start_system(s::Symbol)::AbstractStartSystem
    alg = get(_START_SYSTEMS, s, nothing)
    alg === nothing && _throw_unknown_start_system(s)
    return alg
end
resolve_start_system(alg::AbstractStartSystem) = alg

# Extension hooks implemented by concrete `AbstractStartSystem` / `AbstractStartBundle` subtypes
needs_unlimited_support(::AbstractStartSystem) = false
is_cheap_path_count(::AbstractStartSystem) = false
is_cheap_path_count(::TotalDegreeAlg) = true
is_cheap_path_count(::MultiHomogeneousAlg) = true

function choose_start_strategy end
function count_strategy_paths end
function build_start end
function solve_bundle end
function build_bundle_pools end
bundle_name(::AbstractStartBundle) = :none
