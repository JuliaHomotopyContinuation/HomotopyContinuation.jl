# Stdlib-only loader and verification helpers for the Class C multi-start benchmark suite.
#
# Every Class C problem (`benchmarks/systems/tier_c/*.toml`) has 3 independent generic
# start fibers `(v0, v1, v2)` targeting the same `p1 = instance_parameters(relpath)`.
# Cached files live under `benchmarks/cache/tier_c_multistart/<name>.jls` and are generated
# reproducibly by `benchmarks/hc/tier_c_multistart.jl`.
#
# Usage (works identically under both `--project=benchmarks` for HomotopyContinuation.jl and
# `--project=benchmarks/hc` for HomotopyContinuation.jl):
#
#   include("benchmarks/harness/tier_c_multistart.jl")
#   for entry in tier_c_multistart_entries()
#       sys = load_system(entry.relpath)
#       F = build_system(sys, Variable, System)
#       # solve ParameterHomotopy(F, entry.p0, entry.p1) from entry.S0
#   end

using LinearAlgebra, Serialization

if !@isdefined(SYSROOT)
    include(joinpath(@__DIR__, "load_system.jl"))
end

const TIER_C_MULTISTART_DIR = normpath(joinpath(@__DIR__, "..", "cache", "tier_c_multistart"))
const TIER_C_VERSIONS = (:v0, :v1, :v2)

"""
    tier_c_multistart_systems() -> Vector{String}

Sorted relative paths (`"tier_c/<name>.toml"`) of all Class C systems.
"""
tier_c_multistart_systems() = tier_systems(("tier_c",))

function _tier_c_cache_path(path_or_name::AbstractString, dir = TIER_C_MULTISTART_DIR)
    nm = replace(basename(String(path_or_name)), ".toml" => "", ".jls" => "")
    return joinpath(dir, nm * ".jls")
end

"""
    load_tier_c_multistart(path_or_name) -> NamedTuple

Load the full 3-start cache record `(v0, v1, v2)` for a Class C system (given by
system name, e.g. `"cayley_4nodal_cubic_27_lines"`, or relpath
`"tier_c/cayley_4nodal_cubic_27_lines.toml"`).
"""
function load_tier_c_multistart(path_or_name::AbstractString; dir = TIER_C_MULTISTART_DIR)
    p = _tier_c_cache_path(path_or_name, dir)
    isfile(p) || error("Missing Class C multi-start cache file: $p")
    return deserialize(p)
end

"""
    load_tier_c_instance(path_or_name, version::Symbol = :v0) -> NamedTuple

Load a single `(system, version)` start-target instance (`version in (:v0, :v1, :v2)`).
Returns `(; id, name, relpath, version, kind, vars, params, p0, p1, S0, generic_count,
source, seed, max_rel_res, min_sigma, min_pair_dist, hc_ref)`.
"""
function load_tier_c_instance(path_or_name::AbstractString, version::Symbol = :v0; dir = TIER_C_MULTISTART_DIR)
    version in TIER_C_VERSIONS || error("Invalid version `$version`; expected one of $TIER_C_VERSIONS")
    rec = load_tier_c_multistart(path_or_name; dir)
    v = getproperty(rec.versions, version)
    return (;
        id = "$(rec.name)__$(version)",
        name = rec.name,
        relpath = rec.system,
        version = version,
        kind = rec.kind,
        vars = rec.vars,
        params = rec.params,
        p0 = v.p0,
        p1 = rec.p1,
        S0 = v.S0,
        generic_count = rec.generic_count,
        source = v.source,
        seed = v.seed,
        max_rel_res = v.max_rel_res,
        min_sigma = v.min_sigma,
        min_pair_dist = v.min_pair_dist,
        hc_ref = v.hc_ref,
    )
end

"""
    tier_c_multistart_entries(; versions = (:v0, :v1, :v2), systems = nothing) -> Vector{NamedTuple}

Return a flat ordered list of all `(system, version)` instances across the Class C suite
(`3 × N_tier_c` entries by default). Pass `systems` (vector of names or relpaths) or a
subset of `versions` to filter.
"""
function tier_c_multistart_entries(;
        versions = TIER_C_VERSIONS,
        systems::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    )
    rps = systems === nothing ? tier_c_multistart_systems() : String.(systems)
    out = NamedTuple[]
    sizehint!(out, length(rps) * length(versions))
    for rp in rps
        rec = load_tier_c_multistart(rp)
        for ver in versions
            v = getproperty(rec.versions, ver)
            push!(
                out, (;
                    id = "$(rec.name)__$(ver)",
                    name = rec.name,
                    relpath = rec.system,
                    version = ver,
                    kind = rec.kind,
                    vars = rec.vars,
                    params = rec.params,
                    p0 = v.p0,
                    p1 = rec.p1,
                    S0 = v.S0,
                    generic_count = rec.generic_count,
                    source = v.source,
                    seed = v.seed,
                    max_rel_res = v.max_rel_res,
                    min_sigma = v.min_sigma,
                    min_pair_dist = v.min_pair_dist,
                    hc_ref = v.hc_ref,
                )
            )
        end
    end
    return out
end

"""
    tier_c_approach_metrics(p0_v0, p0_v1, p0_v2, p1; weights = nothing) -> NamedTuple

Compute pairwise complex cosine `|dot(da, db)| / (norm(da) * norm(db))` and 1-param
circular phase separations for the approach vectors `d_k = p0_vk - p1`. When `weights`
is supplied (e.g. `coefficient_scales` for badly-scaled coefficient families), also
returns the weighted cosines in normalized coefficient space.
"""
function tier_c_approach_metrics(
        p0_v0::AbstractVector{<:Number},
        p0_v1::AbstractVector{<:Number},
        p0_v2::AbstractVector{<:Number},
        p1::AbstractVector{<:Number};
        weights::Union{Nothing, AbstractVector{<:Real}} = nothing,
    )
    d0 = ComplexF64.(p0_v0) .- ComplexF64.(p1)
    d1 = ComplexF64.(p0_v1) .- ComplexF64.(p1)
    d2 = ComplexF64.(p0_v2) .- ComplexF64.(p1)
    ccos(a, b) = abs(dot(a, b)) / (norm(a) * norm(b))
    pdiff(z1, z2) = abs(angle(z1 / z2))

    cos01 = ccos(d0, d1)
    cos02 = ccos(d0, d2)
    cos12 = ccos(d1, d2)

    if weights !== nothing
        w = Float64.(weights)
        scos01 = ccos(d0 .* w, d1 .* w)
        scos02 = ccos(d0 .* w, d2 .* w)
        scos12 = ccos(d1 .* w, d2 .* w)
        kdom = argmin(w)
        ph01 = pdiff(d0[kdom], d1[kdom])
        ph02 = pdiff(d0[kdom], d2[kdom])
        ph12 = pdiff(d1[kdom], d2[kdom])
    else
        scos01, scos02, scos12 = cos01, cos02, cos12
        if length(d0) == 1
            ph01 = pdiff(d0[1], d1[1])
            ph02 = pdiff(d0[1], d2[1])
            ph12 = pdiff(d1[1], d2[1])
        else
            ph01 = ph02 = ph12 = NaN
        end
    end

    return (;
        is_1param = length(d0) == 1,
        scale_normalized = weights !== nothing,
        cos_v0_v1 = cos01,
        cos_v0_v2 = cos02,
        cos_v1_v2 = cos12,
        scaled_cos_v0_v1 = scos01,
        scaled_cos_v0_v2 = scos02,
        scaled_cos_v1_v2 = scos12,
        phase_diff_v0_v1 = ph01,
        phase_diff_v0_v2 = ph02,
        phase_diff_v1_v2 = ph12,
    )
end
