using HomotopyContinuation, HomotopyContinuation.ModelKit
using HomotopyContinuation: HomotopyContinuationCore, PolyhedralHomotopy, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, ComplexDF64
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

const V2_SHARDS = [
    "v2_solve" => ["v2/solve.jl", "v2/related.jl"],
    "v2_certification" => ["v2/certification.jl"],
    "v2_nid" => ["v2/nid.jl"],
    "v2_bricard" => ["v2/bricard.jl"],
    "v2_monodromy" => ["v2/monodromy.jl"],
]

const UMBRELLA_SHARDS = Pair{String, Vector{String}}[
    "compat_interface" => [
        "interface_test.jl",
        "interface_geometry_test.jl",
        "api_test.jl",
        "native_interface_test.jl",
        "convenience_test.jl",
        "hc_monodromy_test.jl",
        "hc_certification_test.jl",
        "compatibility/surface.jl",
        "compatibility/shared.jl",
        "compatibility/regressions.jl",
        "submodule_boundaries_test.jl",
    ],
    "integration" => [
        "progress_test.jl",
        "progress_render_test.jl",
        "guarded_pade_test.jl",
        "tracking_parity_test.jl",
        "noise_safeguards_test.jl",
        "improvements_test.jl",
        "p0_fixes_test.jl",
        "review_bugfixes_test.jl",
    ],
]

const TEST_SHARDS = Pair{String, Vector{String}}[
    UMBRELLA_SHARDS...,
    V2_SHARDS...,
]

function _select_test_files(spec::AbstractString)
    s = strip(spec)
    if isempty(s) || s == "all"
        return [f for (_, files) in TEST_SHARDS for f in files]
    elseif s == "umbrella"
        return [f for (_, files) in UMBRELLA_SHARDS for f in files]
    end
    shard_map = Dict{String, Vector{String}}(TEST_SHARDS)
    shard_map["v2"] = [f for (_, files) in V2_SHARDS for f in files]
    shard_map["v2_extensive"] = ["v2/extensive.jl"]
    selected = String[]
    for part in split(s, ',')
        key = strip(part)
        isempty(key) && continue
        if haskey(shard_map, key)
            append!(selected, shard_map[key])
        elseif isfile(joinpath(@__DIR__, key))
            push!(selected, key)
        else
            valid = join(vcat([first(p) for p in TEST_SHARDS], ["all", "umbrella", "v2", "v2_extensive"]), ", ")
            error("Unknown HC_TESTSET entry $(repr(key)). Valid values: $valid, or a test filename")
        end
    end
    return unique(selected)
end

for f in _select_test_files(get(ENV, "HC_TESTSET", "all"))
    include(f)
end
