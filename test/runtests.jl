using HomotopyContinuation, HomotopyContinuation.ModelKit
import HomotopyContinuationCore, PolyhedralHomotopy, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry
import Arblib
using LinearAlgebra, Test, Random
using HomotopyContinuation: ComplexDF64

Random.seed!(0x8b868a97)

const TEST_SHARDS = Pair{String, Vector{String}}[
    "interface" => [
        "interface_test.jl",
        "interface_geometry_test.jl",
        "convenience_test.jl",
    ],
    "hc_compat" => [
        "hc_compat_test.jl",
        "hc_monodromy_test.jl",
        "hc_certification_test.jl",
    ],
    "integration" => [
        "guarded_pade_test.jl",
        "tracking_parity_test.jl",
        "noise_safeguards_test.jl",
        "improvements_test.jl",
        "p0_fixes_test.jl",
        "review_bugfixes_test.jl",
    ],
]

function _select_test_files(spec::AbstractString)
    s = strip(spec)
    if isempty(s) || s == "all"
        return [f for (_, files) in TEST_SHARDS for f in files]
    end
    shard_map = Dict{String, Vector{String}}(TEST_SHARDS)
    selected = String[]
    for part in split(s, ',')
        key = strip(part)
        isempty(key) && continue
        if haskey(shard_map, key)
            append!(selected, shard_map[key])
        else
            valid = join(vcat([first(p) for p in TEST_SHARDS], ["all"]), ", ")
            error("Unknown HC_TESTSET entry $(repr(key)). Valid values: $valid")
        end
    end
    return unique(selected)
end

for f in _select_test_files(get(ENV, "HC_TESTSET", "all"))
    include(f)
end
