using HomotopyContinuationCore
using CertifiedPathTracking
using MonodromyHomotopy
using NumericalAlgebraicGeometry
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

const NAG_TEST_SHARDS = Pair{String, Vector{String}}[
    "geometry" => [
        "geometry_test.jl",
        "intersection_compat_test.jl",
        "component_groups_test.jl",
        "nag_verification_test.jl",
        "regeneration_batch_test.jl",
        "local_start_step_test.jl",
        "direct_composition_test.jl",
        "nag_phase3_test.jl",
        "projective_rational_test.jl",
        "projective_retry_test.jl",
        "simd_tracking_test.jl",
    ],
    "cascade" => [
        "cascade_test.jl",
        "retry_test.jl",
        "partition_retry_test.jl",
        "witness_recovery_test.jl",
        "nag_phase4_test.jl",
    ],
    "pseudo_witness" => [
        "pseudo_witness_phase1_test.jl",
        "pseudo_witness_phase2_test.jl",
        "pseudo_witness_phase4_test.jl",
        "pseudo_witness_operations_test.jl",
    ],
]

const NAG_OPTIONAL_SHARDS = Dict{String, Vector{String}}(
    "literature" => ["literature_test.jl", "nid_examples.jl"],
    "benchmarks" => ["pseudo_witness_benchmarks_test.jl"],
)

function _select_nag_test_files(spec::AbstractString)
    s = strip(spec)
    if isempty(s) || s == "all"
        return [f for (_, files) in NAG_TEST_SHARDS for f in files]
    end
    shard_map = merge(Dict{String, Vector{String}}(NAG_TEST_SHARDS), NAG_OPTIONAL_SHARDS)
    selected = String[]
    for part in split(s, ',')
        key = strip(part)
        isempty(key) && continue
        haskey(shard_map, key) || error("Unknown NAG_TESTSET entry $(repr(key)).")
        append!(selected, shard_map[key])
    end
    return unique(selected)
end

@testset "NumericalAlgebraicGeometry standalone typed API" begin
    @var x y z

    F = System([(x^2 + y^2 - 1) * (x - y)], [x, y])
    W = witness_set(F, TotalDegree(); dim = 1, seed = 17, workers = 1)
    @test W isa WitnessSet
    @test dim(W) == 1
    @test degree(W) == 3

    D = nid(F, TotalDegree(); seed = 17, workers = 1)
    @test D isa NumericalIrreducibleDecomposition
    @test length(components(D, 1)) == 2
    @test sort(degree.(components(D, 1))) == [1, 2]

    @test membership([1.0, 0.0], W)
    @test membership([2.0, 2.0], W)
    @test !membership([3.0, 1.0], W)

    C = System([y - x^2, z - x^3], [x, y, z])
    Wc = witness_set(C, TotalDegree(); dim = 1, seed = 17, workers = 1)
    PW = pseudo_witness_set(Wc, [x, y])
    @test PW isa PseudoWitnessSet
    @test degree(PW) == 2
end

@testset "Parallel witness checks" begin
    @var x y
    F = System([x^16 - 1], [x, y])
    L = LinearSubspace([0.0 1.0], [0.0])
    P = [ComplexF64[cispi(k / 8), 0] for k in 0:15]
    W = witness_set(F, L, P; workers = 4)
    @test W.points == P
    @test degree(W) == ndistinct_certified(certification(W)) == 16
    @test distinctness_proven(certification(W))
    @test_throws ArgumentError witness_set(F, L, [P; P]; workers = 4)
end

for f in _select_nag_test_files(get(ENV, "NAG_TESTSET", "all"))
    include(f)
end
