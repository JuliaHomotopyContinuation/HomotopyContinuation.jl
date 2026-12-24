using HomotopyContinuation, HomotopyContinuation.ModelKit
import HomotopyContinuationCore, PolyhedralHomotopy, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry
import Arblib
using LinearAlgebra, Test, Random
using HomotopyContinuation: ComplexDF64

Random.seed!(0x8b868a97)

const TEST_SHARDS = Pair{String,Vector{String}}[
    "model_kit" => [
        "../lib/ModelKit/test/symbolic_test.jl",
        "../lib/ModelKit/test/operations_test.jl",
        "../lib/ModelKit/test/e2e_test.jl",
        "../lib/ModelKit/test/slp_test.jl",
    ],
    "symbolic_la" => [
        "../lib/HomotopyContinuationCore/test/core_api_test.jl",
        "../lib/HomotopyContinuationCore/test/linear_algebra_test.jl",
        "factorization_test.jl",
        "../lib/HomotopyContinuationCore/test/svd_test.jl",
        "../lib/HomotopyContinuationCore/test/homotopy_protocol_test.jl",
        "../lib/HomotopyContinuationCore/test/symbolic_kit_integration_test.jl",
    ],
    "core_solver" => [
        "tracker_test.jl",
        "regular_tracking_test.jl",
        "guarded_pade_test.jl",
        "tracking_parity_test.jl",
        "../lib/HomotopyContinuationCore/test/endgame_test.jl",
        "duplicates_test.jl",
        "noise_safeguards_test.jl",
        "solve_test.jl",
        "start_systems_test.jl",
        "solve_checkpoint_test.jl",
        "iterator_test.jl",
        "convenience_test.jl",
        "../lib/HomotopyContinuationCore/test/solver_tools_test.jl",
        "../lib/PolyhedralHomotopy/test/mixed_subdivisions_test.jl",
        "../lib/HomotopyContinuationCore/test/point_search_test.jl",
        "interrupt_test.jl",
        "p0_fixes_test.jl",
    ],
    "monodromy" => [
        "../lib/MonodromyHomotopy/test/monodromy_buffers_test.jl",
        "native_arc_tracking_test.jl",
        "../lib/MonodromyHomotopy/test/native_arc_monodromy_test.jl",
        "../lib/MonodromyHomotopy/test/native_arc_grid_test.jl",
        "../lib/MonodromyHomotopy/test/adaptive_stopping_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_conjugation_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_sampler_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_classes_test.jl",
        "../lib/MonodromyHomotopy/test/overdetermined_test.jl",
        "common_zero_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_restart_test.jl",
        "../lib/MonodromyHomotopy/test/monodromy_failure_log_test.jl",
        "review_bugfixes_test.jl",
    ],
    "compat_interface" => [
        "interface_test.jl",
        "interface_geometry_test.jl",
        "../lib/HomotopyContinuationCore/test/interface_paths_test.jl",
        "hc_compat_test.jl",
        "hc_monodromy_test.jl",
        "hc_certification_test.jl",
    ],
    "certification" => [
        "../lib/HomotopyContinuationCore/test/certification_test.jl",
        "certified_tracking_test.jl",
        "checkpoints_test.jl",
        "streaming_certification_test.jl",
        "batch_distinctness_test.jl",
        "improvements_test.jl",
    ],
    "nag_geometry" => [
        "geometry_test.jl",
        "component_groups_test.jl",
        "nag_verification_test.jl",
        "nag_phase3_test.jl",
        "projective_rational_test.jl",
    ],
    "nag_cascade" => [
        "cascade_test.jl",
        "retry_test.jl",
        "../lib/NumericalAlgebraicGeometry/test/partition_retry_test.jl",
        "witness_recovery_test.jl",
        "nag_phase4_test.jl",
    ],
    "pseudo_witness" => [
        "pseudo_witness_phase1_test.jl",
        "pseudo_witness_phase2_test.jl",
        "pseudo_witness_phase4_test.jl",
        "pseudo_witness_operations_test.jl",
    ],
    "literature" => [
        "literature_test.jl",
    ],
]

const BENCHMARK_TESTS = [
    "pseudo_witness_benchmarks_test.jl",
]

function _select_test_files(spec::AbstractString)
    s = strip(spec)
    if isempty(s) || s == "all"
        return [f for (_, files) in TEST_SHARDS for f in files]
    elseif s == "non_model_kit"
        return [f for (name, files) in TEST_SHARDS if name != "model_kit" for f in files]
    end
    shard_map = Dict{String,Vector{String}}(TEST_SHARDS)
    shard_map["benchmarks"] = BENCHMARK_TESTS
    selected = String[]
    for part in split(s, ',')
        key = strip(part)
        isempty(key) && continue
        if haskey(shard_map, key)
            append!(selected, shard_map[key])
        else
            valid = join(vcat([first(p) for p in TEST_SHARDS], ["benchmarks", "non_model_kit", "all"]), ", ")
            error("Unknown HC_TESTSET entry $(repr(key)). Valid values: $valid")
        end
    end
    return unique(selected)
end

const _selected_files = _select_test_files(get(ENV, "HC_TESTSET", "all"))

let mk_files = filter(f -> startswith(f, "../lib/ModelKit/test/"), _selected_files)
    if !isempty(mk_files)
        @testset "ModelKit" begin
            for f in mk_files
                include(f)
            end
        end
    end
end

for f in _selected_files
    startswith(f, "../lib/ModelKit/test/") && continue
    include(f)
end
