using HomotopyContinuation, HomotopyContinuation.ModelKit
import Arblib
using LinearAlgebra, Test, Random
using HomotopyContinuation: ComplexDF64

Random.seed!(0x8b868a97)

const REGRESSION_SHARDS = [
    "regression_solve" => ["regression/solve.jl", "regression/related.jl"],
    "regression_certification" => ["regression/certification.jl"],
    "regression_nid" => ["regression/nid.jl"],
    "regression_bricard" => ["regression/bricard.jl"],
    "regression_monodromy" => ["regression/monodromy.jl"],
]

const TEST_SHARDS = Pair{String, Vector{String}}[
    "model_kit" => [
        "model_kit/symbolic_test.jl",
        "model_kit/operations_test.jl",
        "model_kit/e2e_test.jl",
        "model_kit/slp_test.jl",
        "row_programs_test.jl",
        "simd_interpreter_test.jl",
    ],
    "symbolic_la" => [
        "linear_algebra_test.jl",
        "simd_la_test.jl",
        "factorization_test.jl",
        "svd_test.jl",
        "homotopy_protocol_test.jl",
        "custom_homotopy_time_test.jl",
        "composed_homotopies_test.jl",
        "simd_homotopies_test.jl",
        "symbolic_kit_integration_test.jl",
    ],
    "core_solver" => [
        "tracker_test.jl",
        "regular_tracking_test.jl",
        "guarded_pade_test.jl",
        "tracking_parity_test.jl",
        "simd_tracking_test.jl",
        "endgame_test.jl",
        "duplicates_test.jl",
        "noise_safeguards_test.jl",
        "solve_test.jl",
        "start_systems_test.jl",
        "solve_checkpoint_test.jl",
        "iterator_test.jl",
        "convenience_test.jl",
        "solver_tools_test.jl",
        "mixed_subdivisions_test.jl",
        "point_search_test.jl",
        "interrupt_test.jl",
        "p0_fixes_test.jl",
    ],
    "monodromy" => [
        "monodromy_buffers_test.jl",
        "native_arc_tracking_test.jl",
        "native_arc_monodromy_test.jl",
        "native_arc_grid_test.jl",
        "adaptive_stopping_test.jl",
        "monodromy_conjugation_test.jl",
        "monodromy_sampler_test.jl",
        "monodromy_test.jl",
        "monodromy_classes_test.jl",
        "overdetermined_test.jl",
        "common_zero_test.jl",
        "monodromy_restart_test.jl",
        "monodromy_failure_log_test.jl",
        "review_bugfixes_test.jl",
    ],
    REGRESSION_SHARDS...,
    "interface" => [
        "interface_test.jl",
        "interface_geometry_test.jl",
        "interface_paths_test.jl",
        "api_test.jl",
        "native_interface_test.jl",
        "monodromy_fibers_test.jl",
        "certification_cache_test.jl",
        "public_names_test.jl",
        "public_api_test.jl",
        "public_geometry_test.jl",
        "public_tracking_test.jl",
        "public_modelkit_test.jl",
        "interface_regressions_test.jl",
        "usage_examples_test.jl",
        "submodule_boundaries_test.jl",
        "typed_api_test.jl",
    ],
    "certification" => [
        "certification_test.jl",
        "certified_tracking_test.jl",
        "certified_progress_test.jl",
        "checkpoints_test.jl",
        "streaming_certification_test.jl",
        "batch_distinctness_test.jl",
        "certificate_boxes_test.jl",
        "improvements_test.jl",
    ],
    "nag_geometry" => [
        "progress_test.jl",
        "progress_render_test.jl",
        "geometry_test.jl",
        "intersection_test.jl",
        "component_groups_test.jl",
        "nag_verification_test.jl",
        "regeneration_batch_test.jl",
        "local_start_step_test.jl",
        "tracking_precision_test.jl",
        "endgame_reuse_test.jl",
        "direct_composition_test.jl",
        "nag_phase3_test.jl",
        "projective_rational_test.jl",
        "projective_retry_test.jl",
    ],
    "nag_cascade" => [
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
    "literature" => [
        "literature_test.jl",
        "nid_examples.jl",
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
    shard_map = Dict{String, Vector{String}}(TEST_SHARDS)
    shard_map["regression"] = [f for (_, files) in REGRESSION_SHARDS for f in files]
    shard_map["benchmarks"] = BENCHMARK_TESTS
    shard_map["regression_extensive"] = ["regression/extensive.jl"]
    selected = String[]
    for part in split(s, ',')
        key = strip(part)
        isempty(key) && continue
        if haskey(shard_map, key)
            append!(selected, shard_map[key])
        else
            valid = join(vcat([first(p) for p in TEST_SHARDS], ["benchmarks", "regression", "regression_extensive", "non_model_kit", "all"]), ", ")
            error("Unknown HC_TESTSET entry $(repr(key)). Valid values: $valid")
        end
    end
    return unique(selected)
end

const _selected_files = _select_test_files(get(ENV, "HC_TESTSET", "all"))

let mk_files = filter(f -> startswith(f, "model_kit/"), _selected_files)
    if !isempty(mk_files)
        @testset "ModelKit" begin
            for f in mk_files
                include(f)
            end
        end
    end
end

for f in _selected_files
    startswith(f, "model_kit/") && continue
    include(f)
end
