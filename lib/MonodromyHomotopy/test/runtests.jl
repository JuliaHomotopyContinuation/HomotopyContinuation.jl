using HomotopyContinuationCore
using CertifiedPathTracking
using MonodromyHomotopy
using HomotopyContinuationCore: ModelKit, ComplexDF64
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

const MONODROMY_TEST_FILES = [
    "monodromy_buffers_test.jl",
    "monodromy_sampler_test.jl",
    "monodromy_failure_log_test.jl",
    "monodromy_restart_test.jl",
    "monodromy_conjugation_test.jl",
    "monodromy_classes_test.jl",
    "adaptive_stopping_test.jl",
    "native_arc_monodromy_test.jl",
    "native_arc_grid_test.jl",
    "monodromy_test.jl",
    "overdetermined_test.jl",
]

for f in MONODROMY_TEST_FILES
    include(f)
end
