using HomotopyContinuationCore
using CertifiedPathTracking
using MonodromyHomotopy
using HomotopyContinuationCore: ModelKit, ComplexDF64
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

struct _MonodromyDenseTag
    calls::Threads.Atomic{Int}
end
function HomotopyContinuationCore.factorization_workspace(tag::_MonodromyDenseTag, H, default)
    work = zeros(ComplexF64, size(H))
    return HomotopyContinuationCore.FactorizationWorkspace(tag, default, lu!(work; check = false), work)
end
function HomotopyContinuationCore.factorize_jacobian!(w::HomotopyContinuationCore.FactorizationWorkspace{_MonodromyDenseTag}, J)
    Threads.atomic_add!(w.tag.calls, 1)
    return lu!(copyto!(w.data, J); check = false)
end

const MONODROMY_TEST_FILES = [
    "monodromy_buffers_test.jl",
    "monodromy_sampler_test.jl",
    "monodromy_failure_log_test.jl",
    "monodromy_restart_test.jl",
    "monodromy_conjugation_test.jl",
    "monodromy_classes_test.jl",
    "adaptive_stopping_test.jl",
    "native_arc_tracking_test.jl",
    "native_arc_monodromy_test.jl",
    "native_arc_grid_test.jl",
    "regular_tracking_test.jl",
    "batch_distinctness_test.jl",
    "monodromy_test.jl",
    "overdetermined_test.jl",
    "certified_monodromy_test.jl",
]

for f in MONODROMY_TEST_FILES
    include(f)
end
