using HomotopyContinuationCore
using CertifiedPathTracking
using MonodromyHomotopy
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD
import Arblib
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

@testset "MonodromyHomotopy custom factorization" begin
    @var x a
    G = System([x^9 - a], [x], [a])
    base = ComplexF64[im]
    starts = [ComplexF64[cis((2k + 0.5) * pi / 9)] for k in 0:8]
    K = ParameterHomotopy(G, base, ComplexF64[2im])
    T = typeof(Tracker(K))
    for opts in (MonodromyOptions(), MonodromyOptions(options = TrackerOptions()))
        fast = @inferred MonodromyHomotopy._monodromy_tracker_options(opts)
        strict = @inferred MonodromyHomotopy._monodromy_strict_options(opts)
        @test typeof(@inferred Tracker(K, fast, false)) === T
        @test typeof(@inferred Tracker(K, strict, false)) === T
    end
    tag = _MonodromyDenseTag(Threads.Atomic{Int}(0))
    M = monodromy_solve(
        G, starts, base; graph = :petal, workers = 2, seed = 41,
        max_loops_no_progress = 1, tracker_options = (; factorization = tag),
        parameter_sampler = (rng, q) -> (1 + 0.05 * rand(rng)) .* q
    )
    @test tag.calls[] > 0
    @test M.statistics.tracked_paths == 27
    @test M.statistics.tracking_failures == 0
    @test ndistinct_certified(certification(M)) == 9
end

@testset "FiberPool unresolved proof box comparison" begin
    @var x
    function _box(i, center, radius)
        b = HomotopyContinuationCore.CDisk[HomotopyContinuationCore.CDisk(ComplexF64(center), radius)]
        HomotopyContinuationCore.SolutionCertificate(i, true, true, 53, ComplexF64[center], b, b)
    end
    a, b = _box(1, -0.5, 0.6), _box(2, 0.5, 0.6)
    pool = MonodromyHomotopy.FiberPool(1, ComplexF64[])
    MonodromyHomotopy._insert_pool_point!(pool, a.solution, a, HomotopyContinuationCore.NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0)
    @test first(MonodromyHomotopy._compare_certified!(pool, 1, b, nothing)) == :undecided
    singular = HomotopyContinuationCore.certify_cache(InterpretedSystem(System([x^2], [x])))
    @test first(MonodromyHomotopy._compare_certified!(pool, 1, b, singular)) == :undecided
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
    "certified_progress_test.jl",
    "certified_monodromy_test.jl",
]

for f in MONODROMY_TEST_FILES
    include(f)
end
