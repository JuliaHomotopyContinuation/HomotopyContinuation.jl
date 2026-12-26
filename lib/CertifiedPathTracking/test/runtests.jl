using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD
using CertifiedPathTracking
import Arblib
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "CertifiedPathTracking standalone API" begin
    @var x y p
    F = System([x^2 - p], [x], [p])

    r = certify_path(F, [1.0], [1.0], [4.0])
    @test r isa CertifiedPathResult
    @test r.certified
    @test abs(r.end_box.center[1] - 2.0) < 1.0e-12
    @test occursin("steps (accepted / rejected)", sprint(show, MIME"text/plain"(), r))

    rs = certify_paths(F, [[1.0], [-1.0]], [1.0], [4.0]; workers = 1)
    @test length(rs) == 2
    @test all(r -> r.certified, rs)

    waypoints = [[1.0 + 0.0im], [0.0 + 1.0im], [-1.0 + 0.0im], [0.0 - 1.0im], [1.0 + 0.0im]]
    lp = certify_monodromy_loop(F, [[1.0], [-1.0]], waypoints; workers = 1)
    @test lp isa CertifiedMonodromyLoop
    @test lp.certified
    @test lp.permutation == [2, 1]

    G = certify_monodromy_group(F, [[1.0], [-1.0]], [waypoints]; workers = 1)
    @test G isa CertifiedMonodromyGroup
    @test is_transitive(G)
    @test group_order(G) == 2

    C = System([x^2 + y^2 - 1], [x, y])
    L0 = LinearSubspace([1.0 0.0], [0.0])
    W0 = [[0.0, 1.0], [0.0, -1.0]]
    tr = certify_parallel_trace(C, W0, L0; workers = 1)
    @test tr isa CertifiedTraceResult
    @test tr.status === :certified_complete

    mktempdir() do dir
        cp_res = checkpointed_certify_paths(
            dir, F, [[1.0], [-1.0]], [[1.0], [4.0]];
            workers = 1
        )
        @test length(cp_res.boxes) == 2
        @test all(b -> b isa CertifiedBox, cp_res.boxes)
    end
end

include("certified_tracking_test.jl")
include("certified_checkpoints_test.jl")
include("common_zero_test.jl")
