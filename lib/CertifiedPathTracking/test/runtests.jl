using HomotopyContinuationCore
using CertifiedPathTracking
using LinearAlgebra, Test, Random

Random.seed!(0x8b868a97)

@testset "CertifiedPathTracking standalone API" begin
    @var x y p

    # Certified path tracking and batch tracking on x^2 - p = 0
    F = System([x^2 - p], [x], [p])
    res1 = certify_path(F, [1.0], [1.0], [4.0])
    @test res1.certified
    @test abs(res1.end_box.center[1] - 2.0) < 1e-10

    res_all = certify_paths(F, [[1.0], [-1.0]], [1.0], [4.0])
    @test length(res_all) == 2
    @test all(r -> r.certified, res_all)

    # Certified monodromy loop around p = 0 swaps +1 and -1
    waypoints = [[1.0], [1.0im], [-1.0], [-1.0im], [1.0]]
    loop = certify_monodromy_loop(F, [[1.0], [-1.0]], waypoints)
    @test loop.certified
    @test loop.permutation == [2, 1]

    # Certified monodromy group
    G = certify_monodromy_group(F, [[1.0], [-1.0]], [waypoints]; workers = 1)
    @test G isa CertifiedMonodromyGroup
    @test is_transitive(G)
    @test group_order(G) == 2

    # Certified parallel trace on circle x^2 + y^2 - 1 = 0
    C = System([x^2 + y^2 - 1], [x, y])
    L0 = LinearSubspace([1.0 0.0], [0.0])
    W0 = [[0.0, 1.0], [0.0, -1.0]]
    tr = certify_parallel_trace(C, W0, L0; workers = 1)
    @test tr isa CertifiedTraceResult
    @test tr.status === :certified_complete

    # Checkpointed certified paths round-trip
    mktempdir() do dir
        cp_res = checkpointed_certify_paths(dir, F, [[1.0], [-1.0]], [[1.0], [4.0]];
            workers = 1)
        @test length(cp_res.boxes) == 2
        @test all(b -> b isa CertifiedBox, cp_res.boxes)
    end

    # Overdetermined system with no interior common zero is rejected
    V = System([x^2 - p, x^2 - p + (p - 1) * (p - 2)], [x], [p])
    @test !certify_path(V, [1.0], [1.0], [2.0]).certified
    @test all(r -> !r.certified, certify_paths(V, [[1.0], [-1.0]], [1.0], [2.0]))
    @test !certify_monodromy_loop(V, [[1.0], [-1.0]], [[1.0], [2.0], [1.0]]).certified
end
