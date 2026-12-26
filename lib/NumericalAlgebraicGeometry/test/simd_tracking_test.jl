@testset "SIMD widths and start identity" begin
    HC = HomotopyContinuationCore
    @var x y p
    F = System([x^8 - p, y^8 - 1], [x, y], [p])
    H = ParameterHomotopy(F, [1.0], [im])
    starts = [ComplexF64[cispi(i / 4), cispi(j / 4)] for j in 0:7 for i in 0:7]
    T = only(NumericalAlgebraicGeometry._LegTracker(H, 1).workers).tracker
    @test T.options.polish_cond < Inf
    @test_throws ArgumentError HomotopyContinuationCore.BatchWorkspace(H, Val(3))

    # Each workspace sees the same paths in a nonconsecutive order. A lost
    # or swapped path cannot pass by reaching another root of the system.
    order = [collect(64:-2:2); collect(1:2:61)]
    for width in (2, 4, 8)
        W = HomotopyContinuationCore.BatchWorkspace(H, Val(width))
        @test HomotopyContinuationCore._width(W) == width
        @test length(W.slots) == (width == 8 ? 32 : 2width - 1)
        @test length(W.batch_ids) == width
        sink = HomotopyContinuationCore._CheckedBatchSink(Vector{HC.TrackerResult}(undef, 64))
        HomotopyContinuationCore.batch_track_chunk!(W, T, sink, starts, order, 1.0, 0.0, T.options.max_steps, false)
        for i in order
            a, b = starts[i]
            @test is_success(sink.results[i])
            @test solution(sink.results[i]) ≈ ComplexF64[a * cispi(1 / 16), b]
        end
    end

    # Changing the number of paths must not leave the old homotopy or the
    # old parameter vector in a cached forward or reverse workspace.
    S = Solver(H; verify = :all, certify = :mild, workers = 1)
    for (n, to) in ((2, im), (3, -im), (4, im), (7, -im), (8, im), (5, -im), (2, im))
        R = solve(
            S, starts[1:n]; start_parameters = [1.0], target_parameters = [to],
            expected = n
        )
        @test HomotopyContinuationCore._width(only(S.pool.Ws_ref[])) == (n >= 8 ? 8 : n >= 4 ? 4 : 2)
        @test ndistinct_certified(R.certification) == n
        @test all(r -> is_success(r) && r.reverse === :ok, R.records)
        for (i, r) in enumerate(R.records)
            a, b = starts[i]
            @test path_number(r) == i
            @test solution(r) ≈ ComplexF64[a * cispi(imag(to) / 16), b]
        end
    end
end
