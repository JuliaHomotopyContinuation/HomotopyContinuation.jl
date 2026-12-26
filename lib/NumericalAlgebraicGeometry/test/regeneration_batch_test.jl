@testset "Regeneration boundary batches" begin
    HC = HomotopyContinuationCore
    @var x y p
    F = System([x^8 - p, y^8 - 1], [x, y], [p])
    tracker(workers) = NumericalAlgebraicGeometry._LegTracker(ParameterHomotopy(F, [1], [im]), workers)
    starts = [ComplexF64[cispi(i / 4), cispi(j / 4)] for i in 0:7 for j in 0:7]
    target = [ComplexF64[a * cispi(1 / 16), b] for (a, b) in starts]
    unchanged(_, x) = x
    function run_leg(
            T, xs, batch_size; checkpoints = nothing, check = nothing, fail_fast = false,
            to_start = unchanged, to_ambient = unchanged
        )
        opts = (; batch_size, checkpoints, checkpoint_revision = 1)
        info = (; stage = :u_regeneration, dimension = 0, leg = 2)
        reports = NamedTuple[]
        ends, ok = NumericalAlgebraicGeometry.track_leg!(
            reports, T, xs, opts; info, key = nothing,
            to_start, to_ambient, check, fail_fast
        )
        ends, ok, only(reports)
    end

    # Compare branches in start order across the SIMD and worker boundaries.
    scalar, ok, _ = run_leg(tracker(1), starts, 1)
    @test ok && all(isapprox.(scalar, target))
    # Split a permuted subset across workers and check local path indices.
    T = tracker(2)
    @test length(T.workers) == min(2, Threads.nthreads(:default))
    if length(T.workers) == 2
        @test T.workers[1].tracker !== T.workers[2].tracker
        @test T.workers[1].homotopy !== T.workers[2].homotopy
    end
    ids = vcat(2:2:64, 1:2:57)
    NumericalAlgebraicGeometry._set_leg_scale!(T, starts)
    reference = NumericalAlgebraicGeometry._leg_boundaries(T, starts, 1:64, Ref{Any}(nothing))
    subset = NumericalAlgebraicGeometry._leg_boundaries(T, starts, ids, Ref{Any}(nothing))
    @test all(is_success, subset)
    @test all(i -> subset[i].x ≈ reference[ids[i]].x, eachindex(ids))
    for (workers, width) in ((1, 2), (1, 3), (2, 4), (2, 6), (1, 13), (2, 64))
        ends, ok, report = run_leg(tracker(workers), starts, width)
        @test ok && all(isapprox.(ends, scalar))
        @test all(
            all(
                r.start == i && r.endgame.kind === :regular
                    for (i, r) in enumerate(b.records)
            ) for b in report.result
        )
        @test isempty(report.collisions) && isempty(report.retries)
    end

    # Hom1 and Hom3 have intrinsic coordinates. Return points in the ambient space.
    V = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
    W = LinearSubspace(ComplexF64[0 1], ComplexF64[im])
    G = System([x^8 - y], [x, y])
    geodesic = NumericalAlgebraicGeometry._leg_geodesic(HomotopyContinuationCore.Slices._evaluator(G), V, W, 17)
    ends, ok, _ = run_leg(
        NumericalAlgebraicGeometry._LegTracker(geodesic, 2), starts[1:8:end], 8;
        to_start = HomotopyContinuationCore.start_coordinates, to_ambient = HomotopyContinuationCore.target_extrinsic
    )
    @test ok && all(isapprox.(ends, [ComplexF64[z[1], im] for z in target[1:8:end]]))

    # A least-squares correction alone cannot validate all rows.
    over = System([x^8 - p, y^8 - 1, x^8 - p + y^8 - 1], [x, y], [p])
    T_over = NumericalAlgebraicGeometry._LegTracker(ParameterHomotopy(over, [1], [im]), 1)
    @test isnothing(NumericalAlgebraicGeometry._leg_boundaries(T_over, starts, 1:8, Ref{Any}(nothing)))

    # A bad start can converge to a regular root. Test its correction before moving.
    xs = deepcopy(starts[1:8])
    xs[3][1] += 1.0e-4
    T = tracker(1)
    NumericalAlgebraicGeometry._set_leg_scale!(T, xs)
    ws = Ref{Any}(nothing)
    @test isnothing(NumericalAlgebraicGeometry._leg_boundaries(T, xs, 1:1, ws))
    # Do not keep a cached width when the final batch is smaller.
    for (n, width) in ((7, 4), (3, 2), (2, 2), (4, 4), (8, 8), (6, 4))
        paths = NumericalAlgebraicGeometry._leg_boundaries(T, xs, 1:n, ws)
        @test HomotopyContinuationCore._width(only(ws[])) == width
        @test findall(!is_success, paths) == (n < 3 ? Int[] : [3])
    end
    paths = NumericalAlgebraicGeometry._leg_boundaries(T, xs, 1:8, ws)
    @test findall(!is_success, paths) == [3]
    @test is_invalid_startvalue(paths[3])
    ends, ok, report = run_leg(T, xs, 8)
    @test !ok && all(isapprox.(ends, target[[1, 2, 4, 5, 6, 7, 8]]))
    @test only(report.result).records[3].status === :terminated_invalid_startvalue
    @test path_accounting(report).failed == 1

    # The next leg's start check is also required when a checkpoint supplies the roots.
    store = MemoryCheckpoints()
    _, ok, _ = run_leg(T, starts[1:8], 8; checkpoints = store)
    @test ok && length(store.records) == 1
    check(w, point) = !isapprox(point, target[5])
    _, ok, report = run_leg(T, starts[1:8], 8; checkpoints = store, check, fail_fast = true)
    @test !ok && report.aborted_early && report.probe_failed == [5]
end
