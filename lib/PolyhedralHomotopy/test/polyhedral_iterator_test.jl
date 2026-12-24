@testset "Mixed cells in single-path solves" begin
    @var x y a[1:6]
    F = System(
        [
            (a[1] * x^2 + a[2] * y) * (a[3] * x + a[4] * y) + 1,
            (a[1] * x^2 + a[2] * y) * (a[5] * x + a[6] * y) + 1,
        ]; parameters = a
    )
    p = [0.257, -0.139, -1.73, -0.199, 1.79, -1.32]
    for seed in (0, 1, 42), workers in (1, 4)
        S = Solver(fix_parameters(F, p), Polyhedral(); seed, workers)
        cells = copy(S.base_H.cell_of_path)
        expected = solutions(solve(S))
        @test length(expected) == 3
        it = solve(S; iterator_only = true)
        rows = collect(it)
        @test count(is_success, rows) == 3
        @test all(x -> any(r -> is_success(r) && x ≈ r.x, rows), expected)
        i = findlast(is_success, rows)
        mask = eachindex(rows) .== i
        r = only(solve(S; iterator_only = true, bitmask = mask))
        @test r.start == i && is_success(r) && r.x ≈ rows[i].x
        @test length(solutions(solve(S; stop_early_cb = _ -> false))) == 3
        @test S.base_H.cell_of_path == cells
        @test length(solutions(solve(S))) == 3
    end
end

@testset "Polyhedral independent paths and checkpoints" begin
    @var x y
    F = System([x^2 - 4], [x])
    it = solve(F, Polyhedral(); seed = 17, iterator_only = true)
    @test length(it) == 2
    records = collect(it)
    @test getfield.(records, :start) == [1, 2]
    @test sort([real(only(r.x)) for r in records]) ≈ [-2, 2]
    @test ndistinct_certified(certify(F, it)) == 2
    one_path = solve(F, Polyhedral(); seed = 17, iterator_only = true, bitmask = [false, true])
    @test only(one_path).start == 2
    @test ndistinct_certified(certify(F, one_path; summary = true, batch_size = 1)) == 1
    counts = certify(F, it; summary = true, batch_size = 1, workers = 4)
    @test ndistinct_certified(counts) == 2 && distinctness_proven(counts)

    # The second toric batch must still use global cell indices.
    G = System([x^5 + y - 1, y^4 + x - 1], [x, y])
    opts = (; tearing = :none, seed = 43, workers = 2, targets = :all, certify = :full, batch_size = 8)
    store = MemoryCheckpoints()
    R = solve(G, Polyhedral(); opts..., checkpoints = store)
    @test ndistinct_certified(R.certification) == 20
    @test length(store.records) == 9
    snapshot = copy(store.records)
    again = solve(G, Polyhedral(); opts..., checkpoints = store)
    @test snapshot == store.records
    @test solutions(again) == solutions(R)

    # Toric cell duplicate probe directions
    F2 = System([x^2 - 1, y^2 - 1], [x, y])
    H, starts = polyhedral_start_system(F2; seed = 7)
    tc = PolyhedralHomotopy._ToricCellDupCache(H)
    zt = collect(starts[1])
    ρ = 2.0e-4
    for probes in (2, 3)
        PolyhedralHomotopy._toric_cell_newton_estimate!(tc, H, Int(H.cell_of_path[1]), zt, tc.w; probes, ρ)
        δ = [ρ * tc.w[i] * HomotopyContinuationCore.probe_phase(i, probes) for i in eachindex(zt)]
        @test tc.y == zt + δ
        @test tc.v == zt - δ
    end
end
