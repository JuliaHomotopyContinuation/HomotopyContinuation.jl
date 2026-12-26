@testset "Mixed cells in single-path solves" begin
    @var x y a[1:6]
    F = System(
        [
            (a[1] * x^2 + a[2] * y) * (a[3] * x + a[4] * y) + 1,
            (a[1] * x^2 + a[2] * y) * (a[5] * x + a[6] * y) + 1,
        ]; parameters = a
    )
    p = [0.257, -0.139, -1.73, -0.199, 1.79, -1.32]
    # Seeds 578 and 1123 used to duplicate and lose a regular root respectively.
    for seed in (0, 1, 42, 578, 1123), workers in (1, 4)
        S = Solver(fix_parameters(F, p), Polyhedral(); seed, workers)
        cells = copy(S.base_H.cell_of_path)
        full = solve(S)
        expected = solutions(full)
        @test length(expected) == 3
        it = solve(S; iterator_only = true)
        rows = collect(it)
        @test count(is_success, rows) == 3
        @test findall(is_success, rows) == findall(is_success, full.records)
        @test all(
            i -> rows[i].start == i && rows[i].x ≈ full.records[i].x,
            findall(is_success, rows)
        )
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

@testset "Polyhedral checkpoint restart" begin
    @var x y
    G = System([x^5 + y - 1, y^4 + x - 1], [x, y])
    opts = (;
        tearing = :none, seed = 43, workers = 2,
        targets = :all, certify = :full, batch_size = 8,
    )
    store = MemoryCheckpoints()
    R = solve(G, Polyhedral(); opts..., checkpoints = store)
    @test ndistinct_certified(R.certification) == 20
    @test length(store.records) == 9
    snapshot = copy(store.records)
    again = solve(G, Polyhedral(); opts..., checkpoints = store)
    @test snapshot == store.records
    @test solutions(again) == solutions(R)
end

@testset "Toric cell duplicate probe estimates" begin
    @var x y
    F = System([x^2 - 1, y^2 - 1], [x, y])
    H, starts = polyhedral_start_system(F; seed = 7)
    tc = PolyhedralHomotopy._ToricCellDupCache(H)
    zt = collect(starts[1])
    ρ = 2.0e-4
    for probes in (2, 3)
        PolyhedralHomotopy._toric_cell_newton_estimate!(tc, H, Int(H.cell_of_path[1]), zt, tc.w; probes, ρ)
        δ = [ρ * tc.w[i] * HomotopyContinuationCore.Certification.probe_phase(i, probes) for i in eachindex(zt)]
        @test tc.y == zt + δ
        @test tc.v == zt - δ
    end
end
