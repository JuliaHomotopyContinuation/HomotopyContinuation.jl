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
        S = Solver(fix_parameters(F, p); seed, workers, start_system = :polyhedral)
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

@testset "Independent paths and controlled stops" begin
    @var x p
    F = System([x^2 - 4], [x])
    for method in (:total_degree, :polyhedral)
        it = solve(F; seed = 17, iterator_only = true, start_system = method)
        @test length(it) == 2
        records = collect(it)
        @test getfield.(records, :start) == [1, 2]
        @test sort([real(only(r.x)) for r in records]) ≈ [-2, 2]
        @test ndistinct_certified(certify(F, it)) == 2
        one_path = solve(F; seed = 17, iterator_only = true, start_system = method, bitmask = [false, true])
        @test only(one_path).start == 2
        @test ndistinct_certified(certify(F, one_path; summary = true, batch_size = 1)) == 1
        counts = certify(F, it; summary = true, batch_size = 1, workers = 4)
        @test ndistinct_certified(counts) == 2 && distinctness_proven(counts)
    end
    calls = Ref(0)
    early = solve(F; seed = 17, stop_early_cb = r -> (calls[] += 1; true))
    @test calls[] == 1
    @test early.stopped && !is_complete(early)
    @test length(solutions(early)) == ncertified(early.certification) == 1
    R = solve(F; stop_early_cb = r -> false)
    @test !R.stopped && is_complete(R) && length(solutions(R)) == 2
    A = System([x^2 - p], [x], [p])
    it = solve(A; iterator_only = true, target_parameters = [9.0])
    @test ndistinct_certified(certify(A, it, [9.0])) == 2
    @test_throws DimensionMismatch solve(F; iterator_only = true, bitmask = [true])
end

@testset "Merge certified roots" begin
    @var x p
    F = System([x^2 - 4], [x])
    a = DistinctCertifiedSolutions(F)
    b = DistinctCertifiedSolutions(F)
    @test add_solution!(a, [2.0], 1)[2] == :certified_distinct
    @test add_solution!(a, [0.0], 2)[2] == :not_certified
    add_solution!(b, [-2.0], 3)
    add_solution!(b, [2.0], 4)
    merge!(a, b)
    @test add_solution!(a, [-2.0], 5)[2:3] == (:duplicate, 3)
    @test distinctness_proven(a) && nfailed(a) == 1
    @test length(a) == nduplicates(a) == 2
    @test length(b) == 2 && nduplicates(b) == 0
    @test_throws ArgumentError merge!(a, DistinctCertifiedSolutions(System([x^2 - 1], [x])))
    A = System([x^2 - p], [x], [p])
    @test_throws ArgumentError merge!(DistinctCertifiedSolutions(A, [1.0]), DistinctCertifiedSolutions(A, [4.0]))
end
