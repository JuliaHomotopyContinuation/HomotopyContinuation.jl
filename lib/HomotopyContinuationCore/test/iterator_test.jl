@testset "Independent paths and controlled stops" begin
    @var x p
    F = System([x^2 - 4], [x])
    for alg in (TotalDegree(), MultiHomogeneous())
        it = solve(F, alg; seed = 17, iterator_only = true)
        @test length(it) == 2
        records = collect(it)
        @test getfield.(records, :start) == [1, 2]
        @test sort([real(only(r.x)) for r in records]) ≈ [-2, 2]
        @test ndistinct_certified(certify(F, it)) == 2
        one_path = solve(F, alg; seed = 17, iterator_only = true, bitmask = [false, true])
        @test only(one_path).start == 2
        @test ndistinct_certified(certify(F, one_path; summary = true, batch_size = 1)) == 1
        counts = certify(F, it; summary = true, batch_size = 1, workers = 4)
        @test ndistinct_certified(counts) == 2 && distinctness_proven(counts)
    end
    calls = Ref(0)
    early = solve(F, TotalDegree(); seed = 17, stop_early_cb = r -> (calls[] += 1; true))
    @test calls[] == 1
    @test early.stopped && !is_complete(early)
    @test length(solutions(early)) == ncertified(early.certification) == 1
    R = solve(F, TotalDegree(); stop_early_cb = r -> false)
    @test !R.stopped && is_complete(R) && length(solutions(R)) == 2
    A = System([x^2 - p], [x], [p])
    it = solve(A, TotalDegree(); iterator_only = true, target_parameters = [9.0])
    @test ndistinct_certified(certify(A, it, [9.0])) == 2
    @test_throws DimensionMismatch solve(F, TotalDegree(); iterator_only = true, bitmask = [true])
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
