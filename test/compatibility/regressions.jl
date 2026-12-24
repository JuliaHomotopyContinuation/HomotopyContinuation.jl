using HomotopyContinuation, Test

@testset "V2 path and iteration contracts" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    starts = [[1.0], [17.0], [-1.0]]
    opts = (; start_parameters = [1], target_parameters = [4], show_progress = false)
    R = solve(F, starts; opts...)
    @test path_number.(results(R)) == [1, 3]
    @test nfailed(R) == 1 && !is_complete(R)
    @test failed(path_results(R)) == [R[2]] && isempty(at_infinity(path_results(R)))
    @test is_invalid_startvalue(R[2]) && steps(R[2]) == 0
    @test R[2].return_code == :terminated_invalid_startvalue
    @test !is_success(R[2]) && R[2].t == 1
    @test start_solution.(path_results(R)) == starts
    starts[1][1] = 123
    @test start_solution(R[1]) == [1]
    @test R[1].t == 0 && R[1].accuracy == accuracy(R[1])
    @test R[1].condition_jacobian == cond(R[1])
    @test R[1].accepted_steps + R[1].rejected_steps == steps(R[1])
    @test all(is_invalid_startvalue, solve(F, [[10.0], [11.0]]; opts...))
    valid = [[1.0], [-1.0]]
    rs = solve(F, valid; start_parameters = [1], target_parameters = [0], show_progress = false)
    @test nsingular(rs) == 1 && nsingular(rs; counting_multiplicities = true) == 2
    @test all(r -> is_success(r) && is_singular(r) && !is_nonsingular(r), rs)
    @test all(r -> r.return_code == :success && r.singular, rs)
    @test nregular(rs) == 0 && isempty(solutions(rs))
    @test nreal(rs) == length(real_solutions(rs)) == 1
    counts = statistics(rs)
    @test counts.singular == counts.real_singular == 1
    @test counts.singular_with_multiplicity == counts.real_singular_with_multiplicity == 2
    @test occursin("real_singular_with_multiplicity", sprint(show, MIME"text/plain"(), counts))
    @test isempty(real_solutions(rs; only_nonsingular = true))
    @test all(r -> isnothing(valuation(r)) || isapprox(only(valuation(r)), 0.5; atol = 1e-4), rs)
    for r in rs
        isnothing(last_path_point(r)) && continue
        z, t = last_path_point(r)
        @test 0 < t < 1 && isapprox(only(z)^2, t; atol = 1e-8)
    end
    S, xs = solver_startsolutions([x^2 - p], valid; parameters = [p], start_parameters = [1],
        target_parameters = [4])
    it = S(xs; iterator_only = true)
    target_parameters!(S, [9])
    @test solutions(S(xs)) ≈ [[3.], [-3.]]
    @test collect(solutions(it)) ≈ [[2.], [-2.]]
    it2 = solve(F, it; target_parameters = [9], iterator_only = true)
    @test occursin("on demand", repr(start_solutions(it2)))
    @test collect(solutions(it2)) ≈ [[3.], [-3.]]
    C = certify(F, it; show_progress = false)
    @test C isa IteratorCertificationResult
    @test npaths(C) == start_iterator_length(C) == target_iterator_length(C) == 2
    @test ncertified(C) == ndistinct_certified(C) == 2 && nnotcertified(C) == 0
    text = sprint(show_straight_line_program, C)
    @test occursin("InstructionSequence", text) && occursin("x[1]", text) && occursin("p[1]", text)
    @test occursin("2 certified", repr(C))
end

@testset "V2 system constructors and displays" begin
    @var x y p t
    G = System([x^2 - 1], [x])
    H = Homotopy([x^2 - p + 3t], [x], t, [p])
    @test solution(only(solve(FixedParameterHomotopy(H, [4]), [[1.0]]))) ≈ [2.]
    @test size(AffineChartSystem(System([x-y], [x,y]), [1,0])) == (2,2)
    @test size(AffineChartHomotopy(Homotopy([x-t*y], [x,y], t), [0,1])) == (2,2)
    @test size(on_affine_chart(System([x-y], [x,y]), [1])) == (2,2)
    @test_throws DimensionMismatch on_affine_chart(G, [1])
    @test only(CompositionSystem(G, G)([2.0])) ≈ 8
    O = System([x^2 - 1, x - 1], [x])
    Q = RandomizedSystem(O, zeros(1,1))
    @test Q([-1.0]) ≈ [0]
    r = only(filter(r -> real(only(solution(r))) < 0, results(solve(G))))
    @test is_excess_solution(excess_solution_check(Q)(r))
    A, b = zeros(ComplexF64, 1, 2), zeros(ComplexF64, 1)
    L = rand_subspace!(A, b, [1,2])
    @test A * [1,2] ≈ b
    V = System([x-y], [x,y])
    @test size(SlicedSystem(V, L)) == (2,2)
    c = certify_solution(G, [1.00001], nothing, CertificationCache(G))
    @test solution_candidate(c) == [1.00001]
    @test solution_approximation(c) ≈ [1]
    @test occursin("certified_solution_interval = [", sprint(show, MIME"text/plain"(), c))
    @test occursin("certified_solution_interval_after_krawczyk", sprint(show, MIME"text/plain"(), c))
    w = WeightedNorm([1., 2.], InfNorm())
    @test occursin("WeightedNorm([1.0, 2.0], InfNorm())", sprint(show, MIME"text/plain"(), w))
    for obj in (TrackerOptions(), EndgameOptions(), NewtonCache(G), CertificationCache(G),
                DeflationOptions(), DetourOptions(), WeightedNorm(InfNorm(), 2), G, Q,
                geodesic(L, L), excess_solution_check(Q), newton(G, [1.1]))
        @test 0 < length(repr(obj)) < 500
        @test !isempty(sprint(show, MIME"text/plain"(), obj))
    end
end

@testset "Shared certification accumulator" begin
    @var x
    F = System([x^2 - 1], [x])
    d = DistinctCertifiedSolutions(F, nothing; thread_safe = true)
    @sync for i in 1:8
        Threads.@spawn add_solution!(d, [isodd(i) ? 1.0 : -1.0], i, Threads.threadid())
    end
    @test ncertified_distinct(d) == 2 && nduplicates(d) == 6 && nprocessed(d) == 8
end
