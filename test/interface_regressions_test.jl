using HomotopyContinuation, Test

@testset "Path results and iteration" begin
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
    @test occursin("singular solutions with multiplicity: 2 (2 real)", sprint(show, MIME"text/plain"(), counts))
    @test isempty(real_solutions(rs; only_nonsingular = true))
    @test all(r -> isnothing(valuation(r)) || isapprox(only(valuation(r)), 0.5; atol = 1.0e-4), rs)
    for r in rs
        isnothing(last_path_point(r)) && continue
        z, t = last_path_point(r)
        @test 0 < t < 1 && isapprox(only(z)^2, t; atol = 1.0e-8)
    end
    S, xs = solver_startsolutions(
        [x^2 - p], valid; parameters = [p], start_parameters = [1],
        target_parameters = [4]
    )
    it = S(xs; iterator_only = true)
    target_parameters!(S, [9])
    @test solutions(S(xs)) ≈ [[3.0], [-3.0]]
    @test collect(solutions(it)) ≈ [[2.0], [-2.0]]
    it2 = solve(F, it; target_parameters = [9], iterator_only = true)
    @test occursin("on demand", repr(start_solutions(it2)))
    @test collect(solutions(it2)) ≈ [[3.0], [-3.0]]
    C = certify(F, it; show_progress = false)
    @test C isa IteratorCertificationResult
    @test npaths(C) == start_iterator_length(C) == target_iterator_length(C) == 2
    @test ncertified(C) == ndistinct_certified(C) == 2 && nnotcertified(C) == 0
    text = sprint(show_straight_line_program, C)
    @test occursin("InstructionSequence", text) && occursin("x[1]", text) && occursin("p[1]", text)
    @test occursin("2 certified", repr(C))
end

@testset "System constructors and displays" begin
    @var x y p t
    G = System([x^2 - 1], [x])
    H = Homotopy([x^2 - p + 3t], [x], t, [p])
    @test solution(only(solve(FixedParameterHomotopy(H, [4]), [[1.0]]))) ≈ [2.0]
    @test size(AffineChartSystem(System([x - y], [x, y]), [1, 0])) == (2, 2)
    @test size(AffineChartHomotopy(Homotopy([x - t * y], [x, y], t), [0, 1])) == (2, 2)
    @test size(on_affine_chart(System([x - y], [x, y]), [1])) == (2, 2)
    @test_throws DimensionMismatch on_affine_chart(G, [1])
    @test only(CompositionSystem(G, G)([2.0])) ≈ 8
    O = System([x^2 - 1, x - 1], [x])
    Q = RandomizedSystem(O, zeros(1, 1))
    @test Q([-1.0]) ≈ [0]
    r = only(filter(r -> real(only(solution(r))) < 0, results(solve(G))))
    @test is_excess_solution(excess_solution_check(Q)(r))
    A, b = zeros(ComplexF64, 1, 2), zeros(ComplexF64, 1)
    L = rand_subspace!(A, b, [1, 2])
    @test A * [1, 2] ≈ b
    V = System([x - y], [x, y])
    @test size(SlicedSystem(V, L)) == (2, 2)
    c = certify_solution(G, [1.00001], nothing, CertificationCache(G))
    @test solution_candidate(c) == [1.00001]
    @test solution_approximation(c) ≈ [1]
    @test occursin("certified_solution_interval = [", sprint(show, MIME"text/plain"(), c))
    @test occursin("certified_solution_interval_after_krawczyk", sprint(show, MIME"text/plain"(), c))
    w = WeightedNorm([1.0, 2.0], InfNorm())
    @test occursin("WeightedNorm([1.0, 2.0], InfNorm())", sprint(show, MIME"text/plain"(), w))
    for obj in (
            TrackerOptions(), EndgameOptions(), NewtonCache(G), CertificationCache(G),
            DeflationOptions(), DetourOptions(), WeightedNorm(InfNorm(), 2), G, Q,
            geodesic(L, L), excess_solution_check(Q), newton(G, [1.1]),
        )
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

@testset "File compatibility and certificate reports" begin
    mktempdir() do dir
        file = joinpath(dir, "points")
        write_solutions(file, Vector{ComplexF64}[])
        @test read(file, String) == "0\n\n"  # the file format requires the blank line
        @test isempty(read_solutions(file))
        @test isempty(read_solutions(IOBuffer("0\n")))
        @test isempty(read_parameters(IOBuffer("0\n\n")))
        points = read_solutions(IOBuffer("1.0\r\n\r\n9007199254740993\t0\r\n0.5 -1e-4"))
        @test only(points)[1] == 9007199254740993
        @test only(points)[2] == 0.5 - 1.0e-4im
        @test_throws ArgumentError read_solutions(IOBuffer("1.5\n\n1 0"))
        @test_throws DimensionMismatch read_solutions(IOBuffer("2\n\n1 0\n\n2 0\n3 0"))

        @var x
        F = System([x^2 - 1], [x])
        C = certify(F, [[1.0], [1.0], [0.0]]; show_progress = false, threading = false)
        @test save(file, C) == file
        report = read(file, String)
        @test count("solution_candidate = [", report) == 3
        @test count("is_certified = false", report) == 1
        @test count("certified_solution_interval_after_krawczyk = [", report) == 2
        @test occursin("is_certified = false\nindex = 3", report)
        @test occursin("## Classes\nEndpoint 1  Class 1", report)
        @test occursin("Endpoint 2  Class 1", report)
        @test !occursin("Endpoint 3  Class", report)
        @test occursin("Unresolved pairs", report)

        # A display fixture for the case where two certificates overlap.
        U = CertificationResult(certificates(C), [1, 2, 0], [(1, 2)])
        save(file, U)
        @test occursin("at most 2 distinct", read(file, String))
        @test occursin("1 undecided pair", read(file, String))
        @test occursin("at most 2 distinct", sprint(show, U))
        # A certified zero can be too close to the real axis to classify.
        near = System([x^2 + 1.0e-16im * x - 1], [x])
        Cnear = certify(near, [[1.0]]; show_progress = false)
        @test ncertified(Cnear) == 1 && nreal_certified(Cnear) == ncomplex_certified(Cnear) == 0
        save(file, Cnear)
        @test occursin("0 real, 0 proven nonreal, 1 undecided", read(file, String))
        @test occursin("is_real = undecided", read(file, String))

        I = certify(F, solve(F; iterator_only = true, show_progress = false); show_progress = false)
        @test save(file, I) == file
        @test count("is_certified = true", read(file, String)) == 2
    end
end
