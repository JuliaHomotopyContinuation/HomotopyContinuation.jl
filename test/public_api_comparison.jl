# No version-specific branches. Run this same file against the release and the PR.
using Test, HomotopyContinuation
@testset "Public solver and certificate calls" begin
    @var x p
    F = System([x^2 - 4], [x])
    G = System([x^2 - 1], [x])
    starts = [[1.0], [-1.0]]
    options = (; seed = UInt32(1234), threading = false, show_progress = false)
    R = solve(G, F, starts; options...)
    @test R isa Result
    @test seed(R) == 1234
    @test nresults(R) == nsolutions(R) == nnonsingular(R) == nreal(R) == 2
    @test nsingular(R) == nfailed(R) == nat_infinity(R) == nexcess_solutions(R) == 0
    @test isempty(singular(R)) && isempty(failed(R)) && isempty(at_infinity(R))
    @test sort(only.(real_solutions(R))) ≈ [-2, 2]
    counts = statistics(R; real_atol = 1.0e-7)
    @test counts isa ResultStatistics
    @test counts.total == counts.nonsingular == counts.real_nonsingular == 2
    @test counts.singular_with_multiplicity == counts.real_singular == counts.excess_solution == 0
    @test path_results(R) == results(R) == nonsingular(R)
    records = path_results(R)
    @test nresults(records) == nreal(records) == nnonsingular(records) == 2
    @test real_solutions(records) == real_solutions(R)
    @test solutions(records) == solutions(R)
    @test mixed_volume([Int32[0 2]]; show_progress = false) == 2
    @test results(solution, R; only_real = true) ≈ solutions(R)
    for r in results(R)
        @test is_success(r) && is_nonsingular(r) && is_finite(r) && is_real(r)
        @test !(is_failed(r) || is_singular(r) || is_excess_solution(r) || is_at_infinity(r))
        @test solution(r) ≈ 2 .* starts[path_number(r)]
        @test start_solution(r) == starts[path_number(r)]
        @test accuracy(r) < 1.0e-8 && residual(r) < 1.0e-8
        @test multiplicity(r) == 1
        @test steps(r) == accepted_steps(r) + rejected_steps(r) > 0
        @test r.solution == solution(r) && r.path_number == path_number(r)
        @test r.return_code == :success && !r.singular
    end
    @test bezout_number(F) == paths_to_track(F; start_system = :total_degree) == 2
    S, X = total_degree(F)
    @test length(X) == 2
    @test sort(only.(real.(solution.(track.(S, X))))) ≈ [-2, 2]
    A = System([x^2 - p], [x], [p])
    P = solve(A, starts; start_parameters = [1], target_parameters = [4], options...)
    @test solutions(P) ≈ solutions(R)

    @testset "Norms and Newton iteration" begin
        @test norm([3.0, 4.0], InfNorm()) == 4
        @test norm([3.0, 4.0], EuclideanNorm()) == 5
        @test distance([0.0, 0.0], [3.0, 4.0], InfNorm()) == 4
        w = WeightedNorm([3.0, 4.0], InfNorm())
        @test w([3.0, 4.0]) == 1 && distance([0.0, 0.0], [3.0, 4.0], w) == 1
        init!(w, [2.0, 1.0])
        @test w([2.0, 1.0]) == 1
        update!(w, [1.0, 1.0])
        @test w[1] > 0 && w[2] > 0
        f = fixed(F)
        n = newton(f, [1.9], nothing, InfNorm(), NewtonCache(f); max_iters = 10)
        @test is_success(n) && solution(n) ≈ [2.0]
        @test n.accuracy < 1.0e-8 && n.iters > 0
    end

    @testset "Certificates and files" begin
        pts = [solutions(R); solutions(R)]
        C = certify(F, pts; show_progress = false, threading = false, extended_certificate = true)
        @test ncertified(C) == nreal_certified(C) == 4
        @test ndistinct_certified(C) == ndistinct_real_certified(C) == 2
        @test ncomplex_certified(C) == ndistinct_complex_certified(C) == 0
        @test length(distinct_certificates(C)) == length(distinct_solutions(C)) == 2
        for c in certificates(C)
            @test is_certified(c) && is_real(c) && !is_complex(c)
            @test solution_candidate(c) == pts[certificate_index(c)]
            @test solution_approximation(c) ≈ solution_candidate(c)
            @test size(certified_solution_interval(c)) == (1, 1)
            @test size(certified_solution_interval_after_krawczyk(c)) == (1, 1)
        end
        mktempdir() do dir
            file = joinpath(dir, "points")
            write_solutions(file, pts)
            @test read_solutions(file) == pts
            write_parameters(file, ComplexF64[2, 1 + im])
            @test read_parameters(file) == [2, 1 + im]
            @test save(file, C) == file
            report = read(file, String)
            @test startswith(report, "## Summary\nCertificationResult")
            @test occursin("\n\n## Certificates\n", report)
            @test count("SolutionCertificate:", report) == length(pts)
            @test count("is_certified = true", report) == length(pts)
            @test count("certified_solution_interval = [", report) == length(pts)
        end
        for obj in (R, first(results(R)), statistics(R), C, first(certificates(C)))
            for format in ((), (MIME"text/plain"(),))
                output = sprint(show, format..., obj)
                @test !isempty(strip(output))
                abspath(PROGRAM_FILE) == (@__FILE__) && println(output)
            end
        end
    end
end

# Compare both versions against literal release files. A matching bug in
# the writer and reader would pass a round trip within a single version.
@testset "Solution and parameter files from v2.24.1" begin
    mktempdir() do dir
        file = joinpath(dir, "points")
        for (writer, reader, values, text) in (
                (
                    write_solutions, read_solutions, [[1, 1], [-1, 2]],
                    "2\n\n1 0\n1 0\n\n-1 0\n2 0\n",
                ),
                (
                    write_parameters, read_parameters, [2.0, -3.2 + 2im],
                    "2\n\n2.0 0.0\n-3.2 2.0\n",
                ),
                (write_solutions, read_solutions, [[im]], "1\n\nfalse true\n"),
                (write_parameters, read_parameters, [im], "1\n\nfalse true\n"),
                (
                    write_solutions, read_solutions, [[true, false]],
                    "1\n\ntrue false\nfalse false\n",
                ),
                (
                    write_parameters, read_parameters, [true, false],
                    "2\n\ntrue false\nfalse false\n",
                ),
                (
                    write_solutions, read_solutions, [[9007199254740993]],
                    "1\n\n9007199254740993 0\n",
                ),
                (
                    write_parameters, read_parameters, [9007199254740993],
                    "1\n\n9007199254740993 0\n",
                ),
            )
            writer(file, values)
            @test read(file, String) == text
            @test reader(file) == values
            @test reader(read(file)) == values
            io = IOBuffer(text)
            @test reader(io) == values
            @test isopen(io)
        end
    end
end

@testset "Reusable solvers" begin
    @var x p t
    starts = [[1.0], [-1.0]]
    G, F = System([x^2 - 1], [x]), System([x^2 - 4], [x])
    H = Homotopy([x^2 - 4 + 3t], [x], t)
    A = System([x^2 - p], [x], [p])
    for (S, xs) in (
            solver_startsolutions(G, F, starts),
            solver_startsolutions(H, starts),
            solver_startsolutions(A, starts; start_parameters = [1], target_parameters = [4]),
        )
        @test xs == starts
        @test [solution(track(S, start)) for start in xs] ≈ [[2.0], [-2.0]]
    end
end

@testset "Parameter counts and supplied starts" begin
    @var x p
    A = System([x^2 - p], [x], [p])
    options = (;
        seed = UInt32(1234), threading = false, show_progress = false,
        target_parameters = [4.0], compile = false,
    )
    @test paths_to_track(A; start_system = :total_degree) == 2
    @test paths_to_track(A; start_system = :polyhedral) == 2
    tracked = solve(A, [[1.0]]; start_parameters = [1.0], options...)
    fresh = solve(A, [[1.0]]; options...)
    @test only(only(solutions(tracked))) ≈ 2
    @test sort(only.(real_solutions(fresh))) ≈ [-2, 2]
    C = certify(A, fresh, [4.0]; compile = false, show_progress = false)
    @test ndistinct_real_certified(C) == 2
end
