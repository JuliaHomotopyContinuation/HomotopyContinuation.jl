module MonodromyFiberTests
using Test, HomotopyContinuation

@testset "Monodromy and parameter fibers" begin
    @var x p
    A = System([x^2 - p], [x], [p])
    opts = (; threading = false, seed = 41, show_progress = false)
    pair = monodromy_solve(A, [im], [-1]; target_solutions_count = 2, opts...)
    @test is_success(pair) && ncertified_distinct(pair) == 2
    @test pair.statistics.tracked_paths == 0
    R = monodromy_solve(
        A, [1.0], [1.0]; group_action = x -> -x,
        target_solutions_count = 1, opts...
    )
    @test is_success(R)
    @test nsolutions(R) == 1
    allroots = monodromy_solve(
        A, [1.0], [1.0]; group_action = x -> -x,
        equivalence_classes = false, target_solutions_count = 2,
        duplicate_check = :certified, opts...
    )
    @test is_success(allroots)
    @test nsolutions(allroots) == 2
    @test ncertified_distinct(allroots) == 2
    @test allroots.duplicate_check === :certified
    @test ndiscarded_uncertified(allroots) == 0
    @test allroots.statistics.tracked_loops[] == allroots.statistics.completed_cycles
    events = NamedTuple[]
    @test certify(allroots; progress = e -> push!(events, e)) === certification(allroots)
    @test first(events).kind == :start && last(events).kind == :finish
    @test last(events).certified == 2 && last(events).distinct == 2
    @test_throws ArgumentError certify(allroots; progress = true, show_progress = false)
    @test_throws ArgumentError certify(allroots; show_progres = false)
    @test_throws ArgumentError certify(allroots; workers = 0)
    @test_throws ArgumentError certify(allroots; workers = 1, threading = true)
    summary = certify(allroots; progress = false, summary = true)
    @test summary isa CertificationSummary && ndistinct_certified(summary) == 2
    empty_result = HomotopyContinuation.Monodromy._empty_monodromy_result(
        allroots.system,
        ComplexF64[], :invalid_start, MonodromyOptions(), allroots.statistics, 1
    )
    @test isempty(certificates(certify(empty_result; progress = false)))
    @test ncertified(certify(empty_result; progress = false, summary = true)) == 0
    for graph in (:K4, :petal)
        R = monodromy_solve(
            A, [[1.0], [-1.0]], [1.0]; graph,
            distance = (x, y) -> abs(x[1]^2 - y[1]^2), max_loops_no_progress = 2,
            triangle_inequality = false, unique_points_rtol = 1.0e-8, opts...
        )
        @test nsolutions(R) == 1
        @test R.duplicate_check === :distance
        @test ncertified_distinct(R) == 1
    end
    @test_throws ArgumentError monodromy_solve(
        A; distance = (x, y) -> 0,
        duplicate_check = :certified
    )
    @test_throws ArgumentError MonodromyOptions(unique_points_rtol = -1)
    @test_throws ArgumentError monodromy_solve(A; reuse_loops = :unknown)
    push!(allroots.permutations, [1, 2], [1, 2], [2, 1])
    @test permutations(allroots) == [1 2; 2 1]
    @test size(permutations(allroots; reduced = false)) == (2, 3)
    T = solve(A, allroots; target_parameters = [9.0], opts...)
    @test sort(only.(real_solutions(T))) ≈ [-3, 3]
    @test nsolutions(solve(A, [2.0]; target_parameters = [4.0], opts...)) == 2
    @test length(Set(collect(SymmetricGroup(3)))) == 6
    @test all(isperm, SymmetricGroup(4))
    @test_throws ArgumentError SymmetricGroup(-1)
end

@testset "Monodromy stopping defaults" begin
    @var x p
    F = System([x^3 - p], [x], [p])
    a = 1 - 0.25im
    v = ComplexF64[a^(1 / 3)]
    args = (;
        seed = 31, threading = false,
        tearing = :none, show_progress = false,
    )
    r = monodromy_solve(F, v, [a]; args...)
    @test r.status === :heuristic_stop
    @test r.statistics.stagnant_cycles == 20
    limited = monodromy_solve(F, v, [a]; args..., max_loops_no_progress = 1)
    @test limited.status === :inconclusive
    @test limited.statistics.stagnant_cycles == 1
end
end
