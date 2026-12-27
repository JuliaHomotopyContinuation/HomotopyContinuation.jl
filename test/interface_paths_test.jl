@testset "Slice iterators retain ambient coordinates" begin
    @var x y
    F = System([x^2 - 1], [x, y])
    starts = [[1.0, 0.0], [-1.0, 0.0]]
    L(t) = LinearSubspace([0.0 1.0], [t])
    for intrinsic in (false, true)
        opts = (;
            start_subspace = L(0.0), intrinsic, projective = false, seed = 17, threading = false,
            show_progress = false,
        )
        its = solve(F, starts; opts..., target_subspaces = [L(1.0), L(2.0)], iterator_only = true)
        for k in (2, 1)
            pts = collect(solutions(its[k]))
            @test length(pts) == 2
            @test all(z -> length(z) == 2 && z[1]^2 ≈ 1 && z[2] ≈ k, pts)
        end
        R = solve(
            F, starts; opts..., target_subspace = L(1.0),
            stop_early_cb = r -> length(solution(r)) == 2
        )
        @test R.stopped && nregular(R) == 1
        @test length(only(certificates(certification(R))).enclosure) == 2
    end
end
@testset "Singular and repeated roots" begin
    @var x p
    A = System([x^2 - p], [x], [p])
    R = solve(A, [[-1.0], [1.0]]; start_parameters = [1.0], target_parameters = [0.0], show_progress = false)
    @test nsingular(R; counting_multiplicities = true) == 2
    @test length(singular(R)) == nsingular(R) == nsingular(R; counting_multiplicities = false) == 1
    @test length(singular(R; multiple_results = true)) == 2
    @test nsolutions(R) == 0
    @test nsolutions(R; only_singular = true) == 1
    @test nfinite(R) == 2
    @test length(solutions(R; only_nonsingular = false)) == 1
    @test length(real_solutions(R; only_singular = true)) == 1
end

@testset "Uncertain endpoints are excluded from solution counts" begin
    @var x p
    F = System([(x - 1)^2 - p], [x], [p])
    starts = [[1.5], [0.5]]
    opts = (;
        start_parameters = [0.25], target_parameters = [0.0], endgame = nothing,
        certify = :full, seed = 17, threading = false,
    )
    events = NamedTuple[]
    R = solve(F, starts; opts..., progress = e -> push!(events, e))
    @test R.unsure == [1, 2]
    @test ntracked(R) == length(path_results(R)) == 2
    @test all(is_nonsingular, path_results(R))
    @test !is_complete(R) && nfailed(R) == 0
    @test isempty(solutions(R)) && isempty(results(R)) && isempty(real_solutions(R))
    @test nsolutions(R) == nreal(R) == nresults(R) == 0
    @test nregular(R) == nfinite(R) == nnonsingular(R) == 0
    @test isempty(nonsingular(R; multiple_results = true))
    @test results(R; only_finite = false, multiple_results = true) == path_results(R)
    @test nsolutions(R; only_nonsingular = false, only_finite = false) == 0
    @test isempty(solutions(R; only_nonsingular = false, only_finite = false))
    @test trace(R) == [0]
    @test statistics(R).solutions == statistics(R).real == 0
    @test statistics(R).unsure == 2
    @test sprint(show, R) == "Result with 0 solutions (2 unsure endpoints)"
    text = sprint(show, MIME"text/plain"(), R)
    @test startswith(text, "Result with 0 solutions") && occursin("2 unsure endpoints", text)
    @test last(events).regular == last(events).real_regular == last(events).distinct == 0
    @test last(events).paths == last(events).unsure == 2
    @test last(events).failed == 0

    it = solve(F, starts; opts..., iterator_only = true, show_progress = false)
    @test length(collect(it)) == 2
    @test nsolutions(it) == nreal(it) == nfinite(it) == 0
    @test isempty(collect(solutions(it))) && trace(it) == [0]
    callbacks = Int[]
    stopped = solve(
        F, starts; opts..., show_progress = false,
        stop_early_cb = r -> (push!(callbacks, path_number(r)); true)
    )
    @test isempty(callbacks) && ntracked(stopped) == 2
    @test stopped.unsure == [1, 2] && nsolutions(stopped) == 0

    # A conflict with an undecided first member can still have a decided representative.
    A = System([x^2 - p], [x], [p])
    repeated = solve(
        A, [[1.0], [1.0], [-1.0]]; start_parameters = [1], target_parameters = [4],
        seed = 17, threading = false, show_progress = false
    )
    @test repeated.conflicts == [[1, 2]]
    partial = HomotopyContinuation.HCCore.with_fields(repeated; unsure = [1])
    @test sprint(show, partial) == "Result with 2 solutions (1 unsure endpoint)"
    @test path_number.(results(partial)) == [2, 3]
    @test nsolutions(partial) == length(solutions(partial)) == 2
    @test nsolutions(partial; multiple_results = true) == 2
    @test nnonsingular(partial) == nregular(partial) == nreal(partial) == 2
    @test nfailed(partial) == 0 && ntracked(partial) == 3
    @test sort(only.(real_solutions(partial))) ≈ [-2, 2]
    @test path_number.(results(repeated)) == [1, 3]
    overlapping = HomotopyContinuation.HCCore.with_fields(repeated; conflicts = [[1, 2], [2, 3]])
    @test path_number.(results(overlapping)) == [1]

    # The filtered record is at position 1, but its original path number is 2.
    masked = solve(
        F, starts; opts..., iterator_only = true, bitmask = [false, true],
        show_progress = false
    )
    @test path_number.(collect(masked)) == [2]
    @test isempty(collect(solutions(masked))) && nsolutions(masked) == 0
    onward = solve(
        F, masked; target_parameters = [1.0], iterator_only = true,
        show_progress = false
    )
    @test is_invalid_startvalue(only(onward))
end

@testset "Solver and path summaries" begin
    @var x p
    S, starts = total_degree(System([x^2 - 1], [x]); seed = 17, certify = :none)
    full(r) = sprint(show, MIME"text/plain"(), r)
    @test occursin("start system → total_degree", full(S))
    R = solve(S, starts; progress = false)
    @test sprint(show, R) == "Result with 2 solutions"
    F = System([x^2 - p], [x], [p])
    for r in (first(results(R)), certify_path(F, [1], 1, 4))
        @test occursin("steps (accepted / rejected)", full(r))
    end
end

@testset "v2 evaluation and iterator options" begin
    @var x p
    F = System([x^2 - 1], [x])
    for mode in (true, false, :all, :none, :mixed)
        @test fixed(F; compile = mode) isa InterpretedSystem
    end
    @test_throws ArgumentError fixed(F; compile = :invalid)
    @test_throws ArgumentError solve(F; compile = :invalid)
    @test_throws ArgumentError solve(F; compile = false, shwo_progress = false)
    R = solve(F; compile = false, seed = 17)
    @test sort(only.(real_solutions(R))) ≈ [-1, 1]
    @test ndistinct_certified(certify(F, R; compile = true)) == 2
    for start in (total_degree, polyhedral)
        solver, starts = start(F; compile = :none)
        @test count(is_success, track.(solver, starts)) == 2
    end
    it = solve(F; compile = :mixed, iterator_only = true)
    C = certify(
        F, it; coordinate = 1, boundaries = -3:3, max_depth = 0,
        certify_oversized_leaves = true, leaf_size_bound = 2
    )
    @test ncertified(C) == ndistinct_certified(C) == 2
    @test_throws ArgumentError certify(F, it; boundaries = -3:3, max_dept = 1)
    G = System([x^2 - p], [x], [p])
    H = ParameterHomotopy(G, [1.0], [4.0]; compile = false)
    @test nsolutions(solve(H, [[-1.0], [1.0]]; compile = false)) == 2
end
