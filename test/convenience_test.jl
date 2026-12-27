@testset "Solve methods and results" begin
    @var x p t
    roots(R) = sort(only.(real_solutions(R)))
    F = System([x^2 - 4], [x])
    G = System([x^2 - 1], [x])
    A = System([x^2 - p], [x], [p])
    starts = [[-1.0], [1.0]]
    R = solve([x^2 - 4]; seed = 17)
    @test roots(R) ≈ [-2, 2]
    @test nsolutions(R) == nreal(R) == length(results(R; only_success = true)) == 2
    @test isempty(singular(R)) && isempty(failed(R))
    @test count(is_positive, R.records) == 1
    @test statistics(R).paths == 2
    @test ncertified(certification(R)) == 2
    @test roots(solve(G, F, starts; seed = 17)) ≈ [-2, 2]
    H = Homotopy([x^2 - (4 - 3t)], [x], t)
    @test roots(solve(H, starts; seed = 17)) ≈ [-2, 2]
    @test roots(solve(A, starts; start_parameters = [1.0], target_parameters = [4.0])) ≈ [-2, 2]
    targets = [[4.0], [9.0]]
    pairs = solve(A, starts; start_parameters = [1.0], target_parameters = targets, seed = 17)
    @test last.(pairs) == targets
    @test all(roots(r) ≈ [-sqrt(only(p)), sqrt(only(p))] for (r, p) in pairs)
    @test solve(
        A, starts; start_parameters = [1.0], target_parameters = [2, 3],
        transform_parameters = a -> [a^2], transform_result = (r, a) -> roots(r),
        flatten = true
    ) ≈ [-2, 2, -3, 3]
    x0 = ComplexF64[2.01]
    n = newton(F, x0)
    @test is_success(n) && solution(n) ≈ [2.0] && n.residual <= 1.0e-12
    @test x0 == [2.01]
    @test !is_success(newton(F, [0.0]))
    @test !is_success(newton(F, x0; max_iters = 0))
    @test is_success(newton(A, [3.1], [9.0]))
    @test !is_success(newton(System([x - 1, x + 1], [x]), [0.0]))
end

@testset "Newton convergence at different coordinate scales" begin
    @var x y
    inconsistent = System([x - 1, x + 1], [x])
    r = newton(inconsistent, [1.0e15])
    @test !is_success(r) && residual(r) >= 1
    for scale in (1.0, 1.0e-14)
        # With the small scale the residual alone would pass at y = 0.
        F = System([x - 1.0e15, scale * (y - 1)], [x, y])
        r = newton(F, [1.0e15, 0.0])
        @test is_success(r) && r.iterations == 1
        @test solution(r)[2] ≈ 1 && residual(r) <= 1.0e-12
    end
    F = System([x^2 - 2], [x])
    @test is_success(newton(F, [1.4]; atol = 0.0, rtol = 1.0e-10))
    @test is_success(newton(F, [1.4]; atol = 1.0e-10, rtol = 0.0))
end

# Run a second Newton call after the first correction has been computed,
# before it updates the point. This also works with a single Julia thread.
mutable struct _InterleavedNewtonNorm{F} <: HomotopyContinuation.AbstractNorm
    callback::F
    calls::Int
end
function (n::_InterleavedNewtonNorm)(x)
    step = InfNorm()(x)
    n.calls += 1
    n.calls == 2 && fetch(@async n.callback())
    return step
end

@testset "Independent Newton workspaces" begin
    @var x
    F = InterpretedSystem(System([x^2 - 1], [x]))
    a, b = NewtonCache(F), NewtonCache(F)
    @test a.work !== b.work
    @test a.work.F.cache !== b.work.F.cache
    other() = newton(F, [-5.0], nothing, InfNorm(), b; max_iters = 0)
    N = _InterleavedNewtonNorm(other, 0)
    r = newton(F, [3.0], nothing, N, a)
    @test N.calls >= 2
    @test is_success(r) && only(solution(r)) ≈ 1
end

@testset "Overdetermined tracker checks the original target" begin
    @var x t p
    H = Homotopy([x - 1 - t], [x], t)
    F = System([x - p, x^2 - p^2], [x], [p])
    S = RandomizedSystem(F, zeros(1, 1))
    valid = RandomizedSystem(fix_parameters(F, [1.0]), zeros(1, 1))
    excess = RandomizedSystem(System([x - 1, x + 1], [x]), zeros(1, 1))
    square = RandomizedSystem(System([x - 1], [x]), 1)
    for T in (Tracker(H), EndgameTracker(H))
        r = track(OverdeterminedTracker(T, valid), [2.0]; path_number = 3)
        @test r isa PathResult && is_success(r) && path_number(r) == 3
        @test solution(r) ≈ [1.0] && start_solution(r) == [2.0]
        @test multiplicity(r) == 1 && steps(r) == steps(only(r.attempts)) > 0
        @test residual(r) <= 1.0e-12
        @test is_invalid_startvalue(track(OverdeterminedTracker(T, valid), [100.0]))
        @test is_excess_solution(track(OverdeterminedTracker(T, excess), [2.0]))
        @test is_success(track(OverdeterminedTracker(T, square), [2.0]))
        @test_throws ArgumentError OverdeterminedTracker(T, S)
        # A previous call must never supply missing parameters to this check.
        for q in (1.0, 2.0)
            @test (excess_solution_check(S, [1.0], [q]) === :excess) == (q == 2)
            @test_throws ArgumentError excess_solution_check!(r, S)
            @test is_success(r)
        end
    end
end
