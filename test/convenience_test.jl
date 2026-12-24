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
