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
    @test nsingular(R) == nsingular(R; counting_multiplicities = true) == 2
    @test length(singular(R)) == nsingular(R; counting_multiplicities = false) == 1
    @test length(singular(R; multiple_results = true)) == 2
    @test nsolutions(R) == 0
    @test nsolutions(R; only_singular = true) == 1
    @test nfinite(R) == 2
    @test length(solutions(R; only_nonsingular = false)) == 1
    @test length(real_solutions(R; only_singular = true)) == 1
end
