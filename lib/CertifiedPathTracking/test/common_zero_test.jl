@testset "Proof for every original equation" begin
    @var x p
    for δ in (2.0^-20, 2.0^-60, 2.0^-100, 2.0^-400)
        F = System([x^2 - 2, x^2 - 2 + δ * x], [x])
        @test excess_solution_check(F, [sqrt(2.0)]) !== :true_solution
        for level in (:mild, :full)
            @test ncertified(certify(F, [[sqrt(2.0)]]; level)) == 0
        end
        for R in (solve(F, TotalDegree(); seed = 17, certify = :mild), solve(Solver(F, TotalDegree(); seed = 17, certify = :full)))
            @test ncertified(R.certification) == 0
            @test isempty(solutions(R))
            @test !is_complete(R) || nexcess_solutions(R) == 2
        end
        G = System([x^2 - p, x^2 - p + δ * (p - 1) * x], [x], [p])
        @test !certify_path(G, [1.0], [1.0], [2.0]).certified
    end
    # The numerical default can retain a small residual. It must not publish
    # the square subsystem's certificate for the original equations.
    F = System([x^2 - 2, x^2 - 2 + 2.0^-60 * x], [x])
    for R in (solve(F, TotalDegree(); seed = 17), solve(Solver(F, TotalDegree(); seed = 17, profile = :thorough)))
        @test length(solutions(R)) == 2
        @test isnothing(R.certification)
        @test ncertified(certify(F, solutions(R))) == 0
    end
    @test ncertified(solve(System([x^2 - 2], [x]), TotalDegree()).certification) == 2
    B = System([x^2 - 2, x^2 - 2 + (big(1) // big(2)^400)], [x])
    @test ncertified(certify(B, [[sqrt(2.0)]])) == 0
    square_cert = only(certificates(certify(System([x^2 - 2], [x]), [[sqrt(2.0)]])))
    @test excess_solution_check(B, [sqrt(2.0)]; cert = square_cert) !== :true_solution
    # The two endpoints are genuine common zeros. No interior point can be one.
    V = System([x^2 - p, x^2 - p + (p - 1) * (p - 2)], [x], [p])
    @test !certify_path(V, [1.0], [1.0], [2.0]).certified
    starts = [[1.0], [-1.0]]
    @test all(r -> !r.certified, certify_paths(V, starts, [1.0], [2.0]))
    @test !certify_monodromy_loop(V, starts, [[1.0], [2.0], [1.0]]).certified
    for G in (System([x^2 - p], [x], [p]), System([x^2 - p, (x + 2) * (x^2 - p)], [x], [p]))
        @test certify_path(G, [1.0], [1.0], [2.0]).certified
        @test ncertified(certify(G, [[sqrt(2.0)]], [2.0])) == 1
    end
end
