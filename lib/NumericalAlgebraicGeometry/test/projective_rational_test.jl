@testset "Automatic projective charts" begin
    @var x y u v p
    F = System([x^2 - y^2], [x, y])
    @test paths_to_track(F, TotalDegree(); seed = 17) == 2
    for R in (
            solve(F, TotalDegree(); seed = 17),
            solve(Solver(F, AutoStartSystem(); seed = 17)),
        )
        @test sort([real(a / b) for (a, b) in solutions(R)]) ≈ [-1, 1]
        @test ncertified(R.certification) == 2
    end
    zs = solutions(solve(System([x * y], [x, y]), AutoStartSystem(); seed = 17))
    @test length(zs) == 2
    @test any(z -> abs(z[2]) < 1.0e-10 && abs(z[1]) > 1.0e-6, zs)
    G = System([x^2 - y^2, u - v]; variable_groups = [[x, y], [u, v]])
    @test length(solutions(solve(G, AutoStartSystem(); seed = 17))) == 2
    H = System([x^2 - p * y^2], [x, y], [p])
    @test length(solutions(solve(H, AutoStartSystem(); seed = 17, target_parameters = [4]))) == 2
end

@testset "Witnesses and rational domains" begin
    @var x y z
    c = x^2 + y^2 - 9
    for rows in ([c * (x + y - 3), c * (x - y - 1)], [c * (x - y - 1), c * (x + y - 3)])
        F = System(rows, [x, y])
        before = copy(expressions(F))
        D = nid(F, TotalDegree(); seed = 17, progress = false)
        @test expressions(F) == before
        @test degree(only(components(D, 1))) == 2
        @test degree(only(components(D, 0))) == 1
        @test membership(only(components(D, 1)), [3, 0]) === :member
        @test membership(only(components(D, 1)), [2, 1]) !== :member
    end
    F = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
    D = nid(F, TotalDegree(); seed = 17, progress = false)
    W = only(components(D, 1))
    @test degree(W) == 4
    @test all(q -> norm(F(q), Inf) < 1.0e-7, W.points)
    @test membership(W, [0, 1, 1]) === :nonmember
    P = System([(x^2 - 1) / (x - 1)], [x])
    D = nid(P, TotalDegree(); seed = 17, progress = false)
    @test only(only(components(D, 0)).points) ≈ [-1.0]
    @test any(r -> r.stage === :domain && r.coverage === :partial, D.reports)
end

@testset "Domain of a witness intersection" begin
    @var x y z
    f = x / (y - 1) + y + z - 1
    F = System([x^2 + y^2 - z, f], [x, y, z])
    W = only(components(nid(F, TotalDegree()), 1))
    @test degree(only(intersect_hypersurface(W, f).sets)) == 4
    V = only(intersect_hypersurface(W, x * y^3 - z^4 + x^3 - 8).sets)
    @test degree(V) == 16
    @test all(q -> abs(q[2] - 1) > 1.0e-8 && norm(F(q), Inf) < 1.0e-7, V.points)
    @test ncertified(certification(V)) == 16
    @test isempty(intersect_hypersurface(W, y - 1).sets)
    L = witness_set(System([y], [x, y]), TotalDegree(); dim = 1)
    U = intersect_hypersurface(L, (x^2 - 1) / (x - 1))
    @test only(only(U.sets).points) ≈ [-1, 0]
end
