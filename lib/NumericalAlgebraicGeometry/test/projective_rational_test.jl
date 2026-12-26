import Serialization

@testset "Automatic projective charts" begin
    @var x y u v p
    F = System([x^2 - y^2], [x, y])
    @test paths_to_track(F, TotalDegree(); seed = 17) == 2
    for R in (
            solve(F, TotalDegree(); seed = 17),
            solve(Solver(F, TotalDegree(); seed = 17)),
        )
        @test sort([real(a / b) for (a, b) in solutions(R)]) ≈ [-1, 1]
        @test ncertified(R.certification) == 2
    end
    zs = solutions(solve(System([x * y], [x, y]), TotalDegree(); seed = 17))
    @test length(zs) == 2
    @test any(z -> abs(z[2]) < 1.0e-10 && abs(z[1]) > 1.0e-6, zs)
    G = System([x^2 - y^2, u - v]; variable_groups = [[x, y], [u, v]])
    @test length(solutions(solve(G, TotalDegree(); seed = 17))) == 2
    H = System([x^2 - p * y^2], [x, y], [p])
    @test length(solutions(solve(H, TotalDegree(); seed = 17, target_parameters = [4]))) == 2
end

@testset "Projective witness set after serialization" begin
    @var x y z
    F = System([x^2 + y^2 - z^2], [x, y, z])
    W = witness_set(F; dim = 1, seed = 17)
    @test W.projective && !is_linear(W.slice)
    # Include both old forms of the final field and repeated system references.
    G = System([x * y - z]; variable_groups = [[x, y], [z]])
    io = IOBuffer()
    Serialization.serialize(io, (W, system(W), G, W.system))
    V, original, grouped, charted = Serialization.deserialize(seekstart(io))
    @test V.projective
    @test V.system === charted
    @test system(V) === original
    @test expressions(original) == expressions(F)
    @test variable_groups(grouped) == variable_groups(G)
    @test linear_subspace(V) == linear_subspace(W)
    @test membership(V, 2 .* first(solutions(W))) === :member
    p = first(solutions(W))
    @test system(W) !== F
    push!(F, x^2)
    @test length(system(W)) == 1
    @test maximum(abs, system(W)(p)) < 1.0e-10
    @test membership(W, p) === :member
    editable = copy(system(V))
    append!(editable, [z])
    @test length(system(V)) == 1
    push!(original, z)
    @test_throws ArgumentError system(V)
end

@testset "Witnesses and rational domains" begin
    @var x y z
    c = x^2 + y^2 - 9
    for rows in ([c * (x + y - 3), c * (x - y - 1)], [c * (x - y - 1), c * (x + y - 3)])
        F = System(rows, [x, y])
        before = copy(expressions(F))
        D = nid(F; seed = 17, progress = false)
        @test expressions(F) == before
        @test degree(only(components(D, 1))) == 2
        @test degree(only(components(D, 0))) == 1
        @test membership(only(components(D, 1)), [3, 0]) === :member
        @test membership(only(components(D, 1)), [2, 1]) !== :member
    end
    F = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
    D = nid(F; seed = 17, progress = false)
    W = only(components(D, 1))
    @test degree(W) == 4
    @test all(q -> norm(F(q), Inf) < 1.0e-7, W.points)
    @test membership(W, [0, 1, 1]) === :nonmember
    P = System([(x^2 - 1) / (x - 1)], [x])
    D = nid(P; seed = 17, progress = false)
    @test only(only(components(D, 0)).points) ≈ [-1.0]
    @test any(r -> r.stage === :domain && r.coverage === :partial, D.reports)
end

@testset "Domain of a witness intersection" begin
    @var x y z
    f = x / (y - 1) + y + z - 1
    F = System([x^2 + y^2 - z, f], [x, y, z])
    W = only(components(nid(F), 1))
    @test degree(only(intersect_hypersurface(W, f).sets)) == 4
    V = only(intersect_hypersurface(W, x * y^3 - z^4 + x^3 - 8).sets)
    @test degree(V) == 16
    @test all(q -> abs(q[2] - 1) > 1.0e-8 && norm(F(q), Inf) < 1.0e-7, V.points)
    @test ncertified(certification(V)) == 16
    @test isempty(intersect_hypersurface(W, y - 1).sets)
    L = witness_set(System([y], [x, y]); dim = 1, projective = false)
    U = intersect_hypersurface(L, (x^2 - 1) / (x - 1))
    @test only(only(U.sets).points) ≈ [-1, 0]
end
@testset "Real projective points in monodromy and certification" begin
    @var x y u v p
    F = System([x^2 - p * y^2], [x, y], [p])
    opts = (; seed = 13, workers = 1, show_progress = false)
    for (a, z, count_real) in ((1.0, 1.0, 2), (-1.0, im, 0))
        # Complex scalings must not change the reality of a direction.
        starts = [[im * z, im], [-2im * z, 2im]]
        M = monodromy_solve(F, starts, [a]; target_solutions_count = 2, opts...)
        @test all(r -> r.projective_groups == [[1, 2]], results(M))
        @test nreal(M) == count(is_real, results(M)) == length(real_solutions(M)) == count_real
        if a == 1
            @test sort([x / y for (x, y) in real_solutions(M)]) ≈ [-1, 1]
        end
        R = solve(F, TotalDegree(); target_parameters = [a], opts...)
        it = solve(F, TotalDegree(); target_parameters = [a], iterator_only = true, opts...)
        for C in (
                certify(F, starts, [a]), certify(M), certify(F, M), R.certification,
                certify(F, it; batch_size = 1), certify(F, it; summary = true, batch_size = 1),
            )
            @test ncertified(C) == ndistinct_certified(C) == 2
            @test nreal_certified(C) == count_real
            @test ncomplex_certified(C) == 2 - count_real
        end
    end
    G = System([x^2 - y^2, u - v]; variable_groups = [[x, y], [u, v]])
    it = solve(G, TotalDegree(); iterator_only = true, opts...)
    @test nreal_certified(certify(G, it; batch_size = 1)) == 2
    @test nreal_certified(certify(G, [[im, im, 1 - im, 1 - im], [1, -1, im, im]])) == 2
    # The groups can also be supplied to solve instead of the system.
    H = System([x^2 - y^2, u - v], [x, y, u, v])
    for iterator_only in (true, false)
        R = solve(H, TotalDegree(); variable_groups = [[x, y], [u, v]], iterator_only, opts...)
        @test nreal_certified(certify(H, R; batch_size = 1)) == 2
    end
end

@testset "Equivalent system rewrites keep the projective chart" begin
    @var x y
    original = System([x^2 - y^2], [x, y])
    c = ComplexF64[0.125, 0.375]
    F = HomotopyContinuationCore.Slices._charted_system(original, c)
    rows = copy(expressions(F))
    @test_throws ArgumentError push!(F, y)
    @test_throws ArgumentError append!(F, [x, y])
    @test expressions(F) == rows
    for G in (copy(F), optimize(F), ModelKit.exact_system(F))
        @test G !== F
        @test G([2, 2]) == F([2, 2])
        @test G._chart[].system == original
        @test length(G._chart[].system) + 1 == length(G)
        @test G._chart[].system !== F._chart[].system
        @test G._chart[].coefficients == c
        @test G._chart[].coefficients !== F._chart[].coefficients
    end
end
