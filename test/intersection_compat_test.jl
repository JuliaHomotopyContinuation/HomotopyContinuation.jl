@testset "Successive hypersurface intersections" begin
    @var x y z
    # v2.24.1 witness_set_test.jl. The first cut gives p*q = 0 and four lines.
    p = x * y - x^2 + 1 - z
    q = x^4 + x^2 - y - 1
    F = [p * q * (x - 3) * (x - 5), p * q * (y - 3) * (y - 5), p * (z - 3) * (z - 5)]
    H = [witness_set(f) for f in F]
    B = intersect(H[1], H[2])
    @test (dim.(B), degree.(B)) == ([2, 1], [6, 4])
    lines = B[2]
    @test !B[1].residual && lines.residual
    @test occursin("residual", sprint(show, MIME"text/plain"(), lines))
    C = vcat([intersect(Hi, H[3]; show_progress = false) for Hi in B]...)
    @test (dim.(C), degree.(C)) == ([2, 1, 0], [2, 8, 8])
    grid = [[i, j, k] for i in (3, 5) for j in (3, 5) for k in (3, 5)]
    shared = [[i, j, i * j - i^2 + 1] for i in (3, 5) for j in (3, 5)]
    matches(P, Q) = length(P) == length(Q) && all(y -> any(x -> x ≈ y, P), Q)
    @test matches(solutions(C[3]), grid)
    @test matches(solutions(H[3] ∩ lines), grid)
    @test matches(solutions(lines ∩ F[3]), grid)

    # The four points on p = 0 are genuine intersections of the lines alone.
    all_points = [grid; shared]
    @test matches(solutions(intersect(lines, H[3]; residual = false)), all_points)
    @test matches(solutions(intersect(lines, F[3]; residual = false)), all_points)
    separate = intersect_witness_sets(lines, H[3])
    @test matches(only.(solutions.(separate)), all_points)
    L = witness_set(System([(x - 3) * (x - 5), (y - 3) * (y - 5)], [x, y, z]); dim = 1)
    @test matches(solutions(L ∩ H[3]), all_points)

    # The same rule applies if the first cut is given by an expression.
    A = System([x * (y - 1)], [x, y, z])
    plane, line = intersect(witness_set(A), x * (z - 1))
    h = x * (x - 2)
    @test !plane.residual && line.residual
    @test matches(solutions(line ∩ h), [[2, 1, 1]])
    @test matches(solutions(intersect(line, h; residual = false)), [[0, 1, 1], [2, 1, 1]])
    @test matches(solutions(sample(line; seed = 42) ∩ h), [[2, 1, 1]])
    opts = (; seed = 17, workers = 1, show_progress = false)
    split = decompose(line; opts...)
    @test only(witness_supersets(split)).residual
    for V in (only(split), only(decompose([line]; opts...)))
        @test V.residual
        @test matches(solutions(intersect(V, h; opts...)), [[2, 1, 1]])
        @test matches(solutions(intersect(V, h; residual = false, opts...)), [[0, 1, 1], [2, 1, 1]])
    end
    @test_throws ArgumentError intersect(plane, h; residual = true)
end

@testset "Curve and hypersurface intersection" begin
    @var x y z
    opts = (; seed = 17, threading = false, show_progress = false)
    q = x^4 + x^2 - y - 1
    h = (z - 3) * (z - 5)
    sphere = x^2 + y^2 + z^2 - 1
    F = System([q, h, sphere], [x, y, z])
    W = witness_set(System([q, h], [x, y, z]); dim = 1, opts...)
    H = witness_set(System([sphere], [x, y, z]); dim = 2, opts...)
    A = intersect(W, H; opts...)
    # The default and explicit method both decompose the combined equations.
    B = intersect(W, H; method = :u_regeneration, opts...)
    @test dim(A) == dim(B) == 0
    @test degree(A) == degree(B) == 16
    @test system(A) == system(B) == F
    @test ndistinct_certified(certification(A)) == 16
    @test distinctness_proven(certification(A))
    @test all(p -> maximum(abs, F(p)) < 1.0e-8, solutions(A))
    @test all(p -> count(q -> maximum(abs, p - q) < 1.0e-8, solutions(B)) == 1, solutions(A))
    @test solutions(intersect(W, H; opts...)) == solutions(A)
    events = Symbol[]
    visible = intersect(W, H; seed = 17, threading = false, progress = e -> push!(events, e.kind))
    @test :paths in events && last(events) === :finish
    @test solutions(visible) == solutions(A)
    @test only.(solutions.(intersect_witness_sets(W, H; opts...))) == solutions(A)
    @test_throws ArgumentError intersect(W, H; method = :unsupported, opts...)

    # The circles have two affine intersections, below the degree bound of four.
    f = x^2 + y^2 - 1
    g = (x - 1)^2 + y^2 - 1
    X = witness_set(System([z - 1, f], [x, y, z]); dim = 1, opts...)
    Y = witness_set(System([g], [x, y, z]); dim = 2, opts...)
    G = System([z - 1, f, g], [x, y, z])
    C = intersect(X, Y; opts...)
    @test degree(C) == 2
    @test system(C) == G
    @test ndistinct_certified(certification(C)) == 2 && distinctness_proven(certification(C))
    @test all(s -> any(p -> p ≈ [0.5, s * sqrt(3) / 2, 1], solutions(C)), (-1, 1))
    @test solutions(C) == solutions(intersect(X, Y; method = :u_regeneration, opts...))
end
