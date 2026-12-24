@testset "Successive hypersurface intersections" begin
    @var x y z
    # v2.24.1 witness_set_test.jl. The first cut gives p*q = 0 and four lines.
    p = x*y - x^2 + 1 - z
    q = x^4 + x^2 - y - 1
    F = [p*q*(x-3)*(x-5), p*q*(y-3)*(y-5), p*(z-3)*(z-5)]
    H = [witness_set(f) for f in F]
    B = intersect(H[1], H[2])
    @test (dim.(B), degree.(B)) == ([2, 1], [6, 4])
    lines = B[2]
    @test !B[1].residual && lines.residual
    @test occursin("residual", sprint(show, MIME"text/plain"(), lines))
    C = vcat([intersect(Hi, H[3]; show_progress = false) for Hi in B]...)
    @test (dim.(C), degree.(C)) == ([2, 1, 0], [2, 8, 8])
    grid = [[i,j,k] for i in (3,5) for j in (3,5) for k in (3,5)]
    shared = [[i,j,i*j-i^2+1] for i in (3,5) for j in (3,5)]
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
    L = witness_set(System([(x-3)*(x-5), (y-3)*(y-5)], [x,y,z]); dim = 1)
    @test matches(solutions(L ∩ H[3]), all_points)

    # The same rule applies if the first cut is given by an expression.
    A = System([x * (y - 1)], [x, y, z])
    plane, line = intersect(witness_set(A), x * (z - 1))
    h = x * (x - 2)
    @test !plane.residual && line.residual
    @test matches(solutions(line ∩ h), [[2,1,1]])
    @test matches(solutions(intersect(line, h; residual = false)), [[0,1,1], [2,1,1]])
    @test matches(solutions(sample(line; seed = 42) ∩ h), [[2,1,1]])
    @test_throws ArgumentError intersect(plane, h; residual = true)
end
