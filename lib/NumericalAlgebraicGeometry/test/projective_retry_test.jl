@testset "Projective membership near the edge of a chart" begin
    # Breiding, Section 5.3. On the second leg the points with a = c = 0
    # belong to the surface. Both seeds left one singular endpoint unresolved.
    @var x[1:4]
    a = sum(x .^ 2)
    b = x[1]^3 + x[2]^3 + 2x[3]^3 + 3x[4]^3
    c = x[1]^4 + 2x[2]^4 + 4x[3]^4 - x[4]^4
    for seed in (1324930416, 2933658319)
        D = nid([a * c, b * c]; seed, workers = 1, progress = false)
        @test degrees(D) == Dict(2 => [4], 1 => [6])
        @test diagnose(D).status in (:ok, :recovered)
        @test all(W -> W.projective && W.coverage !== :partial, components(D))
    end

    # The chart centered on [0,1,1] excludes the start [0,-1,1].
    # Do not discard the start or infer membership from residuals alone.
    @var u v w
    HC = HomotopyContinuationCore
    F = System([u], [u, v, w])
    S = HomotopyContinuationCore.Slices._charted_system(F, ComplexF64[0, 0, 1])
    L = LinearSubspace([0.0 1.0 0.0], [-1.0])
    P = [ComplexF64[0, -1, 1]]
    y = ComplexF64[0, 1, 1]
    @test !NumericalAlgebraicGeometry._ends_at_on_new_chart(S, S, L, P, y, Random.Xoshiro(1), 1)
end
