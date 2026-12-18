@testset "Duplicates" begin
    @var x y p
    # zeros 1 ± q of a near pair, plus endpoints of the same zero
    F = System([(x - 1)^2 - p^2, y - 2]; parameters = [p])
    for q in (1e-4, 1e-7, 1e-10)
        xs = [[1 + q + 1e-13, 2.0], [1 - q, 2.0], [1 + q - 1e-13, 2.0]]
        D = duplicates!(F, xs, [q])
        @test D.cluster[1] == D.cluster[3] != D.cluster[2]
        @test isempty(D.unsure) && isempty(D.unconverged)
        @test abs(xs[1][1] - (1 + q)) < 1e-15
    end
    # beyond Float64 resolution: no verdict
    D = duplicates!(F, [[1 + 1e-15, 2.0], [1 - 1e-15, 2.0]], [1e-15])
    @test !isempty(D.unconverged) || !isempty(D.unsure)

    # an endpoint far from any zero is not converged
    G = System([x^2 + y^2 - 5, x * y - 2])
    D = duplicates!(G, [[1.0, 2.0], [2.0, 1.0], [1.5, 1.4]], nothing; refine = 0)
    @test D.unconverged == [3]
    @test nclusters(D) == 3

    # Concrete LU field type in DuplicateCache
    @test isconcretetype(typeof(HomotopyContinuation.DuplicateCache(InterpretedSystem(G)).LU))

    # Multi-decade regular root set: endpoint_weights preserves each coordinate's own scale.
    s1, s2 = 10.0^11, 10.0^(-21)
    F_scale = System([(s1 * x)^2 - 1, (s2 * y)^2 - 1], [x, y])
    pts = [ComplexF64[sx * 1e-11, sy * 1e21] for sx in (-1, 1) for sy in (-1, 1)]
    D_scale = duplicates!(F_scale, deepcopy(pts))
    @test isempty(D_scale.unconverged) && nclusters(D_scale) == 4
end

@testset "Duplicate estimates with cached and additional probe directions" begin
    HC = HomotopyContinuation
    @var x y
    F = System([x^2 - 1, y^2 - 1], [x, y])
    dc = HC.DuplicateCache(InterpretedSystem(F))
    z = ComplexF64[1, -1]
    w = [0.25, 2.0]
    ρ = 2e-4
    for probes in (1, 2, 5)
        est = HC.newton_estimate!(dc, z, nothing, w; probes, ρ)
        δ = [ρ * w[i] * HC.probe_phase(i, probes) for i in eachindex(z)]
        @test dc.y == z + δ
        @test dc.v == z - δ
        @test HC.is_converged(est)
    end
    H, starts = polyhedral_start_system(F; seed = 7)
    tc = HC._ToricCellDupCache(H)
    zt = collect(starts[1])
    for probes in (2, 3)
        HC._toric_cell_newton_estimate!(tc, H, Int(H.cell_of_path[1]), zt, tc.w; probes, ρ)
        δ = [ρ * tc.w[i] * HC.probe_phase(i, probes) for i in eachindex(zt)]
        @test tc.y == zt + δ
        @test tc.v == zt - δ
    end
end
