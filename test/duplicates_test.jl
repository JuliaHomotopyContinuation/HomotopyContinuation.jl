using HomotopyContinuation.HomotopyContinuationCore: endpoint_weights
using HomotopyContinuation.PolyhedralHomotopy: polyhedral_start_system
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
        est = HC.HomotopyContinuationCore.newton_estimate!(dc, z, nothing, w; probes, ρ)
        δ = [ρ * w[i] * HC.HomotopyContinuationCore.probe_phase(i, probes) for i in eachindex(z)]
        @test dc.y == z + δ
        @test dc.v == z - δ
        @test HC.HomotopyContinuationCore.is_converged(est)
    end
    H, starts = polyhedral_start_system(F; seed = 7)
    tc = HC.PolyhedralHomotopy._ToricCellDupCache(H)
    zt = collect(starts[1])
    for probes in (2, 3)
        HC.PolyhedralHomotopy._toric_cell_newton_estimate!(tc, H, Int(H.cell_of_path[1]), zt, tc.w; probes, ρ)
        δ = [ρ * tc.w[i] * HC.HomotopyContinuationCore.probe_phase(i, probes) for i in eachindex(zt)]
        @test tc.y == zt + δ
        @test tc.v == zt - δ
    end
end

@testset "Cluster projections and coordinate scales" begin
    # Both large points are finite, but their real projections overflow.
    h = floatmax(Float64)
    xs = [ComplexF64[x] for x in (h, 1.0, h, nextfloat(1.0), 4.0)]
    @test HomotopyContinuation.HomotopyContinuationCore.clusters(xs, [3, 4, 1, 5, 2]) == [[2, 4]]
    @test isempty(HomotopyContinuation.HomotopyContinuationCore.clusters(xs, [1, 2, 3]))

    # The scaled distance between 1 and 3 equals the strict tolerance.
    # Point 2 connects them. Point 4 is close only without scaling.
    pts = [ComplexF64[x / 128, im] for x in (14, 15, 16, 0)]
    σ = [1 / 1024, 1024.0]
    @test isempty(HomotopyContinuation.HomotopyContinuationCore.clusters(pts, [1, 3]; rtol = 0.125, σ))
    @test HomotopyContinuation.HomotopyContinuationCore.clusters(pts, [4, 3, 1, 2]; rtol = 0.125, σ) == [[1, 2, 3]]

    # Allow sort and group storage, but less than one boxed Float64 per coordinate.
    separated = [fill(ComplexF64(i), 64) for i in 1:256]
    idx = collect(eachindex(separated))
    scales = ones(64)
    @test isempty(HomotopyContinuation.HomotopyContinuationCore.clusters(separated, idx; σ = scales))
    @test (@allocated HomotopyContinuation.HomotopyContinuationCore.clusters(separated, idx; σ = scales)) < 256 * 1024
end

@testset "Duplicate estimates after a small Newton correction" begin
    HC = HomotopyContinuation
    @var x y
    w = ones(2)
    for equations in ([x^2 - 1, y^2 - 1], [x^2 - 1, y^2 - 1, x * y - 1])
        dc = HC.DuplicateCache(InterpretedSystem(System(equations, [x, y])))
        for d in (0.0, 2.0^-42)
            z = ComplexF64[1 + d, 1]
            est = HC.HomotopyContinuationCore.newton_estimate!(dc, z, nothing, w)
            @test HC.HomotopyContinuationCore.is_converged(est)
            @test z == [1, 1]
            # Recompute the final correction with the last factorization.
            HC.Certification.dd_update!(dc, z, nothing)
            @test est.β == HC.HomotopyContinuationCore.wnorm(dc.Δ, w) + 4 * eps() * HC.HomotopyContinuationCore.wnorm(z, w)
        end
    end
end

@testset "Endpoint medians and duplicate groups" begin
    HC = HomotopyContinuation
    for k in (1, 2, 5, 6, 65)
        xs = [ComplexF64[0, i == 1 ? 1e20 : 0, mod(i * 7, 11) + i * im] for i in 1:k]
        # Views use the generic full sort.
        ref = [view(z, :) for z in xs]
        @test endpoint_weights(xs) == endpoint_weights(ref)
        @test HC.HomotopyContinuationCore._median_scale(xs) == HC.HomotopyContinuationCore._median_scale(ref)
    end
    ok = [8, 3, 5, 2, 4, 6, 7]
    @test isempty(HC.HomotopyContinuationCore._conflict_groups(ok, collect(eachindex(ok))))
    @test HC.HomotopyContinuationCore._conflict_groups(ok, [1, 0, 3, 3, 1, 6, 1]) == [[2, 5], [4, 7, 8]]
end
