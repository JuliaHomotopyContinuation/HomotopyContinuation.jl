using HomotopyContinuation, HomotopyContinuation.ModelKit, Random, Test

@testset "Monodromy parameter sampler" begin
    base = ComplexF64[1, 2im]
    opts = HomotopyContinuation.MonodromyOptions(graph = :petal, workers = 1, seed = 17)
    for homogeneous in (false, true), stagnant in (0, 3)
        default = HomotopyContinuation.Monodromy._make_petal(2, base, opts, Xoshiro(17), homogeneous, stagnant)
        fixed = HomotopyContinuation.Monodromy._make_petal_with_sampler(2, base, nothing, Xoshiro(17), homogeneous, stagnant)
        @test default.legs == fixed.legs
        @test length(fixed.legs) == (homogeneous ? 2 : 3)
        @test first(fixed.legs)[1] === base
        @test last(fixed.legs)[2] === base
        if !homogeneous
            rng = Xoshiro(17)
            scale = stagnant == 0 ? 1.0 : HomotopyContinuation.Monodromy._STAGNANT_SCALES[stagnant]
            a = HomotopyContinuation.Monodromy._default_param_sampler(rng, base; scale_mult = scale)
            b = HomotopyContinuation.Monodromy._default_param_sampler(rng, base; scale_mult = scale)
            @test fixed.legs == [(base, a), (a, b), (b, base)]
        end
    end
    for sampler in ((rng, p) -> 2p, rng -> 2base, () -> 2base)
        custom = HomotopyContinuation.MonodromyOptions(
            graph = :petal, workers = 1, seed = 17,
            parameter_sampler = sampler
        )
        loop = HomotopyContinuation.Monodromy._make_petal(2, base, custom, Xoshiro(17), false, 1)
        @test loop.legs == [(base, 2base), (2base, 2base), (2base, base)]
    end
end

@testset "Monodromy solution pool" begin
    @var x p
    F = InterpretedSystem(System([x^3 - p], [x], [p]))
    params = ComplexF64[1]
    dc = HomotopyContinuation.DuplicateCache(F)
    for mode in (:kantorovich, :certified)
        pool = HomotopyContinuation.FiberPool(1, params; mode, auto_escalate_arb = false)
        cc = mode === :certified ? HomotopyContinuation.Certification.certify_cache(F) : nothing
        buf = Int[]
        for i in 1:3, repeat in (false, true)
            point = ComplexF64[cispi(2 * (i - 1) / 3)]
            c = HomotopyContinuation.Monodromy._prepare_candidate(
                mode, :mild, false, false, pool.scale,
                pool.scale_init, cc, dc, point, nothing, params
            )
            if mode === :certified
                @test_throws ArgumentError HomotopyContinuation.Monodromy._commit_numerical_candidate!(pool, c, 1, buf)
            end
            status, id, n_arb = HomotopyContinuation.Monodromy._commit_candidate!(pool, c, 1, cc, buf)
            @test status === (repeat ? :duplicate : :new)
            @test id == i
            @test n_arb == 0
        end
        @test length(pool) == 3
        @test length(pool.certs) == (mode === :certified ? 3 : 0)
    end
end

@testset "Numerical pool honors the caller's distance" begin
    @var x p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    params = ComplexF64[1]
    pool = HomotopyContinuation.FiberPool(1, params; mode = :kantorovich, auto_escalate_arb = false)
    comparison = HomotopyContinuation.MonodromyOptions(distance = (a, b) -> abs(a[1]^2 - b[1]^2)).comparison
    dc = HomotopyContinuation.DuplicateCache(F)
    for (point, expected) in ((1, :new), (-1, :duplicate))
        candidate = HomotopyContinuation.Monodromy._prepare_candidate(
            :kantorovich, :mild, false, false,
            pool.scale, pool.scale_init, nothing, dc, ComplexF64[point], nothing, params
        )
        @test HomotopyContinuation.Monodromy._commit_candidate!(pool, candidate, 1, nothing, Int[], comparison) ==
            (expected, 1, 0)
    end
    @test length(pool) == 1
end
