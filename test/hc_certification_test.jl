module HCCertificationTests
using Test
import HomotopyContinuation
using HomotopyContinuation.HCCompat

@testset "Reuse the public certification cache" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    G = System([x^2 + p], [x], [p])
    @test HomotopyContinuation.CertificationCache === CertificationCache
    @test certification_parameters(nothing) === nothing
    for f in (F, fixed(F))
        cache = CertificationCache(f)
        p0 = [1.0]
        q = certification_parameters(p0)
        p0[1] = 4
        c = certify_solution(f, [1.0], q, cache, 7, false)
        @test is_certified(c) && !is_real(c) && c.index == 7
        @test is_real(certify_solution(f, [-2.0], p0, cache; refine_solution = false))
        @test !is_certified(certify_solution(f, [0.0], [0.0], cache))
        @test c.solution == [1.0]
        @test is_certified(certify_solution(f, [1im], [-1], cache; extended_certificate = true))
        @test !is_real(certify_solution(f, [1 + im], [2im], cache, 2, true))
        xs = [[-2.0], [2.0], [2.0]]
        R = certify(f, xs, p0, cache; threading = true)
        @test ncertified(R) == 3 && ndistinct_certified(R) == 2
        @test distinctness_proven(R)
        @test ncertified(certify(f, xs; cache, target_parameters = p0, batch_size = 1)) == 3
        @test_throws ArgumentError certify_solution(G, [1.0], q, cache)
        @test_throws ArgumentError certify(G, xs, p0, cache)
        @test_throws DimensionMismatch certify_solution(f, [1.0], nothing, cache)
        @test_throws DimensionMismatch certify_solution(f, [1.0, 0.0], q, cache)
        @test_throws ArgumentError certify_solution(f, [1.0], q, cache; level = :none)
    end
    S = System([x^2 - 1], [x])
    cache = CertificationCache(S)
    @test is_certified(certify_solution(S, [1.0], nothing, cache))
    @test ncertified(certify(S, [1.0], nothing, cache)) == 1
    # A cached square proof must never certify a different or inconsistent system.
    T = System([x - 1, x - 2], [x])
    @test !is_certified(certify_solution(T, [1.0], nothing, CertificationCache(T)))
    @test_throws ArgumentError certify_solution(T, [1.0], nothing, cache)
end

@testset "Incremental certification resolves collisions" begin
    @var x p
    # Equal norms collide in a radial index. Nearby roots can share a spatial
    # bucket. Exercise both cases without replacing any search data.
    for (F, a, b) in (
            (System([x^2 - p], [x], [p]), 1.0, -1.0),
            (System([(x - p) * (x - p - 2.0^-18)], [x], [p]), 1.0, 1.0 + 2.0^-18),
        )
        d = DistinctCertifiedSolutions(F, [1.0])
        for (i, t) in enumerate((a, b, b, a))
            added, status, id, _ = add_solution!(d, [t], i)
            @test added == (i <= 2)
            @test status == (i <= 2 ? :certified_distinct : :duplicate)
            @test id == (t == a ? 1 : 2)
        end
        @test distinctness_proven(d)
        @test only.(solutions(d)) == [a, b]
        @test stats(d) == (
            processed = 4, certified_distinct = 2,
            duplicates = 2, not_certified = 0,
        )
    end
end

@testset "Check the root independently of a singular path label" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    record(t) = PathResult(
        1, :singular, ComplexF64[t], 0, HomotopyContinuation.PathResult[],
        :none, :singular, 2, 0, nothing
    )
    r = record(1)
    @test is_singular(r)
    C = certify(F, r, [1.0])
    @test ncertified(C) == 1
    M = monodromy_solve(
        F, solution(r), [1.0]; duplicate_check = :certified,
        target_solutions_count = 2, seed = 41, threading = false
    )
    @test is_success(M)
    @test ncertified_distinct(M) == 2
    @test sort(real.(only.(solutions(M)))) ≈ [-1, 1]
    @test ndiscarded_uncertified(M) == 0
    @test ncertified(certify(F, M, CertificationCache(F))) == 2
    @test r.winding == 2
    @test ncertified(certify(F, record(0), [0.0])) == 0
end
end
