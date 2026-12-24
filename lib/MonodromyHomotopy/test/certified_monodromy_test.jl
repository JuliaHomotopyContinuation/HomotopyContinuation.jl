@testset "Certified monodromy integration" begin
    @testset "certify_monodromy_group(MonodromyResult)" begin
        @var x y a b
        F_d4 = System([x^2 - a, y^2 - x - b], [x, y], [a, b])
        R_m = monodromy_solve(F_d4; seed = 42, workers = 1)
        @test nsolutions(R_m) == 4
        G_from_R = certify_monodromy_group(R_m; nloops = 5, seed = 42, workers = 1)
        @test G_from_R.certified
        @test group_order(G_from_R) in (BigInt(4), BigInt(8))
        @test group_order(G_from_R) <= BigInt(8)
    end

    @testset "monodromy_decompose! and verify_completeness with certified_tracking" begin
        @var u v
        F_red = System([(u^2 + v^2 - 1) * (v - u^2)], [u, v])
        a_l = 0.37 + 0.11im; b_l = 0.81 - 0.23im; c_l = 0.45 + 0.19im
        L0 = LinearSubspace(ComplexF64[a_l  b_l], ComplexF64[c_l])
        qa = b_l^2 + a_l^2; qb = -2 * a_l * c_l; qc = c_l^2 - b_l^2
        sd1 = sqrt(qb^2 - 4 * qa * qc)
        u1 = (-qb + sd1) / (2 * qa); v1 = (c_l - a_l * u1) / b_l
        u2 = (-qb - sd1) / (2 * qa); v2 = (c_l - a_l * u2) / b_l
        sd2 = sqrt(a_l^2 + 4 * b_l * c_l)
        u3 = (-a_l + sd2) / (2 * b_l); v3 = u3^2
        u4 = (-a_l - sd2) / (2 * b_l); v4 = u4^2
        W0 = [ComplexF64[u1, v1], ComplexF64[u2, v2], ComplexF64[u3, v3], ComplexF64[u4, v4]]
        dec = monodromy_decompose!(
            F_red, copy.(W0), L0;
            certified_tracking = true, workers = 1, seed = 123
        )
        @test length(dec.components) == 2
        @test sort(length.(dec.components)) == [2, 2]
        @test all(dec.verified)
        @test all(s -> s === :heuristic_complete, dec.trace_statuses)

        @var z c1
        F_par = System([z^2 - c1], [z], [c1])
        R_par = monodromy_solve(F_par; seed = 7, workers = 1)
        vc = verify_completeness(R_par; certified_tracking = true, workers = 1)
        @test vc isa CertifiedTraceResult
        @test vc.status === :certified_complete

        @var x1 x2 p1 p2
        F_subbez = System([x1 * x2 - p1, x1^2 + x1 * x2 - 2 * p1 - p2], [x1, x2], [p1, p2])
        R_sb = monodromy_solve(F_subbez; seed = 9, workers = 1)
        @test nsolutions(R_sb) == 2
        vc_sb = verify_completeness(R_sb; certified_tracking = true, workers = 1)
        @test vc_sb.status === :heuristic_complete

        # Exact rational collinear endpoints in monodromy_decompose!
        F_1e16 = System([(u - v) * (u - v - 1 // big(10)^16)], [u, v])
        b0_16 = 100.7 + 37.3im
        L0_16 = LinearSubspace(ComplexF64[1.0 1.0], ComplexF64[b0_16])
        x1_16 = ComplexF64[b0_16 / 2, b0_16 / 2]
        dec_16 = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11
        )
        @test length(dec_16.components) == 1
        @test dec_16.trace_statuses == [:heuristic_complete]

        tight = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11,
            max_loops_no_progress = 0, trace_tol = 1.0e-100
        )
        @test only(tight.trace_errors) >= 1.0e-100
        @test !only(tight.verified)
        @test tight.trace_statuses == [:inconclusive]

        # Bilinear verify_completeness honest verdicts
        F_red_sub = System([x1 * x2 - p1, (x1 - p2) * (x1 - 2 * p2)], [x1, x2], [p1, p2])
        p0_rs = ComplexF64[2.3 + 0.7im, 1.1 - 0.4im]
        starts_rs = [
            ComplexF64[p0_rs[2], p0_rs[1] / p0_rs[2]],
            ComplexF64[2 * p0_rs[2], p0_rs[1] / (2 * p0_rs[2])],
        ]
        R_rs = monodromy_solve(
            F_red_sub, starts_rs, p0_rs;
            max_loops_no_progress = 2, workers = 1, seed = 17
        )
        @test nsolutions(R_rs) == 2
        vc_rs = verify_completeness(R_rs; certified_tracking = true, workers = 1)
        @test vc_rs.status !== :certified_incomplete
        @test vc_rs.status in (:heuristic_complete, :inconclusive)

        R_sb_inc = monodromy_solve(
            F_subbez, [R_sb.solutions[1]], R_sb.parameters;
            expected = 1, workers = 1, seed = 9
        )
        @test nsolutions(R_sb_inc) == 1
        vc_sb_inc = verify_completeness(R_sb_inc; certified_tracking = true, workers = 1)
        @test vc_sb_inc.status === :certified_incomplete
    end

    @testset "FiberPool unresolved certified proof boxes" begin
        @var x
        function box(i, center, radius)
            b = HomotopyContinuationCore.CDisk[HomotopyContinuationCore.CDisk(ComplexF64(center), radius)]
            Certificate(i, true, true, 53, ComplexF64[center], b, b)
        end
        a, b = box(1, -0.5, 0.6), box(2, 0.5, 0.6)
        pool = MonodromyHomotopy.FiberPool(1, ComplexF64[])
        MonodromyHomotopy._insert_pool_point!(pool, a.solution, a, HomotopyContinuationCore.NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0)
        @test first(MonodromyHomotopy._compare_certified!(pool, 1, b, nothing)) == :undecided
        singular = HomotopyContinuationCore.certify_cache(InterpretedSystem(System([x^2], [x])))
        @test first(MonodromyHomotopy._compare_certified!(pool, 1, b, singular)) == :undecided
    end

    @testset "Monodromy custom tracker factorization and precompiled tracker types" begin
        @var x y a b
        F = System([x^2 - a, y^2 - b], [x, y], [a, b])
        H = ParameterHomotopy(F, [1, 1], [4, 9])
        T = typeof(@inferred Tracker(H))
        for opts in (MonodromyOptions(), MonodromyOptions(options = TrackerOptions()))
            fast = @inferred MonodromyHomotopy._monodromy_tracker_options(opts)
            strict = @inferred MonodromyHomotopy._monodromy_strict_options(opts)
            @test typeof(@inferred Tracker(H, fast, false)) === T
            @test typeof(@inferred Tracker(H, strict, false)) === T
        end

        G = System([x^9 - a], [x], [a])
        base = ComplexF64[im]
        starts = [[cis((π / 2 + 2π * k) / 9)] for k in 0:8]
        calls = Threads.Atomic{Int}(0)
        tag = _MonodromyDenseTag(calls)
        M = monodromy_solve(
            G, starts, base; graph = :petal, workers = 2, seed = 41,
            max_loops_no_progress = 1, tracker_options = (; factorization = tag),
            parameter_sampler = (rng, q) -> (1 + 0.05 * rand(rng)) .* q
        )
        @test calls[] > 0
        @test M.statistics.tracked_paths == 27
        @test M.statistics.tracking_failures == 0
        @test ndistinct_certified(certification(M)) == 9
    end
end
