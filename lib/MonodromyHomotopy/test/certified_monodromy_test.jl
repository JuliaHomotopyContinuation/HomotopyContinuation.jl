@testset "Certified monodromy integration" begin
    @testset "certify_monodromy_group(MonodromyResult)" begin
        @var x y a b
        F_d4 = System([x^2 - a, y^2 - x - b], [x, y], [a, b])
        # 4. MonodromyResult overload `certify_monodromy_group(R)`
        R_m = monodromy_solve(F_d4; seed = 42, workers = 1)
        @test nsolutions(R_m) == 4
        G_from_R = certify_monodromy_group(R_m; nloops = 5, seed = 42, workers = 1)
        @test G_from_R.certified
        @test group_order(G_from_R) in (BigInt(4), BigInt(8))
        @test group_order(G_from_R) <= BigInt(8)
    end

    @testset "monodromy_decompose! and verify_completeness with certified_tracking" begin
        # 2. Reducible curve (x^2 + y^2 - 1) * (y - x^2) = 0 (deg 4 = circle deg 2 + parabola deg 2)
        #    Complete 4-root witness set -> monodromy_decompose!(...; certified_tracking = true)
        #    MUST find 2 components of size 2, each with honest status `:heuristic_complete` (NEVER `:certified_complete`!)
        @var u v
        F_red = System([(u^2 + v^2 - 1) * (v - u^2)], [u, v])
        a_l = 0.37 + 0.11im; b_l = 0.81 - 0.23im; c_l = 0.45 + 0.19im
        L0 = LinearSubspace(ComplexF64[a_l  b_l], ComplexF64[c_l])
        # Exact 4 witness points on L0:
        # 1) Circle u^2 + v^2 = 1 with v = (c_l - a_l*u)/b_l:
        #    (b_l^2 + a_l^2)*u^2 - 2*a_l*c_l*u + (c_l^2 - b_l^2) = 0
        qa = b_l^2 + a_l^2; qb = -2 * a_l * c_l; qc = c_l^2 - b_l^2
        sd1 = sqrt(qb^2 - 4 * qa * qc)
        u1 = (-qb + sd1) / (2 * qa); v1 = (c_l - a_l * u1) / b_l
        u2 = (-qb - sd1) / (2 * qa); v2 = (c_l - a_l * u2) / b_l
        # 2) Parabola v = u^2 with b_l*u^2 + a_l*u - c_l = 0:
        sd2 = sqrt(a_l^2 + 4 * b_l * c_l)
        u3 = (-a_l + sd2) / (2 * b_l); v3 = u3^2
        u4 = (-a_l - sd2) / (2 * b_l); v4 = u4^2
        W0 = [ComplexF64[u1, v1], ComplexF64[u2, v2], ComplexF64[u3, v3], ComplexF64[u4, v4]]
        @test length(W0) == 4
        # Sub-test: 1 point from circle alone -> :certified_incomplete!
        tr_sub1 = certify_parallel_trace(F_red, W0[1:1], L0)
        @test tr_sub1.status === :certified_incomplete
        # Full certified decomposition
        dec = monodromy_decompose!(
            F_red, copy.(W0), L0;
            certified_tracking = true, workers = 1, seed = 123
        )
        @test length(dec.components) == 2
        @test sort(length.(dec.components)) == [2, 2]
        @test all(dec.verified)
        @test all(s -> s === :heuristic_complete, dec.trace_statuses)

        # 3. verify_completeness(R; certified_tracking = true) honest verdicts
        @var z c1
        F_par = System([z^2 - c1], [z], [c1])
        R_par = monodromy_solve(F_par; seed = 7, workers = 1)
        vc = verify_completeness(R_par; certified_tracking = true, workers = 1)
        @test vc isa CertifiedTraceResult
        @test vc.status === :certified_complete # saturates Bézout bound 2!

        # Non-Bézout-saturating parameterized system (degree 2 < Bézout 4):
        @var x1 x2 p1 p2
        F_subbez = System([x1 * x2 - p1, x1^2 + x1 * x2 - 2 * p1 - p2], [x1, x2], [p1, p2])
        R_sb = monodromy_solve(F_subbez; seed = 9, workers = 1)
        @test nsolutions(R_sb) == 2
        vc_sb = verify_completeness(R_sb; certified_tracking = true, workers = 1)
        @test vc_sb.status === :heuristic_complete # NEVER overclaims :certified_complete!
    end

    @testset "Certified monodromy review regressions" begin
        # Item 2A: Exact rational collinear endpoints in certify_parallel_trace & monodromy_decompose!
        # Two parallel lines separated by 10^-16 -> tracker escalates to 128+ bit Arb;
        # {x1} alone IS a complete degree-1 line component, so Δ_slope == 0 identically!
        @var u v
        F_1e16 = System([(u - v) * (u - v - 1 // big(10)^16)], [u, v])
        b0_16 = 100.7 + 37.3im
        L0_16 = LinearSubspace(ComplexF64[1.0 1.0], ComplexF64[b0_16])
        x1_16 = ComplexF64[b0_16 / 2, b0_16 / 2]
        tr_16 = certify_parallel_trace(F_1e16, [x1_16], L0_16; workers = 1)
        @test tr_16.status === :heuristic_complete
        @test tr_16.defect_lower_bound == 0.0
        dec_16 = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11
        )
        @test length(dec_16.components) == 1
        @test dec_16.trace_statuses == [:heuristic_complete]

        # A defect interval that includes zero can still exceed the tolerance.
        tight = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11,
            max_loops_no_progress = 0, trace_tol = 1.0e-100
        )
        @test only(tight.trace_errors) >= 1.0e-100
        @test !only(tight.verified)
        @test tight.trace_statuses == [:inconclusive]

        # Item 2B: Bilinear verify_completeness never claims false :certified_incomplete from incomplete Y_aux,
        # and DOES return :certified_incomplete when exhibiting a genuine certified missing root of F!
        @var x1 x2 p1 p2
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

        # Genuine missing root on irreducible non-Bézout system -> exhibits & certifies missing root!
        F_subbez_2 = System([x1 * x2 - p1, x1^2 + x1 * x2 - 2 * p1 - p2], [x1, x2], [p1, p2])
        R_sb_full = monodromy_solve(F_subbez_2; seed = 9, workers = 1)
        @test nsolutions(R_sb_full) == 2
        R_sb_inc = monodromy_solve(
            F_subbez_2, [R_sb_full.solutions[1]], R_sb_full.parameters;
            expected = 1, workers = 1, seed = 9
        )
        @test nsolutions(R_sb_inc) == 1
        vc_sb_inc = verify_completeness(R_sb_inc; certified_tracking = true, workers = 1)
        @test vc_sb_inc.status === :certified_incomplete
    end
end
