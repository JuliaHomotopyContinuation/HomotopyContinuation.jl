using HomotopyContinuationCore: set_scale!
@testset "tracker" begin
    @var x y a b
    F = System([x^2 + y^2 - a, x * y - b], [x, y], [a, b])
    p, q = ComplexF64[5, 2], ComplexF64[3 + 1im, -1 + 0.5im]
    S = [ComplexF64[1, 2], ComplexF64[2, 1], ComplexF64[-1, -2], ComplexF64[-2, -1]]
    @testset "$mode" for mode in (InterpretedSystem,)
        T = Tracker(ParameterHomotopy(mode(F), p, q))
        rs = [track(T, s) for s in S]
        @test all(is_success, rs)
        @test all(r -> norm(F(r.x, q)) < 1.0e-12, rs)
        # four distinct endpoints: no path jumping
        @test length(unique(r -> round.(r.x, digits = 8), rs)) == 4
        @test all(r -> r.factorizations > 0 && r.accepted_steps > 0, rs)
    end
    @testset "Taylor coefficients of the path" begin
        # x(t) = √(a(t)), y(t) = √(b(t)) with a, b linear in t: closed-form series
        # √(a₀ + s a′) = √a₀ (1 + r/2 − r²/8 + r³/16 − …), r = s a′/a₀
        G = System([x^2 - a, y^2 - b], [x, y], [a, b])
        p₀, p₁ = ComplexF64[2 + 1im, -1 + 3im], ComplexF64[5 - 2im, 1 + 1im]
        x₀ = sqrt.(p₀)
        r = (p₁ .- p₀) ./ p₀
        expected = [x₀ .* r ./ 2, -x₀ .* r .^ 2 ./ 8, x₀ .* r .^ 3 ./ 16]
        @testset "$mode" for mode in (InterpretedSystem,)
            T = Tracker(
                ParameterHomotopy(mode(G), p₀, p₁);
                options = TrackerOptions(predictor_order = 3)
            )
            P = HomotopyContinuationCore.path_series(T, x₀, 1.0)
            for k in 1:3
                @test P.X[k + 1, :] ≈ expected[k] rtol = 1.0e-12
            end
        end
    end
    @testset "Padé(2,1) is exact on a simple pole" begin
        # x(t) = 1 / (a(t)) with a linear in t: x₀ + h x₁ + h² x₂ / (1 − h x₃/x₂) = x(t + h)
        G = System([a * x - 1, y - b], [x, y], [a, b])
        p₀, p₁ = ComplexF64[2 + 1im, 1], ComplexF64[-1 + 0.5im, 2]
        T = Tracker(ParameterHomotopy(InterpretedSystem(G), p₀, p₁))
        x₀ = ComplexF64[1 / p₀[1], 1]
        # h close to the radius of convergence |p₀₁|/|p₁₁ − p₀₁| ≈ 0.74 of the Taylor
        # series, where Taylor-3 is far off but Padé(2,1) stays exact
        h = 0.6
        P = HomotopyContinuationCore.path_series(T, x₀, 1.0; h)
        @test P.x̂[1] ≈ 1 / (p₀[1] + h * (p₁[1] - p₀[1])) rtol = 1.0e-12
        @test P.x̂[2] ≈ 1 + h rtol = 1.0e-12
        # trust region: the pole of x(t) = 1/a(t) is at distance |p₀₁| / |p₁₁ − p₀₁| in t
        @test P.τ ≈ abs(p₀[1]) / abs(p₁[1] - p₀[1]) rtol = 1.0e-12
    end
    @testset "trust region skips a coordinate with subnormal coefficients" begin
        # a coordinate converging to 0 (x₁ = 4e-320, x₂ = 0): λ² underflows, the
        # negligibility test sees 0/0; it must skip the coordinate, not give τ = 0
        X = zeros(ComplexF64, 4, 2) # rows x, x₁, x₂, x₃
        X[2:4, 1] .= [1.0, 0.5, 0.25] # τ = 2 from the first coordinate
        X[2:4, 2] .= [4.3e-320, 0.0, 1.2e-318]
        @test HomotopyContinuationCore.pole_distance(X, ones(2)) == 2
        # Exploding high-order cancelled term (|x₂| > |x₁|) must NEVER be skipped as NO_POLE,
        # while tiny linear-path perturbation (|x₂| ≪ |x₁|) stays skipped.
        X_exp = zeros(ComplexF64, 4, 1)
        X_exp[2:4, 1] .= [1.67e7, 2.03e27, 4.46e48]
        @test HomotopyContinuationCore.pole_distance(X_exp, [1.5e7]) ≈ 2.03e27 / 4.46e48 rtol = 1.0e-12
        X_lin = zeros(ComplexF64, 4, 1)
        X_lin[2:4, 1] .= [1.54e7, 1.48e-3, 29.95]
        @test HomotopyContinuationCore.pole_distance(X_lin, [1.8e5]) == HomotopyContinuationCore.NO_POLE
    end
    @testset "path that moves within 1e-30 of the target" begin
        # x = 1/a, a from 1 to 1e-30: x reaches 1e30 only in the last 1e-30 of t, far
        # below the resolution of t near 1 (eps/2); the tracker steps in r = 1 - t
        G = System([a * x - 1, y - b], [x, y], [a, b])
        H = ParameterHomotopy(InterpretedSystem(G), ComplexF64[1, 1], ComplexF64[1.0e-30, 2])
        r = track(Tracker(H), ComplexF64[1, 1])
        @test is_success(r)
        @test r.x[1] ≈ 1.0e30 rtol = 1.0e-10
    end
    @testset "path that moves within 1e-20 of the start" begin
        G = System([x^2 - 1 - 1.0e20 * a], [x], [a])
        T = Tracker(ParameterHomotopy(InterpretedSystem(G), [0.0], [1.0]))
        for s in (-1.0, 1.0)
            r = track(T, [s]; to = 0.2)
            @test is_success(r)
            @test only(r.x) ≈ s * sqrt(1 + 0.8e20) rtol = 1.0e-10
        end
    end
    @testset "parameters below Float64 resolution" begin
        # x = 1e30 (c - 1), c from 2 to 1: at r = 1e-30 the zero is x = 1, but c = 1 + 1e-30
        # rounds to 1 in Float64 (x = 0). The double-double residual gets c to its own precision.
        @var u c
        G = InterpretedSystem(System([u - 1.0e30 * (c - 1)], [u], [c]))
        for path in (:linear, :geometric)
            H = ParameterHomotopy(G, ComplexF64[2], ComplexF64[1]; path)
            r = track(
                Tracker(H; options = TrackerOptions(residual = :double_double)),
                ComplexF64[1.0e30]; to = 1.0e-30
            )
            @test is_success(r)
            @test r.x[1] ≈ (path === :linear ? 1 : log(2)) rtol = 1.0e-6
        end
    end
    @testset "double-double residual" begin
        # Wilkinson's polynomial of degree 20 in monomial form: near x = 15 the Float64
        # residual has rounding error far above the Newton tolerance
        @var z c
        W = System([expand(prod(z - j for j in 1:20)) - c], [z], [c])
        H = ParameterHomotopy(InterpretedSystem(W), ComplexF64[0], ComplexF64[1.0e-3im])
        r64 = track(
            Tracker(
                H; options = TrackerOptions(
                    residual = :float64,
                    max_precision = :float64
                )
            ), ComplexF64[15]
        )
        # the stall raises the precision of the whole corrector (residual included)
        rup = track(Tracker(H; options = TrackerOptions(residual = :float64)), ComplexF64[15])
        rdd = track(Tracker(H; options = TrackerOptions(residual = :double_double)), ComplexF64[15])
        rad = track(Tracker(H; options = TrackerOptions(residual = :adaptive)), ComplexF64[15])
        @test !is_success(r64)
        @test is_success(rup)
        @test rup.accuracy < 1.0e-12
        @test is_success(rdd)
        @test rdd.accuracy < 1.0e-12
        @test is_success(rad)
        @test rad.accuracy < 1.0e-12
    end
    @testset "start coordinate that is numerically zero" begin
        # x(x − 1) = a, y² = b with a₀ = 0: the start x₀ = 1e-32 is a rounded 0 (as in
        # katsura). Its own size is no scale for it; the start set gives one.
        @var u v α β
        G₀ = System([u * (u - 1) - α, v^2 - β], [u, v], [α, β])
        q₀, q₁ = ComplexF64[0, 2 + 1im], ComplexF64[0.3 - 0.2im, 1 - 1im]
        y₀ = sqrt(q₀[2])
        S₀ = [ComplexF64[1.0e-32, y₀], ComplexF64[1.0e-32, -y₀], ComplexF64[1, y₀], ComplexF64[1, -y₀]]
        T₀ = set_scale!(Tracker(ParameterHomotopy(InterpretedSystem(G₀), q₀, q₁)), S₀)
        rs₀ = [track(T₀, s) for s in S₀]
        @test all(is_success, rs₀)
        @test all(r -> abs(r.x[1] * (r.x[1] - 1) - q₁[1]) < 1.0e-12, rs₀)
    end
    @testset "predictor_order = $K" for K in 1:3
        T = Tracker(
            ParameterHomotopy(InterpretedSystem(F), p, q);
            options = TrackerOptions(predictor = :taylor, predictor_order = K, trust_region = K == 3)
        )
        rs = [track(T, s) for s in S]
        @test all(is_success, rs)
        @test length(unique(r -> round.(r.x, digits = 8), rs)) == 4
    end
    @testset "invariant under row and column scaling, floor = $floor" for floor in
        (:path_max, :start_set)
        # G(u, v) = c .* F(d₁ u, d₂ v): same paths in scaled coordinates
        c, d = [1.0e5, 1.0e-2], [1.0e4, 1.0e-3]
        G = System(c .* subs(F.expressions, [x, y] => d .* [x, y]), [x, y], [a, b])
        options = TrackerOptions(; floor)
        T = set_scale!(Tracker(ParameterHomotopy(InterpretedSystem(F), p, q); options), S)
        Tg = set_scale!(
            Tracker(ParameterHomotopy(InterpretedSystem(G), p, q); options),
            [s ./ d for s in S]
        )
        for s in S
            r, rg = track(T, s), track(Tg, s ./ d)
            @test is_success(rg)
            @test (rg.accepted_steps, rg.rejected_steps) == (r.accepted_steps, r.rejected_steps)
            @test d .* rg.x ≈ r.x rtol = 1.0e-10
        end
    end
    @testset "chords of remaining time" begin
        T = Tracker(ParameterHomotopy(InterpretedSystem(F), p, q))
        before = track(T, S[1])
        for s in S
            full = track(T, s)
            # 1 → 0.3 → 0 ends where 1 → 0 ends
            a = track(T, s; to = 0.3)
            @test is_success(a) && a.t == 1.0
            @test norm(F(a.x, q .+ 0.3 .* (p .- q))) < 1.0e-12
            b = track(T, a.x; from = 0.3, to = 0.0)
            @test is_success(b)
            @test b.x ≈ full.x rtol = 1.0e-10
            # a loop of radius 0.3 around c = 0 (no branch point inside): back at the start
            y = a.x
            for k in 1:6
                y = track(T, y; from = 0.3 * cis(π * (k - 1) / 3), to = 0.3 * cis(π * k / 3)).x
            end
            @test y ≈ a.x rtol = 1.0e-10
        end
        # the default line is restored after a chord
        after = track(T, S[1])
        @test (after.accepted_steps, after.rejected_steps, after.x) ==
            (before.accepted_steps, before.rejected_steps, before.x)
        @test_throws ArgumentError track(T, S[1]; from = 0.5, to = 0.5)
    end
    @testset "resuming a chord preserves both clocks and the next step" begin
        @var z u
        G = InterpretedSystem(System([z^2 - u], [z], [u]))
        for (path, ca, cb, h) in (
                (:linear, 1, 0.25im, 1.0e-20),
                (:geometric, 0.75, 0.25im, 0.05),
            )
            H = ParameterHomotopy(G, [1.0], [2.0]; path)
            s = sqrt.(HomotopyContinuationCore.parameters_at(H, ca))
            T = Tracker(H; options = TrackerOptions(initial_step = h))
            replay = track(T, s; from = ca, to = cb)
            @test is_success(replay)
            HomotopyContinuationCore.set_segment!(T.seg, H, ca, cb)
            prefix = HomotopyContinuationCore.track_line(T, s, 1, Val(true))
            @test prefix isa HomotopyContinuationCore.TrackState
            if path === :linear
                @test prefix.start_clock && prefix.r == 1 && 0 < prefix.t < eps()
            end
            # Another tracker shares the immutable H on a different chord during the pause.
            T2 = Tracker(H)
            HomotopyContinuationCore.set_segment!(T2.seg, H, 0.5im, 0.25)
            HomotopyContinuationCore.set_remaining!(T2.seg, H, 0.8)
            resumed = HomotopyContinuationCore.drive_line(T, prefix, T.options.max_steps, Val(false))
            @test all(f -> isequal(getfield(resumed, f), getfield(replay, f)), fieldnames(TrackerResult))
        end
    end
    @testset "lazy extended buffers" begin
        H = ParameterHomotopy(InterpretedSystem(F), p, q)
        T = Tracker(H)
        @test T.dd_res[] === nothing && T.dd_buf[] === nothing && T.qd_buf[] === nothing
        r = track(T, S[1]; to = 0.2)
        @test is_success(r)
        # Pure Float64 path to boundary + final DD residual only allocates dd_res, not n×n dd_buf/qd_buf
        @test T.dd_res[] !== nothing && T.dd_buf[] === nothing && T.qd_buf[] === nothing
    end
    @testset "transient near-pole pinch and tight cluster" begin
        # Path x(p) = 1 / ((p - 0.5)^2 + 1e-12) peaks at |x| = 1e12 at p = 0.5, returns to 4 at p = 0.
        @var z c
        Gp = InterpretedSystem(System([((c - 0.5)^2 + 1.0e-12) * z - 1], [z], [c]))
        Hp = ParameterHomotopy(Gp, ComplexF64[1.0], ComplexF64[0.0])
        Tp = Tracker(Hp)
        rp = track(Tp, ComplexF64[1 / (0.25 + 1.0e-12)])
        @test is_success(rp)
        @test abs(rp.x[1] - 4.0) < 1.0e-10

        # Tight regular cluster near 1: (w - 1)^3 - 1e-30 = 0 -> 1 + 1e-10 ω_k.
        @var w
        Gc = InterpretedSystem(System([(w - 1)^3 - c], [w], [c]))
        Hc = ParameterHomotopy(Gc, ComplexF64[1.0], ComplexF64[1.0e-30])
        Tc = Tracker(Hc)
        sc = [ComplexF64[1.0 + cis(2π * k / 3)] for k in 0:2]
        rc = [track(Tc, s) for s in sc]
        @test all(is_success, rc)
        @test all(k -> abs(rc[k].x[1] - (1.0 + 1.0e-10 * cis(2π * (k - 1) / 3))) < 1.0e-12, 1:3)
    end
    @testset "native extended state, hysteresis de-escalation, and extended derivatives" begin
        # 1. Native DD state retains >53-bit accuracy below eps(15.0) on Wilkinson-20
        @var u c
        W20 = InterpretedSystem(System([expand(prod(u - j for j in 1:20)) - c], [u], [c]))
        Hw = ParameterHomotopy(W20, ComplexF64[0.0], ComplexF64[1.0e-6])
        Tw = Tracker(Hw; options = TrackerOptions(residual = :float64))
        rw = track(Tw, ComplexF64[15.0])
        @test is_success(rw)
        @test Tw.rung[] == HomotopyContinuationCore.DOUBLE_DOUBLE
        @test Tw.dd_buf[] !== nothing
        res_dd = zeros(ComplexDF64, 1)
        res_f64 = zeros(ComplexDF64, 1)
        ModelKit.evaluate!(res_dd, W20, Tw.dd_buf[].x, ComplexDF64[1.0e-6])
        ModelKit.evaluate!(res_f64, W20, ComplexDF64.(rw.x), ComplexDF64[1.0e-6])
        # Native DD state achieves ~30-digit relative residual (<< Float64 truncation residual 1e-6)
        @test Float64(abs(res_dd[1])) < 1.0e-6 * 0.5 && Float64(abs(res_dd[1])) / 15.0^20 < 1.0e-29
        @test Float64(abs(res_dd[1])) < Float64(abs(res_f64[1]))

        # 2. Hysteresis precision de-escalation: DD peak (1e30 cancellation at c=0.5) escalates
        #    to DOUBLE_DOUBLE and steps cleanly back down to F64_DD_RESIDUAL by c = 0.
        @var z w
        F_dd = InterpretedSystem(
            System(
                [
                    ((c - 0.5)^2 + 1.0e-10) * z - 1,
                    w^3 - 3 * w^2 * z + 3 * w * z^2 - z^3 - 1,
                ], [z, w], [c]
            )
        )
        H_dd = ParameterHomotopy(F_dd, ComplexF64[1.0], ComplexF64[0.0])
        z0 = 1 / (0.25 + 1.0e-10)
        T_dd = Tracker(H_dd)
        r_dd = track(T_dd, ComplexF64[z0, z0 + 1])
        @test is_success(r_dd)
        @test T_dd.dd_buf[] !== nothing
        @test T_dd.rung[] == HomotopyContinuationCore.F64_DD_RESIDUAL
        @test norm(r_dd.x - [z0, z0 + 1]) < 1.0e-12

        # 3. Hysteresis de-escalation from QUAD_DOUBLE: degree-6 peak (1e36 cancellation at c=0.5)
        #    escalates all the way to QUAD_DOUBLE and de-escalates after exiting the peak.
        F_qd = InterpretedSystem(
            System(
                [
                    ((c - 0.5)^2 + 1.0e-6) * z - 1,
                    expand((w - z)^6 - 1),
                ], [z, w], [c]
            )
        )
        H_qd = ParameterHomotopy(F_qd, ComplexF64[1.0], ComplexF64[0.0])
        z0q = 1 / (0.25 + 1.0e-6)
        T_qd = Tracker(H_qd)
        r_qd = track(T_qd, ComplexF64[z0q, z0q + 1])
        @test is_success(r_qd)
        @test T_qd.qd_buf[] !== nothing
        @test T_qd.rung[] < HomotopyContinuationCore.QUAD_DOUBLE
        @test norm(r_qd.x - [z0q, z0q + 1]) < 1.0e-12

        # 4. Extended op_expm1 preserves full DD/QD precision for tiny complex arguments
        for E in (ComplexDF64, HomotopyContinuationCore.ComplexQD)
            w_tiny = convert(E, 1.0e-30 + 2.0e-30im)
            expected = w_tiny + (w_tiny * w_tiny) / 2
            got = ModelKit.op_expm1(w_tiny)
            @test Float64(abs(got - expected)) ≤ 1.0e-28 * Float64(abs(w_tiny))
        end

        # 5. refine_with_derivative! auto-upgrades to DD when Float64 LU is singular (κ ≈ 4e20)
        #    and also preserves an active DD rung without truncating to Float64.
        #    Pass d = 1e-20 as a parameter so SymEngine does not constant-fold 1 + 1e-20 -> 1.
        @var v d
        u_star = 1.25 + 0.5 * c
        v_star = 0.75 + 0.25 * c
        F_sing = InterpretedSystem(
            System(
                [
                    (u - u_star) + (v - v_star),
                    (u - u_star) + (1 + (c - 0.5)^2 + d) * (v - v_star) + (u - u_star)^2,
                ], [u, v], [c, d]
            )
        )
        H_sing = ParameterHomotopy(F_sing, ComplexF64[1.0, 1.0e-20], ComplexF64[0.0, 1.0e-20])
        T_sing = Tracker(H_sing)
        L_sing = HomotopyContinuationCore.refine_with_derivative!(T_sing, ComplexF64[1.5, 0.875], 0.5)
        @test L_sing !== nothing
        @test norm(L_sing[1] - [1.5, 0.875]) < 1.0e-14
        @test norm(L_sing[2] - [0.5, 0.25]) < 1.0e-12

        # Active DD rung on non-dyadic point (Float64 has a noisy ~4e-16 pivot instead of 1e-20)
        u_nd = 1.2 + 0.3 * c
        v_nd = 0.8 + 0.2 * c
        F_nd = InterpretedSystem(
            System(
                [
                    (u - u_nd) + (v - v_nd),
                    (u - u_nd) + (1 + (c - 0.5)^2 + d) * (v - v_nd) + (u - u_nd)^2,
                ], [u, v], [c, d]
            )
        )
        T_nd = Tracker(ParameterHomotopy(F_nd, ComplexF64[1.0, 1.0e-20], ComplexF64[0.0, 1.0e-20]))
        T_nd.rung[] = HomotopyContinuationCore.DOUBLE_DOUBLE
        L_nd = HomotopyContinuationCore.refine_with_derivative!(T_nd, ComplexF64[1.35, 0.9], 0.5)
        @test L_nd !== nothing
        @test norm(L_nd[1] - [1.35, 0.9]) < 1.0e-14
        @test norm(L_nd[2] - [0.3, 0.2]) < 1.0e-12

        # 6. Cancellation-free complex-c derivatives at |c| = 1e-14 on :linear & :geometric
        #    homotopies (the old (c + 1, c) chord lost >= 14 digits at |c| = 1e-14).
        F_lin_c = InterpretedSystem(System([u^2 - (1 + c)], [u], [c]))
        H_lin_c = ParameterHomotopy(F_lin_c, ComplexF64[1.0], ComplexF64[0.0]; path = :linear)
        c_tiny = 1.0e-14 * cis(π / 3)
        c_dd = ComplexDF64(c_tiny)
        u_ex_dd = sqrt(one(ComplexDF64) + c_dd)
        du_ex_dd = inv(2 * u_ex_dd)
        c_du_ex_dd = c_dd * du_ex_dd
        T_lc = Tracker(H_lin_c)
        L_lc_f64 = HomotopyContinuationCore.refine_with_derivative!(
            T_lc, ComplexF64[ComplexF64(u_ex_dd)], c_tiny;
            rung = HomotopyContinuationCore.F64_DD_RESIDUAL
        )
        @test L_lc_f64 !== nothing
        @test abs(L_lc_f64[2][1] - ComplexF64(du_ex_dd)) < 1.0e-14
        L_lc_dd = HomotopyContinuationCore.refine_with_derivative_dd!(
            T_lc, ComplexF64[ComplexF64(u_ex_dd)], c_tiny;
            rung = HomotopyContinuationCore.DOUBLE_DOUBLE
        )
        @test L_lc_dd !== nothing
        @test Float64(abs(L_lc_dd[3][1] - du_ex_dd)) < 1.0e-28
        S_lc_dd = HomotopyContinuationCore.scaled_derivative_dd!(
            T_lc, ComplexF64[ComplexF64(u_ex_dd)], c_tiny;
            rung = HomotopyContinuationCore.DOUBLE_DOUBLE
        )
        @test S_lc_dd !== nothing
        @test Float64(abs(S_lc_dd[3][1] - c_du_ex_dd)) < 1.0e-28 * abs(c_tiny)
        # Zero-extra-LU reuse path immediately after tracking a chord to c_tiny
        c_prev = 1.0e-14 * cis(π / 6)
        r_lc = track(T_lc, ComplexF64[sqrt(1 + c_prev)]; from = c_prev, to = c_tiny)
        @test is_success(r_lc)
        S_lc_reuse = HomotopyContinuationCore.scaled_derivative_dd!(
            T_lc, r_lc.x, c_tiny;
            rung = max(HomotopyContinuationCore.F64_DD_RESIDUAL, T_lc.rung[]), reuse_lu = true
        )
        @test S_lc_reuse !== nothing
        @test Float64(abs(S_lc_reuse[3][1] - c_du_ex_dd)) < 1.0e-13 * abs(c_tiny)

        # Geometric homotopy: u^2 - p = 0, p0 = 2, q = 1 => u(c) = 2^(c/2), du/dc = (ln 2 / 2) * 2^(c/2)
        F_geo_c = InterpretedSystem(System([u^2 - c], [u], [c]))
        H_geo_c = ParameterHomotopy(F_geo_c, ComplexF64[2.0], ComplexF64[1.0]; path = :geometric)
        c_gtiny = 1.0e-14 * cis(2π / 5)
        c_gdd = ComplexDF64(c_gtiny)
        ln2_dd = ModelKit.op_log(ComplexDF64(2.0))
        ug_dd = ModelKit.op_exp((c_gdd * ln2_dd) / 2)
        dug_dd = (ln2_dd / 2) * ug_dd
        T_gc = Tracker(H_geo_c)
        L_gc_f64 = HomotopyContinuationCore.refine_with_derivative!(
            T_gc, ComplexF64[ComplexF64(ug_dd)], c_gtiny;
            rung = HomotopyContinuationCore.F64_DD_RESIDUAL
        )
        @test L_gc_f64 !== nothing
        @test abs(L_gc_f64[2][1] - ComplexF64(dug_dd)) < 1.0e-14
        L_gc_dd = HomotopyContinuationCore.refine_with_derivative_dd!(
            T_gc, ComplexF64[ComplexF64(ug_dd)], c_gtiny;
            rung = HomotopyContinuationCore.DOUBLE_DOUBLE
        )
        @test L_gc_dd !== nothing
        @test Float64(abs(L_gc_dd[3][1] - dug_dd)) < 1.0e-28
        S_gc_dd = HomotopyContinuationCore.scaled_derivative_dd!(
            T_gc, ComplexF64[ComplexF64(ug_dd)], c_gtiny;
            rung = HomotopyContinuationCore.DOUBLE_DOUBLE
        )
        @test S_gc_dd !== nothing
        @test Float64(abs(S_gc_dd[3][1] - c_gdd * dug_dd)) < 1.0e-28 * abs(c_gtiny)
    end
    @testset "Rule A escalation gate and QD mixed-Taylor guard" begin
        @var u v c d
        # Moving quartic path with exact dyadic coefficients (so Float64/DD/QD agree identically)
        # while the 3rd-order predictor has genuine O(h^4) error at every step.
        u_path = 1.0 + 0.5 * c + 0.25 * c^4
        v_path = 0.75 + 0.25 * c - 0.125 * c^4
        eval_uv(cv) = ComplexF64[1.0 + 0.5 * cv + 0.25 * cv^4, 0.75 + 0.25 * cv - 0.125 * cv^4]

        # 1. Abrupt κ jump from ~4e2 to singular/1e15+ in one step (previously hit same-step
        #    F64 -> F64_DD_RESIDUAL lockout -> :step_size_too_small). The second root sits at
        #    du = 1 (always distance √2 away), while J(u_*, v_*) has exact κ ≈ 4 / (d + (c - 0.5)^2).
        for δ_pinch in (1.0e-18, 1.0e-15)
            eps_c = d + (c - 0.5)^2
            F_abrupt = InterpretedSystem(
                System(
                    [
                        (u - u_path) + (v - v_path),
                        (u - u_path) + (1 + eps_c) * (v - v_path) + eps_c * (u - u_path)^2,
                    ], [u, v], [c, d]
                )
            )
            H_abrupt = ParameterHomotopy(
                F_abrupt, ComplexF64[0.51, δ_pinch],
                ComplexF64[0.49, δ_pinch]
            )
            x0 = eval_uv(0.51)
            x1_ex = eval_uv(0.49)
            opts = TrackerOptions(; initial_step = 0.5, trust_region = false)
            T_ab = Tracker(H_abrupt; options = opts)
            r_ab = track(T_ab, x0)
            @test is_success(r_ab)
            @test norm(r_ab.x - x1_ex) < 1.0e-12
            # Also verify 8-wide SIMD batch path (16 copies so BATCH_W=8 triggers)
            R_batch = solve(
                H_abrupt, [copy(x0) for _ in 1:16];
                options = opts, endgame = EndgameOptions(; confirm = :none),
                certify = :none, workers = 1
            )
            @test length(R_batch.records) == 16
            @test all(pr -> pr.kind === :regular && norm(pr.x - x1_ex) < 1.0e-12, R_batch.records)
        end

        # 2. Ill-conditioned start point with κ(J(x₀, 0)) ≈ 1e18 (singular in Float64):
        #    track_line and SIMD _fire_init! must escalate to DD instead of :terminated_nonfinite.
        eps_init = d + (c - 1.0)^2
        F_init = InterpretedSystem(
            System(
                [
                    (u - u_path) + (v - v_path),
                    (u - u_path) + (1 + eps_init) * (v - v_path) + eps_init * (u - u_path)^2,
                ], [u, v], [c, d]
            )
        )
        H_init = ParameterHomotopy(F_init, ComplexF64[1.0, 1.0e-18], ComplexF64[0.0, 1.0e-18])
        x0_init = eval_uv(1.0)
        x1_init = eval_uv(0.0)
        r_init = track(Tracker(H_init), x0_init)
        @test is_success(r_init)
        @test norm(r_init.x - x1_init) < 1.0e-12
        R_init_batch = solve(
            H_init, [copy(x0_init) for _ in 1:16];
            endgame = EndgameOptions(; confirm = :none), certify = :none, workers = 1
        )
        @test all(pr -> pr.kind === :regular && norm(pr.x - x1_init) < 1.0e-12, R_init_batch.records)

        # 3. High-κ QUAD_DOUBLE path (starts at κ ≈ 1e35 so init escalates to QD, then stays
        #    at κ ≈ 4e14 > QD_MIXED_TAYLOR_COND): verify clean tracking with zero wasted
        #    _qd_retry_mixed! rejections and proper _rule_a_violated detection on DD.
        eps_qd = d + 1.0e-14 * (1 - c)^2
        F_qd = InterpretedSystem(
            System(
                [
                    (u - u_path) + (v - v_path),
                    (u - u_path) + (1 + eps_qd) * (v - v_path) + eps_qd * (u - u_path)^2,
                ], [u, v], [c, d]
            )
        )
        H_qd = ParameterHomotopy(F_qd, ComplexF64[1.0, 1.0e-35], ComplexF64[0.0, 1.0e-35])
        T_qd = Tracker(H_qd)
        r_qd = track(T_qd, x0_init)
        @test is_success(r_qd)
        @test norm(r_qd.x - x1_init) < 1.0e-12
        @test r_qd.rejected_steps ≤ 2

        # 4. Separate DD / QD step budgets cap extended-precision stalls far below max_steps.
        r_dd_cap = track(Tracker(H_init; options = TrackerOptions(; max_dd_steps = 3)), x0_init)
        @test r_dd_cap.status === :max_steps
        @test r_dd_cap.accepted_steps + r_dd_cap.rejected_steps < 50
        F_qd_stay = InterpretedSystem(
            System(
                [
                    (u - u_path) + (v - v_path),
                    (u - u_path) + (1 + d) * (v - v_path) + d * (u - u_path)^2,
                ], [u, v], [c, d]
            )
        )
        H_qd_stay = ParameterHomotopy(F_qd_stay, ComplexF64[1.0, 1.0e-35], ComplexF64[0.0, 1.0e-35])
        r_qd_cap = track(Tracker(H_qd_stay; options = TrackerOptions(; max_qd_steps = 3)), x0_init)
        @test r_qd_cap.status === :max_steps
        @test r_qd_cap.accepted_steps + r_qd_cap.rejected_steps < 50
    end
    @testset "WP-A6: tracker mode, structured reason, cost_units & checkpoint" begin
        H = ParameterHomotopy(InterpretedSystem(F), p, q)
        r_ok = track(Tracker(H), ComplexF64[1.0, 2.0])
        @test is_success(r_ok)
        @test r_ok.reason === :ok
        @test r_ok.cost_units ≥ r_ok.accepted_steps + r_ok.rejected_steps
        @test isnan(r_ok.chk_t) && r_ok.chk_x === nothing

        # Explicit mode validation & with_options cost auto-flooring
        for m in (:main, :endgame_sampler, :chart)
            @test Tracker(H; options = TrackerOptions(; mode = m)).options.mode === m
        end
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(; mode = :bogus))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(; max_cost_units = 0))
        o_base = TrackerOptions(:fast)
        o_up = HomotopyContinuationCore.with_options(o_base; max_dd_steps = 2_000)
        @test o_up.max_cost_units ≥ 2_000 * 15
        o_explicit = HomotopyContinuationCore.with_options(o_base; max_dd_steps = 2_000, max_cost_units = 9_999)
        @test o_explicit.max_cost_units == 9_999

        # Progressing budget cap vs cost-unit cap
        r_prog = track(Tracker(H; options = TrackerOptions(; max_steps = 2)), ComplexF64[1.0, 2.0])
        @test r_prog.status === :max_steps
        @test r_prog.reason === :budget_progressing
        @test r_prog.cost_units ≥ 2

        # Mid-path branch-point pinch at c = 0.5 - 1e-15im: stalls with :pinched_singularity
        # and saves a clean pre-pinch checkpoint (chk_t, chk_x) with small residual on H.
        @var xp cp
        S_pinch = System([xp^2 - (cp - 0.5 + 1.0e-15im)], [xp], [cp])
        F_pinch = InterpretedSystem(S_pinch)
        H_pinch = ParameterHomotopy(F_pinch, ComplexF64[1.0], ComplexF64[0.0])
        x0_p = ComplexF64[sqrt(0.5 + 1.0e-15im)]
        r_pinch = track(
            Tracker(
                H_pinch; options = TrackerOptions(;
                    max_precision = :float64, max_steps = 80
                )
            ), x0_p
        )
        @test !is_success(r_pinch)
        @test r_pinch.reason === :pinched_singularity
        @test r_pinch.chk_x !== nothing && isfinite(r_pinch.chk_t)
        @test 0.0 ≤ r_pinch.chk_t < r_pinch.t - 0.005
        c_chk = 1.0 - r_pinch.chk_t
        @test norm(evaluate(S_pinch, r_pinch.chk_x, ComplexF64[c_chk])) < 1.0e-8
    end
    @testset "invalid options" begin
        H = ParameterHomotopy(InterpretedSystem(F), p, q)
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(floor = :startset))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(residual = :dd))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_precision = :qd))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_steps = 0))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_dd_steps = 0))
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_qd_steps = 0))
    end
end

@testset "SIMD evaluation with path-local LU factors" begin
    HC = HomotopyContinuationCore
    # Dense 60-variable system above `BATCH_MAX_DENSE_N = 56` and within `BATCH_MAX_SLOT_N = 96`
    # with no block-Schur/banded/const-row structure so `BatchWorkspace` selects `BLU_SLOT`.
    # Every equation is `(x[k]^2 - p) + 0.01 * sum(x[j]^2 - p)` so `x[k] = ±√p` are exact roots.
    @var x[1:60] p
    z = [v^2 - p for v in x]
    g = sum(z)
    eqs = Expression[z[k] + 0.01 * g for k in 1:60]
    F = InterpretedSystem(System(eqs, x, [p]))
    opts = TrackerOptions(; max_precision = :float64)
    H = ParameterHomotopy(F, [1.0], [4.0])
    W = HomotopyContinuationCore.BatchWorkspace(H)
    @test HomotopyContinuationCore.can_batch_track(H, opts)
    @test !HomotopyContinuationCore.can_batch_track(H, HomotopyContinuationCore.with_options(opts; residual = :double_double))
    @test HomotopyContinuationCore._slot_factors(W)
    @test W.slots[1].lu.tag == Tracker(H).LU.tag
    @test W.slots[1].lu !== W.slots[2].lu

    # Swap the lanes between iterations. The small correction can reuse its
    # factors. The large one must be recomputed at the original trial point.
    W.batch_ids[1:2] .= (1, 2)
    fill!(W.r_buf, 1.0)
    HomotopyContinuationCore.pack_batch_homotopy!(W, W.homotopy, 1.0, 0.0, false, false)
    s1, s2 = W.slots[1], W.slots[2]
    fill!(s1.x̂, 1.0)
    fill!(s2.x̂, -1.0)
    HomotopyContinuationCore._pack_batch_x!(W, 2, true)
    HomotopyContinuationCore._slot_newton!(W, opts, 2, false)
    @test s1.st.factorizations == s2.st.factorizations == 1
    @test s1.st.history.had_has_trial && s2.st.history.had_has_trial
    rows = copy(s1.st.history.had_trial)
    s1.iters = s2.iters = 1
    s1.prev_nrm = s2.prev_nrm = 1.0e-3
    fill!(s1.x̂, 1 + 1.0e-6)
    fill!(s2.x̂, -1.1)
    W.batch_ids[1:2] .= (2, 1)
    HomotopyContinuationCore._pack_batch_x!(W, 2, true)
    reused = HomotopyContinuationCore._slot_newton!(W, opts, 2, false)
    @test reused == 0x02
    @test s1.st.history.had_trial == rows
    @test s2.st.history.had_trial ≈ 1.1^2 .* rows
    @test (s1.st.factorizations, s1.st.solves) == (1, 2)
    @test (s2.st.factorizations, s2.st.solves) == (2, 3)
    @test s1.ẋ ≈ fill(((1 + 1.0e-6)^2 - 1) / 2, 60)
    @test s2.ẋ ≈ fill((1.1^2 - 1) / -2.2, 60)
    @test all(==(-1.1), s2.x̂)

    # Combine a new step with an eligible correction in the same batch.
    s1.iters = 0
    fill!(s2.x̂, -1.0)
    HomotopyContinuationCore._pack_batch_x!(W, 2, true)
    HomotopyContinuationCore._slot_newton!(W, opts, 2, false)
    @test (s1.st.factorizations, s1.st.solves) == (2, 3)
    @test (s2.st.factorizations, s2.st.solves) == (2, 4)
    @test all(iszero, s2.ẋ)

    # Refill the slot pool and drain a partial batch. A singular start
    # between valid lanes must not change the order of the surviving paths.
    starts = [ComplexF64[isodd(k >> (j % 6)) ? -1 : 1 for j in 1:60] for k in 1:35]
    fill!(starts[4], 0)
    for path in (:linear, :arc)
        Hpath = ParameterHomotopy(F, [1.0], [4.0]; path, bend = path === :arc ? 0.125 : 0.0)
        T = Tracker(Hpath; options = opts)
        sink = HomotopyContinuationCore._CheckedBatchSink(Vector{TrackerResult}(undef, length(starts)))
        HomotopyContinuationCore.batch_track_chunk!(
            HomotopyContinuationCore.BatchWorkspace(Hpath), T, sink, starts,
            eachindex(starts), 1.0, 0.0, opts.max_steps, false
        )
        @test !is_success(sink.results[4])
        for i in eachindex(starts)
            i == 4 && continue
            @test is_success(sink.results[i])
            @test sink.results[i].x ≈ 2 .* starts[i]
        end
    end
end

@testset "First-pass work limit across the batch threshold" begin
    @var x p
    H = ParameterHomotopy(InterpretedSystem(System([x^2 - p], [x], [p])), [1], [4])
    opts = TrackerOptions(; max_cost_units = 1)
    @test HomotopyContinuationCore.can_batch_track(H, opts)
    for n in (7, 8, 9, 49)
        starts = [ComplexF64[isodd(i) ? 1 : -1] for i in 1:n]
        records = HomotopyContinuationCore.first_pass([H], starts, opts, 0.1, Dict(:first => 0.0), true)
        @test length(records) == n
        @test all(r -> r.status === :max_steps && only(r.attempts).cost_units == 1, records)
    end
end

@testset "Scalar retry preserves the stop and the expanded result" begin
    @var x p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    H = ParameterHomotopy(F, [1], [1.0e6]; path = :geometric)
    start = ComplexF64[1]
    run(o) = track(Tracker(H; options = o), start; to = 0.1)
    same(a, b) = all(k -> isequal(getfield(a, k), getfield(b, k)), fieldnames(TrackerResult))
    full = run(TrackerOptions())
    @test is_success(full)
    n = full.accepted_steps + full.rejected_steps
    # Leave two steps so that the second stop uses the same progress window.
    @test n ≥ 3
    for budget in ((max_steps = n - 2,), (max_cost_units = n - 2,))
        o = TrackerOptions(; budget...)
        original = run(o)
        @test HomotopyContinuationCore._can_extend(original)
        for limits in (HomotopyContinuationCore._expanded_limits(o), TrackerOptions(; max_steps = n - 1))
            a, b = HomotopyContinuationCore._retry_with_extension(Tracker(H; options = o), start, 0.1, limits)
            @test same(a, original)
            @test b isa TrackerResult
            @test a.x !== b.x
            @test same(b, run(limits))
            @test b.status === (limits.max_steps == n - 1 ? :max_steps : :success)
        end
    end
    for o in (TrackerOptions(; max_steps = 1), TrackerOptions())
        a, b = HomotopyContinuationCore._retry_with_extension(
            Tracker(H; options = o), start, 0.1,
            HomotopyContinuationCore._expanded_limits(o)
        )
        @test same(a, run(o))
        @test b === nothing
    end
end

@testset "Padé division preserves the Float64 quotient" begin
    values = ComplexF64[
        0, 1, -im, 1 + im, -1 + 3im, 3 - im, 1.0e-310 + 1.0e-308im,
        1.0e200 + im, 1.0e-200 - 1.0e-310im, -0.0 + 1.0im, Inf, NaN,
    ]
    for a in values, b in values
        @test isequal(HomotopyContinuationCore._pade_div(a, b), a / b)
    end
    rng = MersenneTwister(53)
    for _ in 1:128
        a, b = randn(rng, ComplexF64), randn(rng, ComplexF64)
        @test isequal(HomotopyContinuationCore._pade_div(a, b), a / b)
    end
end

@testset "Newton fallback after a chord solve" begin
    hc = HomotopyContinuationCore
    n = HomotopyContinuationCore.CHORD_CORRECT_MIN_N
    @var x[1:n] a
    F = InterpretedSystem(System([x[i]^2 - a for i in 1:n], x, [a]))
    opts = TrackerOptions(residual = :double_double)
    for (path, bend) in ((:linear, 0.0), (:arc, 0.3), (:geometric, 0.0))
        H = ParameterHomotopy(F, ComplexF64[2 + im], ComplexF64[1 - im]; path, bend)
        T = Tracker(H; options = opts)
        hc.set_segment!(T.seg, T.homotopy, 1.0, 0.1)
        z = fill(1.0 + 0.125im, n)
        y = fill(1.1 + 0.25im, n)
        st = hc.TrackState(copy(z), 0.05)
        for r in (0.32, 0.0)
            @test HomotopyContinuationCore.newton_update!(T, z, r, st)
            @test HomotopyContinuationCore.chord_newton_update!(T, y, r, st)
            @test HomotopyContinuationCore.newton_update!(T, y, r, st; reuse_at = true, have_dd_residual = true)
            u, J, dx = copy(T.u), copy(T.U), copy(T.Δx)
            @test HomotopyContinuationCore.newton_update!(T, y, r, st)
            @test isequal(T.u, u)
            @test isequal(T.U, J)
            @test isequal(T.Δx, dx)
        end
    end
end
@testset "Stationary endpoint refinements" begin
    hc = HomotopyContinuationCore
    for n in (HomotopyContinuationCore.CHORD_CORRECT_MIN_N - 1, HomotopyContinuationCore.CHORD_CORRECT_MIN_N)
        @var x[1:n] a
        F = InterpretedSystem(System([x[i]^2 - a for i in 1:n], x, [a]))
        H = ParameterHomotopy(F, ComplexF64[2], ComplexF64[1])
        T = Tracker(H; options = TrackerOptions(residual = :double_double, final_newton = 3))
        hc.set_segment!(T.seg, T.homotopy, 1.0, 0.0)
        fill!(T.w, 1.0)
        z = ones(ComplexF64, n)
        st = hc.TrackState(copy(z), 0.05)
        @test HomotopyContinuationCore.refine_endpoint!(T, z, st) == (:success, 0.0)
        @test z == ones(ComplexF64, n)
        @test st.factorizations == 3
        @test st.solves == (n == HomotopyContinuationCore.CHORD_CORRECT_MIN_N ? 5 : 3)
    end
end

@testset "Start scales with zeros and outliers" begin
    hc = HomotopyContinuationCore
    starts = [ComplexF64[i ≤ 60 ? 0 : i, 1, 0] for i in 1:100]
    starts[end][1] = 1.0e30
    @test HomotopyContinuationCore.compute_scale!(zeros(3), starts) == [80.5, 1.0, 0.0]
    @test_throws DimensionMismatch HomotopyContinuationCore.compute_scale!(zeros(2), starts)
    @test HomotopyContinuationCore.compute_scale!(zeros(3), Vector{ComplexF64}[]) == zeros(3)
end

@testset "Geometric parameter homotopy 8-wide batch tracking" begin
    hc = HomotopyContinuationCore
    @var x[1:4] p[1:4]
    F = InterpretedSystem(System([x[i]^2 - p[i] for i in 1:4], x, p))
    p0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.2im, 1.0 + 0.3im, 1.0 - 0.1im]
    p1 = ComplexF64[100.0 + 10im, 0.01 - 0.002im, 50.0 + 5im, 0.02 + 0.01im]
    H_geo = ParameterHomotopy(F, p0, p1; path = :geometric)
    @test HomotopyContinuationCore.can_batch_track(H_geo, TrackerOptions())
    r0 = sqrt.(p0)
    starts = [ComplexF64[(((k >> (i - 1)) & 1) == 0 ? 1 : -1) * r0[i] for i in 1:4] for k in 0:15]
    Random.seed!(42)
    res_batch = solve(H_geo, starts; workers = 1, certify = :none, show_progress = false)
    @test nregular(res_batch) == 16 && nfailed(res_batch) == 0
    for rec in res_batch.records
        @test norm(F(rec.x, p1)) / max(1.0, norm(rec.x)) < 1.0e-13
    end
    # Compare against scalar tracking (disable batch via residual=:double_double check vs endpoints)
    Random.seed!(42)
    res_mt = solve(H_geo, starts; workers = 2, certify = :none, show_progress = false)
    @test [r.x for r in res_batch.records] == [r.x for r in res_mt.records]
end

@testset "Public tracker interface from v2" begin
    @var x y a t
    H = Homotopy([x^2 - (4 - 3t)], [x], t)
    T = Tracker(InterpretedHomotopy(H))
    @test init!(T, [1.0], 1, 0.25)
    first_state = state(T)
    @test first_state.t == 1 && first_state.code == TrackerCode.tracking
    @test first_state.segment_fraction == 0
    @test steps(first_state) == 0
    @test occursin("TrackerState", sprint(show, MIME"text/plain"(), first_state))
    while is_tracking(status(T))
        previous = state(T)
        accepted = step!(T)
        current = state(T)
        @test accepted == (current.accepted_steps > previous.accepted_steps)
        @test current.x[1]^2 ≈ 4 - 3 * current.t
        @test current.t ≈ 1 - 0.75 * current.segment_fraction
    end
    @test first_state.x == [1]
    @test status(T) == TrackerCode.success
    @test !is_terminated(status(T)) && !step!(T)
    @test state(T).t == 0.25
    snapshot = sprint(show, MIME"text/plain"(), state(T))
    @test occursin("path parameter t → 0.25", snapshot)
    @test occursin("segment fraction → 1.0", snapshot)
    @test track!(T, 0) == TrackerCode.success
    @test solution(T) ≈ [2]
    r = track(T, [2.0], 0, 1)
    @test r.return_code === :success && r.solution ≈ [1]
    @test init!(T, r, 1, 0)
    @test is_success(track!(T, r, 1, 0)) && solution(T) ≈ [2]
    @test track(T, r, 1, 0).solution ≈ [2]
    details = sprint(show, MIME"text/plain"(), r)
    @test occursin("extended precision during tracking → $(r.extended_precision_used)", details)
    @test occursin("point stored in extended precision → $(r.extended_precision)", details)
    @test occursin("segment fraction → 1.0", details)
    @test occursin("PathIterator", sprint(show, iterator(T, [1])))
    points = collect(iterator(T, [1]))
    @test eltype(points) == Tuple{Vector{ComplexF64}, Float64}
    @test status(T) == TrackerCode.success && last(points)[2] == 0
    points = collect(iterator(T, [1], 1, 0.4im))
    @test last(points)[2] == 0.4im
    @test all(((z, c),) -> z[1]^2 ≈ 4 - 3c, points)

    @testset "PathInfo records the attempted step after limits" begin
        square_root = Homotopy([x^2 - t], [x], t)
        opts = (; initial_step = 1.0, β_τ = 0.125)
        target = -0.5im
        info = path_info(Tracker(square_root; options = opts), [1], 1, target)
        @test is_success(info.result)
        @test info.Δt[info.accepted] ≈ abs.(diff([info.t[info.accepted]; target]))

        # At t = 1 the Taylor coefficients of sqrt(t) give |x₂/x₃| = 2.
        # The trust region limits the first trial to 1/4, even if Newton fails.
        limited = Tracker(square_root; options = (; opts..., max_newton = 1, max_steps = 2))
        rejected = path_info(limited, [1], 1, target)
        @test rejected.accepted == [false, false]
        @test rejected.t == [1, 1]
        @test rejected.Δt ≈ [0.25, 0.125]
    end

    @testset "Invalid starts stop before the first step" begin
        for (start, code) in (
                ([100], TrackerCode.terminated_invalid_startvalue),
                ([0], TrackerCode.terminated_invalid_startvalue_singular_jacobian),
            )
            bad = track(T, start, 1, 0)
            @test is_invalid_startvalue(bad) && steps(bad) == 0
            @test occursin("last point", sprint(show, MIME"text/plain"(), bad))
            @test bad.return_code === Symbol(code) && solution(bad) == start
            @test is_terminated(status(T)) && status(T) == code
            @test !init!(T, start, 1, 0) && !step!(T)
            @test is_finished(init!(T, start)) && is_invalid_startvalue(status(T))
            @test length(collect(iterator(T, start))) == 1 && status(T) == code
        end
        @test_throws DimensionMismatch track(T, [1, 2])
        @test is_success(track(T, [1.0 + 1.0e-10]))
        # A least-squares correction of zero cannot certify an inconsistent start.
        inconsistent = Tracker(Homotopy([x - 1, x + 1], [x], t))
        @test is_invalid_startvalue(track(inconsistent, [0.0]))
        # A very large coordinate must not hide an error in the other coordinate.
        scaled = Tracker(Homotopy([x - 1.0e12, y - 1], [x, y], t))
        @test is_invalid_startvalue(track(scaled, [1.0e12, 2.0]))
        limited = Tracker(H; options = (; max_steps = 1))
        @test track!(limited, [1]) == TrackerCode.terminated_max_steps
        @test is_terminated(status(limited)) && !is_invalid_startvalue(status(limited))
    end

    @testset "Parameter changes and endgame tracking" begin
        F = System([x^2 - a], [x], [a])
        P = Tracker(ParameterHomotopy(F, [2], [3]); options = (; automatic_differentiation = 3))
        start_parameters!(P, [1])
        target_parameters!(P, [4])
        @test track(P, [1]).solution ≈ [2]
        E = EndgameTracker(P)
        @test E isa AbstractPathTracker && occursin("EndgameTracker", sprint(show, E))
        records = track.(E, [[1.0], [-1.0]])
        @test all(is_success, records) && solution.(records) ≈ [[2.0], [-2.0]]
        @test start_solution.(records) == [[1.0], [-1.0]]
        @test all(r -> last_path_point(r)[2] == E.options.boundary, records)
        @test is_invalid_startvalue(track(E, [5.0]))
        @test is_invalid_startvalue(status(E))
        target_parameters!(E, [9])
        @test is_success(track!(E, [1.0])) && solution(E) ≈ [3.0]
        E = EndgameTracker(Homotopy([x^2 - t], [x], t))
        s = track(E, [0.5], 0.25; path_number = 7)
        @test s isa PathResult && path_number(s) == 7 && start_solution(s) == [0.5]
        @test is_singular(s) && winding_number(s) == 2 && residual(s) < 1.0e-12
        @test only(valuation(s)) ≈ 0.5 atol = 1.0e-6
        details = sprint(show, MIME"text/plain"(), s)
        @test occursin("singular → true", details) && occursin("winding_number → 2", details)
        @test occursin("valuation(r)", details)
    end
end

@testset "Path displays keep diagnostics and limit coordinates" begin
    x = fill(1.2737389677324469 - 0.47819715780357086im, 17)
    x[1] = 1 + 1.0e-18im
    attempt = TrackerResult(:success, x, 1.0, 1.0e-14, 2, 1, 3, 4, nothing, :ok, 4, NaN, nothing)
    r = PathResult(17, :success, x, 0, [attempt], :ok)
    r.residual = 1.0e-16
    r.start_solution = copy(x)
    ctx = IOContext(IOBuffer(), :displaysize => (24, 64))
    details = sprint(show, MIME"text/plain"(), r; context = ctx)
    @test occursin("path_number → 17", details)
    @test occursin("steps (accepted / rejected) → 2 / 1", details)
    @test occursin("extended precision during tracking → true", details)
    @test occursin("point stored in extended precision → false", details)
    @test first(findfirst("residual", details)) < first(findfirst("17 coordinates", details))
    @test occursin("…   14 more", details) && occursin("1.0e-18im", details)
    @test occursin("solution(r)", details) && occursin("start_solution(r)", details)
    @test maximum(textwidth, split(details, '\n')) <= 64
    compact = sprint(show, r; context = ctx)
    @test startswith(compact, "PathResult(path 17, :success")
    @test textwidth(compact) <= 64 && !occursin('\n', compact)
    @test solution(r) == x && start_solution(r) == x
end

@testset "Batch predictor keeps lower coefficients for product inputs" begin
    @var x[1:4] p[1:3]
    shared = p[1] * x[1] + p[2] * x[2]
    tail = x[3] * p[3] - x[4] * p[1]
    f = InterpretedSystem(
        System(
            [
                shared + tail, shared * x[4] + tail,
                p[1] * x[2] * x[3] * x[4] - shared, p[3] * x[1] - tail,
            ], x, p
        )
    )
    hc = HomotopyContinuationCore
    V = ModelKit.ComplexVec8
    H = ParameterHomotopy(f, ComplexF64[1, 2, 3], ComplexF64[2, 3, 5])
    W = HomotopyContinuationCore.BatchWorkspace(H)
    rng = Random.Xoshiro(762)
    sample() = ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
    ref = TaylorVector{4}(V, 4)
    for _ in 1:3
        X = [sample() for _ in 1:3, _ in 1:4]
        W.tp_lin.data .= [sample() for _ in 1:2, _ in 1:3]
        for (k, tx) in enumerate((W.tx1, W.tx2, W.tx3))
            tx.data .= X[1:k, :]
            HomotopyContinuationCore.batch_taylor!(W, H, Val(k), tx; incremental = k > 1)
            # The public tape still returns the complete series on demand.
            taylor!(ref, Val(k), f, tx, W.tp_lin; incremental = k > 1)
            @test isequal(W.u8, ref.data[k + 1, :])
        end
    end
    tape = f.cache.predictor
    @test tape === ModelKit._predictor_tape(f.cache)
    @test tape !== ModelKit.taylor_tape(ModelKit.tapes(f.cache, Vector{V}))
    for (k, pass) in enumerate((tape.lin_k1_mixed, tape.lin_k2, tape.lin_k3))
        n = length(ModelKit._LIN_PASS_SPECS[k])
        @test any(i -> n < i.code <= 2n, pass)
        @test any(i -> i.code <= n, pass)
    end
end
