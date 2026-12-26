using HomotopyContinuation, HomotopyContinuation.ModelKit
using LinearAlgebra, Test, Random
using HomotopyContinuation: ComplexDF64, ComplexQD

@testset "Tracks 1-3 Improvements" begin
    @testset "Track 1A: Quotient pre-Krawczyk fast-match" begin
        @var x[1:2] p[1:2]
        # Symmetric in (x[1], x[2]): e1^2 = p1, e2^3 = p2 has 6 unordered pairs (12 ordered roots)
        e1 = x[1] + x[2]
        e2 = x[1] * x[2]
        F = InterpretedSystem(System([e1^2 - p[1], e2^3 - p[2]], x, p))
        x0 = ComplexF64[1.2 + 0.3im, -0.5 + 0.7im]
        p0 = ComplexF64[(x0[1] + x0[2])^2, (x0[1] * x0[2])^3]
        R = monodromy_solve(
            F, [x0], p0;
            same_class = block_permutation_classes([[1], [2]]),
            expected_classes = 6,
            seed = 7,
            workers = 1,
            certify = :mild
        )
        @test is_complete(R)
        @test nclasses(R) == 6
        @test R.statistics.duplicate_fast_hits > 0
    end

    @testset "Track 1C: Arb Tier-4 Arblib.mul! and shared factor proof cache" begin
        @var x y p
        # Starts separated by 2e-10 and converges to separation 2e-35 (< DD precision),
        # forcing escalation to Tier-4 Arb (`_try_step_arb!` with Arblib.mul!).
        F_arb = System([(x - 1)^2 - p, y - 2x + 1], [x, y], [p])
        p0_a = ComplexF64[1.0e-20]
        p1_a = ComplexF64[1.0e-70]
        res = certify_path(
            F_arb, ComplexF64[1.0 + 1.0e-10, 1.0 + 2.0e-10], p0_a, p1_a;
            max_precision = 512
        )
        @test res.certified
        @test res.max_tier === :arb
        @test abs(res.end_box.center[1] - 1.0) < 1.0e-15

        # Shared factor proof cache persists across repeated overdetermined certify calls
        # (degree-5 cofactors exceed low-degree row_identities, routing through _shared_factor_proof)
        F_od = InterpretedSystem(
            System(
                [(x^2 - 2) * (x^5 + 2x + 1), (x^2 - 2) * (x^5 - 3x^2 + 7)], [x]
            )
        )
        c1 = certify(F_od, [ComplexF64[sqrt(2.0)]]; level = :full)
        @test ncertified(c1) == 1
        @test haskey(F_od.system.solver_cache, :shared_factors)
        cache_ref = F_od.system.solver_cache[:shared_factors]
        c2 = certify(F_od, [ComplexF64[-sqrt(2.0)]]; level = :full)
        @test ncertified(c2) == 1
        @test F_od.system.solver_cache[:shared_factors] === cache_ref
    end

    @testset "Track 1D: Scratch arena, iterative Taylor, UniformScaling AD & param JVP/VJP" begin
        # 1. Scratch arena starts small and isolates `multi_degrees` / `is_homogeneous`
        @var x y z
        d1 = x^2 + y^2
        d2 = d1^2 - z
        S_defs = System([d2 + x, d1 * z - 1], [x, y, z]; defs = [Variable(:_t1) => x + y])
        a_before = ModelKit.arena_stats().nodes
        @test ModelKit.multi_degrees(S_defs) == [4 3]
        @test !ModelKit.is_homogeneous(S_defs)
        @test ModelKit.arena_stats().nodes == a_before

        # Task-local arena allocates a small initial chunk table (16 slots, not 81920)
        sub_len = ModelKit.with_arena() do
            length(ModelKit._current_arena().chunks)
        end
        @test sub_len == 16

        # 2. Iterative O(K^2) transcendental Taylor series up to order 10
        K = 10
        z0 = ComplexF64(0.3 + 0.15im)
        tts = TruncatedTaylorSeries(ntuple(k -> k == 1 ? z0 : (k == 2 ? one(ComplexF64) : zero(ComplexF64)), K))
        tts_neg = TruncatedTaylorSeries(ntuple(k -> -tts.val[k], K))
        cprod(a, b) = [sum(a[j] * b[k - j + 1] for j in 1:k) for k in 1:length(a)]
        s_sin = collect(ModelKit.taylor_op_sin(Val(K - 1), tts).val)
        s_cos = collect(ModelKit.taylor_op_cos(Val(K - 1), tts).val)
        s_tan = collect(ModelKit.taylor_op_tan(Val(K - 1), tts).val)
        s_sinh = collect(ModelKit.taylor_op_sinh(Val(K - 1), tts).val)
        s_cosh = collect(ModelKit.taylor_op_cosh(Val(K - 1), tts).val)
        s_tanh = collect(ModelKit.taylor_op_tanh(Val(K - 1), tts).val)
        s_exp = collect(ModelKit.taylor_op_exp(Val(K - 1), tts).val)
        s_expm = collect(ModelKit.taylor_op_exp(Val(K - 1), tts_neg).val)
        s_asin = collect(ModelKit.taylor_op_asin(Val(K - 1), tts).val)
        s_acos = collect(ModelKit.taylor_op_acos(Val(K - 1), tts).val)

        id_one = vcat(ComplexF64(1.0), zeros(ComplexF64, K - 1))
        @test cprod(s_sin, s_sin) .+ cprod(s_cos, s_cos) ≈ id_one atol = 1.0e-13
        @test cprod(s_tan, s_cos) ≈ s_sin atol = 1.0e-13
        @test cprod(s_cosh, s_cosh) .- cprod(s_sinh, s_sinh) ≈ id_one atol = 1.0e-13
        @test cprod(s_tanh, s_cosh) ≈ s_sinh atol = 1.0e-13
        @test cprod(s_exp, s_expm) ≈ id_one atol = 1.0e-13
        # d/du asin(u) = (1 - u^2)^(-1/2) => (1 - u^2) * (asin'(u))^2 == 1
        d_asin = [k * s_asin[k + 1] for k in 1:(K - 1)]
        d_acos = [k * s_acos[k + 1] for k in 1:(K - 1)]
        one_m_u2 = vcat(ComplexF64(1 - z0^2), ComplexF64(-2z0), ComplexF64(-1), zeros(ComplexF64, K - 4))
        @test cprod(one_m_u2, cprod(d_asin, d_asin)) ≈ id_one[1:(K - 1)] atol = 1.0e-12
        @test d_asin .+ d_acos ≈ zeros(ComplexF64, K - 1) atol = 1.0e-12

        # 3. UniformScaling support in jvp! and vjp!
        F_ad = InterpretedSystem(System([x^2 * y + z, y^3 - x * z + 1], [x, y, z]))
        pt = ComplexF64[1.2 - 0.3im, -0.7 + 0.5im, 0.4 + 0.9im]
        u_ref = zeros(ComplexF64, 2)
        J_ref = zeros(ComplexF64, 2, 3)
        ModelKit.evaluate_and_jacobian!(u_ref, J_ref, F_ad, pt)
        u_jvp = zeros(ComplexF64, 2); V_jvp = zeros(ComplexF64, 2, 3)
        u_vjp = zeros(ComplexF64, 2); W_vjp = zeros(ComplexF64, 2, 3)
        ModelKit.jvp!(u_jvp, V_jvp, F_ad, pt, 2.0 * I)
        ModelKit.vjp!(u_vjp, W_vjp, F_ad, pt, 3.0 * I)
        @test u_jvp ≈ u_ref && V_jvp ≈ 2.0 * J_ref
        @test u_vjp ≈ u_ref && W_vjp ≈ 3.0 * J_ref

        # 4. _eval_and_param_jac! for both k <= m (JVP) and m < k (VJP)
        @var a b c d
        F_k_le_m = InterpretedSystem(System([x^2 - a, y^2 - b, x * y - a * b], [x, y], [a, b]))
        F_m_lt_k = InterpretedSystem(System([a * x^2 + b * x + c * y + d, x * y - a * d + b * c], [x, y], [a, b, c, d]))
        for (F_p, xp, pp) in (
                (F_k_le_m, ComplexF64[1.1, -0.7], ComplexF64[0.5 + 0.2im, -0.3 + 0.4im]),
                (F_m_lt_k, ComplexF64[1.1, -0.7], ComplexF64[0.5, -0.3, 0.8 + 0.1im, -0.4 + 0.6im]),
            )
            m_p, _ = size(F_p); k_p = nparameters(F_p)
            u_p = zeros(ComplexF64, m_p); Jp = zeros(ComplexF64, m_p, k_p)
            HomotopyContinuation.Monodromy._eval_and_param_jac!(u_p, Jp, F_p, xp, pp)
            u_chk = zeros(ComplexF64, m_p)
            ModelKit.evaluate!(u_chk, F_p, xp, pp)
            @test u_p ≈ u_chk
            # Complex-step / central finite difference check
            h = 1.0e-6
            Jp_fd = zeros(ComplexF64, m_p, k_p)
            u_plus = zeros(ComplexF64, m_p); u_minus = zeros(ComplexF64, m_p)
            for j in 1:k_p
                p_plus = copy(pp); p_plus[j] += h
                p_minus = copy(pp); p_minus[j] -= h
                ModelKit.evaluate!(u_plus, F_p, xp, p_plus)
                ModelKit.evaluate!(u_minus, F_p, xp, p_minus)
                Jp_fd[:, j] .= (u_plus .- u_minus) ./ (2h)
            end
            @test Jp ≈ Jp_fd rtol = 1.0e-9
        end
    end

    @testset "Track 2A: DDDisk concrete extended constructors" begin
        dd_re = ModelKit.Float64x2(1.0) + ModelKit.Float64x2(1.0e-22)
        dd_im = ModelKit.Float64x2(-2.0) + ModelKit.Float64x2(3.0e-23)
        z_dd = ComplexDF64(dd_re, dd_im)
        b_dd = ModelKit.DDDisk(z_dd)
        @test b_dd.r == 0.0
        @test (b_dd.rh, b_dd.rl) == dd_re._limbs
        @test (b_dd.ih, b_dd.il) == dd_im._limbs

        qd_re = ModelKit.Float64x4(1.0) + ModelKit.Float64x4(1.0e-22) + ModelKit.Float64x4(1.0e-40)
        qd_im = ModelKit.Float64x4(-0.5)
        z_qd = ComplexQD(qd_re, qd_im)
        b_qd = ModelKit.DDDisk(z_qd)
        @test b_qd.r > 0.0 && b_qd.r < 1.0e-38
        @test (b_qd.rh, b_qd.rl) == (qd_re._limbs[1], qd_re._limbs[2])
        # Exact 2-limb ComplexQD produces zero radius
        z_qd_exact = ComplexQD(ModelKit.Float64x4(1.5), ModelKit.Float64x4(-0.25))
        @test ModelKit.DDDisk(z_qd_exact).r == 0.0
    end

    @testset "Track 2B: Per-coordinate curved arcs and batch_tracker checkpoints" begin
        @var x y p1 p2
        F2 = InterpretedSystem(System([x^2 - p1, y^2 - p2], [x, y], [p1, p2]))
        a = ComplexF64[1.0 + 0.1im, 2.0 - 0.2im]
        b = ComplexF64[3.0 - 0.4im, 5.0 + 0.3im]
        H2 = ParameterHomotopy(F2, a, b; path = :arc, bend = 1.0)
        # Leaves the 1D complex line span(a, b)
        mid = HomotopyContinuation.HomotopyContinuationCore.parameters_at(H2, 0.5)
        λ1 = (mid[1] - b[1]) / (a[1] - b[1])
        λ2 = (mid[2] - b[2]) / (a[2] - b[2])
        @test abs(λ1 - λ2) > 0.01
        # Exact reversal under reverse(H2)
        for r in (0.0, 0.25, 0.5, 0.75, 1.0)
            @test HomotopyContinuation.HomotopyContinuationCore.parameters_at(reverse(H2), 1.0 - r) ≈ HomotopyContinuation.HomotopyContinuationCore.parameters_at(H2, r)
        end
        # Extended precision and batch tracker match scalar step-for-step
        S2 = HomotopyContinuation.HomotopyContinuationCore.make_segment(H2)
        for r in (0.25, 0.5, 0.75)
            HomotopyContinuation.HomotopyContinuationCore.set_remaining!(S2, H2, r)
            for E in (ComplexDF64, ComplexQD)
                B = HomotopyContinuation.HomotopyContinuationCore.Extended{E}(H2, 2)
                HomotopyContinuation.HomotopyContinuationCore.extended_parameters_at!(B.p, S2, H2, r, B.L)
                HomotopyContinuation.HomotopyContinuationCore.extended_taylor_params!(B, S2, H2, r)
                @test ComplexF64.(B.tp.data) ≈ S2.tp.data
            end
        end
        starts = [
            ComplexF64[s1 * sqrt(a[1]), s2 * sqrt(a[2])]
                for s1 in (1, -1), s2 in (1, -1), _ in 1:3
        ][:]
        T = Tracker(H2)
        W = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(H2)
        sink = HomotopyContinuation.Monodromy.MonodromyBatchSink(Vector{TrackerResult}(undef, length(starts)))
        HomotopyContinuation.HomotopyContinuationCore.batch_track_chunk!(
            W, T, sink, starts, 1:length(starts), 1.0, 0.0,
            T.options.max_steps, false
        )
        for k in eachindex(starts)
            rs = track(T, starts[k])
            @test is_success(rs) && is_success(sink.results[k])
            @test sink.results[k].x ≈ rs.x
            @test sink.results[k].accepted_steps == rs.accepted_steps
        end

        # Batch tracker populates WP-A6 (chk_t, chk_x) and exit reason on mid-path failure
        @var u q
        F_sing = InterpretedSystem(System([u^2 - (q - 0.5)], [u], [q]))
        H_sing = ParameterHomotopy(F_sing, ComplexF64[1.0], ComplexF64[0.0])
        opts_f64 = TrackerOptions(; max_precision = :float64, min_step = 1.0e-5, max_steps = 80)
        T_sing = Tracker(H_sing; options = opts_f64)
        W_sing = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(H_sing)
        st_sing = [ComplexF64[(isodd(k) ? 1.0 : -1.0) * sqrt(0.5)] for k in 1:8]
        sink_s = HomotopyContinuation.Monodromy.MonodromyBatchSink(Vector{TrackerResult}(undef, 8))
        HomotopyContinuation.HomotopyContinuationCore.batch_track_chunk!(
            W_sing, T_sing, sink_s, st_sing, 1:8, 1.0, 0.0,
            opts_f64.max_steps, false
        )
        for res in sink_s.results
            @test !is_success(res)
            @test res.reason !== :ok
            @test isfinite(res.chk_t) && 0.0 <= res.chk_t < res.t
            @test res.chk_x !== nothing && all(isfinite, res.chk_x)
        end
    end

    @testset "Track 2D: Polyhedral extreme-gauge Stage-2 carry-over" begin
        @var x y
        # Bimodal system with roots at ±2^160 and ±2^-160: (2^160)^4 = 2^640, |x^4|^2 = 2^1280 = Inf!
        # Global torus scaling is identity because roots are symmetric around 2^0 = 1.
        c_big = ldexp(1.0, 320)
        F_bimodal = System([x^4 - c_big * x^2 + 1], [x])
        R = solve(F_bimodal; start_system = :polyhedral, seed = 17, show_progress = false)
        @test is_complete(R)
        @test nregular(R) == 4
        @test ncertified(R.certification) == 4
        @test ndistinct_certified(R.certification) == 4
        mags = sort(abs.(only.(solutions(R))))
        @test isapprox(mags[1], ldexp(1.0, -160); rtol = 1.0e-10)
        @test isapprox(mags[2], ldexp(1.0, -160); rtol = 1.0e-10)
        @test isapprox(mags[3], ldexp(1.0, 160); rtol = 1.0e-10)
        @test isapprox(mags[4], ldexp(1.0, 160); rtol = 1.0e-10)
    end

    @testset "Track 2E: Budget reconciliation and extended point matching" begin
        @test TrackerOptions().max_cost_units == 60_000
        @test TrackerOptions(:default).max_cost_units == 60_000
        o_fast_up = TrackerOptions(:fast; max_dd_steps = 1_000)
        @test o_fast_up.max_cost_units >= 2_500 + 15 * 1_000 + 150 * 40
        o_explicit = TrackerOptions(:fast; max_dd_steps = 1_000, max_cost_units = 12_345)
        @test o_explicit.max_cost_units == 12_345

        a_dd = ComplexDF64[ComplexDF64(1.0, 0.0)]
        b_dd = ComplexDF64[ComplexDF64(1.0, 0.0) + ComplexDF64(1.0e-10, 0.0)]
        c_dd = ComplexDF64[ComplexDF64(1.0, 0.0) + ComplexDF64(1.0e-24, 0.0)]
        @test !HomotopyContinuation.HomotopyContinuationCore._ext_points_match(a_dd, b_dd)
        @test HomotopyContinuation.HomotopyContinuationCore._ext_points_match(a_dd, c_dd)
    end

    @testset "Track 3A: Subspace homotopy deduplication and projective batch arc" begin
        @test !hasfield(IntrinsicSubspaceHomotopy, :U_svd)
        @test !hasfield(IntrinsicSubspaceHomotopy, :U_gamma)
        @test !hasfield(IntrinsicSubspaceProjectiveHomotopy, :U_svd)
        @test !hasfield(IntrinsicSubspaceProjectiveHomotopy, :U_gamma)

        # Real 1D subspace pair triggers arc_alpha != 0 on Intrinsic; also test Projective with arc_alpha != 0
        @var x y
        F_circ = InterpretedSystem(System([x^2 + y^2 - 4], [x, y]))
        V = LinearSubspace([1.0 0.0], [0.5])    # x = 0.5
        W_sub = LinearSubspace([0.0 1.0], [0.5]) # y = 0.5
        Hi = IntrinsicSubspaceHomotopy(
            F_circ, V, W_sub;
            complex_twist = :always, rng = MersenneTwister(11)
        )
        @test Hi.arc_alpha != 0.0
        Hp = IntrinsicSubspaceProjectiveHomotopy(
            F_circ, V, W_sub;
            complex_twist = :always, rng = MersenneTwister(11)
        )
        Hp.arc_alpha = 0.17
        y0 = sqrt(4 - 0.25)
        starts_amb = [ComplexF64[0.5, isodd(k) ? y0 : -y0] for k in 1:8]
        for Hsub in (Hi, Hp)
            starts_v = [HomotopyContinuation.HomotopyContinuationCore.start_coordinates(Hsub, s) for s in starts_amb]
            T = Tracker(Hsub)
            Wb = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(Hsub)
            sink = HomotopyContinuation.Monodromy.MonodromyBatchSink(Vector{TrackerResult}(undef, 8))
            HomotopyContinuation.HomotopyContinuationCore.batch_track_chunk!(Wb, T, sink, starts_v, 1:8, 1.0, 0.0, T.options.max_steps, false)
            for k in 1:8
                rs = track(T, starts_v[k])
                @test is_success(rs) && is_success(sink.results[k])
                @test HomotopyContinuation.HomotopyContinuationCore.target_extrinsic(Hsub, sink.results[k].x) ≈ HomotopyContinuation.HomotopyContinuationCore.target_extrinsic(Hsub, rs.x)
            end
        end
    end
end
