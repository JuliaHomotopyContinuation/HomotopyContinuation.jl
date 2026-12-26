using Test, HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Serialization
import Arblib
using MultiFloats: Float64x2, Float64x4

@testset "Review Bugfixes Regression Suite" begin
    @testset "Batch 1: Certification & Interval Soundness" begin
        # C2: CDisk / DDDisk inv near floatmax (hypot overflow)
        z_big = ComplexF64(1.3e308, 1.3e308)
        d_big = HomotopyContinuation.HomotopyContinuationCore.CDisk(z_big, 1.0e306)
        inv_d = inv(d_big)
        @test isfinite(inv_d.m) && isfinite(inv_d.r)
        # Exact reciprocal 1/z_big must lie strictly inside inv_d
        exact_inv = inv(Complex{BigFloat}(real(z_big), imag(z_big)))
        @test abs(Complex{BigFloat}(real(inv_d.m), imag(inv_d.m)) - exact_inv) <= BigFloat(inv_d.r)
        # Check perturbed point z_big + 0.9e306 is also enclosed
        exact_pert = inv(Complex{BigFloat}(real(z_big) + 9.0e305, imag(z_big)))
        @test abs(Complex{BigFloat}(real(inv_d.m), imag(inv_d.m)) - exact_pert) <= BigFloat(inv_d.r)

        dd_big = HomotopyContinuation.ModelKit.DDDisk(real(z_big), 0.0, imag(z_big), 0.0, 1.0e306)
        inv_dd = inv(dd_big)
        @test isfinite(inv_dd.rh) && isfinite(inv_dd.rl) && isfinite(inv_dd.ih) && isfinite(inv_dd.il) && isfinite(inv_dd.r)
        dd_mid = Complex{BigFloat}(BigFloat(inv_dd.rh) + BigFloat(inv_dd.rl), BigFloat(inv_dd.ih) + BigFloat(inv_dd.il))
        @test abs(dd_mid - exact_inv) <= BigFloat(inv_dd.r)

        b_big = HomotopyContinuation.ModelKit.DDDisk(real(z_big), 0.0, imag(z_big), 0.0, 1.0e306)
        inv_b = inv(b_big)
        @test isfinite(inv_b.rh) && isfinite(inv_b.rl) && isfinite(inv_b.ih) && isfinite(inv_b.il) && isfinite(inv_b.r)
        b_mid = Complex{BigFloat}(BigFloat(inv_b.rh) + BigFloat(inv_b.rl), BigFloat(inv_b.ih) + BigFloat(inv_b.il))
        @test abs(real(b_mid - exact_inv)) <= BigFloat(inv_b.r)
        @test abs(imag(b_mid - exact_inv)) <= BigFloat(inv_b.r)

        # C3: Exact DD -> Arb conversion without get_mid! truncation
        t_sep = Float64x2((0.5, ldexp(-1.0, -150)))
        a_ex = HomotopyContinuation.ModelKit._arb_from_dd_exact(t_sep, 128)
        @test Arblib.iszero(Arblib.radref(a_ex))
        @test Arblib.contains(a_ex, Arblib.Arb(BigFloat(0.5) + ldexp(BigFloat(-1.0), -150); prec = 2100))

        # C4: Real Float64x2 exact parameters in certify and row_relations
        @var x p
        F_p = System([x - p], [x], [p])
        p_dd = Float64x2[Float64x2((1.0, ldexp(1.0, -140)))]
        C_dd = certify(F_p, [ComplexF64[1.0]], p_dd; level = :full, max_precision = 256)
        @test ndistinct_certified(C_dd) == 1
        c1 = only(certificates(C_dd))
        @test c1.arb_enclosure !== nothing
        @test Arblib.contains(
            Arblib.realref(c1.arb_enclosure[1]),
            Arblib.Arb(BigFloat(1.0) + ldexp(BigFloat(1.0), -140); prec = 512)
        )

        # C5: certify_parallel_trace downgrades non-parallel-slice family to :inconclusive
        # instead of false :certified_incomplete on a complete sub-Bézout fiber!
        # System: x*y - 1 = 0, p*x^2 - x + x*y - 2 = 0  (Bézout = 4, complete fiber has d = 2 roots
        # satisfying p*x^2 - x - 1 = 0, sum of roots x1+x2 = 1/p is nonlinear in p -> Δ_slope ≠ 0).
        @var ux uy up
        F_nl = System([ux * uy - 1, up * ux^2 - ux + ux * uy - 2], [ux, uy], [up])
        r1 = (1 + sqrt(5)) / 2
        r2 = (1 - sqrt(5)) / 2
        tr_nl = certify_parallel_trace(
            F_nl, [[r1, 1 / r1], [r2, 1 / r2]], [1.0], [1.0]; workers = 1
        )
        @test tr_nl.status === :inconclusive
        @test tr_nl.defect_lower_bound > 0.0

        # S8: distinct_certified_solutions! handles nonfinite points & monotonic indices
        @var dx
        F_dx = System([dx^2 - 1], [dx])
        ds = HomotopyContinuation.distinct_certified_solutions(F_dx, [[1.0], [NaN], [-1.0]]; batch_size = 1)
        @test length(ds) == 2
        @test length(unique(c.index for c in certificates(ds))) == 2
        ds2 = HomotopyContinuation.distinct_certified_solutions!(ds, [[1.0], [-1.0]]; batch_size = 1)
        @test length(ds2) == 2
    end

    @testset "Batch 2: ModelKit, SIMD, AD, Transcendentals & Serialization" begin
        # SIMD taylor_op_pow_int with one lane zero and other lanes nonzero
        v0 = HomotopyContinuation.ModelKit.ComplexVec8(
            (0.0, 1.0, 2.0, 3.0, -1.0, 0.5, 4.0, -2.0),
            (0.0, 0.0, 1.0, -1.0, 2.0, 0.5, 0.0, 1.0),
        )
        v1 = HomotopyContinuation.ModelKit.ComplexVec8(
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        )
        ts = TruncatedTaylorSeries((v0, v1, zero(v0), zero(v0)))
        tp = HomotopyContinuation.ModelKit.taylor_op_pow_int(Val(3), ts, 5)
        @test isfinite(tp.val[1]) && isfinite(tp.val[2]) && isfinite(tp.val[3]) && isfinite(tp.val[4])
        # Lane 1: (0 + t)^5 has coeffs (0, 0, 0, 0) up to order 3
        @test HomotopyContinuation.ModelKit.lane(tp.val[1], 1) == 0.0 + 0.0im
        @test HomotopyContinuation.ModelKit.lane(tp.val[2], 1) == 0.0 + 0.0im
        # Lane 2: (1 + t)^5 = 1 + 5t + 10t^2 + 10t^3 + ...
        @test HomotopyContinuation.ModelKit.lane(tp.val[1], 2) ≈ 1.0
        @test HomotopyContinuation.ModelKit.lane(tp.val[2], 2) ≈ 5.0
        @test HomotopyContinuation.ModelKit.lane(tp.val[3], 2) ≈ 10.0
        @test HomotopyContinuation.ModelKit.lane(tp.val[4], 2) ≈ 10.0

        # Non-constant exponent OP_POW in Taylor & forward Jacobian
        @var px py
        F_pow = System([px^py - 2, 2^px - py], [px, py])
        IF_pow = InterpretedSystem(F_pow)
        x_p = ComplexF64[2.0, 3.0]
        u_p = zeros(ComplexF64, 2); J_p = zeros(ComplexF64, 2, 2)
        evaluate_and_jacobian!(u_p, J_p, IF_pow, x_p)
        @test J_p[1, 1] ≈ 3.0 * 2.0^2
        @test J_p[1, 2] ≈ 2.0^3 * log(2.0)
        @test J_p[2, 1] ≈ 2.0^2 * log(2.0)
        @test J_p[2, 2] ≈ -1.0
        tv_in = TaylorVector{3}(ComplexF64[2.0 3.0; 1.0 0.5; 0.0 0.0])
        u_t = zeros(ComplexF64, 2)
        taylor!(u_t, Val(1), IF_pow, tv_in)
        @test u_t ≈ J_p * ComplexF64[1.0, 0.5]

        # Directional AD: zero cotangent on singular sqrt(0) must not produce 0 * Inf = NaN
        F_sq = System([px + 1, sqrt(py)], [px, py])
        de = DirectionalEvaluator{ComplexF64}(F_sq; max_lanes = 2)
        u_d = zeros(ComplexF64, 2); w_d = zeros(ComplexF64, 2)
        vjp!(u_d, w_d, de, ComplexF64[2.0, 0.0], ComplexF64[1.0, 0.0])
        @test w_d ≈ ComplexF64[1.0, 0.0]
        @test all(isfinite, w_d)
        W_d = zeros(ComplexF64, 2, 2)
        vjp!(u_d, W_d, de, ComplexF64[2.0, 0.0], ComplexF64[1.0 0.0; 0.0 0.0])
        @test all(isfinite, W_d)
        @test W_d[1, :] ≈ ComplexF64[1.0, 0.0]
        # Parameter length validation
        @var pp
        F_param = System([px - pp], [px], [pp])
        de_p = DirectionalEvaluator{ComplexF64}(F_param)
        @test_throws ArgumentError jvp!(zeros(ComplexF64, 1), zeros(ComplexF64, 1), de_p, ComplexF64[1.0], ComplexF64[1.0])

        # InterpretedHomotopy preserves H.defs
        @var hx ht
        b = DAGBuilder()
        wdef = let_var!(b, hx^2 + ht)
        H_def = Homotopy([wdef - 1], [hx], ht; defs = b.defs)
        IH_def = InterpretedHomotopy(H_def)
        u_ch = zeros(ComplexF64, 1)
        evaluate!(u_ch, IH_def, ComplexF64[2.0], ComplexF64(0.5))
        @test u_ch[1] ≈ 3.5

        # Extended transcendental edge cases
        x_acosh = Float64x2((1.0, -1.0e-20))
        @test isnan(HomotopyContinuation.ModelKit.xacosh(x_acosh))
        @test isfinite(HomotopyContinuation.ModelKit.xacosh(Float64x2((1.0, 1.0e-20))))
        @test isfinite(HomotopyContinuation.ModelKit.xatanh(Float64x2((1.0, -1.0e-20))))
        @test abs(Float64(HomotopyContinuation.ModelKit.xatan(Float64x2(1.5e308), Float64x2(1.5e308))) - π / 4) < 1.0e-12
        @test !isfinite(HomotopyContinuation.ModelKit.op_pow(HomotopyContinuation.ComplexDF64(0.0), HomotopyContinuation.ComplexDF64(-0.5)))
        # Consistent complex principal cube root for negative real literal
        @test abs(ComplexF64(HomotopyContinuation.ModelKit.to_number(cbrt(Expression(-8.0)))) - ComplexF64(1.0, sqrt(3.0))) < 1.0e-14
        # lit_pow typemin(Int64)
        @test HomotopyContinuation.ModelKit.to_number(Expression(1 // 1)^typemin(Int64)) === Int64(1)

        # symbolic_det on 30 interleaved 2x2 blocks (previously 2^30 OOM!)
        @var dv[1:60]
        M60 = zeros(Expression, 60, 60)
        for k in 1:30
            a, b = k, k + 30
            M60[a, a] = dv[a]; M60[a, b] = Expression(1)
            M60[b, a] = Expression(1); M60[b, b] = dv[b]
        end
        d60 = symbolic_det(M60)
        @test HomotopyContinuation.ModelKit.dag_node_count([d60]) < 500

        # matroid_circuit_squaring on uniformly scaled system (1e-12)
        @var sx sy
        F_sc = System([1.0e-12 * (sx^2 + sy^2 - 1), 1.0e-12 * (sx - sy), 1.0e-12 * (sx^2 - sy^2)], [sx, sy])
        ms = HomotopyContinuation.ModelKit.matroid_circuit_squaring(F_sc)
        @test length(ms.basis) == 2

        # homogenize with partial variable_groups
        @var hx1 hx2
        F_part = System([hx1^2 + hx2 - 1], [hx1, hx2])
        Fh_part = homogenize(F_part; variable_groups = [[hx1]])
        @test nvariables(Fh_part) == 3

        # Serialization of TornElimination vector in fresh arena
        @var tx1 tx2
        F_t = System([tx1 - 2 * tx2 - 1, tx2^2 - 3], [tx1, tx2])
        ts_orig = HomotopyContinuation.ModelKit.tear(F_t)
        io = IOBuffer()
        serialize(io, ts_orig)
        seekstart(io)
        ts_back = with_arena() do
            deserialize(io)
        end
        @test length(ts_back.eliminations) == length(ts_orig.eliminations)
        @test ts_back.eliminations[1].orig_var_index == ts_orig.eliminations[1].orig_var_index
    end

    @testset "Batch 3: Endgame, Charts, Tearing, LU & Wasm Flags" begin
        # 1B.1: targets = :regular hitting confirm_budget at DD pause (no MethodError)
        @var rx
        F_reg = System([(rx - 1)^3], [rx])
        R_reg = solve(
            F_reg; targets = :regular,
            endgame = EndgameOptions(:regular, :fast; confirm_budget = 20, finish_budget = 5)
        )
        @test R_reg isa Result

        # 1B.3: _build_chart_system_with_degs keeps all m > n equations
        @var cx cy
        F_ov = System([cx^2 + cy^2 - 1, cx - cy, cx^2 - cy^2], [cx, cy])
        spec = HomotopyContinuation.HomotopyContinuationCore.ChartSpec([[1, 2]], [1], [1.0, 1.0])
        cs_ov, degs_ov = HomotopyContinuation.HomotopyContinuationCore._build_chart_system_with_degs(F_ov, spec)
        @test length(expressions(cs_ov)) == 3
        @test length(degs_ov) == 3

        # 1B.4: Tearing cache key distinguishes :safe vs :aggressive on same InterpretedSystem
        @var ta tb tc
        F_tear = InterpretedSystem(System([ta - tb^2 - 1, tb - tc^2 - 1, tc^2 + ta - 3], [ta, tb, tc]))
        R_safe = solve(
            ParameterHomotopy(F_tear, ComplexF64[], ComplexF64[]),
            [[1.0, 1.0, 1.0]]; tearing = :safe, certify = :none
        )
        R_agg = solve(
            ParameterHomotopy(F_tear, ComplexF64[], ComplexF64[]),
            [[1.0, 1.0, 1.0]]; tearing = :aggressive, certify = :none
        )
        @test R_safe isa Result && R_agg isa Result

        # Tight regular cluster (Δ = 1e-12): _dd_linear_singular_check! must NOT drop regular roots
        @var clx
        F_cl = System([clx^2 - 1.0e-24], [clx])
        R_cl = solve(F_cl; targets = :regular, certify = :full)
        @test nsolutions(R_cl) == 2

        # BandedLU safe complex inversion at 1e-200
        A_tiny = ComplexF64[1.0e-200 2.0e-200 0; 3.0e-200 1.0e-200 2.0e-200; 0 1.0e-200 4.0e-200]
        b_tiny = A_tiny * ComplexF64[1.0, 2.0, -1.0]
        lu_band = HomotopyContinuation.HomotopyContinuationCore.BandedLU((; m = 3, nb = 0, kl = 1, ku = 1, rperm = [1, 2, 3], cperm = [1, 2, 3]), 3)
        HomotopyContinuation.factorize!(lu_band, A_tiny)
        @test issuccess(lu_band)
        x_band = similar(b_tiny)
        ldiv!(x_band, lu_band, b_tiny)
        @test norm(x_band - ComplexF64[1.0, 2.0, -1.0]) < 1.0e-12
    end

    @testset "Batch 4: Overdetermined QR, Geodesics & Start Systems" begin
        # 1C.1: Complex arc leaves Gr_R(p, N) genuinely for p >= 2 (projector has nonzero imag part!)
        rng = Xoshiro(42)
        V_r = LinearSubspace(Matrix(qr(randn(rng, 5, 2)).Q)', randn(rng, 2))
        W_r = LinearSubspace(Matrix(qr(randn(rng, 5, 2)).Q)', randn(rng, 2))
        @var gv[1:5]
        F_g = InterpretedSystem(
            System(
                [
                    gv[1]^2 + gv[2]^2 - 1, gv[3]^2 + gv[4]^2 - 1,
                    gv[5]^2 + gv[1] - 1, gv[2] + gv[4] - 1,
                ]; variables = gv
            )
        )
        H_e = ExtrinsicSubspaceHomotopy(F_g, V_r, W_r; complex_twist = :auto, rng)
        A_m = zeros(ComplexF64, 2, 5); b_m = zeros(ComplexF64, 2)
        HomotopyContinuation.HomotopyContinuationCore._eval_extrinsic_Ab!(
            A_m, b_m, H_e.P_cos, H_e.P_sin, H_e.Θ, H_e.b0, H_e.b1,
            ComplexF64(0.5), H_e.arc_alpha
        )
        P_m = A_m' * ((A_m * A_m') \ A_m)
        @test maximum(abs ∘ imag, P_m) > 1.0e-3

        # Projective intrinsic also leaves Gr_R(k+1, n+1)
        H_p = IntrinsicSubspaceProjectiveHomotopy(F_g, V_r, W_r; complex_twist = :auto, rng)
        @test H_p.arc_alpha != 0.0
        γ_m = zeros(ComplexF64, 6, 4)
        HomotopyContinuation.HomotopyContinuationCore._eval_proj_γ!(γ_m, H_p.Q_cos, H_p.Q_sin, H_p.Θ, ComplexF64(0.5), H_p.arc_alpha)
        Pp_m = γ_m * ((γ_m' * γ_m) \ γ_m')
        @test maximum(abs ∘ imag, Pp_m) > 1.0e-3

        # 1C.2: Opposing large affine offsets on non-homogeneous F do NOT pick projective geodesic through H_∞
        @var lx[1:3]
        F_nh = System([lx[1]^2 + lx[2]^2 + lx[3]^2 - 2.0e6, lx[2] - lx[3]], lx)
        V_opp = LinearSubspace(Float64[1 0 0], [1000.0])
        W_opp = LinearSubspace(Float64[1 0 0], [-1000.0])
        H_auto = linear_subspace_homotopy(F_nh, V_opp, W_opp; intrinsic = true, projective = :auto)
        @test H_auto isa IntrinsicSubspaceHomotopy

        # 1C.7: Rectangular equilibrated_condest_f64 matches true κ(D_r⁻¹ U D_c)
        U_rect = ComplexF64[1 1; 0 1; 1 0]
        w_rect = Float64[1.0e8, 1.0]
        @var qx qy
        F_q = InterpretedSystem(System([qx + qy, qy, qx], [qx, qy]))
        T_q = Tracker(ParameterHomotopy(F_q, ComplexF64[], ComplexF64[]))
        T_q.U .= U_rect
        T_q.w .= w_rect
        HomotopyContinuation.factorize!(T_q.LU, T_q.U)
        @test HomotopyContinuation.HomotopyContinuationCore.equilibrated_condest_f64(T_q) < 10.0

        # 1C.6: Overdetermined projective solve preserves fixed chart rows (4 quadrics in P^3 => 8 paths, not 16)
        @var px1 px2 px3 px4
        pvs = [px1, px2, px3, px4]
        F_4q = System(
            [
                px1^2 + 2 * px2^2 - px3^2 - 2 * px4^2,
                2 * px1^2 - px2^2 + 3 * px3^2 - 4 * px4^2,
                px1^2 + px2^2 + px3^2 - 3 * px4^2,
                3 * px1^2 + px2^2 - 2 * px3^2 - 2 * px4^2,
            ], pvs
        )
        @test paths_to_track(F_4q; projective = true, start_system = :total_degree, seed = 1) == 8

        # 1C.8: TotalDegree chart homotopy with leading-term cancellation in DAG
        @var tx_c ty_c
        F_can = System([(tx_c + 1)^2 - tx_c^2 - 2 * ty_c, ty_c^2 - 1], [tx_c, ty_c])
        R_can = solve(F_can; start_system = :total_degree, certify = :full)
        @test nsolutions(R_can) == 2

        # Parametric Solver with only_torus = true filters target torus boundary
        @var fx fp
        S_tor = Solver(System([fx * (fx - fp)], [fx], [fp]); only_torus = true, seed = 1)
        R_tor = solve(S_tor; target_parameters = [0.0])
        @test nsolutions(R_tor) == 0
    end

    @testset "Batch 5: Monodromy, Projective, NAG & Slices" begin
        # 1C.3: Automatic conjugation keeps a real node active across mesh refreshes
        @var mx mp
        F_conj = System([mx^2 + mp^2], [mx], [mp])
        R_c = monodromy_solve(
            F_conj; graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3,
            conjugation = true, stopping = :rounds, max_loops_no_progress = 2, seed = 7, workers = 1
        )
        @test nsolutions(R_c) == 2
        # Directly verify _refresh_mesh! preserves a real parameter node across Round 2+ refreshes
        o_rf = MonodromyOptions(graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3, conjugation = true)
        rng_rf = Xoshiro(11)
        G_rf = HomotopyContinuation.Monodromy._build_initial_graph(
            1, ComplexF64[1.0 + 0.5im], o_rf, rng_rf;
            pool_mode = :certified, cert_level = :mild, auto_escalate_arb = true,
            F_cert = InterpretedSystem(F_conj), homogeneous_p = false, graph_kind = :arc_grid, protected_node = 0
        )
        @test any(u -> G_rf.nodes[u].pool.real_system, G_rf.active_node_ids)
        for _ in 1:3
            HomotopyContinuation.Monodromy._refresh_mesh!(G_rf, HomotopyContinuation.Monodromy.call_param_sampler(nothing, rng_rf, ComplexF64[1.0 + 0.5im]), o_rf)
            @test any(u -> G_rf.nodes[u].pool.real_system, G_rf.active_node_ids)
        end

        # 1C.4: stopping = :connected rejects edges_per_pair < 3, and retired :adaptive is rejected
        @test_throws ArgumentError MonodromyOptions(
            graph = :arc_grid, stopping = :connected,
            edges_per_pair = 2, max_active_nodes = 2
        )
        @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, stopping = :adaptive)

        # 1C.5: solve(G, F, starts; projective = true, gamma = -1.0) has no mid-path chart singularity
        @var gx gy gz
        G_p = System([gx^2 - gz^2, gy^2 - gz^2], [gx, gy, gz])
        F_p2 = System([gx^2 + gy^2 - 2 * gz^2, gx^2 - gy^2], [gx, gy, gz])
        starts_p = [[1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [-1.0, 1.0, 1.0], [-1.0, -1.0, 1.0]]
        R_gp = solve(G_p, F_p2, starts_p; projective = true, gamma = -1.0, seed = 1)
        @test nsolutions(R_gp) == 4

        # 1C.11: membership(W, x) rejects irrational pole sqrt(2) of rational variety
        @var rx1 rx2
        F_rat = System([rx2 / (rx1^2 - 2)], [rx1, rx2])
        D_rat = nid(F_rat; seed = 1)
        W_rat = only(components(D_rat))
        @test membership(W_rat, [sqrt(2.0), 0.0]) === :nonmember
        @test membership(W_rat, [3.0, 0.0]) === :member

        # reduced_support fixpoint + post-substitution power stripping
        @var rs1 rs2 rs3
        S_rs = HomotopyContinuation.reduced_support(System([rs1, rs1 + rs2^2, rs2 + rs3^3], [rs1, rs2, rs3]))
        @test Set(expressions(S_rs)) == Set([Expression(rs1), Expression(rs2), Expression(rs3)])

        # Witness recovery tolerates an excluded rational pole alongside valid new points
        @var wrx wry
        L_wr = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        F_wr_rat = System([(wrx^3 - wrx - wry) / (wrx + 1)], [wrx, wry])
        F_wr_num = System([wrx^3 - wrx - wry], [wrx, wry])
        W_wr = HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(F_wr_rat, F_wr_num, L_wr, [ComplexF64[0.0, 0.0]])
        # Candidate contains original [0,0], valid new root [1,0], AND excluded pole [-1,0]
        V_wr = HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(W_wr, [ComplexF64[0.0, 0.0], ComplexF64[1.0, 0.0], ComplexF64[-1.0, 0.0]]; workers = 1)
        @test !isnothing(V_wr) && degree(V_wr) == 2

        # intersect_hypersurface with repeated factor (x - 1)^2
        @var ix iy
        D_circ = nid(System([ix^2 + iy^2 - 2], [ix, iy]); seed = 2)
        W_circ = only(components(D_circ))
        D_int = intersect_hypersurface(W_circ, (ix - 1)^2; seed = 2)
        @test sum(degree, D_int.sets) == 2

        # deflate_witness scale-invariant rank check on 1e-12 * (x - 1)^2
        F_tiny_def = System([1.0e-12 * (ix - 1)^2], [ix, iy])
        L_tiny_def = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        res_tiny_def = deflate_witness(F_tiny_def, L_tiny_def, [ComplexF64[1.0, 0.0]])
        @test res_tiny_def.ranks == [0, 1]
        @test degree(res_tiny_def.witnesses) == 1

        # A partial set of monodromy options must preserve the witness codimension.
        @var hcx hcy hcz
        D_quadric = nid(
            System([hcx^2 + hcy^2 - 5 * hcz^2], [hcx, hcy, hcz]);
            seed = 21, monodromy_options = (; max_loops_no_progress = 5)
        )
        W_quadric = only(witness_sets(D_quadric)[1])
        @test codim(W_quadric) == 1

        # Iterator certification accepts extended certificates.
        F_it = System([hcx^2 - 4], [hcx])
        it = solve(F_it; iterator_only = true)
        C_it = certify(F_it, it; extended_certificate = true)
        @test ndistinct_certified(C_it) == 2

        # SliceSolver returns PathResult supporting solution(r)
        F_sl = System([hcx^2 + hcy^2 - 5], [hcx, hcy])
        L1, L2 = LinearSubspace([1 1], [-1]), LinearSubspace([1 -1], [1])
        S_sl, X_sl = solver_startsolutions(slice(F_sl, L1), slice(F_sl, L2); seed = 31)
        r_sl = track(S_sl, first(X_sl))
        @test r_sl isa PathResult
        @test norm(L2(solution(r_sl))) < 1.0e-8
    end

    @testset "Batch 6: Batch Polish, Chart Scale Floor & 1-Arg Size Wrapper" begin
        # 1. The scalar driver must restore the segment before polishing a batch lane.
        #    Both copies of the same start must use the same parameters.
        @var bp_x bp_y bp_p
        ε_bp = 1.0e-10
        F_bp = InterpretedSystem(
            System(
                [
                    (bp_p + ε_bp) * bp_x - 1,
                    (bp_p + ε_bp) * bp_y - bp_x - 1,
                ], [bp_x, bp_y], [bp_p]
            )
        )
        H_bp = ParameterHomotopy(F_bp, ComplexF64[1.0], ComplexF64[0.0])
        x0_bp = ComplexF64[1 / (1 + ε_bp), (1 + 1 / (1 + ε_bp)) / (1 + ε_bp)]
        opts_bp = TrackerOptions(; polish_cond = 1.0e2, β_τ = 0.8, max_precision = :double_double)
        for lim in (10, 20, 30)
            T1 = HomotopyContinuation.set_scale!(Tracker(H_bp; options = opts_bp), [x0_bp])
            W1 = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(H_bp)
            E1 = Endgame(H_bp, [x0_bp]; options = opts_bp)
            r1 = [HomotopyContinuation.PathResult(1, :success, copy(x0_bp), 0, HomotopyContinuation.TrackerResult[], :none, :none, 0, 0, nothing, nothing)]
            d1 = Vector{Any}(nothing, 1)
            HomotopyContinuation.HomotopyContinuationCore.batch_track_chunk!(
                W1, E1.confirm, HomotopyContinuation.HomotopyContinuationCore.EndgameFinishSink(r1, E1, nothing, d1),
                [x0_bp], [1], 1.0, 0.0, lim, true
            )

            W2 = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(H_bp)
            E2 = Endgame(H_bp, [x0_bp, x0_bp]; options = opts_bp)
            r2 = [HomotopyContinuation.PathResult(i, :success, copy(x0_bp), 0, HomotopyContinuation.TrackerResult[], :none, :none, 0, 0, nothing, nothing) for i in 1:2]
            d2 = Vector{Any}(nothing, 2)
            HomotopyContinuation.HomotopyContinuationCore.batch_track_chunk!(
                W2, E2.confirm, HomotopyContinuation.HomotopyContinuationCore.EndgameFinishSink(r2, E2, nothing, d2),
                [x0_bp, x0_bp], [1, 2], 1.0, 0.0, lim, true
            )
            if d1[1] isa HomotopyContinuation.HomotopyContinuationCore.PausedTrackerState && d2[1] isa HomotopyContinuation.HomotopyContinuationCore.PausedTrackerState && d2[2] isa HomotopyContinuation.HomotopyContinuationCore.PausedTrackerState
                @test d2[1].st.r == d2[2].st.r == d1[1].st.r
                @test d2[1].st.x == d2[2].st.x == d1[1].st.x
                @test d2[1].τ == d2[2].τ == d1[1].τ
            end
        end

        # 2. `solve` with a custom system wrapper implementing only 1-arg `Base.size(G)`
        #    and `certifiable` / `certify_cache` / `certify_endpoint!` must not throw MethodError.
        struct OneArgSizeWrapper{S}
            F::S
        end
        Base.size(G::OneArgSizeWrapper) = size(G.F)
        ModelKit.parameters(G::OneArgSizeWrapper) = ModelKit.parameters(G.F)
        ModelKit.evaluate!(u, G::OneArgSizeWrapper, x, p = nothing) = ModelKit.evaluate!(u, G.F, x, p)
        ModelKit.evaluate_and_jacobian!(u, U, G::OneArgSizeWrapper, x, p = nothing) =
            ModelKit.evaluate_and_jacobian!(u, U, G.F, x, p)
        ModelKit.taylor!(u, v::Val, G::OneArgSizeWrapper, tx::ModelKit.TaylorVector, p; kw...) =
            ModelKit.taylor!(u, v, G.F, tx, p; kw...)
        HomotopyContinuation.HomotopyContinuationCore.certifiable(G::OneArgSizeWrapper) = G
        HomotopyContinuation.HomotopyContinuationCore.is_real_cert_system(G::OneArgSizeWrapper, p) = HomotopyContinuation.HomotopyContinuationCore.is_real_cert_system(G.F, p)
        HomotopyContinuation.HomotopyContinuationCore.certify_cache(G::OneArgSizeWrapper) = HomotopyContinuation.HomotopyContinuationCore.certify_cache(G.F)

        @var ws_x ws_p
        F_ws = InterpretedSystem(System([ws_x^2 - ws_p], [ws_x], [ws_p]))
        G_ws = OneArgSizeWrapper(F_ws)
        H_ws = ParameterHomotopy(G_ws, ComplexF64[1.0], ComplexF64[4.0])
        R_ws_mild = solve(H_ws, [ComplexF64[1.0], ComplexF64[-1.0]]; certify = :mild, workers = 1)
        @test is_complete(R_ws_mild) && ndistinct_certified(R_ws_mild.certification) == 2
        R_ws_none = solve(H_ws, [ComplexF64[1.0], ComplexF64[-1.0]]; certify = :none, workers = 1)
        @test is_complete(R_ws_none) && nregular(R_ws_none) == 2

        # 3. Chart confirmation recovers a huge finite regular root where both pivot and
        #    non-pivots shrink 16+ decades below chart entry on a singular boundary.
        @var cf_x1 cf_x2 cf_x3 cf_p
        ε_cf = 1.0e-17
        S_cf = System(
            [
                (cf_p + ε_cf) * cf_x2 - 1,
                cf_x3 * cf_x2 - 1,
                cf_x1 - 10 - cf_p * cf_x2,
            ], [cf_x1, cf_x2, cf_x3], [cf_p]
        )
        H_cf = ParameterHomotopy(InterpretedSystem(S_cf), ComplexF64[1.0], ComplexF64[0.0])
        x2_0 = 1.0 / (1.0 + ε_cf)
        s_cf = ComplexF64[10.0 + x2_0, x2_0, 1.0 / x2_0]
        _, r_cf = track_endgame(Endgame(H_cf, [s_cf]), s_cf)
        @test r_cf.kind === :regular
        @test isapprox(r_cf.x[1], 10.0; rtol = 1.0e-10)
        @test isapprox(r_cf.x[2], 1.0e17; rtol = 1.0e-10)
        @test isapprox(r_cf.x[3], 1.0e-17; rtol = 1.0e-10)
    end

    @testset "Batch 8: GitHub Issues (#476, #498, #518, #522, #543, #591, #596, #716)" begin
        # #476: 32-bit-safe hashing, degree cap, integer indices, Int32 conversions
        @test ModelKit._DAG_HASH_SEED isa UInt
        @test ModelKit._DEG_CAP > 0 && ModelKit._DEG_CAP <= typemax(Int)
        @test ModelKit.ExpVec(Int64[1, 2]) == ModelKit.ExpVec(Int64[1, 2])
        @test Variable(:v32, Int32(1)) == Variable(:v32, 1)
        @test Variable(:v32, Int32(1), Int32(2)) == Variable(:v32, 1, 2)
        @test convert(Expression, Int32(7)) == Expression(7)
        @test ModelKit.lit_pow(2.0, Int64(3)) == 8.0

        # #498 & #518: Complex-domain folding & evaluation for unary funcs and fractional powers
        @var cp_x cp_y cp_a
        @test to_number(sqrt(Expression(-4.0))) ≈ 2.0im
        @test to_number(sqrt(Expression(-4.0 + 0.0im))) ≈ 2.0im
        @test to_number(log(Expression(-1.0))) ≈ ComplexF64(0.0, π)
        @test to_number(log1p(Expression(-2.0))) ≈ ComplexF64(0.0, π)
        @test to_number(asin(Expression(2.0))) ≈ asin(2.0 + 0.0im)
        @test to_number(acos(Expression(2.0))) ≈ acos(2.0 + 0.0im)
        @test to_number(acosh(Expression(0.0))) ≈ acosh(0.0 + 0.0im)
        @test to_number(atanh(Expression(2.0))) ≈ atanh(2.0 + 0.0im)
        @test evaluate(cp_a^(1 / 2), cp_a => -4.0) ≈ 2.0im
        @test evaluate(sqrt(cp_a), cp_a => -4) ≈ 2.0im
        @test evaluate(cbrt(cp_x), cp_y => 1) == cbrt(cp_x)
        for ex in (cp_x^2 - sqrt(cp_a), cp_x^2 - cp_a^(1 // 2), cp_x^2 - cp_a^(1 / 2))
            F_neg = System([ex], [cp_x], [cp_a])
            R_neg = solve(F_neg; target_parameters = [-4.0], seed = 7)
            # The parameter is on the branch cut. Check both computed points even
            # when the interval evaluator cannot certify the square root.
            points = sort(only.(solution.(path_results(R_neg))); by = real)
            @test points ≈ [-1 - im, 1 + im] atol = 1.0e-12
            @test all(is_success, path_results(R_neg))
            @test R_neg.unsure == [1, 2]
            @test nsolutions(R_neg) == 0 && isempty(results(R_neg))

            numerical = solve(F_neg; target_parameters = [-4.0], seed = 7, certify = :none)
            @test nsolutions(numerical) == 2 && isempty(numerical.unsure)
            @test all(s -> isapprox(only(s)^2, 2.0im; atol = 1.0e-12), solutions(numerical))
        end
        R_cube = solve(System([cp_x^2 - cp_a^(1 // 3)], [cp_x], [cp_a]); target_parameters = [8.0], seed = 7)
        @test sort(only.(real_solutions(R_cube))) ≈ [-sqrt(2), sqrt(2)]

        # #522: Constant nonzero systems return 0 solutions across start systems
        @var c522_x
        F_const = System([differentiate(c522_x, c522_x)], [c522_x])
        for st in (:auto, :total_degree, :polyhedral)
            R_c = solve(F_const; start_system = st, seed = 1)
            @test nsolutions(R_c) == 0 && nfailed(R_c) == 0
            @test paths_to_track(F_const; start_system = st) == 0
        end

        # #543 & #596: Tiny homogeneous / linear systems find the zero root
        @var h_x h_y
        @test only.(real_solutions(solve(System([h_x]); seed = 1))) ≈ [0.0]
        @test only.(real_solutions(solve(System([-2 * h_x]); seed = 1))) ≈ [0.0]
        @test real_solutions(solve(System([h_x, h_y]); projective = false, seed = 1)) ≈ [[0.0, 0.0]]
        # As in v2, homogeneous equations are solved in projective space. The display says so.
        @test occursin("projective = false", sprint(show, MIME"text/plain"(), solve(System([h_x, h_y]); seed = 1)))

        # #716: Unsupported Number subtypes throw clean TypeError / MethodError (no StackOverflowError)
        struct _ForeignNum716 <: Number
            name::String
        end
        fn716 = _ForeignNum716("x")
        @test_throws MethodError Expression(fn716)
        @test_throws MethodError convert(Expression, fn716)
        @test_throws TypeError System([fn716]; variables = [fn716])

        # #591: Abstract-eltype MultivariatePolynomials vectors and AbstractPolynomialLike inputs
        MP = ModelKit.MP
        struct _StubVar591 <: MP.AbstractVariable
            sym::Symbol
        end
        Base.isless(a::_StubVar591, b::_StubVar591) = isless(b.sym, a.sym) # decreasing like DP
        MP.name(v::_StubVar591) = string(v.sym)
        MP.name_base_indices(v::_StubVar591) = (string(v.sym), Int[])
        MP.ordering(::Type{_StubVar591}) = MP.Graded{MP.LexOrder}()
        MP.ordering(::_StubVar591) = MP.Graded{MP.LexOrder}()
        MP.is_commutative(::Type{_StubVar591}) = true
        MP.variables(v::_StubVar591) = [v]
        _TM591 = MP.AbstractMonomial{Vector{_StubVar591}, Vector{Int}}
        function _tm591(vs, ex)
            perm = sortperm(vs; rev = true)
            _TM591(MP.Variables{MP.Monomial}(vs[perm]), ex[perm])
        end
        MP.monomial_type(::Type{_StubVar591}) = _TM591
        MP.constant_monomial(::Type{_TM591}) = _tm591(_StubVar591[], Int[])
        MP.variable_union_type(::Type{_StubVar591}) = _StubVar591
        MP.variable_union_type(::Type{_TM591}) = _StubVar591
        MP.monomial(v::_StubVar591) = _tm591([v], [1])

        vx, vy, va = _StubVar591(:mp591_x), _StubVar591(:mp591_y), _StubVar591(:mp591_a)
        p_f64 = MP.polynomial([1.0, -4.0], [_tm591([vx, vy], [2, 0]), _tm591([vx, vy], [0, 0])])
        p_int = MP.polynomial([1, -1], [_tm591([vx, vy], [0, 1]), _tm591([vx, vy], [1, 0])])
        # Abstract eltype Vector{MP.AbstractPolynomial} (omitting coeff type T, like Catalyst #591)
        abs_polys = MP.AbstractPolynomial[p_f64, p_int]
        @test_throws MethodError MP.variables(abs_polys)
        S_abs = System(abs_polys)
        @test size(S_abs) == (2, 2)
        R_abs = solve(abs_polys; seed = 11)
        @test sort(first.(real_solutions(R_abs))) ≈ [-2.0, 2.0]
        @test nsolutions(R_abs) == 2
        @test paths_to_track(abs_polys) == 2

        # AbstractPolynomialLike vectors (variables, monomials, mixed) & empty polynomial vector
        @test size(System([vx, vy])) == (2, 2)
        @test size(System(MP.AbstractPolynomialLike[vx, p_int])) == (2, 2)
        @test size(System(MP.AbstractPolynomial[])) == (0, 0)
        @test real_solutions(solve([vx, vy]; projective = false, seed = 11)) ≈ [[0.0, 0.0]]

        # Tuple-valued variables/parameters (TypedPolynomials style)
        S_tup = System(abs_polys; variables = (vx, vy), parameters = ())
        @test size(S_tup) == (2, 2)

        # The projective convention also holds for MP polynomials
        h1 = MP.polynomial([1, 1], [_tm591([vx, vy], [1, 0]), _tm591([vx, vy], [0, 1])])
        h2 = MP.polynomial([1, -1], [_tm591([vx, vy], [1, 0]), _tm591([vx, vy], [0, 1])])
        @test nsolutions(solve(MP.AbstractPolynomial[h1, h2]; projective = false, seed = 11)) == 1
        @test nsolutions(solve(MP.AbstractPolynomial[h1, h2]; seed = 11)) == 0

        # monodromy_solve accepts AbstractVector{<:MP.AbstractPolynomialLike}
        p_param = MP.polynomial([1, -1], [_tm591([vx, va], [2, 0]), _tm591([vx, va], [0, 1])])
        R_mp_mono = monodromy_solve(MP.AbstractPolynomial[p_param]; parameters = [va], expected = 2, workers = 1, seed = 17)
        @test is_complete(R_mp_mono) && nsolutions(R_mp_mono) == 2
    end
end
