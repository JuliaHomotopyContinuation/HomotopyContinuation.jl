using HomotopyContinuation, HomotopyContinuation.ModelKit
using LinearAlgebra, Test
using MultiFloats: Float64x2, Float64x4
import Arblib

@testset "P0 correctness and soundness fixes" begin

    @testset "P0.1: Arb branch-cut guards and box-wide cut check" begin
        @var x
        # Helper to evaluate a 1-var expression on an Acb ball via ModelKit.Interpreter{AcbRefVector}
        function eval_acb(expr, z::Arblib.Acb)
            F = InterpretedSystem(System([expr], [x]))
            ev = ModelKit.setprecision!(ModelKit.interpreter(Arblib.AcbRefVector, F.eval_ComplexF64), 128)
            xv = Arblib.AcbRefVector(1; prec = 128)
            yv = Arblib.AcbRefVector(1; prec = 128)
            xv[1] = z
            ModelKit.execute!(yv, ev, xv, nothing)
            Arblib.Acb(yv[1])
        end

        # Helper to build an Acb ball centered at (re, im) with radius rad on both parts
        acb_ball(re, im, rad) = Arblib.Acb((re - rad, re + rad), (im - rad, im + rad); prec = 128)

        # Branched ops must return indeterminate when the input ball touches a branch cut
        cut_neg = acb_ball(-1.0, 0.0, 0.1)
        off_pos = acb_ball(2.0, 0.0, 0.1)
        for expr in (sqrt(x), log(x), cbrt(x), x^0.5)
            @test !Bool(Arblib.is_finite(eval_acb(expr, cut_neg)))
            @test Bool(Arblib.is_finite(eval_acb(expr, off_pos)))
        end
        # Exact integer power has no branch cut on (-∞, 0]
        @test Bool(Arblib.is_finite(eval_acb(x^2, cut_neg)))

        # log1p cut (-∞, -1]
        cut_log1p = acb_ball(-2.0, 0.0, 0.1)
        off_log1p = acb_ball(0.5, 0.0, 0.1)
        @test !Bool(Arblib.is_finite(eval_acb(log1p(x), cut_log1p)))
        @test Bool(Arblib.is_finite(eval_acb(log1p(x), off_log1p)))

        # asin, acos, atanh cuts (-∞, -1] ∪ [1, +∞)
        cut_outer_real = acb_ball(2.0, 0.0, 0.1)
        off_inner_real = acb_ball(0.25, 0.0, 0.1)
        for expr in (asin(x), acos(x), atanh(x))
            @test !Bool(Arblib.is_finite(eval_acb(expr, cut_outer_real)))
            @test Bool(Arblib.is_finite(eval_acb(expr, off_inner_real)))
        end

        # atan, asinh cuts ±i[1, ∞)
        cut_imag = acb_ball(0.0, 2.0, 0.1)
        off_imag = acb_ball(0.0, 0.25, 0.1)
        for expr in (atan(x), asinh(x))
            @test !Bool(Arblib.is_finite(eval_acb(expr, cut_imag)))
            @test Bool(Arblib.is_finite(eval_acb(expr, off_imag)))
        end

        # acosh cut (-∞, 1]
        cut_acosh = acb_ball(0.5, 0.0, 0.1)
        off_acosh = acb_ball(2.0, 0.0, 0.1)
        @test !Bool(Arblib.is_finite(eval_acb(acosh(x), cut_acosh)))
        @test Bool(Arblib.is_finite(eval_acb(acosh(x), off_acosh)))

        # Adversarial Krawczyk cases: J(x) is rational (cut-free), but F(x) crosses a cut on x₀
        F_log = System([(x + 1) + 1.0e-5 * log(x)], [x])
        C_log = certify(F_log, [ComplexF64(-1.0, 1.0e-12)]; refine_solution = false)
        @test ncertified(C_log) == 0

        # atan(z) - (π/2 + 1e-8 + 0.5*log(3)*im) has NO zero near 1e-9 + 2im (jump of π across cut)
        c_val = ComplexF64(π / 2 + 1.0e-8, 0.5 * log(3.0))
        F_atan_fake = System([atan(x) - c_val], [x])
        C_atan_fake = certify(F_atan_fake, [ComplexF64(1.0e-9, 2.0)]; refine_solution = false)
        @test ncertified(C_atan_fake) == 0

        # Positive controls off branch cuts still certify cleanly (including reality)
        F_atan_ok = System([atan(x) - π / 4], [x])
        C_atan_ok = certify(F_atan_ok, [1.0 + 0.0im])
        @test ncertified(C_atan_ok) == 1
        @test nreal_certified(C_atan_ok) == 1

        F_log_ok = System([log(x) - 1], [x])
        C_log_ok = certify(F_log_ok, [ℯ + 0.0im])
        @test ncertified(C_log_ok) == 1
    end

    @testset "P0.2: Overflow/underflow-safe norms, NaN propagation, and projective frame" begin
        # weighted_norm at extreme scales and with NaN
        @test HomotopyContinuation.HomotopyContinuationCore.weighted_norm([ComplexF64(1.0e200, 0.0)], [1.0e200]) ≈ 1.0
        @test HomotopyContinuation.HomotopyContinuationCore.weighted_norm([ComplexF64(1.0e-200, 0.0)], [1.0]) ≈ 1.0e-200
        @test HomotopyContinuation.HomotopyContinuationCore.weighted_norm([ComplexF64(1.0e200, 0.0)], [1.0]) ≈ 1.0e200
        @test isnan(HomotopyContinuation.HomotopyContinuationCore.weighted_norm([ComplexF64(NaN, 0.0)], [1.0]))
        @test isnan(HomotopyContinuation.HomotopyContinuationCore.weighted_norm([ComplexF64(1.0, 0.0), ComplexF64(NaN, 0.0)], [1.0, 1.0]))

        # _equilibrated_row_max_and_norm must propagate NaN to anorm = Inf
        U_nan = ComplexF64[1.0 NaN; 0.0 1.0]
        _, anorm = HomotopyContinuation.HomotopyContinuationCore._equilibrated_row_max_and_norm(U_nan, [1.0, 1.0], true)
        @test isinf(anorm)

        # _make_projective_frame must not overflow on huge u0
        Yp = HomotopyContinuation.HomotopyContinuationCore._make_projective_frame(zeros(ComplexF64, 2, 0), [ComplexF64(1.0e200, 0.0), 0.0 + 0.0im])
        @test all(isfinite, Yp)
        @test abs(Yp[1, 1]) ≈ 1.0

        # _scaled_cond_lower_bound at extreme scales and NaN
        U_big = ComplexF64[1.0e200 0.0; 0.0 1.0e200]
        u_big = ComplexF64[1.0e200, 0.0]
        clb = HomotopyContinuation.HomotopyContinuationCore._scaled_cond_lower_bound(U_big, u_big, [1.0, 1.0], 1.0)
        @test isfinite(clb) && clb ≈ 1.0
        @test isnan(HomotopyContinuation.HomotopyContinuationCore._scaled_cond_lower_bound(U_nan, ComplexF64[1.0, 1.0], [1.0, 1.0], 1.0))

        # SplitQR / SplitDDQR NaN propagation during equilibration
        qr_f64 = HomotopyContinuation.HomotopyContinuationCore.SplitQR(2, 2)
        HomotopyContinuation.factorize!(qr_f64, U_nan)
        @test !LinearAlgebra.issuccess(qr_f64)
    end

    @testset "P0.3: Window-checked op_inv / op_div / op_pow_int in F64, DD, and QD" begin
        # ComplexF64 extreme scales
        z_big = ComplexF64(1.0e200, 1.0e200)
        z_tiny = ComplexF64(1.0e-200, 1.0e-200)
        @test ModelKit.op_inv(z_big) ≈ inv(z_big) rtol = 1.0e-14
        @test ModelKit.op_inv(z_tiny) ≈ inv(z_tiny) rtol = 1.0e-14
        @test ModelKit.op_div(z_big, ComplexF64(1.0e200, -1.0e200)) ≈ ComplexF64(0.0, 1.0) rtol = 1.0e-14
        @test ModelKit.op_pow_int(z_big, 0) == 1.0 + 0.0im
        @test isfinite(ModelKit.op_pow_int(ComplexF64(1.0e-100, 0.0), -3))

        # ComplexDF64: full 100+ bit accuracy even below 1e-160 and above 1e160
        setprecision(BigFloat, 256) do
            for scale in (1.0e-180, 1.0, 1.0e180)
                a = Complex(
                    Float64x2(scale) * (Float64x2(1.0) + Float64x2(1.0e-20)),
                    Float64x2(scale) * (Float64x2(2.0) - Float64x2(3.0e-20))
                )
                b = Complex(
                    Float64x2(scale) * (Float64x2(3.0) + Float64x2(7.0e-20)),
                    Float64x2(scale) * (Float64x2(-1.0) + Float64x2(5.0e-20))
                )
                ab = Complex{BigFloat}(BigFloat(real(a)), BigFloat(imag(a)))
                bb = Complex{BigFloat}(BigFloat(real(b)), BigFloat(imag(b)))
                inv_dd = ModelKit.op_inv(a)
                inv_ref = inv(ab)
                @test abs(Complex{BigFloat}(BigFloat(real(inv_dd)), BigFloat(imag(inv_dd))) - inv_ref) / abs(inv_ref) < 1.0e-30
                div_dd = ModelKit.op_div(a, b)
                div_ref = ab / bb
                @test abs(Complex{BigFloat}(BigFloat(real(div_dd)), BigFloat(imag(div_dd))) - div_ref) / abs(div_ref) < 1.0e-30
            end
            # ComplexQD: full 200+ bit accuracy at extreme scales
            for scale in (1.0e-180, 1.0, 1.0e180)
                a = Complex(
                    Float64x4(scale) * (Float64x4(1.0) + Float64x4(1.0e-40)),
                    Float64x4(scale) * (Float64x4(2.0) - Float64x4(3.0e-40))
                )
                b = Complex(
                    Float64x4(scale) * (Float64x4(3.0) + Float64x4(7.0e-40)),
                    Float64x4(scale) * (Float64x4(-1.0) + Float64x4(5.0e-40))
                )
                ab = Complex{BigFloat}(BigFloat(real(a)), BigFloat(imag(a)))
                bb = Complex{BigFloat}(BigFloat(real(b)), BigFloat(imag(b)))
                inv_qd = ModelKit.op_inv(a)
                inv_ref = inv(ab)
                @test abs(Complex{BigFloat}(BigFloat(real(inv_qd)), BigFloat(imag(inv_qd))) - inv_ref) / abs(inv_ref) < 1.0e-60
                div_qd = ModelKit.op_div(a, b)
                div_ref = ab / bb
                @test abs(Complex{BigFloat}(BigFloat(real(div_qd)), BigFloat(imag(div_qd))) - div_ref) / abs(div_ref) < 1.0e-60
            end
        end
        # Negative power on tiny ComplexDF64 must not underflow before inverting
        p_neg = ModelKit.op_pow_int(Complex(Float64x2(1.0e-100), Float64x2(0.0)), -3)
        @test isfinite(Float64(real(p_neg)))
        @test Float64(real(p_neg)) ≈ 1.0e300 rtol = 1.0e-14
    end

    @testset "P0.4 & P0.5: Projective is_real / real_solutions and is_real(slice)" begin
        @var x y u v p
        F = System([x^2 - y^2], [x, y])
        for R in (
                solve(F; seed = 17, start_system = :total_degree),
                solve(Solver(F; seed = 17)),
            )
            @test nreal(R) == 2
            @test all(is_real, results(R))
            rs = real_solutions(R)
            @test length(rs) == 2
            @test all(r -> norm(F(r), Inf) < 1.0e-12, rs)
            @test sort([r[1] / r[2] for r in rs]) ≈ [-1.0, 1.0]
        end
        # Iterator path preserves projective reality too
        it = solve(F; seed = 17, iterator_only = true)
        @test nreal(it) == 2
        @test length(collect(real_solutions(it))) == 2

        # Complex-only projective roots must NOT be reported as real
        F_cx = System([x^2 + y^2], [x, y])
        R_cx = solve(F_cx; seed = 17)
        @test nsolutions(R_cx) == 2
        @test nreal(R_cx) == 0
        @test isempty(real_solutions(R_cx))

        # Multihomogeneous projective system
        G = System([x^2 - y^2, u - v]; variable_groups = [[x, y], [u, v]])
        R_mh = solve(G; seed = 17)
        @test nreal(R_mh) == 2
        @test all(r -> norm(G(r), Inf) < 1.0e-12, real_solutions(R_mh))

        # Parameter homotopy on projective system
        H_p = System([x^2 - p * y^2], [x, y], [p])
        R_p1 = solve(H_p; seed = 17, target_parameters = [4.0])
        @test nreal(R_p1) == 2
        R_p2 = solve(H_p, solutions(R_p1); start_parameters = [4.0], target_parameters = [9.0], seed = 17)
        @test nreal(R_p2) == 2

        # P0.5: is_real(slice(F, L))
        F_aff = System([x^2 + y^2 - 1], [x, y])
        L_real = LinearSubspace([1.0 0.0], [0.0])
        L_cx = LinearSubspace([1.0 + 1.0im 0.0], [0.0])
        F_cx_aff = System([x^2 + im * y^2 - 1], [x, y])
        @test is_real(slice(F_aff, L_real)) === true
        @test is_real(slice(F_aff, L_cx)) === false
        @test is_real(slice(F_cx_aff, L_real)) === false
    end

    @testset "P0.6: Fixed-mode monodromy stops on unreachable min_solutions" begin
        @var x p
        F = System([x^2 - p], [x], [p])
        R = monodromy_solve(
            F, [[1.0 + 0im]], [1.0 + 0im];
            stopping = :rounds, min_solutions = 10, max_loops_no_progress = 3,
            timeout = 10.0, seed = 17
        )
        @test R.status === :inconclusive
        @test length(solutions(R)) == 2
    end

    @testset "P0.7: Padé [2/1] denominator guard and huge-scale stability" begin
        # Exact pole at h = 1.0 (δ = 1 - h * X[4]/X[3] = 0): must fall back to Horner Taylor
        X = ComplexF64[1.0; 2.0; 3.0; 3.0;;]
        x̂ = Vector{ComplexF64}(undef, 1)
        HomotopyContinuation.HomotopyContinuationCore._predict_vec!(x̂, nothing, X, 3, true, 1.0)
        @test isfinite(x̂[1]) && x̂[1] ≈ 9.0

        # Huge 1e200 coefficients must not overflow c0..c3
        X_big = ComplexF64[1.0e200; 1.0e200; 1.0e200; 1.0e199;;]
        HomotopyContinuation.HomotopyContinuationCore._predict_vec!(x̂, nothing, X_big, 3, true, 0.5)
        @test isfinite(x̂[1])
    end

    @testset "P0.9: Extended-precision xatan / op_atan / op_atanh edge cases" begin
        setprecision(BigFloat, 256) do
            # Full-precision infinite cases in xatan
            a_dd = ModelKit.xatan(Float64x2(Inf), Float64x2(Inf))
            @test abs(BigFloat(a_dd) - BigFloat(π) / 4) < 1.0e-30
            b_dd = ModelKit.xatan(Float64x2(-Inf), Float64x2(-Inf))
            @test abs(BigFloat(b_dd) - (-3 * BigFloat(π) / 4)) < 1.0e-30
            c_qd = ModelKit.xatan(Float64x4(1.0), Float64x4(-Inf))
            @test abs(BigFloat(c_qd) - BigFloat(π)) < 1.0e-60

            # Negative-zero signbit across imaginary branch cut of atan and real cut of atanh
            z_cut_dd = Complex(Float64x2((-0.0, 0.0)), Float64x2(2.0))
            w_dd = ModelKit.op_atan(z_cut_dd)
            @test Float64(real(w_dd)) < 0
            @test abs(BigFloat(real(w_dd)) - (-BigFloat(π) / 2)) < 1.0e-30
            @test abs(BigFloat(imag(w_dd)) - BigFloat(log(BigFloat(3)) / 2)) < 1.0e-30

            w_ath = ModelKit.op_atanh(Complex(Float64x2(2.0), Float64x2((-0.0, 0.0))))
            @test Float64(imag(w_ath)) < 0
            @test abs(BigFloat(imag(w_ath)) - (-BigFloat(π) / 2)) < 1.0e-30

            # Infinite imaginary part in op_atan must return ±π/2, not NaN
            w_inf = ModelKit.op_atan(Complex(Float64x2(0.0), Float64x2(Inf)))
            @test isfinite(Float64(real(w_inf))) && isfinite(Float64(imag(w_inf)))
            @test abs(BigFloat(real(w_inf)) - BigFloat(π) / 2) < 1.0e-30
        end
    end

    @testset "P0.10: Binomial HNF DD/BigFloat phase precision" begin
        # 1) End-to-end DD turns path via PolyhedralStartSolutionsIterator getindex on V = [1 -10^8; 0 2]
        #    (V * U = L with U = [1 10^8; 0 1], L = [1 0; 0 2]: plain Float64 loses ~8 digits of phase mod 2π)
        k_dd = Int32(10^8)
        V_dd = Int32[1 -k_dd; 0 2]
        L_dd_int, U_dd_int = HomotopyContinuation.PolyhedralHomotopy.column_hnf(V_dd)
        ratio = ComplexF64[cis(0.3), cis(-0.7)]
        inv_2pi_dd = inv(2 * ModelKit._XCONSTS_DD.pi)
        φ_turns = Float64x2[ModelKit.xatan(Float64x2(imag(r)), Float64x2(real(r))) * inv_2pi_dd for r in ratio]
        diagL = Int[Int(L_dd_int[1, 1]), Int(L_dd_int[2, 2])]
        cell_dd = HomotopyContinuation.PolyhedralHomotopy._ToricCellSolver(
            Float64.(L_dd_int), Float64.(U_dd_int),
            Float64x2.(L_dd_int), Float64x2.(U_dd_int),
            Float64x2[inv(Float64x2(d)) for d in diagL],
            diagL, Float64[1.0, 1.0], Float64[], φ_turns,
            V_dd, ratio, nothing, nothing, false, k_dd, 2, 0, Int32(1),
        )
        it_dd = HomotopyContinuation.PolyhedralStartSolutionsIterator(2, [cell_dd], [0], 2)
        for idx in 1:2
            pt = it_dd[idx]
            @test abs(pt[2]^2 - ratio[2]) < 1.0e-13
            # Verify phase matches exact 256-bit BigFloat solution to ~1e-13
            expected_y1 = setprecision(BigFloat, 256) do
                twopi = 2 * BigFloat(π)
                ψ1b = atan(BigFloat(imag(ratio[1])), BigFloat(real(ratio[1]))) / twopi
                ψ2b = (atan(BigFloat(imag(ratio[2])), BigFloat(real(ratio[2]))) / twopi + (idx - 1)) / 2
                αb = ψ1b + BigFloat(k_dd) * ψ2b
                αb -= round(αb)
                s, c = sincospi(2.0 * Float64(αb))
                ComplexF64(c, s)
            end
            @test abs(pt[1] - expected_y1) < 1.0e-13
        end

        # 2) BigFloat fallback path when U entries exceed 10^14 (U = [1 10^17; 0 1])
        k_big = Int64(10)^17
        L_big = BigInt[1 0; 0 2]
        U_big = BigInt[1 k_big; 0 1]
        cell_big = HomotopyContinuation.PolyhedralHomotopy._ToricCellSolver(
            Float64.(L_big), Float64.(U_big),
            Matrix{Float64x2}(undef, 0, 0), Matrix{Float64x2}(undef, 0, 0),
            Float64x2[], Int[1, 2], Float64[1.0, 1.0], Float64[], φ_turns,
            Int32[1 0; 0 2], ratio, L_big, U_big, false, Int32(2), 2, 0, Int32(1),
        )
        y_big = Vector{ComplexF64}(undef, 2)
        HomotopyContinuation.PolyhedralHomotopy._binomial_phases_big!(y_big, cell_big, 1)
        @test abs(y_big[2]^2 - ratio[2]) < 1.0e-14
        expected_big = setprecision(BigFloat, 256) do
            twopi = 2 * BigFloat(π)
            ψ1b = atan(BigFloat(imag(ratio[1])), BigFloat(real(ratio[1]))) / twopi
            ψ2b = (atan(BigFloat(imag(ratio[2])), BigFloat(real(ratio[2]))) / twopi + 1) / 2
            αb = ψ1b + BigFloat(k_big) * ψ2b
            αb -= round(αb)
            s, c = sincospi(2.0 * Float64(αb))
            ComplexF64(c, s)
        end
        @test abs(y_big[1] - expected_big) < 1.0e-13
    end

    @testset "P0.11a/b/c/d/f: newton, clusters, excess scale, Kahan subspace, undecided cert" begin
        @var x y
        # P0.11a: newton accepts exact singular zero and rejects underflowed false zero
        nr_sing = newton(System([x^2], [x]), [0.0])
        @test nr_sing.return_code === :success
        @test nr_sing.residual == 0.0
        nr_uf = newton(System([1.0e-200 * (1.0e-200 * (x - 1))], [x]), [0.0])
        @test nr_uf.return_code === :singular

        # P0.11b: clusters with rtol > 0.5 and NaN/Inf entries
        xs_c = [[1.0 + 0im], [3.5 + 0im], [NaN + 0im], [Inf + 0im]]
        # sigma_reldist([1], [3.5]) = 2.5 / 3.5 ≈ 0.714 < 0.8 (missed by old 2*rtol*1.0 window)
        @test HomotopyContinuation.HomotopyContinuationCore.clusters(xs_c, [1, 2, 3, 4]; rtol = 0.8) == [[1, 2]]

        # P0.11c: uncertified excess check with vanishing order-2 redundant equation
        F_vanish_ok = System([x^2, 1.0e15 * x^2], [x])
        @test excess_solution_check(F_vanish_ok, [0.0 + 0im]) !== :excess
        F_vanish_bad = System([x - 1, 1.0e-15 * (x - 1)^2 + 1.0e-10], [x])
        @test excess_solution_check(F_vanish_bad, [1.0 + 0im]) === :excess

        # P0.11d: Kahan matrix rank-deficiency detection in LinearSubspace
        # Unpivoted QR diagonal ratio s_k^(m-1) ≈ 2.6e-6 >> 1e-13, while cond(K) > 1e15 >> 1e13
        m_k = 90
        c_k, s_k = 0.5, sqrt(1 - 0.5^2)
        K = zeros(Float64, m_k, m_k)
        for i in 1:m_k
            si = s_k^(i - 1)
            K[i, i] = si
            for j in (i + 1):m_k
                K[i, j] = -c_k * si
            end
        end
        @test_throws ArgumentError LinearSubspace(K, zeros(m_k))

        # P0.11f: auto-tightening overlapping :undecided pairs in standalone certify & incremental
        F_close = System([x^2 - 1.0e-14], [x])
        pts_close = [[1.0e-7 + 0im], [-1.0e-7 + 0im], [1.0e-7 + 1.0e-16im]]
        C_close = certify(F_close, pts_close; level = :full)
        @test ncertified(C_close) == 3
        @test ndistinct_certified(C_close) == 2
        @test distinctness_proven(C_close)
        S_close = certify(F_close, pts_close; level = :full, summary = true)
        @test ndistinct_certified(S_close) == 2
        @test distinctness_proven(S_close)
        # Directly construct two overlapping coarse certificates whose boxes overlap without
        # containment (undecided) and verify _tighten_undecided_certificates! resolves them.
        F_sep = InterpretedSystem(System([x^2 - 1.0e-6], [x]))
        c1 = SolutionCertificate(
            1, true, true, 53, [1.0e-3 + 0im],
            [HomotopyContinuation.HomotopyContinuationCore.CDisk(1.0e-3 + 0im, 1.5e-3)],
            [HomotopyContinuation.HomotopyContinuationCore.CDisk(1.0e-3 + 0im, 1.8e-3)]
        )
        c2 = SolutionCertificate(
            2, true, true, 53, [-1.0e-3 + 0im],
            [HomotopyContinuation.HomotopyContinuationCore.CDisk(-1.0e-3 + 0im, 1.5e-3)],
            [HomotopyContinuation.HomotopyContinuationCore.CDisk(-1.0e-3 + 0im, 1.8e-3)]
        )
        @test HomotopyContinuation.Certification._certificate_relation(c1, c2) === :undecided
        cs_pair = [c1, c2]
        cls_before, und_before = HomotopyContinuation.HomotopyContinuationCore.distinct_classes(cs_pair)
        @test length(und_before) == 1 && Set(und_before[1]) == Set((1, 2))
        cc_sep = HomotopyContinuation.HomotopyContinuationCore.certify_cache(F_sep)
        cls_after, und_after = HomotopyContinuation.Certification._tighten_undecided_certificates!(
            cs_pair, und_before, cc_sep, nothing, true, 256
        )
        @test isempty(und_after)
        @test length(unique(cls_after)) == 2
        d_inc = DistinctCertifiedSolutions(F_sep)
        HomotopyContinuation.Certification._insert_certificate!(d_inc, c1; level = :full, max_precision = 256)
        ins_ok, ins_status, _, _ = HomotopyContinuation.Certification._insert_certificate!(d_inc, c2; level = :full, max_precision = 256)
        @test ins_ok && ins_status === :certified_distinct
        @test distinctness_proven(d_inc)
        @test length(d_inc) == 2
    end
end
