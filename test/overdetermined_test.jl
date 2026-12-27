using HomotopyContinuation.HCCore: retarget_subspaces!
using HomotopyContinuation.Certification: SquaredSystem
@testset "Overdetermined Systems, Subspaces & Geodesic Monodromy (WP-OD1..OD5)" begin

    # ------------------------------------------------------------------
    # 1. Overdetermined ParameterHomotopy tracking (scalar + BatchQR{8})
    # ------------------------------------------------------------------
    @testset "Overdetermined Tracking, Scaling & Off-Variety Rejection" begin
        @var x y z a b c
        # 6x3 overdetermined family: x^2=a, y^2=b, z^2=c + 3 redundant consistent combinations
        F_od = InterpretedSystem(
            System(
                [
                    x^2 - a,
                    y^2 - b,
                    z^2 - c,
                    x^2 + y^2 - (a + b),
                    y^2 + z^2 - (b + c),
                    x^2 + y^2 + z^2 - (a + b + c),
                ]; variables = [x, y, z], parameters = [a, b, c]
            )
        )
        p0 = ComplexF64[1.0 + 0.2im, 2.0 - 0.3im, 3.0 + 0.1im]
        q1 = ComplexF64[4.0 - 0.1im, 9.0 + 0.2im, 16.0 - 0.4im]
        starts = vec(
            [
                ComplexF64[s1 * sqrt(p0[1]), s2 * sqrt(p0[2]), s3 * sqrt(p0[3])]
                    for s1 in (-1, 1), s2 in (-1, 1), s3 in (-1, 1)
            ]
        )
        H = ParameterHomotopy(F_od, p0, q1)

        # Scalar track
        T = Tracker(H)
        r1 = track(T, starts[1])
        @test is_success(r1)
        @test abs(r1.x[1]^2 - q1[1]) < 1.0e-12

        for result in (solve(H, starts), solve(Solver(H), starts))
            @test length(solutions(result)) == 8
            @test isnothing(result.certification)
        end

        # 8-wide SIMD BatchQR{8} full solve + overdetermined certification
        R = solve(H, starts; certify = :full)
        @test length(solutions(R)) == 8
        @test R.certification !== nothing
        @test count(is_certified, R.certification.certificates) == 8
        @test length(R.certification.classes) == 8

        # 2^{+-30} row + column scaling invariance
        @var u1 u2 u3 pa pb pc
        c1, c2, c3 = exp2(30), 1.0, exp2(-30)
        rs = [exp2(-30), exp2(30), 1.0, exp2(-25), exp2(25), exp2(-15)]
        v1, v2, v3 = u1 / c1, u2 / c2, u3 / c3
        F_sc = InterpretedSystem(
            System(
                [
                    rs[1] * (v1^2 - pa),
                    rs[2] * (v2^2 - pb),
                    rs[3] * (v3^2 - pc),
                    rs[4] * (v1^2 + v2^2 - pa - pb),
                    rs[5] * (v2^2 + v3^2 - pb - pc),
                    rs[6] * (v1^2 + v2^2 + v3^2 - pa - pb - pc),
                ]; variables = [u1, u2, u3], parameters = [pa, pb, pc]
            )
        )
        starts_sc = vec(
            [
                ComplexF64[s1 * sqrt(p0[1]) * c1, s2 * sqrt(p0[2]) * c2, s3 * sqrt(p0[3]) * c3]
                    for s1 in (-1, 1), s2 in (-1, 1), s3 in (-1, 1)
            ]
        )
        R_sc = solve(ParameterHomotopy(F_sc, p0, q1), starts_sc; certify = :full)
        @test length(solutions(R_sc)) == 8
        @test count(is_certified, R_sc.certification.certificates) == 8

        # Off-variety least-squares trap: consistent at p = 0, strictly inconsistent at p = 1
        @var w1 w2 d
        F_trap = InterpretedSystem(
            System(
                [
                    w1^2 - 1,
                    w2^2 - 1,
                    w1 + w2 - 2 + d, # vanishes at (1, 1) when d = 0, inconsistent when d = 1
                ]; variables = [w1, w2], parameters = [d]
            )
        )
        H_trap = ParameterHomotopy(F_trap, ComplexF64[0.0], ComplexF64[1.0])
        # Scalar track must reject the least-squares minimum
        r_trap = track(Tracker(H_trap), ComplexF64[1.0, 1.0])
        @test !is_success(r_trap)
        # 8-wide BatchQR{8} solve must reject all 8 copies
        R_trap = solve(H_trap, fill(ComplexF64[1.0, 1.0], 8); certify = :full)
        @test isempty(solutions(R_trap))
        # Direct overdetermined certify must reject the least-squares stationary point
        c_trap = certify(F_trap, [ComplexF64[1.0, 1.0]], ComplexF64[1.0]; level = :full)
        @test count(is_certified, c_trap.certificates) == 0
    end

    # ------------------------------------------------------------------
    # 2. Overdetermined Certification, Basis Switching & square_up
    # ------------------------------------------------------------------
    @testset "Overdetermined Certification, Arb Clusters & square_up" begin
        # 2a. Zero-gradient excess row (y*z vanishes to 2nd order at y = z = 0)
        @var x y z
        F_zgrad = InterpretedSystem(
            System(
                [
                    y * z,
                    y^2 + z^2,
                    x - 1,
                    y,
                    z,
                ]; variables = [x, y, z]
            )
        )
        # Perturb z slightly by 1e-22 as happens after numerical solves
        pt_zg = ComplexF64[1.0, 1.0e-22 + 2.0e-22im, -3.0e-22 + 1.0e-22im]
        cz = certify(F_zgrad, [pt_zg]; level = :full)
        @test count(is_certified, cz.certificates) == 1
        @test is_real(cz.certificates[1])

        # 2b. Basis switching when default S0 drops rank at a second root
        @var u v
        # At (0, 1): grad(u^2) = [0, 0], grad(u*(v-1)) = [0, 0] -> only rows 3, 4 have rank 2!
        # At (1, 0): grad(v^2) = [0, 0] -> rows 1, 2, 3 have rank 2!
        F_sw = InterpretedSystem(
            System(
                [
                    u * (u - 1),
                    v * (v - 1),
                    u + v - 1,
                    u^2 + v^2 - 1,
                ]; variables = [u, v]
            )
        )
        c_sw = certify(F_sw, [ComplexF64[1.0, 0.0], ComplexF64[0.0, 1.0]]; level = :full)
        @test count(is_certified, c_sw.certificates) == 2
        @test length(c_sw.classes) == 2

        # 2c. 10^-9 clustered overdetermined Arb certification
        @var s1 s2
        ε = 1.0e-9
        F_cl = InterpretedSystem(
            System(
                [
                    (s1 - 1.0) * (s1 - (1.0 + ε)),
                    s2 - 2.0,
                    (s1 - 1.0) * (s1 - (1.0 + ε)) + (s2 - 2.0)^2,
                    s1 * (s2 - 2.0),
                ]; variables = [s1, s2]
            )
        )
        c_cl = certify(F_cl, [ComplexF64[1.0, 2.0], ComplexF64[1.0 + ε, 2.0]]; level = :full)
        @test count(is_certified, c_cl.certificates) == 2
        @test length(c_cl.classes) == 2

        # 2d. square_up(:matroid & :dense) + excess_solution_check + solve(:excess_solution)
        @var a b t
        # Overdetermined 3x2 system: a^2 = 1, b^2 = 1, a + b = 2 -> only (1, 1) is a true root,
        # while a squared random linear combination has 4 roots (1 true + 3 excess)!
        F_ex = InterpretedSystem(
            System(
                [
                    a^2 - 1,
                    b^2 - 1,
                    a + b - 2,
                ]; variables = [a, b]
            )
        )
        sq_mat = square_up(F_ex; mode = :matroid, seed = 42)
        sq_den = square_up(F_ex; mode = :dense, seed = 42)
        @test size(sq_mat) == (2, 2)
        @test size(sq_den) == (2, 2)
        @test excess_solution_check(sq_mat, ComplexF64[1.0, 1.0]) === :true_solution
        @test !is_excess_solution(sq_mat, ComplexF64[1.0, 1.0])
        @test excess_solution_check(sq_mat, ComplexF64[-1.0, -1.0]) === :excess
        @test is_excess_solution(sq_mat, ComplexF64[-1.0, -1.0])
        @test is_excess_solution(sq_den, ComplexF64[1.0, -1.0])

        # Parameterized SquaredSystem solve: track 4 starts -> 1 true + 3 :excess_solution
        @var p1 p2 p3
        F_ex_p = InterpretedSystem(
            System(
                [
                    a^2 - p1,
                    b^2 - p2,
                    a + b - p3,
                ]; variables = [a, b], parameters = [p1, p2, p3]
            )
        )
        sq_p = square_up(F_ex_p; mode = :dense, seed = 7)
        R_sq_m = monodromy_solve(
            sq_p.squared, ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 2.0];
            workers = 1, seed = 1
        )
        @test nsolutions(R_sq_m) == 4
        # Now track all 4 roots of the squared system with `SquaredSystem` in `ParameterHomotopy`:
        # `_filter_excess_solutions!` must keep 1 true root and mark 3 as `:excess_solution`!
        H_sq = ParameterHomotopy(sq_p, ComplexF64[1.0, 1.0, 2.0], ComplexF64[1.0, 1.0, 2.0])
        numerical = solve(H_sq, solutions(R_sq_m))
        @test length(solutions(numerical)) == 1
        @test nexcess_solutions(numerical) == 3
        @test isnothing(numerical.certification)
        R_filt = solve(H_sq, solutions(R_sq_m); certify = :full)
        @test length(solutions(R_filt)) == 1
        @test nexcess_solutions(R_filt) == 3
        @test nfailed(R_filt) == 0
    end

    # ------------------------------------------------------------------
    # 3. LinearSubspace Geometry & Geodesic Subspace Homotopies (WP-OD4)
    # ------------------------------------------------------------------
    @testset "LinearSubspace & Geodesic Subspace Homotopies" begin
        rng = Random.Xoshiro(12345)

        # 3a. Construction, dimensions, coord_change, translate, intersect, geodesic
        L = rand_subspace(6; codim = 2, rng)
        @test ambient_dim(L) == 6
        @test codim(L) == 2
        @test dim(L) == 4
        @test !is_linear(L)
        x_in = L.u0 + L.Y * randn(rng, ComplexF64, 4)
        @test norm(L.A * x_in - L.b) < 1.0e-13
        v_in = coord_change(L, Extrinsic, Intrinsic, x_in)
        @test norm(coord_change(L, Intrinsic, Extrinsic, v_in) - x_in) < 1.0e-13

        # rand_subspace(x; codim) passes through x
        x_pt = randn(rng, ComplexF64, 5)
        Lx = rand_subspace(x_pt; codim = 2, rng)
        @test norm(Lx.A * x_pt - Lx.b) < 1.0e-13
        @test norm(
            coord_change(
                Lx, Intrinsic, Extrinsic,
                coord_change(Lx, Extrinsic, Intrinsic, x_pt)
            ) - x_pt
        ) < 1.0e-13

        # translate & intersect
        δ = randn(rng, ComplexF64, 5)
        Lt = translate(Lx, δ; ambient = true)
        @test norm(Lt.A * (x_pt + δ) - Lt.b) < 1.0e-13
        L1 = rand_subspace(5; codim = 2, rng)
        L2 = rand_subspace(5; codim = 1, rng)
        L12 = intersect(L1, L2)
        @test codim(L12) == 3 && dim(L12) == 2
        @test norm(L1.A * L12.u0 - L1.b) < 1.0e-12
        @test norm(L2.A * L12.u0 - L2.b) < 1.0e-12

        # Products: both descriptions, orthonormality and more than two factors
        P12 = L1 × L2
        @test (dim(P12), codim(P12), ambient_dim(P12)) == (dim(L1) + dim(L2), 3, 10)
        xy = [L1.u0 + L1.Y * randn(rng, ComplexF64, 3); L2.u0 + L2.Y * randn(rng, ComplexF64, 4)]
        @test norm(P12(xy)) < 1.0e-12
        @test norm(P12.A * (P12.u0 + P12.Y * randn(rng, ComplexF64, 7)) - P12.b) < 1.0e-12
        @test P12.A * P12.A' ≈ I && P12.Y' * P12.Y ≈ I && norm(P12.Y' * P12.u0) < 1.0e-12
        point = LinearSubspace([1 0; 0 1], [2, 3])
        P3 = point × LinearSubspace(zeros(0, 2)) × L1
        @test (dim(P3), ambient_dim(P3)) == (2 + dim(L1), 9)
        @test eltype(point × point) == Float64 && (point × point).u0 ≈ [2, 3, 2, 3]
        @test dim(rand_subspace(3; dim = 1) × rand_subspace(2; dim = 1)) == 2

        # 3b. atan-stabilized grassmannian_svd tiny-angle accuracy
        n_g, k_g = 6, 5
        Q0 = Matrix(qr(randn(rng, ComplexF64, n_g, n_g)).Q)
        U_base = Q0[:, 1:k_g]
        V_perp = Q0[:, (k_g + 1):n_g]
        # Build exact perturbation at angle θ = 1e-12 (cos(θ) loses all digits at 1e-8!)
        θ_tiny = 1.0e-12
        U_pert = copy(U_base)
        U_pert[:, 1] = cos(θ_tiny) * U_base[:, 1] + sin(θ_tiny) * V_perp[:, 1]
        g_tiny = HomotopyContinuation.HCCore.grassmannian_svd(U_base, U_pert)
        @test abs(maximum(g_tiny.Θ) - θ_tiny) / θ_tiny < 1.0e-3

        # Two different angles whose cosines both round to one.
        V_close = intrinsic_subspace(Matrix{Float64}(I, 4, 2))
        W_close = intrinsic_subspace([I(2); 1.0e-9 .* [5 5; 1 -1]])
        g_close = geodesic(V_close, W_close)
        @test norm(W_close.A * g_close(1).Y) < 1.0e-14
        @test g_close.svd.Θ ≈ atan.(sqrt(2) * 1.0e-9 .* [1, 5]) atol = 1.0e-15
        @var xc[1:4]
        F_close = System([xc[1] - 1, xc[2] - 2]; variables = xc)
        H_close = IntrinsicSubspaceHomotopy(F_close, V_close, W_close; complex_twist = :none)
        frame = H_close.Q_cos * Diagonal(cos.(H_close.Θ)) + H_close.Q_sin * Diagonal(sin.(H_close.Θ))
        @test norm(frame - H_close.γ_start) < 1.0e-14

        # 3c. Real pair complex unitary twist escapes Gr_R(k, n) while keeping endpoints exact
        V_real = LinearSubspace(Matrix(qr(randn(rng, 5, 2)).Q)', randn(rng, 2))
        W_real = LinearSubspace(Matrix(qr(randn(rng, 5, 2)).Q)', randn(rng, 2))
        @test geodesic_distance(V_real, W_real) > 0
        @var xv[1:5]
        F_quad5 = InterpretedSystem(
            System(
                [
                    xv[1]^2 + xv[2]^2 - 1, xv[3]^2 + xv[4]^2 - 1,
                    xv[5]^2 + xv[1] * xv[3] - 1, xv[2] * xv[4] + xv[5] - 1,
                ]; variables = xv
            )
        )
        H_tw = ExtrinsicSubspaceHomotopy(F_quad5, V_real, W_real; complex_twist = :auto, rng)
        # At c = 0.5, the twisted matrix A(0.5) must have nonzero imaginary part
        A_mid = zeros(ComplexF64, 2, 5); b_mid = zeros(ComplexF64, 2)
        HomotopyContinuation.HCCore._eval_extrinsic_Ab!(
            A_mid, b_mid, H_tw.P_cos, H_tw.P_sin, H_tw.Θ, H_tw.b0, H_tw.b1,
            ComplexF64(0.5), H_tw.arc_alpha
        )
        @test maximum(abs ∘ imag, A_mid) > 1.0e-3

        # 3d. 16-path BatchQR{8} parity across Extrinsic, Intrinsic, Projective & retarget_subspaces!
        @var yv[1:6]
        # 4 quadrics in C^6 defining a smooth 2-fold of degree 16
        F_2fold = InterpretedSystem(
            System(
                [
                    yv[1]^2 + 2 * yv[2]^2 + 3 * yv[5]^2 - 1,
                    yv[2]^2 + 2 * yv[3]^2 + 3 * yv[6]^2 - 1,
                    yv[3]^2 + 2 * yv[4]^2 + yv[1] * yv[5] - 1,
                    yv[4]^2 + 2 * yv[1]^2 + yv[2] * yv[6] - 1,
                ]; variables = yv
            )
        )
        # Use diagonal slice y5 = 0, y6 = 0 where all 16 roots are trivial!
        A_diag = ComplexF64[0 0 0 0 1 0; 0 0 0 0 0 1]
        b_diag = ComplexF64[0.0, 0.0]
        L_start = LinearSubspace(A_diag, b_diag)
        # Solve 4 linear equations in (y1^2, y2^2, y3^2, y4^2) = [1 2 0 0; 0 1 2 0; 0 0 1 2; 2 0 0 1] \ 1 = 1/3
        r_sq = ComplexF64[1 / 3, 1 / 3, 1 / 3, 1 / 3]
        starts_16 = vec(
            [
                ComplexF64[
                    s1 * sqrt(r_sq[1]), s2 * sqrt(r_sq[2]), s3 * sqrt(r_sq[3]),
                    s4 * sqrt(r_sq[4]), 0.0, 0.0,
                ]
                    for s1 in (-1, 1), s2 in (-1, 1), s3 in (-1, 1), s4 in (-1, 1)
            ]
        )
        L_tgt1 = rand_subspace(6; codim = 2, rng)
        L_tgt2 = rand_subspace(6; codim = 2, rng)

        R_ext = solve(
            F_2fold, starts_16; start_subspace = L_start, target_subspace = L_tgt1,
            intrinsic = false, certify = :full
        )
        R_int = solve(
            F_2fold, starts_16; start_subspace = L_start, target_subspace = L_tgt1,
            intrinsic = true, projective = false, certify = :full
        )
        R_prj = solve(
            F_2fold, starts_16; start_subspace = L_start, target_subspace = L_tgt1,
            intrinsic = true, projective = true, certify = :full
        )
        @test length(solutions(R_ext)) == 16 && count(is_certified, R_ext.certification.certificates) == 16
        @test length(solutions(R_int)) == 16 && count(is_certified, R_int.certification.certificates) == 16
        @test length(solutions(R_prj)) == 16 && count(is_certified, R_prj.certification.certificates) == 16
        for R in (R_ext, R_int, R_prj)
            @test all(r -> start_solution(r) == starts_16[path_number(r)], path_results(R))
        end
        # Verify all three formulations find the exact same 16 target points
        sols_ext = solutions(R_ext)
        for s in solutions(R_int)
            @test minimum(z -> norm(z - s), sols_ext) < 1.0e-10
        end
        for s in solutions(R_prj)
            @test minimum(z -> norm(z - s), sols_ext) < 1.0e-10
        end

        # Verify retarget_subspaces! reuse moves L_tgt1 -> L_tgt2 cleanly
        H_re = ExtrinsicSubspaceHomotopy(F_2fold, L_start, L_tgt1; rng)
        retarget_subspaces!(H_re, L_tgt1, L_tgt2; rng)
        R_re = solve(H_re, sols_ext; certify = :full)
        @test length(solutions(R_re)) == 16
        @test count(is_certified, R_re.certification.certificates) == 16
    end

    # ------------------------------------------------------------------
    # 4. Overdetermined Monodromy, Geodesic Slice Monodromy & Decompose
    # ------------------------------------------------------------------
    @testset "Overdetermined & Geodesic Slice Monodromy (WP-OD5)" begin
        # 4a. Unseeded overdetermined parameterized monodromy_solve + verify_completeness
        @var x y z a b c
        F_od = System(
            [
                x^2 - a, y^2 - b, z^2 - c,
                x^2 + y^2 - a - b, y^2 + z^2 - b - c, x^2 + y^2 + z^2 - a - b - c,
            ]; variables = [x, y, z], parameters = [a, b, c]
        )
        R_od = monodromy_solve(F_od; workers = 1, seed = 11)
        @test nsolutions(R_od) == 8
        @test count(is_certified, certification(R_od).certificates) == 8
        @test verify_completeness(R_od; workers = 1) === true

        # 4b. Unseeded Demazure 5-point essential matrix (16x9, 10 roots) + verify_completeness
        @var E[1:3, 1:3] p_ep[1:4, 1:5] c_ch[1:9]
        G = E * transpose(E)
        trG = sum(E[i, j]^2 for i in 1:3, j in 1:3)
        detE = E[1, 1] * (E[2, 2] * E[3, 3] - E[2, 3] * E[3, 2]) - E[1, 2] * (E[2, 1] * E[3, 3] - E[2, 3] * E[3, 1]) +
            E[1, 3] * (E[2, 1] * E[3, 2] - E[2, 2] * E[3, 1])
        dem = vcat([detE], vec(2 * G * E - trG * E))
        epi = [
            sum(
                (i == 3 ? 1 : p_ep[i + 2, k]) * E[i, j] * (j == 3 ? 1 : p_ep[j, k])
                    for i in 1:3, j in 1:3
            ) for k in 1:5
        ]
        evec = vec(E)
        chart = sum(c_ch[i] * evec[i] for i in 1:9) - 1
        F_5pt = System(
            vcat(dem, epi, [chart]);
            variables = evec, parameters = vcat(vec(p_ep), c_ch)
        )
        R_5pt = monodromy_solve(F_5pt; workers = 1, seed = 1)
        @test nsolutions(R_5pt) == 10
        @test count(is_certified, certification(R_5pt).certificates) == 10
        @test verify_completeness(R_5pt; workers = 1) === true

        # 4c. Unseeded parameterless LinearSubspace geodesic monodromy on twisted cubic (3x4, deg 3)
        @var t0 t1 t2 t3
        F_tc = System(
            [t0 * t2 - t1^2, t1 * t3 - t2^2, t0 * t3 - t1 * t2];
            variables = [t0, t1, t2, t3]
        )
        R_tc = monodromy_solve(F_tc; dim = 2, projective = false, workers = 1, seed = 1)
        @test nsolutions(R_tc) == 3
        @test is_complete(R_tc)
        @test trace_error(R_tc) < 1.0e-12
        @test count(is_certified, certification(R_tc).certificates) == 3
        # The projective curve has dimension 1
        @test nsolutions(monodromy_solve(F_tc; dim = 1, workers = 1, seed = 1)) == 3
        # Downstream geodesic specialization solve(R_tc, L_new)
        L_tc_new = rand_subspace(4; codim = 2, rng = Random.Xoshiro(99))
        @test isnothing(solve(R_tc, L_tc_new; workers = 1).certification)
        S_tc = solve(R_tc, L_tc_new; workers = 1, certify = :full)
        @test length(solutions(S_tc)) == 3
        @test count(is_certified, S_tc.certification.certificates) == 3
        # Certification on the exact slice can resolve uncertainty in intrinsic coordinates.
        @test ndistinct_certified(S_tc.certification) == 3
        @test isempty(S_tc.unsure)

        # 4d. Homogeneous overdetermined Grassmannian Gr(2, 6) in P^14 (15 Plucker quadrics, dim 9, deg 14)
        @var g[1:15]
        a, b, c, d, e, f, h, i_, j, k, l, m, n, o, p = g
        # Note: standard alphabetical order a..o matches Plucker coordinates p_{12}..p_{56}
        a_, b_, c_, d_, e_, f_, g_, h_, i2, j_, k_, l_, m_, n_, o_ = g
        F_gr26 = System(
            [
                a_ * j_ - b_ * g_ + c_ * f_, a_ * k_ - b_ * h_ + d_ * f_, a_ * l_ - b_ * i2 + e_ * f_,
                a_ * m_ - c_ * h_ + d_ * g_, a_ * n_ - c_ * i2 + e_ * g_, a_ * o_ - d_ * i2 + e_ * h_,
                b_ * m_ - c_ * k_ + d_ * j_, b_ * n_ - c_ * l_ + e_ * j_, b_ * o_ - d_ * l_ + e_ * k_,
                c_ * o_ - d_ * n_ + e_ * m_, f_ * m_ - g_ * k_ + h_ * j_, f_ * n_ - g_ * l_ + i2 * j_,
                f_ * o_ - h_ * l_ + i2 * k_, g_ * o_ - h_ * n_ + i2 * m_, j_ * o_ - k_ * n_ + l_ * m_,
            ]; variables = g
        )
        R_gr26 = monodromy_solve(F_gr26; dim = 9, projective = false, workers = 1, seed = 1)
        @test nsolutions(R_gr26) == 14
        @test is_complete(R_gr26)
        @test trace_error(R_gr26) < 1.0e-12
        @test count(is_certified, certification(R_gr26).certificates) == 14

        # 4e. Overdetermined reducible witness decomposition (`monodromy_decompose!`)
        # Union of twisted cubic (deg 3) and a line {t2 = t3 = 0} (deg 1) in C^4:
        # Wait — simplest exact overdetermined union of two irreducible curves in C^3 (4 eqs):
        # C1: {x^2 - y = 0, x^3 - z = 0} (deg 3) union C2: {x - 1 = 0, y + 2 = 0} (deg 1)
        # Cut out by 4 pairwise products of their generators -> 4x3 overdetermined, deg 3 + 1 = 4!
        @var cx cy cz
        g1 = [cx^2 - cy, cx * cy - cz, cy^2 - cx * cz]
        g2 = [cx - 1, cy + 2]
        F_red = System([p1 * p2 for p1 in g1 for p2 in g2]; variables = [cx, cy, cz])
        rng_d = Random.Xoshiro(2026)
        L_red = rand_subspace(3; codim = 1, rng = rng_d)
        # Compute exact witness points on L_red: 3 on C1 (a0*t + a1*t^2 + a2*t^3 = b0) + 1 on C2
        A_r = L_red.A; b_r = L_red.b[1]
        # C1: (t, t^2, t^3) => A_r[1,3]*t^3 + A_r[1,2]*t^2 + A_r[1,1]*t - b_r = 0
        c3, c2, c1, c0 = A_r[1, 3], A_r[1, 2], A_r[1, 1], -b_r
        # Companion matrix eigenvalues give all 3 roots of cubic cleanly
        comp = ComplexF64[0 0 -c0 / c3; 1 0 -c1 / c3; 0 1 -c2 / c3]
        ts = eigvals(comp)
        W_pts = Vector{ComplexF64}[ComplexF64[t, t^2, t^3] for t in ts]
        # C2: x = 1, y = -2 => z = (b_r - A_r[1,1] + 2*A_r[1,2]) / A_r[1,3]
        push!(W_pts, ComplexF64[1.0, -2.0, (b_r - A_r[1, 1] + 2 * A_r[1, 2]) / A_r[1, 3]])
        dec = monodromy_decompose!(F_red, W_pts, L_red; workers = 1, seed = 7)
        @test sort(length.(dec.components)) == [1, 3]
        @test all(dec.verified)
        @test all(e -> e < 1.0e-12, dec.trace_errors)

        # 4e'. One equation has zero gradient along the whole path (x*z on the plane x = z = 0)
        @var px py pz pw
        F_van = System([px * pz, px * pw, py * pz]; variables = [px, py, pz, pw])
        rng_v = Random.Xoshiro(714)
        for _ in 1:5
            V, W = (rand_subspace(4; codim = 2, rng = rng_v) for _ in 1:2)
            y0, w0 = V.A[:, [2, 4]] \ V.b
            r = solve(F_van, [ComplexF64[0, y0, 0, w0]]; start_subspace = V, target_subspace = W)
            @test nsolutions(r) == 1
            sol = only(solutions(r))
            @test norm(W.A * sol - W.b) < 1.0e-10
            @test abs(sol[1]) + abs(sol[3]) < 1.0e-10
        end

        # 4f. Zero internal HomotopyContinuation-vs-HomotopyContinuation method ambiguities
        amb = filter(p -> p[1].module == HomotopyContinuation && p[2].module == HomotopyContinuation, Test.detect_ambiguities(HomotopyContinuation))
        @test isempty(amb)
    end
end
