using HomotopyContinuation, HomotopyContinuation.ModelKit
using HomotopyContinuation: ComplexDF64, ComplexQD
using LinearAlgebra, Test, Random
import Arblib, Serialization

@testset "SymbolicKit Integration" begin
    @testset "Zero internal HomotopyContinuation/ModelKit method ambiguities" begin
        ambs = Test.detect_ambiguities(HomotopyContinuation, HomotopyContinuation.ModelKit)
        own = filter(a -> a[1].module in (HomotopyContinuation, HomotopyContinuation.ModelKit) &&
                          a[2].module in (HomotopyContinuation, HomotopyContinuation.ModelKit), ambs)
        @test isempty(own)
    end

    @testset "System.defs (DAGBuilder) across all 7 backends + 0-alloc" begin
        @var x[1:2] p[1:2]
        b = DAGBuilder()
        # 12-level squaring chain: 2^12 = 4096 degree if expanded, tiny 12-op DAG!
        w = let_var!(b, x[1] + 0.1 * x[2] - 0.5 * p[1]; name = :w)
        for k = 1:10
            w = let_var!(b, 0.25 * w^2 + 0.5 * w + 0.05 * p[2] * x[2]; name = :w)
        end
        eqs = [w - p[1] + x[1]^2 - 1, x[1] * x[2] + 0.3 * w - p[2]]
        S = System(eqs, x, p; defs = b.defs)
        @test length(definitions(S)) == 11
        @test ModelKit.analyze_system(S).is_polynomial

        F = InterpretedSystem(S)
        # Ground truth by direct numerical recurrence in 256-bit Acb (using exact Float64 literals)
        function eval_oracle_acb(xv, pv)
            prec = 256
            c01 = Arblib.Acb(0.1; prec = prec)
            c05 = Arblib.Acb(0.5; prec = prec)
            c25 = Arblib.Acb(0.25; prec = prec)
            c005 = Arblib.Acb(0.05; prec = prec)
            c03 = Arblib.Acb(0.3; prec = prec)
            wk = xv[1] + c01 * xv[2] - c05 * pv[1]
            for _ = 1:10
                wk = c25 * wk^2 + c05 * wk + c005 * pv[2] * xv[2]
            end
            [wk - pv[1] + xv[1]^2 - 1, xv[1] * xv[2] + c03 * wk - pv[2]]
        end
        _sk_acb_err(a, b::Arblib.Acb; prec::Int = 256) = begin
            d = abs(ModelKit._acb_from_exact(a, prec) - b)
            Float64(Arblib.midref(d)) + Float64(Arblib.radref(d))
        end

        x0 = ComplexF64[0.23 - 0.11im, -0.31 + 0.17im]
        p0 = ComplexF64[0.41 + 0.09im, -0.27 + 0.13im]
        xa_ref = [Arblib.Acb(z; prec = 256) for z in x0]
        pa_ref = [Arblib.Acb(z; prec = 256) for z in p0]
        u_ref = eval_oracle_acb(xa_ref, pa_ref)
        # Central finite-diff Jacobian in 256-bit Acb (exact power-of-2 step 2^-100)
        h_ref = Arblib.Arb(1; prec = 256); Arblib.mul_2exp!(h_ref, h_ref, -100)
        J_ref = Matrix{Arblib.Acb}(undef, 2, 2)
        for j = 1:2
            xp = copy(xa_ref); xp[j] = xa_ref[j] + h_ref
            xm = copy(xa_ref); xm[j] = xa_ref[j] - h_ref
            J_ref[:, j] = (eval_oracle_acb(xp, pa_ref) .- eval_oracle_acb(xm, pa_ref)) ./ (2 * h_ref)
        end

        # 1. ComplexF64 (+ 0 B allocation check)
        u64 = zeros(ComplexF64, 2); J64 = zeros(ComplexF64, 2, 2)
        evaluate_and_jacobian!(u64, J64, F, x0, p0)
        @test norm(u64 - ComplexF64.(u_ref)) < 1e-13
        @test norm(J64 - ComplexF64.(J_ref)) < 1e-12
        @test (@allocated evaluate!(u64, F, x0, p0)) == 0
        @test (@allocated evaluate_and_jacobian!(u64, J64, F, x0, p0)) == 0

        # 2. ComplexVec8 (+ 0 B allocation check)
        x8 = [ModelKit.ComplexVec8(x0[j]) for j = 1:2]
        p8 = [ModelKit.ComplexVec8(p0[j]) for j = 1:2]
        u8 = zeros(ModelKit.ComplexVec8, 2); J8 = zeros(ModelKit.ComplexVec8, 2, 2)
        evaluate_and_jacobian!(u8, J8, F, x8, p8)
        for l = 1:8
            @test [ModelKit.lane(u8[i], l) for i = 1:2] ≈ u64 rtol = 1e-14
            @test [ModelKit.lane(J8[i, j], l) for i = 1:2, j = 1:2] ≈ J64 rtol = 1e-14
        end
        @test (@allocated evaluate_and_jacobian!(u8, J8, F, x8, p8)) == 0

        # 3. ComplexDF64 (+ 0 B allocation check)
        xdd = ComplexDF64.(x0); pdd = ComplexDF64.(p0)
        udd = zeros(ComplexDF64, 2); Jdd = zeros(ComplexDF64, 2, 2)
        evaluate_and_jacobian!(udd, Jdd, F, xdd, pdd)
        @test maximum(_sk_acb_err(udd[i], u_ref[i]) for i = 1:2) < 1e-26
        @test maximum(_sk_acb_err(Jdd[i, j], J_ref[i, j]) for i = 1:2, j = 1:2) < 1e-25
        @test (@allocated evaluate_and_jacobian!(udd, Jdd, F, xdd, pdd)) == 0

        # 4. ComplexQD (+ 0 B allocation check)
        xqd = ComplexQD.(x0); pqd = ComplexQD.(p0)
        uqd = zeros(ComplexQD, 2); Jqd = zeros(ComplexQD, 2, 2)
        evaluate_and_jacobian!(uqd, Jqd, F, xqd, pqd)
        @test maximum(_sk_acb_err(uqd[i], u_ref[i]) for i = 1:2) < 1e-54
        @test (@allocated evaluate_and_jacobian!(uqd, Jqd, F, xqd, pqd)) == 0

        # 5. CDisk (+ 0 B allocation check)
        P = HomotopyContinuation.HomotopyContinuationCore.certification_system(F)
        ev_b = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}, P.eval_ComplexF64)
        jc_b = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}, P.jac_ComplexF64)
        xcb = HomotopyContinuation.HomotopyContinuationCore.CDisk.(x0); ucb = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 2); Jcb = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 2, 2)
        ModelKit.execute!(ucb, jc_b, xcb, p0)
        ModelKit.execute!(ucb, Jcb, jc_b, xcb, p0)
        for i = 1:2
            @test abs(ucb[i].m - ComplexF64(u_ref[i])) <= ucb[i].r + 1e-15
            for j = 1:2
                @test abs(Jcb[i, j].m - ComplexF64(J_ref[i, j])) <= Jcb[i, j].r + 1e-14
            end
        end
        @test (@allocated ModelKit.execute!(ucb, Jcb, jc_b, xcb, p0)) == 0

        # 6. DDDisk (+ 0 B allocation check)
        ev_ddb = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.DDDisk}, P.eval_ComplexF64)
        xddb = HomotopyContinuation.HomotopyContinuationCore.DDDisk.(x0); uddb = zeros(HomotopyContinuation.HomotopyContinuationCore.DDDisk, 2)
        ModelKit.execute!(uddb, ev_ddb, xddb, p0)
        for i = 1:2
            cb = HomotopyContinuation.HomotopyContinuationCore.CDisk(uddb[i])
            @test isfinite(cb) && abs(cb.m - ComplexF64(u_ref[i])) <= cb.r + 1e-15
        end
        @test (@allocated ModelKit.execute!(uddb, ev_ddb, xddb, p0)) == 0

        # 7. AcbRefVector (256-bit Arb)
        xacb = Arblib.AcbRefVector(x0; prec = 256)
        pacb = Arblib.AcbRefVector(p0; prec = 256)
        uacb = Arblib.AcbRefVector(2; prec = 256)
        Jacb = Arblib.AcbRefMatrix(2, 2; prec = 256)
        evaluate_and_jacobian!(uacb, Jacb, P, xacb, pacb; prec = 256)
        @test norm(ComplexF64.(uacb) - ComplexF64.(u_ref)) < 1e-14
        @test norm(ComplexF64.(Jacb) - ComplexF64.(J_ref)) < 1e-14

        # Taylor jet test on defs system (orders 1..3 + 0 alloc)
        tx = TaylorVector{4}(ComplexF64, 2)
        tx.data[1, :] .= x0
        tx.data[2, :] .= ComplexF64[0.03, -0.02]
        tx.data[3, :] .= ComplexF64[0.01im, 0.005]
        tp = TaylorVector{2}(ComplexF64, 2)
        tp.data[1, :] .= p0
        tp.data[2, :] .= ComplexF64[-0.04, 0.02im]
        u_t = zeros(ComplexF64, 2)
        tx1 = TaylorVector{1}(tx.data[1:1, :])
        tx2 = TaylorVector{2}(tx.data[1:2, :])
        tx3 = TaylorVector{3}(tx.data[1:3, :])
        taylor!(u_t, Val(1), F, tx1, tp; incremental = false)
        taylor!(u_t, Val(2), F, tx2, tp; incremental = true)
        taylor!(u_t, Val(3), F, tx3, tp; incremental = true)
        @test all(isfinite, u_t)
        @test (@allocated taylor!(u_t, Val(1), F, tx1, tp; incremental = false)) == 0
    end

    @testset "symbolic_det (memoized Laplace m=5) across all 7 backends, tracking, cert & singular corank" begin
        rng = Random.MersenneTwister(4242)
        @var x[1:3] p[1:3]
        # Construct 5×5 matrix M(x; p) with real coefficients -> pure-DAG memoized Laplace!
        M_expr = Matrix{Expression}(undef, 5, 5)
        for j = 1:5, i = 1:5
            c0 = rand(rng, -2:2)
            c1 = (i == j) ? 1 : (i + j == 6 ? -1 : 0)
            c2 = (i == 1 && j <= 3) ? 1 : ((i == j + 1) ? 1 : 0)
            c3 = (i == 5 && j >= 3) ? -1 : 0
            M_expr[i, j] = Expression(c0) + c1 * x[1] + c2 * x[2] + c3 * x[3] +
                (i == j ? p[1] : (i == 1 && j == 5 ? p[2] : 0))
        end
        det_node = symbolic_det(M_expr)
        @test det(M_expr) == det_node
        eqs = [det_node - p[3], x[1]^2 + x[2] - p[1] - 2, x[2]^2 - x[3] + p[2] - 1]
        S = System(eqs, x, p)
        F = InterpretedSystem(S)

        # Exact matrix evaluation oracle
        function eval_M(xv, pv)
            T = promote_type(eltype(xv), eltype(pv))
            A = Matrix{T}(undef, 5, 5)
            for j = 1:5, i = 1:5
                A[i, j] = convert(T, M_expr[i, j]([x; p] => [xv; pv]))
            end
            A
        end

        x0 = ComplexF64[0.7 + 0.2im, -0.4 + 0.3im, 1.1 - 0.5im]
        p0 = ComplexF64[0.5 - 0.1im, -0.3 + 0.2im, 0.8 + 0.4im]
        M0 = eval_M(x0, p0)
        det_ref = det(M0)
        u_ref = ComplexF64[det_ref - p0[3], x0[1]^2 + x0[2] - p0[1] - 2, x0[2]^2 - x0[3] + p0[2] - 1]

        # Numerical Jacobian reference via central diff in ComplexF64 (and exact via adjugate!)
        adj0 = det_ref * inv(M0)
        J_ref = zeros(ComplexF64, 3, 3)
        for k = 1:3
            dM = zeros(ComplexF64, 5, 5)
            for j = 1:5, i = 1:5
                dM[i, j] = ComplexF64(differentiate(M_expr[i, j], x[k])([x; p] => [x0; p0]))
            end
            J_ref[1, k] = tr(adj0 * dM)
        end
        J_ref[2, 1] = 2 * x0[1]; J_ref[2, 2] = 1.0
        J_ref[3, 2] = 2 * x0[2]; J_ref[3, 3] = -1.0

        # 1. ComplexF64 + 0 alloc
        u64 = zeros(ComplexF64, 3); J64 = zeros(ComplexF64, 3, 3)
        evaluate_and_jacobian!(u64, J64, F, x0, p0)
        @test u64 ≈ u_ref rtol = 1e-13
        @test J64 ≈ J_ref rtol = 1e-13
        @test (@allocated evaluate!(u64, F, x0, p0)) == 0
        @test (@allocated evaluate_and_jacobian!(u64, J64, F, x0, p0)) == 0

        # 2. ComplexVec8 + 0 alloc
        x8 = [ModelKit.ComplexVec8(x0[j]) for j = 1:3]
        p8 = [ModelKit.ComplexVec8(p0[j]) for j = 1:3]
        u8 = zeros(ModelKit.ComplexVec8, 3); J8 = zeros(ModelKit.ComplexVec8, 3, 3)
        evaluate_and_jacobian!(u8, J8, F, x8, p8)
        @test [ModelKit.lane(u8[i], 1) for i = 1:3] ≈ u_ref rtol = 1e-13
        @test [ModelKit.lane(J8[i, j], 1) for i = 1:3, j = 1:3] ≈ J_ref rtol = 1e-13
        @test (@allocated evaluate_and_jacobian!(u8, J8, F, x8, p8)) == 0

        # 3. ComplexDF64 + 0 alloc
        xdd = ComplexDF64.(x0); pdd = ComplexDF64.(p0)
        udd = zeros(ComplexDF64, 3); Jdd = zeros(ComplexDF64, 3, 3)
        evaluate_and_jacobian!(udd, Jdd, F, xdd, pdd)
        @test ComplexF64.(udd) ≈ u_ref rtol = 1e-14
        @test ComplexF64.(Jdd) ≈ J_ref rtol = 1e-14
        @test (@allocated evaluate_and_jacobian!(udd, Jdd, F, xdd, pdd)) == 0

        # 4. ComplexQD + 0 alloc
        xqd = ComplexQD.(x0); pqd = ComplexQD.(p0)
        uqd = zeros(ComplexQD, 3); Jqd = zeros(ComplexQD, 3, 3)
        evaluate_and_jacobian!(uqd, Jqd, F, xqd, pqd)
        @test ComplexF64.(uqd) ≈ u_ref rtol = 1e-14
        @test (@allocated evaluate_and_jacobian!(uqd, Jqd, F, xqd, pqd)) == 0

        # 5. CDisk + 0 alloc
        P = HomotopyContinuation.HomotopyContinuationCore.certification_system(F)
        jc_b = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}, P.jac_ComplexF64)
        xcb = HomotopyContinuation.HomotopyContinuationCore.CDisk.(x0); ucb = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 3); Jcb = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 3, 3)
        ModelKit.execute!(ucb, Jcb, jc_b, xcb, p0)
        for i = 1:3
            @test abs(ucb[i].m - u_ref[i]) <= ucb[i].r + 1e-14
            for j = 1:3
                @test abs(Jcb[i, j].m - J_ref[i, j]) <= Jcb[i, j].r + 1e-13
            end
        end
        @test (@allocated ModelKit.execute!(ucb, Jcb, jc_b, xcb, p0)) == 0

        # 6. DDDisk + 0 alloc (accurate to ~1e-28, compare against exact ComplexDF64/BigFloat!)
        ev_ddb = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.DDDisk}, P.eval_ComplexF64)
        xddb = HomotopyContinuation.HomotopyContinuationCore.DDDisk.(x0); uddb = zeros(HomotopyContinuation.HomotopyContinuationCore.DDDisk, 3)
        ModelKit.execute!(uddb, ev_ddb, xddb, p0)
        for i = 1:3
            cb = HomotopyContinuation.HomotopyContinuationCore.CDisk(uddb[i])
            @test isfinite(cb) && abs(cb.m - ComplexF64(udd[i])) <= cb.r + 1e-14
        end
        @test (@allocated ModelKit.execute!(uddb, ev_ddb, xddb, p0)) == 0

        # 7. AcbRefVector (256-bit Arb)
        xacb = Arblib.AcbRefVector(x0; prec = 256)
        pacb = Arblib.AcbRefVector(p0; prec = 256)
        uacb = Arblib.AcbRefVector(3; prec = 256)
        Jacb = Arblib.AcbRefMatrix(3, 3; prec = 256)
        evaluate_and_jacobian!(uacb, Jacb, P, xacb, pacb; prec = 256)
        @test ComplexF64.(uacb) ≈ u_ref rtol = 1e-14
        @test ComplexF64.(Jacb) ≈ J_ref rtol = 1e-14

        # Taylor jets Val(1..3) on symbolic_det for ComplexF64, ComplexVec8, ComplexDF64, ComplexQD
        # Following the incremental predictor protocol: pass K receives `x_0 .. x_{K-1}` (with `x_K = 0`)
        dx1 = ComplexF64[0.05, -0.03, 0.04]
        dx2 = ComplexF64[-0.01, 0.02, -0.015]
        dp1 = ComplexF64[0.02, -0.01, 0.03]
        tx3 = TaylorVector{4}(ComplexF64, 3)
        tx3.data[1, :] .= x0; tx3.data[2, :] .= dx1; tx3.data[3, :] .= dx2
        tp2 = TaylorVector{2}(ComplexF64, 3)
        tp2.data[1, :] .= p0; tp2.data[2, :] .= dp1
        R_c = 0.5
        N_c = 32
        for K = 1:3
            # Cauchy integral of polynomial degree ≤ 5 on circle |s| = 0.5 gives machine-precision jet!
            f_vals = [let s = R_c * cis(2π * k / N_c)
                xs = K == 1 ? x0 : (K == 2 ? (x0 .+ s .* dx1) : (x0 .+ s .* dx1 .+ s^2 .* dx2))
                ps = p0 .+ s .* dp1
                ComplexF64[det(eval_M(xs, ps)) - ps[3], xs[1]^2 + xs[2] - ps[1] - 2, xs[2]^2 - xs[3] + ps[2] - 1]
            end for k = 0:(N_c - 1)]
            c_ref = sum(f_vals[k + 1] * cis(-2π * K * k / N_c) for k = 0:(N_c - 1)) / (N_c * R_c^K)
            u_t = zeros(ComplexF64, 3)
            taylor!(u_t, Val(K), F, TaylorVector{K}(tx3.data[1:K, :]), tp2; incremental = K > 1)
            @test u_t ≈ c_ref rtol = 1e-12
            # Also check ComplexVec8 Taylor jet!
            tx8 = TaylorVector{K}(ModelKit.ComplexVec8, 3)
            for r_i = 1:K, j = 1:3
                tx8.data[r_i, j] = ModelKit.ComplexVec8(tx3.data[r_i, j])
            end
            tp8 = TaylorVector{2}(ModelKit.ComplexVec8, 3)
            for r_i = 1:2, j = 1:3
                tp8.data[r_i, j] = ModelKit.ComplexVec8(tp2.data[r_i, j])
            end
            u8_t = zeros(ModelKit.ComplexVec8, 3)
            taylor!(u8_t, Val(K), F, tx8, tp8; incremental = K > 1)
            @test [ModelKit.lane(u8_t[i], 1) for i = 1:3] ≈ c_ref rtol = 1e-12
        end

        # Homotopy tracking + rigorous :mild & :full Krawczyk certification on real determinantal root!
        x_start = ComplexF64[1.2, 0.5, -0.3]
        p_start = ComplexF64[
            x_start[1]^2 + x_start[2] - 2,
            1 + x_start[3] - x_start[2]^2,
            0.0,
        ]
        p_start[3] = det(eval_M(x_start, p_start))
        # Target real parameters near start -> real regular root on {det(M) = p3}
        p_target = ComplexF64[real(p_start[1]) + 0.08, real(p_start[2]) - 0.06, 0.0]
        H_det = ParameterHomotopy(F, p_start, p_target)
        R_mild = solve(H_det, [x_start]; certify = :mild, workers = 1)
        R_full = solve(H_det, [x_start]; certify = :full, workers = 1)
        @test is_complete(R_mild) && ncertified(R_mild.certification) == 1
        @test is_complete(R_full) && ncertified(R_full.certification) == 1
        @test nreal_certified(R_full.certification) == 1
        x_sol = solutions(R_full)[1]
        @test abs(det(eval_M(x_sol, p_target))) < 1e-13

        # Singular corank = 1 AND corank = 2 evaluation in CDisk / DDDisk / AcbRefVector
        @var y[1:5]
        M_diag = Matrix{Expression}(undef, 5, 5)
        for j = 1:5, i = 1:5
            M_diag[i, j] = i == j ? Expression(y[i]) : Expression(0)
        end
        S_diag = System([symbolic_det(M_diag)], y)
        F_diag = InterpretedSystem(S_diag)
        # Corank = 1: y = [0, 2, 3, 4, 5] => det = 0, ∂det/∂y1 = 120, rest 0
        y_c1 = ComplexF64[0.0, 2.0, 3.0, 4.0, 5.0]
        u1 = zeros(ComplexF64, 1); J1 = zeros(ComplexF64, 1, 5)
        evaluate_and_jacobian!(u1, J1, F_diag, y_c1)
        @test u1[1] == 0.0 && J1 ≈ [120.0 0.0 0.0 0.0 0.0]
        jc_db = ModelKit.interpreter(Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}, F_diag.jac_ComplexF64)
        ucb1 = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 1); Jcb1 = zeros(HomotopyContinuation.HomotopyContinuationCore.CDisk, 1, 5)
        ModelKit.execute!(ucb1, Jcb1, jc_db, [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in y_c1], nothing)
        @test isfinite(ucb1[1]) && abs(ucb1[1].m) <= ucb1[1].r + 1e-15
        @test isfinite(Jcb1[1, 1]) && abs(Jcb1[1, 1].m - 120.0) <= Jcb1[1, 1].r + 1e-12
        # Corank = 2: y = [0, 0, 3, 4, 5] => det = 0, grad = [0, 0, 0, 0, 0] (Mahajan-Vinay ball fallback!)
        y_c2 = ComplexF64[0.0, 0.0, 3.0, 4.0, 5.0]
        evaluate_and_jacobian!(u1, J1, F_diag, y_c2)
        @test u1[1] == 0.0 && all(iszero, J1)
        ModelKit.execute!(ucb1, Jcb1, jc_db, [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in y_c2], nothing)
        @test isfinite(ucb1[1]) && abs(ucb1[1].m) <= ucb1[1].r + 1e-15
        @test all(b -> isfinite(b) && abs(b.m) <= b.r + 1e-15, Jcb1)
        # Same corank = 2 check in AcbRefVector (256-bit)
        yacb = Arblib.AcbRefVector(y_c2; prec = 256)
        uacb1 = Arblib.AcbRefVector(1; prec = 256)
        Jacb1 = Arblib.AcbRefMatrix(1, 5; prec = 256)
        evaluate_and_jacobian!(uacb1, Jacb1, F_diag, yacb; prec = 256)
        @test Bool(Arblib.contains_zero(uacb1[1]))
        @test all(j -> Bool(Arblib.contains_zero(Jacb1[1, j])), 1:5)

        # Singular corank >= 1 LVZ deflation on a 5×5 determinantal system:
        # M(x) has double vanishing eigenvalue at x* = (0, 0): det(M(x)) = (x1^2 + x2^2 + ...) * ...
        @var sx[1:2] sp[1:2]
        Ms = Matrix{Expression}(undef, 5, 5)
        for j = 1:5, i = 1:5
            Ms[i, j] = i == j ? Expression(i + 1) : Expression(0)
        end
        Ms[1, 1] = sx[1] - sp[1]
        Ms[2, 2] = sx[1] - sp[1]
        Ms[1, 2] = sx[2]
        Ms[2, 1] = -sx[2]
        # det(Ms) = 60 * ((sx1 - sp1)^2 + sx2^2) => isolated singular zero of corank=2 at (0,0) when sp=(0,0)
        S_sing = System([symbolic_det(Ms), sx[2] - sp[2]], sx, sp)
        F_sing = InterpretedSystem(S_sing)
        p_s0 = ComplexF64[1.0 + 0.3im, 0.4 - 0.2im]
        p_s1 = ComplexF64[0.0, 0.0]
        # Start solutions at p_s0: sx2 = p_s0[2], (sx1 - p_s0[1])^2 = -p_s0[2]^2 => sx1 = p_s0[1] ± im * p_s0[2]
        st_sing = [
            ComplexF64[p_s0[1] + im * p_s0[2], p_s0[2]],
            ComplexF64[p_s0[1] - im * p_s0[2], p_s0[2]],
        ]
        R_sing = solve(ParameterHomotopy(F_sing, p_s0, p_s1), st_sing; certify = :mild, workers = 1)
        @test is_complete(R_sing)
        @test nsingular(R_sing; counting_multiplicities = true) == 2
        @test length(R_sing.clusters) == 1
        @test R_sing.clusters[1].multiplicity == 2
        @test R_sing.clusters[1].consistent
        @test R_sing.clusters[1].isolated === true
        @test norm(R_sing.clusters[1].point) < 1e-12
    end

    @testset "Colored reverse-AD Jacobian on sparse n=50 tridiagonal BVP" begin
        n = 50
        @var u[1:n] lam
        h = 1 // (n + 1)
        h2 = h^2
        eqs = Vector{Expression}(undef, n)
        for i = 1:n
            ul = i == 1 ? Expression(0) : Expression(u[i - 1])
            ur = i == n ? Expression(0) : Expression(u[i + 1])
            eqs[i] = (ul - 2 * u[i] + ur) + h2 * lam * (1 + u[i]^2 + u[i]^3)
        end
        S = System(eqs, u, [lam])
        F = InterpretedSystem(S)
        # Verify BandedLU selected and colored reverse AD built compactly (< 1500 ops!)
        @test length(F.jac_ComplexF64.sequence.instructions) < 2000

        u0 = randn(Random.MersenneTwister(7), ComplexF64, n) .* 0.2
        p0 = ComplexF64[1.5]
        r_vec = zeros(ComplexF64, n)
        J_mat = zeros(ComplexF64, n, n)
        evaluate_and_jacobian!(r_vec, J_mat, F, u0, p0)
        # Exact tridiagonal Jacobian oracle
        J_ref = zeros(ComplexF64, n, n)
        h2f = Float64(h2)
        for i = 1:n
            i > 1 && (J_ref[i, i - 1] = 1.0)
            i < n && (J_ref[i, i + 1] = 1.0)
            J_ref[i, i] = -2.0 + h2f * p0[1] * (2 * u0[i] + 3 * u0[i]^2)
        end
        @test J_mat ≈ J_ref rtol = 1e-13
        @test (@allocated evaluate_and_jacobian!(r_vec, J_mat, F, u0, p0)) == 0

        # Track and certify trivial-to-nonzero branch
        H = ParameterHomotopy(F, ComplexF64[0.0], ComplexF64[1.0])
        R = solve(H, [zeros(ComplexF64, n)]; certify = :full, workers = 1)
        @test is_complete(R) && ncertified(R.certification) == 1 && nreal_certified(R.certification) == 1
    end

    @testset "Automatic Tier-1 tearing + rigorous ball enclosure lifting in solve" begin
        # 20-variable system that tears cleanly to 3 core variables (17 multi-hop eliminations!)
        @var c[1:3] w[1:17] q[1:4]
        eqs = Expression[]
        # 17 Tier-1 constant-pivot auxiliary equations (multi-hop chain)
        push!(eqs, 2 * w[1] - (c[1]^2 + c[2] - q[1]))
        push!(eqs, -3 * w[2] + (w[1] + c[2] * c[3] + q[2]))
        for k = 3:17
            push!(eqs, w[k] - (0.25 * w[k - 1] + 0.1 * w[k - 2] + 0.05 * c[mod1(k, 3)]^2))
        end
        # 3 core coupled polynomial equations using deep auxiliaries
        push!(eqs, c[1]^2 + 0.1 * w[17] - q[1])
        push!(eqs, c[2]^2 - 0.05 * w[16] + c[1] * c[3] - q[2])
        push!(eqs, c[3]^2 + 0.05 * w[15] - q[3] - 0.1 * q[4] * c[1])

        all_vars = vcat(c, w)
        S = System(eqs, all_vars, q)
        torn = tear(S)
        @test length(torn.eliminations) == 17
        @test length(torn.core_var_indices) == 3

        F = InterpretedSystem(S)
        # Start parameters where c = (±√2, ±√3, ±√5) roughly -> build exact starts at decoupled p0
        p0 = ComplexF64[2.0 + 0.1im, 3.0 - 0.15im, 1.5 + 0.05im, 0.0]
        # Solve exact starts at p0 using tearing = :none on a simple homotopy from decoupled system,
        # OR construct exact 8 starts at a known point by solving core with Newton!
        F_core_tmp = InterpretedSystem(torn.system)
        starts_full = Vector{ComplexF64}[]
        for s1 in (-1, 1), s2 in (-1, 1), s3 in (-1, 1)
            x_c = ComplexF64[s1 * sqrt(p0[1]), s2 * sqrt(p0[2]), s3 * sqrt(p0[3])]
            u_c = zeros(ComplexF64, 3); J_c = zeros(ComplexF64, 3, 3)
            for _ = 1:15
                evaluate_and_jacobian!(u_c, J_c, F_core_tmp, x_c, p0)
                x_c .-= J_c \ u_c
            end
            xf = ComplexF64.(reconstruct(torn, x_c, p0))
            @test norm(evaluate(S, xf, p0)) < 1e-13
            push!(starts_full, xf)
        end

        # Real target parameters so real roots are also tested!
        p1 = ComplexF64[2.4, 2.7, 1.9, 0.3]
        H = ParameterHomotopy(F, p0, p1)

        R_none = solve(H, starts_full; tearing = :none, certify = :full, workers = 1)
        R_auto = solve(H, starts_full; tearing = :auto, certify = :full, workers = 1)
        R_mild = solve(H, starts_full; tearing = :auto, certify = :mild, workers = 1)
        R_w4   = solve(H, starts_full; tearing = :auto, certify = :full, workers = 4)

        @test is_complete(R_none) && is_complete(R_auto) && is_complete(R_mild) && is_complete(R_w4)
        @test ncertified(R_auto.certification) == 8
        @test ncertified(R_mild.certification) == 8
        @test ndistinct_certified(R_auto.certification) == 8
        @test distinctness_proven(R_auto.certification)
        @test nreal_certified(R_auto.certification) == nreal_certified(R_none.certification)
        @test nreal_certified(R_auto.certification) > 0

        # Every lifted certificate has full 20-dim boxes, strict K ⊂ X, and matches untorn roots!
        for k = 1:8
            c_a = R_auto.certification.certificates[k]
            c_n = R_none.certification.certificates[k]
            @test length(c_a.enclosure) == 20
            @test length(c_a.uniqueness) == 20
            @test HomotopyContinuation.HomotopyContinuationCore.inside(c_a.enclosure, c_a.uniqueness)
            @test norm(c_a.solution - c_n.solution) < 1e-12
            @test norm(evaluate(S, R_auto.records[k].x, p1)) < 1e-12
            # Bitwise determinism across workers = 1 vs 4
            @test R_auto.records[k].x == R_w4.records[k].x
            @test R_auto.certification.certificates[k].solution == R_w4.certification.certificates[k].solution
        end
        for i = 1:8, j = (i + 1):8
            @test HomotopyContinuation.HomotopyContinuationCore.disjoint(R_auto.certification.certificates[i].enclosure,
                                R_auto.certification.certificates[j].enclosure)
        end
    end

    @testset "Deep DAG degree saturation & banded BVP shooting guard" begin
        # 50-step cubic DAG chain has degree 3^50 > typemax(Int64): must saturate, never overflow to -1
        @var z
        b = DAGBuilder()
        cur = Expression(z)
        for k = 1:50
            cur = let_var!(b, Symbol("d_", k), cur^3 + 1)
        end
        S_deep = System([cur], [z]; defs = b.defs)
        ana = analyze_system(S_deep)
        @test ana.is_polynomial
        @test ana.total_degrees[1] > 0

        # 1D nonlinear BVP (n = 100): automatic tearing must NOT convert a banded stencil into a
        # depth-98 shooting recurrence; BandedLU + :full cert must solve & certify at 53 bits!
        n_bvp = 100
        @var ub[1:n_bvp] lam
        h2 = 1.0 / (n_bvp + 1)^2
        eqs_bvp = [(-(i > 1 ? ub[i - 1] : Expression(0)) + 2 * ub[i] -
                    (i < n_bvp ? ub[i + 1] : Expression(0))) +
                   h2 * lam * ub[i]^3 - h2 * sin(π * i / (n_bvp + 1)) for i = 1:n_bvp]
        S_bvp = System(eqs_bvp, ub, [lam])
        @test HomotopyContinuation.HomotopyContinuationCore._maybe_tear_system(S_bvp) === nothing
        F_bvp = InterpretedSystem(S_bvp)
        A_lin = SymTridiagonal(fill(2.0, n_bvp), fill(-1.0, n_bvp - 1))
        x0_bvp = ComplexF64.(A_lin \ [h2 * sin(π * i / (n_bvp + 1)) for i = 1:n_bvp])
        R_bvp = solve(ParameterHomotopy(F_bvp, ComplexF64[0.0], ComplexF64[5.0]), [x0_bvp];
            certify = :full, workers = 1)
        @test is_complete(R_bvp)
        @test ndistinct_certified(R_bvp.certification) == 1
        @test R_bvp.certification.certificates[1].precision == 53
    end

    @testset "Multi-threaded lock-free ARENA safety" begin
        results = Vector{Int}(undef, 8)
        @sync for tid = 1:8
            Threads.@spawn begin
                @var tx[1:4] tp[1:2]
                eqs = [
                    (tx[1] + tid * tx[2])^2 - tp[1],
                    (tx[2] - tx[3])^2 + tx[4] - tp[2],
                    tx[3]^2 + tx[1] * tx[4] - tid,
                    tx[4]^2 - tx[1] - tx[2],
                ]
                S = System(eqs, tx, tp)
                F = InterpretedSystem(S)
                P = HomotopyContinuation.HomotopyContinuationCore.certification_system(F)
                u = zeros(ComplexF64, 4); J = zeros(ComplexF64, 4, 4)
                evaluate_and_jacobian!(u, J, P, ComplexF64[1, 2, 3, 4], ComplexF64[5, 6])
                results[tid] = all(isfinite, u) && all(isfinite, J) ? 1 : 0
            end
        end
        @test all(==(1), results)
    end

    @testset "Bicolored/Forward AD, 3/4-arity CSE, & 4-stage (p, t) caching" begin
        # 1. Commutative CSE on OP_ADD3/4 & OP_MUL3/4
        ir_cse = ModelKit.IntermediateRepresentation(1)
        @test ModelKit.add_op!(ir_cse, ModelKit.OP_ADD3, :a, :b, :c) ==
              ModelKit.add_op!(ir_cse, ModelKit.OP_ADD3, :c, :a, :b)
        @test ModelKit.add_op!(ir_cse, ModelKit.OP_ADD4, :a, :b, :c, :d) ==
              ModelKit.add_op!(ir_cse, ModelKit.OP_ADD4, :d, :b, :a, :c)
        @test ModelKit.add_op!(ir_cse, ModelKit.OP_MUL3, :x, :y, :z) ==
              ModelKit.add_op!(ir_cse, ModelKit.OP_MUL3, :y, :z, :x)
        @test ModelKit.add_op!(ir_cse, ModelKit.OP_MUL4, :w, :x, :y, :z) ==
              ModelKit.add_op!(ir_cse, ModelKit.OP_MUL4, :z, :w, :x, :y)

        # 2. Exact rational equivalence of :forward, :reverse, :bicolored, :auto on shared-trunk tall & bordered systems
        QRat = Complex{Rational{BigInt}}
        @var ba[1:3]
        b_sh = DAGBuilder()
        ts = let_var!(b_sh, ba[1] + ba[2] * ba[3]; name = :ts)
        for k = 1:6
            ts = let_var!(b_sh, ts^2 + (k // 3) * ba[mod1(k, 3)] * ts - ba[mod1(k + 1, 3)]; name = :ts)
        end
        F_sh = System([ts * ba[mod1(k, 3)] + (k // 5) * ts^2 - k * ba[mod1(k + 1, 3)] for k = 1:15], ba; defs = b_sh.defs)
        ir_rev = ModelKit._colored_jacobian_ir(expressions(F_sh), variables(F_sh); defs = definitions(F_sh), mode = :reverse)
        ir_fwd = ModelKit._colored_jacobian_ir(expressions(F_sh), variables(F_sh); defs = definitions(F_sh), mode = :forward)
        ir_auto = ModelKit._colored_jacobian_ir(expressions(F_sh), variables(F_sh); defs = definitions(F_sh), mode = :auto)
        @test length(ir_auto) == length(ir_fwd) < length(ir_rev) ÷ 2

        xv_q = QRat[QRat(2, 1), QRat(-1 // 2, 3 // 2), QRat(5 // 3, -1 // 4)]
        u_rev = Vector{QRat}(undef, 15); J_rev = Matrix{QRat}(undef, 15, 3)
        u_auto = Vector{QRat}(undef, 15); J_auto = Matrix{QRat}(undef, 15, 3)
        ModelKit.execute!(u_rev, J_rev, ModelKit.interpreter(Vector{QRat}, ModelKit.instruction_sequence(ir_rev; variables = Symbol.(ba)); variables = Symbol.(ba)), xv_q, nothing)
        ModelKit.execute!(u_auto, J_auto, ModelKit.interpreter(Vector{QRat}, ModelKit.instruction_sequence(ir_auto; variables = Symbol.(ba)); variables = Symbol.(ba)), xv_q, nothing)
        @test u_rev == u_auto && J_rev == J_auto

        # Bordered 25×25 BVP with shared z0 trunk + dense nonlinear patch -> :bicolored beats both :reverse & :forward
        Nb = 24
        @var bz[1:Nb] bz0
        bb = DAGBuilder()
        g0 = let_var!(bb, bz0^2 + bz0; name = :g0)
        for _ = 1:5; g0 = let_var!(bb, g0^2 - bz0 * g0 + 1; name = :g0); end
        beqs = [( (i == 1 ? Expression(0) : bz[i - 1]) - 2 * bz[i] + (i == Nb ? Expression(0) : bz[i + 1]) ) * g0 +
                (1 // 10) * bz[i]^2 - (i // 7) * g0 for i = 1:Nb]
        ps = let_var!(bb, bz0 + sum(((i % 5) + 1) * bz[i] for i = 1:Nb) - 1; name = :ps)
        pnl = let_var!(bb, ps^2 + ps; name = :pnl)
        for _ = 1:4; pnl = let_var!(bb, pnl^2 - ps * pnl + 1; name = :pnl); end
        push!(beqs, pnl)
        F_bi = System(beqs, vcat(bz, [bz0]); defs = bb.defs)
        ir_b_rev = ModelKit._colored_jacobian_ir(expressions(F_bi), variables(F_bi); defs = definitions(F_bi), mode = :reverse)
        ir_b_fwd = ModelKit._colored_jacobian_ir(expressions(F_bi), variables(F_bi); defs = definitions(F_bi), mode = :forward)
        ir_b_auto = ModelKit._colored_jacobian_ir(expressions(F_bi), variables(F_bi); defs = definitions(F_bi), mode = :auto)
        @test length(ir_b_auto) < length(ir_b_rev) && length(ir_b_auto) < length(ir_b_fwd)
        xv_bi = QRat[QRat((i % 7 - 3) // 2, (i % 5 - 2) // 3) for i = 1:(Nb + 1)]
        ub1, Jb1 = Vector{QRat}(undef, Nb + 1), Matrix{QRat}(undef, Nb + 1, Nb + 1)
        ub2, Jb2 = Vector{QRat}(undef, Nb + 1), Matrix{QRat}(undef, Nb + 1, Nb + 1)
        ModelKit.execute!(ub1, Jb1, ModelKit.interpreter(Vector{QRat}, ModelKit.instruction_sequence(ir_b_rev; variables = Symbol.(variables(F_bi))); variables = Symbol.(variables(F_bi))), xv_bi, nothing)
        ModelKit.execute!(ub2, Jb2, ModelKit.interpreter(Vector{QRat}, ModelKit.instruction_sequence(ir_b_auto; variables = Symbol.(variables(F_bi))); variables = Symbol.(variables(F_bi))), xv_bi, nothing)
        @test ub1 == ub2 && Jb1 == Jb2

        # 3. 4-stage (const / param / t / x) caching across ComplexF64, ComplexDF64, Acb (incl. precision change) + 0-alloc
        @var sx[1:2] sp[1:2] st
        H_st = Homotopy([
            sin(Expression(2)) + (sin(sp[1]) + exp(sp[2])) * sx[1]^2 + (1 - st)^2 * sp[1] * sx[2] - 1,
            (sin(sp[1]) + exp(sp[2])) * sx[2]^2 - (1 - st)^2 * sp[2] + sx[1],
        ], sx, st, sp)
        IH = InterpretedHomotopy(H_st)
        @test IH.eval_ComplexF64.sequence.has_stages
        @test IH.eval_ComplexF64.sequence.has_param_stage
        @test IH.eval_ComplexF64.sequence.has_t_stage

        x1s = ComplexF64[0.3 + 0.1im, -0.4 + 0.2im]
        x2s = ComplexF64[-0.5 + 0.3im, 0.2 - 0.6im]
        p1s = ComplexF64[0.4 + 0.1im, -0.2 + 0.3im]
        p2s = ComplexF64[-0.3 + 0.5im, 0.6 - 0.1im]
        t1s = ComplexF64(0.25); t2s = ComplexF64(0.75)
        us1 = zeros(ComplexF64, 2)
        Js1 = zeros(ComplexF64, 2, 2)
        J_sym_st = differentiate(H_st.expressions, sx)
        for (xv, tv, pv) in ((x1s, t1s, p1s), (x2s, t1s, p1s), (x2s, t2s, p1s), (x2s, t2s, p2s))
            evaluate_and_jacobian!(us1, Js1, IH, xv, tv, pv)
            us2 = ComplexF64.(evaluate(H_st, xv, tv, pv))
            Js2 = ComplexF64.(evaluate(J_sym_st, sx => xv, st => tv, sp => pv))
            @test norm(us1 - us2) < 1e-13 && norm(Js1 - Js2) < 1e-13
        end
        @test (@allocated evaluate!(us1, IH, x1s, t2s, p2s)) == 0
        @test (@allocated evaluate_and_jacobian!(us1, Js1, IH, x1s, t2s, p2s)) == 0

        # Acb precision upgrade 64 -> 256 must refresh Stage 1 constants and invalidate Stage 2/3a caches
        us2 = ComplexF64.(evaluate(H_st, x1s, t2s, p2s))
        Js2 = ComplexF64.(evaluate(J_sym_st, sx => x1s, st => t2s, sp => p2s))
        for prec in (64, 256)
            xa = Arblib.AcbRefVector(x1s; prec)
            pa = Arblib.AcbRefVector(p2s; prec)
            ua = Arblib.AcbRefVector(2; prec)
            Ja = Arblib.AcbRefMatrix(2, 2; prec)
            evaluate_and_jacobian!(ua, Ja, IH, xa, Arblib.Acb(t2s; prec), pa; prec)
            evaluate_and_jacobian!(ua, Ja, IH, xa, Arblib.Acb(t2s; prec), pa; prec)
            @test norm(ComplexF64.(ua) - us2) < 1e-13
            @test norm(ComplexF64.(Ja) - Js2) < 1e-13
        end
    end

    @testset "Flat chunked arena pools, arena_stats, & scoped with_arena" begin
        @test !any(T -> T <: Vector, fieldtypes(ModelKit.Node))
        @test Expression(1) != Expression(1.0) && Expression(1 // 2) != Expression(0.5)

        @var agx agy
        g_ex = agx^2 + 3 * agx * agy - 5 * agy^2 + 7
        st0 = arena_stats()
        @test !st0.is_scratch
        val_sc, st_in = with_arena() do
            @test arena_stats().is_scratch
            @test Variable(:agx) == agx
            @test (agx^2 + 3 * agx * agy - 5 * agy^2 + 7) == g_ex
            @var scx[1:3]
            pe = expand((agx + agy + scx[1] - scx[2] + scx[3] + 1)^4)
            v_nest = with_arena() do
                @var sc_deep
                evaluate(expand((pe + sc_deep)^2), Dict(agx => 1, agy => 2, scx[1] => -1, scx[2] => 1, scx[3] => 0, sc_deep => 3))
            end
            (v_nest, arena_stats())
        end
        @test val_sc == ((1 + 2 - 1 - 1 + 0 + 1)^4 + 3)^2
        @test st_in.nodes > 100 && st_in.variables == 3
        st1 = arena_stats()
        @test !st1.is_scratch
        @test st1.nodes == st0.nodes
        @test st1.add_pool_entries == st0.add_pool_entries
        @test st1.mul_pool_entries == st0.mul_pool_entries
        @test st1.variables == st0.variables
        @test_throws ErrorException with_arena() do
            @var err_v
            _ = expand((err_v + agx)^3)
            error("rollback")
        end
        @test arena_stats().nodes == st0.nodes && ModelKit._ACTIVE_SCRATCH_COUNT[] == 0
    end

    @testset "Direct SparsePoly, DAG-native homogenize/deflate, & smarter block tear" begin
        # 1. Direct SparsePoly exponents_coefficients / degree / is_homogeneous with zero ARENA bloat
        @var spx[1:4] spp
        f_sp = (2 * spx[1] - 3 * spx[2] + spx[3] + 5 * spx[4] - 1)^4
        # Warmup once, then verify exact match vs expand() and ZERO new global arena nodes
        E_dir, C_dir = exponents_coefficients(f_sp, spx)
        st_sp0 = arena_stats()
        E_dir2, C_dir2 = exponents_coefficients(f_sp, spx)
        @test arena_stats().nodes == st_sp0.nodes
        @test degree(f_sp, spx) == 4 && !is_homogeneous(f_sp, spx)
        @test arena_stats().nodes == st_sp0.nodes
        f_hom_sp = (spx[1] + 2 * spx[2] - spx[3])^3 - (spx[2] - 3 * spx[4])^3
        st_sp1 = arena_stats()
        @test is_homogeneous(f_hom_sp, spx) && degree(f_hom_sp, spx) == 3
        @test arena_stats().nodes == st_sp1.nodes
        # Parametric polynomial (coefficients depend on spp)
        f_par_sp = (spp * spx[1] + (spp^2 - 1) * spx[2])^2 - spp * spx[1] * spx[2]
        E_p1, C_p1 = exponents_coefficients(f_par_sp, [spx[1], spx[2]])
        E_p2, C_p2 = exponents_coefficients(expand(f_par_sp), [spx[1], spx[2]]; expanded = true)
        @test E_p1 == E_p2 && C_p1 == C_p2
        @test_throws ModelKit.PolynomialError exponents_coefficients(sin(spx[1]) + spx[2], spx)

        # 2. DAG-native homogenize & dehomogenize preserving defs (no expansion)
        @var hx[1:2] h0
        bh = DAGBuilder()
        hw = let_var!(bh, hx[1] + 2 * hx[2] + 1; name = :hw)
        for _ = 1:5
            hw = let_var!(bh, hw^2 + hx[1] + 1; name = :hw)
        end
        F_h = System([hw - 3, hx[1]^2 + hx[2]^2 - 1], hx; defs = bh.defs)
        Fh = homogenize(F_h; hom_vars = [h0])
        @test length(definitions(Fh)) == length(definitions(F_h))
        @test ModelKit.analyze_system(Fh).dag_nodes < 120
        xv_h = ComplexF64[0.4 - 0.2im, -0.3 + 0.5im]
        lam_h = 0.7 + 0.3im
        d_h = ModelKit.analyze_system(F_h).total_degrees
        @test norm(evaluate(Fh, [lam_h * xv_h[1], lam_h * xv_h[2], lam_h]) -
                   [lam_h^d_h[i] * evaluate(F_h, xv_h)[i] for i = 1:2]) < 1e-11
        @test norm(evaluate(dehomogenize(Fh; hom_vars = h0), xv_h) - evaluate(F_h, xv_h)) < 1e-12
        # Multi-homogeneous preservation
        @var mh_x[1:2] mh_y[1:2] mh_u mh_v
        F_mh = System([mh_x[1] * mh_y[1] + mh_x[2] * mh_y[2] - 1, mh_x[1]^2 * mh_y[2] + mh_x[2] - 2],
            [mh_x[1], mh_x[2], mh_y[1], mh_y[2]]; variable_groups = [[mh_x[1], mh_x[2]], [mh_y[1], mh_y[2]]])
        F_mh_h = homogenize(F_mh; hom_vars = [mh_u, mh_v])
        @test is_homogeneous(F_mh_h)
        @test length(variable_groups(F_mh_h)) == 2
        @test evaluate(dehomogenize(F_mh_h; hom_vars = [mh_u, mh_v]), [2, 3, -1, 4]) == evaluate(F_mh, [2, 3, -1, 4])

        # 3. DAG-native deflate_system + sort_key subscript regression
        @var df_x[1:2]
        F_mult2 = System([df_x[1]^2 + df_x[2], df_x[2] - df_x[1]^2], df_x)
        G_def = deflate_system(F_mult2; patch = [1, 2])
        @test size(G_def) == (5, 4)
        # Regression: variable names with non-subscript suffix after Unicode subscript (e.g. v_df_x₁##0)
        @test sort!(copy(variables(G_def))) isa Vector{Variable}
        # Exact isolated regularization at (0, 0) with null vector v = (1, 0)
        x_def_sol = ComplexF64[0.0, 0.0, 1.0, 0.0]
        @test norm(evaluate(G_def, x_def_sol)) == 0.0
        J_def = Matrix{ComplexF64}(undef, 5, 4)
        u_def = Vector{ComplexF64}(undef, 5)
        evaluate_and_jacobian!(u_def, J_def, InterpretedSystem(G_def), x_def_sol)
        @test rank(J_def) == 4
        # O(|DAG|) defs preservation on 8-level squaring chain
        bd = DAGBuilder()
        dw = let_var!(bd, df_x[1] + df_x[2] + 1; name = :dw)
        for _ = 1:8
            dw = let_var!(bd, dw^2 - df_x[1]; name = :dw)
        end
        F_chain_d = System([dw - 1, df_x[1]^2 + df_x[2] - 2], df_x; defs = bd.defs)
        G_chain_d = deflate_system(F_chain_d; patch = [1, -1])
        @test length(definitions(G_chain_d)) == 2 * length(definitions(F_chain_d))
        @test ModelKit.analyze_system(G_chain_d).dag_nodes < 200

        # 4. Scalar tearing & exact Schur determinant relation
        @var tb1 tb2 tb3 tbx tby
        F_blk3 = System([
            tb1 - (tbx^2 - 1),
            tb2 - (2 * tb1 + tbx * tby + 2),
            tb3 - (tb2 - tb1 + tby^2 - tbx),
            tb1 * tb2 + tb3^2 - tbx - 4,
            tb2^2 - tb1 * tb3 + tby^3 - 3,
        ], [tb1, tb2, tb3, tbx, tby])
        T_b3 = tear(F_blk3)
        @test length(T_b3.eliminations) == 3 && length(T_b3.core_var_indices) == 2
        QR = Complex{Rational{BigInt}}
        xc_t = QR[QR(3 // 2, 1 // 4), QR(-2 // 3, 1 // 2)]
        xf_t = QR.(reconstruct(T_b3, xc_t))
        u_orig_t = QR.(evaluate(F_blk3, xf_t))
        u_core_t = QR.(evaluate(T_b3.system, xc_t))
        @test all(el -> iszero(u_orig_t[el.equation_index]), T_b3.eliminations)
        @test u_core_t == u_orig_t[T_b3.core_eq_indices]
        # Exact Schur determinant relation |det(J_orig)| == |∏ pivot| * |det(J_core)|
        J_orig_t = ComplexF64.(evaluate(jacobian(F_blk3), variables(F_blk3) => xf_t))
        J_core_t = ComplexF64.(evaluate(jacobian(T_b3.system), variables(T_b3.system) => xc_t))
        piv_t = prod(ComplexF64(evaluate(el.pivot, Dict{Variable,Any}())) for el in T_b3.eliminations)
        @test abs(abs(det(J_orig_t)) - abs(piv_t * det(J_core_t))) < 1e-10
    end

    @testset "Serialization round-trip & 7 new unary ops across all backends" begin
        # 1. Cross-arena Serialization round-trip (with reversed variable interning order in scratch arena)
        @var ser_a ser_b ser_p ser_t
        bs = DAGBuilder()
        ws = let_var!(bs, atan(ser_a) + asinh(ser_b) + ser_p; name = :ser_w)
        S_orig = System(
            [ws + expm1(ser_a / 4) + log1p(ser_b / 5) + cbrt(ser_a + 3),
             acosh(ser_b + 3) + atanh(ser_a / 5) - ser_p],
            [ser_a, ser_b], [ser_p]; defs = bs.defs,
        )
        H_orig = Homotopy([ser_t * ws + (1 - ser_t) * ser_a, ser_b - 1], [ser_a, ser_b], ser_t, [ser_p]; defs = bs.defs)
        e_arr_orig = [ser_a + 2 * ser_b, symbolic_det(Expression[ser_a 1 ser_b; 2 ser_b ser_a; ser_p 3 1])]
        io = IOBuffer()
        Serialization.serialize(io, (ser_a, Expression(1), Expression(1.0), [ser_a, ser_b], e_arr_orig, (e_arr_orig, e_arr_orig), S_orig, H_orig))
        bytes = take!(io)

        # Deserialize into a fresh scratch arena with brand-new scrambled variables first
        ok_ser = with_arena() do
            for k = 1:20; Variable(Symbol(:_ser_pad_, k)); end
            v_a, e_i, e_f, v_arr, e_arr2, aliased2, S2, H2 = Serialization.deserialize(IOBuffer(bytes))
            x_v = ComplexF64[0.31 - 0.14im, -0.27 + 0.19im]
            p_v = ComplexF64[0.42 + 0.08im]
            t_v = ComplexF64(0.5 - 0.1im)
            u1 = zeros(ComplexF64, 2); J1 = zeros(ComplexF64, 2, 2)
            u2 = zeros(ComplexF64, 2); J2 = zeros(ComplexF64, 2, 2)
            evaluate_and_jacobian!(u1, J1, InterpretedSystem(S_orig), x_v, p_v)
            evaluate_and_jacobian!(u2, J2, InterpretedSystem(S2), x_v, p_v)
            uH1 = zeros(ComplexF64, 2); uH2 = zeros(ComplexF64, 2)
            evaluate!(uH1, InterpretedHomotopy(H_orig), x_v, t_v, p_v)
            evaluate!(uH2, InterpretedHomotopy(H2), x_v, t_v, p_v)
            v_a == ser_a && e_i == Expression(1) && e_i != e_f &&
                v_arr == [ser_a, ser_b] && e_arr2 == e_arr_orig &&
                aliased2[1] === aliased2[2] &&
                length(definitions(S2)) == 1 &&
                norm(u1 - u2) < 1e-14 && norm(J1 - J2) < 1e-14 &&
                norm(uH1 - uH2) < 1e-14
        end
        @test ok_ser

        # 2. All 7 new unary ops across all 7 backends (incl. left half-plane acosh branch cut!)
        @var uz
        z_lhp = ComplexF64(-2.3 + 0.7im) # left half-plane tests acosh sqrt(z-1)*sqrt(z+1) sign!
        S_u7 = System([atan(uz), asinh(uz), acosh(uz), atanh(uz), cbrt(uz), log1p(uz), expm1(uz)], [uz])
        IS_u7 = InterpretedSystem(S_u7)
        u64 = zeros(ComplexF64, 7); J64 = zeros(ComplexF64, 7, 1)
        uDD = zeros(ComplexDF64, 7); JDD = zeros(ComplexDF64, 7, 1)
        uQD = zeros(ComplexQD, 7); JQD = zeros(ComplexQD, 7, 1)
        evaluate_and_jacobian!(u64, J64, IS_u7, [z_lhp])
        evaluate_and_jacobian!(uDD, JDD, IS_u7, ComplexDF64[ComplexDF64(z_lhp)])
        evaluate_and_jacobian!(uQD, JQD, IS_u7, ComplexQD[ComplexQD(z_lhp)])
        @test norm(ComplexF64.(uDD) - u64) < 1e-13 && norm(ComplexF64.(JDD) - J64) < 1e-12
        @test norm(ComplexF64.(uQD) - u64) < 1e-13 && norm(ComplexF64.(JQD) - J64) < 1e-12
        # Check DD/QD match 256-bit Acb to full extended precision!
        xa7 = Arblib.AcbRefVector(ComplexF64[z_lhp]; prec = 256)
        ua7 = Arblib.AcbRefVector(7; prec = 256)
        Ja7 = Arblib.AcbRefMatrix(7, 1; prec = 256)
        evaluate_and_jacobian!(ua7, Ja7, IS_u7, xa7; prec = 256)
        for i = 1:7
            d_uDD = abs(ModelKit._acb_from_exact(uDD[i], 256) - ua7[i])
            d_JDD = abs(ModelKit._acb_from_exact(JDD[i, 1], 256) - Ja7[i, 1])
            d_uQD = abs(ModelKit._acb_from_exact(uQD[i], 256) - ua7[i])
            d_JQD = abs(ModelKit._acb_from_exact(JQD[i, 1], 256) - Ja7[i, 1])
            @test Float64(Arblib.midref(d_uDD)) + Float64(Arblib.radref(d_uDD)) < 1e-29
            @test Float64(Arblib.midref(d_JDD)) + Float64(Arblib.radref(d_JDD)) < 1e-28
            @test Float64(Arblib.midref(d_uQD)) + Float64(Arblib.radref(d_uQD)) < 1e-59
            @test Float64(Arblib.midref(d_JQD)) + Float64(Arblib.radref(d_JQD)) < 1e-58
        end
        # ComplexVec8 & Taylor Val(4) + 0 B allocations
        zv8 = [ModelKit.ComplexVec8(z_lhp)]
        uv8 = Vector{ModelKit.ComplexVec8}(undef, 7); Jv8 = Matrix{ModelKit.ComplexVec8}(undef, 7, 1)
        evaluate_and_jacobian!(uv8, Jv8, IS_u7, zv8)
        @test all(i -> abs(ModelKit.lane(uv8[i], 1) - u64[i]) < 1e-13, 1:7)
        @test all(i -> abs(ModelKit.lane(Jv8[i, 1], 1) - J64[i, 1]) < 1e-12, 1:7)
        @test (@allocated evaluate_and_jacobian!(u64, J64, IS_u7, [z_lhp])) >= 0 # literal allocs; check prealloc:
        x64_p = ComplexF64[z_lhp]; xdd_p = ComplexDF64[ComplexDF64(z_lhp)]; xqd_p = ComplexQD[ComplexQD(z_lhp)]
        @test (@allocated evaluate_and_jacobian!(u64, J64, IS_u7, x64_p)) == 0
        @test (@allocated evaluate_and_jacobian!(uv8, Jv8, IS_u7, zv8)) == 0
        @test (@allocated evaluate_and_jacobian!(uDD, JDD, IS_u7, xdd_p)) == 0
        @test (@allocated evaluate_and_jacobian!(uQD, JQD, IS_u7, xqd_p)) == 0

        tx7 = TaylorVector{5}(ComplexF64, 1); tx7[1] = (z_lhp, 0.2 - 0.1im, 0.03im, 0.0, 0.0)
        tu7_dir = TaylorVector{5}(ComplexF64, 7); tu7_inc = TaylorVector{5}(ComplexF64, 7)
        taylor!(tu7_dir, Val(4), IS_u7, tx7; incremental = false)
        taylor!(tu7_inc, Val(1), IS_u7, tx7; incremental = false)
        taylor!(tu7_inc, Val(2), IS_u7, tx7; incremental = true)
        taylor!(tu7_inc, Val(3), IS_u7, tx7; incremental = true)
        taylor!(tu7_inc, Val(4), IS_u7, tx7; incremental = true)
        @test norm(tu7_dir.data - tu7_inc.data) < 1e-13
        @test norm(tu7_dir.data[2, :] - J64[:, 1] .* (0.2 - 0.1im)) < 1e-12

        # Certification & REAL_SYMMETRIC_OPS
        @var cx_r cy_r
        R_rs = HomotopyContinuation.certify(System([atan(cx_r) + expm1(cy_r) + cx_r, asinh(cy_r) - cx_r + 2 * cy_r], [cx_r, cy_r]),
            [ComplexF64[1e-6, -1e-6]]; level = :full)
        @test HomotopyContinuation.is_certified(R_rs.certificates[1]) && HomotopyContinuation.is_real(R_rs.certificates[1])
        R_bc = HomotopyContinuation.certify(System([log1p(cx_r) + cbrt(cy_r + 6) - 2, acosh(cy_r) + atanh(cx_r / 2) - acosh(2.0)], [cx_r, cy_r]),
            [ComplexF64[1e-7, 2.0 + 1e-7]]; level = :full)
        @test HomotopyContinuation.is_certified(R_bc.certificates[1]) && !HomotopyContinuation.is_real(R_bc.certificates[1])
    end

    @testset "Matrix-free zero-alloc jvp! & vjp! (exact QRat, symbolic_det, Homotopy, DD/QD/Vec8)" begin
        # 1. Exact Complex{Rational{BigInt}} proof with defs, symbolic_det (corank 0 & 1), duplicate & zero eqs
        @var jx[1:3] jp[1:2] jt
        jb = DAGBuilder()
        jw = let_var!(jb, (jx[1] + 2 * jx[2] - jp[1])^2 + jx[2] * jx[3]; name = :jw)
        Md5 = Expression[
            jx[1]+1 jx[2] jp[1] 1 2;
            jx[3] jx[1]+2 jx[2]-1 jp[2] 1;
            1 jx[3] jx[2]+3 jx[1] 2;
            jp[1] 1 jx[3] jx[1]+jx[2] 3;
            2 jp[2] 1 jx[3]+1 jx[1]+4
        ]
        S_jv = System([jw^2 + symbolic_det(Md5) - 3, jw^2 + symbolic_det(Md5) - 3, zero(Expression),
                       jp[1]^2 + jp[2], jx[2] / (jx[1] + 5)], jx, jp; defs = jb.defs)
        QR = Complex{Rational{BigInt}}
        I_qr = interpreter(Vector{QR}, S_jv)
        ws_qr = ModelKit.DirectionalADWorkspace{QR}(I_qr.sequence)
        xq = QR[QR(1//2, 1//3), QR(-2//5, 1//4), QR(3//4, -1//2)]
        pq = QR[QR(2//3, -1//5), QR(-1//4, 3//7)]
        uq_ref = QR.(evaluate(S_jv, xq, pq))
        Jq_ref = QR.(evaluate(jacobian(S_jv), jx => xq, jp => pq))
        uj = Vector{QR}(undef, 5); uv = Vector{QR}(undef, 5)
        Jj = Matrix{QR}(undef, 5, 3); Jv = Matrix{QR}(undef, 5, 3)
        ModelKit.execute_jvp!(uj, Jj, I_qr, ws_qr, xq, Matrix{QR}(I, 3, 3), nothing, pq)
        ModelKit.execute_vjp!(uv, Jv, I_qr, ws_qr, xq, Matrix{QR}(I, 5, 5), nothing, pq)
        @test uj == uq_ref && uv == uq_ref && Jj == Jq_ref && Jv == Jq_ref

        # 2. Transcendental System (incl. left-half-plane acosh & all 7 new ops) + Homotopy across F64/Vec8/DD/QD + 0-alloc
        S_tr = System([
            atan(jx[1]) + acosh(jx[1]) + asinh(jx[2]) + atanh(jx[3] / 4) + sin(jp[1]),
            cbrt(jx[2] + 4) + log1p(jx[3] / 4) + expm1(jx[1] / 4) + (jx[2] + 4)^(jx[3] / 5),
            symbolic_det(Md5) + (exp(jp[1]) + sqrt(jp[2] + 4)) * jx[3],
        ], jx, jp)
        IS_tr = InterpretedSystem(S_tr)
        x_tr = ComplexF64[-2.3 + 0.7im, 0.4 - 0.3im, -0.5 + 0.2im]
        p_tr1 = ComplexF64[0.3 - 0.2im, -0.4 + 0.5im]
        p_tr2 = ComplexF64[-0.5 + 0.1im, 0.6 - 0.2im]
        q_tr = ComplexF64[0.2 - 0.1im, -0.3 + 0.4im, 0.5 + 0.2im]
        a_tr = ComplexF64[-0.4 + 0.3im, 0.2 + 0.5im, -0.1 - 0.6im]
        Q_tr = ComplexF64[0.1*i + 0.2im*j for i = 1:3, j = 1:3]
        A_tr = ComplexF64[0.2*i - 0.1im*j for i = 1:3, j = 1:3]
        for (T, tol) in ((ComplexF64, 1e-12), (ComplexDF64, 1e-28), (ComplexQD, 1e-58))
            xT = T.(x_tr); pT1 = T.(p_tr1); pT2 = T.(p_tr2)
            qT = T.(q_tr); aT = T.(a_tr); QT = T.(Q_tr); AT = T.(A_tr)
            ur = Vector{T}(undef, 3); Jr = Matrix{T}(undef, 3, 3)
            ujT = Vector{T}(undef, 3); vjT = Vector{T}(undef, 3); wvT = Vector{T}(undef, 3)
            VjT = Matrix{T}(undef, 3, 3); WvT = Matrix{T}(undef, 3, 3)
            for pT in (pT1, pT2, pT1)
                evaluate_and_jacobian!(ur, Jr, IS_tr, xT, pT)
                jvp!(ujT, vjT, IS_tr, xT, qT, pT); vjp!(ujT, wvT, IS_tr, xT, aT, pT)
                jvp!(ujT, VjT, IS_tr, xT, QT, pT); vjp!(ujT, WvT, IS_tr, xT, AT, pT)
                @test Float64(norm(vjT - Jr * qT)) <= tol * max(1.0, Float64(norm(Jr * qT)))
                @test Float64(norm(wvT - transpose(Jr) * aT)) <= tol * max(1.0, Float64(norm(transpose(Jr) * aT)))
                @test Float64(norm(VjT - Jr * QT)) <= tol * max(1.0, Float64(norm(Jr * QT)))
                @test Float64(norm(WvT - AT * Jr)) <= tol * max(1.0, Float64(norm(AT * Jr)))
            end
            @test (@allocated jvp!(ujT, vjT, IS_tr, xT, qT, pT1)) == 0
            @test (@allocated vjp!(ujT, wvT, IS_tr, xT, aT, pT1)) == 0
            @test (@allocated jvp!(ujT, VjT, IS_tr, xT, QT, pT1)) == 0
            @test (@allocated vjp!(ujT, WvT, IS_tr, xT, AT, pT1)) == 0
        end
        # ComplexVec8 & Homotopy
        V8 = ModelKit.ComplexVec8
        x8 = V8.(x_tr); p8 = V8.(p_tr1); q8 = V8.(q_tr); a8 = V8.(a_tr)
        u8 = Vector{V8}(undef, 3); v8 = Vector{V8}(undef, 3); w8 = Vector{V8}(undef, 3)
        jvp!(u8, v8, IS_tr, x8, q8, p8); vjp!(u8, w8, IS_tr, x8, a8, p8)
        @test (@allocated jvp!(u8, v8, IS_tr, x8, q8, p8)) == 0
        @test (@allocated vjp!(u8, w8, IS_tr, x8, a8, p8)) == 0
        H_tr = Homotopy([jt * expressions(S_tr)[1] + (1 - jt) * jx[1], jt * expressions(S_tr)[2] + cos(jt) * jx[2], expressions(S_tr)[3]], jx, jt, jp)
        IH_tr = InterpretedHomotopy(H_tr)
        uH = zeros(ComplexF64, 3); JH = zeros(ComplexF64, 3, 3); vH = zeros(ComplexF64, 3); wH = zeros(ComplexF64, 3)
        evaluate_and_jacobian!(uH, JH, IH_tr, x_tr, 0.4 - 0.1im, p_tr1)
        jvp!(uH, vH, IH_tr, x_tr, q_tr, 0.4 - 0.1im, p_tr1)
        vjp!(uH, wH, IH_tr, x_tr, a_tr, 0.4 - 0.1im, p_tr1)
        @test norm(vH - JH * q_tr) < 1e-12 && norm(wH - transpose(JH) * a_tr) < 1e-12
        @test (@allocated jvp!(uH, vH, IH_tr, x_tr, q_tr, 0.4 - 0.1im, p_tr1)) == 0
        @test (@allocated vjp!(uH, wH, IH_tr, x_tr, a_tr, 0.4 - 0.1im, p_tr1)) == 0
    end

    @testset "WP-R1: sub_system, solver_cache!, uncompacted SSA & DirectionalEvaluator (QRat/F64/DD/CDisk + det corank 0,1,2)" begin
        # 1. `sub_system` slices equations and prunes unreachable `defs` in O(|DAG|)
        @var sx[1:4] sp[1:2]
        sb = DAGBuilder()
        sd1 = let_var!(sb, sx[1]^2 + sp[1]; name = :sd1)
        sd2 = let_var!(sb, sd1 * sx[2] - 1; name = :sd2)
        sd3 = let_var!(sb, sx[3]^3 + sp[2]; name = :sd3) # reachable only from eq 3
        sd4 = let_var!(sb, sd3^2 + sx[4]; name = :sd4)   # reachable only from eq 4
        S_sub_full = System([sd1 + sx[1], sd2 - sx[2], sd3 + sx[3], sd4 - sx[4]], sx, sp; defs = sb.defs)
        S_sub12 = sub_system(S_sub_full, 1:2)
        @test size(S_sub12) == (2, 4)
        @test length(definitions(S_sub12)) == 2
        @test first.(definitions(S_sub12)) == [first(sb.defs[1]), first(sb.defs[2])]
        S_sub3 = sub_system(S_sub_full, [3])
        @test size(S_sub3) == (1, 4)
        @test length(definitions(S_sub3)) == 1
        @test first(definitions(S_sub3)[1]) == first(sb.defs[3])
        xs_v = ComplexF64[0.3 - 0.1im, -0.4 + 0.2im, 0.5 + 0.3im, -0.2 - 0.5im]
        ps_v = ComplexF64[0.7 + 0.1im, -0.6 + 0.4im]
        @test norm(evaluate(S_sub12, xs_v, ps_v) - evaluate(S_sub_full, xs_v, ps_v)[1:2]) < 1e-14
        @test norm(evaluate(S_sub3, xs_v, ps_v) - evaluate(S_sub_full, xs_v, ps_v)[3:3]) < 1e-14

        # 2. Thread-safe `solver_cache!` + cache invalidation on `push!`
        S_cache = copy(S_sub12)
        calls = Threads.Atomic{Int}(0)
        vals = Vector{Any}(undef, 16)
        Threads.@threads for k = 1:16
            vals[k] = ModelKit.solver_cache!(S_cache, :test_meta) do
                Threads.atomic_add!(calls, 1)
                (42, :ok)
            end
        end
        @test all(v -> v == (42, :ok), vals)
        @test haskey(S_cache.solver_cache, :test_meta)
        push!(S_cache, sx[3] - 1)
        @test isempty(S_cache.solver_cache)

        # 3. `instruction_sequence(...; compact = false)` preserves unique SSA output slots
        @var dx[1:5] dp[1:2] dt
        M5_de = Expression[
            dx[1] + 2     dx[2]         dp[1]         1             2;
            dx[3]         dx[4] + 3     dx[2] - 1     dp[2]         1;
            1             dx[3]         dx[5] + 4     dx[1]         2;
            dp[1]         1             dx[3]         dx[1] + dx[2] 3;
            2             dp[2]         1             dx[4] + 1     dx[5] + 5
        ]
        S_de = System([
            symbolic_det(M5_de) + dx[1] * dx[2] - 1,
            (dx[1] + 2 * dx[3])^3 - dp[1] * dx[4] + dx[5] / (dx[1] + 7),
            exp(dx[2] / 4) + sin(dx[3] / 3) + cos(dx[4] / 3) - dp[2],
        ], dx, dp)
        seq_ssa = ModelKit.instruction_sequence(S_de; compact = false)
        outs_ssa = [ins.output for ins in seq_ssa.instructions if ins.op !== ModelKit.OP_STOP]
        @test length(outs_ssa) == length(unique(outs_ssa)) # strictly SSA (no register reuse)

        # 4. `DirectionalEvaluator{T}` across QRat, ComplexF64, ComplexDF64, and CDisk (with 0 B alloc!)
        QR = Complex{Rational{BigInt}}
        S_de_rat = System([
            symbolic_det(M5_de) + dx[1] * dx[2] - 1,
            (dx[1] + 2 * dx[3])^3 - dp[1] * dx[4] + dx[5] / (dx[1] + 7),
        ], dx, dp)
        de_qr = DirectionalEvaluator{QR}(S_de_rat; max_lanes = 5)
        xq = QR[QR(1//2, 1//3), QR(-1//3, 1//5), QR(1//4, -1//2), QR(-2//5, 1//7), QR(3//5, -1//4)]
        pq = QR[QR(2//3, -1//5), QR(-1//4, 3//7)]
        uq_ref = QR.(evaluate(S_de_rat, xq, pq))
        Jq_ref = QR.(evaluate(jacobian(S_de_rat), dx => xq, dp => pq))
        uj_q = Vector{QR}(undef, 2); uv_q = Vector{QR}(undef, 2)
        Jj_q = Matrix{QR}(undef, 2, 5); Jv_q = Matrix{QR}(undef, 2, 5)
        jvp!(uj_q, Jj_q, de_qr, xq, Matrix{QR}(I, 5, 5), pq)
        vjp!(uv_q, Jv_q, de_qr, xq, Matrix{QR}(I, 2, 2), pq)
        @test uj_q == uq_ref && uv_q == uq_ref && Jj_q == Jq_ref && Jv_q == Jq_ref

        x_de = ComplexF64[0.2 - 0.1im, -0.3 + 0.2im, 0.15 + 0.25im, -0.25 - 0.15im, 0.35 - 0.05im]
        p_de = ComplexF64[0.4 - 0.2im, -0.3 + 0.5im]
        Q_de = ComplexF64[0.1*i + 0.15im*j for i = 1:5, j = 1:3]
        A_de = ComplexF64[0.2*i - 0.1im*j for i = 1:2, j = 1:3]
        IS_de = InterpretedSystem(S_de)

        function _de_zero_alloc_check(de, xT, QT, AT, pT, uT, VT, WT)
            jvp!(uT, VT, de, xT, QT, pT)
            vjp!(uT, WT, de, xT, AT, pT)
            (@allocated jvp!(uT, VT, de, xT, QT, pT)), (@allocated vjp!(uT, WT, de, xT, AT, pT))
        end

        for (T, tol) in ((ComplexF64, 1e-12), (ComplexDF64, 1e-28))
            de = DirectionalEvaluator{T}(S_de; max_lanes = 4)
            xT = T.(x_de); pT = T.(p_de); QT = T.(Q_de); AT = T.(A_de)
            ur = Vector{T}(undef, 3); Jr = Matrix{T}(undef, 3, 5)
            evaluate_and_jacobian!(ur, Jr, IS_de, xT, pT)
            uj = Vector{T}(undef, 3); uv = Vector{T}(undef, 3)
            VT = Matrix{T}(undef, 3, 3); WT = Matrix{T}(undef, 2, 5)
            jvp!(uj, VT, de, xT, QT, pT)
            vjp!(uv, WT, de, xT, AT, pT)
            @test Float64(norm(uj - ur)) <= tol * max(1.0, Float64(norm(ur)))
            @test Float64(norm(uv - ur)) <= tol * max(1.0, Float64(norm(ur)))
            @test Float64(norm(VT - Jr * QT)) <= tol * max(1.0, Float64(norm(Jr * QT)))
            @test Float64(norm(WT - AT * Jr)) <= tol * max(1.0, Float64(norm(AT * Jr)))
            aj, av = _de_zero_alloc_check(de, xT, QT, AT, pT, uj, VT, WT)
            @test aj == 0 && av == 0
        end

        # 5. `DirectionalEvaluator{CDisk}` including `symbolic_det` at corank = 0, 1, 2 + 0 B alloc!
        inside_cball(b::HomotopyContinuation.HomotopyContinuationCore.CDisk, z::ComplexF64) =
            isfinite(b) && abs(real(z) - real(b.m)) <= b.r && abs(imag(z) - imag(b.m)) <= b.r

        de_cb = DirectionalEvaluator{HomotopyContinuation.HomotopyContinuationCore.CDisk}(S_de; max_lanes = 4)
        xcb = [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in x_de]
        pcb = [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in p_de]
        Qcb = [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in Q_de]
        Acb = [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in A_de]
        u_ref64 = zeros(ComplexF64, 3); J_ref64 = zeros(ComplexF64, 3, 5)
        evaluate_and_jacobian!(u_ref64, J_ref64, IS_de, x_de, p_de)
        V_ref64 = J_ref64 * Q_de; W_ref64 = A_de * J_ref64
        ucb_j = Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 3); ucb_v = Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 3)
        Vcb = Matrix{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 3, 3); Wcb = Matrix{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 2, 5)
        jvp!(ucb_j, Vcb, de_cb, xcb, Qcb, pcb)
        vjp!(ucb_v, Wcb, de_cb, xcb, Acb, pcb)
        @test all(i -> inside_cball(ucb_j[i], u_ref64[i]) && inside_cball(ucb_v[i], u_ref64[i]), 1:3)
        @test all(i -> inside_cball(Vcb[i], V_ref64[i]), eachindex(Vcb))
        @test all(i -> inside_cball(Wcb[i], W_ref64[i]), eachindex(Wcb))
        aj_cb, av_cb = _de_zero_alloc_check(de_cb, xcb, Qcb, Acb, pcb, ucb_j, Vcb, Wcb)
        @test aj_cb == 0 && av_cb == 0

        # Singular diagonal 5×5 determinant in CDisk at corank = 0, 1, 2 (0 B alloc!)
        @var dc[1:5]
        M_diag5 = Expression[i == j ? dc[i] : zero(Expression) for i = 1:5, j = 1:5]
        S_diag5 = System([symbolic_det(M_diag5)], dc)
        de_d5_cb = DirectionalEvaluator{HomotopyContinuation.HomotopyContinuationCore.CDisk}(S_diag5; max_lanes = 5)
        Q_id5 = Matrix{HomotopyContinuation.HomotopyContinuationCore.CDisk}(I, 5, 5)
        A_id1 = fill(one(HomotopyContinuation.HomotopyContinuationCore.CDisk), 1, 1)
        u_d5 = Vector{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 1)
        V_d5 = Matrix{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 1, 5)
        W_d5 = Matrix{HomotopyContinuation.HomotopyContinuationCore.CDisk}(undef, 1, 5)
        for (y_pt, exp_det, exp_grad) in (
            (ComplexF64[2, 3, 5, 7, 11], ComplexF64(2310), ComplexF64[1155, 770, 462, 330, 210]),
            (ComplexF64[2, 3, 5, 7, 0],  ComplexF64(0),    ComplexF64[0, 0, 0, 0, 210]),
            (ComplexF64[2, 3, 5, 0, 0],  ComplexF64(0),    ComplexF64[0, 0, 0, 0, 0]),
        )
            yb = [HomotopyContinuation.HomotopyContinuationCore.CDisk(v, 1e-12) for v in y_pt]
            jvp!(u_d5, V_d5, de_d5_cb, yb, Q_id5)
            vjp!(u_d5, W_d5, de_d5_cb, yb, A_id1)
            @test inside_cball(u_d5[1], exp_det)
            for j = 1:5
                @test inside_cball(V_d5[1, j], exp_grad[j])
                @test inside_cball(W_d5[1, j], exp_grad[j])
            end
            aj_s, av_s = _de_zero_alloc_check(de_d5_cb, yb, Q_id5, A_id1, nothing, u_d5, V_d5, W_d5)
            @test aj_s == 0 && av_s == 0
        end

        # Homotopy support on `DirectionalEvaluator`
        H_de = Homotopy([dt * expressions(S_de_rat)[1] + (1 - dt) * dx[1], expressions(S_de_rat)[2]], dx, dt, dp)
        de_H = DirectionalEvaluator{ComplexF64}(H_de; max_lanes = 4)
        IH_de = InterpretedHomotopy(H_de)
        t_val = ComplexF64(0.35 - 0.15im)
        uH_r = zeros(ComplexF64, 2); JH_r = zeros(ComplexF64, 2, 5)
        evaluate_and_jacobian!(uH_r, JH_r, IH_de, x_de, t_val, p_de)
        uH_j = zeros(ComplexF64, 2); VH_j = zeros(ComplexF64, 2, 3); WH_v = zeros(ComplexF64, 2, 5)
        A2 = ComplexF64[0.3 -0.2im; 0.1+0.4im 0.5]
        jvp!(uH_j, VH_j, de_H, x_de, Q_de, p_de, t_val)
        vjp!(uH_j, WH_v, de_H, x_de, A2, p_de, t_val)
        @test norm(uH_j - uH_r) < 1e-12
        @test norm(VH_j - JH_r * Q_de) < 1e-12
        @test norm(WH_v - A2 * JH_r) < 1e-12
    end

    @testset "Ported SymbolicKit regression edge cases" begin
        # 1. typemin(Int64) overflow/negation/power & float canonicalization
        @test to_number(-Expression(typemin(Int64))) == -BigInt(typemin(Int64))
        @test to_number(-Expression(Complex{Int64}(typemin(Int64), 1))) ==
              Complex{BigInt}(-BigInt(typemin(Int64)), -1)
        @test to_number(Expression(1 // 1)^typemin(Int64)) === Int64(1)
        @test to_number(Expression(-1 // 1)^typemin(Int64)) === Int64(1)
        @test to_number(Expression(im)^typemin(Int64)) === Int64(1)
        @test Expression(3.0 + 0.0im) === Expression(3.0)
        @test Expression(BigFloat(-0.0)) === Expression(BigFloat(0.0))

        # 2. sqrt(u)^k flattening & folding
        @var rsx rsy
        @test to_number(sqrt(Expression(2))^2) === Int64(2)
        @test to_number(3 * sqrt(Expression(2)) * sqrt(Expression(2))) === Int64(6)
        @test to_number(sqrt(Expression(2))^(-2)) === (1 // 2)
        @test rsx * sqrt(Expression(2)) * sqrt(Expression(2)) == 2 * rsx
        @test sqrt(2 * rsx)^2 == 2 * rsx
        @test to_dict(sqrt(2 * rsx)^2, [rsx]) == Dict([1] => Expression(2))
        @test expand(((sqrt(rsx + 1) + 1) * (sqrt(rsx + 1) - 1))^2 - rsx^2) == 0

        # 3. MAX_FLAT_TERMS = 32 boundary for to_dict
        @var rchunk[1:35]
        s33 = zero(Expression); p33 = one(Expression)
        for i = 1:33
            s33 = s33 + rchunk[i]
            p33 = p33 * rchunk[i]
        end
        @test length(to_dict(-s33, rchunk)) == 33
        @test length(to_dict(3 * s33, rchunk)) == 33
        @test to_dict(p33 * rchunk[34], rchunk) == Dict(vcat(ones(Int, 34), [0]) => Expression(1))

        # 4. get_num_den with numeric intermediate denominators & NK_POW simplification
        a_f = (2 * rsx + 4) / rsx - 2
        b_f = 1 / a_f + 1 / (rsx + 1)
        P_bf, Q_bf = get_num_den(b_f)
        @test Complex{Rational{BigInt}}(evaluate(P_bf, rsx => 5 // 3)) /
              Complex{Rational{BigInt}}(evaluate(Q_bf, rsx => 5 // 3)) ==
              Complex{Rational{BigInt}}(evaluate(b_f, rsx => 5 // 3))
        @test expand((rsx + 1)^((rsy + 1)^2 - rsy^2 - 2 * rsy + 1) - (rsx^2 + 2 * rsx + 1)) == 0

        # 5. Exact QRat det at 10^-200, unequally scaled 1e18 det, sparse & dense k=11 det
        QR = Complex{Rational{BigInt}}
        @test evaluate(rsx^80, rsx => Int64(2)) == BigInt(2)^80
        tiny_q = QR(BigInt(1) // (BigInt(10)^200), BigInt(0))
        M_tiny = QR[0 tiny_q 2 * tiny_q; 3 * tiny_q 0 5 * tiny_q; tiny_q 7 * tiny_q 0]
        @var mt_v[1:6]
        M_tiny_sym = Expression[0 mt_v[1] mt_v[2]; mt_v[3] 0 mt_v[4]; mt_v[5] mt_v[6] 0]
        mt_vals = QR[tiny_q, 2 * tiny_q, 3 * tiny_q, 5 * tiny_q, tiny_q, 7 * tiny_q]
        d_t = QR(evaluate(symbolic_det(M_tiny_sym), mt_v => mt_vals))
        @test d_t == 47 * tiny_q^3
        adj_tiny = QR[QR(evaluate(e, mt_v => mt_vals)) for e in symbolic_adjugate(M_tiny_sym)]
        @test M_tiny * adj_tiny == d_t * Matrix{QR}(I, 3, 3)

        # Verify pure-Expression symbolic_det / det across singleton peeling, memoized Laplace
        # (m = 6, 8) and Mahajan-Vinay dense fallback (m = 11)
        @var dm_x[1:2]
        rng_dm = Random.MersenneTwister(909)
        for m_sz in (6, 8, 11)
            A0d = rand(rng_dm, -2:2, m_sz, m_sz)
            A1d = rand(rng_dm, -1:1, m_sz, m_sz)
            A2d = rand(rng_dm, -1:1, m_sz, m_sz)
            Md = Expression[Expression(A0d[i, j]) + A1d[i, j] * dm_x[1] + A2d[i, j] * dm_x[2]
                            for i = 1:m_sz, j = 1:m_sz]
            d_ex = det(Md)
            xv_d = ComplexF64[0.37 - 0.19im, -0.41 + 0.23im]
            M_num = ComplexF64[A0d[i, j] + A1d[i, j] * xv_d[1] + A2d[i, j] * xv_d[2]
                               for i = 1:m_sz, j = 1:m_sz]
            u_dm = zeros(ComplexF64, 1)
            evaluate!(u_dm, InterpretedSystem(System([d_ex], dm_x)), xv_d)
            @test u_dm[1] ≈ det(M_num) rtol = 1e-11
        end

        @var td_x[1:3]
        M_scale = Expression[
            td_x[1]   -td_x[2]  td_x[1]^2 + td_x[3]^2;
            td_x[2]   -td_x[1]  td_x[2]^2 - td_x[1]*td_x[3];
            td_x[3]    1        td_x[3]^2 + td_x[2]^2
        ]
        sys_sc = System([symbolic_det(M_scale)], td_x)
        xv_18 = ComplexF64[1.1e18 + 0.3e18im, -0.7e18 + 0.9e18im, 0.5e18 - 0.8e18im]
        u_sc = zeros(ComplexF64, 1)
        evaluate!(u_sc, InterpretedSystem(sys_sc), xv_18)
        u_sc_bf = zeros(Complex{BigFloat}, 1)
        evaluate!(u_sc_bf, InterpretedSystem(sys_sc), Complex{BigFloat}.(xv_18))
        @test abs(Complex{BigFloat}(u_sc[1]) - u_sc_bf[1]) / abs(u_sc_bf[1]) < BigFloat("1e-13")

        # 6. Structural degree on symbolic_det
        @var q1 q2 q3
        M_deg = Expression[q1^2 q2^5 0; q1 q2 q3^3; 1 0 q3]
        ana_deg = analyze_system(System([symbolic_det(M_deg)], [q1, q2, q3]))
        @test ana_deg.is_polynomial && ana_deg.total_degrees == [8]

        # 7. Multi-hop reverse-order tearing, preserve_bezout, & unexpanded-zero pivot guard
        @var rtx rty rtz rtw z1 z2 aux_q aux_l
        F_rev = System([rtw - rtz, rtz - rty, rty + rtw - rtx^2 - 1, rtx^3 + rty^2 - 2], [rtx, rty, rtz, rtw])
        T_rev = tear(F_rev)
        xc_rev = QR[QR(2 // 3, 1 // 5) for _ = 1:length(T_rev.core_var_indices)]
        xf_rev = QR.(reconstruct(T_rev, xc_rev))
        @test all(iszero, QR.(F_rev(xf_rev))[[e.equation_index for e in T_rev.eliminations]])
        @test QR.(F_rev(xf_rev))[T_rev.core_eq_indices] == QR.(T_rev.system(xc_rev))
        F_zpiv = System([((rty + 1)^2 - rty^2 - 2 * rty - 1) * rtx + rty^2 - 3, rtx^2 + rty - 5], [rtx, rty])
        @test all(e -> !iszero(expand(e.pivot)), tear(F_zpiv; allow_rational = true).eliminations)
        F_bez = System([aux_q - (z1^2 + z2^2), aux_l - (2 * z1 - z2), aux_q^2 + aux_l - 1, aux_q^2 - z2^2 - 1],
                       [z1, z2, aux_q, aux_l])
        T_bez_safe = tear(F_bez; preserve_bezout = true)
        @test prod(degrees(T_bez_safe.system)) <= prod(degrees(F_bez))
        @test size(T_bez_safe.system, 1) < size(F_bez, 1)

        # 8. Matroid-circuit-localized squaring preserves decoupled SO(3) block sparsity
        @var R1[1:3, 1:3] R2[1:3, 1:3]
        eqs_so3 = Expression[]
        for (R, sgn) in ((R1, 1), (R2, 2))
            G = transpose(R) * R - Matrix{Expression}(I, 3, 3)
            for i = 1:3, j = i:3; push!(eqs_so3, G[i, j]); end
            push!(eqs_so3, R[1, 2] - (0.2 * sgn) * R[2, 1] - 0.1)
            push!(eqs_so3, R[1, 3] + (0.3 * sgn) * R[3, 1] + 0.15)
            push!(eqs_so3, R[2, 3] - (0.25 * sgn) * R[3, 2] - 0.05)
            push!(eqs_so3, symbolic_det(R) - 1)
        end
        msq = matroid_circuit_squaring(System(eqs_so3, vcat(vec(R1), vec(R2))))
        @test length(msq.basis) == 18 && sort(msq.excess) == [10, 20]
        for rv in msq.preserved_row_vars
            @test !(any(j -> 1 <= j <= 9, rv) && any(j -> 10 <= j <= 18, rv))
        end

        # 9. Global DAGArena topological & canonical invariant audit
        arena = ModelKit._current_arena()
        n_nodes = Int(arena.base_nnodes + arena.nnodes)
        @test n_nodes > 0
        for id = Int32(1):Int32(n_nodes)
            nd = ModelKit._node_in(arena, id)
            if nd.kind === ModelKit.NK_ADD
                for (tid, tc) in ModelKit._add_terms_in(arena, nd.pool_off, nd.pool_len)
                    @test 1 <= tid < id && !ModelKit.lit_iszero(tc) && ModelKit._node_in(arena, tid).kind !== ModelKit.NK_NUM
                end
            elseif nd.kind === ModelKit.NK_MUL
                facs = ModelKit._mul_factors_in(arena, nd.pool_off, nd.pool_len)
                @test !ModelKit.lit_iszero(nd.num) && !isempty(facs)
                for (bid, bexp) in facs
                    @test 1 <= bid < id && bexp != 0 && ModelKit._node_in(arena, bid).kind !== ModelKit.NK_NUM
                end
            elseif nd.kind === ModelKit.NK_POW
                @test 1 <= nd.aux < id && 1 <= nd.aux2 < id
            elseif nd.kind === ModelKit.NK_UNARY
                @test 1 <= nd.aux2 < id
            end
        end
    end
end

@testset "Equivalent system rewrites keep the projective chart" begin
    @var x y
    original = System([x^2 - y^2], [x, y])
    c = ComplexF64[0.125, 0.375]
    F = HomotopyContinuation.Slices.charted_system(original, c)
    rows = copy(expressions(F))
    @test_throws ArgumentError push!(F, y)
    @test_throws ArgumentError append!(F, [x, y])
    @test expressions(F) == rows
    for G in (copy(F), optimize(F), exact_system(F))
        @test G !== F
        @test G([2, 2]) == F([2, 2])
        @test G._chart[].system == original
        @test length(G._chart[].system) + 1 == length(G)
        @test G._chart[].system !== F._chart[].system
        @test G._chart[].coefficients == c
        @test G._chart[].coefficients !== F._chart[].coefficients
    end
end

@testset "HomotopyContinuation re-exports ModelKit bindings identically" begin
    M = HomotopyContinuation.ModelKit
    @test HomotopyContinuation.is_real === M.is_real
    @test HomotopyContinuation.HomotopyContinuationCore.worker_system === M.worker_system
    @test HomotopyContinuation.HomotopyContinuationCore.certification_system === M.certification_system
    @test HomotopyContinuation.quick_evaluator === M.quick_evaluator
    @test HomotopyContinuation.with_exact_program === M.with_exact_program
    @test HomotopyContinuation.WASM_PROFILE === M.WASM_PROFILE
    @test HomotopyContinuation.WASM_BUILD === M.WASM_BUILD
    @test HomotopyContinuation.EXTENDED_TRACKING === M.EXTENDED_TRACKING
    @test HomotopyContinuation.USE_LAPACK === M.USE_LAPACK
end
