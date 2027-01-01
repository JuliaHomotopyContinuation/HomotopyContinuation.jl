using HomotopyContinuation: ToricHomotopy, polyhedral_start_system, multihomogeneous_start_system, total_degree_start_system

@testset "Path counts with and without target parameters" begin
    @var x y a
    F = System([2y + a * y^2 - x * y^3, x + 4x^2 - 2x^3 * y]; parameters = [a])
    @test paths_to_track(F; start_system = :total_degree) == 16
    @test paths_to_track(F; start_system = :polyhedral) == 8
    @test paths_to_track(InterpretedSystem(F); start_system = :polyhedral, seed = 41) == 8

    G = System([a * x^3 + x^2 - 1]; parameters = [a])
    @test paths_to_track(G; start_system = :total_degree) == 3
    @test paths_to_track(G; start_system = :total_degree, target_parameters = [0]) == 2
    @test_throws DimensionMismatch paths_to_track(G; target_parameters = [1, 2])
    @test_throws ArgumentError solve(G; show_progress = false)
end

@testset "Black-Box Start Systems (WP-SS1 .. WP-SS6)" begin
    # Helper builders
    function _ss_make_katsura(n::Int)
        @var u[0:n]
        us(k) = u[abs(k) + 1]
        eqs = Expression[sum(us(l) for l in -n:n) - 1]
        for m in 0:(n - 1)
            push!(eqs, sum(us(l) * us(m - l) for l in -n:n if abs(m - l) <= n) - us(m))
        end
        System(eqs, collect(u))
    end

    function _ss_make_cyclic(n::Int)
        @var cx[1:n]
        eqs = Expression[
            sum(prod(cx[mod1(i + k, n)] for k in 0:(d - 1)) for i in 1:n)
                for d in 1:(n - 1)
        ]
        push!(eqs, prod(cx) - 1)
        System(eqs, collect(cx))
    end

    function _ss_mbezout_ryser_ref(D::Matrix{Int}, m::Vector{Int})
        n, k = size(D)
        cols = Int[]
        for g in 1:k, _ in 1:m[g]
            push!(cols, g)
        end
        A = [Int128(D[i, cols[j]]) for i in 1:n, j in 1:n]
        row_sums = zeros(Int128, n)
        per = Int128(0)
        prev_gray = 0
        for step in 1:((1 << n) - 1)
            gray = step ⊻ (step >> 1)
            diff = gray ⊻ prev_gray
            col = trailing_zeros(diff) + 1
            add_col = (gray & diff) != 0
            if add_col
                for i in 1:n
                    row_sums[i] += A[i, col]
                end
            else
                for i in 1:n
                    row_sums[i] -= A[i, col]
                end
            end
            prod_r = Int128(1)
            for i in 1:n
                prod_r *= row_sums[i]
            end
            sgn = iseven(n - count_ones(gray)) ? Int128(1) : Int128(-1)
            per += sgn * prod_r
            prev_gray = gray
        end
        div(per, prod(factorial(Int128(mg)) for mg in m))
    end

    @testset "1. Support Extraction, Torus Power-of-2 Scaling & Column HNF" begin
        @var x y z
        # Exact power-of-2 torus scaling on badly scaled Lee-Lindberg-Rodriguez system
        sys_bad = System([-1 - 24000 * y + 1.0e-12 * x^3, -9 + 50 * x * y - 1.0e6 * y^2], [x, y])
        supp, cfs = HomotopyContinuation.StartSystems.extract_polynomial_support(sys_bad)
        sc, sc_cfs = HomotopyContinuation.StartSystems.compute_torus_scaling(supp, cfs)
        @test !sc.is_identity
        @test all(s -> isinteger(log2(s)), sc.d_scale)
        @test all(s -> isinteger(log2(s)), sc.c_scale)
        raw_spread = maximum(maximum(abs, c) for c in cfs) / minimum(minimum(abs, c) for c in cfs)
        new_spread = maximum(maximum(abs, c) for c in sc_cfs) / minimum(minimum(abs, c) for c in sc_cfs)
        @test raw_spread > 1.0e17
        @test new_spread < 1.0e3

        # Overflow-safe two-step ldexp across Float64 / ComplexDF64 / ComplexQD
        @test HomotopyContinuation.StartSystems.ldexp_exact(1.0e-300, 1100) == ldexp(ldexp(1.0e-300, 900), 200)
        z_dd = ComplexDF64(1.5, -0.25)
        z_qd = HomotopyContinuation.ComplexQD(1.5, -0.25)
        @test HomotopyContinuation.StartSystems.ldexp_complex(z_dd, 10) == z_dd * 1024
        @test HomotopyContinuation.StartSystems.ldexp_complex(z_qd, -10) == z_qd / 1024

        # Error handling: underdetermined, non-polynomial, identically zero, inconsistent, missing params
        @test_throws FiniteException(1) solve(System([x^2 + y^2 - 1], [x, y]))
        @test_throws ArgumentError solve(System([sin(x) - y, x + y - 1], [x, y]))
        @test_throws ArgumentError solve(System([Expression(0), x + y - 1], [x, y]))
        @var p_param
        sys_par = System([x^2 - p_param, y^2 - 1]; variables = [x, y], parameters = [p_param])
        @test_throws ArgumentError solve(sys_par)
        R_inc = solve(System([Expression(5), x + y - 1], [x, y]))
        @test length(solutions(R_inc)) == 0
        @test length(R_inc.records) == 0
        @test bezout_number(System([Expression(5), x + y - 1], [x, y])) == 0
        @test mixed_volume(System([Expression(5), x + y - 1], [x, y])) == 0

        # Column HNF exactness & unimodularity on random integer matrices
        rng = Random.Xoshiro(101)
        for _ in 1:15
            n = rand(rng, 2:6)
            V = rand(rng, Int32(-4):Int32(4), n, n)
            abs(round(Int, det(Float64.(V)))) > 0 || continue
            L, U = HomotopyContinuation.PolyhedralHomotopy.column_hnf(V)
            @test Int128.(V) * U == L
            @test abs(round(Int, det(Float64.(U)))) == 1
            for k in 1:n
                @test L[k, k] > 0
                for j in (k + 1):n
                    @test L[k, j] == 0
                end
                for j in 1:(k - 1)
                    @test 0 <= L[k, j] < L[k, k]
                end
            end
        end
    end

    @testset "2. Root Counts, Mixed-Radix DP Permanent vs Ryser & Start Iterators" begin
        rng = Random.Xoshiro(202)
        for _ in 1:20
            n = rand(rng, 3:8)
            k = rand(rng, 2:min(n, 4))
            groups = [Int[] for _ in 1:k]
            for j in 1:n
                push!(groups[rand(rng, 1:k)], j)
            end
            filter!(!isempty, groups)
            m = length.(groups)
            D = rand(rng, 0:3, n, length(groups))
            @test HomotopyContinuation.StartSystems.mbezout_dp(D, m) == _ss_mbezout_ryser_ref(D, m)
            @test multihomogeneous_bezout_number(D, m) == Int(_ss_mbezout_ryser_ref(D, m))
        end

        # Int128 -> BigInt overflow promotion on large permanent
        D_big = fill(100, 22, 2)
        b_big = multihomogeneous_bezout_number(D_big, [11, 11])
        @test b_big == binomial(BigInt(22), BigInt(11)) * BigInt(100)^22

        # Exact root counts on Katsura-5/6 and Cyclic-5/6/7
        k5 = _ss_make_katsura(5)
        k6 = _ss_make_katsura(6)
        c5 = _ss_make_cyclic(5)
        c6 = _ss_make_cyclic(6)
        c7 = _ss_make_cyclic(7)

        @test bezout_number(k5) == 32
        @test bezout_number(k6) == 64
        @test mixed_volume(k5; only_torus = true) == 30
        @test mixed_volume(k5; only_torus = false) == 32
        @test mixed_volume(k6; only_torus = false) == 64

        @test bezout_number(c5) == 120
        @test mixed_volume(c5; only_torus = true) == 70
        @test mixed_volume(c5; only_torus = false) == 70
        @test paths_to_track(c5; start_system = :polyhedral) == 70
        @test paths_to_track(c5; start_system = :auto) == 70

        @test bezout_number(c6) == 720
        @test mixed_volume(c6; only_torus = true) == 156
        @test mixed_volume(c6; only_torus = false) == 156
        @test paths_to_track(c6; start_system = :polyhedral) == 156

        @test mixed_volume(c7; only_torus = true) == 924
        @test mixed_volume(c7; only_torus = false) == 924

        # Start solution iterators & Taylor 3-jet accuracy checks across all 4 homotopies
        H_td, st_td = total_degree_start_system(c5; seed = 7)
        @test length(st_td) == 120
        @test all(abs(norm(st_td[i]) - sqrt(5.0)) < 1.0e-13 for i in (1, 17, 60, 120))
        seg_td = HomotopyContinuation.HCCore.make_segment(H_td)
        u_td = zeros(ComplexF64, 5)
        for idx in (1, 33, 120)
            HomotopyContinuation.HCCore.homotopy_eval!(u_td, H_td, seg_td, st_td[idx], 1.0, nothing)
            @test norm(u_td, Inf) < 1.0e-13
        end

        H_mh, st_mh = multihomogeneous_start_system(k5; seed = 7)
        @test length(st_mh) == 32
        seg_mh = HomotopyContinuation.HCCore.make_segment(H_mh)
        u_mh = zeros(ComplexF64, 6)
        for idx in (1, 15, 32)
            HomotopyContinuation.HCCore.homotopy_eval!(u_mh, H_mh, seg_mh, st_mh[idx], 1.0, nothing)
            @test norm(u_mh, Inf) < 1.0e-12
        end

        H_ph, st_ph = polyhedral_start_system(c5; seed = 7)
        @test length(st_ph) == 70
        seg_ph = HomotopyContinuation.HCCore.make_segment(H_ph)
        u_ph = zeros(ComplexF64, 5)
        for idx in (1, 25, 70)
            pt = st_ph[idx]
            @test all(z -> abs(abs(z) - 1.0) < 1.0e-13, pt)
            HomotopyContinuation.HCCore.set_active_start!(H_ph, pt)
            HomotopyContinuation.HCCore.homotopy_eval!(u_ph, H_ph, seg_ph, pt, 1.0, nothing)
            @test norm(u_ph, Inf) < 1.0e-13
        end

        # Predictor ODE Taylor 3-jet accuracy check across all 4 homotopies (F64 & DD):
        # Solve x1 = -J⁻¹ u1, x2 = -J⁻¹ u2, x3 = -J⁻¹ u3 and verify
        # H(x0 + ε x1 + ε² x2 + ε³ x3, c - ε) - H(x0, c) == O(ε⁴) < 1e-12!
        rng_j = Random.Xoshiro(303)
        for (H_test, n_dim, c_eval) in (
                (H_td, 5, 0.37),
                (H_mh, 6, 0.41),
                (H_ph, 5, 0.43),
                (CoefficientHomotopy(H_ph.F_target_scaled, H_ph.F_generic), 5, 0.39),
            )
            if H_test isa ToricHomotopy
                HomotopyContinuation.HCCore.set_active_path!(H_test, 1)
            end
            seg = HomotopyContinuation.HCCore.make_segment(H_test)
            HomotopyContinuation.set_segment!(seg, H_test, 1.0, 0.0)
            x0 = randn(rng_j, ComplexF64, n_dim)
            u0 = zeros(ComplexF64, n_dim)
            U0 = zeros(ComplexF64, n_dim, n_dim)
            HomotopyContinuation.HCCore.homotopy_eval_and_jac!(u0, U0, H_test, seg, x0, c_eval, nothing)
            F_lu = lu(U0)
            u1 = zeros(ComplexF64, n_dim)
            u2 = zeros(ComplexF64, n_dim)
            u3 = zeros(ComplexF64, n_dim)
            HomotopyContinuation.HCCore.homotopy_prepare_taylor!(H_test, seg, c_eval, nothing)
            tx1 = ModelKit.TaylorVector{1}(reshape(copy(x0), 1, n_dim))
            HomotopyContinuation.HCCore.homotopy_taylor!(u1, Val(1), H_test, seg, tx1, c_eval, nothing; incremental = false)
            x1 = -(F_lu \ u1)
            tx2 = ModelKit.TaylorVector{2}(vcat(reshape(x0, 1, n_dim), reshape(x1, 1, n_dim)))
            HomotopyContinuation.HCCore.homotopy_taylor!(u2, Val(2), H_test, seg, tx2, c_eval, nothing; incremental = true)
            x2 = -(F_lu \ u2)
            tx3 = ModelKit.TaylorVector{3}(vcat(reshape(x0, 1, n_dim), reshape(x1, 1, n_dim), reshape(x2, 1, n_dim)))
            HomotopyContinuation.HCCore.homotopy_taylor!(u3, Val(3), H_test, seg, tx3, c_eval, nothing; incremental = true)
            x3 = -(F_lu \ u3)
            # Scale step ε by jet magnitude so 4th-order remainder O((M ε)^4) is < 1e-12
            step_scale = max(1.0, norm(x1, Inf), sqrt(norm(x2, Inf)), cbrt(norm(x3, Inf)))
            ε = 1.0e-4 / step_scale
            u_eps = zeros(ComplexF64, n_dim)
            HomotopyContinuation.HCCore.homotopy_eval!(u_eps, H_test, seg, x0 .+ ε .* x1 .+ ε^2 .* x2 .+ ε^3 .* x3, c_eval - ε, nothing)
            err = norm(u_eps .- u0, Inf)
            @test err < 1.0e-11 * max(1.0, norm(u0, Inf))
            # Check HomotopySliceSystem exact c = r_e fiber agreement in F64 and DD
            if !(H_test isa ToricHomotopy)
                S_sl, _ = HomotopyContinuation.HCCore.slice_system_and_params(H_test, c_eval)
                @test S_sl isa HomotopyContinuation.HCCore.HomotopySliceSystem
                u_sl = zeros(ComplexF64, n_dim)
                ModelKit.evaluate!(u_sl, S_sl, x0, nothing)
                @test norm(u_sl .- u0, Inf) < 1.0e-13
                u_sl_dd = zeros(ComplexDF64, n_dim)
                ModelKit.evaluate!(u_sl_dd, S_sl, ComplexDF64.(x0), nothing)
                @test norm(ComplexF64.(u_sl_dd) .- u0, Inf) < 1.0e-13
            end
        end

        # Zero heap allocation check on hot F64 and DD evaluation, Jacobian & Taylor kernels
        for (H_alloc, n_dim) in (
                (H_td, 5),
                (H_mh, 6),
                (H_ph, 5),
                (CoefficientHomotopy(H_ph.F_target_scaled, H_ph.F_generic), 5),
            )
            if H_alloc isa ToricHomotopy
                HomotopyContinuation.HCCore.set_active_path!(H_alloc, 1)
            end
            seg = HomotopyContinuation.HCCore.make_segment(H_alloc)
            HomotopyContinuation.set_segment!(seg, H_alloc, 1.0, 0.0)
            x_a = ones(ComplexF64, n_dim)
            u_a = zeros(ComplexF64, n_dim)
            U_a = zeros(ComplexF64, n_dim, n_dim)
            HomotopyContinuation.HCCore.homotopy_eval_and_jac!(u_a, U_a, H_alloc, seg, x_a, 0.5, nothing)
            @test (@allocated HomotopyContinuation.HCCore.homotopy_eval_and_jac!(u_a, U_a, H_alloc, seg, x_a, 0.5, nothing)) == 0
            tx3_a = ModelKit.TaylorVector{3}(ones(ComplexF64, 3, n_dim))
            HomotopyContinuation.HCCore.homotopy_prepare_taylor!(H_alloc, seg, 0.5, nothing)
            HomotopyContinuation.HCCore.homotopy_taylor!(u_a, Val(3), H_alloc, seg, tx3_a, 0.5, nothing; incremental = false)
            @test (@allocated HomotopyContinuation.HCCore.homotopy_taylor!(u_a, Val(3), H_alloc, seg, tx3_a, 0.5, nothing; incremental = false)) == 0
            # Extended DD zero-allocation check
            B_dd = HomotopyContinuation.HCCore.Extended{ComplexDF64}(H_alloc, n_dim, n_dim)
            B_dd.x .= ComplexDF64.(x_a)
            HomotopyContinuation.HCCore.homotopy_eval_and_jac!(B_dd.u, B_dd.U, H_alloc, seg, B_dd.x, 0.5, B_dd)
            @test (@allocated HomotopyContinuation.HCCore.homotopy_eval_and_jac!(B_dd.u, B_dd.U, H_alloc, seg, B_dd.x, 0.5, B_dd)) == 0
        end
    end

    @testset "3. End-to-End Correctness & Certification (Katsura-5/6, Cyclic-5/6)" begin
        k5 = _ss_make_katsura(5)
        for ss in (:total_degree, :polyhedral, :auto)
            R = solve(k5; start_system = ss, certify = :full)
            @test nregular(R) == 32
            @test nfailed(R) == 0
            @test ncertified(R.certification) == 32
            @test ndistinct_certified(R.certification) == 32
        end

        k6 = _ss_make_katsura(6)
        R_k6 = solve(k6; start_system = :auto, certify = :mild)
        @test nregular(R_k6) == 64
        @test nfailed(R_k6) == 0
        @test ndistinct_certified(R_k6.certification) == 64

        c5 = _ss_make_cyclic(5)
        R_c5_ph = solve(c5; start_system = :polyhedral, certify = :full)
        @test length(R_c5_ph.records) == 70
        @test nregular(R_c5_ph) == 70
        @test nfailed(R_c5_ph) == 0
        @test ndistinct_certified(R_c5_ph.certification) == 70

        R_c5_td = solve(c5; start_system = :total_degree, certify = :mild)
        @test length(R_c5_td.records) == 120
        @test nregular(R_c5_td) == 70
        @test nat_infinity(R_c5_td) == 50
        @test nfailed(R_c5_td) == 0
        @test ndistinct_certified(R_c5_td.certification) == 70

        c6 = _ss_make_cyclic(6)
        R_c6 = solve(c6; start_system = :polyhedral, certify = :mild)
        @test length(R_c6.records) == 156
        @test nregular(R_c6) == 156
        @test nfailed(R_c6) == 0
        @test ndistinct_certified(R_c6.certification) == 156
    end

    @testset "4. Eigenvalue, Dense Product-of-Simplices & Explicit Variable Groups" begin
        # Dense 5×5 Eigenvalue system (Av - λv = 0, c'v - 1 = 0): TD = 32 -> auto m-Bézout = 5
        n_eig = 5
        @var v[1:n_eig] λ
        rng_e = Random.Xoshiro(99)
        A_mat = randn(rng_e, n_eig, n_eig)
        c_vec = randn(rng_e, n_eig)
        eqs_eig = vcat(
            Expression[sum(A_mat[i, j] * v[j] for j in 1:n_eig) - λ * v[i] for i in 1:n_eig],
            Expression[sum(c_vec[j] * v[j] for j in 1:n_eig) - 1],
        )
        sys_eig = System(eqs_eig, vcat(collect(v), [λ]))
        @test bezout_number(sys_eig) == 32
        @test multihomogeneous_bezout_number(sys_eig) == 5
        R_eig = solve(sys_eig; start_system = :multihomogeneous, certify = :full)
        @test length(R_eig.records) == 5
        @test nregular(R_eig) == 5
        @test ndistinct_certified(R_eig.certification) == 5

        # Dense bilinear product-of-simplices on ℙ^2 × ℙ^2: TD = 16, m-Bézout = 6
        # Verify `:auto` short-circuits directly to 1-stage `:multihomogeneous`!
        @var a1 a2 b1 b2
        rng_b = Random.Xoshiro(404)
        eqs_bil = Expression[]
        for _ in 1:4
            e = Expression(randn(rng_b))
            for u in (a1, a2)
                e += randn(rng_b) * u
            end
            for w in (b1, b2)
                e += randn(rng_b) * w
            end
            for u in (a1, a2), w in (b1, b2)
                e += randn(rng_b) * u * w
            end
            push!(eqs_bil, e)
        end
        sys_bil = System(eqs_bil, [a1, a2, b1, b2])
        @test bezout_number(sys_bil) == 16
        @test multihomogeneous_bezout_number(sys_bil) == 6
        R_bil = solve(sys_bil; start_system = :auto, certify = :full)
        @test length(R_bil.records) == 6
        @test !haskey(R_bil.seconds, :toric) # 1-stage multihomogeneous short-circuit!
        @test ndistinct_certified(R_bil.certification) == 6

        # Explicit variable_groups honored directly
        R_eig_vg = solve(sys_eig; variable_groups = [collect(v), [λ]], certify = :mild)
        @test length(R_eig_vg.records) == 5
        @test ndistinct_certified(R_eig_vg.certification) == 5
    end

    @testset "5. Affine Zero-Coordinate Roots (`only_torus = false` vs `true`) & 12-Var Nash" begin
        @var x1 x2 x3
        sys_zero = System(
            [
                x1 * (x1 + x2 - 3),
                x2 * (2 * x1 - x2 + 2),
                x1 + x2 + x3^2 + x3 - 2,
            ], [x1, x2, x3]
        )
        @test mixed_volume(sys_zero; only_torus = true) == 2
        @test mixed_volume(sys_zero; only_torus = false) == 8

        R_tor = solve(sys_zero; start_system = :polyhedral, only_torus = true, certify = :full)
        @test nregular(R_tor) == 2
        @test ndistinct_certified(R_tor.certification) == 2

        R_aff = solve(sys_zero; start_system = :polyhedral, only_torus = false, certify = :full)
        @test nregular(R_aff) == 8
        @test ndistinct_certified(R_aff.certification) == 8
        @test count(s -> any(z -> abs(z) < 1.0e-10, s), solutions(R_aff)) == 6

        # 12-variable 3-player 3-strategy Nash equilibrium system with boundary (p_{i,s} = 0)
        # and completely-mixed real equilibria (complementary slackness p_{i,s} * (u_{i,s} - v_i) = 0, ∑_s p_{i,s} = 1)
        @var p1[1:3] p2[1:3] p3[1:3] v1 v2 v3
        vars_nash = vcat(collect(p1), collect(p2), collect(p3), [v1, v2, v3])
        rng_n = Random.Xoshiro(2207)
        U1 = randn(rng_n, 3, 3, 3)
        U2 = randn(rng_n, 3, 3, 3)
        U3 = randn(rng_n, 3, 3, 3)
        u1(s) = sum(U1[s, j, k] * p2[j] * p3[k] for j in 1:3, k in 1:3)
        u2(s) = sum(U2[i, s, k] * p1[i] * p3[k] for i in 1:3, k in 1:3)
        u3(s) = sum(U3[i, j, s] * p1[i] * p2[j] for i in 1:3, j in 1:3)
        eqs_nash = Expression[]
        for s in 1:3
            push!(eqs_nash, p1[s] * (u1(s) - v1))
        end
        for s in 1:3
            push!(eqs_nash, p2[s] * (u2(s) - v2))
        end
        for s in 1:3
            push!(eqs_nash, p3[s] * (u3(s) - v3))
        end
        push!(eqs_nash, p1[1] + p1[2] + p1[3] - 1)
        push!(eqs_nash, p2[1] + p2[2] + p2[3] - 1)
        push!(eqs_nash, p3[1] + p3[2] + p3[3] - 1)
        sys_nash = System(eqs_nash, vars_nash)
        # Solve with only_torus = false (tearing = :none to exercise full 12-var zero-augmented polyhedral!)
        R_nash_aff = solve(
            sys_nash; start_system = :polyhedral, only_torus = false,
            tearing = :none, certify = :mild, workers = 1
        )
        @test nfailed(R_nash_aff) == 0
        @test ndistinct_certified(R_nash_aff.certification) == nregular(R_nash_aff)
        # Must recover all 27 pure-strategy vertices (where 6 of the 9 p_{i,s} are zero!) plus mixed equilibria
        sols_nash = solutions(R_nash_aff)
        @test length(sols_nash) >= 27
        @test count(s -> count(k -> abs(s[k]) < 1.0e-9, 1:9) >= 6, sols_nash) == 27
    end

    @testset "6. Extreme Coefficient Scaling (10^-18 .. 10^+18) & Original-System Certification" begin
        @var x y z
        sys_llr = System([-1 - 24000 * y + 1.0e-12 * x^3, -9 + 50 * x * y - 1.0e6 * y^2], [x, y])
        R_llr = solve(sys_llr; start_system = :auto, certify = :full)
        @test nregular(R_llr) == 6
        @test ndistinct_certified(R_llr.certification) == 6
        F_llr = InterpretedSystem(sys_llr)
        for s in solutions(R_llr)
            @test norm(evaluate(F_llr, s), Inf) < 1.0e-8 * max(1.0, norm(s, Inf))
        end

        # 3-variable extreme 1e-18 .. 1e+18 scaled sparse system
        sys_ext = System(
            [
                1.0e-18 * x^2 + 1.0e6 * y - 1.0,
                1.0e18 * y^2 - 1.0e-6 * z - 2.0,
                1.0e-9 * x * z + 1.0e9 * y * z - 3.0,
            ], [x, y, z]
        )
        R_ext = solve(sys_ext; start_system = :polyhedral, certify = :full)
        @test nfailed(R_ext) == 0
        @test nregular(R_ext) >= 4
        @test ndistinct_certified(R_ext.certification) == nregular(R_ext)
    end

    @testset "7. Isolated Singular Roots & LVZ Deflation" begin
        @var x1 x2
        # Ojika1: simple root (-3, -6) + multiplicity-3 isolated singular root (1, 2)
        sys_oj = System([x1^2 + x2 - 3, x1 + 0.125 * x2^2 - 1.5], [x1, x2])
        R_oj = solve(sys_oj; start_system = :auto, targets = :isolated, certify = :full)
        @test nregular(R_oj) == 1
        @test ndistinct_certified(R_oj.certification) == 1
        @test norm(solutions(R_oj)[1] - ComplexF64[-3.0, -6.0], Inf) < 1.0e-10
        @test nsingular(R_oj; counting_multiplicities = true) == 3
        @test length(R_oj.clusters) == 1
        cl = R_oj.clusters[1]
        @test cl.multiplicity == 3
        @test cl.consistent
        @test cl.dim == 0
        @test norm(cl.point - ComplexF64[1.0, 2.0], Inf) < 1.0e-7
    end

    @testset "8. Overdetermined (m > n), Affine Tearing & Symbolic Determinant Systems" begin
        # Overdetermined 4×2 system with excess roots filtered out (true intersection: (1,2) and (-1,-2))
        @var x y
        sys_od = System(
            [
                x^2 + y^2 - 5,
                x * y - 2,
                (x - 1) * (x + 1), # vanishes on (1,2) and (-1,-2) only!
                x^2 - y^2 + 3,     # vanishes on (1,2) and (-1,-2) only!
            ], [x, y]
        )
        R_od = solve(sys_od; start_system = :auto, certify = :full)
        @test nregular(R_od) == 2
        @test ndistinct_certified(R_od.certification) == 2
        @test nexcess_solutions(R_od) >= 1
        for s in solutions(R_od)
            @test norm(evaluate(sys_od, s), Inf) < 1.0e-10
        end

        # Overdetermined 5×4 twisted cubic slice (3 simple roots)
        @var t1 t2 t3 t4
        sys_tc = System(
            [
                t1 * t3 - t2^2,
                t2 * t4 - t3^2,
                t1 * t4 - t2 * t3,
                t1 + 2 * t2 - t3 + 3 * t4 - 1,
                2 * t1 - t2 + 4 * t3 - t4 - 2,
            ], [t1, t2, t3, t4]
        )
        R_tc = solve(sys_tc; start_system = :auto, certify = :full)
        @test nregular(R_tc) == 3
        @test ndistinct_certified(R_tc.certification) == 3

        # Affine-tearing reducible system (n = 8 -> n_core = 3)
        @var z[1:8]
        eqs_tear = Expression[
            z[1]^2 + z[2] - 2,
            z[2]^2 + z[3] - 3,
            z[3]^2 + z[1] - 4,
            z[4] - (2 * z[1] + 1),
            z[5] - (3 * z[2] - 2),
            z[6] - (z[3] + 4),
            z[7] - (z[4] - z[5] + 1),
            z[8] - (z[6] + 2 * z[7] - 3),
        ]
        sys_tear = System(eqs_tear, collect(z))
        @test paths_to_track(sys_tear; start_system = :auto, tearing = :safe) == 8
        R_tear = solve(sys_tear; start_system = :auto, tearing = :safe, certify = :full)
        @test length(R_tear.records) == 8
        @test nregular(R_tear) == 8
        @test ndistinct_certified(R_tear.certification) == 8
        @test all(length(s) == 8 for s in solutions(R_tear))

        # Symbolic determinant polynomial system (3×3 det -> degree-9 univariate reduction)
        @var d1 d2 d3
        M_det = Expression[
            d1 1.0 d2;
            d2 d3 1.0;
            1.0 d1 d3
        ]
        sys_det = System(
            [
                ModelKit.symbolic_det(M_det) - 1.0,
                d1^2 + d2 - 2.0,
                d2^2 + d3 - 3.0,
            ], [d1, d2, d3]
        )
        R_det = solve(sys_det; start_system = :auto, certify = :full)
        @test nfailed(R_det) == 0
        @test nregular(R_det) == 9
        @test ndistinct_certified(R_det.certification) == 9

        # Compact 7×7 `symbolic_det` huge-DAG test: `:auto` stays compact without expanding 7! terms!
        @var q1 q2
        rng_d7 = Random.Xoshiro(707)
        A0 = randn(rng_d7, 7, 7)
        A1 = randn(rng_d7, 7, 7)
        A2 = randn(rng_d7, 7, 7)
        M7 = Expression[A0[i, j] + A1[i, j] * q1 + A2[i, j] * q2 for i in 1:7, j in 1:7]
        sys_det7 = System(
            [
                ModelKit.symbolic_det(M7),
                q1^2 + q2^2 - 1.0,
            ], [q1, q2]
        )
        @test bezout_number(sys_det7) == 14
        R_det7 = solve(sys_det7; start_system = :auto, certify = :mild)
        @test !haskey(R_det7.seconds, :toric) # stayed on compact unexpanded DAG!
        @test nfailed(R_det7) == 0
        @test nregular(R_det7) == 14
        @test ndistinct_certified(R_det7.certification) == 14
    end

    @testset "9. Multi-Threading & 8-Wide SIMD vs Scalar Determinism" begin
        c5 = _ss_make_cyclic(5)
        opts_scalar = TrackerOptions(; predictor = :taylor, predictor_order = 2, trust_region = false)
        for ss in (:total_degree, :polyhedral)
            R_simd = solve(c5; start_system = ss, seed = 42, workers = 1, certify = :mild)
            R_scal = solve(
                c5; start_system = ss, seed = 42, workers = 1,
                options = opts_scalar, retrack = (opts_scalar,), certify = :mild
            )
            R_mt = solve(c5; start_system = ss, seed = 42, workers = 4, certify = :mild)
            @test nregular(R_simd) == 70
            @test nregular(R_scal) == 70
            @test nregular(R_mt) == 70
            @test ndistinct_certified(R_simd.certification) == 70
            @test ndistinct_certified(R_mt.certification) == 70
        end
    end

    @testset "10. Reusable Parametric & Nonparametric `Solver` Bootstrap" begin
        # Parametric Solver with offline polyhedral bootstrap + 5 fast online solves
        @var x y a b c
        sys_p = System(
            [x^2 + a * x * y + y^2 - b, x * y^2 + c * x - 1];
            variables = [x, y], parameters = [a, b, c],
        )
        S_par = Solver(sys_p; start_system = :polyhedral, seed = 11, certify = :mild, workers = 1)
        @test S_par.base_starts !== nothing
        @test length(S_par.base_starts) == 6
        rng_p = Random.Xoshiro(555)
        for k in 1:5
            qk = ComplexF64[complex(randn(rng_p), randn(rng_p)) for _ in 1:3]
            Rk = solve(S_par; target_parameters = qk)
            @test nregular(Rk) == 6
            @test ndistinct_certified(Rk.certification) == 6
        end

        # Backward compatibility: Solver(sys_p) without start_system does NOT eagerly bootstrap
        S_compat = Solver(sys_p; certify = :mild, workers = 1)
        @test S_compat.base_starts === nothing
        # Explicit starts still work identically
        q_test = ComplexF64[0.5 + 0.1im, 2.0 - 0.3im, -0.7 + 0.2im]
        R_compat = solve(
            S_compat, S_par.base_starts;
            start_parameters = S_par.base_p0, target_parameters = q_test
        )
        @test nregular(R_compat) == 6
        # Calling solve(S_compat; target_parameters = q_test) without starts lazily bootstraps!
        R_lazy = solve(S_compat; target_parameters = q_test)
        @test S_compat.base_starts !== nothing
        @test nregular(R_lazy) == 6

        # Nonparametric reusable Solver across :total_degree, :multihomogeneous, and :polyhedral
        c5 = _ss_make_cyclic(5)
        S_np_ph = Solver(c5; start_system = :polyhedral, seed = 7, certify = :mild, workers = 1)
        R_np1 = solve(S_np_ph)
        R_np2 = solve(S_np_ph)
        @test nregular(R_np1) == 70 && nregular(R_np2) == 70
        @test ndistinct_certified(R_np1.certification) == 70
        @test ndistinct_certified(R_np2.certification) == 70

        k5 = _ss_make_katsura(5)
        S_np_td = Solver(k5; start_system = :total_degree, seed = 7, certify = :mild, workers = 1)
        @test ndistinct_certified(solve(S_np_td).certification) == 32
    end

    @testset "11. Verbatim arXiv Stress Systems (WP-SS6.B)" begin
        # B.1 Chandrasekhar H-equation (n = 8, c = 0.51234):
        # Node quadrature μ_i = (i-1)/N gives H_1 = 1 and MV = 2^7 = 128 (PHCpack chandra8);
        # midpoint quadrature μ_i = (2i-1)/(2N) for N = 7 also gives MV = 2^7 = 128.
        let
            N = 8
            c_val = 0.51234
            @var Hc[1:N]
            eqs_ch = Expression[Hc[1] - 1]
            for i in 2:N
                μi = (i - 1) / N
                push!(
                    eqs_ch, Hc[i] - (c_val / (2 * N)) * Hc[i] *
                        sum((μi / (μi + (j - 1) / N)) * Hc[j] for j in 1:N) - 1
                )
            end
            sys_ch = System(eqs_ch, collect(Hc))
            @test paths_to_track(sys_ch; start_system = :auto) == 128
            R_ch = solve(sys_ch; start_system = :auto, certify = :mild, workers = 1)
            @test nfailed(R_ch) == 0
            @test nregular(R_ch) == 128
            @test ndistinct_certified(R_ch.certification) == 128
        end

        # B.2 Zero-Torus Convex GNEP KKT (arXiv:2208.03931 Ex. 5.3, n = 6)
        let
            @var x11 x12 x2 l1 l21 l22
            sys_kkt = System(
                [
                    2 * (x11 - 1) + x2 + 2 * l1 * x11,
                    2 * (x12 - 1) - x2 + 2 * l1 * x12,
                    3 * x2^2 - x11 * x12 - 1 - 3 * l21 + l22,
                    l1 * (2 - x11^2 - x12^2 - x2),
                    l21 * (3 * x2 - x11^2 - x12^2),
                    l22 * (1 - x2),
                ], [x11, x12, x2, l1, l21, l22]
            )
            @test mixed_volume(sys_kkt; only_torus = true) == 0
            _, st_emp = polyhedral_start_system(sys_kkt; only_torus = true)
            @test length(st_emp) == 0
            R_t = solve(sys_kkt; start_system = :polyhedral, only_torus = true, certify = :mild)
            @test length(solutions(R_t)) == 0
            @test nfailed(R_t) == 0
            @test mixed_volume(sys_kkt; only_torus = false) == 23
            R_a = solve(sys_kkt; start_system = :polyhedral, only_torus = false, certify = :full)
            @test nfailed(R_a) == 0
            @test nregular(R_a) == 17
            @test ndistinct_certified(R_a.certification) == 17
        end

        # B.3 2-Player Unconstrained NEP (arXiv:2208.03931 Ex. 3.3, n = 2)
        let
            @var x1 x2
            sys_nep = System([x1 * x2^3 - x2^2 - 2 * x2, x1^3 * x2 - x1^2 - 2 * x1], [x1, x2])
            @test mixed_volume(sys_nep; only_torus = true) == 3
            @test mixed_volume(sys_nep; only_torus = false) == 8
            R_t = solve(sys_nep; start_system = :polyhedral, only_torus = true, certify = :full)
            R_a = solve(sys_nep; start_system = :polyhedral, only_torus = false, certify = :full)
            @test ndistinct_certified(R_t.certification) == 3
            @test ndistinct_certified(R_a.certification) == 6
        end

        # B.4 Hirzebruch H_2 Torus-to-Hyperplane Degeneration (arXiv:2012.04255 Ex. 2.1 & 2.3)
        let
            @var t1 t2
            sys2 = System([1 + t1 + t2 + t1 * t2 + t1^2 * t2 + t1^3 * t2, 2 + t2 + t1 * t2 + t1^2 * t2], [t1, t2])
            sys1 = System([1 + t1 + t2 + t1 * t2 + t1^2 * t2 + t1^3 * t2, 1 + t2 + t1 * t2 + t1^2 * t2], [t1, t2])
            @test ndistinct_certified(solve(sys2; start_system = :polyhedral, only_torus = true, certify = :full).certification) == 3
            @test ndistinct_certified(solve(sys2; start_system = :polyhedral, only_torus = false, certify = :full).certification) == 3
            R1_t = solve(sys1; start_system = :polyhedral, only_torus = true, certify = :full)
            R1_a = solve(sys1; start_system = :polyhedral, only_torus = false, certify = :full)
            @test ndistinct_certified(R1_t.certification) == 1
            @test nat_infinity(R1_t) == 2
            @test nfailed(R1_t) == 0
            @test norm(solutions(R1_t)[1] - ComplexF64[-1.0, -1.0], Inf) < 1.0e-10
            @test ndistinct_certified(R1_a.certification) == 2
        end

        # B.5 Bott-Samelson GL_3/B 1D Curve at Toric Infinity (arXiv:2012.04255 Exp. 4)
        let
            @var x y z
            rng = Random.Xoshiro(2012)
            eqs_bs = Expression[]
            for _ in 1:3
                c = [complex(randn(rng), randn(rng)) for _ in 1:8]
                push!(
                    eqs_bs, c[1] + c[2] * x + c[3] * y + c[4] * z + c[5] * x * z + c[6] * y * z +
                        c[7] * (x^2 * z + x * y) + c[8] * (x * y * z + y^2)
                )
            end
            sys_bs = System(eqs_bs, [x, y, z])
            @test bezout_number(sys_bs) == 27
            @test mixed_volume(sys_bs; only_torus = true) == 10
            R_bs = solve(sys_bs; start_system = :polyhedral, only_torus = true, certify = :full)
            @test nregular(R_bs) == 6
            @test nat_infinity(R_bs) == 4
            @test nfailed(R_bs) == 0
            @test ndistinct_certified(R_bs.certification) == 6
        end

        # B.6 Non-Cyclic Multi-Factor SNF / HNF Binomial Cell Stress (arXiv:2001.04228 & 1910.01957)
        let
            @var x y
            sys_lac = System(
                [
                    1 + 2 * y^4 + 4 * x^3 * y^3 + 8 * x^6 * y^6 + 16 * x^12,
                    3 + 5 * x^3 * y^7 + 7 * x^6 * y^2 + 11 * x^9 * y + 13 * x^9 * y^5,
                ], [x, y]
            )
            @test mixed_volume(sys_lac) == 120
            R_lac = solve(sys_lac; start_system = :polyhedral, certify = :mild)
            @test nfailed(R_lac) == 0
            @test nregular(R_lac) == 120
            @test ndistinct_certified(R_lac.certification) == 120

            @var c1 c2 c3
            rng = Random.Xoshiro(1910)
            sys_cube = System(
                Expression[
                    randn(rng) + randn(rng) * c3^4 + randn(rng) * c2^4 + randn(rng) * c1^4
                        for _ in 1:3
                ], [c1, c2, c3]
            )
            @test mixed_volume(sys_cube) == 64
            R_cube = solve(sys_cube; start_system = :polyhedral, certify = :mild)
            @test nfailed(R_cube) == 0
            @test nregular(R_cube) == 64
            @test ndistinct_certified(R_cube.certification) == 64
        end

        # B.7 Patchworked vs Non-Patchworked Scaling (arXiv:2207.05323 Ex. 3.4 & Rem. 4.2)
        let
            @var x y
            for c_val in (24000.0, 240.0)
                sys_p = System([-1 - c_val * y + x^3, -9 + 50 * x * y - y^2], [x, y])
                R_p = solve(sys_p; start_system = :polyhedral, certify = :full)
                @test ndistinct_certified(R_p.certification) == 6
                @test count(ct -> ct.certified && ct.real, R_p.certification.certificates) == 4
            end
        end

        # B.8 Wirtinger K_4 ACPF (arXiv:1412.8054) & Multiaffine Derangements !5 = 44 (arXiv:2302.04117)
        let
            @var v[1:3] u[1:3]
            rng = Random.Xoshiro(1412)
            Y = [complex(randn(rng), randn(rng)) for _ in 1:3, _ in 1:3]
            Y0 = [complex(randn(rng), randn(rng)) for _ in 1:3]
            S = [complex(randn(rng), randn(rng)) for _ in 1:3]
            sys_k4 = System(
                vcat(
                    Expression[v[i] * (Y0[i] + sum(Y[i, j] * u[j] for j in 1:3)) - S[i] for i in 1:3],
                    Expression[u[i] * (conj(Y0[i]) + sum(conj(Y[i, j]) * v[j] for j in 1:3)) - conj(S[i]) for i in 1:3],
                ), vcat(collect(v), collect(u))
            )
            @test bezout_number(sys_k4) == 64
            @test multihomogeneous_bezout_number(sys_k4) == 20
            R_k4 = solve(sys_k4; start_system = :multihomogeneous, certify = :full)
            @test ndistinct_certified(R_k4.certification) == 20

            @var xm[1:4] λm
            rng2 = Random.Xoshiro(2302)
            f_e = zero(Expression)
            g_e = zero(Expression)
            for mask in 0:15
                mon = one(Expression)
                for j in 1:4
                    ((mask >> (j - 1)) & 1) == 1 && (mon *= xm[j])
                end
                f_e += randn(rng2) * mon
                g_e += randn(rng2) * mon
            end
            sys_ma = System(
                vcat(
                    Expression[differentiate(g_e, xm[i]) - λm * differentiate(f_e, xm[i]) for i in 1:4],
                    Expression[f_e],
                ), vcat(collect(xm), [λm])
            )
            @test bezout_number(sys_ma) == 1024
            @test multihomogeneous_bezout_number(sys_ma) == 44
            @test mixed_volume(sys_ma; only_torus = false) == 44
            R_ma = solve(sys_ma; start_system = :multihomogeneous, certify = :full)
            @test ndistinct_certified(R_ma.certification) == 44
        end
    end

    @testset "12. Addendum Guards (2-Arg Size, n >= 25 Auto m-Hom, Multiscale Stage-2, Factored DAG)" begin
        # 2-arg Base.size(H, d) across all 4 start-system homotopies and HomotopySliceSystem
        c5 = _ss_make_cyclic(5)
        H_td, _ = total_degree_start_system(c5; seed = 3)
        H_mh, _ = multihomogeneous_start_system(c5; seed = 3)
        H_ph, _ = polyhedral_start_system(c5; seed = 3)
        H_cf = CoefficientHomotopy(H_ph.F_target_scaled, H_ph.F_generic)
        for H in (H_td, H_mh, H_ph, H_cf)
            @test size(H, 1) == 5 && size(H, 2) == 5
            sl = HomotopyContinuation.HCCore.HomotopySliceSystem(H, 0.25)
            @test size(sl, 1) == 5 && size(sl, 2) == 5
        end

        # High-dimensional n = 26 Lagrange quadric critical points: TD = 2^26, auto m-hom = 50
        let
            n_q = 25
            @var xq[1:n_q] λq
            rng_q = Random.Xoshiro(2526)
            A_q = randn(rng_q, n_q, n_q); A_q = 0.5 * (A_q + A_q')
            B_q = randn(rng_q, n_q, n_q); B_q = 0.5 * (B_q + B_q') + 3.0 * I
            eqs_q = Expression[
                sum(A_q[i, j] * xq[j] for j in 1:n_q) - λq * sum(B_q[i, j] * xq[j] for j in 1:n_q)
                    for i in 1:n_q
            ]
            # Normalize via quadratic sphere sum(x_j^2) = 1 -> 2 * n_q = 50 roots!
            push!(eqs_q, sum(xq[j]^2 for j in 1:n_q) - 1.0)
            sys_q = System(eqs_q, vcat(collect(xq), [λq]))
            @test paths_to_track(sys_q; start_system = :auto) == 50
            R_q = solve(sys_q; start_system = :auto, certify = :mild)
            @test !haskey(R_q.seconds, :toric) # bypassed MixedSubdivisions via n >= 25 guard!
            @test nfailed(R_q) == 0
            @test nregular(R_q) == 50
            @test ndistinct_certified(R_q.certification) == 50
        end

        # Smart Amoeba-Matched 2-Stage (WP-SS7) on multiscale Sturm-Viro 1e36 (arXiv:1910.01957 Ex. 4.1)
        let
            @var sv_x sv_y
            t_sv = 0.001
            # Verbatim arXiv:1910.01957 Ex. 2.13 / 4.1 (`sturm_viro_multiscale_1e24.toml`):
            # coefficients span 1 .. 1e-36; 6 smooth real roots spanning 1e-12 .. 1e12!
            sys_sv = System(
                [
                    sv_y^3 - t_sv * sv_x * sv_y^2 - t_sv^5 * sv_x^2 * sv_y + t_sv^12 * sv_x^3 -
                        t_sv * sv_y^2 + t_sv^4 * sv_x * sv_y - t_sv^9 * sv_x^2 -
                        t_sv^5 * sv_y - t_sv^9 * sv_x + t_sv^12,
                    t_sv^8 * sv_y^2 - t_sv^6 * sv_x * sv_y + t_sv^6 * sv_x^2 -
                        t_sv^3 * sv_y - t_sv^2 * sv_x + 1.0,
                ], [sv_x, sv_y]
            )
            R_sv = solve(sys_sv; start_system = :polyhedral, certify = :full)
            @test !haskey(R_sv.seconds, :normalize) # clean 2-stage (no 3-stage ParameterHomotopy!)
            @test haskey(R_sv.seconds, :toric)
            @test nfailed(R_sv) == 0
            @test nregular(R_sv) == 6
            @test ndistinct_certified(R_sv.certification) == 6
            @test count(ct -> ct.certified && ct.real, R_sv.certification.certificates) == 6
        end

        # Factored-DAG exactness guard (bacillus_subtilis-style `(0.2 + y) * (...)` cancellation at infinity)
        let
            @var fw1 fw2 fsig
            # In exact arithmetic, when fsig = -0.2, eq1 reduces to 1.6*(1 - 6) = -8 != 0
            # (so no finite root at fsig = -0.2; paths with fw1, fw2 -> ∞ go cleanly to infinity).
            # Float64 expansion of `(0.2 + fsig)*(-0.7*fw1 - 3600*fw1^2 + 36*fw2)` would break this!
            sys_fac = System(
                [
                    (-0.7 * fw1 - 3600.0 * fw1^2 + 36.0 * fw2) * (0.2 + fsig) + 1.6 * (1.0 + 30.0 * fsig),
                    -18.7 * fw2 + 1800.0 * fw1^2 - 3600.0 * fw2 * fsig,
                    (-0.7 * fsig - 3600.0 * fw2 * fsig) * (0.2 + fsig) + 0.4 * (1.0 + 30.0 * fsig),
                ], [fw1, fw2, fsig]
            )
            R_fac = solve(sys_fac; start_system = :polyhedral, certify = :full)
            @test nfailed(R_fac) == 0
            # Every regular solution must certify cleanly on the original factored system (zero phantom roots!)
            @test ndistinct_certified(R_fac.certification) == nregular(R_fac)
            @test all(ct -> ct.certified, R_fac.certification.certificates)
        end
    end

    @testset "13. Review Regressions (LU Sparsity, Multiscale Torus Filter, Scaling Defaults, Polish)" begin
        # 13.1 Structural LU & BatchSchurLU sparsity guard on 12x12 permuted banded system
        # (< 8 roots = scalar path, >= 8 roots = 8-wide SIMD BatchWorkspace; max_dd_steps = 0!)
        @var pb[1:12]
        for (n_quad, exp_roots) in ((2, 4), (3, 8))
            eqs_pb = Expression[
                i <= n_quad ? pb[mod1(i + 5, 12)]^2 - 1.5 :
                    pb[mod1(i + 5, 12)] + 0.3 * pb[mod1(i + 6, 12)] - 1.1
                    for i in 1:12
            ]
            sys_pb = System(eqs_pb, collect(pb))
            H_td_pb, _ = total_degree_start_system(sys_pb; seed = 5)
            H_mh_pb, _ = multihomogeneous_start_system(sys_pb; seed = 5)
            @test !H_td_pb.jac_subset_F
            @test !H_mh_pb.jac_subset_F
            @test HomotopyContinuation.HCCore.homotopy_lu(H_td_pb, 12).tag == HomotopyContinuation.HCCore.LU_SPLIT
            @test HomotopyContinuation.HCCore.homotopy_lu(H_mh_pb, 12).tag == HomotopyContinuation.HCCore.LU_SPLIT
            @test !HomotopyContinuation.HCCore.allow_batch_schur(H_td_pb)
            @test !HomotopyContinuation.HCCore.allow_batch_schur(H_mh_pb)
            opts_f64_only = TrackerOptions(; max_precision = :float64)
            for ss in (:total_degree, :multihomogeneous)
                # The step limits below depend on the randomly chosen start system.
                R_pb = solve(
                    sys_pb; seed = 8, start_system = ss, tearing = :none,
                    options = opts_f64_only, retrack = (opts_f64_only,),
                    certify = :mild, workers = 1
                )
                @test nfailed(R_pb) == 0
                @test nregular(R_pb) == exp_roots
                @test ndistinct_certified(R_pb.certification) == exp_roots
                max_steps = maximum(r -> r.attempts[1].accepted_steps, R_pb.records)
                max_rej = maximum(r -> r.attempts[1].rejected_steps, R_pb.records)
                @test max_steps < 90
                @test max_rej == 0
            end
        end

        # Verify CoefficientHomotopy jac_subset_F check (false when G touches extra vars)
        @var ca cb
        F_sp = InterpretedSystem(System([ca^2 - 1, cb^2 - 1], [ca, cb]))
        G_dn = InterpretedSystem(System([ca^2 + cb - 1, ca + cb^2 - 1], [ca, cb]))
        H_cf_mis = CoefficientHomotopy(F_sp, G_dn)
        @test !H_cf_mis.jac_subset_F
        @test HomotopyContinuation.HCCore.homotopy_lu(H_cf_mis, 2).tag == HomotopyContinuation.HCCore.LU_SPLIT

        # 13.2 Multiscale only_torus = true with certify = :none (no false drops on 1e-12..1e12 roots,
        # while still filtering true coordinate-hyperplane root (0, -1) on Hirzebruch H_2 at c = 1!)
        let
            @var sv_x sv_y
            t_sv = 0.001
            sys_sv = System(
                [
                    sv_y^3 - t_sv * sv_x * sv_y^2 - t_sv^5 * sv_x^2 * sv_y + t_sv^12 * sv_x^3 -
                        t_sv * sv_y^2 + t_sv^4 * sv_x * sv_y - t_sv^9 * sv_x^2 -
                        t_sv^5 * sv_y - t_sv^9 * sv_x + t_sv^12,
                    t_sv^8 * sv_y^2 - t_sv^6 * sv_x * sv_y + t_sv^6 * sv_x^2 -
                        t_sv^3 * sv_y - t_sv^2 * sv_x + 1.0,
                ], [sv_x, sv_y]
            )
            R_sv_nc = solve(sys_sv; start_system = :polyhedral, only_torus = true, certify = :none)
            @test nfailed(R_sv_nc) == 0
            @test nregular(R_sv_nc) == 6
            @test nat_infinity(R_sv_nc) == 0

            @var h1 h2
            sys_h2 = System([1 + h1 + h2 + h1 * h2 + h1^2 * h2 + h1^3 * h2, 1 + h2 + h1 * h2 + h1^2 * h2], [h1, h2])
            R_h2_nc = solve(sys_h2; start_system = :polyhedral, only_torus = true, certify = :none)
            @test nfailed(R_h2_nc) == 0
            @test nregular(R_h2_nc) == 1
            @test nat_infinity(R_h2_nc) == 2
            @test norm(solutions(R_h2_nc)[1] - ComplexF64[-1.0, -1.0], Inf) < 1.0e-10
        end

        # 13.3 Low-level *_start_system builders default to scaling = :none (solutions directly satisfy F)
        let
            @var bx by
            sys_bad = System([-1 - 24000.0 * by + 1.0e-12 * bx^3, -9 + 50.0 * bx * by - 1.0e6 * by^2], [bx, by])
            F_bad = InterpretedSystem(sys_bad)
            H_td_b, st_td_b = total_degree_start_system(sys_bad; seed = 9)
            R_td_b = solve(H_td_b, st_td_b; certify = :full)
            @test nfailed(R_td_b) == 0
            @test ndistinct_certified(R_td_b.certification) == 6
            for s in solutions(R_td_b)
                @test norm(evaluate(F_bad, s), Inf) < 1.0e-6 * max(1.0, norm(s, Inf))
            end

            H_mh_b, st_mh_b = multihomogeneous_start_system(sys_bad; seed = 9)
            R_mh_b = solve(H_mh_b, st_mh_b; certify = :full)
            @test nfailed(R_mh_b) == 0
            @test ndistinct_certified(R_mh_b.certification) == 6
            for s in solutions(R_mh_b)
                @test norm(evaluate(F_bad, s), Inf) < 1.0e-6 * max(1.0, norm(s, Inf))
            end

            H_ph_b, _ = polyhedral_start_system(sys_bad; seed = 9)
            xr = ComplexF64[1.2 + 0.3im, -0.7 + 0.5im]
            @test norm(evaluate(H_ph_b.F_target_scaled, xr) .- evaluate(F_bad, xr), Inf) < 1.0e-10

            # HomotopySliceSystem worker_system & lazy parametric Solver bootstrap kwargs
            sl_w = HomotopyContinuation.worker_system(HomotopyContinuation.HCCore.HomotopySliceSystem(H_td_b, 0.25))
            @test sl_w isa HomotopyContinuation.HCCore.HomotopySliceSystem && sl_w.r_e == 0.25 && sl_w.H !== H_td_b

            @var lx ly lp
            sys_lz = System([lx * (lx - lp), ly^2 - lp]; variables = [lx, ly], parameters = [lp])
            S_lz = Solver(sys_lz; only_torus = true, seed = 17, certify = :mild, workers = 1)
            R_lz = solve(S_lz; target_parameters = ComplexF64[2.0])
            @test S_lz.base_p0 !== nothing
            @test S_lz.base_H.p == S_lz.base_p0
            @test length(S_lz.base_starts) == 2 # only_torus = true preserved in lazy bootstrap!
            @test ndistinct_certified(R_lz.certification) == 2
        end
    end

    @testset "14. WP-SS7: Smart Amoeba-Matched Binary-Archimedean 2-Stage & Support Guard" begin
        # 14.1 Per-cell binary gauge V^{-1} cancellation identity & direct solve(H_ph, st_ph)
        let
            @var sv_x sv_y
            t_sv = 0.001
            sys_sv = System(
                [
                    sv_y^3 - t_sv * sv_x * sv_y^2 - t_sv^5 * sv_x^2 * sv_y + t_sv^12 * sv_x^3 -
                        t_sv * sv_y^2 + t_sv^4 * sv_x * sv_y - t_sv^9 * sv_x^2 -
                        t_sv^5 * sv_y - t_sv^9 * sv_x + t_sv^12,
                    t_sv^8 * sv_y^2 - t_sv^6 * sv_x * sv_y + t_sv^6 * sv_x^2 -
                        t_sv^3 * sv_y - t_sv^2 * sv_x + 1.0,
                ], [sv_x, sv_y]
            )
            H_sv, st_sv = polyhedral_start_system(sys_sv; scaling = :none, seed = 2026)
            @test H_sv.has_cell_gauge
            @test length(st_sv) == 6
            # Every cell-gauged start root has |z^(0)_j| ∈ [1/√2, √2] unconditionally!
            lo_r = inv(sqrt(2.0)) - 1.0e-6
            hi_r = sqrt(2.0) + 1.0e-6
            for k in 1:length(st_sv)
                pt = st_sv[k]
                @test all(z -> lo_r <= abs(z) <= hi_r, pt)
            end
            # Direct solve(H_sv, st_sv) returns unscaled y-roots certified on H_sv.F_generic!
            R_s1 = solve(H_sv, st_sv; certify = :full)
            @test nfailed(R_s1) == 0
            @test nregular(R_s1) == 6
            @test ndistinct_certified(R_s1.certification) == 6
            @test all(is_certified, R_s1.certification.certificates)
            for s in solutions(R_s1)
                @test norm(evaluate(H_sv.F_generic, s), Inf) < 1.0e-10 * max(1.0, norm(s, Inf)^3)
            end

            # Endpoints of strongly scaled cells are polished to double-double accuracy.
            R_polished = solve(H_sv, collect(st_sv); certify = :none)
            extended = filter(r -> r.x_ext !== nothing, R_polished.records)
            @test !isempty(extended)
            PH = HomotopyContinuation.PolyhedralHomotopy
            cache = PH._ToricCellDupCache(H_sv)
            for r in extended
                cell = H_sv.cell_of_path[r.start]
                H_sv.active_cell[] = Int32(cell)
                z = [r.x_ext[j] * exp2(-H_sv.cell_e[j, cell]) for j in eachindex(r.x_ext)]
                PH._eval_toric_scalar!(cache.ud, nothing, H_sv, cache.sc_dd, z, one(ComplexDF64))
                @test maximum(abs, cache.ud) < 1.0e-28
            end

            # Reusable nonparametric Solver on multiscale system always pre-allocates pool_stage2!
            S_sv = Solver(sys_sv; start_system = :polyhedral, seed = 2026, certify = :full, workers = 1)
            @test S_sv.ab_initio !== nothing && S_sv.ab_initio.pool_stage2 !== nothing
            R_s_a = solve(S_sv)
            R_s_b = solve(S_sv)
            @test !haskey(R_s_a.seconds, :normalize) && !haskey(R_s_b.seconds, :normalize)
            @test nfailed(R_s_a) == 0 && nfailed(R_s_b) == 0
            @test ndistinct_certified(R_s_a.certification) == 6
            @test ndistinct_certified(R_s_b.certification) == 6
            @test count(ct -> ct.certified && ct.real, R_s_a.certification.certificates) == 6

            # Multi-threaded multiscale gauged Stage-1 + Stage-2 solve
            R_sv_mt = solve(sys_sv; start_system = :polyhedral, seed = 2026, certify = :full, workers = 4)
            @test nfailed(R_sv_mt) == 0
            @test ndistinct_certified(R_sv_mt.certification) == 6
            @test count(ct -> ct.certified && ct.real, R_sv_mt.certification.certificates) == 6
        end

        # 14.2 Zero-overhead unit-torus reduction on Cyclic-5 (has_cell_gauge == false)
        let
            c5 = _ss_make_cyclic(5)
            for seed in (7, 17)
                H_c5, st_c5 = polyhedral_start_system(c5; only_torus = true, seed)
                @test !H_c5.has_cell_gauge
                @test all(c -> all(==(1.0), c.r0), st_c5.cells)
            end
        end

        # 14.3 Non-expanding O(|DAG|) support-size pre-check avoids OOM on high-power dense sums
        let
            @var wv[1:10]
            s10 = sum(wv)
            eqs_w = Expression[s10^15 - 1]
            for j in 2:10
                push!(eqs_w, wv[j] - 1)
            end
            sys_w = System(eqs_w, collect(wv))
            t_est = @elapsed res_sup = HomotopyContinuation.StartSystems.extract_polynomial_support(sys_w; max_terms = 50_000)
            @test res_sup === nothing
            @test t_est < 0.2
            @test bezout_number(sys_w) == 15
        end

        # 14.4 MixedSubdivisions v2 liftings and exact cell exponents
        let
            c5 = _ss_make_cyclic(5)
            supp_raw, cfs_raw = HomotopyContinuation.StartSystems.extract_polynomial_support(c5)
            supp_t, _ = HomotopyContinuation.PolyhedralHomotopy._prepare_polyhedral_supports(supp_raw, cfs_raw; only_torus = true)
            rng_l = Random.Xoshiro(144)
            mc_res, st_mc = HomotopyContinuation.PolyhedralHomotopy._compute_fine_mixed_cells(supp_t, rng_l; workers = 1)
            @test st_mc === :ok
            cells_l, lift64 = mc_res
            @test lift64 isa Vector{Vector{Int64}}
            lift32 = [Int32.(w) for w in lift64]
            c1 = cells_l[1]
            V1 = Matrix{Int32}(undef, 5, 5)
            for i in 1:5
                ai, bi = c1.indices[i]
                for j in 1:5
                    V1[i, j] = supp_t[i][j, ai] - supp_t[i][j, bi]
                end
            end
            L1, U1 = HomotopyContinuation.PolyhedralHomotopy.column_hnf(V1)
            eq_ptr = Int32[1]
            for i in 1:5
                push!(eq_ptr, eq_ptr[end] + Int32(size(supp_t[i], 2)))
            end
            mh32, mm32 = HomotopyContinuation.PolyhedralHomotopy.exact_cell_exponents(supp_t, lift32, c1, L1, U1, eq_ptr)
            mh64, mm64 = HomotopyContinuation.PolyhedralHomotopy.exact_cell_exponents(supp_t, lift64, c1, L1, U1, eq_ptr)
            @test mh32 == mh64
            @test mm32 == mm64
        end

        # 14.5 Post-sweep regressions: pole_distance roundoff guard, subnormal chart equilibration,
        #      and zero-overhead w_arch guard on moderate-spread non-torus systems
        let
            # (a) pole_distance ignores pure Float64 LU roundoff when x1 ≈ x2 ≈ 0 (0 allocations)
            X_noise = ComplexF64[
                1.0 1.0;
                1.0e-16 0.0;
                1.0e-15 0.0;
                1.0e5 0.0;
            ]
            w_noise = Float64[1.0, 1.0]
            @test HomotopyContinuation.HCCore.pole_distance(X_noise, w_noise) == HomotopyContinuation.HCCore.NO_POLE
            @test (@allocated HomotopyContinuation.HCCore.pole_distance(X_noise, w_noise)) == 0
            # Genuinely exploding x2 (|x2| > |x1| and |x2| > 1e-8 * scale) is still caught
            X_pole = ComplexF64[
                1.0 1.0;
                1.0e-2 0.0;
                1.0 0.0;
                1.0e4 0.0;
            ]
            @test HomotopyContinuation.HCCore.pole_distance(X_pole, w_noise) ≈ 1.0e-4

            # The normal test rejects coordinate 1. The large third coefficient
            # still indicates a pole unless another coordinate dominates x₂.
            X_pole[4, 1] = 1.0e18
            @test HomotopyContinuation.HCCore.pole_distance(X_pole, w_noise) ≈ 1.0e-18
            X_pole[3, 2] = 1.0e11
            @test HomotopyContinuation.HCCore.pole_distance(X_pole, w_noise) == HomotopyContinuation.HCCore.NO_POLE
            @test (@allocated HomotopyContinuation.HCCore.pole_distance(X_pole, w_noise)) == 0

            # (b) _chart_boundary_is_singular handles subnormal Jacobian columns without LAPACK error
            @var cs1 cs2
            sys_sub = System([1.0e-320 * cs1 + cs2^2 - 1, cs2 - 1], [cs1, cs2])
            F_sub = InterpretedSystem(sys_sub)
            H_sub = ParameterHomotopy(F_sub, ComplexF64[], ComplexF64[])
            T_sub = Tracker(H_sub)
            spec_sub = HomotopyContinuation.HCCore.ChartSpec(Vector{Int}[[1, 2]], Int[1], Float64[1.0, 1.0])
            bundle_sub = HomotopyContinuation.HCCore.ChartBundle(
                spec_sub, sys_sub, F_sub, H_sub, T_sub,
                nothing, true, Dict{Vector{Int}, HomotopyContinuation.HCCore.BoundaryProofCache}(), nothing
            )
            @test HomotopyContinuation.HCCore._chart_boundary_is_singular(bundle_sub, ComplexF64[1.0, 1.0], Int[], nothing) === true

            # (c) Moderate-spread non-torus system with 0-augmented columns keeps zero_shift = 0 (w_arch ≡ 0)
            @var ks[1:4]
            sys_ks = System(
                [
                    ks[1] + 2 * ks[2] + 2 * ks[3] + 2 * ks[4] - 1,
                    ks[1]^2 + 2 * ks[2]^2 + 2 * ks[3]^2 + 2 * ks[4]^2 - ks[1],
                    2 * ks[1] * ks[2] + 2 * ks[2] * ks[3] + 2 * ks[3] * ks[4] - ks[2],
                    ks[2]^2 + 2 * ks[1] * ks[3] + 2 * ks[2] * ks[4] - ks[3],
                ], collect(ks)
            )
            supp_ks, cfs_ks = HomotopyContinuation.StartSystems.extract_polynomial_support(sys_ks)
            supp_p, t_cfs = HomotopyContinuation.PolyhedralHomotopy._prepare_polyhedral_supports(supp_ks, cfs_ks; only_torus = false)
            _, _, vlg_ks, st_ks = HomotopyContinuation.PolyhedralHomotopy._unified_archimedean_subdivision(
                supp_p, t_cfs, Random.Xoshiro(11)
            )
            @test st_ks === :ok
            @test all(v -> maximum(v) - minimum(v) <= 1.0, vlg_ks)
        end
    end
end
