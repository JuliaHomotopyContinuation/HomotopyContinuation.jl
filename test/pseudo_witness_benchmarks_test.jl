module PseudoWitnessLiteratureBenchmarksTests

using Test, HomotopyContinuation, LinearAlgebra, Random

@testset "PseudoWitnessSet Literature Stress Benchmarks (Phases 1-4 End-to-End)" begin

    @testset "Chen-Kileel (2019) Example 6: Resultant of 3 quadratics in P^2 (18 vars, deg 12)" begin
        # Exact benchmark from arXiv:1610.03034v2 Example 6:
        # Y ⊂ C^18 is the hypersurface of coefficient tuples (c1..c6, d1..d6, e1..e6)
        # for which three ternary quadrics share a common solution (x : y : 1) in P^2.
        # True degree = 12 (Macaulay resultant of three quadrics in 3 variables).
        @var c[1:6] d[1:6] e[1:6] x y
        all_vars = vcat(c, d, e, [x, y])
        mon = [x^2, x*y, x, y^2, y, one(Expression)]
        F_res3 = System([
            sum(c[i] * mon[i] for i in 1:6),
            sum(d[i] * mon[i] for i in 1:6),
            sum(e[i] * mon[i] for i in 1:6),
        ], all_vars)

        # Build an explicit generic smooth seed point at (x0, y0) = (0.7 + 0.3im, -0.5 + 0.4im)
        rng = Random.Xoshiro(701)
        x0 = ComplexF64(0.7 + 0.3im)
        y0 = ComplexF64(-0.5 + 0.4im)
        m0 = ComplexF64[x0^2, x0*y0, x0, y0^2, y0, 1.0]
        function rand_coeff_vanishing()
            v = randn(rng, ComplexF64, 6)
            v[6] = -sum(v[i] * m0[i] for i in 1:5)
            v
        end
        c0 = rand_coeff_vanishing()
        d0 = rand_coeff_vanishing()
        e0 = rand_coeff_vanishing()
        seed_pt = vcat(c0, d0, e0, [x0, y0])

        proj18 = LinearProjection(vcat(c, d, e), all_vars)
        PW_res3 = pseudo_witness_set(F_res3, proj18; seed_point = seed_pt, seed = 702)
        @test image_dim(PW_res3) == 17
        @test fiber_dim(PW_res3) == 0
        @test degree(PW_res3) == 12
        @test PW_res3.trace_status === :heuristic_complete
        @test PW_res3.trace_error < 1e-10
        @test audit(PW_res3).status === :clean

        # Membership test (Chen-Kileel Ex. 6): on-resultant point vs generic off-resultant point!
        x1 = ComplexF64(-0.4 + 0.8im)
        y1 = ComplexF64(1.1 - 0.2im)
        m1 = ComplexF64[x1^2, x1*y1, x1, y1^2, y1, 1.0]
        function rand_coeff_vanishing_1()
            v = randn(rng, ComplexF64, 6)
            v[6] = -sum(v[i] * m1[i] for i in 1:5)
            v
        end
        p_on = vcat(rand_coeff_vanishing_1(), rand_coeff_vanishing_1(), rand_coeff_vanishing_1())
        p_off = randn(rng, ComplexF64, 18)
        @test membership(PW_res3, p_on; mode = :closure, seed = 703) === :in_image
        @test membership(PW_res3, p_off; mode = :closure, seed = 704) === :nonmember
    end

    @testset "Breiding et al. (2026) §4.1: Kuramoto N=3 synchronization discriminant (deg 12)" begin
        # Algebraic Kuramoto N=3 model with θ_3 = 0 (c_i = cos θ_i, s_i = sin θ_i):
        #   g1 = c1^2 + s1^2 - 1 = 0
        #   g2 = c2^2 + s2^2 - 1 = 0
        #   g3 = s1 + (s1*c2 - c1*s2) - 3*w1 = 0
        #   g4 = s2 + (s2*c1 - c2*s1) - 3*w2 = 0
        # Discriminant variety Δ ⊂ C^2_w is projection of {G = 0, det(J_{(c1,s1,c2,s2)} G) = 0}.
        # Known exact degree: deg(Δ) = 12 (Breiding et al. §4.1 Table / p. 17).
        @var w1 w2 c1 s1 c2 s2
        g1 = c1^2 + s1^2 - 1
        g2 = c2^2 + s2^2 - 1
        g3 = s1 + (s1*c2 - c1*s2) - 3*w1
        g4 = s2 + (s2*c1 - c2*s1) - 3*w2
        G_sys = System([g1, g2, g3, g4], [c1, s1, c2, s2], [w1, w2])
        J_z = ModelKit.jacobian(G_sys)
        det_J = LinearAlgebra.det(J_z)
        F_kur = System([g1, g2, g3, g4, det_J], [w1, w2, c1, s1, c2, s2])

        # Compute pseudo-witness set directly via monodromy from a smooth critical point!
        # Find one smooth seed on {g1=0, g2=0, det_J=0} by slicing (c1, s1, c2, s2) and reading (w1, w2)
        S_seed = System([g1, g2, det_J, c1 - 0.6 - 0.1im], [c1, s1, c2, s2])
        R_seed = solve(S_seed; start_system = :total_degree, seed = 710, progress = nothing)
        z_seed = first(r.x for r in R_seed.records if is_success(r))
        w1_0 = (z_seed[2] + (z_seed[2]*z_seed[3] - z_seed[1]*z_seed[4])) / 3
        w2_0 = (z_seed[4] + (z_seed[4]*z_seed[1] - z_seed[3]*z_seed[2])) / 3
        kur_seed = vcat(ComplexF64[w1_0, w2_0], z_seed)

        PW_kur = pseudo_witness_set(F_kur, [w1, w2]; seed_point = kur_seed, seed = 711)
        @test image_dim(PW_kur) == 1 && fiber_dim(PW_kur) == 0
        @test degree(PW_kur) == 12
        @test PW_kur.trace_status === :heuristic_complete
        @test PW_kur.trace_error < 1e-10
        @test audit(PW_kur).status === :clean

        # Single-line exact oracle on deg-12 Kuramoto discriminant WITHOUT eliminating!
        O_kur = implicit_oracle(PW_kur; seed = 712)
        @test degree(O_kur) == 12
        pt_k = [0.12, -0.07]
        gh_k = log_grad_hess(O_kur, pt_k; b = O_kur.default_b)
        @test gh_k.ok
        # Cross-check exact single-line gradient & Hessian via central finite differences of log_abs_eval!
        ε = 1e-6
        ev_p1p = log_abs_eval(O_kur, pt_k .+ [ε, 0.0]; b = O_kur.default_b)
        ev_p1m = log_abs_eval(O_kur, pt_k .- [ε, 0.0]; b = O_kur.default_b)
        ev_p2p = log_abs_eval(O_kur, pt_k .+ [0.0, ε]; b = O_kur.default_b)
        ev_p2m = log_abs_eval(O_kur, pt_k .- [0.0, ε]; b = O_kur.default_b)
        fd_grad = [(ev_p1p.log_abs_h - ev_p1m.log_abs_h) / (2ε),
                   (ev_p2p.log_abs_h - ev_p2m.log_abs_h) / (2ε)]
        @test norm(real.(gh_k.grad) - fd_grad, Inf) < 1e-6 * max(1.0, norm(fd_grad, Inf))
        @test norm(gh_k.hess - transpose(gh_k.hess), Inf) < 1e-10

        # Verify Newton polytope of Kuramoto N=3 discriminant (symmetric 6-gon inside degree 12!)
        NP_kur = newton_polytope(PW_kur; symmetries = [[2, 1]], seed = 713)
        @test NP_kur.affine_dim == 2 && NP_kur.all_facets_confirmed
        # All vertices have total degree <= 12 and include pure degree-12 or symmetric extreme points
        @test all(v -> sum(v) <= 12, NP_kur.vertices)
        @test length(NP_kur.vertices) >= 4
    end

    @testset "Brysiewicz (2018) Example 2 (Chan): Coordinate-Projection False Positive Separated by GL_3(Z)" begin
        # Exact rational space curve C ⊂ (C^*)^3:
        #   x = (t^2 - 1)/t,  y = t*(t + 1)/(t - 1),  z = t*(t - 1)/(t + 1)
        # Its 4 tropical rays are the even-parity cube corners:
        #   {(+1,+1,+1), (+1,-1,-1), (-1,+1,-1), (-1,-1,+1)}
        # Every 2D coordinate projection has ALL 4 diagonal rays {(±1, ±1)}, so the odd-parity
        # direction ω_fp = (-1, -1, -1) ∉ trop(C) produces a FALSE POSITIVE on all coordinate
        # projections, whereas Brysiewicz's exact unimodular map φ(x,y,z) = (xyz, y, z)
        # (A = [1 1 1; 0 1 0; 0 0 1]) certifies ω_fp ∉ trop(C)!
        @var x y z t
        # Implicit equations in (x, y, z) via eliminating t cleanly:
        #   y*z = t^2, x*y = (t + 1)^2, x*z = (t - 1)^2  =>  (x*y - x*z) = 4t  =>
        #   (x*y - x*z)^2 = 16*y*z, and x*y + x*z = 2*(t^2 + 1) = 2*(y*z + 1)!
        # Check at t = 2: x = 3/2, y = 6, z = 2/3 => yz = 4, xy = 9, xz = 1:
        #   (9 - 1)^2 = 64 == 16*4, 9 + 1 = 10 == 2*(4 + 1)! EXACT!
        F_chan = System([
            x*y + x*z - 2*y*z - 2,
            (x*y - x*z)^2 - 16*y*z,
        ], [x, y, z])
        D_chan = nid(F_chan; dimensions = (1,), seed = 720)
        # Select the irreducible degree-4 component containing (3/2, 6, 2/3)
        W_chan = only(filter(W -> membership(W, [1.5, 6.0, 2.0/3.0]; seed = 721) === :member, components(D_chan, 1)))

        # True ray (+1, +1, +1) ∈ trop(C): passes BOTH coordinate and generic toric!
        tm_true_coord = tropical_membership(W_chan, [1.0, 1.0, 1.0]; seed = 722)
        @test tm_true_coord.in_trop === true
        @test tm_true_coord.status === :member_coordinate_projections_only

        A_brys = [1 1 1; 0 1 0; 0 0 1]
        tm_true_toric = tropical_membership(W_chan, [1.0, 1.0, 1.0];
            monomial_matrix = A_brys, seed = 723)
        @test tm_true_toric.in_trop === true
        @test tm_true_toric.status === :member_certified_generic_toric

        # False-positive direction ω_fp = (-1, -1, -1) ∉ trop(C):
        #   1. Coordinate projections ALL expose faces -> one-sided false positive!
        #   2. Unimodular map φ(x,y,z) = (xyz, y, z) immediately certifies NONMEMBER!
        tm_fp_coord = tropical_membership(W_chan, [-1.0, -1.0, -1.0]; seed = 724)
        @test tm_fp_coord.in_trop === true
        @test tm_fp_coord.status === :member_coordinate_projections_only

        tm_fp_sep = tropical_membership(W_chan, [-1.0, -1.0, -1.0];
            monomial_matrix = A_brys, seed = 725)
        @test tm_fp_sep.in_trop === false
        @test tm_fp_sep.status === :nonmember_certified
    end

    @testset "Leykin-Rodriguez-Sottile (2017) Example 14 cousin: Conormal variety of smooth plane cubic" begin
        # Smooth Fermat cubic f(x0, x1, x2) = x0^3 + x1^3 + x2^3 = 0 in P^2.
        # Conormal variety V ⊂ P^2_x × P^2_y: {(x, y) : f(x) = 0, y ∝ ∇f(x) = (3x0^2, 3x1^2, 3x2^2)}.
        # Dimension 1, multidegrees: d_{1,0} = deg(C) = 3, d_{0,1} = deg(C^*) = 3*(3 - 1) = 6!
        @var x0 x1 x2 y0 y1 y2
        F_con = System([
            x0^3 + x1^3 + x2^3,
            y0 * x1^2 - y1 * x0^2,
            y0 * x2^2 - y2 * x0^2,
            y1 * x2^2 - y2 * x1^2,
        ], [x0, x1, x2, y0, y1, y2])
        MC_con = multiprojective_witness_collection(F_con, 1;
            groups = [[x0, x1, x2], [y0, y1, y2]], seed = 730)
        @test degrees(MC_con) == Dict((1, 0) => 3, (0, 1) => 6)
        tr_con = multiprojective_trace_test(MC_con; seed = 731)
        @test tr_con.passed && tr_con.max_error < 1e-10
    end

    @testset "Breiding et al. (2026) §4.2: 3RPR parallel manipulator discriminants (2p deg 12, 3pc deg 12, 3pA deg 24)" begin
        @var p1 p2 phi1 phi2 c1 c2 c3 A2
        a2 = 1.4; a3 = 0.7; b3 = 1.0; A3 = 0.9; B3 = 0.6
        g1 = phi1^2 + phi2^2 - 1
        g2 = p1^2 + p2^2 - 2*(a3*p1 + b3*p2)*phi1 + 2*(b3*p1 - a3*p2)*phi2 + a3^2 + b3^2 - c1
        g3 = p1^2 + p2^2 - 2*A2*p1 +
             2*((a2 - a3)*p1 - b3*p2 + A2*a3 - A2*a2)*phi1 +
             2*(b3*p1 + (a2 - a3)*p2 - A2*b3)*phi2 +
             (a2 - a3)^2 + b3^2 + A2^2 - c2
        g4 = p1^2 + p2^2 - 2*(A3*p1 + B3*p2) + A3^2 + B3^2 - c3
        z_vars = [p1, p2, phi1, phi2]

        # Exact smooth critical seed shared across all 3 variants
        g_2p = [subs(e, [A2, c3] => [1.6, 1.0]) for e in (g1, g2, g3, g4)]
        G_2p = System(g_2p, z_vars, [c1, c2])
        detJ_2p = LinearAlgebra.det(ModelKit.jacobian(G_2p))
        S_seed = System([g_2p[1], g_2p[4], detJ_2p, phi1 - 0.6 - 0.1im], z_vars)
        R_seed = solve(S_seed; start_system = :total_degree, seed = 10, progress = false)
        z0 = first(r.x for r in R_seed.records if is_success(r))
        c1_0 = ComplexF64(subs(g_2p[2] + c1, z_vars => z0))
        c2_0 = ComplexF64(subs(g_2p[3] + c2, z_vars => z0))

        # 1. 2-parameter (c1, c2): deg(Δ) = 12, full real complement (8 regions, 15 index-0, {0,2,4,6} real roots)
        F_2p = System([g_2p; detJ_2p], [c1, c2, p1, p2, phi1, phi2])
        PW_2p = pseudo_witness_set(F_2p, [c1, c2];
            seed_point = vcat(ComplexF64[c1_0, c2_0], z0), seed = 740)
        @test image_dim(PW_2p) == 1 && fiber_dim(PW_2p) == 0
        @test degree(PW_2p) == 12
        @test PW_2p.trace_status === :heuristic_complete
        @test PW_2p.trace_error < 1e-10
        @test audit(PW_2p).status === :clean

        C_2p = hypersurface_complement(PW_2p; c = [4.72, 4.33], seed = 741, progress = false)
        @test nregions(C_2p) == 8
        @test count(rp -> rp.index == 0, C_2p.routing_points) == 15
        @test length(C_2p.routing_points) >= 24
        @test sort(euler_characteristic(C_2p)) == [-2, 1, 1, 1, 1, 1, 1, 1]
        rcounts_2p = Int[]
        for pt in region_samples(C_2p)
            S_pt = System(subs(expressions(G_2p), [c1, c2] => pt), z_vars)
            R_pt = solve(S_pt; start_system = :total_degree, seed = 1, progress = false)
            push!(rcounts_2p, count(r -> is_success(r) && maximum(abs ∘ imag, r.x) < 1e-6, R_pt.records))
        end
        @test sort(rcounts_2p) == [0, 2, 2, 2, 4, 4, 4, 6]

        # 2. 3-parameter (c1, c2, c3): deg(Δ) = 12 (455 terms)
        g_3pc = [subs(e, [A2] => [1.6]) for e in (g1, g2, g3, g4)]
        G_3pc = System(g_3pc, z_vars, [c1, c2, c3])
        F_3pc = System([g_3pc; LinearAlgebra.det(ModelKit.jacobian(G_3pc))],
            [c1, c2, c3, p1, p2, phi1, phi2])
        PW_3pc = pseudo_witness_set(F_3pc, [c1, c2, c3];
            seed_point = vcat(ComplexF64[c1_0, c2_0, 1.0], z0), seed = 742)
        @test image_dim(PW_3pc) == 2 && fiber_dim(PW_3pc) == 0
        @test degree(PW_3pc) == 12
        @test PW_3pc.trace_status === :heuristic_complete
        @test PW_3pc.trace_error < 1e-10
        @test audit(PW_3pc).status === :clean

        # 3. 3-parameter (c1, c2, A2): deg(Δ) = 24 (symbolic Δ unknown, Breiding et al. 14-day benchmark)
        g_3pA = [subs(e, [c3] => [1.0]) for e in (g1, g2, g3, g4)]
        G_3pA = System(g_3pA, z_vars, [c1, c2, A2])
        F_3pA = System([g_3pA; LinearAlgebra.det(ModelKit.jacobian(G_3pA))],
            [c1, c2, A2, p1, p2, phi1, phi2])
        PW_3pA = pseudo_witness_set(F_3pA, [c1, c2, A2];
            seed_point = vcat(ComplexF64[c1_0, c2_0, 1.6], z0), seed = 743)
        @test image_dim(PW_3pA) == 2 && fiber_dim(PW_3pA) == 0
        @test degree(PW_3pA) == 24
        @test PW_3pA.trace_status === :heuristic_complete
        @test PW_3pA.trace_error < 1e-10
        @test audit(PW_3pA).status === :clean

        # Verify coordinate-reduced single-line exact ∇log|Δ| & Hess(log|Δ|) on deg-24 3pA via FD!
        O_3pA = implicit_oracle(PW_3pA; seed = 744)
        @test degree(O_3pA) == 24
        @test O_3pA.components[1].coord_reduced === true
        pt_3pA = [4.72, 4.33, 1.70]
        gh_3pA = log_grad_hess(O_3pA, pt_3pA; b = O_3pA.default_b)
        @test gh_3pA.ok
        ε = 1e-6
        fd_grad = Float64[]
        for j in 1:3
            ej = zeros(3); ej[j] = ε
            evp = log_abs_eval(O_3pA, pt_3pA .+ ej; b = O_3pA.default_b)
            evm = log_abs_eval(O_3pA, pt_3pA .- ej; b = O_3pA.default_b)
            push!(fd_grad, (evp.log_abs_h - evm.log_abs_h) / (2ε))
        end
        @test norm(real.(gh_3pA.grad) - fd_grad, Inf) < 1e-6 * max(1.0, norm(fd_grad, Inf))
        @test norm(gh_3pA.hess - transpose(gh_3pA.hess), Inf) < 1e-10
    end

    @testset "Zero method ambiguities in HomotopyContinuation" begin
        ambs = Test.detect_ambiguities(HomotopyContinuation)
        # Filter to ambiguities involving our newly introduced types
        new_types = (AbstractProjectionMap, LinearProjection, PolynomialMap, RationalMap,
            PseudoWitnessSet, ProjectedDecomposition, PseudoVerificationReport,
            PseudoMembershipResult, MultiprojectiveWitnessCollection,
            ImplicitHypersurfaceOracle, OracleStepper, RoutingPoint, HypersurfaceComplement,
            NewtonPolytopeOracle, PolytopeOracleResult, NewtonPolytopeResult,
            TropicalMembershipResult, NumericalInterpolationTable, ImplicitEquationsResult)
        pw_ambs = filter(ambs) do (m1, m2)
            s = string(m1) * " " * string(m2)
            any(T -> occursin(string(nameof(T)), s), new_types)
        end
        @test isempty(pw_ambs)
    end

end

end
