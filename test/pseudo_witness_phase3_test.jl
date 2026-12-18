module PseudoWitnessPhase3Tests

using Test, HomotopyContinuation, LinearAlgebra, Random

@testset "PseudoWitnessSet Phase 3: Elimination Without Eliminating" begin

    @testset "Single-line exact log_abs_eval, grad, and Hessian (Breiding et al. Thm. 3.9)" begin
        @var x y z t u v p1 p2 p3

        # Helper to compare analytical h(p) -> (∇h/h, J_p(∇h/h)) with oracle
        function check_oracle_vs_exact(O, h_fn, grad_fn, hess_fn, test_pts; tol = 1e-9)
            b_fixed = O.default_b
            const_diffs = Float64[]
            for pt in test_pts
                ev = log_abs_eval(O, pt; b = b_fixed)
                @test ev.ok
                push!(const_diffs, ev.log_abs_h - log(abs(h_fn(pt))))

                gh = log_grad_hess(O, pt; b = b_fixed)
                @test gh.ok
                hv = h_fn(pt)
                gv = grad_fn(pt)
                Hv = hess_fn(pt)
                g_exact = gv ./ hv
                H_exact = Hv ./ hv .- (g_exact * transpose(g_exact))
                @test norm(gh.grad - g_exact, Inf) < tol * max(1.0, norm(g_exact, Inf))
                @test norm(gh.hess - H_exact, Inf) < tol * max(1.0, norm(H_exact, Inf))
            end
            # With fixed b, log_abs_h - log|h(p)| MUST be constant (= log|C(b)|) across all p!
            @test maximum(abs, const_diffs .- const_diffs[1]) < 1e-9
        end

        # 1. LinearProjection with positive-dim fiber (cylinder x^2 + y^2 - 1 in C^3 -> (x, y))
        W_cyl = witness_set(System([x^2 + y^2 - 1], [x, y, z]); dim = 2, seed = 1)
        PW_cyl = pseudo_witness_set(W_cyl, [x, y]; seed = 2)
        O_cyl = implicit_oracle(PW_cyl; seed = 3)
        @test degree(O_cyl) == 2 && ambient_dim(O_cyl) == 2
        check_oracle_vs_exact(O_cyl,
            p -> p[1]^2 + p[2]^2 - 1,
            p -> [2p[1], 2p[2]],
            p -> [2.0 0.0; 0.0 2.0],
            [[2.0, 0.5], [0.2, -0.3], [-1.5, 2.2], [0.7 + 0.4im, -0.5 + 0.9im]])

        # 2. PolynomialMap hypersurface: cuspidal cubic t -> (t^2, t^3), h = p1^3 - p2^2
        PW_cusp = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 4)
        O_cusp = implicit_oracle(PW_cusp; seed = 5)
        @test degree(O_cusp) == 3
        check_oracle_vs_exact(O_cusp,
            p -> p[1]^3 - p[2]^2,
            p -> [3p[1]^2, -2p[2]],
            p -> [6p[1] 0.0; 0.0 -2.0],
            [[2.0, 1.0], [-1.3, 0.7], [0.5 + 0.3im, 1.2 - 0.4im]])

        # 3. PolynomialMap 3D surface: Whitney umbrella (u, v) -> (u*v, u, v^2), h = p1^2 - p2^2 * p3
        PW_whit = pseudo_witness_set(PolynomialMap([u*v, u, v^2], [u, v]); seed = 6)
        O_whit = implicit_oracle(PW_whit; seed = 7)
        @test degree(O_whit) == 3 && ambient_dim(O_whit) == 3
        check_oracle_vs_exact(O_whit,
            p -> p[1]^2 - p[2]^2 * p[3],
            p -> [2p[1], -2p[2]*p[3], -p[2]^2],
            p -> [2.0 0.0 0.0; 0.0 -2p[3] -2p[2]; 0.0 -2p[2] 0.0],
            [[1.5, 0.8, 1.2], [-0.7, 1.4, -0.9], [0.6 + 0.2im, -1.1 + 0.3im, 0.8 - 0.5im]])

        # 4. RationalMap curve: Folium of Descartes t -> (3t/(1+t^3), 3t^2/(1+t^3)), h = p1^3 + p2^3 - 3*p1*p2
        PW_fol = pseudo_witness_set(RationalMap([3t/(1 + t^3), 3t^2/(1 + t^3)], [t]); seed = 8)
        O_fol = implicit_oracle(PW_fol; seed = 9)
        @test degree(O_fol) == 3
        check_oracle_vs_exact(O_fol,
            p -> p[1]^3 + p[2]^3 - 3*p[1]*p[2],
            p -> [3p[1]^2 - 3p[2], 3p[2]^2 - 3p[1]],
            p -> [6p[1] -3.0; -3.0 6p[2]],
            [[2.0, 0.5], [-1.1, 1.7], [0.4 + 0.6im, -0.8 + 0.2im]])

        # 5. Depressed cubic discriminant: G(p1,p2; z) = z^3 + p1*z + p2, ∂_z G = 3z^2 + p1
        #    Implicit discriminant (never computed symbolically!): h(p1, p2) = 4*p1^3 + 27*p2^2 (deg 3)
        F_disc3 = System([z^3 + p1*z + p2, 3*z^2 + p1], [p1, p2, z])
        W_disc3 = witness_set(F_disc3; dim = 1, seed = 10)
        PW_disc3 = pseudo_witness_set(W_disc3, [p1, p2]; seed = 11)
        O_disc3 = implicit_oracle(PW_disc3; seed = 12)
        @test degree(O_disc3) == 3
        check_oracle_vs_exact(O_disc3,
            p -> 4*p[1]^3 + 27*p[2]^2,
            p -> [12*p[1]^2, 54*p[2]],
            p -> [24*p[1] 0.0; 0.0 54.0],
            [[-2.0, 0.5], [1.5, -0.8], [-1.0, 1.2]])

        # 6. Reducible hypersurface + explicit polynomial barrier (Breiding et al. Rem. 3.1 & 3.2):
        #    H1 = {x^2 + y^2 - 1 = 0}, H2 = {(x - 1.5)^2 + y^2 - 1 = 0}, barrier g = x
        W_c1 = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1, seed = 13)
        W_c2 = witness_set(System([(x - 1.5)^2 + y^2 - 1], [x, y]); dim = 1, seed = 14)
        PW_c1 = pseudo_witness_set(W_c1, [x, y]; seed = 15)
        PW_c2 = pseudo_witness_set(W_c2, [x, y]; seed = 16)
        O_red = implicit_oracle([PW_c1, PW_c2]; barriers = [p1], barrier_vars = [p1, p2], seed = 17)
        @test degree(O_red) == 5 # 2 + 2 + 1
        check_oracle_vs_exact(O_red,
            p -> (p[1]^2 + p[2]^2 - 1) * ((p[1] - 1.5)^2 + p[2]^2 - 1) * p[1],
            p -> begin
                h1 = p[1]^2 + p[2]^2 - 1; h2 = (p[1] - 1.5)^2 + p[2]^2 - 1; g = p[1]
                [2p[1]*h2*g + h1*2*(p[1]-1.5)*g + h1*h2, 2p[2]*h2*g + h1*2p[2]*g]
            end,
            p -> begin
                # Exact Hess of h = h1*h2*g via product rule
                h1 = p[1]^2 + p[2]^2 - 1; g1 = [2p[1], 2p[2]]; H1 = [2.0 0.0; 0.0 2.0]
                h2 = (p[1] - 1.5)^2 + p[2]^2 - 1; g2 = [2(p[1]-1.5), 2p[2]]; H2 = [2.0 0.0; 0.0 2.0]
                g3 = [1.0, 0.0]; h3 = p[1]; H3 = zeros(2, 2)
                logH = H1/h1 - (g1*g1')/h1^2 + H2/h2 - (g2*g2')/h2^2 + H3/h3 - (g3*g3')/h3^2
                h = h1*h2*h3
                grad_log = g1/h1 + g2/h2 + g3/h3
                h .* (logH .+ grad_log * transpose(grad_log))
            end,
            [[0.5, 0.2], [2.8, -0.6], [-0.4, 1.3]])

        # 7. Non-reduced hypersurface guard (Breiding et al. Fig. 7):
        #    Non-reduced (x^2 + y^2 - 1)^2 must be rejected cleanly rather than silently dropping walls!
        W_nr = witness_set(System([(x^2 + y^2 - 1)^2], [x, y]); dim = 1, seed = 18)
        # Note: reduced_support strips explicit powers, so construct an expanded non-reduced polynomial!
        F_exp_nr = System([x^4 + 2*x^2*y^2 + y^4 - 2*x^2 - 2*y^2 + 1], [x, y])
        L_nr = rand_subspace(2; codim = 1, rng = Random.Xoshiro(19))
        # Build a synthetic PW holding a point on the non-reduced expanded circle
        PW_nr = PseudoWitnessSet(F_exp_nr, F_exp_nr, LinearProjection([1 0; 0 1]; variables = [x, y]),
            1, 1, 0, L_nr, LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[]),
            [ComplexF64[1.0, 0.0]], [[ComplexF64[1.0, 0.0]]], :single_per_image, nothing,
            nothing, nothing, :supplied, :untested, NaN, nothing, NamedTuple[])
        @test_throws ArgumentError implicit_oracle(PW_nr)

        # 8. Incremental OracleStepper verification: hits >> fallbacks and exact match!
        stepper = oracle_stepper(O_whit; seed = 20)
        for step_k in 0:15
            θ = 0.05 * step_k
            pt = [1.5 + 0.2*cos(θ), 0.9 + 0.15*sin(θ), 1.3 + 0.1*θ]
            gh_inc = log_grad_hess(O_whit, pt; stepper)
            gh_ref = log_grad_hess(O_whit, pt)
            @test gh_inc.ok && gh_ref.ok
            @test norm(gh_inc.grad - gh_ref.grad, Inf) < 1e-11
            @test norm(gh_inc.hess - gh_ref.hess, Inf) < 1e-10
        end
        @test stepper.newton_hits >= 12
        @test stepper.homotopy_fallbacks <= 2
    end

    @testset "Real Hypersurface Complements (Breiding et al. Algs. 1 & 4)" begin
        @var x y z p1 p2 p3

        # 1. Unit circle from 3D cylinder projection (f = 1): 2 regions (interior χ=1, exterior χ=0)
        W_cyl = witness_set(System([x^2 + y^2 - 1], [x, y, z]); dim = 2, seed = 101)
        PW_cyl = pseudo_witness_set(W_cyl, [x, y]; seed = 102)
        C_circ = hypersurface_complement(PW_cyl; seed = 103)
        @test nregions(C_circ) == 2
        @test sort(euler_characteristic(C_circ)) == [0, 1]
        r_in = region_membership(C_circ, [0.0, 0.0])
        r_out = region_membership(C_circ, [3.0, 1.0])
        @test r_in > 0 && r_out > 0 && r_in != r_out
        @test region_membership(C_circ, [0.2, -0.3]) == r_in
        @test region_membership(C_circ, [-2.5, -2.0]) == r_out
        @test C_circ.stats.newton_hits > C_circ.stats.homotopy_fallbacks

        # 2. Hyperbola p1*p2 - 1 = 0: 3 connected regions, all contractible (χ = 1, 1, 1)
        W_hyp = witness_set(System([x*y - 1], [x, y]); dim = 1, seed = 104)
        PW_hyp = pseudo_witness_set(W_hyp, [x, y]; seed = 105)
        C_hyp = hypersurface_complement(PW_hyp; seed = 106)
        @test nregions(C_hyp) == 3
        @test euler_characteristic(C_hyp) == [1, 1, 1]
        r_pp = region_membership(C_hyp, [2.0, 2.0])
        r_mm = region_membership(C_hyp, [-2.0, -2.0])
        r_mid = region_membership(C_hyp, [0.0, 0.0])
        @test length(unique([r_pp, r_mm, r_mid])) == 3

        # 3. Depressed cubic discriminant Δ = 4p1^3 + 27p2^2 (WITHOUT symbolic elimination!):
        #    2 regions: (1 real root) vs (3 real roots)!
        F_disc3 = System([z^3 + p1*z + p2, 3*z^2 + p1], [p1, p2, z])
        W_disc3 = witness_set(F_disc3; dim = 1, seed = 107)
        PW_disc3 = pseudo_witness_set(W_disc3, [p1, p2]; seed = 108)
        C_disc3 = hypersurface_complement(PW_disc3; seed = 109)
        @test nregions(C_disc3) == 2
        # Verify the 2 region samples indeed give 1 real root and 3 real roots of z^3 + p1*z + p2 = 0!
        real_counts = Int[]
        for s_pt in region_samples(C_disc3)
            # Δ = 4p1^3 + 27p2^2: < 0 => 3 real roots, > 0 => 1 real root
            Δv = 4 * s_pt[1]^3 + 27 * s_pt[2]^2
            push!(real_counts, Δv < 0 ? 3 : 1)
        end
        @test sort(real_counts) == [1, 3]
        @test region_membership(C_disc3, [-3.0, 0.0]) != region_membership(C_disc3, [2.0, 0.0])

        # 4. Unit circle + explicit linear barrier g = p1 (Breiding et al. Rem. 3.2): 4 regions!
        O_bar = implicit_oracle(PW_cyl; barriers = [p1], barrier_vars = [p1, p2], seed = 110)
        C_bar = hypersurface_complement(O_bar; seed = 111)
        @test nregions(C_bar) == 4
        ids_bar = [
            region_membership(C_bar, [0.3, 0.0]),
            region_membership(C_bar, [-0.3, 0.0]),
            region_membership(C_bar, [2.5, 0.0]),
            region_membership(C_bar, [-2.5, 0.0]),
        ]
        @test all(>(0), ids_bar) && length(unique(ids_bar)) == 4

        # 5. Reducible 2-circle arrangement: (x-0.8)^2 + y^2 = 1 and (x+0.8)^2 + y^2 = 1 -> 4 regions!
        W_l = witness_set(System([(x - 0.8)^2 + y^2 - 1], [x, y]); dim = 1, seed = 112)
        W_r = witness_set(System([(x + 0.8)^2 + y^2 - 1], [x, y]); dim = 1, seed = 113)
        O_2c = implicit_oracle([pseudo_witness_set(W_l, [x, y]; seed = 114),
                                pseudo_witness_set(W_r, [x, y]; seed = 115)]; seed = 116)
        C_2c = hypersurface_complement(O_2c; seed = 117)
        @test nregions(C_2c) == 4
        ids_2c = [
            region_membership(C_2c, [0.0, 0.0]),   # lens
            region_membership(C_2c, [1.2, 0.0]),   # right crescent
            region_membership(C_2c, [-1.2, 0.0]),  # left crescent
            region_membership(C_2c, [0.0, 3.0]),   # exterior
        ]
        @test all(>(0), ids_2c) && length(unique(ids_2c)) == 4

        # 6. 3D unit sphere x^2 + y^2 + z^2 - 1 = 0 (k = 3): 2 regions (ball χ=1, exterior χ=2? Wait:
        #    R^3 \ S^2 has interior B^3 (χ = 1) and exterior R^3 \ B^3 ~ S^2 (χ = 2) -> Wait:
        #    index Convention in Breiding et al. Def. 2.1 counts POSITIVE eigenvalues of Hess(log r),
        #    so χ = ∑ (-1)^j μ_j for a 3D sphere gives χ(B^3) = 1 and χ(S^2) = 2 (actually (-1)^k χ? Let's verify!).
        #    Note: for Morse function -log r (minimum at ∞, standard Morse index = k - index_Breiding):
        #    χ(M) = ∑ (-1)^{k - j} μ_j = (-1)^k ∑ (-1)^j μ_j, and for k=3:
        #    ball has 1 max (j=0) => ∑(-1)^j μ_j = +1 (for B^3, χ = 1; for exterior ~ S^2: 1 max (j=0) + 1 index-2 saddle (j=2) => 1 + 1 = 2!).
        #    Wait: for S^2 × R, max (j=0) + saddle (j=2) => χ = 1 + 1 = 2! Exact!
        W_sph = witness_set(System([x^2 + y^2 + z^2 - 1], [x, y, z]); dim = 2, seed = 118)
        PW_sph = pseudo_witness_set(W_sph, [x, y, z]; seed = 119)
        C_sph = hypersurface_complement(PW_sph; seed = 120)
        @test nregions(C_sph) == 2
        @test sort(euler_characteristic(C_sph)) == [1, 2]
        @test region_membership(C_sph, [0.0, 0.0, 0.0]) != region_membership(C_sph, [3.0, 0.0, 0.0])

        # 7. Quartic discriminant (swallowtail slice, degree 5 implicit discriminant — NO symbolic elimination!):
        #    G(p1, p2; z) = z^4 + p1*z^2 + p2*z + 1 = 0, ∂_z G = 4z^3 + 2*p1*z + p2 = 0.
        #    True discriminant: 256 - 128 p1^2 + 16 p1^4 + 144 p1 p2^2 - 4 p1^3 p2^2 - 27 p2^4 (deg 5!).
        F_disc4 = System([z^4 + p1*z^2 + p2*z + 1, 4*z^3 + 2*p1*z + p2], [p1, p2, z])
        W_disc4 = witness_set(F_disc4; dim = 1, seed = 121)
        PW_disc4 = pseudo_witness_set(W_disc4, [p1, p2]; seed = 122)
        @test degree(PW_disc4) == 5
        C_disc4 = hypersurface_complement(PW_disc4; seed = 123, max_loops_no_progress = 8)
        @test nregions(C_disc4) == 4 || nregions(C_disc4) == 3
        # Check that we sampled ALL distinct real-root counts {0, 2, 4} across the complement regions!
        # For z^4 + p1*z^2 + p2*z + 1 = 0:
        #   (2, 0) -> 0 real roots, (0, 5) -> 2 real roots, (0, -5) -> 2 real roots, (-3, 0) -> 4 real roots!
        # Wait: (0, 5) and (0, -5) are separated by the two cusps! So there are 4 regions (0, 2, 2, 4 real roots)
        # or 3 if the two 2-root wings connect — let's check exact real roots at each sample point!
        root_counts_4 = Int[]
        for s_pt in region_samples(C_disc4)
            S_test = System([z^4 + s_pt[1]*z^2 + s_pt[2]*z + 1], [z])
            R_test = solve(S_test; start_system = :total_degree, certify = :none, progress = nothing)
            n_real = count(r -> is_success(r) && abs(imag(r.x[1])) < 1e-6, R_test.records)
            push!(root_counts_4, n_real)
        end
        @test Set(root_counts_4) == Set([0, 2, 4])
    end

    @testset "Native :complement progress reporting and parallel workers determinism" begin
        @var p1 p2 z
        F_disc2 = System([z^2 + p1*z + p2, 2*z + p1], [p1, p2, z])
        W_disc2 = witness_set(F_disc2; dim = 1, seed = 140)
        PW_disc2 = pseudo_witness_set(W_disc2, [p1, p2]; seed = 141)
        O_disc2 = implicit_oracle(PW_disc2; seed = 142)

        # 1. Callback observer receives full :complement lifecycle events
        events = NamedTuple[]
        C_cb = hypersurface_complement(O_disc2; c = [13.0, 2.0], e = 2, seed = 143,
            workers = 2, progress = ev -> push!(events, ev))
        @test nregions(C_cb) == 2
        @test length(C_cb.routing_points) == 4
        kinds = [e.kind for e in events]
        @test first(kinds) === :start
        @test last(kinds) === :finish
        @test :complement_batch in kinds
        @test :complement_monodromy in kinds
        fin = last(events)
        @test fin.kind_res === :complement
        @test fin.regions == 2
        @test fin.routing_points == 4

        # 2. IO and TerminalProgress rendering (non-TTY log format)
        buf = IOBuffer()
        C_io = hypersurface_complement(O_disc2; c = [13.0, 2.0], e = 2, seed = 143,
            workers = 1, progress = TerminalProgress(buf; interval = 0.0))
        txt = String(take!(buf))
        @test occursin("hypersurface complement", txt)
        @test occursin("seed harvest", txt)
        @test occursin("Monodromy edge", txt)
        @test occursin("COMPLETE", txt)
        @test occursin("2 regions", txt)

        # 3. workers = 1 vs workers = 2 agreement (RNG independent of worker count)
        @test nregions(C_cb) == nregions(C_io)
        @test length(C_cb.routing_points) == length(C_io.routing_points)
        @test sort(euler_characteristic(C_cb)) == sort(euler_characteristic(C_io))

        # 4. routing_points standalone progress reporting
        buf_rp = IOBuffer()
        rp_io = routing_points(O_disc2; c = [13.0, 2.0], e = 2, seed = 143,
            workers = 2, progress = buf_rp)
        @test length(rp_io.routing_points) == 4
        txt_rp = String(take!(buf_rp))
        @test occursin("routing points", txt_rp)
        @test occursin("COMPLETE", txt_rp)
    end

end

end
