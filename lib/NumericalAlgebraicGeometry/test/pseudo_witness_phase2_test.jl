module PseudoWitnessPhase2Tests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, LinearAlgebra, Random

@testset "PseudoWitnessSet Phase 2: Membership, Boundaries, Intersections & Multiprojective Trace" begin

    @testset "Closure vs. constructible membership (HS 2013 Lem. 1 & Rem. 2)" begin
        @var x y z t s u v

        # 1. Hyperbola xy - 1 = 0 -> x (dim 1, missing closure point x = 0)
        W_hyp = witness_set(System([x * y - 1], [x, y]); dim = 1, seed = 1)
        PW_hyp = pseudo_witness_set(W_hyp, [x]; seed = 2)

        r_in = pseudo_membership(PW_hyp, [2.0]; mode = :auto, seed = 3)
        @test r_in.status === :in_image
        @test r_in.in_closure === true && r_in.in_image === true
        @test !isempty(r_in.lifts) && abs(r_in.lifts[1][2] - 0.5) < 1.0e-10

        r_miss = pseudo_membership(PW_hyp, [0.0]; mode = :auto, seed = 4)
        @test r_miss.status === :in_closure_only
        @test r_miss.in_closure === true && r_miss.in_image === false
        @test membership(PW_hyp, [0.0]; mode = :closure, seed = 4) === :in_closure
        @test membership([0.0], PW_hyp; mode = :closure, seed = 4) === true
        @test membership([0.0], PW_hyp; mode = :image, seed = 4) === false

        # 2. Rational circle t -> ((1-t^2)/(1+t^2), 2t/(1+t^2)):
        #    missing closure point (-1, 0) at t = ∞!
        PW_rc = pseudo_witness_set(RationalMap([(1 - t^2) / (1 + t^2), 2t / (1 + t^2)], [t]); seed = 5)
        @test membership(PW_rc, [0.0, 1.0]; mode = :auto, seed = 6) === :in_image
        @test membership(PW_rc, [1.0, 0.0]; mode = :auto, seed = 7) === :in_image
        r_rc_miss = pseudo_membership(PW_rc, [-1.0, 0.0]; mode = :auto, seed = 8)
        @test r_rc_miss.status === :in_closure_only
        @test r_rc_miss.in_closure === true && r_rc_miss.in_image === false
        @test membership(PW_rc, [2.0, 2.0]; mode = :auto, seed = 9) === :nonmember
        @test membership([2.0, 2.0], PW_rc; mode = :closure, seed = 9) === false
        queries = [[-1.0, 0.0], [1.0, 0.0], [2.0, 2.0], [-1.0, 0.0]]
        for mode in (:closure, :image, :auto)
            expected = [membership(q, PW_rc; mode, seed = 8) for q in queries]
            @test isequal(membership(queries, PW_rc; mode, seed = 8), expected)
        end

        # Random row combinations must consume the same draws for each query.
        W_over = witness_set(System([y - x^2, z - y^2, z - x^4], [x, y, z]); dim = 1, seed = 25)
        PW_over = pseudo_witness_set(W_over, [x, y]; seed = 26)
        mixed = [[0.25, 0.0625], [0.5, 1.25], [-0.5, 0.25], [0.25, 0.0625]]
        @test membership(mixed, PW_over; seed = 31) == [true, false, true, true]
        before = HomotopyContinuationCore.LA._BLAS_GUARD_COUNT[]
        @test_throws DimensionMismatch membership([mixed[1], [1.0]], PW_over)
        @test HomotopyContinuationCore.LA._BLAS_GUARD_COUNT[] == before
        @test all(membership(repeat(image_points(PW_over), 2), PW_over))

        # 3. Singular & branch point membership (NO false negatives unlike M2 isOnImage!)
        # (a) Cuspidal cubic t -> (t^2, t^3): smooth, cusp (0,0), off-curve
        PW_cusp = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 10)
        @test membership(PW_cusp, [4.0, 8.0]; mode = :auto, seed = 11) === :in_image
        @test membership(PW_cusp, [0.0, 0.0]; mode = :auto, seed = 12) === :in_image
        @test membership(PW_cusp, [1.0, 2.0]; mode = :auto, seed = 13) === :nonmember

        # (b) Branch point of parabola y^2 - x = 0 -> x at x = 0
        W_par = witness_set(System([y^2 - x], [x, y]); dim = 1, seed = 14)
        PW_par = pseudo_witness_set(W_par, [x]; seed = 15)
        @test membership(PW_par, [4.0]; mode = :auto, seed = 16) === :in_image
        @test membership(PW_par, [0.0]; mode = :auto, seed = 17) === :in_image

        # (c) Whitney umbrella (u, v) -> (u*v, u, v^2) (x^2 - y^2*z = 0):
        #     smooth, pinch point (0,0,0), double line (0,0,2), off-surface
        PW_whit = pseudo_witness_set(PolynomialMap([u * v, u, v^2], [u, v]); seed = 18)
        @test membership(PW_whit, [2.0, 1.0, 4.0]; mode = :auto, seed = 19) === :in_image
        @test membership(PW_whit, [0.0, 0.0, 0.0]; mode = :auto, seed = 20) === :in_image
        @test membership(PW_whit, [0.0, 0.0, 2.0]; mode = :auto, seed = 21) === :in_image
        @test membership(PW_whit, [1.0, 1.0, 2.0]; mode = :auto, seed = 22) === :nonmember
    end

    @testset "HS 2013 Lemma 4 Advanced Membership (Excess-Dimensional Special Fibers)" begin
        @var x y s u v

        # 1. V = {x - s*y^2 = 0} ⊂ C^3 projected to (x, y) ∈ C^2:
        #    - Generic (2, 1): finite lift s = 2 -> :in_image
        #    - Missing line (1, 0): y = 0, x != 0 has NO lift -> :in_closure_only
        #    - Excess fiber (0, 0): 1-dim line {x=0, y=0, s∈C} maps to (0,0), yet Basic Test
        #      has s(t) = x0/(t*y0^2) -> ∞, requiring HS Lemma 4 cascade!
        W_ex = witness_set(System([x - s * y^2], [x, y, s]); dim = 2, seed = 30)
        PW_ex = pseudo_witness_set(W_ex, [x, y]; seed = 31)
        @test image_dim(PW_ex) == 2 && degree(PW_ex) == 1

        @test membership(PW_ex, [2.0, 1.0]; mode = :auto, seed = 32) === :in_image

        r_miss = pseudo_membership(PW_ex, [1.0, 0.0]; mode = :image, seed = 33, source_witness = W_ex)
        @test r_miss.status === :in_closure_only
        @test r_miss.in_closure === true && r_miss.in_image === false
        @test r_miss.used_advanced_cascade

        r_excess = pseudo_membership(PW_ex, [0.0, 0.0]; mode = :image, seed = 34, source_witness = W_ex)
        @test r_excess.status === :in_image
        @test r_excess.in_closure === true && r_excess.in_image === true
        @test r_excess.used_advanced_cascade
        @test !isempty(r_excess.lifts)

        # 2. Blow-up map (u, v) -> (u, u*v) (unconstrained X = C^2 -> C^2):
        #    Image is C^2 \ {x = 0, y != 0}.
        PW_blow = pseudo_witness_set(PolynomialMap([u, u * v], [u, v]); seed = 35)
        @test membership(PW_blow, [2.0, 6.0]; mode = :image, seed = 36) === :in_image
        @test membership(PW_blow, [0.0, 0.0]; mode = :image, seed = 37) === :in_image
        @test membership(PW_blow, [0.0, 3.0]; mode = :image, seed = 38) === :in_closure_only
    end

    @testset "Codimension-1 Boundary (HS 2013 §3.1)" begin
        @var x y s

        # 1. Hyperbola xy - 1 = 0 -> x: 0-dim boundary {x = 0}
        W_hyp = witness_set(System([x * y - 1], [x, y]); dim = 1, seed = 40)
        PW_hyp = pseudo_witness_set(W_hyp, [x]; seed = 41)
        B_hyp = projection_boundary(PW_hyp; seed = 42)
        @test length(B_hyp.boundary_components) == 1
        bc1 = only(B_hyp.boundary_components)
        @test image_dim(bc1) == 0 && degree(bc1) == 1
        @test abs(image_points(bc1)[1][1]) < 1.0e-8

        # 2. Blow-up {y - x*s = 0} -> (x, y): 1-dim boundary line {x = 0}
        W_bl = witness_set(System([y - x * s], [x, y, s]); dim = 2, seed = 43)
        PW_bl = pseudo_witness_set(W_bl, [x, y]; seed = 44)
        B_bl = projection_boundary(PW_bl; seed = 45)
        @test length(B_bl.boundary_components) == 1
        bc2 = only(B_bl.boundary_components)
        @test image_dim(bc2) == 1 && degree(bc2) == 1
        @test all(p -> abs(p[1]) < 1.0e-8, image_points(bc2))

        # 3. Punctured plane {s*(x^2 + y^2 - 1) - 1 = 0} -> (x, y): 1-dim boundary circle x^2 + y^2 = 1
        W_punc = witness_set(System([s * (x^2 + y^2 - 1) - 1], [x, y, s]); dim = 2, seed = 46)
        PW_punc = pseudo_witness_set(W_punc, [x, y]; seed = 47)
        B_punc = projection_boundary(PW_punc; seed = 48)
        @test length(B_punc.boundary_components) == 1
        bc3 = only(B_punc.boundary_components)
        @test image_dim(bc3) == 1 && degree(bc3) == 2
        @test all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-8, image_points(bc3))
    end

    @testset "Containment pruning in project_decomposition" begin
        @var x y z

        # 1. Surface z - x*y = 0 (projects to all of C^2) contains curve {z=0, x^2+y^2=1} and point (2,3)
        F_nest = System(
            [
                (z - x * y) * z,
                (z - x * y) * (x^2 + y^2 - 1),
            ], [x, y, z]
        )
        D_nest = nid(F_nest; seed = 50)
        PD_unpruned = project_decomposition(D_nest, [x, y]; seed = 51, prune = false)
        PD_pruned = project_decomposition(D_nest, [x, y]; seed = 51, prune = true)
        @test ncomponents(PD_unpruned) >= 2
        @test ncomponents(PD_pruned) == 1
        @test image_dim(only(components(PD_pruned))) == 2
        @test !isempty(PD_pruned.pruned)

        # 2. Two parallel circles z=0 and z=5 project to the SAME circle -> deduplicated to 1
        F_dup = System([z * (z - 5), x^2 + y^2 - 1], [x, y, z])
        D_dup = nid(F_dup; seed = 52)
        PD_dup = project_decomposition(D_dup, [x, y]; seed = 53, prune = true)
        @test ncomponents(PD_dup) == 1
        @test image_dim(only(components(PD_dup))) == 1 && degree(only(components(PD_dup))) == 2
        @test any(p -> p.reason === :duplicate_image, PD_dup.pruned)
    end

    @testset "Slicing and intersections without eliminating" begin
        @var t u v a b X Y Z

        # 1. slice_pseudo_witness: Whitney umbrella x^2 - y^2*z = 0 cut by z = 4 -> two lines x = ±2y
        PW_whit = pseudo_witness_set(PolynomialMap([u * v, u, v^2], [u, v]); seed = 60)
        sl_w = slice_pseudo_witness(PW_whit, Z - 4, [X, Y, Z]; seed = 61)
        @test sum(degree, sl_w.components) == 2
        @test all(c -> image_dim(c) == 1, sl_w.components)
        for c in sl_w.components, p in image_points(c)
            @test abs(p[3] - 4) < 1.0e-8
            @test abs(p[1]^2 - 4 * p[2]^2) < 1.0e-8
        end

        # 2. slice_pseudo_witness on RationalMap circle cut by X + Y - 1 = 0 -> (1,0) and (0,1)
        PW_rc = pseudo_witness_set(RationalMap([(1 - t^2) / (1 + t^2), 2t / (1 + t^2)], [t]); seed = 62)
        sl_rc = slice_pseudo_witness(PW_rc, X + Y - 1, [X, Y]; seed = 63)
        pts_rc = reduce(vcat, (image_points(c) for c in sl_rc.components); init = Vector{ComplexF64}[])
        @test length(pts_rc) == 2
        @test any(p -> norm(p - [1.0, 0.0]) < 1.0e-8, pts_rc)
        @test any(p -> norm(p - [0.0, 1.0]) < 1.0e-8, pts_rc)

        # 3. Diagonal intersection of two parametric plane curves (6 Bezout points!):
        #    Cuspidal cubic t -> (t^2, t^3) (deg 3) ∩ shifted rational circle (deg 2)
        PW_c1 = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 64)
        PW_c2 = pseudo_witness_set(
            RationalMap([1.3 + 1.5 * (1 - u^2) / (1 + u^2), 0.7 + 1.5 * (2u) / (1 + u^2)], [u]); seed = 65
        )
        I_curves = intersect_pseudo_witness_sets(PW_c1, PW_c2; method = :diagonal, seed = 66)
        @test length(I_curves.components) == 1
        pw_pts = only(I_curves.components)
        @test image_dim(pw_pts) == 0 && degree(pw_pts) == 6
        for p in image_points(pw_pts)
            @test abs(p[1]^3 - p[2]^2) < 1.0e-8
            @test abs((p[1] - 1.3)^2 + (p[2] - 0.7)^2 - 2.25) < 1.0e-8
        end

        # 4. Diagonal intersection of two parametric surfaces in C^3 -> 1-dim curve of deg 6!
        #    Whitney umbrella (deg 3) ∩ paraboloid (a,b) -> (a, b, a^2 + b^2 + 1) (deg 2)
        PW_parab = pseudo_witness_set(PolynomialMap([a, b, a^2 + b^2 + 1], [a, b]); seed = 67)
        I_surf = intersect_pseudo_witness_sets(PW_whit, PW_parab; method = :diagonal, seed = 68)
        @test length(I_surf.components) == 1
        pw_curve = only(I_surf.components)
        @test image_dim(pw_curve) == 1 && degree(pw_curve) == 6
        @test pw_curve.trace_status === :heuristic_complete
        for p in image_points(pw_curve)
            @test abs(p[1]^2 - p[2]^2 * p[3]) < 1.0e-8
            @test abs(p[3] - (p[1]^2 + p[2]^2 + 1)) < 1.0e-8
        end

        # 5. Excess-dim intersection via :product_nid (two circles with identical image!)
        @var x1 y1 z1
        W_circ_a = witness_set(System([z1, x1^2 + y1^2 - 1], [x1, y1, z1]); dim = 1, seed = 69)
        W_circ_b = witness_set(System([z1 - 3, x1^2 + y1^2 - 1], [x1, y1, z1]); dim = 1, seed = 70)
        PW_ca = pseudo_witness_set(W_circ_a, [x1, y1]; seed = 71)
        PW_cb = pseudo_witness_set(W_circ_b, [x1, y1]; seed = 72)
        I_exc = intersect_pseudo_witness_sets(PW_ca, PW_cb; method = :product_nid, seed = 73)
        @test length(I_exc.components) == 1
        @test image_dim(only(I_exc.components)) == 1 && degree(only(I_exc.components)) == 2
    end

    @testset "Multiprojective Witness Collections, LRS Alg. 18 & HR Alg. 3.2" begin
        @var x0 x1 x2 y0 y1 y2 a b c e s t

        # 1. LRS Example 11: Graph of identity/linear map in P^2 x P^2 (dim 2)
        #    Multidegrees: d_{2,0} = 1, d_{1,1} = 1, d_{0,2} = 1 (Segre degree = 4, LRS tracks 2/pair)
        F_lin = System([x0 * y1 - x1 * y0, x0 * y2 - x2 * y0, x1 * y2 - x2 * y1], [x0, x1, x2, y0, y1, y2])
        MC_lin = multiprojective_witness_collection(F_lin, 2; groups = [[x0, x1, x2], [y0, y1, y2]], seed = 80)
        @test degrees(MC_lin) == Dict((2, 0) => 1, (1, 1) => 1, (0, 2) => 1)
        tr_lin = multiprojective_trace_test(MC_lin; seed = 81)
        @test tr_lin.passed && tr_lin.log_concave && tr_lin.max_error < 1.0e-10

        # HR Algorithm 3.2 membership on graph of identity in P^2 x P^2
        @test multiprojective_membership(MC_lin, [1.0, 2.0, 3.0, 2.0, 4.0, 6.0]; seed = 82).status === :member
        @test multiprojective_membership(MC_lin, [1.0, 0.0, 0.0, 1.0, 0.0, 0.0]; seed = 83).status === :member
        @test multiprojective_membership(MC_lin, [1.0, 2.0, 3.0, 1.0, 3.0, 2.0]; seed = 84).status === :nonmember

        # 2. Twisted cubic graph in P^3 x P^1 (dim 1): multidegrees (1,0) => 3, (0,1) => 1
        F_tcg = System([t * a - s * b, t * b - s * c, t * c - s * e], [a, b, c, e, s, t])
        MC_tcg = multiprojective_witness_collection(F_tcg, 1; groups = [[a, b, c, e], [s, t]], seed = 85)
        @test degrees(MC_tcg) == Dict((1, 0) => 3, (0, 1) => 1)
        tr_tcg = multiprojective_trace_test(MC_tcg; seed = 86)
        @test tr_tcg.passed && tr_tcg.max_error < 1.0e-10

        # Fault injection on LRS Alg. 18: drop 1 witness point from (1, 0) slice -> MUST FAIL!
        bad_slices = deepcopy(MC_tcg.slices)
        bad_slices[(1, 0)] = bad_slices[(1, 0)][1:2]
        bad_degs = copy(MC_tcg.multidegrees)
        bad_degs[(1, 0)] = 2
        MC_bad = MultiprojectiveWitnessCollection(
            MC_tcg.system, MC_tcg.support, MC_tcg.groups,
            MC_tcg.dim, MC_tcg.patches, MC_tcg.hyperplanes, bad_slices, bad_degs, MC_tcg.reports, MC_tcg.seed
        )
        tr_bad = multiprojective_trace_test(MC_bad; seed = 87)
        @test !tr_bad.passed && tr_bad.status === :failed

        # 3. Single-factor boundary fix for LRS Alg. 18 Line 2: V = Conic × {p2} in P^2 × P^2
        F_bnd = System([x0^2 + x1^2 - x2^2, y0 - 2 * y2, y1 - 3 * y2], [x0, x1, x2, y0, y1, y2])
        MC_bnd = multiprojective_witness_collection(F_bnd, 1; groups = [[x0, x1, x2], [y0, y1, y2]], seed = 88)
        @test degrees(MC_bnd) == Dict((1, 0) => 2, (0, 1) => 0)
        tr_bnd = multiprojective_trace_test(MC_bnd; seed = 89)
        @test tr_bnd.passed && tr_bnd.max_error < 1.0e-10

        # 4. Product of two conics V = C1 × C2 in P^2 × P^2 (dim 2, single interior multidegree (1,1) => 4)
        F_p2 = System([x0^2 + x1^2 - x2^2, y0^2 + 2 * y1^2 - y2^2], [x0, x1, x2, y0, y1, y2])
        MC_p2 = multiprojective_witness_collection(F_p2, 2; groups = [[x0, x1, x2], [y0, y1, y2]], seed = 90)
        @test degrees(MC_p2) == Dict((2, 0) => 0, (1, 1) => 4, (0, 2) => 0)
        tr_p2 = multiprojective_trace_test(MC_p2; seed = 91)
        @test tr_p2.passed && tr_p2.max_error < 1.0e-10

        # 5. Bidegree (1,1) hypersurface in P^2 × P^2 cut by another (1,1) hypersurface (dim 2)
        #    Multidegrees of complete intersection of two (1,1) forms in P^2×P^2:
        #    (h1 + h2)^2 = h1^2 + 2 h1 h2 + h2^2 => d_{2,0} = 1, d_{1,1} = 2, d_{0,2} = 1!
        F_bi = System(
            [
                x0 * y0 + 2 * x1 * y1 - x2 * y2 + x0 * y2 - x1 * y0,
                2 * x0 * y1 - x1 * y2 + 3 * x2 * y0 + x0 * y0 + x2 * y2,
            ], [x0, x1, x2, y0, y1, y2]
        )
        MC_bi = multiprojective_witness_collection(F_bi, 2; groups = [[x0, x1, x2], [y0, y1, y2]], seed = 92)
        @test degrees(MC_bi) == Dict((2, 0) => 1, (1, 1) => 2, (0, 2) => 1)
        tr_bi = multiprojective_trace_test(MC_bi; seed = 93)
        @test tr_bi.passed && tr_bi.log_concave && tr_bi.max_error < 1.0e-10
    end

end

end
