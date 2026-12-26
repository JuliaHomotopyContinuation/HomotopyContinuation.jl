module PseudoWitnessPhase1Tests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, LinearAlgebra, Random

@testset "PseudoWitnessSet Phase 1: Maps, Constructors & Verification" begin

    @testset "Map abstractions and robust image_dimension" begin
        @var x y z u v w

        # LinearProjection constructors & coordinate detection
        P_mat = LinearProjection([1 0 0; 0 0 1]; variables = [x, y, z])
        @test source_dim(P_mat) == 3 && target_dim(P_mat) == 2
        @test P_mat.coordinate_indices == [1, 3]
        @test P_mat([2.0, 5.0, 7.0]) ≈ ComplexF64[2.0, 7.0]

        P_idx = LinearProjection([2, 3], 3; variables = [x, y, z])
        @test P_idx.coordinate_indices == [2, 3]
        @test P_idx([2.0, 5.0, 7.0]) ≈ ComplexF64[5.0, 7.0]

        P_var = LinearProjection([x, z], [x, y, z])
        @test P_var.coordinate_indices == [1, 3]

        P_gen = LinearProjection([1 2 3; 4 5 6]; variables = [x, y, z])
        @test isnothing(P_gen.coordinate_indices)

        # PolynomialMap & RationalMap
        Pm = PolynomialMap([x^2, x * y, y^2], [x, y])
        @test source_dim(Pm) == 2 && target_dim(Pm) == 3
        @test Pm([2.0, 3.0]) ≈ ComplexF64[4.0, 6.0, 9.0]

        Rm = RationalMap([(1 - x^2) / (1 + x^2), 2x / (1 + x^2)], [x])
        @test source_dim(Rm) == 1 && target_dim(Rm) == 2
        @test length(Rm.unique_denominators) == 1
        @test Rm([2.0]) ≈ ComplexF64[-3 / 5, 4 / 5]

        # Regression for M2 NumericalImplicitization.m2 line 157 unit-norm bug:
        # On inhomogeneous I = (y - x^2 - 1), F(x,y) = x*(y - x^2 - 1) vanishes identically on V(I),
        # so true image_dim == 0 even at p = (1, 2) where ||p|| != 1.
        F_inhom = System([y - x^2 - 1], [x, y])
        M_zero_on_V = PolynomialMap([x * (y - x^2 - 1)], [x, y])
        dim_info = image_dimension(F_inhom, M_zero_on_V, [[1.0, 2.0], [2.0, 5.0]])
        @test dim_info.source_dim == 1
        @test dim_info.image_dim == 0
        @test dim_info.fiber_dim == 1
        @test dim_info.consistent

        # Regression for M2 numericalNullity bugs (multi-scale full rank + near-zero matrix)
        r1, _, _ = NumericalAlgebraicGeometry._robust_numerical_rank(Diagonal(ComplexF64[100.0, 1.0e-4, 1.0e-4]))
        @test r1 == 3
        r2, _, _ = NumericalAlgebraicGeometry._robust_numerical_rank(1.0e-16 * ones(ComplexF64, 3, 3))
        @test r2 == 0
        r3, _, _ = NumericalAlgebraicGeometry._robust_numerical_rank(Diagonal(ComplexF64[100.0, 1.0e-4, 1.0e-15]))
        @test r3 == 2

        # Defective secant variety: symmetric 3x3 rank <= 2 matrices (sigma_2(nu_2(P^2)))
        # Map C^6 -> C^6 via u*u^T + v*v^T has naive dim 6, true dim 5 (det == 0 hypersurface).
        @var a1 a2 a3 b1 b2 b3
        sym_map = PolynomialMap(
            [
                a1^2 + b1^2, a1 * a2 + b1 * b2, a1 * a3 + b1 * b3,
                a2^2 + b2^2, a2 * a3 + b2 * b3, a3^2 + b3^2,
            ], [a1, a2, a3, b1, b2, b3]
        )
        rng = Random.Xoshiro(11)
        sec_info = image_dimension(
            System(Expression[], [a1, a2, a3, b1, b2, b3]),
            sym_map, [randn(rng, ComplexF64, 6)]
        )
        @test sec_info.source_dim == 6
        @test sec_info.image_dim == 5
        @test sec_info.fiber_dim == 1

        # Non-reduced detection
        F_nonred = System([(x^2 + y^2 - 1)^2], [x, y])
        nr_info = image_dimension(F_nonred, [1 0], [[1.0, 0.0]]; expected_source_dim = 1)
        @test nr_info.non_reduced
    end

    @testset "Specialization constructor (LinearProjection benchmarks)" begin
        @var x y z w

        # 1. Dominant 2-to-1 cover: parabola y^2 - x = 0 -> x
        W_par = witness_set(System([y^2 - x], [x, y]); dim = 1, seed = 1)
        io = IOBuffer()
        PW_par = pseudo_witness_set(W_par, [1 0]; seed = 2, progress = io)
        log = String(take!(io))
        @test occursin("Degree found: 1", log) && occursin("Certified lifts: 2 of 2", log)
        @test image_dim(PW_par) == 1 && fiber_dim(PW_par) == 0
        @test degree(PW_par) == 1 && fiber_degree(PW_par) == 2
        @test PW_par.lift_mode === :all_lifts
        @test !isnothing(PW_par.image_boxes) && length(PW_par.image_boxes) == 1
        @test audit(PW_par).status === :clean
        @test verify_pseudo_witness(PW_par; level = :thorough, seed = 3).status === :verified

        # 2. Dominant 2-to-1 surface cover: sphere x^2 + y^2 + z^2 - 1 = 0 -> (x, y)
        W_sph = witness_set(System([x^2 + y^2 + z^2 - 1], [x, y, z]); dim = 2, seed = 4)
        PW_sph = pseudo_witness_set(W_sph, [x, y]; seed = 5)
        @test image_dim(PW_sph) == 2 && fiber_dim(PW_sph) == 0
        @test degree(PW_sph) == 1 && fiber_degree(PW_sph) == 2
        @test audit(PW_sph).status === :clean

        # 3. Positive-dim fiber with d_fib = 1: cylinder x^2 + y^2 - 1 in C^3 -> (x, y)
        W_cyl = witness_set(System([x^2 + y^2 - 1], [x, y, z]); dim = 2, seed = 6)
        PW_cyl = pseudo_witness_set(W_cyl, [1, 2]; seed = 7)
        @test image_dim(PW_cyl) == 1 && fiber_dim(PW_cyl) == 1
        @test degree(PW_cyl) == 2 && fiber_degree(PW_cyl) == 1
        @test PW_cyl.trace_status === :heuristic_complete
        @test PW_cyl.trace_error < 1.0e-12
        ft_cyl = fiber_trace_test(PW_cyl; seed = 8)
        @test ft_cyl.status === :heuristic_complete && ft_cyl.error < 1.0e-12
        @test verify_pseudo_witness(PW_cyl; level = :paranoid, seed = 9).status === :verified

        # 4. Positive-dim fiber with d_fib = 2: product of two circles in C^4 -> (x, y)
        W_prod = witness_set(System([x^2 + y^2 - 1, z^2 + w^2 - 1], [x, y, z, w]); dim = 2, seed = 10)
        PW_prod = pseudo_witness_set(W_prod, [x, y]; seed = 11)
        @test image_dim(PW_prod) == 1 && fiber_dim(PW_prod) == 1
        @test degree(PW_prod) == 2 && fiber_degree(PW_prod) == 2
        @test PW_prod.trace_status === :heuristic_complete
        ft_prod = fiber_trace_test(PW_prod; seed = 12)
        @test ft_prod.status === :heuristic_complete && ft_prod.error < 1.0e-12
        @test verify_pseudo_witness(PW_prod; level = :paranoid, seed = 13).status === :verified

        # 5. Twisted cubic projections:
        #    (a) onto (x, y) -> parabola (deg 2, 1 path legitimately goes to infinity!)
        #    (b) onto (y, z) -> cuspidal cubic z^2 - y^3 = 0 (deg 3, 0 paths to infinity)
        #    (c) generic linear projection C^3 -> C^2 -> nodal cubic (deg 3)
        W_tc = witness_set(System([y - x^2, z - x^3], [x, y, z]); dim = 1, seed = 14)
        PW_tc_xy = pseudo_witness_set(W_tc, [x, y]; seed = 15)
        @test image_dim(PW_tc_xy) == 1 && degree(PW_tc_xy) == 2 && fiber_degree(PW_tc_xy) == 1
        @test PW_tc_xy.trace_status === :heuristic_complete
        @test PW_tc_xy.reports[1].accounting.confirmed_infinity == 1
        @test PW_tc_xy.reports[1].accounting.status === :clean
        @test audit(PW_tc_xy).status === :clean

        PW_tc_yz = pseudo_witness_set(W_tc, [y, z]; seed = 16)
        @test image_dim(PW_tc_yz) == 1 && degree(PW_tc_yz) == 3 && fiber_degree(PW_tc_yz) == 1
        @test PW_tc_yz.trace_status === :heuristic_complete
        @test all(p -> abs(p[2]^2 - p[1]^3) < 1.0e-10, image_points(PW_tc_yz))
        @test verify_pseudo_witness(PW_tc_yz; level = :paranoid, seed = 17).status === :verified

        A_gen = ComplexF64[1.0 0.7 -0.3; -0.4 1.1 0.8]
        PW_tc_gen = pseudo_witness_set(W_tc, A_gen; seed = 18)
        @test image_dim(PW_tc_gen) == 1 && degree(PW_tc_gen) == 3 && fiber_degree(PW_tc_gen) == 1
        @test PW_tc_gen.trace_status === :heuristic_complete

        # 6. Hyperbola xy - 1 = 0 -> x (1 path to infinity cleanly accounted!)
        W_hyp = witness_set(System([x * y - 1], [x, y]); dim = 1, seed = 19)
        PW_hyp = pseudo_witness_set(W_hyp, [x]; seed = 20)
        @test image_dim(PW_hyp) == 1 && degree(PW_hyp) == 1 && fiber_degree(PW_hyp) == 1
        @test PW_hyp.reports[1].accounting.confirmed_infinity == 1
        @test audit(PW_hyp).status === :clean

        # 7. Viviani curve: sphere ∩ cylinder in C^3 (deg 4) projected to (x, z) ->
        #    parabola 2x + z^2 = 4 (deg 2) with fiber_degree = 2 (y -> -y cover)
        W_viv = witness_set(System([x^2 + y^2 + z^2 - 4, (x - 1)^2 + y^2 - 1], [x, y, z]); dim = 1, seed = 21)
        PW_viv = pseudo_witness_set(W_viv, [x, z]; seed = 22)
        @test image_dim(PW_viv) == 1 && fiber_dim(PW_viv) == 0
        @test degree(PW_viv) == 2 && fiber_degree(PW_viv) == 2
        @test all(p -> abs(2 * p[1] + p[2]^2 - 4) < 1.0e-10, image_points(PW_viv))
        @test PW_viv.trace_status === :heuristic_complete
        @test verify_pseudo_witness(PW_viv; level = :paranoid, seed = 23).status === :verified

        # 8. 0-dim image (vertical line projected to its base point)
        W_vline = witness_set(System([x - 3, y - 5], [x, y, z]); dim = 1, seed = 24)
        PW_vline = pseudo_witness_set(W_vline, [x, y]; seed = 25, progress = io)
        @test occursin("Trace test: not applicable", String(take!(io)))
        @test image_dim(PW_vline) == 0 && fiber_dim(PW_vline) == 1
        @test degree(PW_vline) == 1 && fiber_degree(PW_vline) == 1
        @test image_points(PW_vline)[1] ≈ ComplexF64[3.0, 5.0]
        @test PW_vline.trace_status === :not_applicable
        @test audit(PW_vline).status === :clean

        # 9. Overdetermined source system projected to (y, z)
        F_od = System([y - x^2, z - x^3, y^2 - x * z, y * z - x^5], [x, y, z])
        W_od = only(components(nid(F_od; dimensions = (1,), seed = 26)))
        PW_od = pseudo_witness_set(W_od, [y, z]; seed = 27, progress = io)
        @test occursin("Certified lifts (square subsystem): 3 of 3", String(take!(io)))
        @test image_dim(PW_od) == 1 && degree(PW_od) == 3 && fiber_degree(PW_od) == 1
        @test PW_od.trace_status === :heuristic_complete
        @test verify_pseudo_witness(PW_od; level = :thorough, seed = 28).status === :verified
    end

    @testset "Single-seed monodromy constructor (PolynomialMap & RationalMap benchmarks)" begin
        @var t u v w x y z

        # 1. Cuspidal cubic t -> (t^2, t^3) (deg 3)
        PW_cusp = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 101)
        @test image_dim(PW_cusp) == 1 && degree(PW_cusp) == 3 && fiber_dim(PW_cusp) == 0
        @test PW_cusp.trace_status === :heuristic_complete && PW_cusp.trace_error < 1.0e-12
        @test all(p -> abs(p[1]^3 - p[2]^2) < 1.0e-10, image_points(PW_cusp))
        @test verify_pseudo_witness(PW_cusp; level = :thorough, seed = 102).status === :verified

        # 2. Twisted cubic t -> (t, t^2, t^3) (deg 3)
        PW_tc_m = pseudo_witness_set(PolynomialMap([t, t^2, t^3], [t]); seed = 103)
        @test image_dim(PW_tc_m) == 1 && degree(PW_tc_m) == 3
        @test PW_tc_m.trace_status === :heuristic_complete

        # 3. Rational circle t -> ((1 - t^2)/(1 + t^2), 2t/(1 + t^2)) (deg 2, RationalMap!)
        PW_rcirc = pseudo_witness_set(RationalMap([(1 - t^2) / (1 + t^2), 2t / (1 + t^2)], [t]); seed = 104)
        @test image_dim(PW_rcirc) == 1 && degree(PW_rcirc) == 2
        @test all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-10, image_points(PW_rcirc))
        @test PW_rcirc.trace_status === :heuristic_complete
        @test audit(PW_rcirc).status === :clean

        # 4. Folium of Descartes: t -> (3t/(1+t^3), 3t^2/(1+t^3)), x^3 + y^3 - 3xy = 0 (deg 3!)
        PW_fol = pseudo_witness_set(RationalMap([3t / (1 + t^3), 3t^2 / (1 + t^3)], [t]); seed = 105)
        @test image_dim(PW_fol) == 1 && degree(PW_fol) == 3
        @test all(p -> abs(p[1]^3 + p[2]^3 - 3 * p[1] * p[2]) < 1.0e-10, image_points(PW_fol))
        @test PW_fol.trace_status === :heuristic_complete
        @test verify_pseudo_witness(PW_fol; level = :thorough, seed = 106).status === :verified

        # 5. Distinct-denominator RationalMap: (u, v) -> (u/(v-1), v/(u+2), u*v/((v-1)*(u+2)))
        #    Image is quadric surface z - x*y = 0 (deg 2)
        PW_rquad = pseudo_witness_set(
            RationalMap([u / (v - 1), v / (u + 2), (u * v) / ((v - 1) * (u + 2))], [u, v]);
            seed = 107
        )
        @test image_dim(PW_rquad) == 2 && degree(PW_rquad) == 2
        @test all(p -> abs(p[3] - p[1] * p[2]) < 1.0e-10, image_points(PW_rquad))
        @test PW_rquad.trace_status === :heuristic_complete

        # 6. Whitney umbrella: (u, v) -> (u*v, u, v^2), x^2 - y^2*z = 0 (deg 3)
        PW_whit = pseudo_witness_set(PolynomialMap([u * v, u, v^2], [u, v]); seed = 108)
        @test image_dim(PW_whit) == 2 && degree(PW_whit) == 3 && fiber_dim(PW_whit) == 0
        @test all(p -> abs(p[1]^2 - p[2]^2 * p[3]) < 1.0e-10, image_points(PW_whit))
        @test PW_whit.trace_status === :heuristic_complete

        # 7. Steiner Roman surface (RationalMap, degree 4):
        #    (u, v) -> (2u*v/(1+u^2+v^2), 2u/(1+u^2+v^2), 2v/(1+u^2+v^2))
        #    Implicit equation: x^2*y^2 + y^2*z^2 + z^2*x^2 - 2*x*y*z = 0 (up to scaling x->x/2 etc.)
        denom_st = 1 + u^2 + v^2
        PW_roman = pseudo_witness_set(
            RationalMap([2 * u * v / denom_st, 2 * u / denom_st, 2 * v / denom_st], [u, v]);
            seed = 109
        )
        @test image_dim(PW_roman) == 2 && degree(PW_roman) == 4
        @test PW_roman.trace_status === :heuristic_complete
        @test verify_pseudo_witness(PW_roman; level = :thorough, seed = 110).status === :verified

        # 8. Enneper surface: (u, v) -> (u - u^3/3 + u*v^2, v - v^3/3 + v*u^2, u^2 - v^2) (degree 9!)
        PW_enn = pseudo_witness_set(
            PolynomialMap([u - u^3 / 3 + u * v^2, v - v^3 / 3 + v * u^2, u^2 - v^2], [u, v]);
            seed = 111
        )
        @test image_dim(PW_enn) == 2 && degree(PW_enn) == 9
        @test PW_enn.trace_status === :heuristic_complete && PW_enn.trace_error < 1.0e-10

        # 9. Positive-dim fiber + high fiber degree (d_fib = 4, 1-lift-per-image dedup):
        #    (u, v, w) -> (u^2 + v^2, u^2 - v^2, u*v), cone 4z^2 = x^2 - y^2 (deg 2, fiber_dim = 1)
        PW_cone = pseudo_witness_set(PolynomialMap([u^2 + v^2, u^2 - v^2, u * v], [u, v, w]); seed = 112)
        @test image_dim(PW_cone) == 2 && fiber_dim(PW_cone) == 1 && degree(PW_cone) == 2
        @test all(p -> abs(4 * p[3]^2 - (p[1]^2 - p[2]^2)) < 1.0e-10, image_points(PW_cone))
        @test PW_cone.trace_status === :heuristic_complete

        # 10. Affine Veronese surface nu_2(P^2) in C^5: (u, v) -> (u, v, u^2, u*v, v^2) (deg 4)
        PW_ver = pseudo_witness_set(PolynomialMap([u, v, u^2, u * v, v^2], [u, v]); seed = 113)
        @test image_dim(PW_ver) == 2 && degree(PW_ver) == 4
        @test PW_ver.trace_status === :heuristic_complete

        # 11. Segre variety P^1 x P^1 x P^1 affine cone in C^8 (6 vars -> 8 coords, fiber_dim=2, deg=6)
        @var s0 s1 t0 t1 r0 r1
        segre_exprs = [s * tt * rr for s in (s0, s1) for tt in (t0, t1) for rr in (r0, r1)]
        PW_seg = pseudo_witness_set(PolynomialMap(segre_exprs, [s0, s1, t0, t1, r0, r1]); seed = 114)
        @test image_dim(PW_seg) == 4 && fiber_dim(PW_seg) == 2 && degree(PW_seg) == 6
        @test PW_seg.trace_status === :heuristic_complete

        # 12. Defective secant variety: symmetric 3x3 rank <= 2 matrices (deg 3 hypersurface det=0, fiber_dim=1)
        @var a1 a2 a3 b1 b2 b3
        sym_map = PolynomialMap(
            [
                a1^2 + b1^2, a1 * a2 + b1 * b2, a1 * a3 + b1 * b3,
                a2^2 + b2^2, a2 * a3 + b2 * b3, a3^2 + b3^2,
            ], [a1, a2, a3, b1, b2, b3]
        )
        PW_sec = pseudo_witness_set(sym_map; seed = 115)
        @test image_dim(PW_sec) == 5 && fiber_dim(PW_sec) == 1 && degree(PW_sec) == 3
        @test all(p -> abs(det([p[1] p[2] p[3]; p[2] p[4] p[5]; p[3] p[5] p[6]])) < 1.0e-9, image_points(PW_sec))
        @test PW_sec.trace_status === :heuristic_complete

        # 13. Constrained source variety with nonlinear 2-to-1 map:
        #     Circle x^2 + y^2 - 1 = 0 mapped via (x, y) -> (x^2, x*y, y^2) (deg 2 conic)
        F_circ = System([x^2 + y^2 - 1], [x, y])
        PW_circ_nl = pseudo_witness_set(F_circ, PolynomialMap([x^2, x * y, y^2], [x, y]); seed = 116)
        @test image_dim(PW_circ_nl) == 1 && degree(PW_circ_nl) == 2
        @test all(p -> abs(p[1] + p[3] - 1) < 1.0e-10 && abs(p[2]^2 - p[1] * p[3]) < 1.0e-10, image_points(PW_circ_nl))
        @test PW_circ_nl.trace_status === :heuristic_complete

        # 14. Overdetermined constrained source with nonlinear map (verifies full-F DD filtering!)
        F_od_nl = System([y - x^2, z - x^3, y^2 - x * z], [x, y, z])
        PW_od_nl = pseudo_witness_set(
            F_od_nl, PolynomialMap([y + z, y^2 + z], [x, y, z]);
            seed_point = ComplexF64[1.2 + 0.3im, (1.2 + 0.3im)^2, (1.2 + 0.3im)^3], seed = 117
        )
        @test image_dim(PW_od_nl) == 1 && degree(PW_od_nl) == 4
        @test PW_od_nl.trace_status === :heuristic_complete
        @test verify_pseudo_witness(PW_od_nl; level = :thorough, seed = 118).status === :verified

        # 15. Resultant of two quadratics (Chen-Kileel Ex. 6 cousin):
        #     a0*t^2 + a1*t + a2 = 0, b0*t^2 + b1*t + b2 = 0 projected to (a0..b2) in C^6 -> deg 4 hypersurface!
        @var a0 a1_r a2_r b0 b1_r b2_r
        F_res = System([a0 * t^2 + a1_r * t + a2_r, b0 * t^2 + b1_r * t + b2_r], [a0, a1_r, a2_r, b0, b1_r, b2_r, t])
        # Easy explicit seed point at t = 1: a0=1, a1=-2, a2=1? Avoid double root -> a0=1, a1=2, a2=-3; b0=2, b1=-1, b2=-1
        seed_res = ComplexF64[
            1.0 + 0.2im, 2.0 - 0.1im, -(1.0 + 0.2im) - (2.0 - 0.1im),
            2.0 + 0.3im, -1.0 + 0.4im, -(2.0 + 0.3im) - (-1.0 + 0.4im), 1.0,
        ]
        PW_res = pseudo_witness_set(
            F_res, LinearProjection(
                [a0, a1_r, a2_r, b0, b1_r, b2_r],
                [a0, a1_r, a2_r, b0, b1_r, b2_r, t]
            ); seed_point = seed_res, seed = 119
        )
        @test image_dim(PW_res) == 5 && fiber_dim(PW_res) == 0 && degree(PW_res) == 4
        @test PW_res.trace_status === :heuristic_complete
        # Check Sylvester determinant vanishes at every image point!
        for p in image_points(PW_res)
            S_mat = [p[1] p[2] p[3] 0; 0 p[1] p[2] p[3]; p[4] p[5] p[6] 0; 0 p[4] p[5] p[6]]
            @test abs(det(S_mat)) < 1.0e-8 * norm(S_mat)^4
        end
    end

    @testset "Reducible mixed-dimension project_decomposition" begin
        @var x y z
        # Union of:
        #   - vertical line {x = 2, y = 3} (dim 1 -> image_dim 0, deg 1)
        #   - circle in z=0 plane {z = 0, x^2 + y^2 - 1 = 0} (dim 1 -> image_dim 1, deg 2)
        #   - surface z - x*y = 0 (dim 2 -> image_dim 2, deg 1)
        F_mix = System(
            [
                (z - x * y) * (x - 2) * z,
                (z - x * y) * (y - 3) * (x^2 + y^2 - 1),
            ], [x, y, z]
        )
        D_mix = nid(F_mix; seed = 201)
        PD = project_decomposition(D_mix, [x, y]; seed = 202)
        @test ncomponents(PD, 0) >= 1
        @test ncomponents(PD, 1) >= 1
        @test ncomponents(PD, 2) >= 1
        @test audit(PD).status === :clean
    end

    @testset "Fault injection: incomplete PseudoWitnessSet caught by trace & paranoid audit" begin
        @var t
        PW_full = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 301)
        @test degree(PW_full) == 3

        # Deliberately drop one image point -> degree 2 of 3
        PW_broken = PseudoWitnessSet(
            PW_full.system, PW_full.support, PW_full.map,
            PW_full.source_dim, PW_full.image_dim, PW_full.fiber_dim,
            PW_full.image_slice, PW_full.fiber_slice,
            PW_full.images[1:2], PW_full.lifts[1:2],
            PW_full.lift_mode, PW_full.fiber_degree,
            nothing, isnothing(PW_full.image_boxes) ? nothing : PW_full.image_boxes[1:2],
            :partial, :untested, NaN, nothing, NamedTuple[]
        )
        tr = projected_trace_test(PW_broken; seed = 302)
        @test tr.status === :failed && tr.error > 1.0e-4

        ver = verify_pseudo_witness(PW_broken; level = :paranoid, seed = 303)
        @test ver.status === :contradiction
        cc_trace = only(filter(c -> c.kind === :projected_trace, ver.cross_checks))
        @test !cc_trace.passed && cc_trace.severity === :contradiction
        cc_mono = only(filter(c -> c.kind === :monodromy_vs_specialization, ver.cross_checks))
        @test !cc_mono.passed && cc_mono.severity === :contradiction
        @test cc_mono.details.monodromy_degree == 3
    end

    @testset "Native :pseudo_witness progress & parallel box projection (>64 pts)" begin
        @var p1 p2 p3 p4
        # Progress callback + TerminalProgress rendering
        events = Symbol[]
        io = IOBuffer()
        PW_prog = pseudo_witness_set(
            PolynomialMap([p1^2 + p2, p2^2 + p1, p1 * p2], [p1, p2]);
            seed = 401, progress = e -> push!(events, e.kind)
        )
        @test degree(PW_prog) == 4 && PW_prog.trace_status === :heuristic_complete
        @test :start in events && :pw_monodromy in events && :pw_stage in events && :finish in events

        π = PolynomialMap([p1^2 + p2, p2^2 + p1, p1 * p2], [p1, p2])
        PW_term = pseudo_witness_set(π; seed = 402, progress = TerminalProgress(io))
        rendered = String(take!(io))
        @test degree(PW_term) == 4
        @test occursin("pseudo witness set  /  preparing", rendered)
        @test occursin("Trace test: passed (numerical)", rendered)
        @test occursin("Certified lifts: 4 of 4", rendered)
        @test !occursin("COMPLETE", rendered)

        # Stop after one image point. Its lift can be certified even if the image is incomplete.
        for do_trace in (true, false)
            panel = TerminalProgress(io; live = true, color = false, interval = 0)
            partial = pseudo_witness_set(
                π; seed = 402, max_points = 1, max_attempts = 1,
                do_trace, progress = panel
            )
            frames = String(take!(io))
            @test occursin("Degree found: 1", frames) && occursin("Certified lifts: 1 of 1", frames)
            @test !occursin("COMPLETE", frames)
            if do_trace
                @test partial.trace_status === :failed && partial.coverage === :partial
                @test occursin("Trace test: failed", frames) && occursin("(partial)", frames)
            else
                @test partial.trace_status === :untested
                @test occursin("Trace test: not run", frames)
                @test !occursin("projected trace test", frames)
            end
        end

        # Degree-81 map in 4 vars (all cubics -> well-conditioned):
        # Exercises both parallel Arblib box projection (K >= 32, thread-safe InstructionSequence)
        # and the O(G log G) projection_interval sweep-line (G > 64) under multi-threading.
        π_81 = PolynomialMap(
            [p1^3 + p2, p2^3 + p3, p3^3 + p4, p4^3 + p1, p1 * p2 + p3 * p4],
            [p1, p2, p3, p4],
        )
        nw = min(4, Threads.nthreads())
        PW_81 = pseudo_witness_set(π_81; seed = 403, workers = nw)
        @test image_dim(PW_81) == 4 && fiber_dim(PW_81) == 0 && degree(PW_81) == 81
        @test PW_81.trace_status === :heuristic_complete && PW_81.trace_error < 1.0e-12
        @test !isnothing(PW_81.image_boxes) && length(PW_81.image_boxes) == 81
        @test audit(PW_81; workers = nw).status === :clean
    end

end

end
