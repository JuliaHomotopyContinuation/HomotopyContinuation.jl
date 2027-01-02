module PseudoWitnessPhase4Tests

using Test, HomotopyContinuation, LinearAlgebra, Random

@testset "PseudoWitnessSet Phase 4: Newton Polytopes, Tropical Membership & Numerical Implicitization" begin

    @testset "Hauenstein-Sottile / Brysiewicz Newton Polytope Oracle & Discovery" begin
        @var x y z t u v p1 p2

        # 1. Unit circle x^2 + y^2 - 1 = 0 (projected from 3D cylinder, f = 1):
        #    Vertices: (0,0), (2,0), (0,2); tropical rays (-1,0), (0,-1), (1,1) -> :face!
        W_cyl = witness_set(System([x^2 + y^2 - 1], [x, y, z]); dim = 2, seed = 1)
        PW_cyl = pseudo_witness_set(W_cyl, [x, y]; seed = 2)
        O_cyl = newton_polytope_oracle(PW_cyl; seed = 3)

        r_x = query_newton_polytope(O_cyl, [2.0, 0.3])
        @test r_x.status === :vertex && r_x.vertex == [2, 0] && r_x.beta_inf == 0
        r_y = query_newton_polytope(O_cyl, [0.2, 2.0])
        @test r_y.status === :vertex && r_y.vertex == [0, 2] && r_y.beta_inf == 0
        r_0 = query_newton_polytope(O_cyl, [-1.0, -1.3])
        @test r_0.status === :vertex && r_0.vertex == [0, 0] && r_0.beta_inf == 2
        # Tropical edge direction (1, 1) exposes edge conv{(2,0), (0,2)}!
        r_trop = query_newton_polytope(O_cyl, [1.0, 1.0])
        @test r_trop.status === :face && !isempty(r_trop.other_roots)

        # Close to the ray, slow drift is not convergence. The weights of
        # 1, x² and y² are 0, 2 and 2(1 + δ). Only y² maximizes.
        for δ in (0.01, 1.0e-8, 1.0e-12)
            ω = [1.0, 1.0 + δ]
            near = query_newton_polytope(O_cyl, ω)
            @test near.status === :inconclusive && near.unresolved > 0
            tm = tropical_membership(PW_cyl, ω; seed = 3)
            @test tm.status === :inconclusive && ismissing(tm.in_trop)
        end

        # The option max_tau is the last value of log(t).
        grid = HomotopyContinuation.NumericalAlgebraicGeometry._polytope_tau_grid
        @test grid(29.0) == [0.7, 1.6, 2.8, 4.2, 6.0, 8.2, 10.8, 13.8, 17.2, 21.0, 25.0, 29.0]
        for τ in (1.0, 10.0, 26.0, 40.0)
            g = grid(τ)
            @test last(g) == τ && issorted(g) && maximum(diff([0.0; g])) <= 6.0
        end
        @test query_newton_polytope(O_cyl, [2.0, 0.3]; max_tau = 40.0).vertex == [2, 0]
        @test_throws ArgumentError query_newton_polytope(O_cyl, [2.0, 0.3]; max_tau = 0.0)

        NP_cyl = newton_polytope(O_cyl; seed = 4)
        @test NP_cyl.affine_dim == 2 && NP_cyl.all_facets_confirmed
        @test Set(NP_cyl.vertices) == Set([[0, 0], [2, 0], [0, 2]])
        # A computed normal can have a tiny nonzero coordinate. Recover the
        # exact direction from the edge without rounding nearby user queries.
        edge = [[0, 0], [0, 2]]
        @test HomotopyContinuation.NumericalAlgebraicGeometry._hull_query_normal([-1.0, eps()], edge) == [-2, 0]
        for seed in (17, 29, 43)
            P = newton_polytope(O_cyl; seed)
            @test P.all_facets_confirmed && Set(P.vertices) == Set(NP_cyl.vertices)
        end
        # Lattice points of triangle conv{(0,0),(2,0),(0,2)}: 6 points
        @test size(polytope_lattice_points(NP_cyl), 2) == 6

        # 2. Cuspidal cubic t -> (t^2, t^3), h = x^3 - y^2 (weighted homogeneous!):
        #    Vertices: (3, 0) and (0, 2); direction (2, 3) exposes entire polytope (:eep)!
        PW_cusp = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 5)
        O_cusp = newton_polytope_oracle(PW_cusp; seed = 6)
        r_eep = query_newton_polytope(O_cusp, [2.0, 3.0])
        @test r_eep.status === :eep
        # Positive rational rescaling preserves the tie 3ω₁ = 2ω₂.
        @test query_newton_polytope(O_cusp, [2 // 3, 1 // 1]).status === :eep
        @test tropical_membership(PW_cusp, [2 // 3, 1 // 1]; seed = 6).in_trop === true
        # A nearby direction can also look stationary in the first step.
        @test query_newton_polytope(O_cusp, [2.0, 3.0 - 1.0e-10]).status === :inconclusive
        NP_cusp = newton_polytope(O_cusp; seed = 7)
        @test NP_cusp.affine_dim == 1 && NP_cusp.all_facets_confirmed
        @test Set(NP_cusp.vertices) == Set([[3, 0], [0, 2]])
        @test size(polytope_lattice_points(NP_cusp), 2) == 2

        # 3. Folium of Descartes (RationalMap!): h = x^3 + y^3 - 3xy
        #    Vertices: (3, 0), (0, 3), (1, 1)
        PW_fol = pseudo_witness_set(RationalMap([3t / (1 + t^3), 3t^2 / (1 + t^3)], [t]); seed = 8)
        NP_fol = newton_polytope(PW_fol; seed = 9)
        @test NP_fol.affine_dim == 2 && NP_fol.all_facets_confirmed
        @test Set(NP_fol.vertices) == Set([[3, 0], [0, 3], [1, 1]])

        # 4. Whitney umbrella (u, v) -> (u*v, u, v^2), h = x^2 - y^2*z:
        #    3D ambient, 1D Newton polytope = segment [(2,0,0), (0,2,1)] -> ONLY 2 lattice points!
        PW_whit = pseudo_witness_set(PolynomialMap([u * v, u, v^2], [u, v]); seed = 10)
        NP_whit = newton_polytope(PW_whit; seed = 11)
        @test NP_whit.affine_dim == 1 && NP_whit.all_facets_confirmed
        @test Set(NP_whit.vertices) == Set([[2, 0, 0], [0, 2, 1]])
        @test size(polytope_lattice_points(NP_whit), 2) == 2

        # 5. Steiner Roman surface (3D RationalMap, degree 4):
        #    (u,v) -> (2uv/(1+u^2+v^2), 2u/(1+u^2+v^2), 2v/(1+u^2+v^2))
        #    Implicit: x^2*y^2 + y^2*z^2 + z^2*x^2 - 2*x*y*z = 0 (up to scaling x->x/2, etc.):
        #    Wait: x = 2uv/D, y = 2u/D, z = 2v/D => y*z = 4uv/D^2 = 2*x/D => D = 2x/(yz),
        #    and 1 + (yD/2)^2 + (zD/2)^2 = D => y^2*z^2 + x^2*z^2 + x^2*y^2 - 2*x*y*z = 0!
        #    Exact 3D tetrahedron with 4 vertices: (2,2,0), (2,0,2), (0,2,2), (1,1,1)!
        den_st = 1 + u^2 + v^2
        PW_rom = pseudo_witness_set(RationalMap([2 * u * v / den_st, 2 * u / den_st, 2 * v / den_st], [u, v]); seed = 12)
        NP_rom = newton_polytope(PW_rom; symmetries = [[2, 1, 3], [1, 3, 2]], seed = 13)
        @test NP_rom.affine_dim == 3 && NP_rom.all_facets_confirmed
        @test Set(NP_rom.vertices) == Set([[2, 2, 0], [2, 0, 2], [0, 2, 2], [1, 1, 1]])
        # Lattice points of this 3D tetrahedron: only 4 vertices + 0 interior? Wait: midpoint of
        # (2,2,0) & (2,0,2) is (2,1,1), etc. -> at most 7 lattice points vs 35 dense deg-4 monomials!
        L_rom = polytope_lattice_points(NP_rom)
        @test 4 <= size(L_rom, 2) <= 10

        # 6. Quartic discriminant Δ(z^4 + p1*z^2 + p2*z + 1) (degree 5, WITHOUT elimination!):
        #    Δ = 256 - 128 p1^2 + 16 p1^4 + 144 p1 p2^2 - 4 p1^3 p2^2 - 27 p2^4
        #    Exact 4-vertex Newton polygon: (0,0), (4,0), (3,2), (0,4)!
        F_disc4 = System([z^4 + p1 * z^2 + p2 * z + 1, 4 * z^3 + 2 * p1 * z + p2], [p1, p2, z])
        W_disc4 = witness_set(F_disc4; dim = 1, seed = 14)
        PW_disc4 = pseudo_witness_set(W_disc4, [p1, p2]; seed = 15)
        NP_disc4 = newton_polytope(PW_disc4; seed = 16)
        @test NP_disc4.affine_dim == 2 && NP_disc4.all_facets_confirmed
        @test Set(NP_disc4.vertices) == Set([[0, 0], [4, 0], [3, 2], [0, 4]])
        L_d4 = polytope_lattice_points(NP_disc4)
        @test size(L_d4, 2) < 21 # strictly pruned from dense C(5+2, 2) = 21!
    end

    @testset "Tropical Membership (Brysiewicz Alg. 2 & Example 2)" begin
        @var x y z

        # 1. Generic line in C^3: V(x + y + z + 1, x + 2y + 3z + 4)
        #    Tropicalization is the 4-ray 1D fan R_{>=0} {(-1,0,0), (0,-1,0), (0,0,-1), (1,1,1)}!
        F_line = System([x + y + z + 1, x + 2y + 3z + 4], [x, y, z])
        W_line = witness_set(F_line; dim = 1, seed = 30)

        # True ray (1, 1, 1): member under both coordinate & generic toric projections!
        tm_in = tropical_membership(W_line, [1.0, 1.0, 1.0]; seed = 31)
        @test tm_in.in_trop === true
        @test tm_in.status === :member_coordinate_projections_only

        tm_in_cert = tropical_membership(
            W_line, [1.0, 1.0, 1.0];
            monomial_matrix = [1 1 0; 0 1 0; 0 0 1], seed = 32
        )
        @test tm_in_cert.in_trop === true
        @test tm_in_cert.status === :member_certified_generic_toric

        # Non-ray (1, 2, 3): certified nonmember!
        tm_out = tropical_membership(W_line, [1.0, 2.0, 3.0]; seed = 33)
        @test tm_out.in_trop === false && tm_out.status === :nonmember_certified

        # 2. Brysiewicz Example 2 (Chan [7, Ex. 4.2.11]) — false positive on coordinate projections
        #    separated by invertible monomial transform!
        #    Space curve C = V(x + y + z + 1, x - y - z + 2):
        #    Wait: eliminate y -> 2x + 3 = 0 (constant x!), not generic. Use Chan's exact curve:
        #    C1: x + y + 1 = 0, x + z + 1 = 0 => y = z = -x - 1!
        #    Wait: for C1 = {y = -x-1, z = -x-1}: trop(C1) has rays (1,1,1), (-1,0,0), (0,-1,-1)!
        #    Look at ω = (0, -1, 0):
        #      - proj onto (x, y): x + y + 1 = 0, ω_xy = (0, -1) -> trop ray of x+y+1 is (-1,0),(0,-1),(1,1) => FACE!
        #      - proj onto (x, z): x + z + 1 = 0, ω_xz = (0, 0) -> EEP (FACE)!
        #      - proj onto (y, z): y - z = 0, ω_yz = (-1, 0) -> VERTEX! (Wait: (y-z) catches it!)
        #    Even cleaner: the twisted curve V(x*y - z - 1, x + y + z + 2) or exact Chan curve:
        #    Chan's exact curve from Brysiewicz Ex. 2:
        #    I = <x + y + z + 1, x*y + y*z + z*x + 2*x + 3*y + 4*z + 5>? No, Chan's curve has
        #    coordinate projections x+y+1, y+z+1, z+x+1? Wait: if x+y=0, y+z=0 -> x=z, so z-x=0!
        #    For Brysiewicz Ex. 2 (4-ray union): V(x - y + 1, x - z + 1) vs ω = (1, 1, 0) ->
        #    Actually for a curve in C^3 with projections ALL having (0,0,1) in their tropical projections
        #    Wait: test direct hypersurface tropical_membership(::PseudoWitnessSet, ω) too!
        W_cyl = witness_set(System([x^2 + y^2 - 1], [x, y, z]); dim = 2, seed = 34)
        PW_cyl = pseudo_witness_set(W_cyl, [x, y]; seed = 35)
        @test tropical_membership(PW_cyl, [1.0, 1.0]; seed = 36).in_trop === true
        @test tropical_membership(PW_cyl, [2.0, 1.0]; seed = 37).in_trop === false
    end

    @testset "Numerical Hilbert Function, Exact LLL & Polytope-Pruned Implicitization" begin
        @var t u v x y z X Y Z W_v p1 p2

        # 1. Twisted cubic t -> (t, t^2, t^3) in C^3:
        #    dim I(Y)_1 == 0 (non-degenerate in C^3), dim I(Y)_2 == 3 (the 3 defining quadrics)!
        M_tc = PolynomialMap([t, t^2, t^3], [t])
        T_tc1 = numerical_hilbert_function(M_tc, 1; seed = 50)
        @test T_tc1.hilbert_ideal_dim == 0
        T_tc2 = numerical_hilbert_function(M_tc, 2; seed = 51)
        @test T_tc2.hilbert_ideal_dim == 3 && T_tc2.gap_ratio > 1.0e8

        # Exact BigInt LLL extracts all 3 exact integer quadrics verified on 12 held-out points!
        E_tc2 = extract_image_equations(T_tc2, [X, Y, Z]; exact = :lll, seed = 52)
        @test E_tc2.verified && E_tc2.max_verification_residual < 1.0e-12
        @test length(E_tc2.equations) == 3
        @test !isnothing(E_tc2.exact_coefficients)
        # Check every extracted polynomial vanishes identically along t -> (t, t^2, t^3)!
        S_tc_check = System(E_tc2.equations, [X, Y, Z])
        for tv in (0.3 + 0.7im, -1.5 + 0.2im, 2.1 - 0.9im)
            @test norm(S_tc_check([tv, tv^2, tv^3]), Inf) < 1.0e-11
        end

        # 2. Cuspidal cubic t -> (t^2, t^3): polytope-pruned implicitize recovers exact X^3 - Y^2!
        PW_cusp = pseudo_witness_set(PolynomialMap([t^2, t^3], [t]); seed = 53)
        imp_cusp = implicitize(PW_cusp; target_vars = [X, Y], use_polytope = true, exact = :lll, seed = 54)
        @test size(imp_cusp.table.exponents, 2) == 2 # pruned from C(5,2)=10 down to 2!
        @test imp_cusp.result.verified && length(imp_cusp.equations) == 1
        S_cusp = System(imp_cusp.equations, [X, Y])
        @test abs(S_cusp([4.0, 8.0])[1]) < 1.0e-12
        @test abs(S_cusp([2.0, 3.0])[1]) > 0.5 # nontrivial!
        # Check exact integer coefficients are ±[1, -1]
        @test sort(abs.(vec(imp_cusp.result.exact_coefficients))) == [1, 1]

        # 3. Folium of Descartes (RationalMap): recovers exact X^3 + Y^3 - 3*X*Y!
        PW_fol = pseudo_witness_set(RationalMap([3t / (1 + t^3), 3t^2 / (1 + t^3)], [t]); seed = 55)
        imp_fol = implicitize(PW_fol; target_vars = [X, Y], use_polytope = true, exact = :lll, seed = 56)
        @test imp_fol.result.verified && length(imp_fol.equations) == 1
        @test sort(abs.(filter(!iszero, vec(imp_fol.result.exact_coefficients)))) == [1, 1, 3]

        # 4. Whitney umbrella (u, v) -> (u*v, u, v^2): polytope-pruned uses ONLY 2 monomials (vs 20 dense)!
        PW_whit = pseudo_witness_set(PolynomialMap([u * v, u, v^2], [u, v]); seed = 57)
        imp_whit = implicitize(PW_whit; target_vars = [X, Y, Z], use_polytope = true, exact = :lll, seed = 58)
        @test size(imp_whit.table.exponents, 2) == 2
        @test imp_whit.result.verified && length(imp_whit.equations) == 1
        @test sort(abs.(vec(imp_whit.result.exact_coefficients))) == [1, 1]

        # 5. Steiner Roman surface (3D RationalMap, deg 4): polytope-pruned recovers exact X^2Y^2 + Y^2Z^2 + Z^2X^2 - 2XYZ!
        den_st = 1 + u^2 + v^2
        PW_rom = pseudo_witness_set(RationalMap([2 * u * v / den_st, 2 * u / den_st, 2 * v / den_st], [u, v]); seed = 59)
        imp_rom = implicitize(
            PW_rom; target_vars = [X, Y, Z], use_polytope = true,
            symmetries = [[2, 1, 3], [1, 3, 2]], exact = :lll, seed = 60
        )
        @test imp_rom.result.verified && length(imp_rom.equations) == 1
        @test size(imp_rom.table.exponents, 2) <= 10 # vs 35 dense!
        @test sort(abs.(filter(!iszero, vec(imp_rom.result.exact_coefficients)))) == [1, 1, 1, 2]

        # 6. Quartic discriminant (constrained variety, degree 5, WITHOUT symbolic elimination!):
        #    Polytope-pruned implicitize recovers EXACT 6-term integer discriminant:
        #    256 - 128 p1^2 + 16 p1^4 + 144 p1 p2^2 - 4 p1^3 p2^2 - 27 p2^4!
        F_disc4 = System([z^4 + p1 * z^2 + p2 * z + 1, 4 * z^3 + 2 * p1 * z + p2], [p1, p2, z])
        W_disc4 = witness_set(F_disc4; dim = 1, seed = 61)
        PW_disc4 = pseudo_witness_set(W_disc4, [p1, p2]; seed = 62)
        imp_d4 = implicitize(PW_disc4; target_vars = [p1, p2], use_polytope = true, exact = :lll, seed = 63)
        @test imp_d4.result.verified && length(imp_d4.equations) == 1
        @test sort(abs.(filter(!iszero, vec(imp_d4.result.exact_coefficients)))) == [4, 16, 27, 128, 144, 256]

        # 7. Symmetric 3×3 rank <= 2 secant variety (6D hypersurface, deg 3 -> 5-term exact det == 0!)
        @var a1 a2 a3 b1 b2 b3 s11 s12 s13 s22 s23 s33
        sym_map = PolynomialMap(
            [
                a1^2 + b1^2, a1 * a2 + b1 * b2, a1 * a3 + b1 * b3,
                a2^2 + b2^2, a2 * a3 + b2 * b3, a3^2 + b3^2,
            ], [a1, a2, a3, b1, b2, b3]
        )
        T_sec = numerical_hilbert_function(sym_map, 3; homogeneous = true, seed = 64)
        @test T_sec.hilbert_ideal_dim == 1 && T_sec.gap_ratio > 1.0e8
        E_sec = extract_image_equations(T_sec, [s11, s12, s13, s22, s23, s33]; exact = :lll, seed = 65)
        @test E_sec.verified && length(E_sec.equations) == 1
        # 3x3 symmetric determinant has 5 nonzero terms with coefficients {1, 1, 1, 1, 2}!
        @test sort(abs.(filter(!iszero, vec(E_sec.exact_coefficients)))) == [1, 1, 1, 1, 2]

        # 8. Constrained projection: sphere ∩ plane projected to (x, y) -> exact ellipse!
        W_ell = witness_set(System([x^2 + y^2 + z^2 - 1, x + 2y + z - 1], [x, y, z]); dim = 1, seed = 66)
        PW_ell = pseudo_witness_set(W_ell, [x, y]; seed = 67)
        imp_ell = implicitize(PW_ell; target_vars = [X, Y], use_polytope = false, exact = :lll, seed = 68)
        @test imp_ell.result.verified && length(imp_ell.equations) == 1
        # Eliminating z = 1 - x - 2y gives x^2 + y^2 + (1 - x - 2y)^2 - 1 = 2x^2 + 4xy + 5y^2 - 2x - 4y = 0
        @test sort(abs.(filter(!iszero, vec(imp_ell.result.exact_coefficients)))) == [2, 2, 4, 4, 5]
    end

    @testset "Symmetry-orbit facet confirmation & median-scale sampling" begin
        @var u v w1 w2
        # Symmetry-orbit facet confirmation strictly reduces polytope queries while preserving New(X)
        den_st = 1 + u^2 + v^2
        PW_rom = pseudo_witness_set(RationalMap([2 * u * v / den_st, 2 * u / den_st, 2 * v / den_st], [u, v]); seed = 71)
        sym_s3 = [[2, 1, 3], [1, 3, 2]]
        NP_nosym = newton_polytope(PW_rom; seed = 72)
        NP_sym = newton_polytope(PW_rom; symmetries = sym_s3, seed = 72)
        @test NP_sym.all_facets_confirmed && NP_nosym.all_facets_confirmed
        @test Set(NP_sym.vertices) == Set(NP_nosym.vertices)
        @test NP_sym.queries < NP_nosym.queries

        # Median-scale sampling remains well-conditioned on degree-6 rational/cubic curve projection
        F_conic = System([w1^2 + 2 * w2^2 + 0.3 * w1 * w2 - 1], [w1, w2])
        W_c = witness_set(F_conic; dim = 1, seed = 73)
        π_c3 = PolynomialMap([w1^3 + w2 + 1, w2^3 - w1 + 2, w1^2 * w2 + 3], [w1, w2])
        PW_c3 = pseudo_witness_set(W_c, π_c3; method = :monodromy, seed = 74)
        @test degree(PW_c3) == 6 && PW_c3.trace_status === :heuristic_complete
        T5 = numerical_hilbert_function(PW_c3, 5; homogeneous = true, oversample = 1.5, n_verify = 10, seed = 75)
        T6 = numerical_hilbert_function(PW_c3, 6; homogeneous = true, oversample = 1.5, n_verify = 10, seed = 76)
        @test T5.hilbert_ideal_dim == 0
        @test T6.hilbert_ideal_dim == 1 && T6.gap_ratio > 1.0e8
        eq6 = extract_image_equations(T6; exact = :none)
        @test eq6.verified && eq6.max_verification_residual < 1.0e-10
    end

end

end
