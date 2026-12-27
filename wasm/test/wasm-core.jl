using Test, LinearAlgebra, Random, HomotopyContinuation, HomotopyContinuation.ModelKit

const HC = HomotopyContinuation

@testset "WASM profile core engine (non-Arb, non-LAPACK)" begin
    @test HC.WASM_BUILD
    @test !HC.USE_LAPACK
    @test HC.EXTENDED_TRACKING
    @test HC.Certification._CertArbMat === Nothing && HC.Certification._CertArbDict === Nothing

    @testset "Symbolic solve, certification (CDisk/DDDisk), and monodromy" begin
        @var x y p q
        # Regular system with CDisk Krawczyk certification
        F = System([x^2 + y^2 - 1, x - y], [x, y])
        res = solve(F; show_progress = false)
        @test nsolutions(res) == 2
        @test length(real_solutions(res)) == 2
        cert = certify(F, solutions(res))
        @test ncertified(cert) == 2
        @test ndistinct_certified(cert) == 2
        @test ndistinct_real_certified(cert) == 2
        @test all(c -> c.arb_enclosure === nothing && c.arb_uniqueness === nothing, certificates(cert))

        # Certification on raw InstructionSequence InterpretedSystem (jac === nothing path)
        F_seq = InterpretedSystem(InterpretedSystem(F).cache.f64.eval.sequence)
        cert_seq = certify(F_seq, solutions(res))
        @test ncertified(cert_seq) == 2
        @test ndistinct_certified(cert_seq) == 2

        # DDDisk Krawczyk fallback on cancelled cubic where Float64 CDisk fails
        F_cancel = System([x - 1.0e6, (y - x)^3 - 2], [x, y])
        r_cancel = solve(F_cancel; show_progress = false)
        @test nsolutions(r_cancel) == 3
        cert_dd = certify(F_cancel, solutions(r_cancel))
        @test ncertified(cert_dd) == 3
        @test ndistinct_certified(cert_dd) == 3
        @test ndistinct_real_certified(cert_dd) == 1

        # Singular root (power series / Cauchy endgame)
        F_sing = System([x^2 - y, y^2], [x, y])
        r_sing = solve(F_sing; show_progress = false)
        @test nsingular(r_sing; counting_multiplicities = false) == 1
        @test maximum(abs, first(solutions(r_sing; only_singular = true))) < 1.0e-8

        # Diverging paths (projective charts without Arb)
        F_inf = System([x * y - 1, x * y - 2], [x, y])
        r_inf = solve(F_inf; start_system = :total_degree, show_progress = false)
        @test nsolutions(r_inf) == 0
        @test nat_infinity(r_inf) == 4

        # Positive-dimensional component dropping (tangent probe without LAPACK/Arb)
        F_posdim = System([(x - 1) * (x - y), (x - 1) * (y - 2)], [x, y])
        r_iso = solve(
            F_posdim; show_progress = false,
            endgame = EndgameOptions(drop_positive_dim = true)
        )
        sols_iso = solutions(r_iso)
        @test length(sols_iso) == 1
        @test isapprox(sols_iso[1], [2.0, 2.0]; atol = 1.0e-8)

        # Parameter homotopy and monodromy
        F_param = System([x^2 + y^2 - p, x - q * y], [x, y], [p, q])
        H_param = ParameterHomotopy(F_param, ComplexF64[1, 1], ComplexF64[4, 2])
        starts = [ComplexF64[inv(sqrt(2)), inv(sqrt(2))], ComplexF64[-inv(sqrt(2)), -inv(sqrt(2))]]
        E = Endgame(H_param, starts; certify_level = :mild)
        @test E.certsys !== nothing
        @test E.cert_cache !== nothing
        @test HC.HCCore._has_charts(E)
        @test hasfield(typeof(E), :valuation)
        r_eg, eg = track_endgame(E, starts[1])
        @test is_success(r_eg) && eg.kind === :regular
        @test E.last_cert !== nothing && is_certified(E.last_cert)
        @test abs(eg.x[1]^2 + eg.x[2]^2 - 4) < 1.0e-12
        @test abs(eg.x[1] - 2 * eg.x[2]) < 1.0e-12

        r_mono = monodromy_solve(
            F_param, [ComplexF64[1, 1]], ComplexF64[2, 1];
            show_progress = false
        )
        @test nsolutions(r_mono) == 2
    end

    @testset "Structural LU factorizations without LAPACK" begin
        rng = Random.MersenneTwister(42)

        # SchurLU (3-block system)
        @var g[1:3] u[1:3] v[1:3]
        vars = vcat(g, u, v)
        eqs = Expression[]
        for i in 1:3
            append!(
                eqs, [
                    (g[1] + i * g[2]) * u[i] + g[3] * v[i] + 1,
                    u[i] * v[i] + u[i] + v[i],
                    g[i] * u[i] - g[mod1(i + 1, 3)] * v[i] + g[1] * g[2],
                ]
            )
        end
        F_schur = InterpretedSystem(System(eqs, vars))
        lu_s = HC.LA.make_lu(F_schur, 9)
        @test lu_s isa HC.LA.SchurLU
        J_s = zeros(ComplexF64, 9, 9)
        ModelKit.jacobian!(J_s, F_schur, randn(rng, ComplexF64, 9))
        HC.LA.factorize!(lu_s, J_s)
        @test issuccess(lu_s)
        b_s = randn(rng, ComplexF64, 9)
        x_s = similar(b_s)
        ldiv!(x_s, lu_s, b_s)
        @test norm(J_s * x_s - b_s) < 1.0e-11 * norm(b_s)

        # BandedLU (tridiagonal system, n = 24)
        n = 24
        @var z[1:n]
        eqs_tri = Expression[
            i == 1 ? (z[1]^2 + 2 * z[2] - 1) :
                i == n ? (2 * z[n - 1] + z[n]^2 - 1) :
                (z[i - 1] + z[i]^2 + z[i + 1] - 1)
                for i in 1:n
        ]
        F_band = InterpretedSystem(System(eqs_tri, z))
        lu_b = HC.LA.make_lu(F_band, n)
        @test lu_b isa HC.LA.BandedLU
        J_b = zeros(ComplexF64, n, n)
        ModelKit.jacobian!(J_b, F_band, randn(rng, ComplexF64, n))
        HC.LA.factorize!(lu_b, J_b)
        @test issuccess(lu_b)
        b_b = randn(rng, ComplexF64, n)
        x_b = similar(b_b)
        ldiv!(x_b, lu_b, b_b)
        @test norm(J_b * x_b - b_b) < 1.0e-11 * norm(b_b)
    end

    @testset "AnonymousHomotopy and extended-precision tracking" begin
        @var x p
        F = InterpretedSystem(System([x^3 - p], [x], [p]))
        H = ParameterHomotopy(F, ComplexF64[1], ComplexF64[8])
        T = Tracker(HC.AnonymousHomotopy(H))
        r = track(T, ComplexF64[1])
        @test is_success(r)
        @test abs(r.x[1] - 2.0) < 1.0e-12
    end
end
