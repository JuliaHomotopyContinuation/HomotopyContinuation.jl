using HomotopyContinuation.ModelKit: CDisk

@testset "Certification" begin
    @testset "CDisk encloses exact results" begin
        # random midpoints and radii; compare against BigFloat at boundary/interior disk points
        rng = Random.MersenneTwister(7)
        inside(b::CDisk, z) = abs(z - big(b.m)) ≤ b.r
        for _ in 1:200
            a = CDisk(randn(rng, ComplexF64) * exp10(4rand(rng) - 2), rand(rng) * 1.0e-10)
            b = CDisk(randn(rng, ComplexF64) * exp10(4rand(rng) - 2), rand(rng) * 1.0e-10)
            for (ar, ai, br, bi) in ((1.0, 0.0, 0.0, 1.0), (-0.7, 0.7, 0.7, -0.7), (0.0, -1.0, -1.0, 0.0), (0.0, 0.0, 0.0, 0.0))
                x = big(a.m) + complex(big(ar), big(ai)) * a.r
                y = big(b.m) + complex(big(br), big(bi)) * b.r
                @test inside(a + b, x + y)
                @test inside(a - b, x - y)
                @test inside(a * b, x * y)
                @test inside(a / b, x / y)
                @test inside(a^3, x^3)
                for f in (exp, sin, cos)
                    @test inside(f(a), f(x))
                end
            end
        end
        @test !isfinite(inv(CDisk(1.0e-20 + 0im, 1.0)))
        # The former denominator |m| (|m| - √2 r) overflowed at this scale.
        b = CDisk(complex(2.0^600), 2.0^597)
        reciprocal = inv(b)
        @test isfinite(reciprocal)
        Q = Rational{BigInt}
        for (s, t) in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (3 // 5, 4 // 5), (-3 // 5, -4 // 5))
            z = Q(real(b.m)) + complex(Q(s), Q(t)) * Q(b.r)
            err = inv(z) - Complex{Q}(reciprocal.m)
            @test real(err)^2 + imag(err)^2 ≤ Q(reciprocal.r)^2
        end
    end

    @testset "DDDisk encloses exact results" begin
        DDDisk = HomotopyContinuation.ModelKit.DDDisk
        rng = Random.MersenneTwister(11)
        setprecision(BigFloat, 512) do
            mid(b) = complex(big(b.rh) + big(b.rl), big(b.ih) + big(b.il))
            inside(b, z) = abs(z - mid(b)) ≤ b.r
            function rdd(scale, rad)
                h = randn(rng, ComplexF64) * scale
                l = randn(rng, ComplexF64) * abs(h) * 1.0e-17
                DDDisk(real(h), real(l), imag(h), imag(l), rad)
            end
            for k in 1:300
                a = rdd(exp10(8rand(rng) - 4), iseven(k) ? 0.0 : 1.0e-25 * rand(rng))
                b = rdd(exp10(8rand(rng) - 4), 0.0)
                # every third pair cancels to ≈ 1e-20 relative
                k % 3 == 0 && (b = DDDisk(-a.rh, -a.rl + 1.0e-20 * a.rh, -a.ih, -a.il, 0.0))
                for (s, t) in ((1, 0), (-1, 0), (0, 1), (0.7, -0.7))
                    x = mid(a) + complex(big(s), big(t)) * a.r
                    y = mid(b)
                    @test inside(a + b, x + y)
                    @test inside(a - b, x - y)
                    @test inside(a * b, x * y)
                    @test inside(a / b, x / y)
                    @test inside(a^3, x^3)
                end
                # double-double accuracy: point products have radius ≈ u²
                a.r == 0 && @test (a * b).r ≤ 1.0e-30 * Float64(abs(mid(a)) * abs(mid(b)))
            end
            for c in (1 // 3, 2^60 + 1, -7 // 11 + 2im // 3, π)
                b = DDDisk(c)
                @test inside(b, big(c) + 0im) && b.r ≤ 1.0e-31 * abs(c)
            end
        end
        @test !isfinite(inv(HomotopyContinuation.ModelKit.DDDisk(1.0e-20, 0.0, 0.0, 0.0, 1.0)))
    end

    @testset "certify" begin
        @var x y
        F = System([x^2 + y^2 - 5, x * y - 2])
        sols = [[1.0, 2.0], [2.0, 1.0], [-1.0, -2.0], [-2.0, -1.0]]
        xs = [s .+ 1.0e-12 * randn(ComplexF64, 2) for s in sols]
        R = certify(F, [xs; [xs[1] .+ 1.0e-13]; [[1.5 + 0im, 1.5]]])
        @test ncertified(R) == 5
        @test !is_certified(certificates(R)[6])
        @test ndistinct_certified(R) == 4
        @test nreal_certified(R) == 5
        @test duplicate_groups(R) == [[1, 5]]
        @test distinctness_proven(R)
        c = certificates(R)[2]
        @test all(i -> abs(c.solution[i] - sols[2][i]) ≤ c.enclosure[i].r + 1.0e-15, 1:2)

        # complex parameters: not a real system, even at real zeros
        @var a
        G = System([x^2 - a^2, y - a]; parameters = [a])
        R = certify(G, [[0.5im, 0.5im], [-0.5im, 0.5im]], [0.5im]; level = :mild)
        @test ncertified(R) == 2 && nreal_certified(R) == 0 && ndistinct_certified(R) == 2

        # Real at the former probe point, but the unique root has a nonzero imaginary part.
        b = 0.3 + sin(7.1)
        R = certify(System([x - 1 + 1.0e-20im * (x - b)]), [[1.0]])
        @test ncertified(R) == 1 && nreal_certified(R) == 0

        # a real system with complex zeros: certified, not real
        R = certify(System([x^2 + 1, y - 2]), [[1im, 2.0], [-1im, 2.0]])
        @test ncertified(R) == 2 && nreal_certified(R) == 0 && ndistinct_certified(R) == 2

        # argument errors: unknown level, parameters missing
        @test_throws ArgumentError certify(F, xs; level = :strict)
        @test_throws ArgumentError certify(G, [[0.5im, 0.5im]])

        # near-collision: zeros ±1e-7 of x² - p², certified and distinct
        p = 1.0e-7
        H = System([x^2 - a^2, y - 1]; parameters = [a])
        R = certify(H, [[p, 1.0], [-p, 1.0]], [p])
        @test ncertified(R) == 2 && ndistinct_certified(R) == 2 && nreal_certified(R) == 2
    end

    @testset "Proof programs preserve binary coefficients" begin
        @var x y
        a = 3.3
        f = y - a * x^5
        g = x * y - a * x^6 # identically x*f, including for the represented binary a
        F = InterpretedSystem(System([f, g], [x, y]))
        pts = [[t, a * t^5] for t in (0.5, 1.0, 2.0, -1.0, 0.75, 1.25)]
        for level in (:mild, :full)
            @test ncertified(certify(F, pts; level)) == 0
            # On the same curve the extra equation now selects exactly x=1.
            @test ncertified(certify(System([f, g + x - 1], [x, y]), [pts[2]]; level)) == 1
        end

        # Independent exact derivative, not a comparison between two certifiers
        # using the same symbolic differentiation. 5*a is not a binary64 number.
        Q = Complex{Rational{BigInt}}
        P = HomotopyContinuation.ModelKit.certification_system(F)
        J = zeros(Q, 2, 2)
        ModelKit.execute!(nothing, J, ModelKit.interpreter(Q, P.jac_ComplexF64), Q[1, a], nothing)
        @test J == [-5Q(a) 1; -5Q(a) 1]
        @test J[1, 1] != Q(-5a)
        cache = HomotopyContinuation.Certification.CertifyCache(F)
        Jb = zeros(CDisk, 2, 2)
        ModelKit.execute!(nothing, Jb, cache.jac_ball, CDisk.(Q[1, a]), nothing)
        @test abs(real(J[1, 1] - Q(Jb[1, 1].m))) ≤ Jb[1, 1].r

        # The MPFR atom may have more bits than the current Julia precision.
        δ = 1 // big(2)^410
        c = BigFloat(1 + δ; precision = 512)
        P = HomotopyContinuation.ModelKit.certification_system(InterpretedSystem(System([c * x - 1])))
        u = zeros(Q, 1)
        ModelKit.execute!(u, ModelKit.interpreter(Q, P.eval_ComplexF64), Q[1], nothing)
        @test only(u) == δ

        # Preserve original parameters in all proof evaluations. In particular the
        # imaginary part underflows in Float64, but the true root is not real.
        @var p
        L = InterpretedSystem(System([x - p], [x], [p]))
        v = [complex(c, BigFloat(2)^-1200)]
        R = certify(L, [[1.0]], v)
        @test ncertified(R) == 1 && nreal_certified(R) == 0
        W = HomotopyContinuation.Certification.arb_work(HomotopyContinuation.Certification.CertifyCache(L), 256)
        W.x̃[1] = 1
        ModelKit.execute!(W.r₀, W.eval, W.x̃, v)
        @test Bool(Arblib.contains(W.r₀[1], Arblib.Acb(complex(-δ, -1 // big(2)^1200); prec = 512)))
        @test !iszero(Arblib.imagref(W.r₀[1]))
        q = 1 + 1 // big(2)^55 + 1 // big(2)^91
        setprecision(BigFloat, 32) do
            b = HomotopyContinuation.ModelKit.DDDisk(BigFloat(q; precision = 512))
            @test abs(q - real(Q(b.rh)) - real(Q(b.rl))) ≤ b.r
        end

        # Exercise transcendental opcodes at a simple known zero.
        @test ncertified(certify(System([exp(a * x) - 1]), [[0.0]]; level = :mild)) == 1
        @test ncertified(certify(System([log(1 + a * x)]), [[0.0]]; level = :full)) == 1
    end

    @testset "Arb fallback" begin
        # Wilkinson's polynomial: the middle zeros are too ill-conditioned for Float64 balls
        @var x
        F = System([expand(prod(x - k for k in 1:20))])
        xs = [[k + 1.0e-9] for k in 1:20]
        R = certify(F, xs)
        @test ncertified(R) == 20 && ndistinct_certified(R) == 20 && nreal_certified(R) == 20
        @test any(c -> c.precision > 53, certificates(R))
        @test all(k -> abs(certificates(R)[k].solution[1] - k) ≤ certificates(R)[k].enclosure[1].r, 1:20)
        @test 0 < ncertified(certify(F, xs; level = :mild)) < 20
    end

    @testset "Widely separated parameter limbs" begin
        @var x p
        D = ModelKit.DF64
        v = [complex(D((1.0, 2.0^-300)), D(0))]
        exact_p = 1 + inv(big(2)^300 // 1)
        buf = HomotopyContinuation.Certification._set_acb_exact!(Arblib.AcbRefVector(1; prec = 128), v, 128)
        @test buf[1] == Arblib.Acb(exact_p; prec = 512)

        # For this exact parameter the polynomial is x - 1. At 128 bits the
        # old midpoint conversion certified {0}, even for the full Arb box.
        F = System([x - big(2)^300 * (p - 1)], [x], [p])
        cert = only(certificates(certify(F, [[0.0]], v)))
        @test is_certified(cert)
        @test Bool(Arblib.contains(cert.arb_enclosure[1], Arblib.Acb(1)))
        @test Bool(Arblib.contains(cert.arb_uniqueness[1], Arblib.Acb(1)))
    end

    @testset "Badly scaled roots, singular-box soundness, and cache reuse" begin
        @var x y
        # Concrete LU field type in CertifyCache and cache reuse on InterpretedSystem
        F0 = InterpretedSystem(System([x^2 - 1, y^2 - 4]))
        @test isconcretetype(typeof(HomotopyContinuation.Certification.CertifyCache(F0).LU))
        c1 = HomotopyContinuation.Certification.certify_cache(F0)
        c2 = HomotopyContinuation.Certification.certify_cache(F0)
        @test c1 === c2

        # Multi-decade regular root (1e-11, 1e21), exact binary-friendly powers of 2/10:
        # well-conditioned after diagonal scaling; diagonally weighted Krawczyk certifies
        # at :mild (Float64/DD balls) as well as :full.
        s1, s2 = 10.0^11, 10.0^(-21)
        F_scale = InterpretedSystem(
            System(
                [
                    (s1 * x)^2 - 1,
                    (s2 * y)^2 - 1 + (s1 * x - 1) / 1024,
                ], [x, y]
            )
        )
        x0 = ComplexF64[1.0e-11, 1.0e21]
        for lvl in (:mild, :full)
            R = certify(F_scale, [x0]; level = lvl)
            @test ncertified(R) == 1 && nreal_certified(R) == 1
        end

        # Coupled exact-zero coordinate (x = 0, y = 1) in F = [x + (y - 1)^2, y - 1]:
        # triggers the rebalance retry when ε₁ starts at floatmin below coupling noise.
        F_zero = InterpretedSystem(System([x + (y - 1)^2, y - 1], [x, y]))
        R_zero = certify(F_zero, [ComplexF64[0.0, 1.0]]; level = :mild)
        @test ncertified(R_zero) == 1 && nreal_certified(R_zero) == 1

        # Adversarial singular-box soundness under extreme diagonal scaling D = diag(1e-10, 1e10):
        # double root (exact and perturbed) and positive-dimensional curve must never certify.
        a = 10.0^10
        F_dbl = InterpretedSystem(System([(a * x)^2, y / a - 1], [x, y]))
        F_curv = InterpretedSystem(System([y / a - a * x, (y / a)^2 - (a * x)^2], [x, y]))
        for (Fs, pt) in (
                (F_dbl, ComplexF64[0.0, a]),
                (F_dbl, ComplexF64[1.0e-17, a * (1 + 1.0e-14)]),
                (F_curv, ComplexF64[1 / a, a]),
            )
            for lvl in (:mild, :full)
                @test ncertified(certify(Fs, [pt]; level = lvl)) == 0
            end
        end

        # DDDisk enclosures for elementary functions: rigorous containment and DD precision
        setprecision(BigFloat, 256) do
            for z0 in (0.5 + 0.2im, -3.2 + 1.7im, 1.0e-8 - 2.0e-8im, 0.0 + 0.0im)
                zdd = HomotopyContinuation.ModelKit.DDDisk(z0)
                zb = Complex{BigFloat}(BigFloat(real(z0)), BigFloat(imag(z0)))
                for f in (exp, sin, cos, sinh, cosh, tan, tanh)
                    b = f(zdd)
                    @test isfinite(b)
                    ref = f(zb)
                    mr = BigFloat(b.rh) + BigFloat(b.rl)
                    mi = BigFloat(b.ih) + BigFloat(b.il)
                    @test abs(real(ref) - mr) ≤ BigFloat(b.r)
                    @test abs(imag(ref) - mi) ≤ BigFloat(b.r)
                    @test b.r ≤ 1.0e-24 * max(1.0, Float64(abs(ref)))
                end
            end
        end

        # SchurLU selected automatically in CertifyCache for block-structured systems
        @var g1 g2 u1 v1 u2 v2
        F_schur = InterpretedSystem(
            System(
                [
                    u1^2 + g1 - 1, v1^2 + g2 - 2, u1 * v1 + g1 * g2 - 3,
                    u2^2 + g1 - 4, v2^2 + g2 - 5, u2 * v2 + g1 - g2,
                ], [g1, g2, u1, v1, u2, v2]
            )
        )
        cc_schur = HomotopyContinuation.Certification.CertifyCache(F_schur)
        @test cc_schur.LU isa HomotopyContinuation.LA.SolverLU && cc_schur.LU.tag == HomotopyContinuation.HCCore.LU_SCHUR &&
            cc_schur.LU.schur isa HomotopyContinuation.LA.SchurLU

        # Batch 4: arb_krawczyk! must recover (no NaN poisoning) when the inflated box
        # Jacobian at initial precision crosses a rational denominator pole.
        F_pole_cert = InterpretedSystem(System([1 / (x - 1) - 1.0e12, y - 2], [x, y]))
        R_pc = certify(F_pole_cert, [ComplexF64[1.0 + 1.0001e-12, 2.0]]; level = :full)
        @test ncertified(R_pc) == 1 && nreal_certified(R_pc) == 1

        # Batch 4: taylor_op_div / taylor_op_inv accuracy across F64, SIMD batch, DD, and QD.
        F_div = InterpretedSystem(System([(x + 2) / (y - 3), 1 / (x + y)], [x, y]))
        c_mat = [
            ComplexF64[0.7 + 0.2im, -0.4 + 0.5im],
            ComplexF64[0.3 - 0.1im, 0.2 + 0.4im],
            ComplexF64[-0.1 + 0.2im, 0.15 - 0.05im],
            ComplexF64[0.05 + 0.02im, -0.03 + 0.04im],
        ]
        tts(T) = [
            ModelKit.TruncatedTaylorSeries{4, T}(
                (
                    convert(T, c_mat[1][i]), convert(T, c_mat[2][i]),
                    convert(T, c_mat[3][i]), convert(T, c_mat[4][i]),
                )
            ) for i in 1:2
        ]
        u_f64 = zeros(ComplexF64, 2)
        ModelKit.taylor!(u_f64, Val(3), F_div, tts(ComplexF64))
        u_dd = zeros(HomotopyContinuation.ComplexDF64, 2)
        ModelKit.taylor!(u_dd, Val(3), F_div, tts(HomotopyContinuation.ComplexDF64))
        u_qd = zeros(HomotopyContinuation.ComplexQD, 2)
        ModelKit.taylor!(u_qd, Val(3), F_div, tts(HomotopyContinuation.ComplexQD))
        @test ComplexF64.(u_dd) ≈ u_f64 rtol = 1.0e-14
        @test HomotopyContinuation.ComplexDF64.(u_qd) ≈ u_dd rtol = 1.0e-28
        # Verify exact 3rd Taylor coeff via Cauchy integral on small circle r = 1e-2 (in DD)
        c_dd = [HomotopyContinuation.ComplexDF64.(v) for v in c_mat]
        r_c = HomotopyContinuation.Float64x2(1.0e-2)
        N_c = 32
        ref_dd = zeros(HomotopyContinuation.ComplexDF64, 2)
        tmp_u = zeros(HomotopyContinuation.ComplexDF64, 2)
        tmp_x = zeros(HomotopyContinuation.ComplexDF64, 2)
        setprecision(BigFloat, 256) do
            for k in 0:(N_c - 1)
                θ = 2 * BigFloat(π) * BigFloat(k) / BigFloat(N_c)
                z = HomotopyContinuation.ComplexDF64(r_c * HomotopyContinuation.Float64x2(cos(θ)), r_c * HomotopyContinuation.Float64x2(sin(θ)))
                for i in 1:2
                    tmp_x[i] = c_dd[1][i] + z * (c_dd[2][i] + z * (c_dd[3][i] + z * c_dd[4][i]))
                end
                ModelKit.evaluate!(tmp_u, F_div, tmp_x)
                ref_dd .+= tmp_u .* (z^(-3))
            end
        end
        ref_dd ./= HomotopyContinuation.Float64x2(N_c)
        @test u_dd ≈ ref_dd rtol = 1.0e-24
        # SIMD batch ComplexVec{8}
        CV = ModelKit.ComplexVec{8}
        u_sim = [CV(0.0 + 0.0im), CV(0.0 + 0.0im)]
        ModelKit.taylor!(u_sim, Val(3), F_div, tts(CV))
        for i in 1:2
            @test ComplexF64(u_sim[i].r[1], u_sim[i].i[1]) ≈ u_f64[i] rtol = 1.0e-14
        end
    end
end

@testset "Refresh an Arb inverse only when another test can use it" begin
    hc = HomotopyContinuation
    @var x
    cache = hc.Certification.CertifyCache(InterpretedSystem(System([x - 1], [x])))
    W = hc.Certification.arb_work(cache, 128)
    W.x̃[1] = 1
    W.C[1, 1] = 0
    @test !first(hc.Certification.arb_krawczyk!(cache, W, nothing; refresh_on_failure = false))
    @test iszero(W.C[1, 1])
    # A failed mixed test at the precision limit still has a full retry.
    fill!(cache.C, 0)
    result = hc.Certification.arb_certify!(cache, ComplexF64[1], nothing, true, 128)
    @test result[1] && result[2] && result[3] == 128
    # A singular root must remain uncertified, even with more precision.
    singular = hc.Certification.CertifyCache(InterpretedSystem(System([x^2], [x])))
    for limit in (128, 191, 192, 256)
        @test !first(
            hc.Certification.arb_certify!(
                singular, ComplexF64[0], nothing, true, limit;
                has_f64_C = false
            )
        )
    end
end

@testset "Certificate display and saved report" begin
    @var x y
    F = System([x^2 + 1, y - 2], [x, y])
    C = certify(F, [[im, 2.0], [0.0, 2.0]]; progress = false)
    c, failed = certificates(C)
    header, data = split(repr("text/plain", c), "\n\n"; limit = 2)
    @test startswith(header, "Certificate 1   ·   Certified nonreal root")
    @test occursin("2 coordinates", header) && occursin("53 bits of precision", header)
    @test occursin("before the Krawczyk step   $(maximum(d.r for d in c.uniqueness))", header)
    @test occursin("after the Krawczyk step    $(maximum(d.r for d in c.enclosure))", header)
    @test startswith(data, "solution_candidate = [")
    @test occursin("certified_solution_interval_after_krawczyk = [", data)
    text = repr("text/plain", failed)
    @test startswith(text, "Certificate 2   ·   Not certified")
    @test !occursin("precision", text) && !occursin("radius", text)
    near = certify(System([x^2 + 1.0e-16im * x - 1]), [[1.0]]; progress = false)
    @test occursin("Certified root (reality undecided)", repr("text/plain", only(certificates(near))))

    mktempdir() do dir
        report = read(save(joinpath(dir, "report.txt"), C), String)
        @test occursin("## Certificates\nSolutionCertificate:\nsolution_candidate = [", report)
        @test occursin("precision = 53\nis_real = false\nindex = 1", report)
        @test occursin("is_certified = false\nindex = 2\n\n## Classes", report)
        @test !occursin("Largest radius", report)

        # A long interactive preview must not truncate the saved proof regions.
        @var z[1:17]
        large = certify(System([v - im for v in z], z), [fill(im, 17)]; progress = false)
        cert = only(certificates(large))
        preview = repr("text/plain", cert)
        @test occursin("17 coordinates", preview) && occursin("14 more", preview)
        @test occursin(":limit => false", preview)
        @test !occursin("certified_solution_interval", preview)
        full = repr("text/plain", cert; context = :limit => false)
        @test count(" ± ", full) == 34
        saved = read(save(joinpath(dir, "large.txt"), large), String)
        @test count(" ± ", saved) == 34
        @test !occursin("…", saved)
    end
end

@testset "Mixed Arb test after a chord inverse update" begin
    # The first Newton step goes from 1.5 to 1.25, where the inverse
    # derivative is 1. Chord iteration then stalls and changes the inverse.
    @var x
    t = x - 1
    F = System([t + 60t^4 - 288t^5 + 320t^6], [x])
    cert = only(certify(F, ComplexF64[1.5]; level = :full, max_precision = 128).certificates)
    @test is_certified(cert)
    @test cert.precision == 128
    @test Bool(Arblib.contains(cert.arb_uniqueness[1], Arblib.Acb(1)))
    @test Bool(Arblib.contains(cert.arb_enclosure[1], Arblib.Acb(1)))
    header = first(split(repr("text/plain", cert), "\n\n"))
    @test startswith(header, "Certificate 1   ·   Certified real root")
    @test occursin("128 bits of precision", header)
    for (box, stage) in ((cert.arb_uniqueness, "before"), (cert.arb_enclosure, "after"))
        r = max(Arblib.radref(Arblib.realref(box[1])), Arblib.radref(Arblib.imagref(box[1])))
        @test occursin("Largest component radius $stage", header)
        @test occursin(string(r), header)
    end
end

@testset "Keep the Arb inverse when the chord update fails" begin
    hc = HomotopyContinuation
    @var x
    c = hc.Certification.CertifyCache(InterpretedSystem(System([x^2 + 1], [x])))
    W = hc.Certification.arb_work(c, 128)
    W.C[1, 1] = 0.5
    W.x̃[1] = 1
    # The first update reaches zero, where the derivative is zero.
    @test !first(hc.Certification.arb_krawczyk!(c, W, nothing; refresh_on_failure = false))
    @test iszero(W.x̃[1])
    @test W.C[1, 1] == Arblib.Acb(0.5)
end

@testset "Arb contraction screen and residual reuse" begin
    hc = HomotopyContinuation
    @var x[1:4]
    c = hc.Certification.CertifyCache(InterpretedSystem(System([z - 1 for z in x], x)))
    W = hc.Certification.arb_work(c, 128)
    Arblib.zero!(W.C)
    Arblib.zero!(W.J)
    W.C[1, 3] = 2im
    W.J[3, 1] = -0.5im
    @test !hc.Certification._arb_excludes_contraction(W.C, W.J, W.mag, 4)
    # A single real radius forces a wide imaginary diagonal entry.
    Arblib.add_error!(Arblib.realref(W.J[3, 1]), Arblib.Mag(1))
    @test hc.Certification._arb_excludes_contraction(W.C, W.J, W.mag, 4)
    # A new endpoint must never inherit the residual of an old call.
    for a in (1.0, 1.5, 0.75)
        fill!(c.C, 0)
        ok, _, bits, _, _, box, _ = hc.Certification.arb_certify!(c, fill(ComplexF64(a), 4), nothing, true, 128)
        @test ok && bits == 128
        @test all(i -> Bool(Arblib.contains(box[i], Arblib.Acb(1))), 1:4)
    end
end

@testset "Widening reuses only identical Jacobian midpoints" begin
    hc = HomotopyContinuation
    @var x[1:4]
    c = hc.Certification.CertifyCache(InterpretedSystem(System([z - 1 for z in x], x)))
    rng = Random.Xoshiro(475)
    randn!(rng, c.C)
    for k in eachindex(c.J)
        c.J[k] = CDisk(randn(rng, ComplexF64), 1.0e-12)
    end
    hc.Certification.ball_krawczyk_matrix!(c)
    for change in (false, true, false)
        for k in eachindex(c.J)
            c.J[k] = CDisk(c.J[k].m, rand(rng) * 1.0e-5)
        end
        # A late mismatch must also refresh the earlier radius entries.
        change && (c.J[end] = CDisk(nextfloat(real(c.J[end].m)) + 0im, c.J[end].r))
        hc.Certification._widen_krawczyk_matrix!(c)
        stored = map(copy, (c.Mm, c.Mr, c.S, c.Ca, c.Jm, c.Jr))
        hc.Certification.ball_krawczyk_matrix!(c)
        @test isequal(stored, (c.Mm, c.Mr, c.S, c.Ca, c.Jm, c.Jr))
    end
end

@testset "Small Krawczyk products enclose the disk image" begin
    hc = HomotopyContinuation
    rng = Random.Xoshiro(116)
    for n in (1, 2, 5, 10, 11, 12, 13)
        @var x[1:n]
        c = hc.Certification.CertifyCache(InterpretedSystem(System([z - 1 for z in x], x)))
        randn!(rng, c.C)
        for k in eachindex(c.J)
            c.J[k] = CDisk(randn(rng, ComplexF64), 1.0e-10 * rand(rng))
        end
        for pass in 1:2
            # Reuse the cache with different inputs, including zero radii.
            if pass == 2
                randn!(rng, c.C)
                for k in eachindex(c.J)
                    c.J[k] = CDisk(c.J[k].m, 0.0)
                end
            end
            hc.Certification.ball_krawczyk_matrix!(c)
            A = big.(c.C)
            mid = A * [big(z.m) for z in c.J]
            rad = abs.(A) * [big(z.r) for z in c.J]
            for i in 1:n
                mid[i, i] -= 1
            end
            @test all(abs.(big.(c.Mm) .- mid) .+ rad .<= c.Mr)
        end
    end

    @testset "Certification Submodule Isolation" begin
        HC = HomotopyContinuation
        @test HC.Certification isa Module
        @test parentmodule(SolutionCertificate) === HC.Certification
        @test parentmodule(CertificationResult) === HC.Certification
        @test parentmodule(CertificationSummary) === HC.Certification
        @test parentmodule(DistinctCertifiedSolutions) === HC.Certification
        @test parentmodule(DuplicateResult) === HC.Certification
        @test parentmodule(HC.Certification.CertifyCache) === HC.Certification
        @test parentmodule(HC.Certification.PackedKDTree) === HC.Certification
        @test parentmodule(HC.SquaredSystem) === HC.Certification
        @test parentmodule(certify) === HC.Certification
        @test parentmodule(square_up) === HC.Certification
        # Private Certification internals stay encapsulated inside HC.Certification
        for priv in (
                :_OverdetCertState, :_RootIndex, :_RootStore, :_SparseRow,
                :_certificate_relation, :_tighten_undecided_certificates!,
                :_dense_squaring_matrix,
                :_BatchCertState, :_SchurCertWork,
            )
            @test isdefined(HC.Certification, priv)
            @test !isdefined(HC, priv)
        end
        # The box index returns an inserted certificate for its own box and not for a distant one.
        box(i, z) = SolutionCertificate(
            i, true, true, 53, [z], [HC.ModelKit.CDisk(z, 1.0e-12)], [HC.ModelKit.CDisk(z, 1.0e-8)]
        )
        certs = [box(i, ComplexF64(i, -i)) for i in 1:100]
        index = HC.Certification.PackedKDTree(1)
        for i in eachindex(certs)
            HC.Certification._kd_set_box!(index, certs[i].enclosure)
            HC.Certification._kd_insert!(index, certs, i)
        end
        hits = Int[]
        for i in eachindex(certs)
            HC.Certification._kd_set_box!(index, certs[i].enclosure)
            @test HC.Certification._kd_candidates!(hits, index) == [i]
        end
    end
end

@testset "Vectorized Krawczyk, Schur-reduced certification, and 8-wide batch cert" begin
    HC = HomotopyContinuation
    Cert = HC.Certification
    rng = Random.Xoshiro(771)

    # 1. _point_ball_mul! and _fill_abs_up! soundness across small and BLAS (n > 24) sizes.
    for n in (6, 28)
        C = randn(rng, ComplexF64, n, n)
        Ca = zeros(Float64, n, n)
        rb = [CDisk(randn(rng, ComplexF64), 1.0e-9 * rand(rng)) for _ in 1:n]
        dst = Vector{CDisk}(undef, n)
        tmp_c = Vector{ComplexF64}(undef, n)
        tmp_r = Vector{Float64}(undef, n)
        tmp_m = Vector{ComplexF64}(undef, n)
        Cert._point_ball_mul!(dst, C, Ca, rb, tmp_c, tmp_r, tmp_m)
        Cb = big.(C)
        exact_m = Cb * [big(b.m) for b in rb]
        exact_r = abs.(Cb) * [big(b.r) for b in rb]
        @test all(i -> abs(big(dst[i].m) - exact_m[i]) + exact_r[i] <= dst[i].r, 1:n)
        @test all(idx -> big(Ca[idx]) >= abs(big(C[idx])), eachindex(C))
    end
    # Extreme magnitudes and NaN in _fill_abs_up!
    A_ext = ComplexF64[0.0 1.0e-300; 1.0e200 NaN + 0im]
    Aa_ext = zeros(Float64, 2, 2)
    Cert._fill_abs_up!(Aa_ext, A_ext)
    @test Aa_ext[1, 1] == 0.0
    @test isfinite(Aa_ext[1, 2]) && big(Aa_ext[1, 2]) >= abs(big(A_ext[1, 2]))
    @test isfinite(Aa_ext[2, 1]) && big(Aa_ext[2, 1]) >= abs(big(A_ext[2, 1]))
    @test isnan(Aa_ext[2, 2])

    # 2. ConstRowSchurLU (Mode 1) and BlockSchurLU (Mode 2) Schur-reduced + 8-wide batch cert.
    # Mode 1: dense linear constant rows + quadratic nonlinear equations (n >= 16 triggers ConstRowSchurLU).
    @var y[1:16] q[1:6]
    lin_eqs = [sum(((i * j) % 5 + (i == j ? 7 : 1)) * y[j] for j in 1:16) - q[i] for i in 1:6]
    nl_eqs = [
        y[i]^2 + 0.05 * sum(y[j] * y[mod1(j + 1, 16)] for j in 1:16) +
            0.1 * y[mod1(i + 1, 16)] - 1 - 0.1 * i for i in 7:16
    ]
    F_cr = InterpretedSystem(System(vcat(lin_eqs, nl_eqs), y, q))
    p_cr = ComplexF64[1.1 + 0.2im, -0.7 + 0.3im, 0.5 - 0.4im, 0.9 + 0.1im, -0.4 + 0.6im, 0.8 - 0.2im]
    cc_cr = Cert.CertifyCache(F_cr)
    @test cc_cr.LU.tag == HC.LA.LU_CONST_ROW
    @test cc_cr.schur_work !== nothing
    bc_cr = Cert.batch_cert_state!(cc_cr)
    @test bc_cr !== nothing && bc_cr.mode == UInt8(1)

    # Find 8 distinct roots via Newton and verify both scalar Schur and 8-wide batch certification.
    roots_cr = Vector{ComplexF64}[]
    u_tmp = zeros(ComplexF64, 16)
    J_tmp = zeros(ComplexF64, 16, 16)
    for k in 1:40
        length(roots_cr) == 8 && break
        x = randn(rng, ComplexF64, 16)
        for _ in 1:25
            evaluate_and_jacobian!(u_tmp, J_tmp, F_cr, x, p_cr)
            x .-= J_tmp \ u_tmp
        end
        if norm(evaluate(F_cr, x, p_cr)) < 1.0e-12 &&
                all(r -> norm(r - x) > 1.0e-4, roots_cr)
            push!(roots_cr, x)
        end
    end
    @test length(roots_cr) == 8
    for (w, x) in enumerate(roots_cr)
        evaluate_and_jacobian!(u_tmp, J_tmp, F_cr, x, p_cr)
        HomotopyContinuation.factorize!(cc_cr.LU, J_tmp)
        @test Cert.batch_cert_stage!(bc_cr, cc_cr, w, x, cc_cr.LU)
    end
    Cert.batch_cert_eval!(bc_cr, cc_cr, 8, p_cr, false)
    @test all(w -> bc_cr.lane_certs[w] !== nothing && is_certified(bc_cr.lane_certs[w]), 1:8)
    # Verify non-contracting point cleanly returns `nothing` on its lane without poisoning others.
    bad_x = fill(ComplexF64(10.0, 10.0), 16)
    evaluate_and_jacobian!(u_tmp, J_tmp, F_cr, roots_cr[1], p_cr)
    HomotopyContinuation.factorize!(cc_cr.LU, J_tmp)
    @test Cert.batch_cert_stage!(bc_cr, cc_cr, 1, bad_x, cc_cr.LU)
    @test Cert.batch_cert_stage!(bc_cr, cc_cr, 2, roots_cr[2], cc_cr.LU)
    Cert.batch_cert_eval!(bc_cr, cc_cr, 2, p_cr, false)
    @test bc_cr.lane_certs[1] === nothing

    # Scalar Schur certification + monodromy uniqueness widening (without populating dense C).
    cert_cr = Cert.certify_endpoint!(cc_cr, roots_cr[1], p_cr, 1)
    @test is_certified(cert_cr) && cc_cr.last_cert_schur && iszero(cc_cr.C)
    u_cr_before = minimum(d -> d.r, cert_cr.uniqueness)
    HC.Monodromy._widen_uniqueness!(cc_cr, p_cr, cert_cr)
    @test minimum(d -> d.r, cert_cr.uniqueness) > 100 * u_cr_before &&
        minimum(d -> d.r, cert_cr.uniqueness) >= 1.0e-8

    # Mode 2: Block-arrow system triggering BlockSchurLU (4 disjoint 3x3 local blocks + 4 globals).
    @var g[1:4] b[1:12]
    bs_eqs = Expression[]
    for blk in 1:4
        o = 3 * (blk - 1)
        push!(bs_eqs, b[o + 1]^2 + b[o + 2] + g[blk] - 1)
        push!(bs_eqs, b[o + 2]^2 + b[o + 3] - g[mod1(blk + 1, 4)] - 2)
        push!(bs_eqs, b[o + 3]^2 + b[o + 1] + 0.2 * g[blk] - 3)
    end
    for k in 1:4
        push!(bs_eqs, g[k]^2 + 0.1 * sum(b[3 * (k - 1) + j] for j in 1:3) - (1.5 + 0.2 * k))
    end
    F_bs = InterpretedSystem(System(bs_eqs, vcat(g, b)))
    cc_bs = Cert.CertifyCache(F_bs)
    @test cc_bs.LU.tag == HC.LA.LU_BLOCK_SCHUR
    bc_bs = Cert.batch_cert_state!(cc_bs)
    @test bc_bs !== nothing && bc_bs.mode == UInt8(2)
    u_bs = zeros(ComplexF64, 16)
    J_bs = zeros(ComplexF64, 16, 16)
    x_bs = randn(rng, ComplexF64, 16)
    for _ in 1:30
        evaluate_and_jacobian!(u_bs, J_bs, F_bs, x_bs)
        x_bs .-= J_bs \ u_bs
    end
    @test norm(evaluate(F_bs, x_bs)) < 1.0e-12
    evaluate_and_jacobian!(u_bs, J_bs, F_bs, x_bs)
    HomotopyContinuation.factorize!(cc_bs.LU, J_bs)
    @test Cert.batch_cert_stage!(bc_bs, cc_bs, 1, x_bs, cc_bs.LU)
    Cert.batch_cert_eval!(bc_bs, cc_bs, 1, nothing, false)
    @test bc_bs.lane_certs[1] !== nothing && is_certified(bc_bs.lane_certs[1])

    # Scalar BlockSchur certification + monodromy uniqueness widening (without populating dense C).
    @var g_p[1:4] b_p[1:12] param_p[1:4]
    bs_p_eqs = Expression[]
    for blk in 1:4
        o = 3 * (blk - 1)
        push!(bs_p_eqs, b_p[o + 1]^2 + b_p[o + 2] + g_p[blk] - 1)
        push!(bs_p_eqs, b_p[o + 2]^2 + b_p[o + 3] - g_p[mod1(blk + 1, 4)] - 2)
        push!(bs_p_eqs, b_p[o + 3]^2 + b_p[o + 1] + 0.2 * g_p[blk] - 3)
    end
    for k in 1:4
        push!(bs_p_eqs, g_p[k]^2 + 0.1 * sum(b_p[3 * (k - 1) + j] for j in 1:3) - param_p[k])
    end
    F_bsp = InterpretedSystem(System(bs_p_eqs, vcat(g_p, b_p), param_p))
    p_bsp = ComplexF64[1.5 + 0.2 * k for k in 1:4]
    cc_bsp = Cert.CertifyCache(F_bsp)
    @test cc_bsp.LU.tag == HC.LA.LU_BLOCK_SCHUR
    cert_bs = Cert.certify_endpoint!(cc_bsp, x_bs, p_bsp, 1)
    @test is_certified(cert_bs) && cc_bsp.last_cert_schur && iszero(cc_bsp.C)
    u_bs_before = minimum(d -> d.r, cert_bs.uniqueness)
    HC.Monodromy._widen_uniqueness!(cc_bsp, p_bsp, cert_bs)
    @test minimum(d -> d.r, cert_bs.uniqueness) > 100 * u_bs_before &&
        minimum(d -> d.r, cert_bs.uniqueness) >= 1.0e-8
end
