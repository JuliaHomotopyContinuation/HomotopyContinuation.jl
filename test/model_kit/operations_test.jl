@testset "test operations against taylor operations (N=$N, K=$K)" for (K, N) in [
        (3, 4),
        (3, 2),
        (2, 1),
    ]
    @var x[0:5] y[0:5] z[0:5] w[0:5]

    tx = ModelKit.TruncatedTaylorSeries(ModelKit.Expression.(x[1:(N + 1)]))
    ty = ModelKit.TruncatedTaylorSeries(ModelKit.Expression.(y[1:(N + 1)]))
    tz = ModelKit.TruncatedTaylorSeries(ModelKit.Expression.(z[1:(N + 1)]))
    tw = ModelKit.TruncatedTaylorSeries(ModelKit.Expression.(w[1:(N + 1)]))

    function normalized_taylor_term(expr, order, ε = Variable(:ε))
        isnothing(expr) && return nothing
        expand(subs(differentiate(expr, ε, order), ε => 0) / factorial(order))
    end

    function check_correctness(op)
        op_f = getfield(ModelKit, ModelKit.op_call(op))
        taylor_op_f = getfield(ModelKit, ModelKit.taylor_op_call(op))
        f =
            (val, args...) -> begin
            taylor_res = taylor_op_f(val, args...)
            expected_res = ModelKit.TruncatedTaylorSeries(
                [
                    normalized_taylor_term(op_f(ModelKit.expression.(args)...), k)
                        for k in 0:K
                ]
            )
            (expand.(taylor_res), expand.(expected_res))
        end

        (taylor_res, expected_res) = if ModelKit.arity(op) === 0

            taylor_op_f(Val(K)), nothing
        elseif ModelKit.arity(op) === 1
            f(Val(K), tx)
        elseif ModelKit.arity(op) === 2
            if op === ModelKit.OP_POW_INT
                f(Val(K), tx, 5)
            elseif op === ModelKit.OP_POW
                f(Val(K), tx, 1.5)
            else
                f(Val(K), tx, ty)
            end
        elseif ModelKit.arity(op) === 3
            f(Val(K), tx, ty, tz)
        elseif ModelKit.arity(op) === 4
            f(Val(K), tx, ty, tz, tw)
        end

        @test taylor_res == expected_res
    end

    ops = instances(ModelKit.OpType)

    @testset "op: $(op)" for op in ops
        check_correctness(op)
    end

end

@testset "Integer Taylor powers with zero constant coefficient" begin
    for pow in (ModelKit.taylor_op_pow_int, ModelKit.taylor_op_pow)
        for r in (0, 1, 2, 5, 8)
            expected = ntuple(k -> k == r + 1 ? 1.0 : 0.0, 6)
            @test Tuple(pow(Val(5), (0.0, 1.0), r)) == expected
        end
        # (2ε + 3ε²)^3 = 8ε³ + 36ε⁴ + 54ε⁵ + 27ε⁶
        @test Tuple(pow(Val(6), (0.0, 2.0, 3.0), 3)) ==
            (0.0, 0.0, 0.0, 8.0, 36.0, 54.0, 27.0)
        @test Tuple(pow(Val(2), (0.0im, 1.0im), 2)) == (0.0, 0.0, -1.0)
        @test Tuple(pow(Val(0), (0.0, 1.0), 0)) == (1.0,)
        @test Tuple(pow(Val(2), (0.0,), 2)) == (0.0, 0.0, 0.0)
    end
end

@testset "Double-double products preserve both scalar limbs" begin
    mk = ModelKit
    C = HomotopyContinuation.ComplexDF64
    samples = (
        C(complex(-0.0, 0.0)), C(complex(0.0, -0.0)),
        C(1 + 2im) + C(3 - 4im) * 1.0e-18,
        C(-2 + 5im) + C(1 + 2im) * 1.0e-19,
        C(complex(0x1p400, -0x1p-400)), C(complex(-0x1p-400, 0x1p400)),
    )
    for x in samples, y in samples
        a, b = reim(x)
        c, d = reim(y)
        xy = Complex(mk._dd_dot(a, c, -b, d), mk._dd_dot(a, d, b, c))
        @test mk.op_mul(x, y) === xy
        z = -xy
        @test mk.op_muladd(x, y, z) === Complex(
            mk._dd_dot(a, c, -b, d, real(z)), mk._dd_dot(a, d, b, c, imag(z))
        )
        @test mk.op_mulmuladd(x, y, -y, x) === Complex(
            mk._dd_dot4(a, c, -b, d, -c, a, d, b),
            mk._dd_dot4(a, d, b, c, -c, b, -d, a)
        )
    end
end

@testset "fused complex double-double ops" begin
    # Error relative to the magnitude of the terms must stay at double-double level (~u²),
    # including when the result cancels.
    setprecision(BigFloat, 256) do
        C = HomotopyContinuation.ComplexDF64
        bg(z) = Complex(BigFloat(real(z)), BigFloat(imag(z)))
        r() = C(randn(ComplexF64)) + C(randn(ComplexF64)) * 1.0e-17
        err(v, ref, scale) = Float64(abs(bg(v) - ref) / scale)
        for _ in 1:500
            x, y, z, w = r(), r(), r(), r()
            X, Y, Z, W = bg.((x, y, z, w))
            m = abs(X) * abs(Y)
            @test err(ModelKit.op_mul(x, y), X * Y, m) < 1.0e-30
            @test err(ModelKit.op_add(x, y), X + Y, abs(X) + abs(Y)) < 1.0e-30
            @test err(ModelKit.op_muladd(x, y, z), X * Y + Z, m + abs(Z)) < 1.0e-30
            @test err(ModelKit.op_mulmulsub(x, y, z, w), X * Y - Z * W, m + abs(Z) * abs(W)) < 1.0e-30
            @test err(ModelKit.op_add4(x, y, z, w), X + Y + Z + W, abs(X) + abs(Y) + abs(Z) + abs(W)) < 1.0e-30
            @test err(ModelKit.op_pow_int(x, 5), X^5, abs(X)^5) < 1.0e-30
            # exact cancellation of the high parts
            @test err(ModelKit.op_mulsub(x, y, x * y), X * Y - bg(x * y), m) < 1.0e-30
        end
    end
end

@testset "fused complex quad-double ops" begin
    # Error relative to the magnitude of the terms must stay at quad-double level (~u⁴),
    # including when the result cancels.
    setprecision(BigFloat, 512) do
        C = HomotopyContinuation.ComplexQD
        bg(z) = Complex(BigFloat(real(z)), BigFloat(imag(z)))
        r() = C(randn(ComplexF64)) + C(randn(ComplexF64)) * 1.0e-17 + C(randn(ComplexF64)) * 1.0e-34 +
            C(randn(ComplexF64)) * 1.0e-51
        err(v, ref, scale) = Float64(abs(bg(v) - ref) / scale)
        for _ in 1:500
            x, y, z, w = r(), r(), r(), r()
            X, Y, Z, W = bg.((x, y, z, w))
            m = abs(X) * abs(Y)
            @test err(ModelKit.op_mul(x, y), X * Y, m) < 1.0e-61
            @test err(ModelKit.op_add(x, y), X + Y, abs(X) + abs(Y)) < 1.0e-61
            @test err(ModelKit.op_muladd(x, y, z), X * Y + Z, m + abs(Z)) < 1.0e-61
            @test err(ModelKit.op_mulmulsub(x, y, z, w), X * Y - Z * W, m + abs(Z) * abs(W)) < 1.0e-61
            @test err(ModelKit.op_add4(x, y, z, w), X + Y + Z + W, abs(X) + abs(Y) + abs(Z) + abs(W)) < 1.0e-61
            @test err(ModelKit.op_pow_int(x, 5), X^5, abs(X)^5) < 1.0e-61
            @test err(ModelKit.op_mulsub(x, y, x * y), X * Y - bg(x * y), m) < 1.0e-61
        end
    end
end

@testset "Fixed constants and large-angle reduction" begin
    MK = ModelKit
    setprecision(BigFloat, 2048) do
        # Reconstruct the fixed tables with an independent high-precision reference.
        pi_ref = big(π)
        digits = foldl((n, d) -> (n << 24) + d, MK._TWO_OVER_PI; init = big(0))
        @test digits == floor(BigInt, ldexp(2 / pi_ref, 24 * length(MK._TWO_OVER_PI)))
        for (T, u) in ((MK.Float64x2, 0x1p-104), (MK.Float64x4, 0x1p-208))
            c = MK._xc(T)
            for (value, ref) in (
                    (c.pi, pi_ref), (c.pio2, pi_ref / 2), (c.pio4, pi_ref / 4),
                    (c.pio16, pi_ref / 16), (c.ln2, log(big(2))),
                )
                @test value == T(ref)
            end
            for (pieces, ref) in ((c.pio2_pieces, pi_ref / 2), (c.ln2_pieces, log(big(2))))
                for part in pieces
                    @test part == Float64(ref)
                    ref -= part
                end
            end
            for j in 0:5
                @test c.sin_tab[j + 1] == T(sin(j * pi_ref / 16))
                @test c.cos_tab[j + 1] == T(cos(j * pi_ref / 16))
            end
            for j in 0:48
                @test c.invfact[j + 1] == T(1 / factorial(big(j)))
            end
            for a in (
                        c.pio2, c.pi, T(0x1p40), T(nextfloat(0x1p40)),
                        T(0x1p60) + 1.0, T(0x1p500) - T(0x1p445), T(floatmax(Float64)),
                    ),
                    x in (a, -a)
                s, co = MK.xsincos(x)
                sr, cr = sincos(BigFloat(x))
                @test abs(BigFloat(s) - sr) <= 8u * abs(sr)
                @test abs(BigFloat(co) - cr) <= 8u * abs(cr)
            end
        end
    end
end

@testset "elementary functions in double-double and quad-double" begin
    # Sampled against 600-bit BigFloat; errors in units of u = 2^-104 (double-double) and
    # 2^-208 (quad-double): relative for real functions, normwise for complex ones.
    MK = ModelKit
    rng = MersenneTwister(20261111)
    setprecision(BigFloat, 600) do
        rb(e) = (2 * rand(rng, BigFloat) - 1) * big(10.0)^e # full random mantissa
        relerr(y::Real, r) = Float64(abs(BigFloat(y) - r) / abs(r))
        bg(z) = Complex(BigFloat(real(z)), BigFloat(imag(z)))
        relerr(y::Complex, r) = Float64(abs(bg(y) - r) / abs(r))
        for (T, u) in ((MK.Float64x2, 2.0^-104), (MK.Float64x4, 2.0^-208))
            rnd(lo, hi) = T(rb(rand(rng, lo:hi) + rand(rng)))
            # x = kπ/2 + small: the argument reduction must resolve the cancellation
            near_pio2() = T(rand(rng, -10^6:(10^6)) * big(π) / 2 + rb(rand(rng, -40:-3)))
            reals = [
                (MK.xsin, sin, () -> rnd(-30, 6)), (MK.xsin, sin, near_pio2),
                (MK.xsin, sin, () -> rnd(12, 30)), (MK.xcos, cos, () -> rnd(-30, 6)),
                (MK.xcos, cos, near_pio2), (MK.xtan, tan, () -> rnd(-30, 6)),
                (MK.xatan, atan, () -> rnd(-40, 40)), (MK.xasin, asin, () -> T(rb(rand(rng, -30:0)))),
                (MK.xacos, acos, () -> T(rb(rand(rng, -30:0)))), (MK.xexp, exp, () -> rnd(-40, 1)),
                (MK.xexp, exp, () -> T(-590 + 1290 * rand(rng, BigFloat))),
                (MK.xlog, log, () -> abs(rnd(-200, 200))), (MK.xlog1p, log1p, () -> rnd(-60, -1)),
                (MK.xsinh, sinh, () -> rnd(-40, 1)), (MK.xsinh, sinh, () -> T(rb(0) * 700)),
                (MK.xcosh, cosh, () -> T(rb(0) * 700)), (MK.xtanh, tanh, () -> rnd(-40, 1)),
                (MK.xasinh, asinh, () -> rnd(-40, 200)),
            ]
            for (f, g, gen) in reals, _ in 1:200
                x = gen()
                @test relerr(f(x), g(BigFloat(x))) < 8u
            end
            for _ in 1:200
                y, x = rnd(-40, 40), rnd(-40, 40)
                @test relerr(MK.xatan(y, x), atan(BigFloat(y), BigFloat(x))) < 8u
            end
            cz(lo, hi) = Complex(rnd(lo, hi), rnd(lo, hi))
            complexes = [
                (MK.op_exp, exp, () -> Complex(T(rb(0) * 590), rnd(-20, 2))),
                (MK.op_log, log, () -> cz(-50, 50)),
                (
                    MK.op_log, log, () -> (
                        θ = rnd(-1, 0);
                        Complex(MK.xcos(θ), MK.xsin(θ)) * (1 + rnd(-30, -2))
                    ),
                ), # |z| ≈ 1
                (MK.op_sin, sin, () -> cz(-20, 1)), (MK.op_cos, cos, () -> cz(-20, 1)),
                (MK.op_tan, tan, () -> cz(-20, 1)), (MK.op_sinh, sinh, () -> cz(-20, 1)),
                (MK.op_cosh, cosh, () -> cz(-20, 1)), (MK.op_tanh, tanh, () -> cz(-20, 1)),
                (MK.op_asin, asin, () -> cz(-20, 3)), (MK.op_acos, acos, () -> cz(-20, 3)),
            ]
            for (f, g, gen) in complexes, _ in 1:200
                z = gen()
                @test relerr(f(z), g(bg(z))) < 24u
            end
            # w = y log z has |w| ≲ 20 here, so exp(w) loses up to about 20u
            for _ in 1:200
                z = cz(-5, 5)
                @test relerr(MK.op_pow(z, 0.37 - 1.3im), bg(z)^(big(0.37) - big(1.3) * im)) < 64u
            end
            # Signed zeros, infinities and branch cuts as Base's Float64 functions
            same(a, b) = (isnan(a) && isnan(b)) || (a == b && signbit(a) == signbit(b)) ||
                abs(a - b) <= 1.0e-15 * abs(b)
            for (f, g) in (
                        (MK.xsin, sin), (MK.xtan, tan), (MK.xatan, atan), (MK.xsinh, sinh),
                        (MK.xtanh, tanh), (MK.xasinh, asinh),
                    ), x in (0.0, -0.0, 1.0e-300, -1.0, 3.0)
                @test same(Float64(f(T(x))), g(x))
            end
            @test Float64(MK.xexp(T(-Inf))) == 0 && Float64(MK.xexp(T(800))) == Inf
            @test isnan(Float64(MK.xsin(T(Inf))))
            for y in (0.0, -0.0, 1.0, -1.0), x in (0.0, -0.0, 2.0, -2.0)
                @test same(Float64(MK.xatan(T(y), T(x))), atan(y, x))
            end
            for (f, g) in (
                        (MK.op_exp, exp), (MK.op_log, log), (MK.op_sin, sin), (MK.op_cos, cos),
                        (MK.op_tan, tan), (MK.op_sinh, sinh), (MK.op_cosh, cosh), (MK.op_tanh, tanh),
                        (MK.op_asin, asin), (MK.op_acos, acos),
                    ),
                    z in (complex(a, b) for a in (0.0, -0.0, 0.5, -2.0, 2.0) for b in (0.0, -0.0, 1.0, -1.0))
                g === log && iszero(z) && continue
                w, v = ComplexF64(f(Complex{T}(z))), g(z)
                @test same(real(w), real(v)) && same(imag(w), imag(v))
            end
        end
    end
end
