@testset "ModelKit - SLP" begin

    @testset "Shared products across equations" begin
        # The unique factors have smaller DAG IDs than the shared pair.
        @var early_factor[1:24] shared_a shared_b order_param[1:24]
        eqs = [early_factor[i] * shared_a * shared_b + order_param[i] for i in 1:24]
        vars = [early_factor; shared_a; shared_b]
        sys = System(eqs, vars, order_param)
        raw = ModelKit.intermediate_representation(eqs)
        ordered = ModelKit.intermediate_representation(eqs; optimize_products = true)
        @test length(ordered) < length(raw)
        @test length(ModelKit.instruction_sequence(sys)) == length(ordered) + 1
        @test ModelKit._try_symbolic_jacobian(eqs, length(vars))
        @test length(ModelKit._best_jacobian_ir(eqs, vars)) <=
            length(ModelKit._colored_jacobian_ir(eqs, vars))

        F = InterpretedSystem(sys)
        rng = Random.Xoshiro(762)
        for T in (ComplexF64, ModelKit.ComplexVec{2}, ModelKit.ComplexVec4, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), length(zero(T).r)))
            x, p = T[sample() for _ in vars], T[sample() for _ in order_param]
            u, J = zeros(T, 24), zeros(T, 24, 26)
            ModelKit.evaluate!(u, F, x, p)
            expected = [x[i] * (x[25] * x[26]) + p[i] for i in 1:24]
            close(a, b) = T === ComplexF64 ? isapprox(a, b) :
                all(isapprox.(a.r, b.r)) && all(isapprox.(a.i, b.i))
            @test all(close.(u, expected))
            ModelKit.evaluate_and_jacobian!(u, J, F, x, p)
            @test all(close.(u, expected))
            @test all(i -> close(J[i, i], x[25] * x[26]), 1:24)
            @test all(i -> close(J[i, 25], x[i] * x[26]), 1:24)
            @test all(i -> close(J[i, 26], x[i] * x[25]), 1:24)
        end
        a, b, c = vars[1:3]
        for f in (a * b / c, a * b * c^9, sin(a * b * c), (a * b * c + 1)^3)
            @test !ModelKit._try_symbolic_jacobian([f], length(vars))
        end
        @test !ModelKit._try_symbolic_jacobian(eqs, 1000)
        @test !ModelKit._try_symbolic_jacobian(fill(a * b * c, 4096), 1)
    end

    @testset "Scalar and SIMD value programs retain all outputs" begin
        @var x[1:48] p[1:2]
        s = System([x[i]^2 + x[i + 1]^2 + x[i + 2]^2 - p[1] * p[2] for i in 1:3:46], x, p)
        seq = ModelKit.instruction_sequence(s)
        rng = Random.Xoshiro(91)
        for T in (ComplexF64, ModelKit.ComplexVec{2}, ModelKit.ComplexVec4, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), length(zero(T).r)))
            a = ModelKit.interpreter(T, seq; variables = Symbol[])
            b = ModelKit.interpreter(T, seq; variables = Symbol[])
            @test a.fused !== nothing
            b.fused = nothing
            u, v = zeros(T, 16), zeros(T, 16)
            for _ in 1:2
                q = [sample(), sample()]
                for _ in 1:2
                    z = [sample() for _ in 1:48]
                    ModelKit.execute!(u, a, z, q)
                    ModelKit.execute!(v, b, z, q)
                    @test isequal(u, v)
                end
            end
        end
    end

    @testset "Worker programs share instructions and keep private parameters" begin
        @var x[1:48] p[1:2]
        s = System([x[i]^2 + x[i + 1]^2 + x[i + 2]^2 - p[1] * p[2] for i in 1:3:46], x, p)
        f = InterpretedSystem(s)
        g = HomotopyContinuation.worker_system(f)
        program = f.cache.f64.eval.fused
        @test program !== nothing
        @test f.cache.f64.eval.sequence.has_param_stage
        for T in (ComplexF64, ModelKit.ComplexVec{2}, ModelKit.ComplexVec4, ModelKit.ComplexVec8)
            a = ModelKit.tapes(f.cache, Vector{T}).eval
            b = ModelKit.tapes(g.cache, Vector{T}).eval
            @test a.fused === b.fused === program
            @test a.tape !== b.tape
            @test a.p_cache !== b.p_cache
            v = fill(T(2.0), 48)
            q = T[T(2.0), T(3.0)]
            u = zeros(T, 16)
            ModelKit.execute!(u, a, v, q)
            @test u == fill(T(6.0), 16)
            @test !ModelKit._sync_param_stage!(a, q)
            q[2] = T(4.0)
            ModelKit.execute!(u, b, v, q)
            @test u == fill(T(4.0), 16)
            @test ModelKit._sync_param_stage!(a, q)
            @test !ModelKit._sync_param_stage!(a, view(q, :))
            q[2] = T(ComplexF64(-0.0, 0.0))
            @test ModelKit._sync_param_stage!(a, q)
            q[2] = zero(T)
            @test ModelKit._sync_param_stage!(a, q)
            @test !ModelKit._sync_param_stage!(a, q)
        end
    end

    @testset "Curved predictor agrees with full series at every width" begin
        @var x y z p q
        a = x * y + p * z
        b = a + q * x
        f = InterpretedSystem(
            System(
                [
                    a * b + q * y - x, a + b + x^3, x * y * z + p * q,
                    x^5 - z, x, q, 0,
                ], [x, y, z], [p, q]
            )
        )
        rng = Random.Xoshiro(982)
        for T in (ComplexF64, ModelKit.ComplexVec{2}, ModelKit.ComplexVec4, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), length(zero(T).r)))
            cache = ModelKit.tapes(f.cache, Vector{T})
            u, v = zeros(T, 7), zeros(T, 7)
            for height in (4, 6, 4)
                tx = TaylorVector{4}([sample() for i in 1:4, j in 1:3])
                tp = TaylorVector{4}([sample() for i in 1:height, j in 1:2])
                for k in 1:3
                    # The scalar tracker uses four rows. The batch tracker exposes
                    # only rows 1:k and treats the missing coefficient as zero.
                    X = T === ComplexF64 ? tx : TaylorVector{k}(tx)
                    ModelKit._arc_predict!(u, cache, Val(k), X, tp)
                    taylor!(v, Val(k), f, X, tp; incremental = false)
                    # Both paths use `muladd`, which LLVM may contract into FMA differently
                    # between inlined `_execute_taylor_pair!` and out-of-line `_taylor_op_invoke`
                    # on x86_64 (~1–6 ULP).
                    if T === ComplexF64
                        @test isapprox(u, v; rtol = 1.0e-13, atol = 1.0e-14)
                    else
                        @test all(eachindex(u)) do idx
                            au, av = u[idx], v[idx]
                            all(
                                w -> isapprox(au.r[w], av.r[w]; rtol = 1.0e-13, atol = 1.0e-14) &&
                                    isapprox(au.i[w], av.i[w]; rtol = 1.0e-13, atol = 1.0e-14),
                                eachindex(au.r)
                            )
                        end
                    end
                    @test isequal(u[5], v[5]) && isequal(u[6], v[6]) && isequal(u[7], v[7])
                end
            end
            @test length(cache.arc.high) > 1
            @test length(cache.arc.full) > 1
            @test cache.arc.tape !== cache.taylor.tape
        end
    end

    @testset "Combined Jacobian operations retain cached inputs and output slots" begin
        n = 20
        @var x[1:n] p[1:2]
        f = System(
            [
                x[i]^2 + x[mod1(i + 1, n)]^2 + x[mod1(i + 2, n)]^2 - p[1] * p[2]
                    for i in 1:n
            ], x, p
        )
        seq = ModelKit.jacobian_instruction_sequence(f)
        @test seq.has_param_stage
        rng = Random.Xoshiro(763)
        for T in (ComplexF64, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
            a = ModelKit.interpreter(T, seq; variables = Symbol[])
            b = ModelKit.interpreter(T, seq; variables = Symbol[])
            @test a.fused !== nothing
            b.fused = nothing
            u, v = zeros(T, n), zeros(T, n)
            J, K = zeros(T, n, n), zeros(T, n, n)
            for _ in 1:2
                q = [sample(), sample()]
                for _ in 1:2
                    z = [sample() for _ in 1:n]
                    ModelKit.execute!(u, J, a, z, q)
                    ModelKit.execute!(v, K, b, z, q)
                    @test isequal(u, v)
                    @test isequal(J, K)
                end
            end
        end
    end

    @testset "Polynomial schedule preserves parameter values and Jacobian outputs" begin
        # The default live-value limit interrupts the runs of independent products.
        n = 80
        @var x[1:n] p[1:3]
        F = System([(x[i]^2 + p[1] * p[2]) * x[mod1(i + 1, n)] + p[3] * x[i] for i in 1:n], x, p)
        raw = ModelKit.instruction_sequence(F; compact = false)
        f = InterpretedSystem(F)
        seq = f.cache.f64.eval.sequence
        @test seq.has_param_stage
        @test 4 * length(seq.x_runs) <= 3 * length(raw.x_runs)
        @test seq.param_runs == raw.param_runs
        u = zeros(ComplexF64, n)
        J = zeros(ComplexF64, n, n)
        rng = Random.Xoshiro(730)
        for q in (ComplexF64[2, 3, 5], ComplexF64[1im, 2, -3])
            for _ in 1:2
                z = randn(rng, ComplexF64, n)
                evaluate_and_jacobian!(u, J, f, z, q)
                expected = (z .^ 2 .+ q[1] * q[2]) .* circshift(z, -1) .+ q[3] .* z
                @test u ≈ expected
                ref = zeros(ComplexF64, n, n)
                for i in 1:n
                    j = mod1(i + 1, n)
                    ref[i, i] = 2 * z[i] * z[j] + q[3]
                    ref[i, j] = z[i]^2 + q[1] * q[2]
                end
                @test J ≈ ref
                evaluate!(u, f, z, q)
                @test u ≈ expected
            end
        end
    end

    @testset "Quad-double Jacobian reuses the instruction tape" begin
        @var x y p
        f = InterpretedSystem(System([x^2 + p * y, x * y - p^2], [x, y], [p]))
        point = HomotopyContinuation.ComplexQD[2, 3]
        params = HomotopyContinuation.ComplexQD[5]
        u = similar(point)
        J = zeros(HomotopyContinuation.ComplexQD, 2, 2)
        function repeat_jacobian!(u, J, f, point, params)
            evaluate_and_jacobian!(u, J, f, point, params)
            @allocated evaluate_and_jacobian!(u, J, f, point, params)
        end
        @test repeat_jacobian!(u, J, f, point, params) == 0
        @test u == [19, -19]
        @test J == [4 5; 3 2]
    end

    @testset "InterpretedHomotopy" begin
        @var x y a b c
        f = [(2 * x^2 + b^2 * y^3 + 2 * a * x * y)^3, (a + c)^4 * x + y^2]

        @var s sp[1:3] sq[1:3]
        g = subs(f, [a, b, c] => s .* sp .+ (1 .- s) .* sq)

        h = Homotopy(g, [x, y], s, [sp; sq])

        p = [5.2, -1.3, 9.3]
        q = [2.6, 3.3, 2.3]

        for H in [InterpretedHomotopy(h)]
            @test size(H) == (2, 2)

            v = [0.192, 2.21]
            t = 0.232

            u = zeros(ComplexF64, 2)
            U = zeros(ComplexF64, 2, 2)

            evaluate!(u, H, v, t, [p; q])
            @test u ≈ f([x, y] => v, [a, b, c] => t * p + (1 - t) * q)

            taylor!(u, Val(1), H, TaylorVector{1}(Matrix(v')), t, [p; q])
            @test u ≈ let
                @var s sp[1:3] sq[1:3]
                pt = s .* sp .+ (1 .- s) .* sq
                differentiate(subs(f, [a, b, c] => pt), s)(
                    [x, y] => v,
                    sp => p,
                    sq => q,
                    s => t,
                )
            end

            evaluate_and_jacobian!(u, U, H, v, t, [p; q])
            @test U ≈
                differentiate(f, [x, y])([x, y] => v, [a, b, c] => t * p + (1 - t) * q)
        end
    end

    @testset "fractional powers" begin
        @var x p λ
        f = [(x + 1)^(3 // 2) - p]
        F = System(f; variables = [x], parameters = [p])

        x₀ = ComplexF64[-0.5]
        p₀ = ComplexF64[0.1]
        tx = TaylorVector{4}(reshape(ComplexF64[x₀[1], 0.01, 0.002, -0.003], 4, 1))

        for mode in [InterpretedSystem]
            TF = mode(F)

            u = zeros(ComplexF64, 1)
            U = zeros(ComplexF64, 1, 1)
            evaluate_and_jacobian!(u, U, TF, x₀, p₀)

            @test u[1] ≈ (x₀[1] + 1)^(3 // 2) - p₀[1]
            @test U[1, 1] ≈ (3 // 2) * (x₀[1] + 1)^(1 // 2)

            tu = TaylorVector{4}(ComplexF64, 1)
            taylor!(tu, Val(3), TF, tx, p₀)

            xλ = sum(tx[1][k] * λ^k for k in 0:3)
            for k in 0:3
                expected =
                    differentiate((xλ + 1)^(3 // 2) - p₀[1], λ, k)(λ => 0) / factorial(k)
                @test tu[1][k] ≈ expected
            end
        end
    end


    @testset "Homotopy codegen (Katsura(3))" begin
        n = 3
        @var x[0:n] ẋ[0:n] ẍ[0:n] x3[0:n] t γ
        K = [
            (
                sum(x[abs(l) + 1] * x[abs(m - l) + 1] for l in -n:n if abs(m - l) <= n) - x[m + 1] for m in 0:(n - 1)
            )...,
            x[1] + 2 * sum(x[i + 1] for i in 1:n) - 1,
        ]

        h = γ .* t .* [x[1:n] .^ 2 .- 1; x[n + 1] - 1] + (1 - t) .* K
        H = ModelKit.Homotopy(h, x, t, [γ])
        TH = InterpretedHomotopy(H)

        tx3 = TaylorVector{4}(zeros(Expression, 4, 4))
        y, y1, y2, y3 = vectors(tx3)
        y .= x
        y1 .= ẋ
        y2 .= ẍ
        y3 .= x3

        dt1 =
            ModelKit.taylor!(zeros(Expression, 4), Val(1), TH, TaylorVector{1}(tx3), t, [γ])
        dt2 =
            ModelKit.taylor!(zeros(Expression, 4), Val(2), TH, TaylorVector{2}(tx3), t, [γ])
        dt3 =
            ModelKit.taylor!(zeros(Expression, 4), Val(3), TH, TaylorVector{3}(tx3), t, [γ])
        dt4 =
            ModelKit.taylor!(zeros(Expression, 4), Val(4), TH, TaylorVector{4}(tx3), t, [γ])

        @var λ
        Hd1 = subs(H.expressions, t => t + λ)
        true_dt1 = subs(differentiate(Hd1, λ, 1), λ => 0)

        Hd2 = subs(H.expressions, x => x .+ λ .* ẋ, t => t + λ)
        true_dt2 = subs(differentiate(Hd2, λ, 2), λ => 0) / 2

        Hd3 = subs(H.expressions, x => x .+ λ .* ẋ .+ λ^2 .* ẍ, t => t + λ)
        true_dt3 = subs(differentiate(Hd3, λ, 3), λ => 0) / 6

        Hd4 = subs(H.expressions, x => x .+ λ .* ẋ .+ λ^2 .* ẍ .+ λ^3 .* x3, t => t + λ)
        true_dt4 = subs(differentiate(Hd4, λ, 4), λ => 0) / 24

        @test expand.(TH(x, t, [γ])) == expand.(h)
        @test expand.(ModelKit.jacobian(TH, x, t, [γ])) == expand.(differentiate(h, x))
        @test expand.(dt1) == expand.(true_dt1)
        @test expand.(dt2) == expand.(true_dt2)
        @test expand.(dt3) == expand.(true_dt3)
        @test expand.(dt4) == expand.(true_dt4)
    end

    @testset "taylor! - system" begin
        @var x[1:2] ẋ[1:2] ẍ[1:2] x3[1:2] p[1:2] ṗ[1:2]
        f = [(x[1] + x[2])^3 + x[1]^2 + x[1] + 5 * x[2] + 3 * p[1], 2 * x[1]^2 + p[2]]
        F = System(f, x, p)
        TF = InterpretedSystem(F)

        tx = TaylorVector{4}([x'; ẋ'; ẍ'; x3'])
        tv = TaylorVector{5}(Expression, 2)
        v, v1, v2, v3, v4 = vectors(tv)
        @var λ

        ModelKit.taylor!(TaylorVector{3}(tv), Val(2), TF, TaylorVector{2}(tx), p)
        Fd2 = subs(F.expressions, x => x .+ λ .* ẋ)
        true_v1 = subs(differentiate(Fd2, λ, 1), λ => 0)
        true_v2 = subs(differentiate(Fd2, λ, 2), λ => 0) / 2
        @test expand.(v) == expand.(f)
        @test expand.(v1) == expand.(true_v1)
        @test expand.(v2) == expand.(true_v2)

        ModelKit.taylor!(TaylorVector{4}(tv), Val(3), TF, TaylorVector{3}(tx), p)
        Fd3 = subs(F.expressions, x => x .+ λ .* ẋ .+ λ^2 .* ẍ)
        true_v1 = subs(differentiate(Fd3, λ, 1), λ => 0)
        true_v2 = subs(differentiate(Fd3, λ, 2), λ => 0) / 2
        true_v3 = subs(differentiate(Fd3, λ, 3), λ => 0) / 6
        @test expand.(v) == expand.(f)
        @test expand.(v1) == expand.(true_v1)
        sub = variables(v2) => rand(1:10_000, 6)
        @test v2(sub) == true_v2(sub)
        @test v3(sub) == true_v3(sub)
    end

    @testset "Monomials" begin
        @var x y
        F = System([x^2 - 1, y])
        u = zeros(ComplexF64, 2)
        U = zeros(ComplexF64, 2, 2)
        w = randn(ComplexF64, 2)
        evaluate_and_jacobian!(u, U, InterpretedSystem(F), w)
        @test sum(abs, U) > 0
    end

    @testset "undersized output buffers throw" begin
        @var x y a
        F = System([x^2 * y + a, x - y], [x, y], [a])
        w, p = randn(ComplexF64, 2), randn(ComplexF64, 1)
        for G in (InterpretedSystem(F),)
            @test_throws BoundsError evaluate!(zeros(ComplexF64, 1), G, w, p)
            @test_throws BoundsError evaluate_and_jacobian!(
                zeros(ComplexF64, 1), zeros(ComplexF64, 2, 2), G, w, p
            )
            @test_throws BoundsError evaluate_and_jacobian!(
                zeros(ComplexF64, 2), zeros(ComplexF64, 2, 1), G, w, p
            )
            @test_throws BoundsError jacobian!(zeros(ComplexF64, 1, 2), G, w, p)
        end
        G = InterpretedSystem(F)
        tx = TaylorVector{2}(randn(ComplexF64, 2, 2))
        @test_throws BoundsError taylor!(zeros(ComplexF64, 1), Val(1), G, tx, p)
        @test_throws BoundsError taylor!(TaylorVector{2}(ComplexF64, 1), Val(1), G, tx, p)
    end

    @testset "Evaluation of Acb" begin
        @var x y
        # define the polynomials
        f₁ = (x^4 + y^4 - 1) * (x^2 + y^2 - 2) + x^5 * y
        f₂ = x^2 + 2x * y^2 - 2 * y^2 - 1 / 2
        F = System([f₁, f₂])
        for I in [
                Arblib.AcbMatrix(randn(ComplexF64, 2, 1)),
                Arblib.AcbRefVector(randn(ComplexF64, 2)),
            ]
            @test all(!iszero, F(I))

            u = Arblib.AcbVector(2)
            evaluate!(u, InterpretedSystem(System(F)), I)
            @test all(!iszero, u)
            U = Arblib.AcbMatrix(2, 2)
            jacobian!(U, InterpretedSystem(System(F)), I)
            @test all(!iszero, U)
        end
    end

    @testset "Evaluation of Acb with fractional powers" begin
        @var x y
        f₁ = (x + 1)^(3 / 2) - y
        f₂ = (x - y^4 + 4)^(-4 / 3)
        F = System([f₁, f₂])
        for I in [
                Arblib.AcbMatrix(randn(ComplexF64, 2, 1)),
                Arblib.AcbRefVector(randn(ComplexF64, 2)),
            ]
            @test all(!iszero, F(I))

            u = Arblib.AcbVector(2)
            evaluate!(u, InterpretedSystem(System(F)), I)
            @test all(!iszero, u)
            U = Arblib.AcbMatrix(2, 2)
            jacobian!(U, InterpretedSystem(System(F)), I)
            @test all(!iszero, U)
        end
    end

    @testset "TaylorTape incremental oracle (precisions, linear & curved tp)" begin
        rng = Random.MersenneTwister(99)
        @var x[1:3] p[1:4]
        # Exercises OP_ADD/SUB/MUL/DIV/SQR/CB/INV/INVSQR/POW_INT/ADD3/ADD4/MUL3/MUL4/
        # MULADD/MULSUB/SUBMUL/MULMULADD/MULMULSUB/NEG + x-only and p-only subexpressions
        poly_eqs = [
            p[1] * x[1] * x[2] + p[2] * x[2] * x[3] - p[3] * x[1]^2 + p[4] * x[3]^3 +
                2 * x[1] * x[2] * x[3] * p[1] - 3,
            (x[1] + x[2] + x[3] + p[1]) / (x[1] + 2) + inv(x[2] + 3) + inv((x[3] + 4)^2) +
                x[1]^5 - x[2] * p[2] - p[3] * p[4],
            x[1]^2 + x[2]^3 - x[3]^2 + x[1] * x[2] - x[2] * x[3], # x-only equation (no p)
        ]
        trans_eqs = [
            exp(p[1] * x[1]) + sin(x[2] + p[2]) * cos(x[3]) - p[3],
            log(x[1] + 5) + sqrt(x[2] + 6) - p[4] * x[3]^2,
            x[1] * x[2] - x[3],
        ]

        for (label, eqs) in (("poly", poly_eqs), ("transcendental", trans_eqs))
            F = InterpretedSystem(System(eqs, x, p))
            for (E, rtol) in ((ComplexF64, 1.0e-12), (HomotopyContinuation.ComplexDF64, 1.0e-26), (HomotopyContinuation.ComplexQD, 1.0e-54))
                for pmode in (:scalar, :linear, :curved)
                    tx_full = TaylorVector{4}(E, 3)
                    tx_full.data .= E.(randn(rng, ComplexF64, 4, 3))
                    tx_full.data[1, :] .= E.(randn(rng, ComplexF64, 3) .+ 0.5)
                    tx_full.data[2:4, :] .*= E(0.1)

                    tp_arg = if pmode === :scalar
                        E.(randn(rng, ComplexF64, 4) .+ 1.0)
                    else
                        tp = TaylorVector{4}(E, 4)
                        tp.data[1, :] .= E.(randn(rng, ComplexF64, 4) .+ 1.0)
                        tp.data[2, :] .= E.(randn(rng, ComplexF64, 4) .* 0.1)
                        if pmode === :curved
                            tp.data[3:4, :] .= E.(randn(rng, ComplexF64, 2, 4) .* 0.05)
                        end
                        tp
                    end

                    # Non-incremental reference at orders 1, 2, 3 matching the tracker's
                    # incremental x-loading protocol (x_k = 0 during pass k)
                    tx_inc = TaylorVector{4}(E, 3)
                    tx_inc.data[1, :] .= tx_full.data[1, :]
                    u_inc = zeros(E, 3)
                    u_ref = zeros(E, 3)

                    for k in 1:3
                        k > 1 && (tx_inc.data[k, :] .= tx_full.data[k, :])
                        if k == 1
                            taylor!(u_inc, Val(1), F, tx_inc, tp_arg; incremental = false)
                        elseif k == 2
                            taylor!(u_inc, Val(2), F, tx_inc, tp_arg; incremental = true)
                        else
                            taylor!(u_inc, Val(3), F, tx_inc, tp_arg; incremental = true)
                        end
                        # Fresh non-incremental oracle on the exact same tx_inc, tp_arg
                        F_ref = InterpretedSystem(F.system)
                        if k == 1
                            taylor!(u_ref, Val(1), F_ref, tx_inc, tp_arg; incremental = false)
                        elseif k == 2
                            taylor!(u_ref, Val(2), F_ref, tx_inc, tp_arg; incremental = false)
                        else
                            taylor!(u_ref, Val(3), F_ref, tx_inc, tp_arg; incremental = false)
                        end
                        @test norm(ComplexF64.(u_inc .- u_ref)) ≤
                            rtol * max(1.0, norm(ComplexF64.(u_ref)))
                        # Exact match (incremental must reproduce non-incremental)
                        if E === ComplexF64
                            @test maximum(abs, u_inc .- u_ref) ≤ 1.0e-14 * max(1.0, maximum(abs, u_ref))
                        end
                    end
                end
            end
        end
    end

    @testset "Static system and SLP analysis" begin
        @var x y z p q
        # Polynomial system: linear in p, quadratic in q (via q^2)
        F_lin = System([p * x^2 + q * y - 1, x * y + z^3, x - z], [x, y, z], [p, q])
        A_lin = ModelKit.analyze_system(F_lin)
        @test A_lin.is_polynomial
        @test A_lin.linear_in_parameters
        @test A_lin.total_degrees == [2, 3, 1]
        @test A_lin.var_degrees == [2 1 0; 1 1 3; 1 0 1]
        @test A_lin.row_vars == [[1, 2], [1, 2, 3], [1, 3]]
        @test A_lin.col_rows == [[1, 2, 3], [1, 2], [2, 3]]

        # Parameter-only nonlinearity still counts as polynomial in x, non-linear in p
        F_pnonlin = System([sin(p) * x^2 + q^2 * y - 1, y - p], [x, y], [p, q])
        A_pn = ModelKit.analyze_system(F_pnonlin)
        @test A_pn.is_polynomial
        @test !A_pn.linear_in_parameters
        @test A_pn.total_degrees == [2, 1]
        @test A_pn.var_degrees == [2 1; 0 1]

        # Non-polynomial in variables (exp(x), 1/y)
        F_nonpoly = System([exp(x) + y - p, 1 / y + x], [x, y], [p])
        A_np = ModelKit.analyze_system(F_nonpoly)
        @test !A_np.is_polynomial
        @test A_np.total_degrees == [-1, -1]
        @test A_np.var_degrees == [-1 1; 1 -1]

        # TapeAnalysis on linear-parameter system with x-only and p-only subexpressions
        F_mix = InterpretedSystem(System([p * x^2 + (p + q) * y, x^3 + y^2 - 1], [x, y], [p, q]))
        seq = F_mix.eval_ComplexF64.sequence
        ta = ModelKit.analyze_sequence(seq)
        tt = ModelKit.TaylorTape{ComplexF64}(seq)
        ta2 = ModelKit.analyze_taylor_tape(tt)
        @test ta.dep_x == ta2.dep_x && ta.dep_p == ta2.dep_p
        @test ta.x_deg == ta2.x_deg && ta.p_deg_linear == ta2.p_deg_linear
        @test ta.x_only_ops > 0 && ta.p_only_ops > 0 && ta.mixed_ops > 0
        # Output 1 depends on both x and p (x-deg 2, linear p-deg 1); output 2 is x-only (x-deg 3, p-deg 0)
        o1, o2 = tt.outputs
        @test ta.dep_x[o1] && ta.dep_p[o1] && ta.x_deg[o1] == 2 && ta.p_deg_linear[o1] == 1
        @test ta.dep_x[o2] && !ta.dep_p[o2] && ta.x_deg[o2] == 3 && ta.p_deg_linear[o2] == 0
    end

    @testset "Batch predictor skips zero Taylor coefficients" begin
        @var x[1:6] p[1:2]
        row = 2x[1] + 3x[2] - x[3] + 5x[4] + 7x[5] - x[6]
        f = System(
            [
                row - p[1], 2x[2] + p[2], x[1] * x[3] + p[1],
                x[5]^3 + x[4]^5, x[2] * p[2], x[3] * x[6] + x[2],
            ], x, p
        )
        V = ModelKit.ComplexVec8
        seq = ModelKit.instruction_sequence(f)
        pred = ModelKit._predictor_tape(seq)
        full = ModelKit.TaylorTape{V}(seq)
        @test length(pred.lin_k1_scalar) < length(full.lin_k1_scalar)
        @test length(pred.lin_k2) < length(full.lin_k2)
        @test length(pred.lin_k3) < length(full.lin_k3)
        rng = Random.Xoshiro(763)
        sample() = ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
        u, v = zeros(V, 6), zeros(V, 6)
        for rep in 1:4
            X = [sample() for _ in 1:3, _ in 1:6]
            p0 = [sample() for _ in 1:2]
            ps = [randn(rng, ComplexF64) for _ in 1:2]
            P = TaylorVector{2}(vcat(permutedims(p0), permutedims(V.(ps))))
            for k in 1:3
                tx = TaylorVector{k}(X)
                ModelKit.execute_linear_predictor_fast!(u, Val(k), pred, tx, p0, ps, (UInt(1), rep), k > 1)
                ModelKit.execute_taylor!(v, Val(k), full, tx, nothing, P; incremental = k > 1)
                # Skipped zero coefficients must be exact zero; lowered high-degree powers
                # (`x^3`, `x^5`) match full series arithmetic to machine precision.
                @test all(
                    i -> all(
                        w -> iszero(ModelKit.lane(v[i], w)) ?
                            ModelKit.lane(u[i], w) == 0 :
                            isapprox(ModelKit.lane(u[i], w), ModelKit.lane(v[i], w); rtol = 1.0e-13, atol = 1.0e-14),
                        1:8
                    ), eachindex(u)
                )
            end
        end
    end

    @testset "Batch predictor keeps lower coefficients for product inputs" begin
        @var x[1:4] p[1:3]
        shared = p[1] * x[1] + p[2] * x[2]
        tail = x[3] * p[3] - x[4] * p[1]
        f = InterpretedSystem(
            System(
                [
                    shared + tail, shared * x[4] + tail,
                    p[1] * x[2] * x[3] * x[4] - shared, p[3] * x[1] - tail,
                ], x, p
            )
        )
        hc = HomotopyContinuation
        V = ModelKit.ComplexVec8
        H = ParameterHomotopy(f, ComplexF64[1, 2, 3], ComplexF64[2, 3, 5])
        W = hc.HCCore.BatchWorkspace(H)
        rng = Random.Xoshiro(762)
        sample() = ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
        ref = TaylorVector{4}(V, 4)
        for _ in 1:3
            X = [sample() for _ in 1:3, _ in 1:4]
            W.tp_lin.data .= [sample() for _ in 1:2, _ in 1:3]
            for (k, tx) in enumerate((W.tx1, W.tx2, W.tx3))
                tx.data .= X[1:k, :]
                hc.HCCore.batch_taylor!(W, H, Val(k), tx; incremental = k > 1)
                # The public tape still returns the complete series on demand.
                taylor!(ref, Val(k), f, tx, W.tp_lin; incremental = k > 1)
                @test isequal(W.u8, ref.data[k + 1, :])
            end
        end
        tape = f.cache.predictor
        @test tape === ModelKit._predictor_tape(f.cache)
        @test tape !== ModelKit.taylor_tape(ModelKit.tapes(f.cache, Vector{V}))
        for (k, pass) in enumerate((tape.lin_k1_mixed, tape.lin_k2, tape.lin_k3))
            n = length(ModelKit._LIN_PASS_SPECS[k])
            @test any(i -> i.code == ModelKit._LIN_DOT, pass)
            @test any(
                i -> i.code <= n || i.code in (
                    ModelKit._LIN_DOT2, ModelKit._LIN_DOT2_ACC,
                    ModelKit._LIN_DOT2_PPAIR, ModelKit._LIN_DOT2_PPAIR_ACC,
                ),
                pass,
            )
        end
    end

    @testset "Incremental Taylor passes on curved polynomial paths" begin
        @var x[1:4] p[1:4]
        f = System(
            [
                (x[1] + p[1])^3 + 3x[2] - p[2], p[2] * x[1] * x[2],
                p[3] * x[1] * x[3] * x[4], (x[2] + p[4])^5,
                x[2] * x[3] + p[2] * x[4], x[1] * x[3] - p[4] * x[2],
                2x[2] + 3x[4] + p[2] * x[4], 4x[1] - p[4] * x[2],
            ], x, p
        )
        seq = ModelKit.instruction_sequence(f)
        @test seq.is_poly_ops
        rng = Random.Xoshiro(764)
        for T in (ComplexF64, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
            tape = ModelKit.TaylorTape{T}(seq)
            u = zeros(T, length(f))
            for _ in 1:2
                X = [sample() for _ in 1:3, _ in 1:4]
                P = TaylorVector{4}([sample() for _ in 1:4, _ in 1:4])
                for k in 1:3
                    tx = TaylorVector{k}(X[1:k, :])
                    ModelKit.execute_taylor!(u, Val(k), tape, tx, nothing, P; incremental = k > 1)
                    # Recompute every coefficient on the original polynomial tape.
                    ref = copy(tape.tape)
                    ModelKit.execute_taylor_tape_poly!(
                        ref, tape.instructions, Val(k), 0,
                        last(seq.constants_range)
                    )
                    @test isequal(tape.tape, ref)
                    @test isequal(u, ref[k + 1, tape.outputs])
                end
            end
        end
    end

    @testset "Linear Taylor products match full series arithmetic" begin
        @var x[1:4] p[1:4]
        sys = System(
            [
                (x[1] + p[1])^3, p[2] * x[1] * x[2],
                p[3] * x[1] * x[3] * x[4], (x[2] + p[4])^5,
            ], x, p
        )
        F, F_ref = InterpretedSystem(sys), InterpretedSystem(sys)
        tt = ModelKit.taylor_tape(F.cache.f64)
        @test tt.sequence.is_poly_ops
        for pass in (tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3)
            for op in (ModelKit.OP_CB, ModelKit.OP_MUL3, ModelKit.OP_MUL4, ModelKit.OP_POW_INT)
                @test any(i -> i.op === op && i.code == ModelKit._LIN_FALLBACK, pass)
            end
        end

        function linear_allocations!(u, order, f, tx, tp, incremental)
            @allocated taylor!(u, order, f, tx, tp; incremental)
        end

        rng = Random.MersenneTwister(732)
        for T in (ComplexF64, ModelKit.ComplexVec8)
            sample() = T === ComplexF64 ? randn(rng, ComplexF64) :
                ModelKit._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), 8))
            X = [sample() for _ in 1:4, _ in 1:4]
            P = [sample() for _ in 1:4, _ in 1:4]
            u, ref = zeros(T, 4), zeros(T, 4)
            # Fill the higher rows before reusing the same tape for a linear parameter path.
            taylor!(u, Val(3), F, TaylorVector{4}(X), TaylorVector{4}(P))
            fill!(view(P, 3:4, :), zero(T))
            for k in 1:3
                tx, tp = TaylorVector{k}(X[1:k, :]), TaylorVector{2}(P[1:2, :])
                # Four rows force the full Taylor interpreter, with x_k set to zero.
                X_ref = zeros(T, 4, 4)
                X_ref[1:k, :] .= X[1:k, :]
                taylor!(ref, Val(k), F_ref, TaylorVector{4}(X_ref), TaylorVector{4}(P))
                taylor!(u, Val(k), F, tx, tp; incremental = k > 1)
                @test isequal(u, ref)
                @test linear_allocations!(u, Val(k), F, tx, tp, false) == 0
                @test isequal(u, ref)
            end
        end
    end

    @testset "TaylorTape linear-p fast path & dirty_high interleaving" begin
        rng = Random.MersenneTwister(2026)
        @var x[1:3] p[1:4]
        poly_eqs = [
            p[1] * x[1] * x[2] + p[2] * x[2] * x[3] - p[3] * x[1]^2 + p[4] * x[3]^3 +
                2 * x[1] * x[2] * x[3] * p[1] + (p[1] + p[2]) * (p[3] - p[4]) - 3,
            (x[1] + x[2] + x[3] + p[1]) / (x[1] + 2) + inv(x[2] + 3) + inv((x[3] + 4)^2) +
                x[1]^5 - x[2] * p[2] - p[3] * p[4],
            x[1]^2 + x[2]^3 - x[3]^2 + x[1] * x[2] - x[2] * x[3],
        ]
        trans_eqs = [
            exp(p[1] * x[1]) + sin(x[2] + p[2]) * cos(x[3]) - p[3],
            log(x[1] + 5) + sqrt(x[2] + 6) - p[4] * x[3]^2,
            x[1] * x[2] - x[3],
        ]
        for eqs in (poly_eqs, trans_eqs)
            F = InterpretedSystem(System(eqs, x, p))
            for (E, rtol) in ((ComplexF64, 1.0e-13), (HomotopyContinuation.ComplexDF64, 1.0e-26), (HomotopyContinuation.ComplexQD, 1.0e-54))
                x0 = E.(randn(rng, ComplexF64, 3) .+ 0.5)
                x1 = E.(randn(rng, ComplexF64, 3) .* 0.1)
                x2 = E.(randn(rng, ComplexF64, 3) .* 0.1)
                p0 = E.(randn(rng, ComplexF64, 4) .+ 1.0)
                p1 = E.(randn(rng, ComplexF64, 4) .* 0.1)

                tx1 = TaylorVector{1}(E, 3); tx1.data[1, :] .= x0
                tx2 = TaylorVector{2}(E, 3); tx2.data[1, :] .= x0; tx2.data[2, :] .= x1
                tx3 = TaylorVector{3}(E, 3); tx3.data[1, :] .= x0; tx3.data[2, :] .= x1; tx3.data[3, :] .= x2
                tp2 = TaylorVector{2}(E, 4); tp2.data[1, :] .= p0; tp2.data[2, :] .= p1

                tx4_1 = TaylorVector{4}(E, 3); tx4_1.data[1, :] .= x0
                tx4_2 = TaylorVector{4}(E, 3); tx4_2.data[1, :] .= x0; tx4_2.data[2, :] .= x1
                tx4_3 = TaylorVector{4}(E, 3); tx4_3.data[1, :] .= x0; tx4_3.data[2, :] .= x1; tx4_3.data[3, :] .= x2
                tp4 = TaylorVector{4}(E, 4); tp4.data[1, :] .= p0; tp4.data[2, :] .= p1

                # Pollute high rows of the same TaylorTape with a curved call first
                tp_curved = TaylorVector{4}(E, 4)
                tp_curved.data[1, :] .= p0; tp_curved.data[2, :] .= p1
                tp_curved.data[3:4, :] .= E.(randn(rng, ComplexF64, 2, 4) .* 0.2)
                u_tmp = zeros(E, 3)
                taylor!(u_tmp, Val(3), F, tx4_3, tp_curved; incremental = false)

                # Now run linear-p incremental sequence on the SAME tape (tests dirty_high reset)
                r1, r2, r3 = zeros(E, 3), zeros(E, 3), zeros(E, 3)
                taylor!(r1, Val(1), F, tx1, tp2; incremental = false)
                taylor!(r2, Val(2), F, tx2, tp2; incremental = true)
                taylor!(r3, Val(3), F, tx3, tp2; incremental = true)

                # Compare against fresh non-incremental full TaylorVector{4} oracle
                F_ref = InterpretedSystem(F.system)
                ref1, ref2, ref3 = zeros(E, 3), zeros(E, 3), zeros(E, 3)
                taylor!(ref1, Val(1), F_ref, tx4_1, tp4; incremental = false)
                taylor!(ref2, Val(2), F_ref, tx4_2, tp4; incremental = false)
                taylor!(ref3, Val(3), F_ref, tx4_3, tp4; incremental = false)

                for (r, ref) in ((r1, ref1), (r2, ref2), (r3, ref3))
                    @test norm(ComplexF64.(r .- ref)) ≤ rtol * max(1.0, norm(ComplexF64.(ref)))
                end

                # Interleave back to curved call on the same tape and verify exact agreement
                u_c1 = zeros(E, 3); u_c2 = zeros(E, 3)
                taylor!(u_c1, Val(3), F, tx4_3, tp_curved; incremental = false)
                taylor!(u_c2, Val(3), F_ref, tx4_3, tp_curved; incremental = false)
                @test norm(ComplexF64.(u_c1 .- u_c2)) ≤ rtol * max(1.0, norm(ComplexF64.(u_c2)))
            end
        end

        # InterpretedSystem linear-p TaylorVector{1/2/3} + TaylorVector{2} with bare variable & constant outputs
        Fi = InterpretedSystem(System([p[1] * x[1]^2 - x[2], x[2], Expression(1) + x[3] - x[3]], x, p))
        x0 = randn(rng, ComplexF64, 3); x1 = randn(rng, ComplexF64, 3); x2 = randn(rng, ComplexF64, 3)
        p0 = randn(rng, ComplexF64, 4); p1 = randn(rng, ComplexF64, 4)
        tx1 = TaylorVector{1}(ComplexF64, 3); tx1.data[1, :] .= x0
        tx2 = TaylorVector{2}(ComplexF64, 3); tx2.data[1, :] .= x0; tx2.data[2, :] .= x1
        tx3 = TaylorVector{3}(ComplexF64, 3); tx3.data[1, :] .= x0; tx3.data[2, :] .= x1; tx3.data[3, :] .= x2
        tp2 = TaylorVector{2}(ComplexF64, 4); tp2.data[1, :] .= p0; tp2.data[2, :] .= p1
        for (K, txk) in ((Val(1), tx1), (Val(2), tx2), (Val(3), tx3))
            ui, uinc = zeros(ComplexF64, 3), zeros(ComplexF64, 3)
            taylor!(ui, K, Fi, txk, tp2; incremental = false)
            taylor!(uinc, K, Fi, txk, tp2; incremental = K != Val(1))
            @test ui ≈ uinc rtol = 1.0e-13
        end
    end

    @testset "Exact multivariate Horner lowering & certification_system parity" begin
        @var x y z p[1:6]
        # Dense expanded cubic with rational constants where Horner factoring strictly saves ops
        eqs = [
            (3 // 5) * p[1] * x^3 + (7 // 11) * p[2] * x^2 * y - (2 // 3) * p[3] * x^2 * z +
                p[4] * x * y^2 + (5 // 7) * p[5] * x * y * z - p[6] * x * z^2 +
                p[1] * y^3 - (1 // 2) * p[2] * y^2 * z + p[3] * y * z^2 - 1,
            p[2] * x^3 - (4 // 9) * p[3] * x^2 * y + p[4] * x^2 * z +
                (1 // 3) * p[5] * x * y^2 + p[6] * x * y * z + p[1] * x * z^2 -
                p[2] * y^2 * z + p[4] * z^3 + 2 // 5,
            p[3] * x^2 * y + p[4] * x^2 * z + p[5] * x * y^2 + p[6] * x * z^2 +
                p[1] * x * y * z - (3 // 4) * y * z + 1 // 7,
        ]
        sys = System(eqs, [x, y, z], p)
        F_int = InterpretedSystem(sys)

        # Raw unfactored IR counts
        ir_raw_ev = ModelKit.intermediate_representation(expressions(sys); output_dim = 3)
        ir_raw_jc = ModelKit.intermediate_representation([expressions(sys); vec(jacobian(sys))]; output_dim = 3)
        @test length(F_int.eval_ComplexF64.sequence) < length(ir_raw_ev)
        @test length(F_int.jac_ComplexF64.sequence) < length(ir_raw_jc)
        # Original symbolic system is untouched
        @test F_int.system == sys

        # Numerical equivalence across InterpretedSystem and raw IR
        rng = Random.MersenneTwister(77)
        xv = randn(rng, ComplexF64, 3)
        pv = randn(rng, ComplexF64, 6)
        u_int, u_raw = zeros(ComplexF64, 3), zeros(ComplexF64, 3)
        J_int, J_raw = zeros(ComplexF64, 3, 3), zeros(ComplexF64, 3, 3)
        evaluate_and_jacobian!(u_int, J_int, F_int, xv, pv)
        seq_raw_jc = ModelKit.instruction_sequence(
            ir_raw_jc;
            variables = Symbol.(variables(sys)), parameters = Symbol.(parameters(sys))
        )
        I_raw_jc = ModelKit.interpreter(
            Vector{ComplexF64}, seq_raw_jc;
            variables = Symbol.(variables(sys)), parameters = Symbol.(parameters(sys))
        )
        ModelKit.execute!(u_raw, J_raw, I_raw_jc, xv, pv)
        @test u_int ≈ u_raw rtol = 1.0e-13
        @test J_int ≈ J_raw rtol = 1.0e-13

        # Exact rational equivalence in certification_system
        Fcert = HomotopyContinuation.ModelKit.certification_system(F_int)
        @test Fcert isa InterpretedSystem
        @test all(
            c -> c isa Union{Integer, Rational, Complex{<:Integer}, Complex{<:Rational}},
            Fcert.eval_ComplexF64.sequence.constants
        )
        @test all(
            c -> c isa Union{Integer, Rational, Complex{<:Integer}, Complex{<:Rational}},
            Fcert.jac_ComplexF64.sequence.constants
        )
        # Exact evaluation in Complex{Rational{BigInt}} matches unfactored symbolic IR bit-for-bit
        xq = Complex{Rational{BigInt}}[1 // 3 + (2 // 5) * im, -3 // 7 + (1 // 4) * im, 5 // 6 - (1 // 3) * im]
        pq = Complex{Rational{BigInt}}[(k // (k + 2)) + ((k - 3) // 5) * im for k in 1:6]
        I_cert_q = ModelKit.interpreter(Vector{Complex{Rational{BigInt}}}, Fcert.eval_ComplexF64)
        seq_raw_ev = ModelKit.instruction_sequence(
            ir_raw_ev;
            variables = Symbol.(variables(sys)), parameters = Symbol.(parameters(sys))
        )
        I_raw_q = ModelKit.interpreter(
            Vector{Complex{Rational{BigInt}}}, seq_raw_ev;
            variables = Symbol.(variables(sys)), parameters = Symbol.(parameters(sys))
        )
        uq_cert = zeros(Complex{Rational{BigInt}}, 3)
        uq_raw = zeros(Complex{Rational{BigInt}}, 3)
        ModelKit.execute!(uq_cert, I_cert_q, xq, pq)
        ModelKit.execute!(uq_raw, I_raw_q, xq, pq)
        @test uq_cert == uq_raw
    end

    @testset "WP-R2: Continuation-t Taylor 3-pass, SIMD ComplexVec8, higher-order t & Acb oracle" begin
        @var tx[1:3] tt tp[1:2]
        # 1. Parameter-free homotopy with linear, quadratic, and transcendental t dependence
        H_nop = Homotopy(
            [
                tt * (tx[1]^3 + tx[2] * tx[3] - 1) + (1 - tt) * (tx[1]^2 - 2 * tx[3] + 3),
                tt^2 * tx[2]^2 + (1 - tt) * tx[1] * tx[3] + sin(tt + 0.2 * tx[1]) - tx[2],
                exp(0.3 * tt) * tx[3] + tx[1] * tx[2] - tt * (tx[3]^2 + 1),
            ], tx, tt
        )
        IH_nop = InterpretedHomotopy(H_nop)

        # Verify 3-pass LinTaylorInstr is actually populated for continuation-t homotopy!
        tt_f64 = ModelKit.taylor_tape(ModelKit.tapes(IH_nop.cache, Vector{ComplexF64}))
        @test length(tt_f64.lin_k1_mixed) > 1
        @test length(tt_f64.lin_k2) > 1
        @test length(tt_f64.lin_k3) > 1

        # 2. Parameterized homotopy (both constant p and Taylor p) + symbolic_det homotopy
        H_par = Homotopy(
            [
                tt * (tp[1] * tx[1]^2 + tx[2] * tx[3]) + (1 - tt) * (tx[1] - tp[2]),
                tt * (tx[2]^3 - tp[2] * tx[1]) + (1 - tt) * (tx[2] + tp[1] * tx[3]),
                tt * (tx[3]^2 + tx[1] * tx[2] - tp[1] * tp[2]) + (1 - tt) * (tx[3] - 1),
            ], tx, tt, tp
        )
        IH_par = InterpretedHomotopy(H_par)

        M5_h = Expression[
            (i == j ? tt * tx[mod1(i, 3)] + (1 - tt) * (i + 1) : Expression(0.2 * (i - j))) +
                0.1 * tt * tx[mod1(i + j, 3)] for i in 1:5, j in 1:5
        ]
        H_det = Homotopy([symbolic_det(M5_h) - 1, tt * tx[1]^2 + tx[2] - 1, tx[3]^2 - tt], tx, tt)
        IH_det = InterpretedHomotopy(H_det)

        # 512-bit Acb Cauchy contour integral oracle for H(x(s), t(s), p(s))
        function acb_taylor_oracle(IH::InterpretedHomotopy, x_mat::Matrix{ComplexF64}, t_coeffs::Tuple, p_mat = nothing; max_k::Int = 3)
            prec = 512
            m_out = size(IH, 1)
            n_v = size(IH, 2)
            kx = size(x_mat, 1)
            X_a = [ModelKit._acb_from_exact(x_mat[r, j], prec) for r in 1:kx, j in 1:n_v]
            t_a = [ModelKit._acb_from_exact(c, prec) for c in t_coeffs]
            P_is_mat = p_mat isa AbstractMatrix
            P_a = if p_mat === nothing
                nothing
            elseif P_is_mat
                [ModelKit._acb_from_exact(p_mat[r, j], prec) for r in axes(p_mat, 1), j in axes(p_mat, 2)]
            else
                pv = Arblib.AcbRefVector(length(p_mat); prec = prec)
                for j in eachindex(p_mat)
                    pv[j] = ModelKit._acb_from_exact(p_mat[j], prec)
                end
                pv
            end
            M_pts = 16
            pi_a = Arblib.const_pi!(Arblib.Arb(prec = prec))
            rad = Arblib.Arb(1; prec = prec)
            Arblib.mul_2exp!(rad, rad, -28)
            xs = Arblib.AcbRefVector(n_v; prec = prec)
            ps = P_is_mat ? Arblib.AcbRefVector(size(p_mat, 2); prec = prec) : P_a
            u_s = Arblib.AcbRefVector(m_out; prec = prec)
            out = [Arblib.Acb(0; prec = prec) for _ in 0:max_k, _ in 1:m_out]
            for m_i in 0:(M_pts - 1)
                θ = (2 * pi_a * m_i) / M_pts
                s = rad * Arblib.Acb(cos(θ), sin(θ); prec = prec)
                for j in 1:n_v
                    acc = X_a[kx, j]
                    for r in (kx - 1):-1:1
                        acc = acc * s + X_a[r, j]
                    end
                    xs[j] = acc
                end
                kt = length(t_a)
                ts = t_a[kt]
                for r in (kt - 1):-1:1
                    ts = ts * s + t_a[r]
                end
                if P_is_mat
                    kp = size(P_a, 1)
                    for j in axes(P_a, 2)
                        acc = P_a[kp, j]
                        for r in (kp - 1):-1:1
                            acc = acc * s + P_a[r, j]
                        end
                        ps[j] = acc
                    end
                end
                evaluate!(u_s, IH, xs, ts, ps; prec = prec)
                for k in 0:max_k
                    θk = (-2 * pi_a * k * m_i) / M_pts
                    phase = Arblib.Acb(cos(θk), sin(θk); prec = prec)
                    for i in 1:m_out
                        out[k + 1, i] += u_s[i] * phase
                    end
                end
            end
            for k in 0:max_k
                scale = Arblib.Acb(M_pts; prec = prec) * rad^k
                for i in 1:m_out
                    out[k + 1, i] /= scale
                end
            end
            out
        end
        function _acb_err_ub(z, ref::Arblib.Acb)
            d = abs(ModelKit._acb_from_exact(z, 512) - ref)
            Float64(Arblib.midref(d)) + Float64(Arblib.radref(d))
        end
        _acb_abs_lb(ref::Arblib.Acb) = max(1.0, Float64(Arblib.midref(abs(ref))))

        x_base = ComplexF64[
            0.4 - 0.2im   -0.3 + 0.5im   0.6 + 0.1im;
            0.15 + 0.1im   0.2 - 0.05im -0.1 + 0.25im;
            -0.05 + 0.03im  0.04 + 0.02im 0.06 - 0.04im;
            0.01 - 0.02im -0.015 + 0.01im 0.02 + 0.01im
        ]
        # Linear chord jet t = (t0, dt) with dt != 1
        t_lin = (ComplexF64(0.65 - 0.15im), ComplexF64(-0.35 + 0.25im))
        # Nonlinear higher-order t jet (t0, t1, t2, t3)
        t_curv = (ComplexF64(0.65 - 0.15im), ComplexF64(-0.35 + 0.25im), ComplexF64(0.12 - 0.08im), ComplexF64(-0.04 + 0.05im))
        p_const = ComplexF64[0.8 - 0.3im, -0.5 + 0.7im]

        # Test ComplexF64, ComplexDF64, ComplexQD (linear chord t AND scalar t AND nonlinear t)
        for (H_sym, IH, p_arg) in (
                (H_nop, IH_nop, nothing),
                (H_par, IH_par, p_const),
                (H_det, IH_det, nothing),
            )
            # Linear chord t = (t0, dt) with incremental Val(1) -> Val(2) -> Val(3)
            # Note: predictor calls pass TaylorVector{K} where x_K = 0!
            ref_k1 = acb_taylor_oracle(IH, x_base[1:1, :], t_lin, p_arg; max_k = 1)
            ref_k2 = acb_taylor_oracle(IH, x_base[1:2, :], t_lin, p_arg; max_k = 2)
            ref_k3 = acb_taylor_oracle(IH, x_base[1:3, :], t_lin, p_arg; max_k = 3)

            for (T, tol) in ((ComplexF64, 1.0e-12), (HomotopyContinuation.ComplexDF64, 1.0e-27), (HomotopyContinuation.ComplexQD, 1.0e-56))
                tx1 = TaylorVector{1}(T.(x_base[1:1, :]))
                tx2 = TaylorVector{2}(T.(x_base[1:2, :]))
                tx3 = TaylorVector{3}(T.(x_base[1:3, :]))
                tT = (T(t_lin[1]), T(t_lin[2]))
                pT = p_arg === nothing ? nothing : T.(p_arg)
                u1 = Vector{T}(undef, 3); u2 = Vector{T}(undef, 3); u3 = Vector{T}(undef, 3)

                function _run_inc(IH_, u1_, u2_, u3_, tx1_, tx2_, tx3_, tT_, pT_)
                    taylor!(u1_, Val(1), IH_, tx1_, tT_, pT_; incremental = false)
                    taylor!(u2_, Val(2), IH_, tx2_, tT_, pT_; incremental = true)
                    taylor!(u3_, Val(3), IH_, tx3_, tT_, pT_; incremental = true)
                    (@allocated taylor!(u1_, Val(1), IH_, tx1_, tT_, pT_; incremental = false)),
                        (@allocated taylor!(u2_, Val(2), IH_, tx2_, tT_, pT_; incremental = true)),
                        (@allocated taylor!(u3_, Val(3), IH_, tx3_, tT_, pT_; incremental = true))
                end
                a1, a2, a3 = _run_inc(IH, u1, u2, u3, tx1, tx2, tx3, tT, pT)
                @test a1 == 0 && a2 == 0 && a3 == 0

                for i in 1:3
                    @test _acb_err_ub(u1[i], ref_k1[2, i]) <= tol * _acb_abs_lb(ref_k1[2, i])
                    @test _acb_err_ub(u2[i], ref_k2[3, i]) <= tol * _acb_abs_lb(ref_k2[3, i])
                    @test _acb_err_ub(u3[i], ref_k3[4, i]) <= tol * _acb_abs_lb(ref_k3[4, i])
                end
            end

            # Nonlinear higher-order t jet (t0, t1, t2, t3) incremental Val(1)->Val(2)->Val(3)
            ref_curv = acb_taylor_oracle(IH, x_base[1:4, :], t_curv, p_arg; max_k = 3)
            tx4 = TaylorVector{4}(x_base)
            u1c = zeros(ComplexF64, 3); u2c = zeros(ComplexF64, 3); u3c = zeros(ComplexF64, 3)
            u3c_dir = zeros(ComplexF64, 3)
            taylor!(u1c, Val(1), IH, tx4, t_curv, p_arg; incremental = false)
            taylor!(u2c, Val(2), IH, tx4, t_curv, p_arg; incremental = true)
            taylor!(u3c, Val(3), IH, tx4, t_curv, p_arg; incremental = true)
            taylor!(u3c_dir, Val(3), IH, tx4, t_curv, p_arg; incremental = false)
            @test norm(u3c - u3c_dir) < 1.0e-13
            @test norm(u1c - ComplexF64.(ref_curv[2, :])) < 1.0e-12 * max(1.0, norm(ComplexF64.(ref_curv[2, :])))
            @test norm(u2c - ComplexF64.(ref_curv[3, :])) < 1.0e-12 * max(1.0, norm(ComplexF64.(ref_curv[3, :])))
            @test norm(u3c - ComplexF64.(ref_curv[4, :])) < 1.0e-12 * max(1.0, norm(ComplexF64.(ref_curv[4, :])))
        end

        # 3. 8-wide SIMD `ComplexVec8` with 8 distinct lanes of (x, t0, dt) on H_nop, H_par, and H_det + 0 B alloc!
        V8 = ModelKit.ComplexVec8
        for (IH, p_arg) in ((IH_nop, nothing), (IH_par, p_const), (IH_det, nothing))
            x_lanes = [x_base .* (1.0 + 0.05 * l * im) .+ 0.03 * l for l in 1:8]
            t0_lanes = [t_lin[1] + 0.04 * l - 0.02im * l for l in 1:8]
            dt_lanes = [t_lin[2] * (0.8 + 0.07 * l) for l in 1:8]
            t0_v8 = V8(ntuple(l -> real(t0_lanes[l]), Val(8)), ntuple(l -> imag(t0_lanes[l]), Val(8)))
            dt_v8 = V8(ntuple(l -> real(dt_lanes[l]), Val(8)), ntuple(l -> imag(dt_lanes[l]), Val(8)))
            t_v8 = (t0_v8, dt_v8)
            p_v8 = p_arg === nothing ? nothing : V8.(p_arg)

            pack_tv(K) = TaylorVector{K}(
                Matrix{V8}(
                    [
                        V8(ntuple(l -> real(x_lanes[l][k, j]), Val(8)), ntuple(l -> imag(x_lanes[l][k, j]), Val(8)))
                            for k in 1:K, j in 1:3
                    ]
                )
            )
            tx1_v8 = pack_tv(1); tx2_v8 = pack_tv(2); tx3_v8 = pack_tv(3)
            u1_v8 = Vector{V8}(undef, 3); u2_v8 = Vector{V8}(undef, 3); u3_v8 = Vector{V8}(undef, 3)

            function _run_v8_inc(IH_, u1_, u2_, u3_, tx1_, tx2_, tx3_, t_, p_)
                taylor!(u1_, Val(1), IH_, tx1_, t_, p_; incremental = false)
                taylor!(u2_, Val(2), IH_, tx2_, t_, p_; incremental = true)
                taylor!(u3_, Val(3), IH_, tx3_, t_, p_; incremental = true)
                (@allocated taylor!(u1_, Val(1), IH_, tx1_, t_, p_; incremental = false)),
                    (@allocated taylor!(u2_, Val(2), IH_, tx2_, t_, p_; incremental = true)),
                    (@allocated taylor!(u3_, Val(3), IH_, tx3_, t_, p_; incremental = true))
            end
            av1, av2, av3 = _run_v8_inc(IH, u1_v8, u2_v8, u3_v8, tx1_v8, tx2_v8, tx3_v8, t_v8, p_v8)
            @test av1 == 0 && av2 == 0 && av3 == 0

            # Compare every lane against scalar ComplexF64!
            u1_s = zeros(ComplexF64, 3); u2_s = zeros(ComplexF64, 3); u3_s = zeros(ComplexF64, 3)
            for l in 1:8
                tl = (t0_lanes[l], dt_lanes[l])
                taylor!(u1_s, Val(1), IH, TaylorVector{1}(x_lanes[l][1:1, :]), tl, p_arg; incremental = false)
                taylor!(u2_s, Val(2), IH, TaylorVector{2}(x_lanes[l][1:2, :]), tl, p_arg; incremental = true)
                taylor!(u3_s, Val(3), IH, TaylorVector{3}(x_lanes[l][1:3, :]), tl, p_arg; incremental = true)
                for i in 1:3
                    @test abs(ModelKit.lane(u1_v8[i], l) - u1_s[i]) < 1.0e-12 * max(1.0, abs(u1_s[i]))
                    @test abs(ModelKit.lane(u2_v8[i], l) - u2_s[i]) < 1.0e-12 * max(1.0, abs(u2_s[i]))
                    @test abs(ModelKit.lane(u3_v8[i], l) - u3_s[i]) < 1.0e-12 * max(1.0, abs(u3_s[i]))
                end
            end
        end
    end

    @testset "Rational is_rat_ops fused eval/jac and 4-row incremental predictor" begin
        rng = MersenneTwister(202609)
        @var x[1:4] p[1:4]
        d1 = x[1] - x[2] + p[1]
        d2 = x[2] - x[3] + p[2]
        d3 = x[3] - x[4] + p[3]
        d4 = x[4] - x[1] + p[4]
        # Exercises shared denominators, 1/d^2 -> sqr(inv(d)), and >= 4 simultaneous inversions (Montgomery batch inv)
        eqs = [
            p[1] / d1 + p[2] / d2 + p[3] / d3 + p[4] / d4 - 1,
            x[1] / d1 - x[2] / d2 + 1 / d1^2 + x[3] / d3,
            x[2] / d2 - x[3] / d3 + 1 / d2^2 + x[4] / d4,
            x[3] / d3 - x[4] / d4 + 1 / d3^2 + 1 / d4^2,
        ]
        F = InterpretedSystem(System(eqs, x, p))
        @test !F.cache.f64.eval.sequence.is_poly_ops
        @test F.cache.f64.eval.sequence.is_rat_ops
        @test F.cache.f64.jac.sequence.is_rat_ops
        @test F.cache.f64.eval.fused !== nothing
        @test F.cache.f64.jac.fused !== nothing

        # 8-wide SIMD eval + jac vs scalar ComplexF64 (including extreme denominator scale in lane 8)
        V8 = ModelKit.ComplexVec8
        xs = [randn(rng, ComplexF64, 4) for _ in 1:8]
        ps = [randn(rng, ComplexF64, 4) for _ in 1:8]
        xs[8] .*= 1.0e-80; ps[8] .*= 1.0e-80 # triggers non-Montgomery safe fallback inside _op_inv4
        x8 = [V8(ntuple(w -> real(xs[w][i]), 8), ntuple(w -> imag(xs[w][i]), 8)) for i in 1:4]
        p8 = [V8(ntuple(w -> real(ps[w][i]), 8), ntuple(w -> imag(ps[w][i]), 8)) for i in 1:4]
        u8 = Vector{V8}(undef, 4); U8 = Matrix{V8}(undef, 4, 4)
        ModelKit.evaluate_and_jacobian!(u8, U8, F, x8, p8)
        u_s = Vector{ComplexF64}(undef, 4); U_s = Matrix{ComplexF64}(undef, 4, 4)
        for w in 1:8
            ModelKit.evaluate_and_jacobian!(u_s, U_s, F, xs[w], ps[w])
            for i in 1:4
                @test abs(ModelKit.lane(u8[i], w) - u_s[i]) <= 1.0e-12 * max(1.0, abs(u_s[i]))
                for j in 1:4
                    @test abs(ModelKit.lane(U8[i, j], w) - U_s[i, j]) <= 1.0e-12 * max(1.0, abs(U_s[i, j]))
                end
            end
        end

        # 4-row incremental linear predictor `execute_linear_predictor_fast!` for rational system
        p_slope = randn(rng, ComplexF64, 4)
        p0_lanes = [randn(rng, ComplexF64, 4) for _ in 1:8]
        x_lanes = [randn(rng, ComplexF64, 3, 4) for _ in 1:8]
        p0_v8 = [V8(ntuple(w -> real(p0_lanes[w][i]), 8), ntuple(w -> imag(p0_lanes[w][i]), 8)) for i in 1:4]
        pack_tv(K) = TaylorVector{K}(
            Matrix{V8}(
                [
                    V8(ntuple(w -> real(x_lanes[w][k, j]), 8), ntuple(w -> imag(x_lanes[w][k, j]), 8))
                        for k in 1:K, j in 1:4
                ]
            )
        )
        tx1, tx2, tx3 = pack_tv(1), pack_tv(2), pack_tv(3)
        ptape = ModelKit._predictor_tape(F.cache)
        u1 = Vector{V8}(undef, 4); u2 = Vector{V8}(undef, 4); u3 = Vector{V8}(undef, 4)
        tag = (UInt(999), 1)
        ModelKit.execute_linear_predictor_fast!(u1, Val(1), ptape, tx1, p0_v8, p_slope, tag, false, 0)
        ModelKit.execute_linear_predictor_fast!(u2, Val(2), ptape, tx2, p0_v8, p_slope, tag, true, 0)
        ModelKit.execute_linear_predictor_fast!(u3, Val(3), ptape, tx3, p0_v8, p_slope, tag, true, 0)
        r1 = zeros(ComplexF64, 4); r2 = zeros(ComplexF64, 4); r3 = zeros(ComplexF64, 4)
        for w in 1:8
            tp_w = TaylorVector{2}(hcat([[p0_lanes[w][j], p_slope[j]] for j in 1:4]...))
            taylor!(r1, Val(1), F, TaylorVector{1}(x_lanes[w][1:1, :]), tp_w; incremental = false)
            taylor!(r2, Val(2), F, TaylorVector{2}(x_lanes[w][1:2, :]), tp_w; incremental = true)
            taylor!(r3, Val(3), F, TaylorVector{3}(x_lanes[w][1:3, :]), tp_w; incremental = true)
            for i in 1:4
                @test abs(ModelKit.lane(u1[i], w) - r1[i]) <= 1.0e-11 * max(1.0, abs(r1[i]))
                @test abs(ModelKit.lane(u2[i], w) - r2[i]) <= 1.0e-11 * max(1.0, abs(r2[i]))
                @test abs(ModelKit.lane(u3[i], w) - r3[i]) <= 1.0e-11 * max(1.0, abs(r3[i]))
            end
        end
    end

    @testset "Parameter quotient with a small derivative" begin
        @var x p e
        F = InterpretedSystem(System([(p - im * e) / (p + im * e) - x], [x], [p, e]))
        V = ModelKit.ComplexVec8
        tape = ModelKit._predictor_tape(F.cache)
        # Compare relative errors. An absolute tolerance would hide cancellation
        # in the second and third derivatives of this nearly constant quotient.
        g = 1.0e-22
        a = ntuple(i -> -exp2(-i), 8)
        p0 = [V(a, ntuple(_ -> 0.0, 8)), V(g)]
        slope = ComplexF64[0.9, 0]
        u = zeros(V, 1)
        for k in 1:3
            tx = TaylorVector{k}(zeros(V, k, 1))
            ModelKit.execute_linear_predictor_fast!(
                u, Val(k), tape, tx, p0, slope,
                (UInt(1), 1), k > 1
            )
            for i in 1:8
                expected = -2im * g * (-slope[1])^k / (a[i] + im * g)^(k + 1)
                @test ModelKit.lane(u[1], i) ≈ expected rtol = 1.0e-13
            end
        end
        # A new step must refresh the quotient even if the slope is unchanged.
        p0[2] = V(2g)
        ModelKit.execute_linear_predictor_fast!(
            u, Val(3), tape,
            TaylorVector{3}(zeros(V, 3, 1)), p0, slope, (UInt(1), 1), false
        )
        for i in 1:8
            expected = -4im * g * (-slope[1])^3 / (a[i] + 2im * g)^4
            @test ModelKit.lane(u[1], i) ≈ expected rtol = 1.0e-13
        end
    end

    @testset "Batch linear predictor multi-step stale-tape regression (pruned specs)" begin
        @var x[1:3] p[1:3]
        # Polynomial system exercising OP_SUB, OP_MULSUB, OP_MUL, OP_ADD, OP_POW_INT
        # across linear-parameter and nonlinear-variable combinations.
        F = InterpretedSystem(
            System(
                [
                    p[1] * x[1]^3 - p[2] * x[1] * x[2] - x[3] + p[3] * x[2]^2,
                    (p[1] - p[2]) * x[2]^2 - x[1] * x[3] + (x[1] - x[2]) * (p[3] - x[3]),
                    p[3] * x[3]^2 - (p[1] * x[2] - p[2] * x[1]) * x[3] - p[1] * p[2],
                ], x, p
            )
        )
        V8 = ModelKit.ComplexVec8
        ptape = ModelKit._predictor_tape(F.cache)
        rng = Random.MersenneTwister(2026)
        u1 = Vector{V8}(undef, 3)
        u2 = Vector{V8}(undef, 3)
        u3 = Vector{V8}(undef, 3)
        r1 = zeros(ComplexF64, 3)
        r2 = zeros(ComplexF64, 3)
        r3 = zeros(ComplexF64, 3)

        p_slope_base = randn(rng, ComplexF64, 3)
        for step in 1:4
            # Keep slope constant on steps 1-2, change on step 3, keep again on step 4.
            p_slope = step <= 2 ? p_slope_base : (step == 3 ? randn(rng, ComplexF64, 3) : p_slope_base)
            p0_lanes = [randn(rng, ComplexF64, 3) for _ in 1:8]
            x_lanes = [randn(rng, ComplexF64, 3, 3) for _ in 1:8]
            p0_v8 = [V8(ntuple(w -> real(p0_lanes[w][i]), 8), ntuple(w -> imag(p0_lanes[w][i]), 8)) for i in 1:3]
            pack_tv(K) = TaylorVector{K}(
                Matrix{V8}(
                    [
                        V8(ntuple(w -> real(x_lanes[w][k, j]), 8), ntuple(w -> imag(x_lanes[w][k, j]), 8))
                            for k in 1:K, j in 1:3
                    ]
                )
            )
            tx1, tx2, tx3 = pack_tv(1), pack_tv(2), pack_tv(3)
            tag = (UInt(42), step <= 2 ? 1 : (step == 3 ? 2 : 1))
            ModelKit.execute_linear_predictor_fast!(u1, Val(1), ptape, tx1, p0_v8, p_slope, tag, false, 0)
            ModelKit.execute_linear_predictor_fast!(u2, Val(2), ptape, tx2, p0_v8, p_slope, tag, true, 0)
            ModelKit.execute_linear_predictor_fast!(u3, Val(3), ptape, tx3, p0_v8, p_slope, tag, true, 0)
            for w in 1:8
                tp_w = TaylorVector{2}(hcat([[p0_lanes[w][j], p_slope[j]] for j in 1:3]...))
                taylor!(r1, Val(1), F, TaylorVector{1}(x_lanes[w][1:1, :]), tp_w; incremental = false)
                taylor!(r2, Val(2), F, TaylorVector{2}(x_lanes[w][1:2, :]), tp_w; incremental = true)
                taylor!(r3, Val(3), F, TaylorVector{3}(x_lanes[w][1:3, :]), tp_w; incremental = true)
                for i in 1:3
                    @test abs(ModelKit.lane(u1[i], w) - r1[i]) <= 1.0e-11 * max(1.0, abs(r1[i]))
                    @test abs(ModelKit.lane(u2[i], w) - r2[i]) <= 1.0e-11 * max(1.0, abs(r2[i]))
                    @test abs(ModelKit.lane(u3[i], w) - r3[i]) <= 1.0e-11 * max(1.0, abs(r3[i]))
                end
            end
        end
    end
end
