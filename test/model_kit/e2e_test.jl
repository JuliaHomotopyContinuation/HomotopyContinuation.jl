include("../test_systems.jl")

function _e2e_acb_vec(v, prec::Int)
    out = Arblib.AcbRefVector(length(v); prec = prec)
    for i in eachindex(v)
        out[i] = ModelKit._acb_from_exact(v[i], prec)
    end
    return out
end

function _e2e_acb_relerr(v, ref; prec::Int = 320)
    num = 0.0
    den = 1.0
    for (vi, ri) in zip(v, ref)
        d = abs(ModelKit._acb_from_exact(vi, prec) - ri)
        num = max(num, Float64(Arblib.midref(d)) + Float64(Arblib.radref(d)))
        ar = abs(ri)
        den = max(den, Float64(Arblib.midref(ar)))
    end
    return num / den
end

function _e2e_acb_taylor_oracle(
        F_or_H,
        X_mat::AbstractMatrix,
        t_coeffs,
        P_arg;
        max_k::Int = 3,
        prec::Int = 512,
    )
    m = size(F_or_H, 1)
    n = size(X_mat, 2)
    kx = size(X_mat, 1)
    X_a = [ModelKit._acb_from_exact(X_mat[r, j], prec) for r in 1:kx, j in 1:n]
    t_a = t_coeffs === nothing ? nothing :
        [ModelKit._acb_from_exact(c, prec) for c in t_coeffs]
    has_p = P_arg !== nothing && !isempty(P_arg)
    P_is_mat = has_p && P_arg isa AbstractMatrix
    P_a = if !has_p
        nothing
    elseif P_is_mat
        [ModelKit._acb_from_exact(P_arg[r, j], prec) for r in axes(P_arg, 1), j in axes(P_arg, 2)]
    else
        _e2e_acb_vec(P_arg, prec)
    end

    M_pts = 16
    pi_a = Arblib.const_pi!(Arblib.Arb(prec = prec))
    rad = Arblib.Arb(1; prec = prec)
    Arblib.mul_2exp!(rad, rad, -30)
    out = [Arblib.Acb(0; prec = prec) for _ in 0:max_k, _ in 1:m]
    xs = Arblib.AcbRefVector(n; prec = prec)
    ps = P_is_mat ? Arblib.AcbRefVector(size(P_arg, 2); prec = prec) : P_a
    u_s = Arblib.AcbRefVector(m; prec = prec)

    for m_i in 0:(M_pts - 1)
        θ = (2 * pi_a * m_i) / M_pts
        s = rad * Arblib.Acb(cos(θ), sin(θ); prec = prec)
        for j in 1:n
            acc = X_a[kx, j]
            for r in (kx - 1):-1:1
                acc = acc * s + X_a[r, j]
            end
            xs[j] = acc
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
        if t_a === nothing
            evaluate!(u_s, F_or_H, xs, ps; prec = prec)
        else
            kt = length(t_a)
            ts = t_a[kt]
            for r in (kt - 1):-1:1
                ts = ts * s + t_a[r]
            end
            evaluate!(u_s, F_or_H, xs, ts, ps; prec = prec)
        end
        for k in 0:max_k
            θk = (-2 * pi_a * k * m_i) / M_pts
            phase = Arblib.Acb(cos(θk), sin(θk); prec = prec)
            for i in 1:m
                out[k + 1, i] += u_s[i] * phase
            end
        end
    end
    for k in 0:max_k
        scale = Arblib.Acb(M_pts; prec = prec) * rad^k
        for i in 1:m
            out[k + 1, i] /= scale
        end
    end
    return out
end

@testset "interpreter: $name" for (name, system) in TEST_SYSTEM_COLLECTION
    @testset "interpreter symbolic" begin
        # skip bacillus since it has fp constants
        if name !== "bacillus"
            F = ModelKit.interpreter(Expression, system)

            u = Vector{Any}(randn(ComplexF64, length(system)))
            U = Matrix{Any}(randn(ComplexF64, length(system), nvariables(system)))
            x = variables(system)
            p = parameters(system)

            ModelKit.execute!(u, F, x, p)
            @test sum(expand.(u - system.expressions)) == 0
        end
    end

    @testset "$mode [ComplexF64]" for mode in [InterpretedSystem]
        F = mode(system)
        jf = System(
            vec(jacobian(system));
            variables = variables(system),
            parameters = parameters(system),
        )

        u = randn(ComplexF64, length(system))
        U = randn(ComplexF64, length(system), nvariables(system))
        x = randn(ComplexF64, nvariables(system))
        p = randn(ComplexF64, nparameters(system))

        J(x, p) = begin
            M = jf(x, p)
            ComplexF64.(
                map(M) do m
                    if m isa Expression
                        ModelKit.to_number(expand(m))
                    else
                        m
                    end
                end
            )
        end
        evaluate!(u, F, x, p)
        @test u ≈ system(x, p) rtol = 1.0e-12

        u .= 0
        evaluate_and_jacobian!(u, U, F, x, p)
        @test u ≈ system(x, p) rtol = 1.0e-12
        @test vec(U) ≈ J(x, p) rtol = 1.0e-12

        U .= 0
        jacobian!(U, F, x, p)
        @test vec(U) ≈ J(x, p) rtol = 1.0e-12
    end

    @testset "$mode evaluate [ComplexDF64]" for mode in [InterpretedSystem]
        F = mode(system)

        u = zeros(ComplexDF64, length(system))
        x = ComplexDF64.(randn(ComplexF64, nvariables(system)))
        p = randn(ComplexF64, nparameters(system))

        evaluate!(u, F, x, p)
        @test u ≈ system(x, p) rtol = 1.0e-12
    end

    @testset "interpreted jacobian [ComplexDF64] matches Acb" begin
        # The interpreter must run the Jacobian tape in double-double; a ComplexF64
        # fallback differs at ~1e-16.
        x = ComplexDF64.(randn(ComplexF64, nvariables(system)))
        p = ComplexDF64.(randn(ComplexF64, nparameters(system)))
        m, n = length(system), nvariables(system)
        F = InterpretedSystem(system)
        u₁, U₁ = zeros(ComplexDF64, m), zeros(ComplexDF64, m, n)
        u₂, U₂ = Arblib.AcbRefVector(m; prec = 256), Arblib.AcbRefMatrix(m, n; prec = 256)
        evaluate_and_jacobian!(u₁, U₁, F, x, p)
        evaluate_and_jacobian!(
            u₂, U₂, F, _e2e_acb_vec(x, 256),
            isempty(p) ? nothing : _e2e_acb_vec(p, 256); prec = 256
        )
        @test _e2e_acb_relerr(U₁, U₂; prec = 256) < 1.0e-26
        @test _e2e_acb_relerr(u₁, u₂; prec = 256) < 1.0e-26
    end

    @testset "$mode taylor order $K [ComplexF64]" for mode in [InterpretedSystem],
            K in 1:3

        F = mode(system)

        u = TaylorVector{K + 1}(ComplexF64, length(system))
        v = zeros(ComplexF64, length(system))
        x = TaylorVector{K}(randn(ComplexF64, K, nvariables(system)))
        p = randn(ComplexF64, nparameters(system))

        taylor!(u, Val(K), F, x, p)
        @var λ
        tx = [sum(xi .* λ .^ (0:(length(xi) - 1))) for xi in eachcol(x.data)]
        for k in 0:K
            true_value =
                (differentiate(Expression.(system(tx, p)), λ, k)).(λ => 0) / factorial(k)
            @test vectors(u)[k + 1] ≈ true_value rtol = 1.0e-12
            if k > 0
                v .= 0
                taylor!(v, Val(k), F, x, p)
                @test v ≈ true_value rtol = 1.0e-12
            end
        end

    end

    @testset "interpreted incremental taylor [ComplexF64]" begin
        # Predictor pattern: order K adds x_{K-1}, which was zero in the order K-1 call.
        F = InterpretedSystem(system)
        n, m = nvariables(system), length(system)
        X = randn(ComplexF64, 3, n)
        p = TaylorVector{2}(randn(ComplexF64, 2, nparameters(system)))
        u, v = zeros(ComplexF64, m), zeros(ComplexF64, m)
        taylor!(u, Val(1), F, X[1, :], p)
        taylor!(v, Val(1), InterpretedSystem(system), X[1, :], p)
        @test u ≈ v rtol = 1.0e-12
        for K in 2:3
            x = TaylorVector{K}(X[1:K, :])
            taylor!(u, Val(K), F, x, p; incremental = true)
            taylor!(v, Val(K), InterpretedSystem(system), x, p)
            @test u ≈ v rtol = 1.0e-12
        end
    end

    @testset "interpreted [$E] against Acb" for (E, tol) in
        ((ComplexDF64, 1.0e-28), (HomotopyContinuation.ComplexQD, 1.0e-58))
        # Inputs with digits below Float64 resolution: a tape of lower precision than E
        # loses them. The reference runs the AcbRefVector tape at 320/512-bit precision.
        r(k...) = E.(randn(ComplexF64, k...)) .+ E.(randn(ComplexF64, k...)) .* 1.0e-20 .+
            E.(randn(ComplexF64, k...)) .* 1.0e-40
        m, n, np = length(system), nvariables(system), nparameters(system)
        x, p = r(n), r(np)
        F = InterpretedSystem(system)

        uA, UA = Arblib.AcbRefVector(m; prec = 320), Arblib.AcbRefMatrix(m, n; prec = 320)
        xa = _e2e_acb_vec(x, 320)
        pa = isempty(p) ? nothing : _e2e_acb_vec(p, 320)
        evaluate_and_jacobian!(uA, UA, F, xa, pa; prec = 320)
        u, U = zeros(E, m), zeros(E, m, n)
        evaluate!(u, F, x, p)
        @test _e2e_acb_relerr(u, uA) < tol
        u .= 0
        evaluate_and_jacobian!(u, U, F, x, p)
        @test _e2e_acb_relerr(u, uA) < tol
        @test _e2e_acb_relerr(U, UA) < tol
        U .= 0
        jacobian!(U, F, x, p)
        @test _e2e_acb_relerr(U, UA) < tol

        # Taylor series: full series, and the predictor pattern (orders 1, 2, 3 at the
        # same point, incremental, parameters as a series)
        X, P = r(4, n), r(4, np)
        for K in 1:3
            tu = TaylorVector{K + 1}(E, m)
            taylor!(tu, Val(K), F, TaylorVector{K}(X[1:K, :]), p)
            tuA = _e2e_acb_taylor_oracle(F, X[1:K, :], nothing, p; max_k = K)
            @test _e2e_acb_relerr(tu.data, tuA; prec = 512) < tol
        end
        XX = zeros(E, 4, n)
        XX[1, :] = X[1, :]
        for K in 1:3
            taylor!(
                u, Val(K), F, TaylorVector{4}(XX), TaylorVector{4}(P);
                incremental = K > 1
            )
            tuA = _e2e_acb_taylor_oracle(F, XX, nothing, P; max_k = K)
            @test _e2e_acb_relerr(u, tuA[K + 1, :]; prec = 512) < tol
            XX[K + 1, :] = X[K + 1, :]
        end
    end

    @testset "interpreted system [acb]" begin
        F = InterpretedSystem(system)
        jf = System(
            vec(jacobian(system));
            variables = variables(system),
            parameters = parameters(system),
        )

        u = Arblib.AcbRefVector(length(system))
        U = Arblib.AcbRefMatrix(length(system), nvariables(system))
        x = randn(ComplexF64, nvariables(system))
        p = randn(ComplexF64, nparameters(system))
        acb_x = Arblib.AcbRefVector(x)
        acb_p = isempty(p) ? Arblib.AcbRefVector(0) : Arblib.AcbRefVector(p)

        J(x, p) = begin
            M = jf(x, p)
            ComplexF64.(
                map(M) do m
                    if m isa Expression
                        ModelKit.to_number(expand(m))
                    else
                        m
                    end
                end
            )
        end
        evaluate!(u, F, acb_x, acb_p)
        @test ComplexF64.(u) ≈ system(x, p) rtol = 1.0e-12

        ModelKit.zero!(u)
        evaluate_and_jacobian!(u, U, F, acb_x, acb_p)
        @test ComplexF64.(u) ≈ system(x, p) rtol = 1.0e-12
        @test ComplexF64.(vec(U)) ≈ J(x, p) rtol = 1.0e-12

        ModelKit.zero!(U)
        jacobian!(U, F, acb_x, acb_p)
        @test ComplexF64.(vec(U)) ≈ J(x, p) rtol = 1.0e-12
    end

    @testset "$mode [ComplexF64]" for mode in [InterpretedHomotopy]
        @var __t__
        h = Homotopy(
            (1 - __t__) .* system.expressions + __t__^2 .* system.expressions,
            variables(system),
            __t__,
            parameters(system),
        )
        H = mode(h)
        jf = System(
            vec(jacobian(system));
            variables = variables(system),
            parameters = parameters(system),
        )

        u = randn(ComplexF64, length(system))
        U = randn(ComplexF64, length(system), nvariables(system))
        x = randn(ComplexF64, nvariables(system))
        t = randn(ComplexF64)
        p = randn(ComplexF64, nparameters(system))

        J(x, p) = begin
            M = jf(x, p)
            j = ComplexF64.(
                map(M) do m
                    if m isa Expression
                        ModelKit.to_number(expand(m))
                    else
                        m
                    end
                end
            )
            (1 - t) .* j + t^2 .* j
        end
        evaluate!(u, H, x, t, p)
        @test u ≈ (1 - t) .* system(x, p) + t^2 .* system(x, p) rtol = 1.0e-12

        u .= 0
        evaluate_and_jacobian!(u, U, H, x, t, p)
        @test u ≈ (1 - t) .* system(x, p) + t^2 .* system(x, p) rtol = 1.0e-12
        @test vec(U) ≈ J(x, p) rtol = 1.0e-12

        U .= 0
        jacobian!(U, H, x, t, p)
        @test vec(U) ≈ J(x, p) rtol = 1.0e-12
    end

    @testset "$mode evaluate [ComplexDF64]" for mode in [InterpretedHomotopy]
        @var __t__
        h = Homotopy(
            (1 - __t__) .* system.expressions + __t__^2 .* system.expressions,
            variables(system),
            __t__,
            parameters(system),
        )
        H = mode(h)


        u = zeros(ComplexDF64, length(system))
        x = ComplexDF64.(randn(ComplexF64, nvariables(system)))
        t = randn(ComplexF64)
        p = randn(ComplexF64, nparameters(system))
        evaluate!(u, H, x, t, p)
        @test u ≈ (1 - t) .* system(x, p) + t^2 .* system(x, p) rtol = 1.0e-12
    end

    @testset "InterpretedHomotopy [$E] against Acb" for (E, tol) in
        ((ComplexDF64, 1.0e-28), (HomotopyContinuation.ComplexQD, 1.0e-58))
        @var __t__
        H = InterpretedHomotopy(
            Homotopy(
                (1 - __t__) .* system.expressions + __t__^2 .* system.expressions,
                variables(system),
                __t__,
                parameters(system),
            )
        )
        r(k...) = E.(randn(ComplexF64, k...)) .+ E.(randn(ComplexF64, k...)) .* 1.0e-20 .+
            E.(randn(ComplexF64, k...)) .* 1.0e-40
        m, n, np = length(system), nvariables(system), nparameters(system)
        x, p, t = r(n), r(np), r(1)[1]

        uA, UA = Arblib.AcbRefVector(m; prec = 320), Arblib.AcbRefMatrix(m, n; prec = 320)
        xa = _e2e_acb_vec(x, 320)
        ta = ModelKit._acb_from_exact(t, 320)
        pa = isempty(p) ? nothing : _e2e_acb_vec(p, 320)
        evaluate_and_jacobian!(uA, UA, H, xa, ta, pa; prec = 320)
        u, U = zeros(E, m), zeros(E, m, n)
        evaluate!(u, H, x, t, p)
        @test _e2e_acb_relerr(u, uA) < tol
        evaluate_and_jacobian!(u, U, H, x, t, p)
        @test _e2e_acb_relerr(u, uA) < tol
        @test _e2e_acb_relerr(U, UA) < tol
        U .= 0
        jacobian!(U, H, x, t, p)
        @test _e2e_acb_relerr(U, UA) < tol

        X = r(3, n)
        for K in 1:3
            tu = TaylorVector{K + 1}(E, m)
            taylor!(tu, Val(K), H, TaylorVector{K}(X[1:K, :]), t, p)
            tuA = _e2e_acb_taylor_oracle(H, X[1:K, :], (t, one(t)), p; max_k = K)
            @test _e2e_acb_relerr(tu.data, tuA; prec = 512) < tol
        end
    end

    @testset "$mode taylor order $K [ComplexF64]" for mode in [InterpretedHomotopy],
            K in 1:3

        @var __t__
        h = Homotopy(
            (1 - __t__) .* system.expressions + __t__^2 .* system.expressions,
            variables(system),
            __t__,
            parameters(system),
        )

        F = mode(h)

        u = TaylorVector{K + 1}(ComplexF64, length(h))
        v = zeros(ComplexF64, length(h))
        x = TaylorVector{K}(randn(ComplexF64, K, nvariables(h)))
        t = randn(ComplexF64)
        p = randn(ComplexF64, nparameters(h))

        taylor!(u, Val(K), F, x, t, p)
        @var λ
        tx = [sum(xi .* λ .^ (0:(length(xi) - 1))) for xi in eachcol(x.data)]
        for k in 0:K
            true_value =
                (differentiate(Expression.(h(tx, t + λ, p)), λ, k)).(λ => 0) / factorial(k)
            @test vectors(u)[k + 1] ≈ true_value rtol = 1.0e-12
            if k > 0
                v .= 0
                taylor!(v, Val(k), F, x, t, p)
                @test v ≈ true_value rtol = 1.0e-12
            end
        end

    end
end

@testset "variables named like Euler's constant" begin
    @var e E
    F = System([e^2 + E^3, exp(e)], [e, E])
    for G in (InterpretedSystem(F),)
        u = zeros(ComplexF64, 2)
        evaluate!(u, G, ComplexF64[3, 2])
        @test u ≈ [17, exp(3)]
    end
end

@testset "elementary functions, interpreted [$E] against Acb" for (E, tol) in
    ((ComplexDF64, 1.0e-28), (HomotopyContinuation.ComplexQD, 1.0e-58))
    # Every transcendental op (and its derivatives in the Jacobian and Taylor tapes) in the
    # precision of the input; the reference runs the AcbRefVector tape at 320/512-bit precision.
    @var x y a b
    system = System(
        [
            sin(x) * exp(y) + log(x + a) + asin(x / 3) + sqrt(y + b) - x^2.5,
            cos(x * y) + tan(y) / (1 + a) + sinh(x) - cosh(y) * tanh(x) + acos(y / 4) +
                (x + b)^(1 / 3),
        ];
        variables = [x, y], parameters = [a, b]
    )
    r(k...) = E.(0.5 .* randn(ComplexF64, k...)) .+ E.(randn(ComplexF64, k...)) .* 1.0e-20 .+
        E.(randn(ComplexF64, k...)) .* 1.0e-40
    F = InterpretedSystem(system)
    for _ in 1:3
        xv, p = r(2) .+ E(0.4), r(2) .+ E(1)
        uA, UA = Arblib.AcbRefVector(2; prec = 320), Arblib.AcbRefMatrix(2, 2; prec = 320)
        evaluate_and_jacobian!(uA, UA, F, _e2e_acb_vec(xv, 320), _e2e_acb_vec(p, 320); prec = 320)
        u, U = zeros(E, 2), zeros(E, 2, 2)
        evaluate_and_jacobian!(u, U, F, xv, p)
        @test _e2e_acb_relerr(u, uA) < tol
        @test _e2e_acb_relerr(U, UA) < tol

        X, P = r(4, 2) .+ [E(0.4) E(0.4); 0 0; 0 0; 0 0], r(4, 2) .+ [E(1) E(1); 0 0; 0 0; 0 0]
        XX = zeros(E, 4, 2)
        XX[1, :] = X[1, :]
        for K in 1:3
            taylor!(u, Val(K), F, TaylorVector{4}(XX), TaylorVector{4}(P); incremental = K > 1)
            tuA = _e2e_acb_taylor_oracle(F, XX, nothing, P; max_k = K)
            @test _e2e_acb_relerr(u, tuA[K + 1, :]; prec = 512) < tol
            XX[K + 1, :] = X[K + 1, :]
        end
    end
end
