@testset "ModelKit - Symbolic" begin
    @testset "SymEngine" begin
        @test Expression(MathConstants.catalan) isa Expression
        @test Expression(MathConstants.e) isa Expression
        @test Expression(MathConstants.pi) isa Expression
        @test Expression(MathConstants.γ) isa Expression
        @test Expression(Float16(2.1)) isa Expression
        @test Expression(Float32(2.1)) isa Expression
        @test Expression(big(2.1)) isa Expression
        @test Expression(Int32(2)) isa Expression
        @test Expression(Int16(2)) isa Expression
        @test Expression(Int128(2)) isa Expression
        @test Expression(2 // 3) isa Expression
        @test convert(BigFloat, Expression(big(2.1))) == big(2.1)
        @test ModelKit.is_number(Expression(2))
        @test ModelKit.to_number(Expression(big(2.1))) isa BigFloat
        @test ModelKit.to_number(Expression(2 // 3)) isa Rational
        @test ModelKit.to_number(Expression(2 // 3)) == 2 // 3
        @test ModelKit.to_number(Expression(2) // Expression(3)) isa Rational
        @test ModelKit.to_number(Expression(2) // Expression(3)) == 2 // 3
        @test ModelKit.to_number(Expression(big(2)^129)) isa BigInt

        @test BigFloat(Expression(big(2.1))) == big(2.1)
        @test Float64(Expression(2)) == 2.0
        @test Rational{Int32}(Expression(2 // 3)) == 2 // 3
        @test UInt(Expression(2)) == UInt(2)

        @test complex(Expression(1), Expression(2)) == Expression(1) + im * 2
        @test complex(Expression(1), 2) == Expression(1) + im * 2
        @test complex(1, Expression(2)) == Expression(1) + im * 2
        @test +Expression(2) == 2
        # @test Expression(HC.DoubleDouble.DoubleF64(2)) == big(2.0)
    end

    @testset "Variables" begin
        @var a b x[1:2] y[1:2, 1:3]

        @test a isa Variable
        @test b isa Variable
        @test x isa Vector{Variable}
        @test length(x) == 2
        @test y isa Matrix{Variable}
        @test size(y) == (2, 3)
        @test join(x, " ") == "x₁ x₂"

        @test reshape(sort(vec(y)), 2, 3) == y
        @var x[9:11]
        @test sort(x) == x

        @var c, d
        @test c isa Variable
        @test d isa Variable
        @test variables(c) == [c]
        @test c === c
        @test c == copy(c)

        let
            c2 = @unique_var c
            @test c != c2
        end

        f = a + b
        @test variables(f) == [a, b]
        @test nvariables(f) == 2
        g = x[1]
        @test variables([f, g]) == [a, b, x[1]]
        @test nvariables([f, g]) == 3
    end

    @testset "Subs" begin
        @var x y w z u
        f = x^2 * (x + y * w)

        @test subs(f, x => z) == z^2 * (z + w * y)
        @test subs([f], x => z) == [z^2 * (z + w * y)]
        @test subs(f, [x, y] => [z^2, z + 2]) == z^4 * (w * (2 + z) + z^2)
        @test subs(f, [x, y] => [z^2, z + 2], w => u) == z^4 * (u * (2 + z) + z^2)
        @test subs(f, x => z^2, y => 3, w => u) == z^4 * (3 * u + z^2)
        @test subs(f, Dict(x => z^2, y => 3, w => u)) == z^4 * (3 * u + z^2)
    end

    @testset "Evaluation" begin
        @var x y w
        f = x^2 * (x + y * w)
        @test evaluate([f, f], [x, y, w] => [2, 3, -5]) == [-52, -52]
        @test [f, 2f]([x, y, w] => [2, 3, -5]) == [-52, -104]
    end

    @testset "Linear Algebra" begin
        @var x[1:2, 1:2]
        @test det(x[1:1, 1:1]) == x[1, 1]
        @test det(x) == -x[2, 1] * x[1, 2] + x[2, 2] * x[1, 1]
        @test det(x') == -x[2, 1] * x[1, 2] + x[2, 2] * x[1, 1]
        @test det(transpose(x)) == -x[2, 1] * x[1, 2] + x[2, 2] * x[1, 1]
        M = Expression[0 0 1; 1 0 x[1, 1]; 0 1 x[2, 1]]
        @test ModelKit.is_number(det(M))
        @test det(M) == one(Expression)
        @test det(transpose(M)) == one(Expression)
        @test det(Expression[0 x[1, 1] 0; 1 2 3; 4 5 6]) == 6x[1, 1]
    end

    @testset "Differentiation" begin
        @var x y

        f = x^2 + y^2
        g = x^3 + y^3

        @test differentiate(f, x) == 2x
        @test differentiate(f, [x, y]) == [2x, 2y]

        @test differentiate([f, g], x) == [2x, 3 * x^2]
        @test differentiate([f, g], [x, y]) == [2x 2y; 3 * x^2 3 * y^2]
    end

    @testset "Expand" begin
        @var x y
        @test expand((x + y)^2) == 2 * x * y + x^2 + y^2
    end

    @testset "to_dict" begin
        @var x y a
        @test ModelKit.to_dict(x^2 + y * x * a + y * x, [x, y]) ==
            Dict([2, 0] => Expression(1), [1, 1] => a + 1)
        @test ModelKit.degree(x * y^5 + y^2, [x, y]) == 6
    end


    @testset "evaluate - Issue #500" begin
        @var a0₀ b₀
        constraints = [
            -0.2 * (-4.2467 * (0.1 + 1.0 * a0₀^2) + 1.0 * b₀^2)
            -0.222 * (-4.49 * (0.5 + 1.0 * a0₀^2) + 1.0 * b₀^2)
        ]

        X = Dict([a0₀, b₀] .=> rand.())

        @test HomotopyContinuation.evaluate(constraints, X) isa Vector{Float64}
    end

    @testset "evaluate - Issue #511" begin
        @var x[1:1]
        F = System(1.0 * x .^ 2; variables = x)
        @test F([2]) isa Vector{Float64}
    end

    @testset "Modeling" begin
        @testset "Bottleneck" begin
            @var x y z
            f = [
                (0.3 * x^2 + 0.5z + 0.3x + 1.2 * y^2 - 1.1)^2 +
                    (0.7 * (y - 0.5x)^2 + y + 1.2 * z^2 - 1)^2 - 0.3,
            ]

            I = let x = [x, y, z]
                n, m = length(x), length(f)
                @unique_var y[1:n] v[1:m] w[1:m]
                J = differentiate(f, x)
                f′ = f(x => y)
                J′ = J(x => y)
                Nx = (x - y) - J' * v
                Ny = (x - y) - J′' * w
                System([f; f′; Nx; Ny], [x; y; v; w])
            end
            @test I isa System
            @test size(I) == (8, 8)
        end

        @testset "Steiner" begin
            @var x[1:2] a[1:5] c[1:6] y[1:2, 1:5]

            #tangential conics
            f = sum([a; 1] .* monomials([x; 1], 2; affine = false))
            ∇ = differentiate(f, x)
            #5 conics
            g = sum(c .* monomials([x; 1], 2; affine = false))
            ∇_2 = differentiate(g, x)
            #the general system
            #f_a_0 is tangent to g_b₀ at x₀
            function Incidence(f, a₀, g, b₀, x₀)
                fᵢ = f(x => x₀, a => a₀)
                ∇ᵢ = ∇(x => x₀, a => a₀)
                Cᵢ = g(x => x₀, c => b₀)
                ∇_Cᵢ = ∇_2(x => x₀, c => b₀)

                [fᵢ; Cᵢ; det([∇ᵢ ∇_Cᵢ])]
            end
            @var v[1:6, 1:5]
            I = vcat(map(i -> Incidence(f, a, g, v[:, i], y[:, i]), 1:5)...)
            F = System(I, [a; vec(y)], vec(v))
            @test size(F) == (15, 15)
        end

        @testset "Reach plane curve" begin
            @var x y
            f = (x^3 - x * y^2 + y + 1)^2 * (x^2 + y^2 - 1) + y^2 - 5
            ∇ = differentiate(f, [x; y]) # the gradient
            H = differentiate(∇, [x; y]) # the Hessian

            g = ∇ ⋅ ∇
            v = [-∇[2]; ∇[1]]
            h = v' * H * v
            dg = differentiate(g, [x; y])
            dh = differentiate(h, [x; y])

            ∇σ = g .* dh - ((3 / 2) * h) .* dg

            F = System([v ⋅ ∇σ; f], [x, y])
            @test size(F) == (2, 2)
        end
    end

    @testset "Horner" begin
        # use fano scheme as test
        n = 4
        s = 1
        @var x[1:n]
        ν = monomials(x, 5; affine = false)
        N = length(ν)
        q₀ = randn(ComplexF64, N - 1)
        @var q[1:(N - 1)]
        F = sum(q[i] * ν[i] for i in 1:(N - 1)) + 1

        @var a[1:(n - 1)] b[1:(n - 1)] t
        L = [a; 1] .* t + [b; 0]

        G = subs(F, x => L)

        FcapL = collect(values(ModelKit.to_dict(expand(G), [t])))

        @test all(FcapL) do f
            g = horner(f)
            expand(g) == f
        end
        @test all(FcapL) do f
            g = horner(f, [a; b])
            expand(g) == f
        end
    end

    @testset "Rand / dense poly" begin
        @var x y
        f, c = dense_poly([x, y], 3)
        @test length(c) == 10
        g = rand_poly(Float64, [x, y], 3)
        @test subs(f, c => coefficients(g, [x, y])) == g
        _, coeffs = exponents_coefficients(g, [x, y]; expanded = true)
        @test subs(f, c => coeffs) == g

        @var x[1:3]
        f, c = dense_poly(x, 3, coeff_name = :c)
        g = x[1]^3 + x[2]^3 + x[3]^3 - 1
        gc = coeffs_as_dense_poly(g, x, 3)
        @test subs(f, c => gc) == g
    end

    @testset "Polynomial to exponents_coefficients and back" begin
        @var x y

        f = x^2 + x * y - 1
        vars = variables(f)
        M, c = exponents_coefficients(f, vars)
        g = poly_from_exponents_coefficients(M, c, vars)
        Mg, cg = exponents_coefficients(g, vars)
        @test c == cg

        f = x^2 + x * y - randn(ComplexF64)
        vars = variables(f)
        M, c = exponents_coefficients(f, vars)
        g = poly_from_exponents_coefficients(M, c, vars)
        @test isa(g, Expression)
    end


    @testset "System" begin
        @var x y a b
        f = [(x + y)^3 + x^2 + x + 5y + 3a, 2 * x^2 + b]
        F = System(f, [x, y], [b, a])
        @test nvariables(F) == 2
        @test nparameters(F) == 2
        @test variables(F) == [x, y]
        @test parameters(F) == [b, a]
        # Earlier calls can change the order of terms in an expression.
        show_F = """
        System of length 2
         2 variables: x, y
         2 parameters: b, a

         $(f[1])
         $(f[2])"""
        @test sprint(show, F) == show_F
        @test degrees(F) == [3, 2]

        F4 = System(f, parameters = [b, a])
        @test variables(F4) == [x, y]

        @var x y a b
        f = Any[(x + y)^3 + x^2 + x + 5y + 3a, 2 * x^2 + b]
        F = System(f, [x, y], [b, a])
        @test F isa System
    end

    @testset "System variables groups + homogeneous" begin
        @var x y z
        f = System(
            [
                (x^2 + y^2 + x * y - 3 * z^2) * (x + 3z),
                (x^2 + y^2 + x * y - 3 * z^2) * (y - x + 2z),
                2x + 5y - 3z,
            ]
        )
        @test is_homogeneous(f)
        multi_degrees(f) == [1 1; 2 0]

        @var x y z v w
        g = System([x * y - 2v * w, x^2 - 4 * v^2], variable_groups = [[x, v], [y, w]])
        @test is_homogeneous(g)
        multi_degrees(g) == [1 1; 2 0]
    end

    @testset "Homotopy" begin
        @var x y z t

        h = [x^2 + y + z + 2t, 4 * x^2 * z^2 * y + 4z - 6x * y * z^2]
        H = Homotopy(h, [x, y, z], t)

        @test nvariables(H) == 3
        @test nparameters(H) == 0
        @test variables(H) == [x, y, z]
        @test parameters(H) == []
        show_H = """
        Homotopy in t of length 2
         3 variables: x, y, z

         y + z + x^2 + 2*t
         4*z + 4*x^2*y*z^2 - 6*x*y*z^2"""

        @test sprint(show, H) == show_H

        H_any = Homotopy(convert(Vector{Any}, h), [x, y, z], t)
        @test H_any isa Homotopy
    end

    @testset "Convert" begin

        @var x

        s = x + 1 - x
        @test convert(Int, s) == 1
        @test convert(Int32, s) == Int32(1)
        @test convert(Int64, s) == Int64(1)
        @test convert(BigInt, s) == BigInt(1)
        @test convert(BigFloat, s) == BigFloat(1)
        @test convert(Float64, s) == Float64(1)
        @test convert(ComplexF64, s) == ComplexF64(1)

        r = x + 1.0 - x
        @test convert(Float64, r) == Float64(1)
        @test convert(ComplexF64, r) == ComplexF64(1)

        u = x + BigFloat(1.0) - x
        @test convert(BigFloat, u) == BigFloat(1.0)

        t = x + (1.0 + 0.0im) - x
        @test convert(ComplexF64, t) == ComplexF64(1)
    end

    @testset "rational functions" begin
        @var x y z
        f = x^2 + y^2 - z # a polynomial
        g = x / (y - 1) + y + z - 1 # a sum of rational expressions
        h = f * g # product form
        @test is_polynomial(f) == true
        @test is_polynomial(g) == false
        @test is_polynomial(h) == false

        P, Q = get_num_den(h)
        @test expand(P) == expand(f * (x + (y - 1) * (y + z - 1)))
        @test Q == -1 + y
    end

    @testset "transcendental functions" begin
        @var x
        F = [
            sin(x)
            cos(x)
            exp(x)
            log(x)
            tan(x)
            asin(x)
            acos(x)
            sinh(x)
            cosh(x)
            tanh(x)
        ]
        dF_symbolic = [
            cos(x)
            -sin(x)
            exp(x)
            1 / x
            1 + tan(x)^2
            1 / sqrt(1 - x^2)
            -1 / sqrt(1 - x^2)
            cosh(x)
            sinh(x)
            1 - tanh(x)^2
        ]
        dF = differentiate(F, x)
        @test expand.(dF - dF_symbolic) == Vector{Expression}(zeros(Int, 10))

        x0 = 0.1
        F0 = evaluate.(F, x => x0)
        F1 = [
            sin(x0)
            cos(x0)
            exp(x0)
            log(x0)
            tan(x0)
            asin(x0)
            acos(x0)
            sinh(x0)
            cosh(x0)
            tanh(x0)
        ]
        @test norm(F0 - F1) < 1.0e-14
    end
end

@testset "Access to the expression graph is type stable" begin
    M = HomotopyContinuation.ModelKit
    # A captured variable that is assigned twice made each access 100 times slower.
    for f in (M._add_terms_in, M._mul_factors_in)
        @test isconcretetype(only(Base.return_types(f, (M.DAGArena, Int32, Int32))))
    end
end

@testset "exact_system and the fast program of the Jacobian" begin
    M = HomotopyContinuation.ModelKit
    @var x y
    F = System([x^3 * y + 2 // 3 * x * y - 1, (x + y)^2 - 5])
    @test M.exact_system(F) === F
    G = System([0.5x^3 * y + (0.1 + 2im) * x * y, (x + 0.3y)^2 - 5])
    E = M.exact_system(G)
    @test E != G && M.exact_system(E) === E
    H = HomotopyContinuation.ModelKit.quick_evaluator(G)
    @test H.system === G && H.certification_system.system == E
    v = randn(ComplexF64, 2)
    for K in (F, G)
        u1, u2 = zeros(ComplexF64, 2), zeros(ComplexF64, 2)
        U1, U2 = zeros(ComplexF64, 2, 2), zeros(ComplexF64, 2, 2)
        M.evaluate_and_jacobian!(u1, U1, InterpretedSystem(K), v)
        M.evaluate_and_jacobian!(u2, U2, HomotopyContinuation.ModelKit.quick_evaluator(K), v)
        @test u1 ≈ u2 && U1 ≈ U2
    end
end

@testset "ModelKit displays and homotopy optimization" begin
    @var x y t a
    plain(obj) = sprint(show, MIME"text/plain"(), obj)
    @test Meta.parse(repr((x^y)^2)) == :((x^y)^2)
    @test Meta.parse(plain((x^y)^t)) == :((x^y)^t)
    @test Meta.parse(repr(1 / (x^y)^2)) == :(1 / (x^y)^2)
    @test repr(x^y) == "x^(y)"

    b = DAGBuilder()
    w = let_var!(b, x + y)
    @test sprint(show, b) == "DAGBuilder with 1 definition"
    @test occursin(string(w, " = "), plain(b))
    H = Homotopy([w^2 + t * a * w], [x, y], t; parameters = [a], defs = b.defs)
    Hopt = optimize(H)
    @test Hopt([1, 2], 0.5, [4]) == H([1, 2], 0.5, [4]) == [15]
    @test first.(definitions(Hopt)) == [w]
    @test !applicable(support_coefficients, H)
    @test !applicable(support_coefficients, 1)
    G = System([w^2 + a * w, w^2 + w], [x, y], [a]; defs = b.defs)
    Gopt = optimize(G)
    @test Gopt([2, 3], [4]) == G([2, 3], [4]) == [45, 30]
    @test first.(definitions(Gopt)) == [w]
    supports, coeffs = support_coefficients(G)
    for (i, row) in enumerate(inline_defs(G))
        @test (supports[i], coeffs[i]) == exponents_coefficients(row, variables(G))
    end

    F = System([x - y, y^2 - 1], [x, y])
    analysis = analyze_system(F)
    @test occursin("2 equations in 2 variables", sprint(show, analysis))
    @test occursin("degrees: [1, 2]", plain(analysis))
    @test occursin("nonpolynomial", plain(analyze_system(System([x / y]))))
    T = tear(F)
    @test occursin("2×2 to 1×1 with 1 elimination", sprint(show, T))
    @test occursin("Equation 1 gives", sprint(show, only(T.eliminations)))
    @test occursin("remaining variables", plain(T))
    M = matroid_circuit_squaring(System([x^2, y^2, x * y], [x, y]))
    @test occursin("from 3 to 2 equations", sprint(show, M))
    @test occursin("basis rows:", plain(M)) && occursin("excess rows:", plain(M))
    E = DirectionalEvaluator(F; max_lanes = 3)
    @test occursin("2 equations in 2 variables with 3 lanes", plain(E))
    @test with_arena() do
        startswith(sprint(show, ModelKit._current_arena()), "Temporary DAGArena")
    end

    seq = interpreter(ComplexF64, F).sequence
    tape = ModelKit.TaylorTape{ComplexF64}(seq; nrows = 5)
    @test occursin("through order 4 for 2 outputs", plain(tape))
    @test occursin("mixed:", plain(ModelKit.analyze_taylor_tape(tape)))
    @test occursin("for 2 outputs", plain(ModelKit.ArcPredictor{ComplexF64}(seq)))
end

@testset "Scratch expression storage grows without invalidating earlier terms" begin
    function exercise_scratch(offset)
        with_arena() do
            @var tmpx tmpy
            a, b = tmpx + tmpy, tmpx * tmpy
            terms = ModelKit._node(a.id).add_terms
            factors = ModelKit._node(b.id).mul_factors
            initial = (copy(terms), copy(factors))
            # Cross the first node chunk and both term pool boundaries.
            n = ModelKit.POOL_CHUNK_SIZE ÷ 2 + 2
            for i in 1:n
                k = i + offset
                tmpx + k * tmpy
                tmpx * tmpy^k
            end
            stats = arena_stats()
            stats.node_chunks > 1 && stats.add_pool_entries > ModelKit.POOL_CHUNK_SIZE &&
                stats.mul_pool_entries > ModelKit.POOL_CHUNK_SIZE || return false
            (terms, factors) == initial || return false
            (ModelKit._node(a.id).add_terms, ModelKit._node(b.id).mul_factors) == initial || return false
            with_arena() do
                evaluate(a + b, tmpx => 2, tmpy => 3) == 11
            end
        end
    end
    before = arena_stats()
    jobs = [Threads.@spawn exercise_scratch(i) for i in 1:2]
    @test all(fetch.(jobs))
    @test arena_stats() == before
end

@testset "Equivalent system rewrites keep the projective chart" begin
    @var x y
    original = System([x^2 - y^2], [x, y])
    c = ComplexF64[0.125, 0.375]
    F = HomotopyContinuation.HCCore.charted_system(original, c)
    rows = copy(expressions(F))
    @test_throws ArgumentError push!(F, y)
    @test_throws ArgumentError append!(F, [x, y])
    @test expressions(F) == rows
    for G in (copy(F), optimize(F), exact_system(F))
        @test G !== F
        @test G([2, 2]) == F([2, 2])
        @test G._chart[].system == original
        @test length(G._chart[].system) + 1 == length(G)
        @test G._chart[].system !== F._chart[].system
        @test G._chart[].coefficients == c
        @test G._chart[].coefficients !== F._chart[].coefficients
    end
end

@testset "ModelKit is self-contained (no parent back-imports)" begin
    M = HomotopyContinuation.ModelKit
    src_dir = joinpath(@__DIR__, "..", "..", "lib", "HomotopyContinuationModelKit", "src")
    mk_files = vcat(
        [joinpath(src_dir, "ModelKit.jl")],
        sort(filter(f -> endswith(f, ".jl"), readdir(joinpath(src_dir, "model_kit"); join = true)))
    )
    for path in mk_files
        for line in eachline(path)
            @test !occursin(r"^\s*(?:import|using)\s+\.\.(?!ModelKit\b)", line)
        end
    end
    @test HomotopyContinuation.is_real === M.is_real
    @test HomotopyContinuation.worker_system === M.worker_system
    @test HomotopyContinuation.ModelKit.certification_system === M.certification_system
    @test HomotopyContinuation.ModelKit.quick_evaluator === M.quick_evaluator
    @test HomotopyContinuation.ModelKit.with_exact_program === M.with_exact_program
    @test HomotopyContinuation.WASM_PROFILE === M.WASM_PROFILE
    @test HomotopyContinuation.WASM_BUILD === M.WASM_BUILD
    @test HomotopyContinuation.EXTENDED_TRACKING === M.EXTENDED_TRACKING
    @test HomotopyContinuation.USE_LAPACK === M.USE_LAPACK
end

@testset "Quality regressions (ambiguities, unbound args, Variable sort!)" begin
    @var x y
    @test (x // (1 + 2im)) == x / Expression(1 + 2im)
    @test ModelKit.input_eltype(()) === Union{}
    @test ModelKit.coefficient_type(Tuple{}) === Tuple{}
    @test ModelKit._normalize_t_jet(()) === ()
    @test ModelKit._taylor_sqrt_tuple(Val(2), (4.0, 1.0, 0.0)) == (2.0, 0.25, -0.015625)

    vs = [Variable(:x, 10), Variable(:x, 2), Variable(:x, 1)]
    @test sort!(copy(vs)) == [Variable(:x, 1), Variable(:x, 2), Variable(:x, 10)]
    @test sort!(copy(vs); by = v -> v.var_id) == sort(vs; by = v -> v.var_id)
    @test sort!(copy(vs); rev = true) == [Variable(:x, 10), Variable(:x, 2), Variable(:x, 1)]

    # LitVal edge cases: typemin(Int64) exponent, overflow subtraction, and pool deduplication
    @test to_number(Expression(2.0 + 1.0im)^typemin(Int64)) == 0.0
    @test to_number(Expression(typemin(Int64)) - Expression(1)) == BigInt(typemin(Int64)) - 1
    n_crat0 = length(ModelKit._BIG_LITERALS.crat64s)
    @test to_number(Expression(1 + im) / Expression(2)) == (1 // 2) + (1 // 2) * im
    n_crat1 = length(ModelKit._BIG_LITERALS.crat64s)
    @test to_number(Expression(1 + im) / Expression(2)) == (1 // 2) + (1 // 2) * im
    @test length(ModelKit._BIG_LITERALS.crat64s) == n_crat1 <= n_crat0 + 1

    # lit_sub routes big literals directly to _lit_sub_big without pushing negated temporaries
    b1 = ModelKit.lit_val(BigInt(10)^30 + 12345)
    b2 = ModelKit.lit_val(BigInt(10)^30 + 67890)
    n_big0 = length(ModelKit._BIG_LITERALS.bigints)
    @test ModelKit.lit_to_num(ModelKit.lit_sub(b1, b2)) == Int64(12345 - 67890)
    @test length(ModelKit._BIG_LITERALS.bigints) == n_big0
    c1 = ModelKit.lit_val((1 // 3) + (2 // 5) * im)
    n_crat2 = length(ModelKit._BIG_LITERALS.crat64s)
    @test ModelKit.lit_to_num(ModelKit.lit_sub(c1, c1)) == Int64(0)
    @test length(ModelKit._BIG_LITERALS.crat64s) == n_crat2

    # Hardcoded constant/opcode table invariants
    for j in 1:24
        @test ModelKit.DDDISK_INV_INT[j] === ModelKit.DDDisk(1 // j)
    end
    @test ModelKit._CDISK_SIXTH === ModelKit.CDisk(1 // 6)
    @test ModelKit._DDDISK_SIXTH === ModelKit.DDDisk(1 // 6)
    @test ModelKit._OP_ARITY == ntuple(i -> ModelKit._OP_SPEC[i][2], length(ModelKit._OP_SPEC))
    @test ModelKit._OP_CALL == ntuple(i -> ModelKit._OP_SPEC[i][3], length(ModelKit._OP_SPEC))
    @test ModelKit._FUSED_OPS[ModelKit._IDX_MMA] ==
        (ModelKit.OP_MULMULADD, ModelKit.OP_STOP, ModelKit.OP_STOP, ModelKit.OP_STOP, ModelKit.OP_STOP)
    @test ModelKit._FUSED_OPS[ModelKit._IDX_MA_MMA] ==
        (ModelKit.OP_MULADD, ModelKit.OP_STOP, ModelKit.OP_STOP, ModelKit.OP_MULMULADD, ModelKit.OP_STOP)
    @test ModelKit._FUSED_OPS[ModelKit._IDX_ADD_MMA_MMA] ==
        (ModelKit.OP_ADD, ModelKit.OP_MULMULADD, ModelKit.OP_MULMULADD, ModelKit.OP_STOP, ModelKit.OP_STOP)
    @test ModelKit._FUSED_OPS[ModelKit._IDX_ADD_MMA] ==
        (ModelKit.OP_ADD, ModelKit.OP_MULMULADD, ModelKit.OP_STOP, ModelKit.OP_STOP, ModelKit.OP_STOP)

    # Incremental TaylorVector{4} populates all rows 1:(K+1) on zero-param InterpretedSystem
    # (both scalar ComplexF64 and SIMD ComplexVec8 via execute_linear_predictor_fast!)
    F_inc = InterpretedSystem(System([x^3 - y + 1, x * y + 2, x + 2y - 1], [x, y]))
    tx1_f = ModelKit.TaylorVector{1, ComplexF64}(ComplexF64[1.2 + 0.1im 0.4 - 0.2im])
    tx2_f = ModelKit.TaylorVector{2, ComplexF64}(ComplexF64[1.2 + 0.1im 0.4 - 0.2im; 0.3 + 0.1im -0.5 + 0.2im])
    u4_ref = ModelKit.TaylorVector{4, ComplexF64}(zeros(ComplexF64, 4, 3))
    u4_inc = ModelKit.TaylorVector{4, ComplexF64}(fill(ComplexF64(999.0, -999.0), 4, 3))
    ModelKit.taylor!(u4_ref, Val(2), F_inc, tx2_f, nothing; incremental = false, assign_highest_order_only = false)
    ModelKit.taylor!(u4_inc, Val(1), F_inc, tx1_f, nothing; incremental = false, assign_highest_order_only = false)
    ModelKit.taylor!(u4_inc, Val(2), F_inc, tx2_f, nothing; incremental = true, assign_highest_order_only = false)
    @test u4_inc.data[1:3, :] == u4_ref.data[1:3, :]

    V8 = ModelKit.ComplexVec8
    X8 = Matrix{V8}(undef, 3, 2)
    for r in 1:3, c in 1:2
        X8[r, c] = V8(
            ntuple(k -> 0.1 * k + 0.3 * r - 0.2 * c, 8),
            ntuple(k -> -0.05 * k + 0.15 * r + 0.1 * c, 8),
        )
    end
    tx1_v = ModelKit.TaylorVector{1, V8}(X8[1:1, :])
    tx2_v = ModelKit.TaylorVector{2, V8}(X8[1:2, :])
    tx3_v = ModelKit.TaylorVector{3, V8}(X8[1:3, :])
    tt_ref = ModelKit.taylor_tape(ModelKit.tapes(F_inc.cache, Vector{V8}))
    u_ref1 = ModelKit.TaylorVector{4, V8}(zeros(V8, 4, 3))
    u_ref2 = ModelKit.TaylorVector{4, V8}(zeros(V8, 4, 3))
    u_ref3 = ModelKit.TaylorVector{4, V8}(zeros(V8, 4, 3))
    ModelKit.execute_taylor!(u_ref1, Val(1), tt_ref, tx1_v, nothing, nothing, false, false)
    ModelKit.execute_taylor!(u_ref2, Val(2), tt_ref, tx2_v, nothing, nothing, false, false)
    ModelKit.execute_taylor!(u_ref3, Val(3), tt_ref, tx3_v, nothing, nothing, false, false)

    u_inc_v = ModelKit.TaylorVector{4, V8}(fill(V8(ComplexF64(999.0, -999.0)), 4, 3))
    cv8_approx(a::V8, b::V8) = all(
        k -> isapprox(a.r[k], b.r[k]; atol = 1.0e-11, rtol = 1.0e-11) &&
            isapprox(a.i[k], b.i[k]; atol = 1.0e-11, rtol = 1.0e-11),
        1:8,
    )
    ModelKit.taylor!(u_inc_v, Val(1), F_inc, tx1_v, nothing, false, false)
    @test all(cv8_approx.(u_inc_v.data[1:2, :], u_ref1.data[1:2, :]))
    ModelKit.taylor!(u_inc_v, Val(2), F_inc, tx2_v, nothing, true, false)
    @test all(cv8_approx.(u_inc_v.data[1:3, :], u_ref2.data[1:3, :]))
    ModelKit.taylor!(u_inc_v, Val(3), F_inc, tx3_v, nothing, true, false)
    @test all(cv8_approx.(u_inc_v.data[1:4, :], u_ref3.data[1:4, :]))
end
