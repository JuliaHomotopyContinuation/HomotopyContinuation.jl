# Run the same calls with both the v2.24.1 and v3 projects. The v2 compiled
# backends have no v3 counterpart. Both versions use the interpreted API here.
module PublicModelKitComparison

import HomotopyContinuation
using HomotopyContinuation.ModelKit
using Test

@testset "Public ModelKit calls" begin
    @var x y a t
    vars = [x, y]
    f = x^2 + 3x * y - 1
    @testset "Variables, expressions and substitution" begin
        @var z[1:2, 1:3]
        @test size(z) == (2, 3)
        @test x == Variable(:x)
        @test z[2, 3] == Variable(:z, 2, 3)
        @unique_var fresh
        @test fresh isa Variable && fresh != Variable(:fresh)
        @test f isa Expression
        @test ModelKit.to_number(Expression(3)) == 3
        @test variables(f) == vars
        @test nvariables(f) == 2
        @test subs(f, y => a) == x^2 + 3x * a - 1
        @test subs(f, vars => [y, a]) == y^2 + 3y * a - 1
        @test evaluate(f, x => 2, y => 3) == 21
        @test evaluate([f, x + y], vars => [2, 3]) == [21, 5]
        dest = zeros(2)
        evaluate!(dest, [f, x + y], vars => [2, 3])
        @test dest == [21, 5]
        @test expand((x + y)^2) == x^2 + 2x * y + y^2
        @test differentiate(f, x) == 2x + 3y
        @test differentiate(f, vars) == [2x + 3y, 3x]
        @test differentiate(f, x, 2) == 2
        @test differentiate([f, x * y], vars) == [2x + 3y 3x; y x]
        @test is_polynomial(f)
        @test !is_polynomial(f / y)
        num, den = get_num_den(f / y)
        @test expand(num * y - den * f) == 0
    end

    @testset "Polynomials" begin
        @test degree(f, vars) == 2
        @test degrees([f, x * y^2], vars) == [2, 3]
        @test to_dict(f, vars) == Dict([2, 0] => 1, [1, 1] => 3, [0, 0] => -1)
        @test length(monomials(vars, 2)) == 6
        @test length(monomials(vars, 2; affine = false)) == 3
        @test expand(horner(f, vars)) == f
        M, c = exponents_coefficients(f, vars)
        @test size(M) == (2, 3)
        @test c == coefficients(f, vars)
        @test poly_from_exponents_coefficients(M, c, vars) == f
        template, coeffs = dense_poly(vars, 2; coeff_name = :c)
        @test length(coeffs) == 6
        @test subs(template, coeffs => coeffs_as_dense_poly(f, vars, 2)) == f
        random_poly = rand_poly(Float64, vars, 2)
        @test subs(template, coeffs => coefficients(random_poly, vars)) == random_poly
        supports, cs = support_coefficients(System([f, x * y], vars))
        @test supports[1] == M && cs[1] == c
        @test poly_from_exponents_coefficients(supports[2], cs[2], vars) == x * y
    end

    rows = [x^2 + a * y, x * y - a]
    F = System(rows, vars, [a])
    H = Homotopy([rows[1] - t, rows[2] + t * x], vars, t; parameters = [a])
    point, params = ComplexF64[2, 3], ComplexF64[5]
    τ = 0.5
    @testset "Systems and homotopies" begin
        for model in (F, H)
            @test size(model) == (2, 2)
            @test variables(model) == vars && nvariables(model) == 2
            @test parameters(model) == [a] && nparameters(model) == 1
            @test length(expressions(model)) == 2
        end
        @test expressions(F) == rows
        @test evaluate(F, point, params) == F(point, params) == [19, 1]
        @test evaluate(H, point, τ, params) == H(point, τ, params) == [18.5, 2]
        @test jacobian(F) == [2x a; y x]
        @test jacobian(F, point, params) == [4 5; 3 2]
        @test optimize(F)(point, params) == F(point, params)
        @test optimize(H)(point, τ, params) == H(point, τ, params)
        @test degrees(F) == [2, 2]
        @var u v
        groups = [[x, u], [y, v]]
        G = System([x * y - u * v, x^2 + u^2]; variable_groups = groups)
        @test variable_groups(G) == groups
        @test is_homogeneous(G)
        @test multi_degrees(G) == [1 2; 1 0]
        @test is_real(InterpretedSystem(G))
    end

    S, B = InterpretedSystem(F), InterpretedHomotopy(H)
    @testset "Displays" begin
        @test sprint(show, x) == "x"
        @test occursin("x", sprint(show, f))
        @test startswith(sprint(show, F), "System of length 2")
        @test startswith(sprint(show, H), "Homotopy in t of length 2")
        @test sprint(show, S) == "Interpreted: " * sprint(show, F)
        @test sprint(show, B) == "Interpreted: " * sprint(show, H)
        @test occursin("instructions", sprint(show, interpreter(ComplexF64, F)))
        @test sprint(show, TruncatedTaylorSeries([1, 2])) == "(1, 2)"
    end
    @testset "Evaluation and Jacobian matrices" begin
        @test S isa AbstractSystem
        @test B isa AbstractHomotopy
        @test interpreter(ComplexF64, F) isa Interpreter
        @test interpreter(ComplexF64, H) isa Interpreter
        for (model, args, expected_value, expected_jac) in (
                (S, (point, params), [19, 1], [4 5; 3 2]),
                (B, (point, τ, params), [18.5, 2], [4 5; 3.5 2]),
            )
            @test model(args...) ≈ expected_value
            @test evaluate(model, args...) ≈ expected_value
            @test jacobian(model, args...) ≈ expected_jac
            value, J = zeros(ComplexF64, 2), zeros(ComplexF64, 2, 2)
            evaluate!(value, model, args...)
            @test value ≈ expected_value
            jacobian!(J, model, args...)
            @test J ≈ expected_jac
            fill!(value, 0)
            fill!(J, 0)
            evaluate_and_jacobian!(value, J, model, args...)
            @test value ≈ expected_value
            @test J ≈ expected_jac
        end
    end

    @testset "Taylor coefficients" begin
        tx = TaylorVector{2}(ComplexF64[2 3; 1 -1])
        @test tx[1] == TruncatedTaylorSeries(ComplexF64[2, 1])
        @test tx[2][0] == 3 && tx[2][1] == -1
        @test vectors(tx)[1] == point
        # Substitute x = 2 + ε, y = 3 - ε and t = τ + ε.
        for (model, args, expected) in (
                (S, (tx, params), [19 1; -1 1; 1 -1]),
                (B, (tx, τ, params), [18.5 2; -2 3.5; 1 0]),
            )
            out = TaylorVector{3}(ComplexF64, 2)
            taylor!(out, Val(2), model, args...)
            for k in 1:3
                @test vectors(out)[k] ≈ expected[k, :]
            end
        end
    end
end
end
