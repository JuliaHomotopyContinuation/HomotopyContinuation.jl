@testset "Solve calls in other v2 files" begin
    # tracker_test.jl
    @testset "Parameter solve with a zero solution" begin
        @var y p
        F = System([y * (p - y)], [y], [p])
        S1 = solve(F; target_parameters = [1 + im], show_progress = false)
        S2 = solve(
            F,
            S1;
            start_parameters = [1 + im],
            target_parameters = [5.0],
            show_progress = false,
        )
        @test nsolutions(S2) == 2
        @test all(is_success, S2)
    end

    # homotopies_test.jl
    @testset "Homotopy with transcendental functions" begin
        @var x[1:10] t
        F = [
            sin(t)
            cos(t)
            exp(t)
            log(t)
            tan(t)
            asin(t)
            acos(t)
            sinh(t)
            cosh(t)
            tanh(t)
        ]
        x0 = evaluate.(F, t => π / 4)

        G = System(x - F, x, [t])
        S = solve(G, x0; start_parameters = [π / 4], target_parameters = [π / 8])
        @test nnonsingular(S) == 1
    end

    # semialgebraic_sets_test.jl
    @polyvar x y
    polynomials = [x^2 - 1, y^2 - 1]
    @test MixedSubdivisions.mixed_volume(polynomials; show_progress = false) == 4
    result = solve(polynomials; compile = false, show_progress = false, seed = UInt32(1234))
    @test length(real_solutions(result)) == 4
end
