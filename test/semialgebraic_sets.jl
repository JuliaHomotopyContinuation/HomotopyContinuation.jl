# Optional extension test. Run in an environment with these two packages and HomotopyContinuation.
using SemialgebraicSets, DynamicPolynomials, HomotopyContinuation, Test

@testset "SemialgebraicSets solver" begin
    @polyvar a b
    legacy = HomotopyContinuation.SemialgebraicSetsHCSolver(real_atol = 1.0e-8, real_rtol = 1.0e-9)
    @test occursin("SemialgebraicSetsHCSolver", repr(legacy))
    @test sort(collect(@set a^2 == 4 legacy); by = first) ≈ [[-2.0], [2.0]]
    algo = HomotopyContinuation.semialgebraic_solver(; seed = 17, progress = false)
    V = @set a^2 == 4 && b == 1 algo
    @test size(HomotopyContinuation.System(V)) == (2, 2)
    @test sort(collect(V); by = first) ≈ [[-2.0, 1.0], [2.0, 1.0]]
    @test isempty(collect(@set a^2 == -1 algo))
    @test isnothing(SemialgebraicSets.solve((@set a * b == 1 algo), algo))
end

@testset "SemialgebraicSets v2 solve and display" begin
    HC = HomotopyContinuation
    ext = Base.get_extension(HC, :HomotopyContinuationSemialgebraicSetsExt)
    @polyvar x y
    solver = SemialgebraicSetsHCSolver(; compile = false)
    V = @set x^2 == 1 && y^2 == 2 solver
    S = sort!(map(s -> round.(s, digits = 2), collect(V)))
    @test S == [[-1.0, -1.41], [-1.0, 1.41], [1.0, -1.41], [1.0, 1.41]]

    @testset "ε=$ε atol=$atol" for (ε, atol) in
        ((1.0e-5, 1.0e-4), (1.0e-4, 1.0e-3), (1.0e-3, 1.0e-2), (1.0e-2, 1.0e-1))
        options = (; excess_residual_tol = atol, real_atol = atol, compile = false)
        @test sprint(show, SemialgebraicSetsHCSolver(; options...)) ==
            "SemialgebraicSetsHCSolver(; excess_residual_tol = $atol, real_atol = $atol, real_rtol = 0.0, compile = false)"

        # Fix the random square combination of the three perturbed equations.
        solver = SemialgebraicSetsHCSolver(; options..., seed = 17)
        o = 1 + ε
        V = SemialgebraicSets.algebraicset(
            [-x - y + o, -o * x * y + o * y^2 - y, -o * x^2 + y^2 - 2y + o],
            solver,
        )
        points = collect(V)
        S = sort!(map(s -> round.(s, digits = 2), points))
        @test length(S) == 2
        @test S[1] ≈ [0.0, 1.0] atol = atol
        @test S[2] ≈ [1.0, 0.0] atol = atol

        default = SemialgebraicSetsHCSolver(; real_atol = atol, seed = 17)
        @test isempty(SemialgebraicSets.solve(V, default))
        strict = SemialgebraicSetsHCSolver(; real_atol = atol, excess_residual_tol = ε / 10, seed = 17)
        @test isempty(SemialgebraicSets.solve(V, strict))

        F = HC.System(V)
        @test all(s -> maximum(abs, F(s)) <= atol, points)
        R = HC.solve(F; seed = 17)
        i = findfirst(HC.is_excess_solution, path_results(R))
        @test !isnothing(i)
        @test isnothing(ext._real_solutions(F, HC.HomotopyContinuationCore.with_fields(R; unsure = [i]), solver))
        repeated = HC.HomotopyContinuationCore.with_fields(R; records = repeat(path_results(R), 2))
        @test sort!(ext._real_solutions(F, repeated, solver)) ≈ sort(points)
    end
    @test_throws ArgumentError SemialgebraicSetsHCSolver(; excess_residual_tol = -1)
    @test_throws ArgumentError SemialgebraicSetsHCSolver(; excess_residual_tol = Inf)
end
