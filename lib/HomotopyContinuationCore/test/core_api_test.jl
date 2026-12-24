using Test
using HomotopyContinuationCore

@testset "HomotopyContinuationCore standalone typed API" begin
    @var x y p

    F = System([x^2 + y^2 - 1, x - y]; variables = [x, y])

    # TotalDegree
    @test paths_to_track(F, TotalDegree()) == 2
    R_td = solve(F, TotalDegree(); show_progress = false, seed = 17)
    @test nsolutions(R_td) == 2
    @test length(real_solutions(R_td)) == 2
    @test is_complete(R_td)

    # MultiHomogeneous
    @test paths_to_track(F, MultiHomogeneous()) == 2
    R_mh = solve(F, MultiHomogeneous(); show_progress = false, seed = 17)
    @test nsolutions(R_mh) == 2

    # AutoStartSystem (Core auto without polyhedral)
    R_auto = solve(F, AutoStartSystem(); show_progress = false, seed = 17)
    @test nsolutions(R_auto) == 2

    # Solver & solver_startsolutions with typed algorithm
    S, starts = solver_startsolutions(F, TotalDegree(); seed = 17)
    @test length(starts) == 2
    R_s = solve(S; show_progress = false)
    @test nsolutions(R_s) == 2

    S2 = Solver(F, TotalDegree(); seed = 17)
    @test S2 isa Solver
    @test nsolutions(solve(S2; show_progress = false)) == 2

    # ParameterHomotopy directly in Core
    Fp = System([x^2 - p]; variables = [x], parameters = [p])
    R_p = solve(
        Fp, [[-1.0], [1.0]]; start_parameters = [1.0], target_parameters = [4.0],
        show_progress = false, seed = 17
    )
    @test sort(real.(first.(solutions(R_p)))) ≈ [-2.0, 2.0]

    # Straight-line start->target solve directly in Core
    G = System([x^2 - 1]; variables = [x])
    T = System([x^2 - 9]; variables = [x])
    R_g = solve(G, T, [[-1.0], [1.0]]; show_progress = false, seed = 17)
    @test sort(real.(first.(solutions(R_g)))) ≈ [-3.0, 3.0]
end
