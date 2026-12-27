@testset "Path displays and valuations from v2.24.1" begin
    # tracker_test.jl:131–137
    @var x a y b
    F = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    tracker = Tracker(ParameterHomotopy(F, [1, 0], [2, 4]))
    info = path_info(tracker, [1, 1], 1, 0)
    @test !isempty(sprint(show, info))

    # valuation_test.jl. The v3 power series endgame chooses its sample times.
    # Keep the release tolerances for the coordinate orders. The private
    # derivative estimates (val_tẋ) have no corresponding v3 field.
    function path_valuation(F, i; gamma = nothing)
        solver, starts = total_degree(F; scaling = :none, seed = 7)
        isnothing(gamma) || fill!(solver.base_H.γ, gamma)
        T = EndgameTracker(solver.base_H; options = (; method = :power_series, tol = 1.0e-16))
        valuation(track(T, starts[i]))
    end

    @testset "Example 1" begin
        val = path_valuation(System([(x - 10)^5]), 1)
        @test val[1] ≈ 0 atol = 10 * (1.0e-13)^(1 / 5)
    end

    @testset "Example 2" begin
        f = [2.3 * x^2 + 1.2 * y^2 + 3x - 2y + 3, 2.3 * x^2 + 1.2 * y^2 + 5x + 2y - 5]
        val = path_valuation(System(f), 3; gamma = 1.3im + 0.4)
        tf = 1.0e-10
        @test val[1] ≈ -1 atol = 10 * tf^(1 / 2)
        @test val[2] ≈ -1 atol = 10 * tf^(1 / 2)
    end

    @testset "Example 3" begin
        a = [0.257, -0.139, -1.73, -0.199, 1.79, -1.32]
        f1 = (a[1] * x^2 + a[2] * y) * (a[3] * x + a[4] * y) + 1
        f2 = (a[1] * x^2 + a[2] * y) * (a[5] * x + a[6] * y) + 1
        val = path_valuation(System([f1, f2]), 3; gamma = 1.3im + 0.4)
        tf = 1.0e-10
        @test val[1] ≈ -1 / 6 atol = tf^(1 / 6)
        @test val[2] ≈ -2 / 6 atol = tf^(1 / 6)
        @test val isa Vector{Float64} && length(val) == 2 && !isempty(sprint(show, val))
    end
end
