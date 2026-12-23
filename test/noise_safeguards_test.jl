@testset "Rounding noise and small values as scales" begin
    HC = HomotopyContinuation
    opts = (; show_progress = false)

    @testset "Small parameters in monodromy" begin
        @var x y a b
        F = System([x^2 - 1 - a, y^2 - b * x], [x, y], [a, b])
        # The value of a is zero up to rounding
        @test HC._param_scales([1e-16, 1.0]) == [1, 1]
        for seed in 1:3
            @test nsolutions(monodromy_solve(F, [[1.0, 1.0]], [1e-16, 1.0]; seed, opts...)) == 4
        end
        # All loops at the scale of a miss the branch point a = -1
        @test count(1:10) do seed
            nsolutions(monodromy_solve(F, [[1.0, 1.0]], [1e-6, 1.0]; seed, opts...)) == 4
        end >= 7
    end

    @testset "Start with a coordinate that is almost zero" begin
        @var x z a b
        F = System([x^2 - a, z - b * (x - 1)], [x, z], [a, b])
        for z0 in (0.0, 1e-14, 1e-11, 1e-8)
            @test nsolutions(monodromy_solve(F, [[1.0, z0]], [1.0, 1.0]; seed = 1, opts...)) == 2
        end
        R = @test_logs (:warn,) match_mode = :any monodromy_solve(F, [[1.0, 0.5]], [1.0, 1.0]; seed = 1, opts...)
        @test R.status === :invalid_start
    end

    @testset "Duplicates with a coordinate that is almost zero" begin
        @var x y z a
        F = System([x^2 - a, y - x, z - (x - y) * (1 + a) / 3], [x, y, z], [a])
        R = solve(F, [[1.0, 1, 0], [-1.0, -1, 0], [1.0, 1, 0]]; start_parameters = [1.0],
            target_parameters = [2.3 + 0.1im], certify = :none, opts...)
        @test nsolutions(R) == 2
        @test HC._floor_noise_scales([1, 1e-20], [[1, 1e-20]]) == [1, 1e-14]
        @test HC._floor_noise_scales([1, 1e-10], [[1, 1e-10]]) == [1, 1e-10]
        @test HC._floor_noise_scales([1e-30, 1], [[1e-30, 0]]) == [1e-30, 1]
    end

    @testset "Coefficients outside the range of Float64" begin
        @var x y
        for c in (big"1e-400", big"1e400")
            @test_throws ArgumentError solve(System([c * x^2 + x - 1, y - x], [x, y]); opts...)
        end
    end
end
