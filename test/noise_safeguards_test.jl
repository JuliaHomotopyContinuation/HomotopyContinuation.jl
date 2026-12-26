@testset "Rounding noise and small values as scales" begin
    HC = HomotopyContinuation
    opts = (; show_progress = false)

    @testset "Small parameters in monodromy" begin
        @var x y a b
        F = System([x^2 - 1 - a, y^2 - b * x], [x, y], [a, b])
        # The value of a is zero up to rounding
        @test HC.Monodromy._param_scales([1.0e-16, 1.0]) == [1, 1]
        for seed in 1:3
            @test nsolutions(monodromy_solve(F, [[1.0, 1.0]], [1.0e-16, 1.0]; seed, opts...)) == 4
        end
        # All loops at the scale of a miss the branch point a = -1
        @test count(1:10) do seed
            nsolutions(monodromy_solve(F, [[1.0, 1.0]], [1.0e-6, 1.0]; seed, opts...)) == 4
        end >= 7
    end

    @testset "Start with a coordinate that is almost zero" begin
        @var x z a b
        F = System([x^2 - a, z - b * (x - 1)], [x, z], [a, b])
        for z0 in (0.0, 1.0e-14, 1.0e-11, 1.0e-8)
            @test nsolutions(monodromy_solve(F, [[1.0, z0]], [1.0, 1.0]; seed = 1, opts...)) == 2
        end
        R = @test_logs (:warn,) match_mode = :any monodromy_solve(F, [[1.0, 0.5]], [1.0, 1.0]; seed = 1, opts...)
        @test R.status === :invalid_start
    end

    @testset "Duplicates with a coordinate that is almost zero" begin
        @var x y z a
        F = System([x^2 - a, y - x, z - (x - y) * (1 + a) / 3], [x, y, z], [a])
        R = solve(
            F, [[1.0, 1, 0], [-1.0, -1, 0], [1.0, 1, 0]]; start_parameters = [1.0],
            target_parameters = [2.3 + 0.1im], certify = :none, opts...
        )
        @test nsolutions(R) == 2
        @test HC.HomotopyContinuationCore._floor_noise_scales([1, 1.0e-20], [[1, 1.0e-20]]) == [1, 1.0e-14]
        @test HC.HomotopyContinuationCore._floor_noise_scales([1, 1.0e-10], [[1, 1.0e-10]]) == [1, 1.0e-10]
        @test HC.HomotopyContinuationCore._floor_noise_scales([1.0e-30, 1], [[1.0e-30, 0]]) == [1.0e-30, 1]
    end

    @testset "Distances without the triangle inequality" begin
        square(x, y) = sum(abs2, x - y)
        line = [ComplexF64[k / 10, 0] for k in 0:400]
        P = UniquePoints(line[1], 1; distance = square)
        @test !P.use_tree
        @test UniquePoints(line[1], 1; distance = (x, y) -> norm(x - y)).use_tree
        @test UniquePoints([1.0, 2.0], 1; distance = (x, y) -> maximum(abs, x - y)).use_tree
        @test UniquePoints(line[1], 1; distance = square, triangle_inequality = true).use_tree
        for (i, p) in enumerate(line)
            add!(P, p, i, 1.0e-12)
        end
        @test all(p -> !isnothing(search_in_radius(P, p + [0.04, 0], 0.002)), line)
        @var x p
        F = System([x^6 - p], [x], [p])
        @test nsolutions(monodromy_solve(F, [[1.0]], [1.0]; distance = square, seed = 1, opts...)) == 6
        @test nsolutions(
            monodromy_solve(
                F, [[1.0]], [1.0]; seed = 1, opts...,
                distance = (x, y) -> abs(x[1]^2 - y[1]^2)
            )
        ) == 3
    end

    @testset "Coefficients outside the range of Float64" begin
        @var x y
        for c in (big"1e-400", big"1e400")
            @test_throws ArgumentError solve(System([c * x^2 + x - 1, y - x], [x, y]); opts...)
        end
    end
end

@testset "Input checks" begin
    @var x y a b
    @test_throws ArgumentError System([x^2 - y, y - 2], [x, y], [y])
    @test_throws ArgumentError System([x - 1], [x, x])
    @test_throws ArgumentError System([x - a], [x], [a, a])
    F = System([x^2 - a, y - b * x], [x, y], [a, b])
    q = (; start_parameters = [1.0, 1], target_parameters = [2.0, 1], show_progress = false)
    @test nsolutions(solve(F, [[1.0, 1]]; q...)) == 1
    @test_throws DimensionMismatch solve(F, [[1.0]]; q...)
    @test_throws DimensionMismatch solve(F, [[1.0, 1, 7]]; q...)
    @test_throws "not finite" solve(System([NaN * x^2 - 1]); show_progress = false)
    @test_throws "codimension 1" solve(System([x^2 + y^2 - 1]); show_progress = false)
    @test_throws "dim = 1" monodromy_solve(System([x^2 + y^2 - a], [x, y], [a]); show_progress = false)
end

@testset "Group actions for points" begin
    X = [[1, 2, 3, 4], [2, 1, 3, 4], [1, 2, 4, 3], [2, 1, 4, 3]]
    g(x) = [x[2], x[1], x[3], x[4]]
    h(x) = [x[1], x[2], x[4], x[3]]
    @test multiplicities(X; group_action = g) == [[1, 2], [3, 4]]
    @test multiplicities(X; group_actions = (g, h)) == [[1, 2, 3, 4]]
    @test unique_points(X; group_action = g) == X[[1, 3]]
    @test multiplicities(x -> x .^ 2, [[1.0], [-1.0], [2.0]]) == [[1, 2]]
    # The orbit has four points, and the generator must be applied more than once.
    @test length(unique_points([[1.0, 0], [-1.0, 0]]; group_action = v -> [-v[2], v[1]])) == 1
    @test length(unique_points([[1.0, 0], [0, 1.0]]; group_action = v -> im * v)) == 2
    @test_throws ArgumentError unique_points([[1.0], [5.5]]; group_action = v -> v .+ 1)
end

@testset "Permutations and interrupts in monodromy" begin
    @var x a[1:3]
    F = System([x^4 - a[1] * x - a[2]], [x], a[1:2])
    q = (; seed = 3, show_progress = false)
    for graph in (:auto, :petal)
        M = monodromy_solve(F; target_solutions_count = 4, permutations = true, graph, q...)
        @test nsolutions(M) == 4 && !isempty(permutations(M)) && all(isperm, eachcol(permutations(M)))
    end
    G = System([a[1] * x^12 + a[2] * x^7 + a[3] * x - 1], [x], a)
    stop(n, _, _) = n >= 3 ? throw(InterruptException()) : false
    for graph in (:auto, :petal, :K4), workers in (1, 2)
        M = monodromy_solve(G; stop_callback = stop, catch_interrupt = true, graph, workers, q...)
        @test M.status === :interrupted && nsolutions(M) >= 3 && !is_complete(M)
    end
    # The interrupt reaches the task that waits for the workers.
    for graph in (:auto, :petal)
        caller, seen = current_task(), Base.Event()
        signal = @async (wait(seen); schedule(caller, InterruptException(); error = true))
        M = monodromy_solve(
            G; graph,
            stop_callback = (n, _, _) -> (n >= 3 && (notify(seen); sleep(0.01)); false),
            catch_interrupt = true, stopping = :rounds, max_loops_no_progress = 10^6, timeout = 60, q...
        )
        wait(signal)
        @test M.status === :interrupted && nsolutions(M) >= 3
    end
end
