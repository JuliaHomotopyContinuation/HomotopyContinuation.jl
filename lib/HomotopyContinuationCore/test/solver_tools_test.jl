@testset "Solver tools" begin
    @var x p u
    F = System([x^2 - p], [x], [p])
    G = fix_parameters(F, [4.0])
    @test G([2.0]) == [0]
    @test nparameters(G) == 0
    @test compose(G, System([u + 1], [u]))([1]) == [0]
    @test_throws DimensionMismatch fix_parameters(F, [2, 3])
    for mode in (InterpretedSystem,)
        H = ParameterHomotopy(mode(F), [1.0], [4.0])
        T = Tracker(H)
        path = init!(T, [1.0])
        initial = path_info(path)
        @test initial.status == :tracking
        for i in 1:100
            is_finished(path) && break
            step!(path)
            info = path_info(path)
            @test info.accepted + info.rejected == i
        end
        @test is_success(path)
        @test path_info(path).x ≈ [2.0]
        @test path_info(path).x ≈ track(Tracker(H), [1.0]).x
        @test initial.x == [1.0]
        @test is_finished(step!(path))
        limited = init!(Tracker(H; options = TrackerOptions(max_steps = 1)), [1.0])
        @test path_info(step!(limited)).status === :max_steps
    end
    mktempdir() do dir
        file = joinpath(dir, "points")
        points = [[-1.0 + 2im, 1.0e-120], [1.0 - 2im, -1.0]]
        write_solutions(file, points)
        @test read_solutions(file) == points
        write_parameters(file, points[1])
        @test read_parameters(file) == points[1]
        write(file, "2\n\n1 2\n")
        @test_throws ArgumentError read_solutions(file)
        @test_throws ArgumentError read_parameters(file)
    end
end
