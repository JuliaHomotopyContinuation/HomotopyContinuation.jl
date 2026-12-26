# The same calls and expected solutions must work on the v2 release and on v3.
using HomotopyContinuation, Test

@testset "Tracking on the public interface" begin
    @var x y a b t
    F = System([x^2 - a, x * y - a + b]; variables = [x, y], parameters = [a, b])
    H = ParameterHomotopy(F, [1, 0], [2, 4])
    T = Tracker(H)
    start, target = [1.0, 1.0], [sqrt(2), -sqrt(2)]
    r = track(T, start, 1, 0)
    @test r isa TrackerResult
    @test r.return_code === :success && is_success(r)
    @test solution(r) ≈ target
    @test steps(r) == accepted_steps(r) + rejected_steps(r) > 0
    @test solution(track(T, r, 0, 1)) ≈ start
    @test solution.(track.(T, [start, -start])) ≈ [target, -target]
    @test is_success(track!(T, start, 1, 0))
    @test solution(T) ≈ target
    @test status(T) == TrackerCode.success
    @test !is_tracking(status(T)) && !is_terminated(status(T))
    @test init!(T, r, 0, 1)
    @test status(T) == TrackerCode.tracking
    while is_tracking(status(T))
        step!(T)
    end
    @test state(T).code == TrackerCode.success && state(T).t == 1
    @test solution(T) ≈ start
    points = collect(iterator(T, start, 1.0, 0.25))
    @test first(points) == (start, 1.0)
    @test last(points)[2] == 0.25
    @test all(points) do (z, c)
        isapprox(z[1]^2, 2 - c; atol = 1.0e-8) && isapprox(z[1] * z[2], 3c - 2; atol = 1.0e-8)
    end
    @test is_success(track!(T, 0.0)) && solution(T) ≈ target
    start_parameters!(T, [2, 4])
    target_parameters!(T, [1, 0])
    @test solution(track(T, target, 1, 0)) ≈ start

    G = System((0.2 + 0.4im) .* [x^2 - 1, y - 1], [x, y])
    B = System([x^2 + y^2 - 2.3, 2x + 3y - 4], [x, y])
    L = Tracker(StraightLineHomotopy(G, B))
    @test all(is_success, track.(L, [[1, 1], [-1, 1]]))
    invalid = track(L, [100, -100], 1, 0)
    @test is_invalid_startvalue(invalid) && is_invalid_startvalue(status(L))
    @test is_terminated(status(L)) && !is_success(invalid)
    @test steps(invalid) == 0

    E = EndgameTracker(Homotopy([x^2 - (4 - 3t)], [x], t))
    @test E isa AbstractPathTracker
    stop = track(E, [1.0], 1.0; path_number = 7)
    @test stop isa PathResult && is_success(stop)
    @test path_number(stop) == 7 && start_solution(stop) == [1.0]
    @test solution(stop) ≈ [2.0]
    @test residual(stop) < 1.0e-9
end
