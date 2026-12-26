@testset "Continue from extended precision points" begin
    HC = HomotopyContinuationCore
    @var x p
    # Both starts round to 1 in Float64. At that point the Jacobian is singular.
    F = System([(x - 1)^2 - p^2], [x], [p])
    a = 1.0e-18
    T = Tracker(ParameterHomotopy(F, [a], [2a]))
    E = EndgameTracker(ParameterHomotopy(F, [a], [a]); options = (; boundary = 0.0))
    for D in (HC.ComplexDF64, HC.ComplexQD), sign in (-1, 1)
        x₀ = D[D(1) + D(sign * a)]
        r = track(T, x₀, 1, 0.5)
        @test is_success(r) && r.x == [1] && !isnothing(r.x_ext)
        point = copy(r.x_ext)
        @test is_success(track!(T, 0))
        @test is_success(track(T, r, 0.5, 0))
        @test init!(T, r, 0.5, 0)
        step!(T)
        @test is_tracking(status(T))
        init!(T, 0)
        @test is_tracking(status(T))
        step!(T)
        @test is_success(track!(T, 0))
        @test r.x_ext == point

        points = collect(iterator(T, x₀, 1, 0.5))
        @test first(points) == (x₀, 1.0) && last(points)[2] == 0.5
        @test all(points) do (z, t)
            eltype(z) === D && ComplexF64(z[1] - 1) ≈ sign * a * (2 - t)
        end
        rec = track(E, x₀)
        @test is_success(rec)
        again = track(E, rec)
        @test is_success(again) && ComplexF64(again.x_ext[1] - 1) ≈ sign * a
    end
end
