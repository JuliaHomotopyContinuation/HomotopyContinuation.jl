@testset "Numerical point search" begin
    v = [1.0, 0.0]
    P = UniquePoints(v, :first)
    @test isnothing(search_in_radius(P, v, 0))
    @test add!(P, v, :first) == (:first, true)
    v[1] = 2.0
    @test search_in_radius(P, v, 1) === :first
    @test add!(P, v, :second, 0.5) == (:second, true)
    @test add!(P, [2.0+1e-9,0.0], :third) == (:second, false)
    @test length(P) == 2
    @test_throws ArgumentError add!(P, [NaN,0.0], :bad)
    @test_throws DimensionMismatch search_in_radius(P, [1.0], 0)
    @test_throws ArgumentError search_in_radius(P, v, -1)
    @test iszero(length(empty!(P)))
    pts = [[1.0 + 1im], [0im], [1im+1.0+1e-10], [1e-15+0im], [-1im]]
    @test unique_points(pts) == pts[[1,2,5]]
    @test multiplicities(pts) == [[1,3],[2,4]]
    @test isempty(multiplicities(pts; atol = 0, rtol = 0))
    @test isempty(unique_points(Vector{Float64}[]))
    @test unique_points([[1,2],[1,3]]; distance = (x,y) -> abs(x[1]-y[1])) == [[1,2]]
    @test unique_points([[0.0],[1e200],[1e200]]) == [[0.0],[1e200]]
    @test multiplicities(Any[[0], [1.25], [0im], [1.25+0im]]) == [[1,3],[2,4]]
end
