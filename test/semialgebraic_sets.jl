# Optional extension test. Run in an environment with these two packages and HomotopyContinuation.
using SemialgebraicSets, DynamicPolynomials, HomotopyContinuation, Test

@testset "SemialgebraicSets solver" begin
    @polyvar a b
    algo = HomotopyContinuation.semialgebraic_solver(; seed = 17, progress = false)
    V = @set a^2 == 4 && b == 1 algo
    @test size(HomotopyContinuation.System(V)) == (2, 2)
    @test sort(collect(V); by = first) ≈ [[-2.0, 1.0], [2.0, 1.0]]
    @test isempty(collect(@set a^2 == -1 algo))
    @test isnothing(SemialgebraicSets.solve((@set a * b == 1 algo), algo))
end
