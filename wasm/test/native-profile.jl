using Test, HomotopyContinuation, HomotopyContinuation.ModelKit

@testset "Default Julia profile" begin
    @test !HomotopyContinuation.WASM_BUILD
    @test HomotopyContinuation.USE_LAPACK
    @test HomotopyContinuation.EXTENDED_TRACKING
    @var x p
    F = InterpretedSystem(System([x^3 - p], [x], [p]))
    @test F.cache.f64.eval.sequence.constants isa Vector{Number}
    @test F.cache.f64.jac isa ModelKit.Interpreter
    @test F.cache.dd === nothing
    @test F.cache.qd === nothing
    @test F.cache.f64.taylor === nothing
    H = ParameterHomotopy(F, ComplexF64[1], ComplexF64[8])
    E = Endgame(H, [ComplexF64[1]])
    @test !hasfield(typeof(E), :numerical_only)
    @test !hasfield(typeof(E), :routes)
    @test !hasfield(typeof(E), :qd_retries)
    @test E.certsys !== nothing && HomotopyContinuation.HCCore._has_charts(E)
    r, result = track_endgame(E, ComplexF64[1])
    @test is_success(r) && result.kind === :regular && result.x ≈ [2]
    @test all(T -> T.qd_buf[] === nothing, (E.tracker, E.confirm, E.finish, E.segment))
    @test F.cache.qd === nothing
    @test macroexpand(HomotopyContinuation.HCCore, :(@endgame_route E boundary)) === nothing
end
