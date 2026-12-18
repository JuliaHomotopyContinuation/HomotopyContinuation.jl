using Test
isdefined(Main, :CubicSystems) || include("../src/systems.jl")
@testset "Runtime polynomial systems" begin
    w = CubicSystems
    function send(text)
        for (i,c) in enumerate(text)
            @assert w.put_char(Int32(i-1), Int32(c)) == 0
        end
        Int32(length(text))
    end
    for (text, count) in (("x^5=1", 5), ("x1^4=1;x2=x1;x3=x2;x4=x3", 4),
                          ("x^2=1;y^2=1;z^2=1;w^2=1;v^2=1", 32))
        for mode in Int32[0, 1]
            @test w.wasm_solve(send(text), mode, Int32(0), Int32(17)) == count
            F = w.active[].proof.F
            @test F isa w.InterpretedSystem
            @test F.cache.f64.eval.sequence.constants isa Vector{Float64}
            @test F.cache.f64.jac === nothing
            @test eltype(w.active[].q) == ComplexF64
            @test w.answer[].certified
            @test w.answer[].bound == count
        end
    end
    @test w.wasm_solve(send("x^1000000000=1"), Int32(1), Int32(0), Int32(17)) == -34
    @test w.wasm_solve(send("x^50000=1;y^50000=2"), Int32(1), Int32(0), Int32(17)) == -34
    # Compare browser instructions to the analytic derivative
    # at a complex point. Include a zero coordinate and mixed powers.
    @test w.read_system(send("x^5 + (2+i)*x*y^4 = 3; y-x=2")) == 2
    sys = w.active[]
    F = sys.proof.F
    @test F.cache.qd === nothing
    @test sys.proof.tapes.eval.sequence === F.cache.f64.eval.sequence
    @test sys.proof.tapes.jac === nothing
    types = w.HomotopyContinuation.EXTENDED_TRACKING ? (ComplexF64, w.HomotopyContinuation.ComplexDF64, w.HomotopyContinuation.ComplexQD) :
            (ComplexF64,)
    for (x,y) in ((0.0im, 1.0+im), (2.0-im, -0.5im))
        values = [x^5 + (2+im)*x*y^4 - 3, y-x-2]
        jac = [5x^4+(2+im)*y^4 4(2+im)*x*y^3; -1 1]
        for T in types
            u, J = zeros(T, 2), zeros(T, 2, 2)
            w.ModelKit.evaluate_and_jacobian!(u, J, F, T[x, y], sys.q)
            @test u == values
            @test J == jac
            fill!(J, 0)
            @test w.ModelKit.jacobian!(J, F, T[x, y], sys.q) == jac
        end
        B = sys.proof.jac
        w.ModelKit.evaluate_and_jacobian!(nothing, B, sys.proof.tapes, w.CDisk.([x,y]), sys.q)
        @test all(k -> abs(B[k].m - jac[k]) <= B[k].r, eachindex(B))
    end
    @test_throws DimensionMismatch w.ModelKit.jacobian!(zeros(ComplexF64, 1, 2), F, sys.start, sys.q)
    @test_throws BoundsError w.ModelKit.jacobian!(sys.proof.matrix, F, sys.start, sys.q[1:1])
    @test_throws ArgumentError w.ModelKit.jacobian!(sys.proof.matrix, F, sys.start)
    for (text, ranks, x) in (("x^3=0", [0,0,1], [0.0]),
                              ("(x-1)^2=0;y=x", [1,2], [1.0,1.0]),
                              ("x^2=0;y^2=0", [0,2], [0.0,0.0]),
                              ("x^4=0", [0,0,0,1], [0.0]),
                              # Numerical Float64 endgame-accuracy singular endpoints
                              ("(x-1)^3=0", [0,0,1], [1.0 + 1e-5]),
                              ("(x-1)^2=0", [0,1], [1.0 + 1e-7]))
        w.clear_values()
        for v in x
            w.put_value(v, 0.0)
        end
        @test w.wasm_deflate(send(text), Int32(4)) == length(ranks)
        @test w.deflated[].ranks == ranks
    end
    # Reject unknown multi-letter functions/constants instead of silently splitting into variables
    @test w.read_system(send("sin(x)=0")) < 0
    @test w.read_system(send("x-pi=0")) < 0
    @test w.read_system(send("x-im=0")) < 0
    # Valid implicit multiplication still works
    @test w.read_system(send("xy=1;x+y=2")) == 2
    for (text, d) in (("x^2+y^2=1", 1), ("x^2+y^2+z^2=1", 2),
                      ("x1^2+x2^2+x3^2+x4^2=1", 3))
        @test w.wasm_prepare(send(text), Int32(0), Int32(0)) == d*(d+2)
        @test w.wasm_witness(Int32(0), Int32(17)) == 2
        @test w.answer[].certified
        @test w.witness_trace() < 1e-8
    end
end
