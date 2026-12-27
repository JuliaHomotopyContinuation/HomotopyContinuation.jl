using Test
isdefined(Main, :CubicSystems) || include("../src/systems.jl")

@testset "Prepared parameter and slice batches" begin
    w = CubicSystems
    function setup(text, mask, ambient = 0)
        for (i, c) in enumerate(text)
            @assert w.put_char(Int32(i - 1), Int32(c)) == 0
        end
        w.wasm_prepare(Int32(length(text)), Int32(mask), Int32(ambient))
    end
    function stage(values...)
        w.clear_values()
        for v in values
            @assert w.put_value(Float64(real(v)), Float64(imag(v))) == 0
        end
    end
    start(k = 0) = w.wasm_set_start(Int32(k), Int32(0), Int32(17))
    many() = w.wasm_solve_many(Int32(0))
    pick(i) = w.select_target(Int32(i))
    @test setup("x^3=p", 1 << 15) == 1
    @test many() == -30
    stage(1)
    @test start() == 3
    stage(8, 0, 27, 8)
    @test many() == 4
    for (i, q) in enumerate((8, 0, 27, 8))
        @test pick(i - 1) == (q == 0 ? 1 : 3)
        r = w.answer[]
        @test r.certified == (q != 0)
        @test r.stats.legs == 3
        @test all(a -> abs(last(a.path)[1]^3 - q) < 1.0e-10, r.roots)
        @test all(a -> abs(first(a.path)[1]^3 - 1) < 1.0e-10, r.roots)
        @test all(j -> 0 <= w.path_outcome(Int32(i - 1), Int32(j)) < length(r.roots), 0:2)
    end
    stage(8, 2)
    @test start(1) == 1
    stage(8, -1)
    @test start(1) == -32
    stage(27)
    @test many() == 1 && pick(0) == 1
    @test only(w.answer[].roots).path[1] == [2]
    @test last(only(w.answer[].roots).path) ≈ [3]
    @test setup("x^2=a; y-x=b", 3) == 2
    stage(1, 1, 1, 2)
    @test start(1) == 1
    stage(4, 3, 9, 1)
    @test many() == 2
    @test pick(0) == 1 && last(only(w.answer[].roots).path) ≈ [2, 5]
    @test pick(1) == 1 && last(only(w.answer[].roots).path) ≈ [3, 4]
    @test setup("x^2+y^2=1", 0, 3) == 3
    stage(0, 1, 0)
    @test start() == 2
    stage(0, 1, 0.6, 0, 0, 1, 1, 0, 0)
    @test many() == 3
    @test pick(0) == 2 && w.answer[].certified
    @test pick(1) == -29 && isempty(w.answer[].roots)
    @test pick(2) == 2 && w.answer[].certified
    @test setup("x^2+y^2+z^2=1", 0, 7) == 8
    stage(0, 1, 0, 0, 0, 0, 1, 0)
    @test start() == 2
    stage(0, 1, 0, 0.3, 0, 0, 1, 0.4)
    @test many() == 1 && pick(0) == 2 && w.answer[].certified
    @test setup("1e-14*(x-p)", 1 << 15) == 1
    @test w.prepared_dimension() == 1
    stage(1, 1)
    @test start(1) == 1
    stage(1, 99)
    @test start(1) == -32
    stage(2)
    @test many() == 1 && pick(0) == 1
    @test only(w.answer[].roots).path[1] == [1]
    @test setup("x^2=p^2", 1 << 15) == -25
    @test w.prepared_dimension() == 0 && many() == -30
    @test setup("x=y", 1 << 15) == -27 # unused parameter
    @test setup("x=y", 0, 1) == -28 # missing ambient variable
end
