using Test
using HomotopyContinuation: HomotopyContinuationCore
include("../src/systems.jl")
const W = CubicSystems

function send_text(text)
    for (i, c) in enumerate(text)
        @assert W.put_char(Int32(i - 1), Int32(c)) == 0
    end
    return Int32(length(text))
end
run_text(text, mode) = W.wasm_solve(send_text(text), Int32(mode), Int32(0), Int32(17))

@testset "Total-degree start order" begin
    degrees = [2, 3]
    starts = W.start_points((; degrees, bound = prod(degrees)))
    @test collect(starts) == collect(W.HomotopyContinuationCore.TotalDegreeStartSolutionsIterator(degrees))
end

@testset "Serial Julia solver" begin
    @test all(m -> m.module !== W, methods(W.HomotopyContinuation.solve))
    @test all(m -> m.module !== W, methods(W.HomotopyContinuation.monodromy_solve))
    @test run_text("x^3=1", 2) == -22
    @test W.solve_text(Int32(5), Int32(1), Int32(0), Int32(17)) == 3
    for mode in 0:1
        @test run_text("x^3−y; y^3−x", mode) == 9
        r = W.answer[]
        @test r.certified && r.bound == 9 && r.stats.failed == 0
        @test (r.stats.loops > 0) == (mode == 0)
        for z in [0; cispi.((0:7) ./ 4)]
            @test any(a -> maximum(abs, last(a.path) .- [z, z^3]) < 1.0e-10, r.roots)
        end
        @test run_text("x^3+y=1; y^3+z=1; z^3+x=1", mode) == 27
        @test W.answer[].certified
        @test run_text("x^3+(1+i)*x=2i", mode) == 3
        @test W.answer[].certified
        @test run_text("x^3-3x+2", mode) == 2
        @test !W.answer[].certified
        @test any(
            a -> a.kind == 1 && a.box.radius > 0 &&
                abs(only(last(a.path)) + 2) < 1.0e-10, W.answer[].roots
        )
        @test any(
            a -> a.kind == 2 && a.box.radius == 0 &&
                abs(only(last(a.path)) - 1) < 1.0e-10, W.answer[].roots
        )
        @test run_text("x^3=0", mode) == 1
        @test W.answer[].stats.loops == 0 && W.answer[].stats.failed == 0
        @test run_text("x*y=1;x*y=2", mode) == 0
        @test !W.answer[].certified && W.answer[].stats.infinite > 0
        @test run_text("x=1;y^1.5=2", mode) == -13
        @test isempty(W.answer[].roots) && W.equation_index[] == 2
    end
end

@testset "Complex disk containment" begin
    w = W.systems[1].proof
    w.x[1] = 0
    # Each component fits in [-1, 1], but the root lies outside the unit disk.
    coefficients = ComplexF64[-0.8 - 0.8im, 1, 0, 0]
    @test !W.certify_box!(w, coefficients, 1.0)
    @test W.certify_box!(w, coefficients, 1.2)
    if W.HomotopyContinuation.EXTENDED_TRACKING
        # Rounding both components moves the center along the diagonal.
        lo = 2.0^-55
        a = W.Float64x2((1.0, lo))
        box = W._export_dd_box!(w, [complex(a, a)], lo, -1)
        @test only(box.center) == 1 + im
        @test box.radius >= lo + hypot(lo, lo)
    end
end

@testset "Verify the supplied point without Newton refinement" begin
    len = send_text("x^3=1")
    for (x, expected) in ((1.0, 1), (1.00001, 0))
        W.clear_values()
        W.put_value(x, 0.0)
        @test W.verify_staged(len) == expected
        @test W.verify_text(len, Int32(1), x, 0.0, 0.0, 0.0, 0.0, 0.0) == expected
    end
end

if W.HomotopyContinuation.EXTENDED_TRACKING
    @testset "Double-double certificates after cancellation" begin
        @test run_text("x=1000000; (y-x)^3=2", 1) == 3
        result = W.answer[]
        @test result.certified && result.stats.failed == 0
        # Check all three exported disks against the analytic roots before
        # rounding the large coordinates to Float64.
        d = BigFloat(10)^6
        a = cbrt(BigFloat(2))
        b = a * (-1 + im * sqrt(BigFloat(3))) / 2
        for z in (a, b, conj(b))
            @test any(result.roots) do root
                box = root.box
                box.real_status == isreal(z) &&
                    abs(box.center[1] - d) <= box.radius &&
                    abs(box.center[2] - (d + z)) <= box.radius
            end
        end
    end
end

include("prepared-batch.jl")
include("runtime-systems.jl")
