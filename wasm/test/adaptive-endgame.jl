using Test, HomotopyContinuation
using HomotopyContinuation: HomotopyContinuationCore
include("../src/systems.jl")

@assert HomotopyContinuation.EXTENDED_TRACKING && HomotopyContinuation.WASM_BUILD && !HomotopyContinuation.USE_LAPACK

@testset "Adaptive numerical endgame" begin
    s = CubicSystems.systems[2]
    E = s.E
    @test E.certsys === nothing
    @test E.options.max_precision === :quad_double
    @test s.T.qd_buf[] === nothing
    retry = HomotopyContinuationCore._qd_segment!(E, nothing)
    @test retry.homotopy === E.homotopy
    @test HomotopyContinuationCore._qd_segment!(E, retry) === retry

    # Start at (1,2). Track x = d, (y-x)^3 = 2 with the same expanded
    # coefficient layout that the browser uses. At d = 10^8 the Float64
    # Jacobian can lose the derivative and misclassify this regular zero.
    s.p[[1, 2, 11, 14, 17, 19, 20]] .= [-1, 1, -1, -1, 3, -3, 1]
    s.q .= s.p
    s.q[11] = -2
    for (d, precision, bound) in (
            (1.0e6, 2, 1.0e-12), (1.0e8, 2, 1.0e-8), (2.0e8, 4, 1.0e-31),
            (2.0, 1, 1.0e-12),
        )
        s.q[1] = -d
        HomotopyContinuation.retarget_homotopy!(E.homotopy, s.p, s.q)
        r, result = track_endgame(E, ComplexF64[1, 2])
        @test is_success(r)
        @test result.kind === :regular
        @test result.x[1] == d
        @test result.x[2] ≈ d + cbrt(2) rtol = 1.0e-15
        @test all(isreal, result.x)
        @test E.last_cert === nothing
        # BigFloat is an independent host-side check. The module has no MPFR.
        parts = isnothing(result.x_ext) ? (real(result.x[2]),) : real(result.x_ext[2])._limbs
        @test length(parts) == precision
        @test abs((sum(BigFloat, parts) - d)^3 - 2) < bound
        if d == 1.0e6
            # Float64 CDisk fails at d = 10^6 (monomial cancellation ~ 10^18 * u),
            # while the adaptive DDDisk Krawczyk fallback certifies the real root.
            copyto!(s.proof.x, result.x)
            @test !CubicSystems.certify_box!(s.proof, s.q, 1.0e-12 * d)
            box = CubicSystems.check_box!(s.proof, s.q, result.x, result.x_ext)
            @test box.radius > 0
            @test box.real_status == 1
            @test abs(real(box.center[2]) - (d + cbrt(2))) <= box.radius
            box_f64 = CubicSystems.check_box!(s.proof, s.q, result.x)
            @test box_f64.radius > 0
            @test box_f64.real_status == 1
        end
    end
end
