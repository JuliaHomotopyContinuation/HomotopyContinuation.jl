using HomotopyContinuation, HomotopyContinuation.ModelKit, Test, Random, LinearAlgebra
using HomotopyContinuation: HomotopyContinuationCore, ComplexDF64

# Keep the normal precision policy. Only replace HomotopyContinuation's LAPACK methods.
@assert !HomotopyContinuation.USE_LAPACK && HomotopyContinuation.EXTENDED_TRACKING
@assert !ModelKit.USE_LAPACK && ModelKit.EXTENDED_TRACKING
Random.seed!(0x8b868a97)

@testset "ModelKit LAPACK-free helpers" begin
    A = ComplexF64[1.2 0.3 -0.5; -0.4 2.1 0.7; 0.6 -0.2 1.8]
    d_sym = ModelKit.to_number(ModelKit.symbolic_det(A))
    d_ref = A[1, 1] * (A[2, 2] * A[3, 3] - A[2, 3] * A[3, 2]) -
        A[1, 2] * (A[2, 1] * A[3, 3] - A[2, 3] * A[3, 1]) +
        A[1, 3] * (A[2, 1] * A[3, 2] - A[2, 2] * A[3, 1])
    @test d_sym ≈ d_ref rtol = 1.0e-12

    @var x y
    F = System([x^2 + y^2 - 1, x - y, (x^2 + y^2 - 1) + 2.0 * (x - y)], [x, y])
    ms = ModelKit.matroid_circuit_squaring(F)
    @test length(ms.basis) == 2
    @test length(ms.excess) == 1
    @test size(ms.A) == (2, 3)
    @test ms.circuits[3] == ms.basis

    @testset "Nearly parallel Jacobian rows" begin
        b = x + 14.000001y
        duplicate = System([x + 14y, b, b], [x, y])
        @test ModelKit.matroid_circuit_squaring(duplicate).circuits[3] == [2]

        # The gradient of b^4 is a multiple of the second row alone.
        b = 3x + 10.000001y
        F = System([3x + 10y, b, b^4], [x, y])
        @test ModelKit.matroid_circuit_squaring(F).circuits[3] == [2]
        @test degrees(square_up(F).squared.system) == [1, 4]
        @test paths_to_track(F; projective = false, tearing = :none, start_system = :total_degree) == 4
    end

    @testset "Scaled least squares" begin
        for t in (nextfloat(0.0), 1.0e-309, 1.0e308)
            factor = ModelKit._mk_ls_factor(ComplexF64[t;;])
            @test ModelKit._mk_ls_solve(factor, ComplexF64[t]) ≈ [1.0]
            @test ModelKit._mk_ls_solve(factor, ComplexF64[im * t]) ≈ [im]
        end
        # A common scale for the RHS must retain the smaller component.
        A = ComplexF64[1.0e-309 0; 0 1.0e308]
        @test ModelKit._mk_ls_solve(ModelKit._mk_ls_factor(A), ComplexF64[1.0e-309, 1.0e308]) ≈ [1, 1]

        # Row scaling would change the minimizer of this inconsistent system.
        A = ComplexF64[1 im; 0 2; 3 1 - im]
        b = ComplexF64[1, 2im, -1]
        @test ModelKit._mk_ls_solve(ModelKit._mk_ls_factor(A), b) ≈ A \ b
    end
end

include("../../lib/HomotopyContinuationCore/test/svd_test.jl")
include("../../lib/HomotopyContinuationCore/test/endgame_test.jl")
