using HomotopyContinuation, HomotopyContinuation.ModelKit, Test, Random, LinearAlgebra
using HomotopyContinuation: ComplexDF64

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
    @test d_sym ≈ d_ref rtol = 1e-12

    @var x y
    F = System([x^2 + y^2 - 1, x - y, (x^2 + y^2 - 1) + 2.0 * (x - y)], [x, y])
    ms = ModelKit.matroid_circuit_squaring(F)
    @test length(ms.basis) == 2
    @test length(ms.excess) == 1
    @test size(ms.A) == (2, 3)
end

include("../../test/svd_test.jl")
include("../../test/endgame_test.jl")
