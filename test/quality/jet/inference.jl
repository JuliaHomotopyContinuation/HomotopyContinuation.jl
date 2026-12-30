using Test
using LinearAlgebra: ldiv!
using Random: MersenneTwister
using HomotopyContinuation
using HomotopyContinuation: ModelKit
using HomotopyContinuation.ModelKit: ComplexDF64, ComplexVec8
using HomotopyContinuation.LA:
    BatchQR, BatchSplitLU, ExtendedLU, SplitLU, SplitQR,
    batch_factorize!, batch_ldiv!, factorize!
using HomotopyContinuation.HCCore: DeflationOptions, DetourOptions, retarget_homotopy!
using HomotopyContinuation.Monodromy: MonodromyOptions

@testset "Public constructors infer" begin
    @testset "Options" begin
        @test @inferred(TrackerOptions()) isa TrackerOptions
        @test @inferred(EndgameOptions()) isa EndgameOptions
        @test @inferred(DeflationOptions()) isa DeflationOptions
        @test @inferred(DetourOptions()) isa DetourOptions
        @test @inferred(MonodromyOptions()) isa MonodromyOptions
    end

    @testset "rand_subspace" begin
        rng = MersenneTwister(1)
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; dim = 1)
        ) isa LinearSubspace{ComplexF64}
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; dim = 1, real = true, rng)
        ) isa LinearSubspace{Float64}
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; codim = 1, rng)
        ) isa LinearSubspace{ComplexF64}
    end
end

@testset "Core numerical kernels infer" begin
    @var x y a b
    F_sq = System([x^2 + y - 1, x * y - 0.5], [x, y])
    F_p = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    IS_sq = @inferred InterpretedSystem(F_sq)
    IS_p = @inferred InterpretedSystem(F_p)

    u = zeros(ComplexF64, 2)
    U = zeros(ComplexF64, 2, 2)
    xv = ComplexF64[0.7, -0.3]
    pv = ComplexF64[1.0, 0.0]
    qv = ComplexF64[2.0, 4.0]
    tx = ModelKit.TaylorVector{4}(ComplexF64, 2)
    tx[1] = (xv[1], 1.0 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)
    tx[2] = (xv[2], 0.5 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)

    @test @inferred(evaluate!(u, IS_sq, xv)) === u
    @test @inferred(evaluate_and_jacobian!(u, U, IS_sq, xv)) === nothing
    @test @inferred(taylor!(u, Val(3), IS_sq, tx)) === u
    @test @inferred(evaluate!(u, IS_p, xv, pv)) === u
    @test @inferred(evaluate_and_jacobian!(u, U, IS_p, xv, pv)) === nothing

    LU = @inferred SplitLU(2)
    A = ComplexF64[2.0 1.0; 1.0 3.0]
    bvec = ComplexF64[1.0, 2.0]
    @test @inferred(factorize!(LU, A)) === LU
    @test @inferred(ldiv!(u, LU, bvec)) === u

    QR = @inferred SplitQR(3, 2)
    A_qr = ComplexF64[2.0 1.0; 1.0 3.0; 0.5 -0.5]
    b_qr = ComplexF64[1.0, 2.0, 0.5]
    @test @inferred(factorize!(QR, A_qr)) === QR
    @test @inferred(ldiv!(u, QR, b_qr)) === u

    BLU = @inferred BatchSplitLU{8}(2)
    A8 = reshape([ComplexVec8(2.0), ComplexVec8(1.0), ComplexVec8(1.0), ComplexVec8(3.0)], 2, 2)
    b8 = [ComplexVec8(1.0), ComplexVec8(2.0)]
    x8 = similar(b8)
    @test @inferred(batch_factorize!(BLU, A8)) === BLU
    @test @inferred(batch_ldiv!(x8, BLU, b8)) === x8

    BQR = @inferred BatchQR{8}(3, 2)
    A_qr8 = reshape(
        [ComplexVec8(2.0), ComplexVec8(1.0), ComplexVec8(0.5), ComplexVec8(1.0), ComplexVec8(3.0), ComplexVec8(-0.5)],
        3, 2,
    )
    b_qr8 = [ComplexVec8(1.0), ComplexVec8(2.0), ComplexVec8(0.5)]
    @test @inferred(batch_factorize!(BQR, A_qr8)) === BQR
    @test @inferred(batch_ldiv!(x8, BQR, b_qr8)) === x8

    ELU = @inferred ExtendedLU{ComplexDF64}(2)
    A_dd = ComplexDF64.(A)
    b_dd = ComplexDF64.(bvec)
    x_dd = zeros(ComplexDF64, 2)
    @test @inferred(factorize!(ELU, A_dd)) === ELU
    @test @inferred(ldiv!(x_dd, ELU, b_dd)) === x_dd

    H = @inferred ParameterHomotopy(IS_p, pv, qv)
    @test @inferred(retarget_homotopy!(H, pv, qv)) === H

    T = @inferred Tracker(H)
    @test @inferred(track(T, ComplexF64[1.0, 1.0])) isa TrackerResult
    @test @inferred(Union{Nothing, NewtonResult}, newton(IS_sq, xv)) isa NewtonResult
end

@testset "Result accessors infer concretely" begin
    @var x y
    F = System([x^2 + y - 1, x * y - 0.5], [x, y])
    R = solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    @test R isa Result
    @test @inferred(solutions(R)) isa Vector{Vector{ComplexF64}}
    @test @inferred(real_solutions(R)) isa Vector{Vector{Float64}}
    @test @inferred(path_results(R)) isa Vector{PathResult}
    @test @inferred(nsolutions(R)) isa Int
    @test @inferred(nreal(R)) isa Int
    @test @inferred(nfinite(R)) isa Int
    @test @inferred(nsingular(R)) isa Int
    @test @inferred(nnonsingular(R)) isa Int

    C = certify(F, R; threading = false, show_progress = false)
    @test C isa CertificationResult
    @test @inferred(certificates(C)) isa Vector{SolutionCertificate}
    @test @inferred(ndistinct_certified(C)) isa Int
end
