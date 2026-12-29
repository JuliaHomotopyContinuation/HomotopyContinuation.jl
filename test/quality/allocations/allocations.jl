using Test
using AllocCheck: DynamicDispatch, check_allocs
using LinearAlgebra: ldiv!
using Random: MersenneTwister, randn
using HomotopyContinuation
using HomotopyContinuation.ModelKit:
    ComplexDF64, ComplexQD, ComplexVec8, Instruction, OpRun, TaylorVector,
    execute_instructions!, execute_instructions_poly!
using HomotopyContinuation.LA:
    BatchQR, BatchSchurLU, BatchSplitLU, ExtendedLU, SchurLU, SplitLU, SplitQR,
    batch_factorize!, batch_ldiv!, factorize!
using HomotopyContinuation.Certification: wnorm
using HomotopyContinuation.HCCore:
    homotopy_eval!, homotopy_eval_and_jac!, retarget_homotopy!, set_segment!

include(joinpath(@__DIR__, "..", "exemptions.jl"))

const REPOSITORY = dirname(dirname(dirname(@__DIR__)))

# ---------------------------------------------------------------------------
# Structural filter for intentional Base.inferencebarrier boundaries
#
# Pure interpreter loops, linear algebra, norms, and homotopy retargeting are
# proved with raw `check_allocs`. Entry points that cross `_exec_stage!` reach
# an intentional `Base.inferencebarrier` isolating the non-polynomial branch
# from the polynomial hot path; `AllocCheck` flags that cold dynamic dispatch
# without allocating at runtime. A finding is accepted only when its innermost
# package frame is listed in `INFERENCE_BARRIER_BOUNDARIES` (derived from
# `exemptions.jl`) and the finding is a dynamic dispatch there.
# ---------------------------------------------------------------------------

function _is_exempt_barrier(a)::Bool
    a isa DynamicDispatch || return false
    isempty(a.backtrace) && return false
    sf = a.backtrace[1]
    path = replace(relpath(string(sf.file), REPOSITORY), '\\' => '/')
    return (sf.func, path) in INFERENCE_BARRIER_BOUNDARIES
end

function _unexempted_allocs(f, types; ignore_throw::Bool = true, quiet::Bool = false)
    allocs = check_allocs(f, types; ignore_throw)
    real = filter(!_is_exempt_barrier, allocs)
    if !isempty(real) && !quiet
        println(
            "  Found $(length(real)) unexempted allocation site(s) " *
                "($(length(allocs) - length(real)) exempt barrier site(s) filtered):"
        )
        for a in real
            println("    ", a)
        end
    end
    return real
end

# ---------------------------------------------------------------------------
# Negative controls
# ---------------------------------------------------------------------------

module AllocCheckNegativeControl
    using HomotopyContinuation: InterpretedSystem, evaluate!

    allocating_vec(n::Int) = zeros(Float64, n)

    function allocating_after_eval(u::Vector{ComplexF64}, F::InterpretedSystem, x::Vector{ComplexF64})
        evaluate!(u, F, x)
        return zeros(Float64, length(u))
    end
end

@testset "AllocCheck negative controls" begin
    @test !isempty(_unexempted_allocs(AllocCheckNegativeControl.allocating_vec, (Int,); quiet = true))
    @test !isempty(
        _unexempted_allocs(
            AllocCheckNegativeControl.allocating_after_eval,
            (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64});
            quiet = true,
        )
    )
end

# ---------------------------------------------------------------------------
# Static zero-allocation proofs (unfiltered)
# ---------------------------------------------------------------------------

@testset "AllocCheck: zero-allocation pure kernels (unfiltered)" begin
    @testset "ModelKit instruction loops" begin
        for T in (ComplexF64, ComplexDF64, ComplexQD)
            @test isempty(
                check_allocs(
                    execute_instructions_poly!,
                    (Vector{T}, Vector{Instruction}, Vector{OpRun});
                    ignore_throw = true,
                )
            )
        end
        for T in (ComplexF64, ComplexDF64)
            @test isempty(
                check_allocs(
                    execute_instructions!,
                    (Vector{T}, Vector{Instruction}, Vector{OpRun});
                    ignore_throw = true,
                )
            )
        end
    end

    @testset "Norms and linear algebra" begin
        @test isempty(
            check_allocs(wnorm, (Vector{ComplexF64}, Vector{Float64}); ignore_throw = true)
        )
        for (f, tt) in (
                (factorize!, (SplitLU, Matrix{ComplexF64})),
                (ldiv!, (Vector{ComplexF64}, SplitLU, Vector{ComplexF64})),
                (factorize!, (SplitQR, Matrix{ComplexF64})),
                (ldiv!, (Vector{ComplexF64}, SplitQR, Vector{ComplexF64})),
                (batch_factorize!, (BatchSplitLU{8}, Matrix{ComplexVec8})),
                (batch_ldiv!, (Vector{ComplexVec8}, BatchSplitLU{8}, Vector{ComplexVec8})),
                (batch_factorize!, (BatchQR{8}, Matrix{ComplexVec8})),
                (batch_ldiv!, (Vector{ComplexVec8}, BatchQR{8}, Vector{ComplexVec8})),
                (factorize!, (SchurLU, Matrix{ComplexF64})),
                (ldiv!, (Vector{ComplexF64}, SchurLU, Vector{ComplexF64})),
                (batch_factorize!, (BatchSchurLU{8}, Matrix{ComplexVec8})),
                (batch_ldiv!, (Vector{ComplexVec8}, BatchSchurLU{8}, Vector{ComplexVec8})),
                (factorize!, (ExtendedLU{ComplexDF64}, Matrix{ComplexDF64})),
                (ldiv!, (Vector{ComplexDF64}, ExtendedLU{ComplexDF64}, Vector{ComplexDF64})),
                (factorize!, (ExtendedLU{ComplexQD}, Matrix{ComplexQD})),
                (ldiv!, (Vector{ComplexQD}, ExtendedLU{ComplexQD}, Vector{ComplexQD})),
            )
            @test isempty(check_allocs(f, tt; ignore_throw = true))
        end
    end

    @testset "Homotopy retargeting" begin
        @test isempty(
            check_allocs(
                retarget_homotopy!,
                (ParameterHomotopy{InterpretedSystem}, Vector{ComplexF64}, Vector{ComplexF64});
                ignore_throw = true,
            )
        )
    end
end

# ---------------------------------------------------------------------------
# Static proofs across the exempt _exec_stage! inference barrier
# ---------------------------------------------------------------------------

@testset "AllocCheck: zero-allocation interpreted evaluation" begin
    @test isempty(
        _unexempted_allocs(
            evaluate!, (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64})
        )
    )
    @test isempty(
        _unexempted_allocs(
            evaluate_and_jacobian!,
            (Vector{ComplexF64}, Matrix{ComplexF64}, InterpretedSystem, Vector{ComplexF64}),
        )
    )
    @test isempty(
        _unexempted_allocs(
            evaluate!,
            (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64}, Vector{ComplexF64}),
        )
    )
    @test isempty(
        _unexempted_allocs(
            evaluate_and_jacobian!,
            (
                Vector{ComplexF64}, Matrix{ComplexF64}, InterpretedSystem,
                Vector{ComplexF64}, Vector{ComplexF64},
            ),
        )
    )
end

# ---------------------------------------------------------------------------
# Runtime zero-allocation verification of core mutating entry points
# ---------------------------------------------------------------------------

eval_allocs(u, F, x) = @allocated evaluate!(u, F, x)
jac_allocs(u, U, F, x) = @allocated evaluate_and_jacobian!(u, U, F, x)
taylor_allocs(u, v::Val, F, tx) = @allocated taylor!(u, v, F, tx)
eval_param_allocs(u, F, x, p) = @allocated evaluate!(u, F, x, p)
jac_param_allocs(u, U, F, x, p) = @allocated evaluate_and_jacobian!(u, U, F, x, p)
factorize_allocs(LU, A) = @allocated factorize!(LU, A)
ldiv_allocs(u, LU, b) = @allocated ldiv!(u, LU, b)
retarget_allocs(H, p, q) = @allocated retarget_homotopy!(H, p, q)
segment_allocs(seg, H, t0, t1) = @allocated set_segment!(seg, H, t0, t1)
heval_allocs(u, H, seg, x, t) = @allocated homotopy_eval!(u, H, seg, x, t)
hjac_allocs(u, U, H, seg, x, t) = @allocated homotopy_eval_and_jac!(u, U, H, seg, x, t)

@testset "Runtime zero allocations on mutating hot paths" begin
    @var x y p_a p_b
    F_sq = System([x^2 + y - 1, x * y - 0.5], [x, y])
    F_p = System([x^2 - p_a, x * y - p_a + p_b], [x, y], [p_a, p_b])
    IS_sq = InterpretedSystem(F_sq)
    IS_p = InterpretedSystem(F_p)
    u = zeros(ComplexF64, 2)
    U = zeros(ComplexF64, 2, 2)
    xv = ComplexF64[0.7, -0.3]
    pv = ComplexF64[1.0, 0.0]
    qv = ComplexF64[2.0, 4.0]
    tx3 = TaylorVector{4}(ComplexF64, 2)
    tx3[1] = (xv[1], 1.0 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)
    tx3[2] = (xv[2], 0.5 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)

    H = ParameterHomotopy(IS_p, pv, qv)
    T = Tracker(H)
    rng = MersenneTwister(0x1357)
    LU = SplitLU(2)
    A = randn(rng, ComplexF64, 2, 2)
    b = randn(rng, ComplexF64, 2)

    # Warmup
    eval_allocs(u, IS_sq, xv)
    jac_allocs(u, U, IS_sq, xv)
    taylor_allocs(u, Val(3), IS_sq, tx3)
    eval_param_allocs(u, IS_p, xv, pv)
    jac_param_allocs(u, U, IS_p, xv, pv)
    factorize_allocs(LU, A)
    ldiv_allocs(u, LU, b)
    retarget_allocs(H, pv, qv)
    segment_allocs(T.seg, T.homotopy, 1.0, 0.0)
    heval_allocs(u, T.homotopy, T.seg, xv, 0.5)
    hjac_allocs(u, U, T.homotopy, T.seg, xv, 0.5)

    @test eval_allocs(u, IS_sq, xv) == 0
    @test jac_allocs(u, U, IS_sq, xv) == 0
    @test taylor_allocs(u, Val(3), IS_sq, tx3) == 0
    @test eval_param_allocs(u, IS_p, xv, pv) == 0
    @test jac_param_allocs(u, U, IS_p, xv, pv) == 0
    @test factorize_allocs(LU, A) == 0
    @test ldiv_allocs(u, LU, b) == 0
    @test retarget_allocs(H, pv, qv) == 0
    @test segment_allocs(T.seg, T.homotopy, 1.0, 0.0) == 0
    @test heval_allocs(u, T.homotopy, T.seg, xv, 0.5) == 0
    @test hjac_allocs(u, U, T.homotopy, T.seg, xv, 0.5) == 0
end
