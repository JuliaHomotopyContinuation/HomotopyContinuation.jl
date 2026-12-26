using Test
using JET: JET
using LinearAlgebra: ldiv!
using ModelKit: ModelKit, ComplexDF64, ComplexQD, Instruction, OpRun,
    execute_instructions!, execute_instructions_poly!
using HomotopyContinuationCore: HomotopyContinuationCore, SplitLU, factorize!,
    retarget_homotopy!
using HomotopyContinuationCore.Certification: wnorm
using PolyhedralHomotopy: PolyhedralHomotopy
using CertifiedPathTracking: CertifiedPathTracking
using MonodromyHomotopy: MonodromyHomotopy
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry
using HomotopyContinuation
using StrictMode: StrictMode
using StrictModeTest

include(joinpath(@__DIR__, "..", "helpers", "jet_analysis.jl"))
include(joinpath(@__DIR__, "..", "helpers", "strict_mode_analysis.jl"))
include(joinpath(@__DIR__, "..", "exemptions.jl"))

const TARGETS = (
    ModelKit,
    HomotopyContinuationCore,
    PolyhedralHomotopy,
    CertifiedPathTracking,
    MonodromyHomotopy,
    NumericalAlgebraicGeometry,
    HomotopyContinuation,
)

module StrictModeNegativeControl
    using HomotopyContinuation: InterpretedSystem, evaluate!

    unstable_box(r::Base.RefValue{Any}) = r[] + 1.0
    allocating_vec(n::Int) = zeros(Float64, n)
    always_throws(x::Int) = error("boom $x")

    function unstable_after_eval(
            u::Vector{ComplexF64}, F::InterpretedSystem, x::Vector{ComplexF64},
            r::Base.RefValue{Any},
        )
        evaluate!(u, F, x)
        return r[] + 1.0
    end
end

@testset "StrictMode negative controls" begin
    ts_findings = StrictModeTest.proof_findings(
        StrictModeNegativeControl.unstable_box, (Base.RefValue{Any},);
        guarantees = (:typestable,),
    )
    @test any(f -> f.status === :fail, ts_findings)

    alloc_findings = StrictModeTest.proof_findings(
        StrictModeNegativeControl.allocating_vec, (Int,);
        guarantees = (:noalloc,),
    )
    @test any(f -> f.status === :fail, alloc_findings)

    neg_targets = (TARGETS..., StrictModeNegativeControl)
    neg_pattern = r"^(lib/[^/]+/)?(src|ext)/|^test/quality/strict_mode/strict_mode\.jl$"

    # `typestable_failures` itself rejects unexempted dispatch, `Union{}` returns,
    # and unexempted instability combined with an exempt `evaluate!` barrier.
    @test !isempty(
        typestable_failures(
            StrictModeNegativeControl.unstable_box, (Base.RefValue{Any},),
            neg_targets, EXEMPTIONS; source_pattern = neg_pattern,
        )
    )
    @test !isempty(
        typestable_failures(
            StrictModeNegativeControl.always_throws, (Int,),
            neg_targets, EXEMPTIONS; source_pattern = neg_pattern,
        )
    )
    @test !isempty(
        typestable_failures(
            StrictModeNegativeControl.unstable_after_eval,
            (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64}, Base.RefValue{Any}),
            neg_targets, EXEMPTIONS; source_pattern = neg_pattern,
        )
    )
end

const STATIC_KERNEL_SIGNATURES = [
    (execute_instructions_poly!, (Vector{ComplexF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions_poly!, (Vector{ComplexDF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions_poly!, (Vector{ComplexQD}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions!, (Vector{ComplexF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions!, (Vector{ComplexDF64}, Vector{Instruction}, Vector{OpRun})),
    (wnorm, (Vector{ComplexF64}, Vector{Float64})),
    (factorize!, (SplitLU, Matrix{ComplexF64})),
    (ldiv!, (Vector{ComplexF64}, SplitLU, Vector{ComplexF64})),
    (retarget_homotopy!, (ParameterHomotopy{InterpretedSystem}, Vector{ComplexF64}, Vector{ComplexF64})),
]

const STATIC_PROOFS = StrictModeTest.test_signatures(
    STATIC_KERNEL_SIGNATURES;
    guarantees = (:typestable, :noalloc, :noboxing, :trim_compatible),
)
@info "StrictMode proved $(length(STATIC_PROOFS)) static kernel signature(s)"

const EVALUATOR_SIGNATURES = [
    (evaluate!, (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64})),
    (
        evaluate_and_jacobian!,
        (Vector{ComplexF64}, Matrix{ComplexF64}, InterpretedSystem, Vector{ComplexF64}),
    ),
    (evaluate!, (Vector{ComplexF64}, InterpretedSystem, Vector{ComplexF64}, Vector{ComplexF64})),
    (
        evaluate_and_jacobian!,
        (
            Vector{ComplexF64}, Matrix{ComplexF64}, InterpretedSystem,
            Vector{ComplexF64}, Vector{ComplexF64},
        ),
    ),
]

test_strict_mode_signatures(
    EVALUATOR_SIGNATURES, TARGETS, EXEMPTIONS;
    label = "core evaluators",
)
