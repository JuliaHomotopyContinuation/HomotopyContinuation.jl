using Test
using JET: JET
using LinearAlgebra: ldiv!
using HomotopyContinuation
using HomotopyContinuation.ModelKit:
    ComplexDF64, ComplexQD, Instruction, OpRun,
    execute_instructions!, execute_instructions_poly!
using HomotopyContinuation.LA: SplitLU, factorize!
using HomotopyContinuation.Certification: wnorm
using HomotopyContinuation.HCCore: retarget_homotopy!
using StrictMode: StrictMode
using StrictModeTest

include(joinpath(@__DIR__, "..", "helpers", "jet_analysis.jl"))
include(joinpath(@__DIR__, "..", "helpers", "strict_mode_analysis.jl"))
include(joinpath(@__DIR__, "..", "exemptions.jl"))

const HC = HomotopyContinuation
const TARGETS = (
    HC,
    HC.ModelKit,
    HC.ModelKit.Kernels,
    HC.LA,
    HC.Printing,
    HC.Progress,
    HC.Checkpoints,
    HC.Certification,
    HC.HCCore,
    HC.HCCore.SolveFrontend,
    HC.StartSystems,
    HC.StartSystems.Kernels,
    HC.PolyhedralHomotopy,
    HC.PolyhedralHomotopy.Kernels,
    HC.CertifiedPathTracking,
    HC.Monodromy,
    HC.NumericalAlgebraicGeometry,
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
    neg_pattern = r"^(src|ext)/|^test/quality/strict_mode/strict_mode\.jl$"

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

const TRIM_SAFE_KERNEL_SIGNATURES = [
    (execute_instructions_poly!, (Vector{ComplexF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions_poly!, (Vector{ComplexDF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions_poly!, (Vector{ComplexQD}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions!, (Vector{ComplexF64}, Vector{Instruction}, Vector{OpRun})),
    (execute_instructions!, (Vector{ComplexDF64}, Vector{Instruction}, Vector{OpRun})),
    (wnorm, (Vector{ComplexF64}, Vector{Float64})),
]

const TRIM_PROOFS = StrictModeTest.test_signatures(
    TRIM_SAFE_KERNEL_SIGNATURES;
    guarantees = (:typestable, :noalloc, :noboxing, :trim_compatible),
)
@info "StrictMode proved $(length(TRIM_PROOFS)) trim-compatible kernel signature(s)"

# Dimension-check throw strings in `dense_lu.jl` and `parameter_homotopy.jl`
# currently prevent stock-Base `:trim_compatible`; prove the other three
# compiled guarantees until those throw paths are outlined.
const NOALLOC_KERNEL_SIGNATURES = [
    (factorize!, (SplitLU, Matrix{ComplexF64})),
    (ldiv!, (Vector{ComplexF64}, SplitLU, Vector{ComplexF64})),
    (retarget_homotopy!, (ParameterHomotopy{InterpretedSystem}, Vector{ComplexF64}, Vector{ComplexF64})),
]

const NOALLOC_PROOFS = StrictModeTest.test_signatures(
    NOALLOC_KERNEL_SIGNATURES;
    guarantees = (:typestable, :noalloc, :noboxing),
)
@info "StrictMode proved $(length(NOALLOC_PROOFS)) zero-allocation kernel signature(s)"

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
