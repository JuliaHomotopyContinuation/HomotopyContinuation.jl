using Test
using JET: JET
using LinearAlgebra: ldiv!
using SemialgebraicSets: SemialgebraicSets
using ModelKit: ModelKit
using HomotopyContinuationCore: HomotopyContinuationCore, SplitLU, factorize!, retarget_homotopy!
using PolyhedralHomotopy: PolyhedralHomotopy
using CertifiedPathTracking: CertifiedPathTracking
using MonodromyHomotopy: MonodromyHomotopy
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry
using HomotopyContinuation

include(joinpath(dirname(dirname(@__DIR__)), "workloads", "workloads.jl"))
include(joinpath(@__DIR__, "helpers", "jet_analysis.jl"))
include(joinpath(@__DIR__, "exemptions.jl"))

const SEMIALGEBRAIC_EXT = Base.get_extension(
    HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt
)
const PACKAGES = (
    ModelKit,
    HomotopyContinuationCore,
    PolyhedralHomotopy,
    CertifiedPathTracking,
    MonodromyHomotopy,
    NumericalAlgebraicGeometry,
    HomotopyContinuation,
)
const TARGETS = (PACKAGES..., SEMIALGEBRAIC_EXT)

# Negative control: verify `unexempted_dispatch` catches dynamic dispatch and
# enforces callee-narrowed exemptions in an isolated local module.
module JETNegativeControl
    clean_add(x::Float64, y::Float64) = x + y
    dynamic_box(r::Base.RefValue{Any}) = r[] + 1.0
end

@static if isempty(VERSION.prerelease)
    @testset "JET negative controls" begin
        owners = (JETNegativeControl,)
        pattern = r"^test/quality/jet\.jl$"
        empty_ex = Dict{Tuple{Symbol, String, String}, String}()

        @test isempty(
            unexempted_dispatch(
                Tuple{typeof(JETNegativeControl.clean_add), Float64, Float64},
                owners, empty_ex; source_pattern = pattern,
            )
        )

        tt_dyn = Tuple{typeof(JETNegativeControl.dynamic_box), Base.RefValue{Any}}
        @test !isempty(unexempted_dispatch(tt_dyn, owners, empty_ex; source_pattern = pattern))

        wrong_callee = Dict((:dynamic_box, "test/quality/jet.jl", "Base") => "wrong callee")
        @test !isempty(unexempted_dispatch(tt_dyn, owners, wrong_callee; source_pattern = pattern))

        exact_ex = Dict((:dynamic_box, "test/quality/jet.jl", ":self") => "expected box")
        hit = Set{Tuple{Symbol, String, String}}()
        @test isempty(unexempted_dispatch(tt_dyn, owners, exact_ex, hit; source_pattern = pattern))
        @test (:dynamic_box, "test/quality/jet.jl", ":self") in hit
    end

    @testset "JET report_package" begin
        @test SEMIALGEBRAIC_EXT isa Module
        @testset "zero reports: $(nameof(mod))" for mod in (
                HomotopyContinuation, PolyhedralHomotopy, SEMIALGEBRAIC_EXT,
            )
            test_no_reports(JET.get_reports(JET.report_package(mod; target_modules = (mod,))))
        end

        @testset "zero UndefVarErrorReport: $(nameof(mod))" for mod in (
                ModelKit,
                HomotopyContinuationCore,
                CertifiedPathTracking,
                MonodromyHomotopy,
                NumericalAlgebraicGeometry,
            )
            reps = JET.get_reports(JET.report_package(mod; target_modules = (mod,)))
            test_no_reports(filter(r -> r isa JET.UndefVarErrorReport, reps))
        end
    end

    @testset "JET report_call on workloads" begin
        @testset "$name" for name in Workloads.workloads()
            tt = Tuple{typeof(Workloads.run), Val{name}}
            test_no_reports(JET.get_reports(JET.report_call(tt; target_modules = TARGETS)))
        end
    end

    @testset "JET report_opt on core numerical kernels" begin
        @var x y a b
        F_sq = System([x^2 + y - 1, x * y - 0.5], [x, y])
        F_p = System([x^2 - a, x * y - a + b], [x, y], [a, b])
        IS_sq = InterpretedSystem(F_sq)
        IS_p = InterpretedSystem(F_p)
        u = zeros(ComplexF64, 2)
        U = zeros(ComplexF64, 2, 2)
        xv = ComplexF64[0.7, -0.3]
        pv = ComplexF64[1.0, 0.0]
        qv = ComplexF64[2.0, 4.0]
        H = ParameterHomotopy(IS_p, pv, qv)
        LU = SplitLU(2)
        A = ComplexF64[2.0 1.0; 1.0 3.0]
        bvec = ComplexF64[1.0, 2.0]

        hit = Set{Tuple{Symbol, String, String}}()
        kernels = (
            ("evaluate!(InterpretedSystem)", Tuple{typeof(evaluate!), typeof(u), typeof(IS_sq), typeof(xv)}),
            (
                "evaluate_and_jacobian!(InterpretedSystem)",
                Tuple{typeof(evaluate_and_jacobian!), typeof(u), typeof(U), typeof(IS_sq), typeof(xv)},
            ),
            (
                "evaluate!(parametric InterpretedSystem)",
                Tuple{typeof(evaluate!), typeof(u), typeof(IS_p), typeof(xv), typeof(pv)},
            ),
            (
                "evaluate_and_jacobian!(parametric InterpretedSystem)",
                Tuple{typeof(evaluate_and_jacobian!), typeof(u), typeof(U), typeof(IS_p), typeof(xv), typeof(pv)},
            ),
            ("factorize!(SplitLU)", Tuple{typeof(factorize!), typeof(LU), typeof(A)}),
            ("ldiv!(SplitLU)", Tuple{typeof(ldiv!), typeof(u), typeof(LU), typeof(bvec)}),
            ("retarget_homotopy!(ParameterHomotopy)", Tuple{typeof(retarget_homotopy!), typeof(H), typeof(pv), typeof(qv)}),
        )
        @testset "$label" for (label, tt) in kernels
            test_no_reports(unexempted_dispatch(tt, TARGETS, EXEMPTIONS, hit))
        end

        @testset "every exemption is still reached" begin
            test_no_reports(sort!([k for k in keys(EXEMPTIONS) if k ∉ hit]))
        end
    end
else
    @warn "Skipping JET quality checks on Julia prerelease" VERSION
    @testset "JET (skipped on prerelease)" begin
        @test_skip false
    end
end
