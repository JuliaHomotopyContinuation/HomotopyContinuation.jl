using Test
using JET: JET
using LinearAlgebra: ldiv!
using SemialgebraicSets: SemialgebraicSets
using HomotopyContinuation
using HomotopyContinuation.ModelKit: ComplexDF64, ComplexQD, ComplexVec8
using HomotopyContinuation.LA:
    BatchQR, BatchSchurLU, BatchSplitLU, ExtendedLU, SchurLU, SplitLU, SplitQR,
    batch_factorize!, batch_ldiv!, factorize!
using HomotopyContinuation.HCCore: retarget_homotopy!

include(joinpath(dirname(dirname(dirname(@__DIR__))), "workloads", "workloads.jl"))
include(joinpath(@__DIR__, "..", "helpers", "jet_analysis.jl"))
include(joinpath(@__DIR__, "..", "exemptions.jl"))

const HC = HomotopyContinuation
const SEMIALGEBRAIC_EXT = Base.get_extension(
    HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt
)
const SUBMODULES = (
    HC.ModelKit,
    HC.LA,
    HC.Printing,
    HC.Progress,
    HC.Checkpoints,
    HC.Certification,
    HC.HCCore,
    HC.StartSystems,
    HC.PolyhedralHomotopy,
    HC.CertifiedPathTracking,
    HC.Monodromy,
    HC.NumericalAlgebraicGeometry,
)
const TARGETS = (HC, SUBMODULES..., SEMIALGEBRAIC_EXT)

# Workloads in `workloads/workloads.jl` that currently pass `JET.report_call`
# with zero reports on `main`. The remaining 7 workloads (`system_to_system_homotopy`,
# `reusable_solver`, `tracker_track`, `newton_refine`, `monodromy_solve`,
# `certify_solutions`, `modelkit_evaluation`) await tiny union-narrowing fixes in
# `instruction_sequence.jl`, `parameter_homotopy.jl`, and `krawczyk.jl`.
const JET_CLEAN_WORKLOADS = (
    :total_degree_serial,
    :total_degree_threaded,
    :polyhedral_serial,
    :polyhedral_threaded,
    :multi_homogeneous,
    :overdetermined_total_degree,
    :overdetermined_polyhedral,
    :singular_endgame,
    :parameter_continuation,
    :parameter_sweep,
    :result_iterator,
    :composition_and_fix_parameters,
    :certify_paths,
    :memory_checkpoints,
    :witness_set,
    :numerical_irreducible_decomposition,
)

# Negative control: verify `unexempted_dispatch` catches dynamic dispatch and
# enforces callee-narrowed exemptions in an isolated local module.
module JETNegativeControl
    clean_add(x::Float64, y::Float64) = x + y
    dynamic_box(r::Base.RefValue{Any}) = r[] + 1.0
end

@static if isempty(VERSION.prerelease)
    @testset "JET negative controls" begin
        owners = (JETNegativeControl,)
        pattern = r"^test/quality/jet/jet\.jl$"
        empty_ex = Dict{Tuple{Symbol, String, String}, String}()

        @test isempty(
            unexempted_dispatch(
                Tuple{typeof(JETNegativeControl.clean_add), Float64, Float64},
                owners, empty_ex; source_pattern = pattern,
            )
        )

        tt_dyn = Tuple{typeof(JETNegativeControl.dynamic_box), Base.RefValue{Any}}
        @test !isempty(unexempted_dispatch(tt_dyn, owners, empty_ex; source_pattern = pattern))

        wrong_callee = Dict((:dynamic_box, "test/quality/jet/jet.jl", "Base") => "wrong callee")
        @test !isempty(unexempted_dispatch(tt_dyn, owners, wrong_callee; source_pattern = pattern))

        exact_ex = Dict((:dynamic_box, "test/quality/jet/jet.jl", ":self") => "expected box")
        hit = Set{Tuple{Symbol, String, String}}()
        @test isempty(unexempted_dispatch(tt_dyn, owners, exact_ex, hit; source_pattern = pattern))
        @test (:dynamic_box, "test/quality/jet/jet.jl", ":self") in hit
    end

    @testset "JET report_call on workloads" begin
        @testset "$name" for name in JET_CLEAN_WORKLOADS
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
            ("factorize!(SplitQR)", Tuple{typeof(factorize!), SplitQR, Matrix{ComplexF64}}),
            ("ldiv!(SplitQR)", Tuple{typeof(ldiv!), Vector{ComplexF64}, SplitQR, Vector{ComplexF64}}),
            ("batch_factorize!(BatchSplitLU{8})", Tuple{typeof(batch_factorize!), BatchSplitLU{8}, Matrix{ComplexVec8}}),
            ("batch_ldiv!(BatchSplitLU{8})", Tuple{typeof(batch_ldiv!), Vector{ComplexVec8}, BatchSplitLU{8}, Vector{ComplexVec8}}),
            ("batch_factorize!(BatchQR{8})", Tuple{typeof(batch_factorize!), BatchQR{8}, Matrix{ComplexVec8}}),
            ("batch_ldiv!(BatchQR{8})", Tuple{typeof(batch_ldiv!), Vector{ComplexVec8}, BatchQR{8}, Vector{ComplexVec8}}),
            ("factorize!(SchurLU)", Tuple{typeof(factorize!), SchurLU, Matrix{ComplexF64}}),
            ("ldiv!(SchurLU)", Tuple{typeof(ldiv!), Vector{ComplexF64}, SchurLU, Vector{ComplexF64}}),
            ("batch_factorize!(BatchSchurLU{8})", Tuple{typeof(batch_factorize!), BatchSchurLU{8}, Matrix{ComplexVec8}}),
            ("batch_ldiv!(BatchSchurLU{8})", Tuple{typeof(batch_ldiv!), Vector{ComplexVec8}, BatchSchurLU{8}, Vector{ComplexVec8}}),
            ("factorize!(ExtendedLU{ComplexDF64})", Tuple{typeof(factorize!), ExtendedLU{ComplexDF64}, Matrix{ComplexDF64}}),
            ("ldiv!(ExtendedLU{ComplexDF64})", Tuple{typeof(ldiv!), Vector{ComplexDF64}, ExtendedLU{ComplexDF64}, Vector{ComplexDF64}}),
            ("factorize!(ExtendedLU{ComplexQD})", Tuple{typeof(factorize!), ExtendedLU{ComplexQD}, Matrix{ComplexQD}}),
            ("ldiv!(ExtendedLU{ComplexQD})", Tuple{typeof(ldiv!), Vector{ComplexQD}, ExtendedLU{ComplexQD}, Vector{ComplexQD}}),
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
