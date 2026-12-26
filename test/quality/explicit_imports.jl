using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using HomotopyContinuation: HomotopyContinuation
using HomotopyContinuationCore: HomotopyContinuationCore
using PolyhedralHomotopy: PolyhedralHomotopy
using CertifiedPathTracking: CertifiedPathTracking
using MonodromyHomotopy: MonodromyHomotopy
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry
using SemialgebraicSets: SemialgebraicSets

# Internal bindings intentionally exposed on the umbrella module for `wasm/`,
# `SemialgebraicSetsExt`, and `test/compatibility/surface.jl`.
const ROOT_COMPAT_BINDINGS = (
    :Certification,
    :CertifiedTrackerWorkspace,
    :Checkpoints,
    :ComplexDF64,
    :ComplexQD,
    :DuplicateCache,
    :EXTENDED_TRACKING,
    :ExtPoint,
    :FiberPool,
    :LA,
    :LinearAlgebra,
    :Printing,
    :Progress,
    :SliceSolver,
    :Slices,
    :SplitLU,
    :ToricHomotopy,
    :ToricStartPoint,
    :USE_LAPACK,
    :WASM_PROFILE,
    :boxes_disjoint,
    :factorize!,
    :index_subsets,
    :quick_evaluator,
    :retarget_homotopy!,
    :with_exact_program,
)

@testset "ExplicitImports (HomotopyContinuation)" begin
    @test check_no_implicit_imports(
        HomotopyContinuation; allow_unanalyzable = (HomotopyContinuation,),
    ) === nothing
    @test check_no_stale_explicit_imports(
        HomotopyContinuation;
        allow_unanalyzable = (HomotopyContinuation,),
        ignore = ROOT_COMPAT_BINDINGS,
    ) === nothing
    @test check_all_explicit_imports_via_owners(HomotopyContinuation) === nothing
    @test check_all_explicit_imports_are_public(
        HomotopyContinuation; ignore = ROOT_COMPAT_BINDINGS,
    ) === nothing

    ext = Base.get_extension(HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt)
    @test ext isa Module
    @test check_no_implicit_imports(ext) === nothing
    @test check_no_stale_explicit_imports(ext) === nothing
    @test check_all_explicit_imports_via_owners(ext) === nothing
    @test check_all_explicit_imports_are_public(ext) === nothing
end

@testset "Umbrella exports match subpackages" begin
    exported_names(m) = Set(s for s in names(m) if Base.isexported(m, s))
    expected =
        exported_names(HomotopyContinuationCore) ∪
        exported_names(PolyhedralHomotopy) ∪
        exported_names(CertifiedPathTracking) ∪
        exported_names(MonodromyHomotopy) ∪
        exported_names(NumericalAlgebraicGeometry) ∪
        Set([:HomotopyContinuation, :ModelKit, Symbol("@polyvar")])
    @test exported_names(HomotopyContinuation) == expected
end
