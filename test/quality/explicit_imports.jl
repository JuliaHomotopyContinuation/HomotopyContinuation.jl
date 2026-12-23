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

# Internal bindings intentionally exposed on the umbrella module for `wasm/` and
# integration tests that qualify `HomotopyContinuation.<name>`.
const ROOT_COMPAT_BINDINGS = (
    Symbol("@endgame_route"),
    :ComplexDF64,
    :ComplexQD,
    :DuplicateCache,
    :EXTENDED_TRACKING,
    :ExtPoint,
    :ExtendedLU,
    :FiberPool,
    :SplitLU,
    :USE_LAPACK,
    :WASM_PROFILE,
    :_ChartSymmetryAction,
    :_ENDGAME_ROUTES,
    :_chart_groups,
    :_chart_scaling,
    :_chart_starts,
    :_clear_pool!,
    :_commit_numerical_candidate!,
    :_components_by_dimension,
    :_generic_base_parameters,
    :_has_charts,
    :_homogeneous_chart,
    :_index_subsets,
    :_least_squares_factor,
    :_least_squares_solve,
    :_make_petal_with_sampler,
    :_monodromy_stopping,
    :_normalize_start,
    :_normalize_symmetry,
    :_numerical_rank,
    :_prepare_candidate,
    :_print_block,
    :_print_header,
    :_qd_segment!,
    :_relative_trace_error,
    :_slice_system,
    :_unwrap_modelkit_system,
    :_wnorm_diff,
    :_worker_count,
    :factorize!,
    :has_worker_homotopy,
    :read_checkpoint,
    :retarget_homotopy!,
    :track_line,
    :worker_system,
    :write_checkpoint!,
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
        Set([:HomotopyContinuation])
    @test exported_names(HomotopyContinuation) == expected
end
