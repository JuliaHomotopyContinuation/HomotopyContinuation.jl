using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using HomotopyContinuationCore:
    HomotopyContinuationCore, CertifyMode, DetourMode, EndgameMode,
    NormalizePath, PathKind, ScalingMode, SolveProfile, SolveTargets,
    TearingMode, VerifyMode

const ENUMX_MODULES = (
    HomotopyContinuationCore,
    SolveTargets, SolveProfile, VerifyMode, CertifyMode,
    TearingMode, ScalingMode, NormalizePath, PathKind,
    EndgameMode, DetourMode,
)

@testset "ExplicitImports (HomotopyContinuationCore)" begin
    @test check_no_implicit_imports(
        HomotopyContinuationCore; allow_unanalyzable = ENUMX_MODULES,
    ) === nothing
    @test check_no_stale_explicit_imports(
        HomotopyContinuationCore; allow_unanalyzable = ENUMX_MODULES,
    ) === nothing
    @test check_all_explicit_imports_via_owners(HomotopyContinuationCore) === nothing
    @test check_all_explicit_imports_are_public(HomotopyContinuationCore) === nothing
end
