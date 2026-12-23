using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using CertifiedPathTracking: CertifiedPathTracking

@testset "ExplicitImports (CertifiedPathTracking)" begin
    @test check_no_implicit_imports(CertifiedPathTracking) === nothing
    @test check_no_stale_explicit_imports(CertifiedPathTracking) === nothing
    @test check_all_explicit_imports_via_owners(CertifiedPathTracking) === nothing
    @test check_all_explicit_imports_are_public(CertifiedPathTracking) === nothing
end
