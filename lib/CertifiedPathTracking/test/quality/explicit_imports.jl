using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using CertifiedPathTracking: CertifiedPathTracking

@testset "ExplicitImports (CertifiedPathTracking)" begin
    @test check_no_implicit_imports(CertifiedPathTracking) === nothing
    @test check_no_stale_explicit_imports(CertifiedPathTracking) === nothing
end
