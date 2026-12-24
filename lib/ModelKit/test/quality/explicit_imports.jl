using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using ModelKit: ModelKit

@testset "ExplicitImports (ModelKit)" begin
    @test check_no_implicit_imports(ModelKit) === nothing
    @test check_no_stale_explicit_imports(ModelKit) === nothing
    @test check_all_explicit_imports_via_owners(ModelKit) === nothing
    @test check_all_explicit_imports_are_public(ModelKit) === nothing
end
