using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using MonodromyHomotopy: MonodromyHomotopy

@testset "ExplicitImports (MonodromyHomotopy)" begin
    @test check_no_implicit_imports(MonodromyHomotopy) === nothing
    @test check_no_stale_explicit_imports(MonodromyHomotopy) === nothing
    @test check_all_explicit_imports_via_owners(MonodromyHomotopy) === nothing
    @test check_all_explicit_imports_are_public(MonodromyHomotopy) === nothing
end
