using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using PolyhedralHomotopy: PolyhedralHomotopy

@testset "ExplicitImports (PolyhedralHomotopy)" begin
    @test check_no_implicit_imports(PolyhedralHomotopy) === nothing
    @test check_no_stale_explicit_imports(PolyhedralHomotopy) === nothing
    @test check_all_explicit_imports_via_owners(PolyhedralHomotopy) === nothing
    @test check_all_explicit_imports_are_public(PolyhedralHomotopy) === nothing
end
