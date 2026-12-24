using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_are_public,
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_stale_explicit_imports
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry

@testset "ExplicitImports (NumericalAlgebraicGeometry)" begin
    @test check_no_implicit_imports(NumericalAlgebraicGeometry) === nothing
    @test check_no_stale_explicit_imports(NumericalAlgebraicGeometry) === nothing
    @test check_all_explicit_imports_via_owners(NumericalAlgebraicGeometry) === nothing
    @test check_all_explicit_imports_are_public(NumericalAlgebraicGeometry) === nothing
end
