using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry

@testset "ExplicitImports (NumericalAlgebraicGeometry)" begin
    @test check_no_implicit_imports(NumericalAlgebraicGeometry) === nothing
    @test check_no_stale_explicit_imports(NumericalAlgebraicGeometry) === nothing
end
