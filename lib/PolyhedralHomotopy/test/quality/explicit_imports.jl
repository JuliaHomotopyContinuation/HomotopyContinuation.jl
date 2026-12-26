using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using PolyhedralHomotopy: PolyhedralHomotopy

@testset "ExplicitImports (PolyhedralHomotopy)" begin
    @test check_no_implicit_imports(PolyhedralHomotopy) === nothing
    @test check_no_stale_explicit_imports(PolyhedralHomotopy) === nothing
end
