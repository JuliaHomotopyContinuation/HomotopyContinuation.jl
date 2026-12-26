using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using MonodromyHomotopy: MonodromyHomotopy

@testset "ExplicitImports (MonodromyHomotopy)" begin
    @test check_no_implicit_imports(MonodromyHomotopy) === nothing
    @test check_no_stale_explicit_imports(MonodromyHomotopy) === nothing
end
