using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using ModelKit: ModelKit

@testset "ExplicitImports (ModelKit)" begin
    @test check_no_implicit_imports(ModelKit) === nothing
    @test check_no_stale_explicit_imports(ModelKit) === nothing
end
