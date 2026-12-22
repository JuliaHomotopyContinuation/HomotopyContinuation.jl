using Test: @test, @testset
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using HomotopyContinuationCore: HomotopyContinuationCore

@testset "ExplicitImports (HomotopyContinuationCore)" begin
    @test check_no_implicit_imports(
        HomotopyContinuationCore; allow_unanalyzable = (HomotopyContinuationCore,),
    ) === nothing
    @test check_no_stale_explicit_imports(
        HomotopyContinuationCore; allow_unanalyzable = (HomotopyContinuationCore,),
    ) === nothing
end
