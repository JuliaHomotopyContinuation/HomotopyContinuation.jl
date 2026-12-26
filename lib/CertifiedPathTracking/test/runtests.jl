using HomotopyContinuationCore
using CertifiedPathTracking
using Test

@testset "CertifiedPathTracking standalone" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    r = certify_path(F, [1.0 + 0im], [1.0 + 0im], [4.0 + 0im]; show_progress = false)
    @test r.certified
    @test r.end_box.center ≈ [2.0 + 0im] atol = 1e-6
end
