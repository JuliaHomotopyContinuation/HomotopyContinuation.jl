using HomotopyContinuation, Test

println("Julia ", VERSION, ", HomotopyContinuation ", pkgversion(HomotopyContinuation))
@testset "Public calls shared with v2.24.1" begin
    include("../public_api_comparison.jl")
    include("../public_geometry_comparison.jl")
    include("../public_tracking_comparison.jl")
    include("../public_modelkit_comparison.jl")
end
