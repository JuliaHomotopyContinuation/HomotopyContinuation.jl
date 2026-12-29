using Test: @test, @testset

const QUALITY_DIR = @__DIR__

@testset "Quality checks" begin
    @testset "Load-time invalidations (fresh session)" begin
        cmd = `$(Base.julia_cmd()) --startup-file=no --color=yes --project=$(QUALITY_DIR) $(joinpath(QUALITY_DIR, "invalidations.jl"))`
        @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end

    include(joinpath(QUALITY_DIR, "aqua.jl"))
    include(joinpath(QUALITY_DIR, "explicit_imports.jl"))
    include(joinpath(QUALITY_DIR, "concrete_types.jl"))
end
