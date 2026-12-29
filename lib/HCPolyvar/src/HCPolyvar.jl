module HCPolyvar

using DynamicPolynomials: @polyvar
import HCModelKitWarmup
import HomotopyContinuationModelKit
using HomotopyContinuationModelKit: ModelKit
import PrecompileTools

export @polyvar

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        PrecompileTools.@compile_workload begin
            let
                polyvar_route = () -> begin
                    @polyvar u v a b
                    ModelKit.System([u^2 + v - 1, u * v - 0.5])
                    ModelKit.System([u^2 - a, u * v - a + b]; variables = [u, v], parameters = [a, b])
                    nothing
                end
                precompile(polyvar_route, ())
            end
        end
    end
end

end # module HCPolyvar
