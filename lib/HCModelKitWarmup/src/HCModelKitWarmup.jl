module HCModelKitWarmup

import HomotopyContinuationModelKit
using HomotopyContinuationModelKit: ModelKit
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        p0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im]
        x2 = ComplexF64[1.1 + 0.2im, 0.9 - 0.15im]
        u2 = zeros(ComplexF64, 2)
        U2 = zeros(ComplexF64, 2, 2)

        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pa _pb
                S2 = ModelKit.System(
                    [_px^3 - _pa, _py^3 - _pb];
                    variables = [_px, _py], parameters = [_pa, _pb],
                )
                F2 = ModelKit.InterpretedSystem(S2)
                W2 = ModelKit.worker_system(F2)
                ModelKit.evaluate!(u2, W2, x2, p0)
                ModelKit.evaluate_and_jacobian!(u2, U2, W2, x2, p0)
                ModelKit.analyze_system(S2)
                nothing
            end
        end
    end
end

end # module HCModelKitWarmup
