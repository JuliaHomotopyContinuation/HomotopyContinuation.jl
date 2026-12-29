module HCTrackScalarWarmup

import HCModelKitSimdWarmup
import HCModelKitWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.HCCore:
    EndgameTracker, OpaqueHomotopy, ParameterHomotopy, track
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        p0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im]
        p1 = ComplexF64[1.2 - 0.2im, 0.8 + 0.15im]
        r1 = p0[1]^(1 / 3)
        r2 = p0[2]^(1 / 3)
        x0 = ComplexF64[r1, r2]

        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pa _pb
                S2 = ModelKit.System(
                    [_px^3 - _pa, _py^3 - _pb];
                    variables = [_px, _py], parameters = [_pa, _pb],
                )
                F2 = ModelKit.InterpretedSystem(S2)
                H2 = ParameterHomotopy(F2, p0, p1)
                ET = EndgameTracker(OpaqueHomotopy(H2))
                track(ET, x0)
                nothing
            end
        end
    end
end

end # module HCTrackScalarWarmup
