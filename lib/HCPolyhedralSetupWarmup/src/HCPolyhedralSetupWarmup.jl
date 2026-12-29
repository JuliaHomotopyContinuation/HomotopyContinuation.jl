module HCPolyhedralSetupWarmup

import HCModelKitSimdWarmup
import HCModelKitWarmup
import HCPolySubdivWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit, StartSystems
using HomotopyContinuationCore.HCCore: maybe_tear_system
import PrecompileTools
import Random

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pz _pw
                S_ss = ModelKit.System(
                    [_px^4 + _px * _py - 1.5, _py^2 + _px - 1.2],
                    [_px, _py],
                )
                st = StartSystems._analyze_start_strategy(
                    S_ss; start_system = :auto, only_torus = false, variable_groups = nothing,
                )
                sc, scaled_coeffs = StartSystems.compute_torus_scaling(st.supports, st.coeffs)
                StartSystems._build_ab_initio_start(
                    S_ss, st, sc, scaled_coeffs;
                    start_system = :auto, only_torus = false, balance = false,
                    rng = Random.Xoshiro(UInt32(1)), workers = 1,
                )
                S_torn = ModelKit.System(
                    [
                        _px + 2.0 * _py + 2.0 * _pz + 2.0 * _pw - 1.0,
                        _px^2 + _py^2 - _px,
                        2.0 * _px * _py + _pz^2 - _py,
                        2.0 * _px * _pz + 2.0 * _py * _pw - _pz,
                    ],
                    [_px, _py, _pz, _pw],
                )
                maybe_tear_system(S_torn; mode = :auto)
                nothing
            end
        end
    end
end

end # module HCPolyhedralSetupWarmup
