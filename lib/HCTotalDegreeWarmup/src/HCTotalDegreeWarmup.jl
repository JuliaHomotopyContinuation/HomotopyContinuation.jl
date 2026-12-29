module HCTotalDegreeWarmup

import HCPolyhedralSetupWarmup
import HCSolvePostWarmup
import HCTrackBatchWarmup
import HCTrackScalarWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.HCCore: solve
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py
                S_reg = ModelKit.System([_px^2 + _py - 1.0, _px * _py - 0.5], [_px, _py])
                redirect_stderr(devnull) do
                    solve(S_reg; start_system = :total_degree)
                end
                nothing
            end
        end
    end
end

end # module HCTotalDegreeWarmup
