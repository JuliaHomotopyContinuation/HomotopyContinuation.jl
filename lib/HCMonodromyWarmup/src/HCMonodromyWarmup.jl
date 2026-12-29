module HCMonodromyWarmup

import HCPolyhedralSetupWarmup
import HCSolvePostWarmup
import HCTrackBatchWarmup
import HCTrackScalarWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
import MonodromyHomotopy
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pa _pb
                Fm = ModelKit.System(
                    [_px^2 + _py^2 - _pa, _px - _py - _pb],
                    [_px, _py], [_pa, _pb],
                )
                M = redirect_stderr(devnull) do
                    MonodromyHomotopy.monodromy_solve(Fm, [[1.0, 0.0]], [1.0, 1.0])
                end
                io = IOContext(IOBuffer(), :color => false)
                show(io, MIME"text/plain"(), M)
                nothing
            end
        end
    end
end

end # module HCMonodromyWarmup
