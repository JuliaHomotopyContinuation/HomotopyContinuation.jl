module HCPolyhedralWarmup

import HCPolyhedralSetupWarmup
import HCSolvePostWarmup
import HCTrackBatchWarmup
import HCTrackScalarWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.HCCore:
    CertifyMode, ProgressMode, SolveOptions, real_solutions, solutions, solve
using HomotopyContinuationCore.StartSystems: AutoStartSystem
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pz _pw
                S_ss = ModelKit.System(
                    [_px^4 + _px * _py - 1.5, _py^2 + _px - 1.2],
                    [_px, _py],
                )
                opts_none = SolveOptions(;
                    seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                    certify = CertifyMode.NONE,
                )
                solve(S_ss, AutoStartSystem(), opts_none)
                S_torn = ModelKit.System(
                    [
                        _px + 2.0 * _py + 2.0 * _pz + 2.0 * _pw - 1.0,
                        _px^2 + _py^2 - _px,
                        2.0 * _px * _py + _pz^2 - _py,
                        2.0 * _px * _pz + 2.0 * _py * _pw - _pz,
                    ],
                    [_px, _py, _pz, _pw],
                )
                R = redirect_stderr(devnull) do
                    solve(S_torn)
                end
                solutions(R)
                real_solutions(R)
                io = IOContext(IOBuffer(), :color => false)
                show(io, MIME"text/plain"(), R)
                nothing
            end
        end
    end
end

end # module HCPolyhedralWarmup
