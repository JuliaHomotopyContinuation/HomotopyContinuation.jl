module HCSolvePostWarmup

import HCModelKitSimdWarmup
import HCModelKitWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.Certification:
    DuplicateCache, certify_cache, certify_endpoint!, duplicates!, newton_estimate!
using HomotopyContinuationCore.HCCore:
    CertifyMode, OpaqueHomotopy, ParameterHomotopy, PathResult, ProgressMode,
    SolveOptions, TrackerResult, clusters, endpoint_conflicts, regular_conflicts
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        p1 = ComplexF64[1.2 - 0.2im, 0.8 + 0.15im]
        r1 = p1[1]^(1 / 3)
        r2 = p1[2]^(1 / 3)
        ω = cis(2π / 3)
        xs = Vector{ComplexF64}[ComplexF64[r1, r2], ComplexF64[r1 * ω, r2]]
        recs = PathResult[
            PathResult(1, :success, xs[1], 1, TrackerResult[], :none, :regular, 1, 0, nothing),
            PathResult(2, :success, xs[2], 1, TrackerResult[], :none, :regular, 1, 0, nothing),
        ]

        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pa _pb
                SolveOptions(;
                    seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                    certify = CertifyMode.NONE,
                )
                S2 = ModelKit.System(
                    [_px^3 - _pa, _py^3 - _pb];
                    variables = [_px, _py], parameters = [_pa, _pb],
                )
                F2 = ModelKit.InterpretedSystem(S2)
                duplicates!(F2, xs, p1)
                cc = certify_cache(F2)
                cc === nothing || certify_endpoint!(cc, xs[1], p1, 1; level = :mild)

                S_np = ModelKit.System([_px^3 - 1.0, _py^3 - 1.0], [_px, _py])
                F_np = ModelKit.InterpretedSystem(S_np)
                duplicates!(F_np, xs, nothing)
                dc_np = DuplicateCache(F_np)
                newton_estimate!(dc_np, xs[1], nothing, Float64[1.0, 1.0])
                dc_p = DuplicateCache(F2)
                newton_estimate!(dc_p, xs[1], p1, Float64[1.0, 1.0])
                clusters(xs, Int[1, 2]; rtol = 1.0e-6, σ = Float64[1.0, 1.0])
                clusters(xs, Int[1, 2]; rtol = 1.0e-6)
                H_op = OpaqueHomotopy(ParameterHomotopy(F2, p1, p1))
                endpoint_conflicts(OpaqueHomotopy[H_op], recs, 1.0e-6, p1, 0.1; dup_caches = nothing)
                regular_conflicts(OpaqueHomotopy[H_op], recs, 1.0e-6, nothing; dup_caches = nothing)
                nothing
            end
        end
    end
end

end # module HCSolvePostWarmup
