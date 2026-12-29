module HCCertifyTornWarmup

import HCPolyhedralSetupWarmup
import HCSolvePostWarmup
import HCTrackBatchWarmup
import HCTrackScalarWarmup
import HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.Certification: certify
using HomotopyContinuationCore.HCCore:
    CertifyMode, CertifyOptions, ProgressMode, SolveOptions, Solver, result_iterator,
    solutions, solve, solve_many
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        p0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im]
        p1 = ComplexF64[1.2 - 0.2im, 0.8 + 0.15im]
        r1 = p0[1]^(1 / 3)
        r2 = p0[2]^(1 / 3)
        ω = cis(2π / 3)
        starts2 = Vector{ComplexF64}[ComplexF64[r1, r2], ComplexF64[r1 * ω, r2]]

        PrecompileTools.@compile_workload begin
            ModelKit.with_arena() do
                ModelKit.@var _px _py _pa _pb
                opts_pc = SolveOptions(;
                    seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                    certify = CertifyMode.NONE,
                )
                S2 = ModelKit.System(
                    [_px^3 - _pa, _py^3 - _pb];
                    variables = [_px, _py], parameters = [_pa, _pb],
                )
                solve_many(S2, starts2, [p1, p0], opts_pc; start_parameters = p0)
                R_p = solve(
                    S2, starts2;
                    start_parameters = p0, target_parameters = p1,
                    seed = UInt32(1), show_progress = false,
                )
                cert_opts = CertifyOptions(; threading = false, progress = ProgressMode.OFF)
                C_p = certify(S2, R_p, cert_opts; target_parameters = p1)
                io = IOContext(IOBuffer(), :color => false)
                show(io, MIME"text/plain"(), C_p)
                collect(
                    solutions(
                        result_iterator(
                            S2, starts2, opts_pc;
                            start_parameters = p0, target_parameters = p1,
                        )
                    )
                )

                Fp = ModelKit.System(
                    [_px^2 - _pa, _px * _py - _pa + _pb],
                    [_px, _py], [_pa, _pb],
                )
                redirect_stderr(devnull) do
                    solve(
                        Fp, [[1.0, 1.0]];
                        start_parameters = [1.0, 0.0],
                        target_parameters = [2.0, 4.0],
                    )
                    solve(
                        Fp, [[1.0, 1.0]];
                        start_parameters = [1.0, 0.0],
                        target_parameters = [[2.0, 4.0], [3.0, 1.0]],
                    )
                    Sv = Solver(Fp; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
                    solve(Sv, [[1.0, 1.0]])
                    S_c = ModelKit.System([_px^2 + _py - 1.0, _px * _py - 0.5], [_px, _py])
                    R_c = solve(S_c; start_system = :total_degree, show_progress = false)
                    certify(S_c, R_c)
                end
                nothing
            end
        end
    end
end

end # module HCCertifyTornWarmup
