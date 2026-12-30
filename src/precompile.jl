# PrecompileTools workload (respects local `"precompile_workload" => false` and
# global `PrecompileTools` `"precompile_workloads" => false` preferences).
#
# Hybrid strategy:
# 1. Run a minimal runtime workload inside `ModelKit.with_arena()` (so zero
#    temporary DAG nodes serialize into `ModelKit.ARENA`) covering only the core
#    hot paths (`ParameterHomotopy`, `solve_many`, `Polyhedral`, `TotalDegree`,
#    `CertifyMode.NONE`, F64 `certify`, tearing, `result_iterator`, and 2-root
#    `Monodromy`). Executing tiny instances keeps `@cold` barriers intact,
#    avoiding static-inference fan-out into cold start systems and QD/Arblib fallbacks.
# 2. Use static `precompile(polyvar_route, ())` for `@polyvar` lowering.
import PrecompileTools

PrecompileTools.@setup_workload begin
    p0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im]
    p1 = ComplexF64[1.2 - 0.2im, 0.8 + 0.15im]
    r1 = p0[1]^(1 / 3)
    r2 = p0[2]^(1 / 3)
    ω = cis(2π / 3)
    starts8 = Vector{ComplexF64}[
        ComplexF64[r1 * ω^i, r2 * ω^j] for i in 0:2 for j in 0:2
    ][1:8]

    PrecompileTools.@compile_workload begin
        ModelKit.with_arena() do
            ModelKit.@var _px _py _pz _pw _pa _pb
            S2 = ModelKit.System(
                [_px^3 - _pa, _py^3 - _pb];
                variables = [_px, _py], parameters = [_pa, _pb],
            )
            F2 = ModelKit.InterpretedSystem(S2)
            H2 = ParameterHomotopy(F2, p0, p1)

            opts_pc = SolveOptions(; seed = UInt32(1), threading = false, progress = ProgressMode.OFF)
            opts_none = SolveOptions(;
                seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                certify = CertifyMode.NONE,
            )
            opts_mild = SolveOptions(;
                seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                certify = CertifyMode.MILD,
            )

            R2 = solve(H2, starts8, opts_mild)
            solutions(R2)
            real_solutions(R2)
            io = IOContext(IOBuffer(), :color => false)
            show(io, MIME"text/plain"(), R2)

            # Tiny 2-target `solve_many` warms `Solver`, `_build_solver_pool`, and `_retarget_pool!`.
            solve_many(S2, starts8[1:2], [p1, p0], opts_pc; start_parameters = p0)

            # Tiny 2×2 sparse polynomial (8 roots >= BATCH_W, unit-scale coefficients so
            # `_unified_archimedean_subdivision` uses `fine_mixed_cells` without compiling a
            # duplicate `fine_refinement` Int64 copy of MixedSubdivisions): warms 8-wide SIMD,
            # TorusScaling, AutoStartSystem, Polyhedral/ToricHomotopy vtables, and `CertifyMode.NONE`.
            S_ss = ModelKit.System(
                [_px^4 + _px * _py - 1.5, _py^2 + _px - 1.2],
                [_px, _py],
            )
            R_ss = solve(S_ss, AutoStartSystem(), opts_none)

            # Tiny F64 ball `certify` warms Krawczyk certification without triggering QD/Arblib fallbacks.
            cert_opts = CertifyOptions(; threading = false, progress = ProgressMode.OFF)
            C_ss = certify(S_ss, R_ss, cert_opts)
            show(io, MIME"text/plain"(), C_ss)

            # Tiny 4×4 linear-coupled system (8 roots) triggers `maybe_tear_system !== nothing`
            # so torn ab-initio solving (e.g. Katsura-n) has no cold tearing spike.
            S_torn = ModelKit.System(
                [
                    _px + 2.0 * _py + 2.0 * _pz + 2.0 * _pw - 1.0,
                    _px^2 + _py^2 - _px,
                    2.0 * _px * _py + _pz^2 - _py,
                    2.0 * _px * _pz + 2.0 * _py * _pw - _pz,
                ],
                [_px, _py, _pz, _pw],
            )
            solve(S_torn, AutoStartSystem(), opts_pc)

            # Tiny 2×2 system with 1 path at infinity on TotalDegree (3 finite roots + 1 chart-confirmed
            # infinity): warms TotalDegree, default threading=true, `result_iterator`, and the lean
            # `try_chart_confirm!` infinity path without pulling MultiHomogeneous, power_series_endgame,
            # cauchy_endgame, or Arblib into the pkgimage.
            S_inf = ModelKit.System([_px^2 + _py - 1.0, _px * _py - 0.5], [_px, _py])
            solve(S_inf, TotalDegree(), SolveOptions(; seed = UInt32(1), progress = ProgressMode.OFF))
            collect(solutions(result_iterator(S_inf, TotalDegree(), opts_pc)))

            # Tiny 2-root monodromy system (single worker, progress off): warms Monodromy vtables & FiberPool.
            Fm = ModelKit.System(
                [_px^2 + _py^2 - _pa, _px - _py - _pb];
                variables = [_px, _py], parameters = [_pa, _pb],
            )
            M = monodromy_solve(
                Fm, [[1.0, 0.0]], [1.0, 1.0],
                MonodromyOptions(; seed = UInt32(1), workers = 1);
                progress = false,
            )
            show(io, MIME"text/plain"(), M)
            nothing
        end

        let
            polyvar_route = () -> begin
                @polyvar u v a b
                System([u^2 + v - 1, u * v - 0.5])
                System([u^2 - a, u * v - a + b]; variables = [u, v], parameters = [a, b])
                nothing
            end

            precompile(polyvar_route, ())
        end
    end
end
