# PrecompileTools workload (respects local `"precompile_workload" => false` and
# global `PrecompileTools` `"precompile_workloads" => false` preferences).
#
# Hybrid strategy:
# 1. Run a minimal runtime workload inside `ModelKit.with_arena()` (so zero
#    temporary DAG nodes serialize into `ModelKit.ARENA`) covering only the core
#    paths that cross `OpaqueHomotopy` / `BatchWorkspace` cfunction vtables and
#    `MixedSubdivisions` (`ParameterHomotopy`, `Polyhedral`, `TotalDegree`,
#    tearing, and 2-root `Monodromy`).
# 2. Execute the user-facing entries (`certify`, `result_iterator`, `solve_many`,
#    `Solver`, keyword methods) on tiny systems: their callees sit behind dynamic
#    dispatch that static `precompile(route, ())` does not reach. Only `@polyvar`
#    lowering stays static.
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
            ModelKit.@var _px _py _pa _pb
            S2 = ModelKit.System(
                [_px^3 - _pa, _py^3 - _pb];
                variables = [_px, _py], parameters = [_pa, _pb],
            )
            F2 = ModelKit.InterpretedSystem(S2)
            H2 = ParameterHomotopy(F2, p0, p1)

            opts_pc = SolveOptions(; seed = UInt32(1), threading = false, progress = ProgressMode.OFF)
            opts_mild = SolveOptions(;
                seed = UInt32(1), threading = false, progress = ProgressMode.OFF,
                certify = CertifyMode.MILD,
            )

            R2 = solve(H2, starts8, opts_mild)
            solutions(R2)
            real_solutions(R2)
            io = IOContext(IOBuffer(), :color => false)
            show(io, MIME"text/plain"(), R2)

            # Tiny 2×2 sparse polynomial (8 roots >= BATCH_W): warms 8-wide SIMD,
            # TorusScaling, AutoStartSystem, and Polyhedral/ToricHomotopy vtables.
            S_ss = ModelKit.System(
                [0.1 * _px^4 + _px * _py - 12.0, _py^2 + 0.2 * _px - 8.5],
                [_px, _py],
            )
            solve(S_ss, AutoStartSystem(), opts_pc)

            # Tiny 2×2 system with 3 finite roots and 1 path at infinity: warms
            # TotalDegree, default threading=true, tearing, and `_endgame_nonregular!`
            # / projective chart confirmation for paths at infinity.
            S_inf = ModelKit.System([_px^2 + _py - 1.0, _px * _py - 0.5], [_px, _py])
            solve(S_inf)
            solve(S_inf, TotalDegree(), SolveOptions(; seed = UInt32(1), progress = ProgressMode.OFF))

            # Tiny 2-root monodromy system (default heuristic stopping): warms Monodromy vtables & FiberPool.
            Fm = ModelKit.System(
                [_px^2 + _py^2 - _pa, _px - _py - _pb];
                variables = [_px, _py], parameters = [_pa, _pb],
            )
            M = monodromy_solve(Fm, [[1.0, 0.0]], [1.0, 1.0])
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

            wrappers_and_certify_route = () -> begin
                ModelKit.@var _x[1:2] _a _b
                S = ModelKit.System(ModelKit.Expression[_x[1]^2 + _x[2]^2 - 1.0, _x[1] - _x[2]], _x)
                Sp = ModelKit.System(ModelKit.Expression[_x[1]^2 - _a, _x[1] * _x[2] - _a + _b], _x, [_a, _b])
                opts_pc = SolveOptions(; seed = UInt32(1), threading = false, progress = ProgressMode.OFF)
                R = solve(S, AutoStartSystem(), opts_pc)
                solve(S; start_system = :total_degree)
                solve(S, Polyhedral(), SolveOptions(; seed = UInt32(1), threading = false, progress = ProgressMode.OFF, only_torus = true))
                collect(result_iterator(S, AutoStartSystem(), opts_pc))

                solve(Sp, [[1.0, 1.0]], opts_pc; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
                solve_many(Sp, [[1.0, 1.0]], [[2.0, 4.0], [3.0, 1.0]], opts_pc; start_parameters = [1.0, 0.0])
                S_iso = Solver(Sp, opts_pc; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
                solve(S_iso, [[1.0, 1.0]])

                solve(Sp, [[1.0, 1.0]]; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
                solve(Sp, [[1.0, 1.0]]; start_parameters = [1.0, 0.0], target_parameters = [[2.0, 4.0], [3.0, 1.0]])
                S_kw = Solver(Sp; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
                solve(S_kw, [[1.0, 1.0]])

                cert_opts = CertifyOptions(; threading = false, progress = ProgressMode.OFF)
                C = certify(S, R, cert_opts)
                io = IOContext(IOBuffer(), :color => false)
                show(io, MIME"text/plain"(), C)
                certify_summary(S, R, cert_opts)
                certify(S, R)
                monodromy_solve(Sp, [[1.0, 0.0]], [1.0, 1.0])
                nothing
            end

            precompile(polyvar_route, ())
            ModelKit.with_arena(wrappers_and_certify_route)
        end
    end
end
