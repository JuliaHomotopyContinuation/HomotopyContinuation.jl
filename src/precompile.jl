# PrecompileTools workload (respects local `"precompile_workload" => false` and
# global `PrecompileTools` `"precompile_workloads" => false` preferences).
#
# Because `OpaqueHomotopy`, `SolverLU`, and `BatchSolverLU` unify built-in and custom homotopies and
# factorizations across `Tracker`, `BatchWorkspace`, `Endgame`, `CertifyCache`, and the
# de-specialized `solve` pipeline, a compact workload warms the hot solver stack
# (`InterpretedSystem`, scalar and SIMD tracking, `BatchSplitLU`/`BatchSchurLU`/`BatchQR`,
# `Endgame`, `certify`, `Solver`, `monodromy_solve`, DD precision escalation, and ab-initio
# start systems) without eagerly serializing cold-path kernels (`ComplexQD`, `CDisk`
# certified path tracking, or linear subspace homotopies) into the pkgimage.
#
# The pure-Julia `ModelKit` DAG arena is precompile-native (zero C++ pointers, zero `__init__`).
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

    q0 = ComplexF64[1.0, 1.0]
    q1 = ComplexF64[1.05 + 0.02im, 0.96 - 0.03im]
    z0 = ones(ComplexF64, 6)
    starts6 = Vector{ComplexF64}[copy(z0) for _ in 1:8]

    p3_0 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im, 1.2 + 0.05im]
    p3_1 = ComplexF64[1.2 - 0.2im, 0.8 + 0.15im, 0.9 - 0.1im]
    starts8_od = Vector{ComplexF64}[
        ComplexF64[s1 * sqrt(p3_0[1]), s2 * sqrt(p3_0[2]), s3 * sqrt(p3_0[3])]
            for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1)
    ]

    PrecompileTools.@compile_workload begin
        ModelKit.@var _px _py _pa _pb
        S2 = ModelKit.System(
            [_px^3 - _pa, _py^3 - _pb];
            variables = [_px, _py], parameters = [_pa, _pb],
        )
        F2 = ModelKit.InterpretedSystem(S2)
        H2 = ParameterHomotopy(F2, p0, p1)
        T2 = set_scale!(Tracker(H2), starts8)
        track(T2, starts8[1])
        # Warm the three widths on the same polynomial and parameter path.
        for n in (2, 4)
            solve(H2, starts8[1:n]; certify = :mild, workers = 1)
        end
        R2 = solve(H2, starts8; certify = :mild, workers = 1)
        solutions(R2)
        real_solutions(R2)
        show(devnull, MIME"text/plain"(), R2)
        S2_iso = Solver(H2; certify = :mild, workers = 1)
        solve(S2_iso, starts8; start_parameters = p0, target_parameters = p1)
        M2 = monodromy_solve(F2; expected = 9, seed = 1, workers = 1)
        show(devnull, MIME"text/plain"(), M2)

        # Tiny 6×6 (3,2)-Schur system (2 blocks + 2 globals) to precompile BatchSchurLU{8}
        ModelKit.@var _u1 _v1 _u2 _v2 _g1 _g2 _c1 _c2
        S6 = ModelKit.System(
            [
                _u1^2 + _v1 + _g1 + _g2 - 4 * _c1,
                _u1 + _v1^2 + 2 * _g1 - _g2 - 3 * _c2,
                _u1 * _v1 + _g1 - 2 * _g2,
                _u2^2 + _v2 - _g1 + 2 * _g2 - 3 * _c1,
                _u2 + _v2^2 + _g1 + _g2 - 4 * _c2,
                _u2 * _v2 - 2 * _g1 + _g2,
            ];
            variables = [_u1, _v1, _u2, _v2, _g1, _g2],
            parameters = [_c1, _c2],
        )
        F6 = ModelKit.InterpretedSystem(S6)
        H6 = ParameterHomotopy(F6, q0, q1)
        solve(H6, starts6; endgame = nothing, certify = :none, verify = :none, retrack = (), workers = 1, tearing = :none)

        # Tiny 5×5 dense polynomial with Float64 coeff so `_ir_bicolor_sparsity` and
        # vector `@var` / `System(eqs, vars, params)` are precompiled in the pkgimage.
        ModelKit.@var _dx[1:5] _dp[1:5]
        S5 = ModelKit.System(
            ModelKit.Expression[
                _dp[i] * _dx[i] * _dx[mod1(i + 1, 5)]^2 - 1.1 * _dx[i] +
                    sum(_dx[j] for j in 1:5) for i in 1:5
            ],
            _dx,
            _dp,
        )
        ModelKit.InterpretedSystem(S5)

        # Tiny 4×3 overdetermined system (8 roots >= BATCH_MIN_PATHS) to precompile
        # BatchQR{8} tracking and SplitQR overdetermined tracking/endgame.
        ModelKit.@var _pz _pc
        S_od = ModelKit.System(
            [_px^2 - _pa, _py^2 - _pb, _pz^2 - _pc, (_px^2 - _pa) + 2 * (_py^2 - _pb)];
            variables = [_px, _py, _pz], parameters = [_pa, _pb, _pc],
        )
        F_od = ModelKit.InterpretedSystem(S_od)
        H_od = ParameterHomotopy(F_od, p3_0, p3_1)
        solve(H_od, starts8_od; certify = :none, workers = 1)

        # Warm up DD precision-ladder rung and ill-conditioning / cold-tau probes
        # (ComplexQD compiles lazily on rare escalation; max_level = 1 keeps it out)
        T_w = Tracker(H2)
        st_w = TrackState(starts8[1], 1.0)
        set_segment!(T_w.seg, H2, 1.0, 0.0)
        HomotopyContinuationCore.update_weights!(T_w, starts8[1])
        D_w = HomotopyContinuationCore.dd_buffer(T_w)
        D_w.x̂ .= starts8[1]
        T_w.rung[] = HomotopyContinuationCore.DOUBLE_DOUBLE
        HomotopyContinuationCore.extended_newton_update!(T_w, D_w, D_w.x̂, 1.0, st_w)
        HomotopyContinuationCore.taylor_coefficients!(T_w, D_w.x̂, 1.0, st_w)
        HomotopyContinuationCore._rule_a_violated(T_w)
        HomotopyContinuationCore._refresh_tau_cold!(T_w, st_w, 1.0, 0.0, 1.0, 0.0, 1)
        HomotopyContinuationCore._dd_escalate!(T_w, st_w.x, 1.0, st_w)
        HomotopyContinuationCore._det_init!(st_w, D_w.LU, 2)

        # Tiny 2×2 sparse polynomial (8 roots >= BATCH_W) with >4-bit coefficient spread
        # so precompile exercises tearing check, non-identity TorusScaling unscaling,
        # Archimedean `fine_refinement`, cell-gauged ToricHomotopy Stage 1, and 8-wide SIMD
        # across TotalDegreeHomotopy, MultiHomogeneousHomotopy, and polyhedral solve.
        S_ss = ModelKit.System(
            [0.1 * _px^4 + _px * _py - 12.0, _py^2 + 0.2 * _px - 8.5],
            [_px, _py],
        )
        solve(S_ss; start_system = :total_degree, certify = :mild, workers = 1, seed = 1)
        solve(S_ss; start_system = :multihomogeneous, certify = :mild, workers = 1, seed = 1)
        solve(S_ss; start_system = :polyhedral, certify = :mild, workers = 1, seed = 1)

        # Warm the DD scalar vtable for ToricHomotopy so Stage-1 DD escalation stays cold-free.
        H_t_w, starts_t_w = polyhedral_start_system(S_ss; seed = 1)
        T_t_w = Tracker(H_t_w)
        HomotopyContinuationCore.set_active_start!(T_t_w.homotopy, starts_t_w[1])
        st_t_w = TrackState(Vector{ComplexF64}(starts_t_w[1]), 1.0)
        set_segment!(T_t_w.seg, T_t_w.homotopy, 1.0, 0.0)
        HomotopyContinuationCore.update_weights!(T_t_w, st_t_w.x)
        D_t_w = HomotopyContinuationCore.dd_buffer(T_t_w)
        D_t_w.x̂ .= st_t_w.x
        T_t_w.rung[] = HomotopyContinuationCore.DOUBLE_DOUBLE
        HomotopyContinuationCore.extended_newton_update!(T_t_w, D_t_w, D_t_w.x̂, 1.0, st_t_w)
        HomotopyContinuationCore.taylor_coefficients!(T_t_w, D_t_w.x̂, 1.0, st_t_w)

        # Tiny 2×2 system with 4 finite regular roots and 4 paths at infinity (8 paths total)
        # to precompile `_endgame_nonregular!`, projective chart confirmation, Arb boundary
        # certification, 8-wide SIMD early retirement, and CoefficientHomotopy DD vtable.
        S_inf = ModelKit.System(
            [
                (_px - _py)^2 * (_px^2 + 2.0 * _py^2) - 2.0,
                (_px - _py)^2 + 0.7 * (_px - _py) - 3.0,
            ],
            [_px, _py],
        )
        solve(S_inf; start_system = :polyhedral, certify = :mild, workers = 1, seed = 1)
        nothing
    end
end
