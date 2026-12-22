using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Test

@testset "Matching scalar and batch decisions" begin
    hc = HomotopyContinuation
    opts = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
    @testset "Determinant limits also apply to boundary forcing" begin
        for rules in (opts.regular, hc._safety_only(opts.regular))
            stop(hard, early) = first(hc._newton_decision(opts, rules, true, true, 2,
                5e-5, 1e-2, hard, early))
            @test stop(false, true) === :accept
            @test stop(false, false) === :continue
            @test stop(true, false) === :reject
        end
        @var u v t a
        F = InterpretedSystem(System([u^2 - 1, (u - a) * v], [u, v], [t, a]))
        for forcing in (false, true)
            H = ParameterHomotopy(F, [0.0, 0.995], [1.0, 0.995])
            T = Tracker(H, opts, forcing)
            st = hc.TrackState(ComplexF64[1, 0], 0.05, 0.8)
            hc.set_segment!(T.seg, T.homotopy, 1.0, 0.1)
            hc.update_weights!(T, st.x)
            T.x̂ .= (1.01, 0.0)
            ok, _, _, iters = hc.correct!(T, 0.5, st, opts.regular)
            @test ok && iters == 3
        end
    end

    @testset "Singularity direction and cancellation" begin
        d = 1 / 32
        # The two square roots sqrt(1 ± s/d) have opposite projections.
        X = ComplexF64[1 1; -1/(2d) 1/(2d); -1/(8d^2) -1/(8d^2); -1/(16d^3) 1/(16d^3)]
        st = hc.TrackState(ones(ComplexF64, 2), 0.05, 0.8)
        step = first(hc._step_plan(X, ones(2), st, 2d, opts, opts.regular, true, hc.F64))
        @test 0 < step <= d
        @test hc._singular_target(complex(1/d), d, true)
        @test !hc._singular_target(complex(1/d), d, false)
        @test !hc._singular_target(1im/d, d, true)
        @test !hc._singular_target(complex(-1/d), d, true)
    end

    @testset "Trust radius before step growth" begin
        st = hc.TrackState(ComplexF64[1], 0.05, 0.8)
        scale, edge = hc._tau_scales(st, 0.99, 0.01)
        @test (scale, edge) == (0.05, 0.01)
        @test !hc._needs_tau_refresh(hc.F64, 1, 7.5e-8, 1.0, scale, edge)
        @test hc._needs_tau_refresh(hc.F64, 1, 4e-8, 1.0, scale, edge)
        @test !hc._needs_tau_refresh(hc.F64, 0, 4e-8, 1.0, scale, edge)
    end

    @testset "Full, partial and repeated batches" begin
        @var u[1:8] p
        F = InterpretedSystem(System([z^2 - p for z in u], u, [p]))
        starts = [ComplexF64[isodd(i >> j) ? -1 : 1 for j = 0:7] for i = 0:16]
        cases = ((:linear, opts), (:arc, opts), (:geometric, opts),
            (:linear, hc.with_options(opts; regular = hc._safety_only(opts.regular))),
            (:linear, hc.with_options(opts; max_steps = 2)),
            (:linear, hc.with_options(opts; max_cost_units = 2)),
            (:linear, hc.with_options(opts; predictor = :taylor)))
        for (path, o) in cases, (b, forcing) in ((0.0, false), (0.1, true))
            H = ParameterHomotopy(F, [1.0], [4.0]; path, bend = path === :arc ? 0.15 : 0.0)
            T = Tracker(H, o, forcing)
            @test hc.can_batch_track(T)
            set_scale!(T, starts)
            ref = [track(T, x; to = b) for x in starts]
            for n in (7, 8, 9, 17)
                rec = hc.first_pass([H], starts[1:n], o, b, Dict(:first => 0.0), forcing)
                for i = 1:n
                    a, r = ref[i], only(rec[i].attempts)
                    @test (r.status, r.reason, r.accepted_steps, r.rejected_steps, r.cost_units) ==
                        (a.status, a.reason, a.accepted_steps, a.rejected_steps, a.cost_units)
                    @test r.x ≈ a.x
                end
            end
        end
    end
end

@testset "Straight continuation on both sides of the endgame boundary" begin
    @var x y p e
    F = InterpretedSystem(System([(p^2 + e^2)*x^2 - (p - im*e)^2, y^8 - 1], [x, y], [p, e]))
    g = 1e-18
    start, target = -15/16, 1/16
    H = ParameterHomotopy(F, [start, g], [target, g])
    roots(s) = [ComplexF64[sign * (s - im*g) / hypot(s, g), cispi(k / 4)]
                for k = 0:7 for sign in (1, -1)]
    starts, goals = roots(start), roots(target)
    for n in (2, 15, 16), boundary in (0.1, 1/32), forcing in (true, false)
        eg = EndgameOptions(; boundary, boundary_forcing = forcing, max_qd_detours = 0)
        R = solve(H, starts[1:n]; endgame = eg, detours = :none, verify = :all, workers = 1)
        @test ndistinct_certified(R.certification) == n
        @test all(r -> is_success(r) && r.reverse === :ok &&
            norm(r.x - goals[r.start], Inf) < 1e-8, R.records)
    end
end
