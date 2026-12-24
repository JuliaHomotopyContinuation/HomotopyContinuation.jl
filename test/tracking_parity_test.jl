using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Test
include(joinpath(@__DIR__, "..", "benchmarks", "robustness", "phase_folds.jl"))

@testset "Matching scalar and batch decisions" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    opts = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
    @testset "Determinant limits also apply to boundary forcing" begin
        for rules in (opts.regular, hc._safety_only(opts.regular))
            stop(hard, early) = first(
                hc._newton_decision(
                    opts, rules, true, true, 2,
                    5.0e-5, 1.0e-2, hard, early
                )
            )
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
        X = ComplexF64[1 1; -1 / (2d) 1 / (2d); -1 / (8d^2) -1 / (8d^2); -1 / (16d^3) 1 / (16d^3)]
        st = hc.TrackState(ones(ComplexF64, 2), 0.05, 0.8)
        step = first(hc._step_plan(X, ones(2), st, 2d, opts, opts.regular, true, hc.F64))
        @test 0 < step <= d
        @test hc._singular_target(complex(1 / d), d, true)
        @test !hc._singular_target(complex(1 / d), d, false)
        @test !hc._singular_target(1im / d, d, true)
        @test !hc._singular_target(complex(-1 / d), d, true)
    end

    @testset "Trust radius before step growth" begin
        st = hc.TrackState(ComplexF64[1], 0.05, 0.8)
        scale, edge = hc._tau_scales(st, 0.99, 0.01)
        @test (scale, edge) == (0.05, 0.01)
        @test !hc._needs_tau_refresh(hc.F64, 1, 7.5e-8, 1.0, scale, edge)
        @test hc._needs_tau_refresh(hc.F64, 1, 4.0e-8, 1.0, scale, edge)
        @test !hc._needs_tau_refresh(hc.F64, 0, 4.0e-8, 1.0, scale, edge)
    end

    @testset "Full, partial and repeated batches" begin
        @var u[1:8] p
        F = InterpretedSystem(System([z^2 - p for z in u], u, [p]))
        starts = [ComplexF64[isodd(i >> j) ? -1 : 1 for j in 0:7] for i in 0:16]
        cases = (
            (:linear, opts), (:arc, opts), (:geometric, opts),
            (:linear, hc.with_options(opts; regular = hc._safety_only(opts.regular))),
            (:linear, hc.with_options(opts; max_steps = 2)),
            (:linear, hc.with_options(opts; max_cost_units = 2)),
            (:linear, hc.with_options(opts; predictor = :taylor)),
        )
        for (path, o) in cases, (b, forcing) in ((0.0, false), (0.1, true))
            H = ParameterHomotopy(F, [1.0], [4.0]; path, bend = path === :arc ? 0.15 : 0.0)
            T = Tracker(H, o, forcing)
            @test hc.can_batch_track(T)
            set_scale!(T, starts)
            ref = [track(T, x; to = b) for x in starts]
            for n in (7, 8, 9, 17)
                rec = hc.first_pass([H], starts[1:n], o, b, Dict(:first => 0.0), forcing)
                for i in 1:n
                    a, r = ref[i], only(rec[i].attempts)
                    @test (r.status, r.reason, r.accepted_steps, r.rejected_steps, r.cost_units) ==
                        (a.status, a.reason, a.accepted_steps, a.rejected_steps, a.cost_units)
                    @test r.x ≈ a.x
                end
            end
        end
    end
end

@testset "Rotating folds with a cancelling remainder" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    opts = hc._regular_tracking_options(hc.first_pass_options(:default))
    for (; system, start, goal, p₀, p₁) in direction_cases()
        H = ParameterHomotopy(InterpretedSystem(system), p₀, p₁; path = :linear)
        T = Tracker(H; options = opts)
        @test hc.can_batch_track(T)
        starts = [copy(start) for _ in 1:hc.BATCH_MIN_PATHS]
        set_scale!(T, starts)
        scalar = track(T, start)
        @test is_success(scalar) && norm(scalar.x - goal, Inf) < 1.0e-8
        # Check the first attempt before any retry can hide a branch change.
        batch = hc.first_pass([H], starts, opts, 0.0, Dict(:first => 0.0), false)
        for rec in batch
            r = only(rec.attempts)
            @test is_success(r) && norm(r.x - goal, Inf) < 1.0e-8
            @test (r.accepted_steps, r.rejected_steps) ==
                (scalar.accepted_steps, scalar.rejected_steps)
        end
        # Move the same parameter interval into the direct finish.
        b = EndgameOptions().boundary
        p = p₁ + (p₀ - p₁) / b
        Hₑ = ParameterHomotopy(InterpretedSystem(system), p, p₁; path = :linear)
        E = Endgame(Hₑ, starts; options = opts)
        result = hc.endgame(E, start, b)
        @test result.kind === :regular && norm(result.x - goal, Inf) < 1.0e-8
    end
end

@testset "Root assignments through narrow turns" begin
    @var x y p e
    # These branches have modulus one. Exchanging both signs preserves
    # every endpoint certificate and can even pass reverse verification.
    roots(u, gap) = [
        ComplexF64[s * (u - im * gap) / hypot(u, gap), im^j]
            for j in 0:3 for s in (-1, 1)
    ]
    function check(H, starts, targets, n; kw...)
        R = solve(
            H, starts[1:n]; workers = 1, verify = :all, detours = :none,
            normalize = Inf, tearing = :none, show_progress = false, kw...
        )
        @test length(R.records) == n
        @test all(r -> is_success(r) && norm(r.x - targets[r.start], Inf) < 1.0e-8, R.records)
        first(first(R.records).attempts)
    end

    gap = 1.0e-22
    F = System([x^2 - (p - im * e) / (p + im * e), y^4 - 1], [x, y], [p, e])
    H = ParameterHomotopy(F, [-0.5, gap], [0.5, gap])
    starts, targets = roots(-0.5, gap), roots(0.5, gap)
    scalar = check(H, starts, targets, 7)
    batch = check(H, starts, targets, 8)
    @test (scalar.status, scalar.accepted_steps, scalar.rejected_steps) ==
        (batch.status, batch.accepted_steps, batch.rejected_steps)

    hc = HomotopyContinuation.HomotopyContinuationCore
    opts = hc._regular_tracking_options(hc.first_pass_options(:default))
    h = 0.04967359808426127
    for (k, a, b, g, steps) in (
            (3, -112.0, 16.0, 0.25, (0.0495, h, nextfloat(h))),
            (5, -180.0, 20.0, 0.01, (0.05,)), (3, -180.0, 20.0, 0.01, (0.05,)),
        )
        u = 2p^k - 1
        f = (u^2 + e^2) * x^2 - (u - im * e)^2
        start, target = roots(2a^k - 1, g), roots(2b^k - 1, g)
        for n in (2, 8)
            # Test the original scalar equation and its eight-path product.
            F = n == 2 ? System([f], [x], [p, e]) : System([f, y^4 - 1], [x, y], [p, e])
            H = ParameterHomotopy(F, [a, g], [b, g])
            coords(z) = n == 2 ? z[1:1] : z
            for step in steps
                check(
                    H, coords.(start), coords.(target), n;
                    options = hc.with_options(opts; initial_step = step)
                )
            end
        end
    end
end

@testset "Straight continuation on both sides of the endgame boundary" begin
    @var x y p e
    F = InterpretedSystem(System([(p^2 + e^2) * x^2 - (p - im * e)^2, y^8 - 1], [x, y], [p, e]))
    g = 1.0e-18
    start, target = -15 / 16, 1 / 16
    H = ParameterHomotopy(F, [start, g], [target, g])
    roots(s) = [
        ComplexF64[sign * (s - im * g) / hypot(s, g), cispi(k / 4)]
            for k in 0:7 for sign in (1, -1)
    ]
    starts, goals = roots(start), roots(target)
    for n in (2, 15, 16), boundary in (0.1, 1 / 32), forcing in (true, false)
        eg = EndgameOptions(; boundary, boundary_forcing = forcing, max_qd_detours = 0)
        R = solve(H, starts[1:n]; endgame = eg, detours = :none, verify = :all, workers = 1)
        @test ndistinct_certified(R.certification) == n
        @test all(
            r -> is_success(r) && r.reverse === :ok &&
                norm(r.x - goals[r.start], Inf) < 1.0e-8, R.records
        )
    end
end

@testset "Parameter values reused by the packed Taylor pass" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    @var x p[1:3]
    F = InterpretedSystem(System([x - sum(p)], [x], p))
    # A zero endpoint forces linear interpolation in one geometric coordinate.
    a, b = ComplexF64[2, 0, 1 + im], ComplexF64[1, 3, 2 - im]
    H = ParameterHomotopy(F, a, b; path = :geometric)
    W = hc.BatchWorkspace(H)
    S = hc.make_segment(H)
    for (ca, cb) in ((1.0, 0.0), (0.25, 0.75))
        chord = (ca, cb) != (1.0, 0.0)
        hc.set_segment!(S, H, ca, cb)
        for clocks in (fill(0.25, hc.BATCH_W), range(0.0, 1.0; length = hc.BATCH_W))
            W.r_buf .= clocks
            hc.pack_batch_homotopy!(W, H, ca, cb, chord, true)
            coefficients = copy(W.tp_arc.data)
            for (lane, r) in enumerate(clocks)
                hc.set_remaining!(S, H, r)
                @test map(v -> ModelKit.lane(v, lane), coefficients) ≈ S.tp.data
            end
            fill!(W.tp_arc.data, zero(eltype(W.p8)))
            hc.pack_batch_homotopy!(W, H, ca, cb, chord, false)
            hc._pack_geo_taylor_from_p8!(W, H, ca, cb)
            for lane in eachindex(clocks)
                unpack(v) = ModelKit.lane(v, lane)
                @test map(unpack, W.tp_arc.data) ≈ map(unpack, coefficients)
            end
        end
    end
end

@testset "Regular endpoints in full and partial batches" begin
    @var x p
    F = InterpretedSystem(System([x^17 - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [2.0])
    roots = [ComplexF64[cispi(2k / 17)] for k in 0:16]
    for n in (8, 9, 15, 17)
        R = solve(H, roots[1:n]; certify = :none, workers = 1, show_progress = false)
        @test nregular(R) == n
        for r in R.records
            @test r.kind === :regular
            @test r.x ≈ 2.0^(1 / 17) .* roots[r.start]
        end
    end
end

@testset "Precision retries and accuracy limits" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    @var x p
    H = ParameterHomotopy(InterpretedSystem(System([x - p], [x], [p])), [1.0], [2.0])
    opts = TrackerOptions(; residual = :adaptive, max_precision = :float64, accuracy_stalls = 2)
    T = Tracker(H; options = opts)
    T.rung[] = hc.F64
    st = hc.TrackState(ComplexF64[1], 0.1)
    st.failures = 2
    retry() = hc._retry_step!(T, st, opts, st.Δt, st.r, opts.newton_tol, 1.0, false, 0)
    @test retry() === :retry
    @test T.rung[] == hc.F64_DD_RESIDUAL
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.1, 1, 0, 0)
    @test retry() === :retry
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.05, 2, 1, 1)
    @test retry() === :accuracy_limit
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.05, 3, 1, 2)
end

@testset "Endgame fallback with inactive lanes" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    @var x p
    F = InterpretedSystem(System([x^2 * (x - p)], [x], [p]))
    H = hc.solver_homotopy(ParameterHomotopy(F, [2.0], [1.0]))
    E = Endgame(H, [ComplexF64[2]])
    W = hc.BatchWorkspace(H)
    @test hc._can_batch_regular(E, W)
    # The first lane is singular. The active lanes have holes and the last group is short.
    xs = [ComplexF64[v] for v in (1, 0, 1, 0, 1, 0, 0, 1, 1)]
    pending = [
        (i, hc.PathResult(:success, y, 1.0, 0.0, 2, 1, 4, 5), 0.0)
            for (i, y) in enumerate(xs)
    ]
    for (lo, m) in ((2, 8), (2, 6), (4, 3), (6, 2))
        mask = hc._batch_regular_mask!(E, W, pending, lo, m)
        for w in 1:m
            y = xs[lo + w - 1]
            regular = first(hc.check_regular(E, y; pre_refined = true, pre_acc = 0.0))
            @test isodd(mask >> (w - 1)) == regular == (only(y) == 1)
        end
    end
    @test only.(xs) == [1, 0, 1, 0, 1, 0, 0, 1, 1]
end

@testset "Resuming confirmation counts each step once" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    @var x p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [4.0])
    x₀ = ComplexF64[1]
    E = Endgame(H, [x₀])
    hc.set_segment!(E.confirm.seg, E.homotopy, 1.0, 0.0)
    st = hc.track_line(E.confirm, x₀, 1, true)
    @test st isa hc.TrackState
    E.steps = 7 + st.accepted + st.rejected
    r = hc._confirm_segment!(E, st, 1.0, false, nothing, Inf, E.confirm.options.max_dd_steps)
    @test is_success(r) && r.x ≈ ComplexF64[2]
    @test E.steps == 7 + r.accepted_steps + r.rejected_steps
end

@testset "A diverging path pauses without a polynomial chart" begin
    hc = HomotopyContinuation.HomotopyContinuationCore
    @var x p
    # The exact branch x = 1/p diverges. The sine term prevents a polynomial chart.
    F = InterpretedSystem(System([x - 1 / p + sin(x * p - 1)], [x], [p]))
    H = hc.solver_homotopy(ParameterHomotopy(F, [1.0], [0.0]))
    E = Endgame(H, [ComplexF64[1]])
    @test !hc._has_charts(E) && hc.can_batch_track(E.confirm)
    r = 1.0e-11
    xb = ComplexF64[1 / r]
    ref = hc.endgame(E, xb, r)
    @test ref.kind === :at_infinity
    for n in (8, 9)
        starts = [copy(xb) for _ in 1:n]
        records = [
            hc.PathRecord(
                i, :success, copy(xb), 0, hc.PathResult[],
                :none, :none, 0, 0, nothing, nothing
            ) for i in 1:n
        ]
        scratch = Ref{Union{Nothing, Vector{Any}}}(nothing)
        hc._initial_endgames!(
            records, [H], [E], starts, Vector{hc.ExtPoint}(nothing, n),
            collect(1:n), r, E.options, nothing, nothing, scratch
        )
        for rec in records
            result = rec.endgame
            @test (result.kind, result.steps, result.confirmation, result.radius) ==
                (ref.kind, ref.steps, ref.confirmation, ref.radius)
        end
    end
end
