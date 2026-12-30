using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Test
using HomotopyContinuation: set_scale!
include(joinpath(@__DIR__, "..", "benchmarks", "robustness", "phase_folds.jl"))

@testset "Matching scalar and batch decisions" begin
    hc = HomotopyContinuation
    opts = TrackerOptions(; β_τ = 0.8, regular = hc.HCCore._REGULAR_DEFAULT)
    @testset "Determinant limits also apply to boundary forcing" begin
        for rules in (opts.regular, hc.HCCore._safety_only(opts.regular))
            stop(hard, early) = first(
                hc.HCCore._newton_decision(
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
            hc.HCCore.update_weights!(T, st.x)
            T.x̂ .= (1.01, 0.0)
            ok, _, _, iters = hc.HCCore.correct!(T, 0.5, st, opts.regular)
            @test ok && iters == 3
        end
    end

    @testset "Singularity direction and cancellation" begin
        d = 1 / 32
        # The two square roots sqrt(1 ± s/d) have opposite projections.
        X = ComplexF64[1 1; -1 / (2d) 1 / (2d); -1 / (8d^2) -1 / (8d^2); -1 / (16d^3) 1 / (16d^3)]
        st = hc.TrackState(ones(ComplexF64, 2), 0.05, 0.8)
        step = first(hc.HCCore._step_plan(X, ones(2), st, 2d, opts, opts.regular, true, hc.HCCore.F64))
        @test 0 < step <= d
        @test hc.HCCore._singular_target(complex(1 / d), d, true)
        @test !hc.HCCore._singular_target(complex(1 / d), d, false)
        @test !hc.HCCore._singular_target(1im / d, d, true)
        @test !hc.HCCore._singular_target(complex(-1 / d), d, true)
    end

    @testset "Trust radius before step growth" begin
        st = hc.TrackState(ComplexF64[1], 0.05, 0.8)
        scale, edge = hc.HCCore._tau_scales(st, 0.99, 0.01)
        @test (scale, edge) == (0.05, 0.01)
        @test !hc.HCCore._needs_tau_refresh(hc.HCCore.F64, 1, 7.5e-8, 1.0, scale, edge)
        @test hc.HCCore._needs_tau_refresh(hc.HCCore.F64, 1, 4.0e-8, 1.0, scale, edge)
        @test !hc.HCCore._needs_tau_refresh(hc.HCCore.F64, 0, 4.0e-8, 1.0, scale, edge)
    end

    @testset "Full, partial and repeated batches" begin
        @var u[1:8] p
        F = InterpretedSystem(System([z^2 - p for z in u], u, [p]))
        starts = [ComplexF64[isodd(i >> j) ? -1 : 1 for j in 0:7] for i in 0:16]
        cases = (
            (:linear, opts), (:arc, opts), (:geometric, opts),
            (:linear, hc.HCCore.with_options(opts; regular = hc.HCCore._safety_only(opts.regular))),
            (:linear, hc.HCCore.with_options(opts; max_steps = 2)),
            (:linear, hc.HCCore.with_options(opts; max_cost_units = 2)),
            (:linear, hc.HCCore.with_options(opts; predictor = :taylor)),
        )
        for (path, o) in cases, (b, forcing) in ((0.0, false), (0.1, true))
            H = ParameterHomotopy(F, [1.0], [4.0]; path, bend = path === :arc ? 0.15 : 0.0)
            T = Tracker(H, o, forcing)
            @test hc.HCCore.can_batch_track(T)
            set_scale!(T, starts)
            ref = [track(T, x; to = b) for x in starts]
            for n in (1, 2, 3, 4, 6, 7, 8, 9, 17)
                rec = hc.HCCore.first_pass([H], starts[1:n], o, b, Dict(:first => 0.0), forcing)
                for i in 1:n
                    a, r = ref[i], only(rec[i].attempts)
                    @test (r.status, r.reason, r.accepted_steps, r.rejected_steps, r.cost_units) ==
                        (a.status, a.reason, a.accepted_steps, a.rejected_steps, a.cost_units)
                    @test r.x ≈ a.x
                end
            end
        end
    end

    @testset "Mid-path chord threshold preserves fresh Taylor Jacobians and parity" begin
        st_chord = hc.TrackState(ones(ComplexF64, 25), 0.05, 0.8)
        @test !hc.HCCore._try_chord(opts, 9, 1, 1.0e-6, opts.regular, st_chord)
        @test !hc.HCCore._try_chord(opts, 24, 1, 1.0e-6, opts.regular, st_chord)
        @test !hc.HCCore._try_chord(opts, 25, 1, 1.0e-3, opts.regular, st_chord)
        @test hc.HCCore._try_chord(opts, 25, 1, 1.0e-5, opts.regular, st_chord)
        @test hc.HCCore._try_chord(opts, 25, 1, 1.0e-6, opts.regular, st_chord)

        # Scalar vs batch parity above the mid-path chord threshold (n = 25).
        @var z[1:25] q
        F25 = InterpretedSystem(System([z[i]^2 - q for i in 1:25], z, [q]))
        H25 = ParameterHomotopy(F25, [1.0 + 0.0im], [2.5 + 0.4im]; path = :arc, bend = 0.25)
        starts25 = [ComplexF64[isodd((i + j) >> 1) ? -1.0 : 1.0 for j in 1:25] for i in 1:9]
        T25 = Tracker(H25, opts, false)
        set_scale!(T25, starts25)
        ref25 = [track(T25, x) for x in starts25]
        for width in (1, 2, 4, 8, 9)
            rec25 = hc.HCCore.first_pass([H25], starts25[1:width], opts, 0.0, Dict(:first => 0.0), false)
            for i in 1:width
                a, r = ref25[i], only(rec25[i].attempts)
                @test (r.status, r.reason, r.accepted_steps, r.rejected_steps, r.cost_units) ==
                    (a.status, a.reason, a.accepted_steps, a.rejected_steps, a.cost_units)
                @test r.x ≈ a.x
            end
        end
    end
end

@testset "Rotating folds with a cancelling remainder" begin
    hc = HomotopyContinuation
    opts = hc.HCCore._regular_tracking_options(hc.HCCore.first_pass_options(:default))
    for (; system, start, goal, p₀, p₁) in direction_cases(), width in (2, 4, 8)
        H = ParameterHomotopy(InterpretedSystem(system), p₀, p₁; path = :linear)
        T = Tracker(H; options = opts)
        @test hc.HCCore.can_batch_track(T)
        starts = [copy(start) for _ in 1:width]
        set_scale!(T, starts)
        scalar = track(T, start)
        @test is_success(scalar) && norm(scalar.x - goal, Inf) < 1.0e-8
        # Check the first attempt before any retry can hide a branch change.
        batch = hc.HCCore.first_pass([H], starts, opts, 0.0, Dict(:first => 0.0), false)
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
    scalar = check(H, starts, targets, 1)
    for n in (2, 4, 7, 8)
        batch = check(H, starts, targets, n)
        @test (scalar.status, scalar.accepted_steps, scalar.rejected_steps) ==
            (batch.status, batch.accepted_steps, batch.rejected_steps)
    end

    hc = HomotopyContinuation
    opts = hc.HCCore._regular_tracking_options(hc.HCCore.first_pass_options(:default))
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
                    options = hc.HCCore.with_options(opts; initial_step = step)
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
    for n in (1, 2, 4, 7, 8, 15, 16), boundary in (0.1, 1 / 32), forcing in (true, false)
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
    hc = HomotopyContinuation
    @var x p[1:3]
    F = InterpretedSystem(System([x - sum(p)], [x], p))
    # A zero endpoint forces linear interpolation in one geometric coordinate.
    a, b = ComplexF64[2, 0, 1 + im], ComplexF64[1, 3, 2 - im]
    H = ParameterHomotopy(F, a, b; path = :geometric)
    W = hc.HCCore.BatchWorkspace(H)
    S = hc.HCCore.make_segment(H)
    for (ca, cb) in ((1.0, 0.0), (0.25, 0.75))
        chord = (ca, cb) != (1.0, 0.0)
        hc.set_segment!(S, H, ca, cb)
        for clocks in (fill(0.25, hc.HCCore.BATCH_W), range(0.0, 1.0; length = hc.HCCore.BATCH_W))
            W.r_buf .= clocks
            hc.HCCore.pack_batch_homotopy!(W, H, ca, cb, chord, true)
            coefficients = copy(W.tp_arc.data)
            for (lane, r) in enumerate(clocks)
                hc.HCCore.set_remaining!(S, H, r)
                @test map(v -> ModelKit.lane(v, lane), coefficients) ≈ S.tp.data
            end
            fill!(W.tp_arc.data, zero(eltype(W.p8)))
            hc.HCCore.pack_batch_homotopy!(W, H, ca, cb, chord, false)
            hc.HCCore._pack_geo_taylor_from_p8!(W, H, ca, cb)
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
    hc = HomotopyContinuation
    @var x p
    H = ParameterHomotopy(InterpretedSystem(System([x - p], [x], [p])), [1.0], [2.0])
    opts = TrackerOptions(; residual = :adaptive, max_precision = :float64, accuracy_stalls = 2)
    T = Tracker(H; options = opts)
    T.rung[] = hc.HCCore.F64
    st = hc.TrackState(ComplexF64[1], 0.1)
    st.failures = 2
    retry() = hc.HCCore._retry_step!(T, st, opts, st.Δt, st.r, opts.newton_tol, 1.0, false, 0)
    @test retry() === :retry
    @test T.rung[] == hc.HCCore.F64_DD_RESIDUAL
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.1, 1, 0, 0)
    @test retry() === :retry
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.05, 2, 1, 1)
    @test retry() === :accuracy_limit
    @test (st.Δt, st.rejected, st.failures, st.stalls) == (0.05, 3, 1, 2)
end

@testset "Endgame fallback with inactive lanes" begin
    hc = HomotopyContinuation
    @var x p
    F = InterpretedSystem(System([x^2 * (x - p)], [x], [p]))
    H = hc.HCCore.solver_homotopy(ParameterHomotopy(F, [2.0], [1.0]))
    E = Endgame(H, [ComplexF64[2]])
    W = hc.HCCore.BatchWorkspace(H)
    @test hc.HCCore._can_batch_regular(E, W)
    # The first lane is singular. The active lanes have holes and the last group is short.
    xs = [ComplexF64[v] for v in (1, 0, 1, 0, 1, 0, 0, 1, 1)]
    pending = [
        (i, hc.TrackerResult(:success, y, 1.0, 0.0, 2, 1, 4, 5), 0.0)
            for (i, y) in enumerate(xs)
    ]
    for (lo, m) in ((2, 8), (2, 6), (4, 3), (6, 2))
        mask = hc.HCCore._batch_regular_mask!(E, W, pending, lo, m)
        for w in 1:m
            y = xs[lo + w - 1]
            regular = first(hc.HCCore.check_regular(E, y; pre_refined = true, pre_acc = 0.0))
            @test isodd(mask >> (w - 1)) == regular == (only(y) == 1)
        end
    end
    @test only.(xs) == [1, 0, 1, 0, 1, 0, 0, 1, 1]
end

@testset "Resuming confirmation counts each step once" begin
    hc = HomotopyContinuation
    @var x p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [4.0])
    x₀ = ComplexF64[1]
    E = Endgame(H, [x₀])
    hc.set_segment!(E.confirm.seg, E.homotopy, 1.0, 0.0)
    st = hc.track_line(E.confirm, x₀, 1, true)
    @test st isa hc.TrackState
    E.steps = 7 + st.accepted + st.rejected
    r = hc.HCCore._confirm_segment!(E, st, 1.0, false, nothing, Inf, E.confirm.options.max_dd_steps)
    @test is_success(r) && r.x ≈ ComplexF64[2]
    @test E.steps == 7 + r.accepted_steps + r.rejected_steps
end

@testset "A diverging path pauses without a polynomial chart" begin
    hc = HomotopyContinuation
    @var x p
    # The exact branch x = 1/p diverges. The sine term prevents a polynomial chart.
    F = InterpretedSystem(System([x - 1 / p + sin(x * p - 1)], [x], [p]))
    H = hc.HCCore.solver_homotopy(ParameterHomotopy(F, [1.0], [0.0]))
    E = Endgame(H, [ComplexF64[1]])
    @test !hc.HCCore._has_charts(E) && hc.HCCore.can_batch_track(E.confirm)
    r = 1.0e-11
    xb = ComplexF64[1 / r]
    ref = hc.endgame(E, xb, r)
    @test ref.kind === :at_infinity
    for n in (8, 9)
        starts = [copy(xb) for _ in 1:n]
        records = [
            hc.PathResult(
                i, :success, copy(xb), 0, hc.TrackerResult[],
                :none, :none, 0, 0, nothing, nothing
            ) for i in 1:n
        ]
        scratch = Ref{Union{Nothing, Vector{Any}}}(nothing)
        hc.HCCore._initial_endgames!(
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

@testset "Contraction after a small second correction" begin
    hc = HomotopyContinuation
    opts = TrackerOptions()
    tol = opts.newton_tol
    decide(k, prev; hard = false, interior = true) =
        hc.HCCore._newton_decision(opts, opts.regular, false, interior, k, tol, prev, hard)
    @test decide(2, 100tol) == (:accept, tol / (100tol))
    @test isequal(decide(2, 100tol; hard = true), (:reject, NaN))
    @test decide(2, 100tol; interior = false) == decide(2, 100tol)
    @test decide(3, 100tol) == decide(2, 100tol)
    for (k, prev) in ((1, Inf), (2, Inf), (2, NaN), (2, 0.0), (2, -1.0))
        @test isequal(decide(k, prev), (:accept, NaN))
    end

    # Absolute convergence and contraction-based convergence are different
    # reasons to accept a step. Only the latter supplies a growth estimate.
    st = hc.TrackState(ComplexF64[1], 0.05)
    @test isnan(hc.HCCore._record_contraction!(st, tol, 0.01, opts))
    @test st.last_contraction == 0.01
    @test hc.HCCore.copy_track_state(st).last_contraction == 0.01
    @test hc.HCCore._record_contraction!(st, 2tol, 0.01, opts) == 0.01
    hc.HCCore.reset_track_state!(st, ComplexF64[1], opts)
    @test isnan(st.last_contraction)

    # A coupled system with a known branch. The first Padé prediction is
    # 1 + h/2 - h²/(8 + 4h). The ratio of the first two Newton corrections
    # for the square root is |Δx₁| / (2 |x₁|).
    @var x y p
    G = ParameterHomotopy(System([x^2 - p, y - x], [x, y], [p]), [1], [2])
    settings = (; initial_step = 0.16)
    T = Tracker(G; options = settings)
    info = path_info(T, [1, 1])
    @test is_success(info.result)
    @test length(info.contraction) == length(info.Δt)
    h = first(info.Δt)
    pred = 1 + h / 2 - h^2 / (8 + 4h)
    δ = (pred^2 - (1 + h)) / (2pred)
    @test first(info.contraction) ≈ abs(δ) / (2abs(pred - δ)) rtol = 1.0e-3
    @test info.Δt[2] ≈ h
    @test info.result.x ≈ fill(sqrt(2), 2)

    # Replacing the dependent copy of x with a constant root leaves the
    # active equation unchanged. Both trials must use the same growth rule.
    P = ParameterHomotopy(System([x^2 - p, y^2 - 1], [x, y], [p]), [1], [2])
    independent = path_info(Tracker(P; options = settings), [1, 1])
    @test independent.contraction[1] ≈ info.contraction[1] rtol = 1.0e-3
    @test independent.Δt[1:2] ≈ info.Δt[1:2]
    @test independent.result.x ≈ [sqrt(2), 1]

    legacy = PathInfo(info.t, info.Δt, info.accepted, info.norm_x, info.precision, info.result)
    @test all(isnan, legacy.contraction)
    @test all(
        isnan, path_info(
            Tracker(G; options = (; max_newton = 1, max_steps = 2)),
            [1, 1]
        ).contraction
    )

    # Compare ordered scalar and packed endpoints, including partial batches.
    F = InterpretedSystem(System([x^16 - p, y^16 - 1], [x, y], [p]))
    H = ParameterHomotopy(F, [1], [im])
    starts = [ComplexF64[cispi(i / 8), cispi(-i / 8)] for i in 0:7]
    T = Tracker(H; options = opts)
    set_scale!(T, starts)
    ref = [track(T, x₀) for x₀ in starts]
    for width in (2, 3, 4, 7, 8)
        batch = hc.HCCore.first_pass([H], starts[1:width], opts, 0.0, Dict(:first => 0.0), false)
        for (i, rec) in enumerate(batch)
            a, b = ref[i], only(rec.attempts)
            u, v = starts[i]
            @test is_success(a) && is_success(b)
            @test a.accepted_steps == b.accepted_steps
            @test a.rejected_steps == b.rejected_steps == 0
            @test norm(a.x - [u * cispi(1 / 32), v], Inf) < 1.0e-10
            @test norm(b.x - a.x, Inf) < 1.0e-10
        end
    end
end

@testset "Two sharp turns can swap roots in both directions" begin
    # The signs label distinct continuous branches. A reverse pass alone
    # can miss a swap if it follows the same shortcut on the way back.
    @var x y p b e c
    s = (p * (1 - p))^4 - b^4
    m(t, a) = 2 + t / 8 + a * (t^2 + 0.9t^3)
    f = (s^2 + e^2) * (x - m(p, c))^2 - (s - im * e)^2
    F = InterpretedSystem(System([f, y^4 - 1], [x, y], [p, b, e, c]))
    for gap in (0.015, 0.001)
        offset = 0.11
        δ = gap * offset^4
        H = ParameterHomotopy(F, [0, offset, δ, 0.01], [1, offset, δ, 0.01])
        function roots(t)
            d = (t * (1 - t))^4 - offset^4
            w = (d - im * δ) / hypot(d, δ)
            [ComplexF64[m(t, 0.01) + σ * w, im^j] for j in 0:3 for σ in (-1, 1)]
        end
        a, b₁ = roots(0.0), roots(1.0)
        for (G, starts, targets) in ((H, a, b₁), (reverse(H), b₁, a)), n in (1, 2, 4, 8)
            R = solve(
                G, starts[1:n]; workers = 1, show_progress = false, verify = :all,
                tearing = :none, detours = :none, targets = :regular, normalize = Inf,
                endgame = nothing, certify = :none, retrack = ()
            )
            @test length(R.records) == n
            for (i, r) in enumerate(R.records)
                @test r.start == i && r.status == :success && r.reverse == :ok
                @test norm(r.x - targets[i], Inf) < 1.0e-8
            end
        end
    end
end
