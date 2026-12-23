using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Test

@testset "Invariant regular Padé tracking" begin
    hc = HomotopyContinuation
    @test !(:RegularPathOptions in names(hc))
    opts = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
    @test TrackerOptions().regular == hc._STRICT_RULES
    @test opts.regular == hc._REGULAR_DEFAULT
    @var x z p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [4.0])

    @testset "Independent regular path options" begin
        all_rules = hc._REGULAR_DEFAULT
        @test TrackerOptions(; predictor = :taylor).regular == hc._REGULAR_OFF
        @test_throws ArgumentError Tracker(H; options = TrackerOptions(;
            predictor = :taylor, regular = all_rules))
        before = TrackerOptions(; β_τ = 0.8)
        keys = fieldnames(hc.RegularPathOptions)
        original = Tuple(getfield(before, k) for k in fieldnames(typeof(before)) if k != :regular)
        @test TrackerOptions(original...) == before
        for key in keys
            only_rule = hc.RegularPathOptions(; key => true)
            without = hc._regular_default(; key => false)
            @test all(k -> getfield(only_rule, k) == (k == key), keys)
            @test all(k -> getfield(without, k) == (k != key && getfield(all_rules, k)), keys)
            o = hc.with_options(before; regular = only_rule)
            @test hc._active_rules(H, o) == only_rule
            t = Tracker(H; options = o)
            path = init!(t, [1.0])
            step!(path)
            @test !is_finished(path)
            @test hc._has_probe(path.state) == hc._use_probe(only_rule)
            @test (path.state.history !== nothing) == (hc._use_probe(only_rule) || hc._use_det(only_rule))
            while !is_finished(path)
                step!(path)
            end
            @test is_success(path) && only(path_info(path).x) ≈ 2.0
        end
    end

    @testset "The same rules on every segment" begin
        rules(h, o = opts) = hc._active_rules(h, o)
        R = InterpretedSystem(System([x^2 - p, 2x^2 - 2p], [x], [p]))
        for h in (H, ParameterHomotopy(F, [1.0], [4.0]; path = :arc, bend = 0.5),
                ParameterHomotopy(F, [1.0], [4.0]; path = :geometric),
                ParameterHomotopy(R, [1.0], [4.0]),
                ParameterHomotopy(square_up(R; mode = :dense, seed = 1), [1.0], [4.0]))
            @test rules(h) == hc._REGULAR_DEFAULT
        end
        for kw in ((; β_τ = 0.1), (; mode = :endgame_sampler), (; mode = :chart), (; polish_cond = 1e6))
            @test rules(H, hc.with_options(opts; kw...)) == hc._REGULAR_DEFAULT
        end
        # The remainder probe needs the system at the parameters of the segment.
        G = InterpretedSystem(System([x^2 - 1], [x]))
        F1 = InterpretedSystem(System([x^2 - 4], [x]))
        @test rules(hc.CoefficientHomotopy(F1, G)) == hc._without_probe(hc._REGULAR_DEFAULT)
        # Without a trust region or third-order Padé steps there is no radius to guard.
        U_under = InterpretedSystem(System([x^2 + z^2 - p], [x, z], [p]))
        @test rules(ParameterHomotopy(U_under, [1.0], [4.0])) == hc._REGULAR_OFF
        for kw in ((; trust_region = false), (; β_τ = 0.0), (; predictor = :taylor))
            @test rules(H, hc.with_options(opts; kw...)) == hc._REGULAR_OFF
        end
        # Above β_τ = 0.8, work-saving relaxations turn off while branch safety guards stay active.
        @test rules(H, hc.with_options(opts; β_τ = nextfloat(0.8))) == hc._safety_only(opts.regular)
        @test_throws ArgumentError Tracker(H; options = hc.with_options(opts;
            predictor_order = 2, trust_region = false))
    end

    @testset "Distance to an algebraic singularity" begin
        # x(s) = a + b (d - s)^α has its singularity at distance d for every exponent.
        w = [1.0, 50.0]
        st = hc.TrackState(zeros(ComplexF64, 2), 1.0, 0.8)
        for α in (-1.0, -0.5, 1/3, 0.5, 2/3, 1.5), d in (1e-6, 0.3)
            jet = [-α * d^(α - 1), α * (α - 1) / 2 * d^(α - 2), -α * (α - 1) * (α - 2) / 6 * d^(α - 3)]
            X = ComplexF64[1 20; jet * [0.3 + 0.4im 7.0 - 2.0im]]
            τ = abs(jet[2] / jet[3])
            @test τ ≈ 3d / abs(2 - α)
            @test hc._regular_step_fast(X, w, st, τ)[5] ≈ d
        end
        # Smooth turning point (x₁ → 0 with bounded x₂, x₃): 3|x₃/x₂| ≪ |z|, keeps τ/3 floor (no Zeno trap).
        @test hc._singularity_distance(ComplexF64(-50.0), ComplexF64(0.01), 100.0) ≈ 100.0 / 3
        # Complex singularities near or ahead of the step (including ±90° and ±105°) still cap;
        # singularities squarely behind (>120°, e.g. 150° and 180°) and entire curves return Inf.
        for θ_deg in (0.0, 45.0, 90.0, -90.0, 105.0, -105.0)
            s0 = 0.2 * cis(deg2rad(θ_deg))
            @test hc._singularity_distance(0.25 / s0, 0.5 / s0, 0.4) ≈ 0.2
        end
        for θ_deg in (135.0, -150.0, 180.0)
            s0 = 0.2 * cis(deg2rad(θ_deg))
            @test isinf(hc._singularity_distance(0.25 / s0, 0.5 / s0, 0.4))
        end
        # Smooth inflection points ahead (x₂ → 0 with x₃/x₂ < 0) lie in the backward cone
        # and return Inf so the tracker steps over them; forward singularities return 1/|z| = 1/6
        # without being pushed past the singularity by an unconditional τ/3 floor.
        @test isinf(hc._singularity_distance(ComplexF64(0.0), ComplexF64(-2.0), 0.6))
        @test hc._singularity_distance(ComplexF64(0.0), ComplexF64(2.0), 0.6) ≈ 1 / 6
        # Entire function e^(λs) has 3(x₃/x₂) - 2(x₂/x₁) = 0 -> ρ = Inf, preserving expand_radius.
        λ = 1.0 + 0.5im
        X_ent = ComplexF64[1.0 1.0; λ λ; λ^2 / 2 λ^2 / 2; λ^3 / 6 λ^3 / 6]
        step_e, _, _, _, ρ_e = hc._regular_step_fast(X_ent, [1.0, 1.0], st, 0.1)
        @test isinf(ρ_e) && min(step_e, ρ_e) ≈ 0.16
        # `_segment_ends_at_target` distinguishes restarted target segments from boundary segments.
        S_seg = hc.SegmentState(H)
        @test hc._segment_ends_at_target(S_seg)
        hc.set_segment!(S_seg, H, 1.0, 0.1)
        @test !hc._segment_ends_at_target(S_seg)
        hc._set_restart!(S_seg, H, hc._line_segment(1.0, 0.1))
        @test !hc._segment_ends_at_target(S_seg)
        hc._set_restart!(S_seg, H, hc._line_segment(1.0, 0.0))
        @test hc._segment_ends_at_target(S_seg)
        # Steps toward a square-root endpoint no longer aim past it.
        r = track(Tracker(ParameterHomotopy(F, [1.0], [0.0]); options = opts), [1.0])
        @test abs(only(r.x)) < 1e-6 && r.rejected_steps < r.accepted_steps / 10
    end

    @testset "Coordinate Padé with a reduced trust multiplier" begin
        rules = hc._regular_default(; shared_predictor = false, expand_radius = false)
        o = TrackerOptions(; predictor = :pade21, regular = rules, β_τ = 0.5)
        arc = ParameterHomotopy(F, [1.0], [4.0]; path = :arc, bend = 0.5)
        for h in (H, arc)
            @test hc._active_rules(h, o) == rules
            t = Tracker(h; options = o)
            path = init!(t, [1.0])
            step!(path)
            @test hc._has_probe(path.state)
            while !is_finished(path)
                step!(path)
            end
            @test is_success(path) && only(path_info(path).x) ≈ 2.0
        end
        X = reshape(ComplexF64[1, 1, 1, 1], 4, 1)
        st = hc.TrackState(zeros(ComplexF64, 1), 1.0, o.β_τ)
        step, q = hc._regular_step(X, [1.0], st, 0.1, rules)
        @test step ≈ 0.05 && q === nothing
        expanded = hc._regular_default(; shared_predictor = false)
        step, q = hc._regular_step(X, [1.0], st, 0.1, expanded)
        @test step ≈ 0.1 && q === nothing
    end

    @testset "Shared denominator, resolution and scaling" begin
        q = 0.3 + 0.7im
        X = ComplexF64[0 1; -1 2; 3 2im; 0 0]
        X[4, :] .= q .* X[3, :]
        w = [1.0, 2.0]
        st = hc.TrackState(zeros(ComplexF64, 2), 1.0, 0.8)
        h, fit = hc._regular_step(X, w, st, 0.1)
        @test h ≈ 0.16 && fit ≈ q
        predictor = hc.RegularPathOptions(; shared_predictor = true)
        radius = hc.RegularPathOptions(; expand_radius = true)
        hp, qp = hc._regular_step(X, w, st, 0.1, predictor)
        hr, qr = hc._regular_step(X, w, st, 0.1, radius)
        @test hp ≈ 0.08 && qp ≈ q
        @test hr ≈ 0.16 && qr === nothing
        rapid = copy(X)
        rapid[2, 1] = 1001
        for speed in (true, false)
            rules = hc._regular_default(; branch_guards = speed)
            step, pole = hc._regular_step(rapid, w, st, 0.1, rules)
            if speed
                @test pole === nothing && step ≈ 0.03
            else
                @test pole ≈ q && step ≈ 0.16
            end
        end
        pred = hc._regular_predict!(similar(st.x), X, h, fit)
        @test pred ≈ X[1, :] + h * X[2, :] + h^2 * X[3, :] / (1 - h * q)
        X[4, 2] += 2im
        U = [1e-4, 1e4]
        h1, q1 = hc._regular_step(X, w, st, 0.1)
        h2, q2 = hc._regular_step(X .* transpose(U), w .* U, st, 0.1)
        @test h1 ≈ h2 && q1 ≈ q2
        @test abs(dot(X[3, :] ./ w, (X[4, :] - q1 * X[3, :]) ./ w)) < 1e-14
        X[3:4, 2] = [1e-12, 1e-11]
        @test first(hc._regular_step(X, w, st, 0.1)) ≈ 0.08
        @test last(hc._regular_step(zero(X), w, st, 0.1)) === nothing
        @test hc._guarded_limit_fwd(1e-6, 1e-6, 1e-8) == 3.5e-7
        @test hc._guarded_limit_fwd(1e-8, 1e-6, 1e-8) == 1e-8
        @test hc._guarded_limit_fwd(1e-6, 3e-6, 1e-8) == 1e-6
        # A large complex speed can have both components below 1000.
        rapid[2, 1] = (710 + 710im) * w[1]
        @test last(hc._regular_step(rapid, w, st, 0.1)) === nothing
    end

    @testset "Step-1 W probe signature lifecycle" begin
        st = hc.TrackState(ComplexF64[1], 0.1)
        w = [2.0]
        v = hc._probe_dir(1)
        probe(z, init = false) = hc._probe_test!(st, w, init, i -> 2 * (v + z))
        @test hc._check_probe(hc._REGULAR_DEFAULT, st)
        @test !probe(1.0, true)
        @test hc._has_probe(st) && only(st.history.signature) ≈ 1.0
        @test probe(cispi(0.6))
        hc._regular_retry!(st, 0.5, 0.1)
        @test only(st.history.signature) ≈ 1.0
        @test !probe(0.5im)
        @test !probe(NaN)
        @test !probe(0.0)
        saved = hc.copy_track_state(st)
        st.accepted = 1
        @test !hc._check_probe(hc._REGULAR_DEFAULT, st)
        hc.reset_track_state!(st, ComplexF64[1], TrackerOptions())
        @test !hc._has_probe(st) && hc._has_probe(saved)
    end

    @testset "A quadratic translation preserves branch labels" begin
        @var t e
        for u in (2, 2 + t^2)
            G = InterpretedSystem(System([(x - u)^2 - (t^2 + e^2)], [x], [t, e]))
            line = ParameterHomotopy(G, [-0.371, 0.001], [0.629, 0.001])
            center(s) = u isa Integer ? 2.0 : 2.0 + s^2
            roots(s) = [[center(s) + sign * sqrt(s^2 + 1e-6)] for sign in (-1, 1)]
            goals = roots(0.629)
            res = solve(line, roots(-0.371); options = opts, workers = 1, targets = :regular,
                endgame = false, certify = :none, show_progress = false)
            @test length(res.records) == 2
            @test all(j -> res.records[j].status === :success &&
                only(res.records[j].x) ≈ only(goals[j]), 1:2)
        end
    end

    @testset "Newton remainder and precision changes" begin
        f, g = x^2 - p, z^2 - 2p
        for eqs in ([f, g], [2(p + im) * f + g, (p + im) * f - 3g])
            G = InterpretedSystem(System(eqs, [x, z], [p]))
            T = Tracker(ParameterHomotopy(G, [1.0], [4.0]); options = opts)
            hc.set_segment!(T.seg, T.homotopy, 1, 0)
            for rung in (hc.F64, hc.F64_DD_RESIDUAL, hc.DOUBLE_DOUBLE, hc.QUAD_DOUBLE)
                T.rung[] = rung
                y = ComplexF64[1.1 - 0.1im, 1.3 + 0.3im]
                st = hc.TrackState(copy(y), 1.0, 0.8)
                T.w .= [1.4, 2.0]
                v = T.w .* hc._probe_dir.(1:2)
                B = rung == hc.DOUBLE_DOUBLE ? hc.dd_buffer(T) :
                    rung == hc.QUAD_DOUBLE ? hc.qd_buffer(T) : nothing
                B === nothing || (B.x .= y)
                @test hc.newton_update!(T, y, 1.0, st)
                @test hc.taylor_coefficients!(T, y, 1.0, st)
                fs, solves = st.factorizations, st.solves
                @test !hc._scalar_probe!(T, st, true)
                @test st.factorizations == fs && st.solves == solves + 1
                @test st.history.signature ≈ v.^2 ./ (2 .* y .* T.w) rtol = 2e-12
                for sign in (-1.0, 1.0)
                    T.x̂ .= sign .* y
                    B === nothing || (B.x̂ .= T.x̂)
                    @test hc.newton_update!(T, T.x̂, 0.0, st)
                    hc._remember_probe!(T, st)
                    B === nothing || (B.x̂ .-= B.Δx)
                    T.x̂ .-= T.Δx
                    T.Δx .= NaN  # A chord solve can overwrite this array.
                    fs, solves = st.factorizations, st.solves
                    @test hc._scalar_probe!(T, st, false) == (sign < 0)
                    @test st.factorizations == fs && st.solves == solves + 1
                end
                cp = hc.copy_track_state(st)
                hc.reset_track_state!(st, y, opts)
                @test !hc._has_probe(st) && hc._has_probe(cp)
                @test isempty(st.history.update) && length(cp.history.update) == 2
            end
        end
        st = hc.TrackState(ones(ComplexF64, 2), 1.0, 0.8)
        @test !hc._probe_test!(st, ones(2), true, hc._probe_dir)
        @test !hc._probe_test!(st, ones(2), false, i -> hc._probe_dir(i) - 1)
        @test !hc._probe_test!(st, ones(2), false, i -> NaN + im)
        # A constant component dominates the global dot product. Check
        # the individual reversal only above the displacement at both ends.
        probe(v, init) = hc._probe_test!(st, ones(2), init,
            i -> hc._probe_dir(i) + (i == 1 ? v : 100.0))
        @test !probe(0.5, true)
        @test !probe(-0.1, false)
        @test probe(-0.5, false)
    end

    @testset "A stationary quadratic can hide an exchange" begin
        @var y t e a
        u = 2 + t^2 - t^3 / 3
        f = (t + im * e) * ((x - u)^2 - (t^2 + e^2))
        g = (z - 2)^2 - a^2
        G = InterpretedSystem(System([f, g, y^4 - 1], [x, z, y], [t, e, a]))
        b, gap, sep = 0.011, 1e-5, 1e-4
        line = ParameterHomotopy(G, [-b, gap, sep], [1 - b, gap, sep])
        root_at(s, j) = ComplexF64[2 + s^2 - s^3 / 3 + (-1)^j * sqrt(s^2 + gap^2),
            2 + sep, im^((j - 1) ÷ 2)]
        starts = [root_at(-b, j) for j in 1:8]
        r = track(Tracker(line; options = opts), starts[1])
        @test is_success(r) && norm(r.x - root_at(1 - b, 1), Inf) < 1e-8
        rec = hc.first_pass([line], starts, opts, 0.0, Dict(:first => 0.0), false)
        for j in eachindex(starts)
            @test rec[j].status === :success && norm(rec[j].x - root_at(1 - b, j), Inf) < 1e-8
        end

        # A small Float64 residual from cancellation let all eight paths
        # drift to the opposite branch even as the steps became smaller.
        mixed = InterpretedSystem(System([2 * f + g, f - 3 * g, y^4 - 1], [x, z, y], [t, e, a]))
        gap = 1.1509824544889134e-7
        sep = 0.0021370945935248837
        s = complex(-0.0029019992500172284, -0.9717711525186257 * gap)
        line = ParameterHomotopy(mixed, [s, gap, sep], [1 + s, gap, sep])
        starts = [root_at(s, j) for j in 1:8]
        rec = hc.first_pass([line], starts, opts, 0.0, Dict(:first => 0.0), false)
        for j in eachindex(starts)
            @test rec[j].status === :success && norm(rec[j].x - root_at(1 + s, j), Inf) < 1e-8
        end
        jet = ComplexF64[0 0; 1 2]
        weights = [1.0, 2.0]
        limit = 128 * opts.newton_tol
        @test hc._guarded_residual(limit, opts, jet, weights)
        @test !hc._guarded_residual(nextfloat(limit), opts, jet, weights)
        @test !hc._guarded_residual(0.0, hc.with_options(opts; residual = :float64), jet, weights)
        @test !hc._guarded_residual(limit, opts, jet, ones(2))
    end

    @testset "Pause, restart and budgets" begin
        for path in (:linear, :arc)
            G = ParameterHomotopy(F, [1.0], [4.0]; path, bend = path === :arc ? 0.15 : 0.0)
            t = Tracker(G; options = opts)
            a = track(t, ComplexF64[1])
            @test is_success(a) && only(a.x) ≈ 2
            path = init!(t, ComplexF64[1])
            while !is_finished(path)
                step!(path)
            end
            @test all(k -> isequal(getfield(a, k), getfield(path.state, k)), fieldnames(PathResult))
            prefix = hc.track_line(t, ComplexF64[1], 1, true)
            @test prefix isa hc.TrackState
            @test prefix.history !== nothing && hc._det_valid(prefix.history.det_curr)
            b = hc.drive_line(t, prefix, opts.max_steps, false)
            @test all(k -> isequal(getfield(a, k), getfield(b, k)), fieldnames(PathResult))
        end
        for n in (7, 8, 9, 49)
            starts = [ComplexF64[isodd(i) ? 1 : -1] for i in 1:n]
            o = hc.with_options(opts; max_cost_units = 1)
            rec = hc.first_pass([H], starts, o, 0.0, Dict(:first => 0.0), false)
            @test length(rec) == n
            @test all(r -> r.status === :max_steps && only(r.attempts).cost_units == 1, rec)
        end
    end

    @testset "Two moving quadratics at a small radius" begin
        # Both coordinate pairs approach a branch point at the same time.
        # The real part of r² + gap² stays positive along the segment.
        @var y t e
        u = 2 + t^2 - t^3 / 3
        eqs = [(v - u)^2 - (t^2 + e^2) for v in (x, z)]
        G = InterpretedSystem(System([eqs; y^4 - 1], [x, z, y], [t, e]))
        o = hc._regular_tracking_options(hc.first_pass_options(:fast))
        for (b, gap, η) in ((0.6608018426508295, 6.395409648614418e-8, 0.9985451512721761),
                (0.2110907369808083, 1.2035640545432421e-8, 0.9502432125916037))
            s = complex(-b, η * gap)
            H2 = ParameterHomotopy(G, ComplexF64[s, gap], ComplexF64[s + 1, gap])
            function root_pair(r, j)
                d = 2 + r^2 - r^3 / 3
                v = sqrt(r^2 + gap^2)
                ComplexF64[d + (-1)^j * v, d + (-1)^((j - 1) ÷ 2) * v, im^((j - 1) ÷ 4)]
            end
            starts = [root_pair(s, j) for j in 1:8]
            rec = hc.first_pass([H2], starts, o, 0.0, Dict(:first => 0.0), false)
            @test all(j -> rec[j].status === :success &&
                norm(rec[j].x - root_pair(s + 1, j), Inf) < 1e-8, eachindex(starts))
        end
    end

    @testset "Known branch through a close crossing" begin
        # The real part of t² + e² is positive throughout. The principal
        # square root therefore labels each branch independently of tracking.
        @var y t e
        u = 2 + t^2 - t^3 / 3
        f = (x - u)^2 - (t^2 + e^2)
        g = z - (1 + t^2)
        a = (t + im * e) * f
        for (eqs, b, gap, η) in (
                ([2a + g, a - 3g], 0.0015597228189223285, 2.837389860965497e-7, -0.6812926695462027),
                ([f, g], 0.371, 1e-7, 0.95),
                ([(1 + im * t) * f, g], 0.5037219523939674, 3.8638473682821224e-8, 0.998351447445736))
            G = InterpretedSystem(System([eqs; y^4 - 1], [x, z, y], [t, e]))
            p0 = complex(-b, η * gap)
            p1 = p0 + 1
            arc = ParameterHomotopy(G, ComplexF64[p0, gap], ComplexF64[p1, gap])
            root(r, j) = ComplexF64[2 + r^2 - r^3 / 3 + (-1)^j * sqrt(r^2 + gap^2),
                1 + r^2, im^((j - 1) ÷ 2)]
            starts = [root(p0, j) for j in 1:8]
            target = [root(p1, j) for j in 1:8]
            T = Tracker(arc; options = opts)
            for j in 1:2
                r = track(T, starts[j])
                @test is_success(r) && norm(r.x - target[j], Inf) < 1e-8
            end
            # Reuse the slot buffers across full and partial batches.
            ws = Ref{Any}(nothing)
            for n in (8, 7, 8)
                rec = hc.first_pass([arc], starts[1:n], opts, 0.0, Dict(:first => 0.0),
                    false; Ws_ref = ws)
                @test all(j -> rec[j].status === :success &&
                    norm(rec[j].x - target[j], Inf) < 1e-8, 1:n)
            end
        end
    end
end

# A successful correction can land on the wrong branch. Check the actual
# assignment in a mixed batch, including the fifth path near the crossing.
module GuardedBranchTests
using HomotopyContinuation, HomotopyContinuation.ModelKit, Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "benchmarks", "harness", "load_system.jl"))

@testset "Fano branch assignment" begin
    hc = HomotopyContinuation
    sys = load_system("hcjl/fano_quintic_lines.toml")
    F = InterpretedSystem(build_system(sys, Variable, System))
    data = TOML.parsefile(joinpath(@__DIR__, "fixtures", "guarded_fano.toml"))
    vec64(xs) = ComplexF64[complex(pair...) for pair in xs]
    p, q = vec64(data["p"]), vec64(data["q"])
    starts, goals = vec64.(data["starts"]), vec64.(data["goals"])
    opts = hc._regular_tracking_options(hc.first_pass_options(:fast))
    strict = hc.with_options(opts; predictor = :pade21, β_τ = 0.05, max_newton = 4,
        initial_step = 0.005, regular = hc._safety_only(opts.regular))
    rules = hc._regular_default(; shared_predictor = false, expand_radius = false)
    coordinate = hc.with_options(opts; predictor = :pade21, regular = rules, β_τ = 0.5)
    for selected in (opts, coordinate)
        w = only(hc._make_monodromy_workers(F, p, selected, strict, false, 1, nothing, false; arc = true))
        @test hc._worker_track_chunk!(w, starts, p, q, false, data["bend"]) == length(starts)
        for (j, goal) in enumerate(goals)
            r = w.sink.results[j]
            @test r.status === :success
            @test norm(r.x - goal, Inf) <= 1e-8 * max(1.0, norm(goal, Inf))
        end
    end
    H = ParameterHomotopy(F, p, q; path = :arc, bend = data["bend"])
    r = track(Tracker(reverse(H); options = strict), goals[5])
    @test is_success(r)
    @test norm(r.x - starts[5], Inf) <= 1e-8 * max(1.0, norm(starts[5], Inf))
end

@testset "Steiner conics with rapid motion in a small parameter interval" begin
    hc = HomotopyContinuation
    sys = load_system("tier_a/steiner_conics.toml")
    F = InterpretedSystem(build_system(sys, Variable, System))
    data = TOML.parsefile(joinpath(@__DIR__, "fixtures", "guarded_steiner.toml"))
    vec64(xs) = ComplexF64[complex(pair...) for pair in xs]
    H = ParameterHomotopy(F, vec64(data["p"]), vec64(data["q"]))
    starts, goals = vec64.(data["starts"]), vec64.(data["goals"])
    opts = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
    # A test on the parameter radius alone changed the fourth assignment.
    # Save the scales of the original 3264 starts for this smaller batch.
    rules = hc._regular_default(; shared_predictor = false, expand_radius = false)
    coordinate = hc.with_options(opts; predictor = :pade21, regular = rules, β_τ = 0.5)
    for selected in (opts, coordinate)
        rec = hc.first_pass([H], starts, selected, 0.0, Dict(:first => 0.0), false; scale = data["scale"])
        for (j, goal) in enumerate(goals)
            r = first(rec[j].attempts)
            @test r.status === :success
            @test norm(r.x - goal, Inf) <= 1e-8 * max(1.0, norm(goal, Inf))
        end
    end
end
end

@testset "Guarded first step with block-Schur and slot factors" begin
    hc = HomotopyContinuation
    @var x[1:40] p
    z = [v^2 - p for v in x]
    g = sum(z[1:10])
    eqs = Expression[]
    for k in 1:10
        a, b, c = z[(3k + 8):(3k + 10)]
        append!(eqs, (a + g, b + g, c + g, a + b + c + 3g + z[k]))
    end
    F = InterpretedSystem(System(eqs, x, [p]))
    H = ParameterHomotopy(F, [1.0], [4.0])
    @test hc.BatchWorkspace(H).lu8.tag == hc.BLU_BLOCK_SCHUR
    starts = [[isodd(j >> mod(i, 4)) ? 1.0 : -1.0 for i in 1:40] for j in 1:9]
    for config in (hc._REGULAR_DEFAULT,
            hc.RegularPathOptions(; first_probe = true), hc.RegularPathOptions(; early_newton = true))
        opts = TrackerOptions(; β_τ = 0.8, regular = config)
        rec = hc.first_pass([H], starts, opts, 0.0, Dict(:first => 0.0), false)
        @test all(j -> rec[j].status === :success &&
            norm(rec[j].x - 2 * starts[j], Inf) < 1e-8, eachindex(starts))
    end

    # Dense coupled n=58 (> BATCH_MAX_DENSE_N = 56) exercises BLU_SLOT factors.
    @var y[1:58]
    zy = [v^2 - p for v in y]
    gy = sum(zy)
    F_slot = InterpretedSystem(System([zy[i] + 0.01 * gy for i in 1:58], y, [p]))
    H_slot = ParameterHomotopy(F_slot, [1.0], [4.0])
    @test hc._slot_factors(hc.BatchWorkspace(H_slot))
    starts_s = [[isodd(j >> mod(i, 4)) ? 1.0 : -1.0 for i in 1:58] for j in 1:9]
    for config in (hc._REGULAR_DEFAULT,)
        opts = TrackerOptions(; β_τ = 0.8, regular = config)
        rec = hc.first_pass([H_slot], starts_s, opts, 0.0, Dict(:first => 0.0), false)
        @test all(j -> rec[j].status === :success &&
            norm(rec[j].x - 2 * starts_s[j], Inf) < 1e-8, eachindex(starts_s))
    end
end

@testset "Matrix-invariant determinant guards and re-anchoring" begin
    hc = HomotopyContinuation
    @test hc.DEFAULT_FIRST_PASS.regular == hc._REGULAR_DEFAULT
    for prof in (:fast, :default, :thorough)
        o = hc.first_pass_options(prof)
        @test o.regular == hc._REGULAR_DEFAULT
        strict_m = hc._monodromy_strict_options(MonodromyOptions(; profile = prof))
        @test strict_m.regular == hc._safety_only(o.regular)
    end

    # 1. Exactness of universal `_det_logpolar` across SplitLU, BatchSplitLU, SchurLU,
    #    BatchSchurLU, TriSchurLU, BatchTriSchurLU, BandedLU, BatchBandedLU, SplitDDLU, ExtLU.
    @testset "Universal _det_logpolar exactness" begin
        rng = Random.MersenneTwister(42)
        for n in (4, 8)
            A = randn(rng, ComplexF64, n, n)
            d_ref = det(A)
            F = hc.SplitLU(n)
            hc.factorize!(F, A)
            ok, ld, ph = hc._det_logpolar(F, 1)
            @test ok && isapprox(exp(ld) * ph, d_ref; rtol = 1e-11)

            Fdd = hc.SplitDDLU(n)
            hc.factorize!(Fdd, hc.ComplexDF64.(A))
            ok_dd, ld_dd, ph_dd = hc._det_logpolar(Fdd, 1)
            @test ok_dd && isapprox(exp(ld_dd) * ph_dd, d_ref; rtol = 1e-11)

            # BatchSplitLU{8}
            BF = hc.BatchSplitLU{8}(n)
            As = [randn(rng, ComplexF64, n, n) for _ in 1:8]
            M8 = Matrix{ModelKit.ComplexVec8}(undef, n, n)
            for j in 1:n, i in 1:n
                M8[i, j] = ModelKit.ComplexVec8(
                    ntuple(w -> real(As[w][i, j]), Val(8)),
                    ntuple(w -> imag(As[w][i, j]), Val(8)))
            end
            hc.batch_factorize!(BF, M8)
            for w in 1:8
                okb, ldb, phb = hc._det_logpolar(BF, w)
                @test okb && isapprox(exp(ldb) * phb, det(As[w]); rtol = 1e-11)
            end
        end

        # Verify `_det_logpolar` across EVERY structural LU family (scalar + 8-wide batch):
        # SchurLU, BatchSchurLU, BlockSchurLU, BatchBlockSchurLU, TriSchurLU, BatchTriSchurLU,
        # BandedLU, BatchBandedLU, ConstRowSchurLU, BatchConstRowSchurLU, plus BandedLU handoff sync.
        function _pack_mat8(As)
            nr, nc = size(As[1])
            [ModelKit.ComplexVec8(ntuple(w -> real(As[w][i, j]), Val(8)),
                                  ntuple(w -> imag(As[w][i, j]), Val(8))) for i in 1:nr, j in 1:nc]
        end

        # (a) BandedLU & BatchBandedLU{8} with nontrivial rperm/cperm + handoff sign sync
        for (n_b, kl_b, ku_b) in ((10, 1, 2), (16, 2, 2))
            rperm = Random.randperm(rng, n_b)
            cperm = Random.randperm(rng, n_b)
            # Ensure odd static parity on the first case to exercise sign flip in handoff sync
            if n_b == 10 && (hc._perm_odd(rperm) ⊻ hc._perm_odd(cperm)) == false
                rperm[1], rperm[2] = rperm[2], rperm[1]
            end
            spec_b = (; kl = kl_b, ku = ku_b, rperm, cperm, cost = 0.0)
            As_b = [zeros(ComplexF64, n_b, n_b) for _ in 1:8]
            for w in 1:8, j in 1:n_b, i in max(1, j - ku_b):min(n_b, j + kl_b)
                As_b[w][rperm[i], cperm[j]] = randn(rng, ComplexF64)
            end
            Fb = hc.BandedLU(spec_b, n_b)
            FB8 = hc.BatchBandedLU{8}(spec_b, n_b)
            hc.batch_factorize!(FB8, _pack_mat8(As_b))
            sgn_b = hc._banded_static_odd(Fb) ? -1.0 : 1.0
            for w in 1:8
                hc.factorize!(Fb, As_b[w])
                ok_s, ld_s, ph_s = hc._det_logpolar(Fb, 1)
                ok_8, ld_8, ph_8 = hc._det_logpolar(FB8, w)
                @test ok_s && isapprox(exp(ld_s) * ph_s, sgn_b * det(As_b[w]); rtol = 1e-11)
                @test ok_8 && isapprox(exp(ld_8) * ph_8, sgn_b * det(As_b[w]); rtol = 1e-11)
            end
            # Verify handoff sign sync between BatchSolverLU(BatchBandedLU) and SolverLU(SplitLU)
            if n_b == 10
                @test hc._banded_static_odd(FB8)
                st_b = hc.TrackState(zeros(ComplexF64, n_b), 0.1, 0.8)
                hc._det_store_init!(st_b, hc._det_raw(FB8, 1))
                pb = st_b.history
                pb.det_trial = hc._det_raw(FB8, 2)
                hc._det_commit!(st_b, 0.1)
                pb.det_trial = hc._det_raw(FB8, 3)
                hc._det_sync_handoff_sign!(st_b, hc.BatchSolverLU(FB8), hc.SolverLU(hc.SplitLU(n_b)))
                @test isapprox(ComplexF64(pb.det_past.r, pb.det_past.i) * ldexp(1.0, pb.det_past.e), det(As_b[1]); rtol = 1e-11)
                @test isapprox(ComplexF64(pb.det_curr.r, pb.det_curr.i) * ldexp(1.0, pb.det_curr.e), det(As_b[2]); rtol = 1e-11)
                @test isapprox(ComplexF64(pb.det_trial.r, pb.det_trial.i) * ldexp(1.0, pb.det_trial.e), det(As_b[3]); rtol = 1e-11)
            end
        end

        # (b) TriSchurLU & BatchTriSchurLU{8}
        let k_t = 9, g_t = 4, n_t = 13
            rp_t = Random.randperm(rng, n_t); cp_t = Random.randperm(rng, n_t)
            tr_r, tr_c = rp_t[1:k_t], cp_t[1:k_t]
            rm_r, rm_c = rp_t[(k_t + 1):n_t], cp_t[(k_t + 1):n_t]
            rv_t = [Int[] for _ in 1:n_t]
            for i in 1:k_t
                r = tr_r[i]
                for j in 1:i; push!(rv_t[r], tr_c[j]); end
                append!(rv_t[r], rm_c); sort!(unique!(rv_t[r]))
            end
            for i in 1:g_t
                r = rm_r[i]
                append!(rv_t[r], tr_c); append!(rv_t[r], rm_c); sort!(unique!(rv_t[r]))
            end
            spec_t = hc._build_tri_schur_spec(rv_t, n_t, tr_r, tr_c)
            @test spec_t !== nothing
            As_t = [zeros(ComplexF64, n_t, n_t) for _ in 1:8]
            for w in 1:8
                for r in 1:n_t, c in rv_t[r]; As_t[w][r, c] = randn(rng, ComplexF64); end
                for i in 1:k_t; As_t[w][tr_r[i], tr_c[i]] += 4.0; end
            end
            Ft = hc.TriSchurLU(spec_t)
            FT8 = hc.BatchTriSchurLU{8}(spec_t)
            hc.batch_factorize!(FT8, _pack_mat8(As_t))
            sgn_t = hc._tri_schur_static_odd(spec_t) ? -1.0 : 1.0
            for w in 1:8
                hc.factorize!(Ft, As_t[w])
                @test !Ft.fallback[] && !FT8.fallback[w]
                ok_s, ld_s, ph_s = hc._det_logpolar(Ft, 1)
                ok_8, ld_8, ph_8 = hc._det_logpolar(FT8, w)
                @test ok_s && isapprox(exp(ld_s) * ph_s, sgn_t * det(As_t[w]); rtol = 1e-11)
                @test ok_8 && isapprox(exp(ld_8) * ph_8, sgn_t * det(As_t[w]); rtol = 1e-11)
            end
        end

        # (c) SchurLU & BatchSchurLU{8} (3 groups of 3 = 9×9)
        let
            @var sx[1:3] sy[1:3] sz[1:3] sp
            svars = vcat(sx, sy, sz)
            seqs = Expression[]
            gsum = sum(sx) + sp
            for i in 1:3
                append!(seqs, [
                    sy[i]^2 + sz[i] + gsum,
                    sy[i] + 2 * sz[i]^2 - sx[i],
                    sy[i] * sz[i] + sx[i]^2 - sp,
                ])
            end
            F_sc = InterpretedSystem(System(seqs, svars, [sp]))
            layout_sc = hc.schur_layout(F_sc)
            @test layout_sc !== nothing
            Fs_lu = hc.SchurLU(layout_sc)
            FB_sc = hc.BatchSchurLU{8}(layout_sc)
            As_sc = [zeros(ComplexF64, 9, 9) for _ in 1:8]
            u_tmp = zeros(ComplexF64, 9)
            for w in 1:8
                ModelKit.evaluate_and_jacobian!(u_tmp, As_sc[w], F_sc, randn(rng, ComplexF64, 9) .+ 1.5, ComplexF64[1.2 + 0.1im * w])
            end
            hc.batch_factorize!(FB_sc, _pack_mat8(As_sc))
            sgn_sc = hc._schur_static_odd(Fs_lu.groups, Fs_lu.globals) ? -1.0 : 1.0
            for w in 1:8
                hc.factorize!(Fs_lu, As_sc[w])
                ok_s, ld_s, ph_s = hc._det_logpolar(Fs_lu, 1)
                ok_8, ld_8, ph_8 = hc._det_logpolar(FB_sc, w)
                @test ok_s && isapprox(exp(ld_s) * ph_s, sgn_sc * det(As_sc[w]); rtol = 1e-10)
                @test ok_8 && isapprox(exp(ld_8) * ph_8, sgn_sc * det(As_sc[w]); rtol = 1e-10)
            end
        end

        # (d) BlockSchurLU & BatchBlockSchurLU{8}
        let
            @var bx[1:15] bp
            bg = sum(bx[1:3])
            beqs = Expression[]
            for blk in 0:2
                l1, l2, l3, l4 = bx[4 + 4blk], bx[5 + 4blk], bx[6 + 4blk], bx[7 + 4blk]
                append!(beqs, [
                    l1^2 + l2 + l3 + l4 + bg,
                    l1 + 2 * l2^2 + l3 + bg,
                    l1 + l2 + 3 * l3^2 + l4 + bx[blk + 1],
                    l1 + l2 + l3 + 4 * l4^2 - bp,
                    l1 * l2 + l3 * l4 + bx[blk + 1]^2 - bp,
                ])
            end
            F_bl = InterpretedSystem(System(beqs, bx, [bp]))
            sa_bl = ModelKit.analyze_system(F_bl.system)
            spec_bl = hc._detect_block_schur(sa_bl.row_vars, sa_bl.col_rows, 15)
            @test spec_bl !== nothing
            Fbl = hc.BlockSchurLU(spec_bl, 15)
            FB_bl = hc.BatchBlockSchurLU{8}(spec_bl, 15)
            As_bl = [zeros(ComplexF64, 15, 15) for _ in 1:8]
            u_tmp = zeros(ComplexF64, 15)
            for w in 1:8
                ModelKit.evaluate_and_jacobian!(u_tmp, As_bl[w], F_bl, randn(rng, ComplexF64, 15) .+ 1.5, ComplexF64[1.1 + 0.2im * w])
            end
            hc.batch_factorize!(FB_bl, _pack_mat8(As_bl))
            sgn_bl = hc._block_schur_static_odd(Fbl) ? -1.0 : 1.0
            for w in 1:8
                hc.factorize!(Fbl, As_bl[w])
                ok_s, ld_s, ph_s = hc._det_logpolar(Fbl, 1)
                ok_8, ld_8, ph_8 = hc._det_logpolar(FB_bl, w)
                @test ok_s && isapprox(exp(ld_s) * ph_s, sgn_bl * det(As_bl[w]); rtol = 1e-10)
                @test ok_8 && isapprox(exp(ld_8) * ph_8, sgn_bl * det(As_bl[w]); rtol = 1e-10)
            end
        end

        # (e) ConstRowSchurLU & BatchConstRowSchurLU{8} (exact ratios det(S2)/det(S1) == det(A2)/det(A1))
        let
            @var cx[1:16] cp
            ceqs = Expression[]
            for i in 1:10
                push!(ceqs, (i + 1) * cx[i] + 0.5 * cx[mod1(i + 1, 10)] - 0.3 * cx[10 + mod1(i, 6)] - cp)
            end
            for j in 1:6
                push!(ceqs, cx[10 + j]^2 + cx[j] * cx[10 + mod1(j + 1, 6)] - cp)
            end
            F_cr = InterpretedSystem(System(ceqs, cx, [cp]))
            spec_cr = hc._detect_const_row_schur(F_cr, 16)
            @test spec_cr !== nothing
            Fcr = hc.ConstRowSchurLU(spec_cr)
            FB_cr = hc.BatchConstRowSchurLU{8}(spec_cr)
            As_cr = [zeros(ComplexF64, 16, 16) for _ in 1:8]
            u_tmp = zeros(ComplexF64, 16)
            for w in 1:8
                ModelKit.evaluate_and_jacobian!(u_tmp, As_cr[w], F_cr, randn(rng, ComplexF64, 16) .+ 1.2, ComplexF64[1.0 + 0.1im * w])
            end
            hc.batch_factorize!(FB_cr, _pack_mat8(As_cr))
            hc.factorize!(Fcr, As_cr[1])
            ok1s, ld1s, ph1s = hc._det_logpolar(Fcr, 1)
            ok1b, ld1b, ph1b = hc._det_logpolar(FB_cr, 1)
            @test ok1s && ok1b && !Fcr.use_dense[] && !FB_cr.use_dense[]
            d1_s = exp(ld1s) * ph1s; d1_b = exp(ld1b) * ph1b
            for w in 2:8
                hc.factorize!(Fcr, As_cr[w])
                ok_s, ld_s, ph_s = hc._det_logpolar(Fcr, 1)
                ok_b, ld_b, ph_b = hc._det_logpolar(FB_cr, w)
                @test ok_s && ok_b
                @test isapprox((exp(ld_s) * ph_s) / d1_s, det(As_cr[w]) / det(As_cr[1]); rtol = 1e-10)
                @test isapprox((exp(ld_b) * ph_b) / d1_b, det(As_cr[w]) / det(As_cr[1]); rtol = 1e-10)
            end
        end

        # Verify `_det_reanchor!` preserves exact determinant ratios across sign-flipped LU families.
        st = hc.TrackState(ComplexF64[1.0, 1.0], 0.05, 0.8)
        A0 = ComplexF64[2.0 0.5; -0.3 1.5]
        A1 = ComplexF64[1.2 0.4; -0.2 0.9]
        F0 = hc.SplitLU(2); hc.factorize!(F0, A0)
        F1 = hc.SplitLU(2); hc.factorize!(F1, A1)
        # Seed history with opposite sign (simulating a static_odd=true structural LU)
        d0 = hc._det_raw(F0, 1)
        hc._det_store_init!(st, hc._det_neg(d0))
        d1 = hc._det_raw(F1, 1)
        p = st.history
        p.det_trial = hc._det_neg(d1)
        hc._det_commit!(st, 0.1)
        # Re-anchor to exact +det(A1) (simulating escalation to SplitDDLU)
        hc._det_reanchor!(st, F1, 1)
        @test isapprox(ComplexF64(p.det_curr.r, p.det_curr.i) * ldexp(1.0, p.det_curr.e), det(A1); rtol = 1e-12)
        @test isapprox(ComplexF64(p.det_past.r, p.det_past.i) * ldexp(1.0, p.det_past.e), det(A0); rtol = 1e-12)
    end

    @testset "Step cap is independent of determinant scaling" begin
        st = hc.TrackState(ComplexF64[1], 1.0)
        p = hc._regular_history!(st)
        p.last_h = p.prev_h = 1.0
        p.det_ppast = hc._DetVal(1.5, 0.0, 1.5^2, 0)
        p.det_past = hc._DetVal(1.0, 0.0, 1.0, 0)
        p.det_curr = hc._DetVal(0.25, 0.0, 0.25^2, 0)
        cap = hc._det_step_cap(st, 1.0, hc._REGULAR_DEFAULT)
        @test 0 < cap < 1
        # The same middle determinant, represented as 0.5 * 2^1.
        p.det_past = hc._DetVal(0.5, 0.0, 0.5^2, 1)
        @test hc._det_step_cap(st, 1.0, hc._REGULAR_DEFAULT) ≈ cap
    end

    # 2. Adversarial A1 (row-swapped fold) & A5 (even/double simultaneous crossing with row mix)
    @testset "Row-swap and double-crossing invariance (A1, A5)" begin
        @var u v w y t e
        # A1: row-swapped moving quadratic (breaks pivot-prefix matching)
        s0 = 2 + t^2 - t^3 / 3
        f1 = (u - s0)^2 - (t^2 + e^2)
        g1 = v - (1 + t^2)
        F_a1 = InterpretedSystem(System([g1, f1], [u, v], [t, e]))
        gap = 1e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        H_a1 = ParameterHomotopy(F_a1, ComplexF64[p0, gap], ComplexF64[p1, gap])
        root_a1(r, sgn) = ComplexF64[2 + r^2 - r^3 / 3 + sgn * sqrt(r^2 + gap^2), 1 + r^2]
        opts_inv = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        T_a1 = Tracker(H_a1; options = opts_inv)
        for sgn in (1, -1)
            r = track(T_a1, root_a1(p0, sgn))
            @test is_success(r) && norm(r.x - root_a1(p1, sgn), Inf) < 1e-8
        end

        # A5: double simultaneous crossing ((-1)^2 = +1 det phase) + row mix
        f_u = (u - s0)^2 - (t^2 + e^2)
        f_v = (v - s0)^2 - (t^2 + e^2)
        F_a5 = InterpretedSystem(System([f_u + 0.3 * f_v, 0.2 * f_u - f_v, w - 1, y - 2], [u, v, w, y], [t, e]))
        H_a5 = ParameterHomotopy(F_a5, ComplexF64[p0, gap], ComplexF64[p1, gap])
        root_a5(r, su, sv) = ComplexF64[2 + r^2 - r^3 / 3 + su * sqrt(r^2 + gap^2),
            2 + r^2 - r^3 / 3 + sv * sqrt(r^2 + gap^2), 1.0, 2.0]
        T_a5 = Tracker(H_a5; options = opts_inv)
        for su in (1, -1), sv in (1, -1)
            r = track(T_a5, root_a5(p0, su, sv))
            @test is_success(r) && norm(r.x - root_a5(p1, su, sv), Inf) < 1e-8
        end
    end

    # 3. Adversarial A3 (n = 38 high-dimensional fold with non-SplitLU slot/batch tracking)
    @testset "High-dimensional n=38 fold invariance (A3)" begin
        @var q[1:38] t e
        s0 = 2 + t^2 - t^3 / 3
        eqs = Expression[(q[1] - s0)^2 - (t^2 + e^2)]
        for k in 2:38
            push!(eqs, q[k] - (1 + 0.01 * k * t))
        end
        F_a3 = InterpretedSystem(System(eqs, q, [t, e]))
        gap = 1e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        H_a3 = ParameterHomotopy(F_a3, ComplexF64[p0, gap], ComplexF64[p1, gap])
        root_a3(r, sgn) = ComplexF64[k == 1 ? (2 + r^2 - r^3 / 3 + sgn * sqrt(r^2 + gap^2)) : (1 + 0.01 * k * r) for k in 1:38]
        starts = [root_a3(p0, isodd(j) ? 1 : -1) for j in 1:8]
        goals = [root_a3(p1, isodd(j) ? 1 : -1) for j in 1:8]
        opts_inv = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        rec = hc.first_pass([H_a3], starts, opts_inv, 0.0, Dict(:first => 0.0), false)
        @test all(j -> rec[j].status === :success && norm(rec[j].x - goals[j], Inf) < 1e-8, eachindex(starts))
    end

    @testset "Restarts keep one clock for all parameters" begin
        @var x p q
        F = InterpretedSystem(System([x - p + q], [x], [p, q]))
        H = ParameterHomotopy(F, [1, 0], [2, 1])
        S = hc.SegmentState(H)
        T = Tracker(H)
        a = hc._advance_restart(hc._LinearRestart(0, 1), 0.1, 0.9)
        # Rounding the two new start coordinates to Float64 would break
        # p - q == 1 at the first restart. A second step can be below one ulp.
        for dt in (0.0, 1e-18)
            a = hc._advance_restart(a, dt, 1 - dt)
            hc._set_restart!(S, H, a)
            @test S.pt == ComplexF64[1.1, 0.1]
            @test S.tp_lin.data[2, :] == ComplexF64[0.9, 0.9]
            for B in (hc.dd_buffer(T), hc.qd_buffer(T))
                for at in (1.0, hc.StartTime(1e-18), 0.25, 0.0)
                    hc.extended_taylor_params!(B, S, H, at)
                    D = B.tp_lin.data
                    @test abs(D[1, 1] - D[1, 2] - 1) < 1e-30
                    @test abs(D[2, 1] - a.r) < 1e-30
                    @test D[2, 1] == D[2, 2]
                    expected = at isa hc.StartTime ? a.t + a.r * at.t : 1 - a.r * at
                    @test abs(D[1, 2] - expected) < 1e-30
                end
            end
        end
        @test a.t > hc.Float64x4(0.1)
        hc.set_segment!(S, H, 1, 0)
        B = hc.dd_buffer(T)
        hc.extended_taylor_params!(B, S, H, 1.0)
        @test B.tp_lin.data[1, :] == H.p
        @test B.tp_lin.data[2, :] == H.q - H.p
    end

    # 4. Real-axis restart on a sub-ulp pinch (A9 / Failure 2)
    @testset "Real-axis restart (A9)" begin
        @var u t e
        F_a9 = InterpretedSystem(System([u^2 - ((t - 0.5)^2 + e^2)], [u], [t, e]))
        for gap in (1e-16, 1e-18)
            H_a9 = ParameterHomotopy(F_a9, ComplexF64[0.0, gap], ComplexF64[1.0, gap])
            x0 = ComplexF64[sqrt(0.25 + gap^2)]
            # Along real t with real gap > 0, (t - 0.5)^2 + gap^2 > 0 everywhere so the
            # positive real branch continues smoothly to +sqrt(0.25 + gap^2) at t = 1.
            # The restart also covers the segment to the endgame boundary and the way back.
            for endgame in (nothing, :auto)
                R = solve(H_a9, [x0]; targets = :regular, endgame, detours = :none, certify = :none, verify = :all)
                @test length(R.records) == 1 && is_success(R.records[1])
                @test abs(R.records[1].x[1] - x0[1]) < 1e-10
                @test R.records[1].reverse === :ok
            end
        end
    end

    @testset "Detours only after the path itself is exhausted" begin
        @var u t e
        pair = InterpretedSystem(System([u^2 - (t^2 + e^2)], [u], [t, e]))
        pole = InterpretedSystem(System([(t^2 + e^2) * u^2 - 1], [u], [t, e]))
        b = 0.41
        # Two obstacles pinch the path at t = 0. A detour on either side exchanges the two
        # solutions, so each start keeps its endpoint only if the path stays on the line.
        for (F_p, root, gap) in ((pair, (t, e) -> hypot(t, e), 1e-18), (pole, (t, e) -> 1 / hypot(t, e), 1e-15))
            H_p = ParameterHomotopy(F_p, ComplexF64[-b, gap], ComplexF64[1 - b, gap])
            starts = [ComplexF64[s * root(-b, gap)] for s in (1, -1)]
            for endgame in (nothing, :auto)
                R = solve(H_p, starts; endgame, verify = :all, tearing = :none)
                @test all(j -> is_success(R.records[j]) &&
                    R.records[j].x[1] ≈ (1, -1)[j] * root(1 - b, gap), 1:2)
            end
        end
        # With the singularity on the path no continuation along it exists. A detour finds
        # the solutions; without an endgame the caller has to ask for it.
        H_0 = ParameterHomotopy(pair, ComplexF64[-b, 0], ComplexF64[1 - b, 0])
        starts = [ComplexF64[b], ComplexF64[-b]]
        found(; kw...) = sort([real(r.x[1]) for r in
            solve(H_0, starts; tearing = :none, kw...).records if is_success(r)])
        @test found() ≈ [b - 1, 1 - b]
        @test found(; endgame = nothing, detours = :local) ≈ [b - 1, 1 - b]
        @test isempty(found(; endgame = nothing))
    end

    # 5. Standalone branch_guards: fixed-t determinant stability on singular attractors
    @testset "Standalone branch_guards intra-Newton det stability" begin
        # 2-regular smooth 1D singular component {v = 0} of F(u, v) = (v + v^2, u*v + v^2):
        # Newton contracts quadratically onto {v = 0}, while det(J) collapses O(v) -> 0 at fixed t.
        @var u v t
        F_sing = InterpretedSystem(System([v + v^2, u * v + v^2 + 0 * t], [u, v], [t]))
        H_sing = ParameterHomotopy(F_sing, [0.0], [1.0])
        o_guard = TrackerOptions(; β_τ = 0.8, regular = hc.RegularPathOptions(; branch_guards = true))
        o_off = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_OFF)
        T_g = Tracker(H_sing; options = o_guard)
        T_0 = Tracker(H_sing; options = o_off)
        st_g = hc.TrackState(ComplexF64[1.0, 0.05], 0.05, 0.8)
        st_0 = hc.TrackState(ComplexF64[1.0, 0.05], 0.05, 0.8)
        hc.set_segment!(T_g.seg, H_sing, 1.0, 0.0); hc.update_weights!(T_g, st_g.x)
        hc.set_segment!(T_0.seg, H_sing, 1.0, 0.0); hc.update_weights!(T_0, st_0.x)
        T_g.x̂ .= ComplexF64[1.0, 1e-2]; T_0.x̂ .= ComplexF64[1.0, 1e-2]
        conv0, _, _, _ = hc.correct!(T_0, 0.5, st_0, hc._REGULAR_OFF)
        convg, _, _, _ = hc.correct!(T_g, 0.5, st_g, hc.RegularPathOptions(; branch_guards = true))
        @test conv0 # plain Newton accepts convergence onto singular {v = 0}
        @test !convg # branch_guards rejects the fixed-t determinant collapse

        # Benign regular quadratic step must still converge cleanly with branch_guards
        F_reg = InterpretedSystem(System([u^2 - (1 + t), v^2 - (2 + t)], [u, v], [t]))
        H_reg = ParameterHomotopy(F_reg, [0.0], [1.0])
        r_reg = track(Tracker(H_reg; options = o_guard), ComplexF64[1.0, sqrt(2.0)])
        @test is_success(r_reg) && norm(r_reg.x - ComplexF64[sqrt(2.0), sqrt(3.0)], Inf) < 1e-10
    end

    # 6. Start-count invariance, shifted narrow turns, and reverse_check! parity
    @testset "Prescribed-path start-count invariance and shifted narrow turns" begin
        @var u v p e
        F_gate = InterpretedSystem(System([(p^2 + e^2) * u^2 - (p - im * e)^2, v^8 - 1], [u, v], [p, e]))
        gap = 1e-18
        root_g(s) = (s - im * gap) / hypot(s, gap)
        branches_g(s, n) = [ComplexF64[sgn * root_g(s), cispi(k / 4)] for k = 0:7 for sgn in (1, -1)][1:n]
        H_gate = ParameterHomotopy(F_gate, [-1.0, gap], [1.0, gap])
        for n in (15, 16), d in (:default, :none)
            R = solve(H_gate, branches_g(-1.0, n); workers = 1, certify = :mild, verify = :all,
                detours = d, targets = :regular, endgame = nothing, show_progress = false)
            goals = branches_g(1.0, n)
            @test all(j -> is_success(R.records[j]) && norm(R.records[j].x - goals[j], Inf) < 1e-8, 1:n)
            @test all(rec -> rec.reverse === :ok, R.records)
        end

        # Shifted narrow turns across [0, 1] including near-0 and near-1 binary fractions
        F_off = InterpretedSystem(System([(p^2 + e^2) * u^2 - (p - im * e)^2], [u], [p, e]))
        for b in (1 / 256, 1 / 8, 1 / 2, 63 / 64, 255 / 256)
            H_off = ParameterHomotopy(F_off, [-b, gap], [1 - b, gap])
            starts = [ComplexF64[root_g(-b)], ComplexF64[-root_g(-b)]]
            goals = [ComplexF64[root_g(1 - b)], ComplexF64[-root_g(1 - b)]]
            R = solve(H_off, starts; workers = 1, certify = :mild, verify = :all,
                detours = :default, targets = :regular, endgame = nothing, show_progress = false)
            @test all(j -> is_success(R.records[j]) && norm(R.records[j].x - goals[j], Inf) < 1e-8, 1:2)
            @test all(rec -> rec.reverse === :ok, R.records)
        end
    end

    # 7. Hadamard row-norm extraction (BatchWorkspace & _ArcBatch) and _had_effective_dL decomposition
    @testset "Hadamard row-norm extraction and effective drop decomposition" begin
        buf = Float64[]
        # (a) Smooth O(n) drift on n = 24: each row shrinks by 1.05x -> dL_raw = 24*log(1.05) ≈ 1.17,
        #     Hadamard cancels smooth drift to dL_raw / n = log(1.05) ≈ 0.049.
        r_prev = fill(1.05^2, 24)
        r_next = fill(1.0, 24)
        dL_smooth = 24 * log(1.05)
        @test isapprox(hc._had_effective_dL(dL_smooth, r_prev, r_next, buf), log(1.05); rtol = 1e-12)

        # (b) Coupled 1-eigenvalue fold: row norms unchanged, |det J| shrinks by 4x -> preserved exactly.
        @test isapprox(hc._had_effective_dL(log(4.0), ones(24), ones(24), buf), log(4.0); rtol = 1e-12)

        # (c) Multi-row vanishing fold (2 of 8 and 4 of 12 rows): Q1 baseline preserves
        #     the exact per-row collapse rate uniformly for k <= 0.75*m even with negative Hadamard angle.
        r_p2 = vcat([16.0, 16.0], ones(6))
        r_n2 = ones(8)
        @test isapprox(hc._had_effective_dL(1.5 * log(4.0), r_p2, r_n2, buf), log(4.0); rtol = 1e-12)
        r_p4 = vcat(fill(100.0, 4), ones(8))
        r_n4 = ones(12)
        @test isapprox(hc._had_effective_dL(4 * log(10.0), r_p4, r_n4, buf), log(10.0); rtol = 1e-12)

        # (d) Simultaneous all-row collapse (fano #1577 / x_i^2 - t = 0): all 6 rows shrink 2.2x ->
        #     dL_raw = 6*log(2.2), dL_eff preserves exact per-row multiplicity log(2.2).
        @test isapprox(hc._had_effective_dL(6 * log(2.2), fill(2.2^2, 6), ones(6), buf), log(2.2); rtol = 1e-12)

        # (e) Exact parity between _batch_had_all! and sum(abs2, J[i,:]) on BatchWorkspace AND _ArcBatch{2,4}
        @var z[1:6] c[1:6]
        eqs = [z[i]^2 + 0.3 * z[mod1(i + 1, 6)] * z[mod1(i + 2, 6)] - c[i] for i in 1:6]
        F6 = InterpretedSystem(System(eqs, z, c))
        rng = Random.MersenneTwister(123)
        p0 = randn(rng, ComplexF64, 6); q0 = randn(rng, ComplexF64, 6)
        H_arc = ParameterHomotopy(F6, p0, q0; path = :arc, bend = 0.2)
        W = hc.BatchWorkspace(H_arc)
        o_def = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        for w = 1:8
            W.batch_ids[w] = w
            W.slots[w].x̂ .= randn(rng, ComplexF64, 6)
            W.r_buf[w] = 0.1 * w
        end
        hc._pack_batch_x!(W, 8, true)
        hc.pack_batch_homotopy!(W, W.homotopy, 1.0, 0.0, false, false)
        hc._evaluate_factor!(W, o_def, false)
        hc._batch_had_all!(W.slots, W.batch_ids, W, W, 8, false)
        u_sc = zeros(ComplexF64, 6); U_sc = zeros(ComplexF64, 6, 6)
        raw_p8 = reinterpret(reshape, Float64, W.p8)
        for w = 1:8
            pw = ComplexF64[ComplexF64(raw_p8[w, j], raw_p8[8 + w, j]) for j in 1:6]
            ModelKit.evaluate_and_jacobian!(u_sc, U_sc, F6, W.slots[w].x̂, pw)
            ref_rn2 = Float64[sum(abs2, @view U_sc[i, :]) for i in 1:6]
            @test W.slots[w].st.history.had_has_trial
            @test isapprox(W.slots[w].st.history.had_trial, ref_rn2; rtol = 1e-12)
        end
        # Same check for _ArcBatch{2} and _ArcBatch{4}
        for m_arc in (2, 4)
            A = hc._batch_buffers(W, m_arc, o_def)
            @test A isa hc._ArcBatch{m_arc}
            hc._pack_batch_x!(A, m_arc, true)
            hc.pack_batch_homotopy!(A, A.homotopy, 1.0, 0.0, false, false)
            hc._evaluate_factor!(A, o_def, false)
            hc._batch_had_all!(W.slots, W.batch_ids, A, W, m_arc, false)
            raw_pa = reinterpret(reshape, Float64, A.p8)
            for w = 1:m_arc
                pw = ComplexF64[ComplexF64(raw_pa[w, j], raw_pa[m_arc + w, j]) for j in 1:6]
                ModelKit.evaluate_and_jacobian!(u_sc, U_sc, F6, W.slots[w].x̂, pw)
                ref_rn2 = Float64[sum(abs2, @view U_sc[i, :]) for i in 1:6]
                @test W.slots[w].st.history.had_has_trial
                @test isapprox(W.slots[w].st.history.had_trial, ref_rn2; rtol = 1e-12)
            end
        end
    end

    # 8. Coherent forward-pole recovery in _regular_step_fast (catches tiny-amplitude sharp poles, rejects noise)
    @testset "Coherent forward-pole guard in _regular_step_fast" begin
        rules_f = hc._REGULAR_DEFAULT
        st1 = hc.TrackState(ComplexF64[-1.0], 0.05, 0.8)
        # Sharp tiny-amplitude pole (b = 1/256, eps = 1e-18): pole_distance returns NO_POLE=1.0,
        # but coherent geometric ratio x2/x1 == x3/x2 == +256 recovers τ_fwd = 1/256.
        X_sharp = reshape(ComplexF64[-1.0 - 2.56e-16im, -6.5536e-14im, -1.6777216e-11im, -4.294967296e-9im], 4, 1)
        step_s, _, _, τ_s = hc._regular_step_fast(X_sharp, [1.0], st1, 1.0, rules_f)
        @test isapprox(τ_s, 1 / 256; rtol = 1e-12)
        @test step_s <= 0.8 * (1 / 256) + 1e-15
        # Incoherent roundoff noise must still be ignored (τ_fwd == Inf)
        X_noise = ComplexF64[1.0; 1e-16; 1e-15; 1e5;;]
        _, _, _, τ_n = hc._regular_step_fast(X_noise, [1.0], st1, 1.0, rules_f)
        @test isinf(τ_n)
    end

    # 9. BatchBlockSchurLU SIMD det parity with scalar _det_raw
    @testset "BatchBlockSchurLU SIMD determinant parity" begin
        @var x[1:40] p
        z = [v^2 - p for v in x]
        g = sum(z[1:10])
        eqs = Expression[]
        for k in 1:10
            a, b, c = z[(3k + 8):(3k + 10)]
            append!(eqs, (a + g, b + g, c + g, a + b + c + 3g + z[k]))
        end
        F_bs = InterpretedSystem(System(eqs, x, [p]))
        H_bs = ParameterHomotopy(F_bs, [1.0 + 0.2im], [3.5 - 0.1im])
        W = hc.BatchWorkspace(hc.solver_homotopy(H_bs))
        @test W.lu8.tag == hc.BLU_BLOCK_SCHUR
        o_def = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        rng = Random.MersenneTwister(99)
        for w = 1:8
            W.batch_ids[w] = w
            slot = W.slots[w]
            slot.x̂ .= randn(rng, ComplexF64, 40)
            slot.st.x .= slot.x̂
            slot.r′ = 0.4
            slot.iters = 1
        end
        fill!(W.r_buf, 0.4)
        hc._pack_batch_x!(W, 8, true)
        hc.pack_batch_homotopy!(W, W.homotopy, 1.0, 0.0, false, false)
        hc._evaluate_factor!(W, o_def, false)
        hc.batch_ldiv!(W.Δx8, W.lu8, W.u8)
        # Verify BatchBlockSchurLU SIMD det matches scalar _det_raw on all 8 lanes
        hc._batch_det_newton!(W.slots, W.batch_ids, W.lu8, 8, o_def.regular)
        Fbs = W.lu8.block_schur
        for w = 1:8
            d_ref = hc._det_raw(Fbs, w)
            d_tr = W.slots[w].st.history.det_trial
            @test hc._det_valid(d_ref) && hc._det_valid(d_tr)
            z_ref = ComplexF64(d_ref.r, d_ref.i) * ldexp(1.0, d_ref.e)
            z_simd = ComplexF64(d_tr.r, d_tr.i) * ldexp(1.0, d_tr.e)
            @test isapprox(z_simd, z_ref; rtol = 1e-12)
        end
    end

    # 10. Anchored Plücker QR determinant, Grassmannian re-anchoring, rectangular Hadamard,
    #     BatchQR{8} parity, adversarial overdetermined folds, off-variety traps, and SquaredSystem
    @testset "Anchored Plücker QR tracking (m > n) and SquaredSystem" begin
        rng = Random.MersenneTwister(202612)

        # (a) Exact Cauchy–Binet Plücker identity Δ_P(J) = det(Q_a^* D_r(t_a) J) across
        #     SplitQR, BatchQR{8}, and SplitDDQR under 2^{±30} row scaling
        m_qr, n_qr = 9, 4
        rscales = exp2.(Float64[-30, 28, -17, 30, 0, -25, 22, -12, 15])
        A0 = Diagonal(rscales) * (randn(rng, ComplexF64, m_qr, n_qr) .+ 0.3im)
        dA = Diagonal(rscales) * (randn(rng, ComplexF64, m_qr, n_qr))
        A1 = A0 + 0.25 * dA

        F_sqr = hc.SplitQR(m_qr, n_qr)
        hc.factorize!(F_sqr, A0)
        proj = hc._QRDetProj(m_qr, n_qr)
        d0_q = hc._qr_anchor_from_factor!(proj, F_sqr, 1)
        @test hc._det_valid(d0_q) && proj.valid
        Q_a_adj = ComplexF64.(proj.Qr, proj.Qi)
        @test norm(Q_a_adj * Q_a_adj' - I) < 1e-13
        P_mat = Q_a_adj * Diagonal(proj.rs)
        R_chk = P_mat * A0
        # P * A0 must equal the upper-triangular R_a from QR
        @test norm(tril(R_chk, -1)) < 1e-12 * norm(R_chk)
        d_anchor = ComplexF64(d0_q.r, d0_q.i) * ldexp(1.0, d0_q.e)
        @test isapprox(d_anchor, det(R_chk); rtol = 1e-12)
        # Evaluating Δ_P at A0 and A1 matches det(P * J) in BOTH magnitude AND complex phase
        da0 = hc._qr_det_eval_mat!(proj, A0)
        @test hc._det_valid(da0) && isapprox(ComplexF64(da0.r, da0.i) * ldexp(1.0, da0.e), d_anchor; rtol = 1e-12)
        da1 = hc._qr_det_eval_mat!(proj, A1)
        @test hc._det_valid(da1) && isapprox(ComplexF64(da1.r, da1.i) * ldexp(1.0, da1.e), det(P_mat * A1); rtol = 1e-12)
        # Fold sign flip: negating a column flips Δ_P by exact -1 (180° phase flip)
        A_flip = copy(A0); A_flip[:, 1] .= -A_flip[:, 1]
        dfl = hc._qr_det_eval_mat!(proj, A_flip)
        @test hc._det_valid(dfl) && isapprox((ComplexF64(dfl.r, dfl.i) * ldexp(1.0, dfl.e)) / d_anchor, -1.0 + 0.0im; rtol = 1e-12)
        # Vanishing column/row multiplicity preserved (NOT canceled by row equilibration)
        A_van = copy(A0); A_van[:, 2] .*= 1e-4
        dvn = hc._qr_det_eval_mat!(proj, A_van)
        @test hc._det_valid(dvn) && isapprox((ComplexF64(dvn.r, dvn.i) * ldexp(1.0, dvn.e)) / d_anchor, 1e-4 + 0.0im; rtol = 1e-12)

        # SplitDDQR anchor & evaluation exactness
        F_ddqr = hc.SplitDDQR(m_qr, n_qr)
        A0_dd = hc.ComplexDF64.(A0)
        hc.factorize!(F_ddqr, A0_dd)
        proj_dd = hc._QRDetProj(m_qr, n_qr)
        ddd0 = hc._qr_anchor_from_factor!(proj_dd, F_ddqr, 1)
        @test hc._det_valid(ddd0)
        P_dd = ComplexF64.(proj_dd.Qr, proj_dd.Qi) * Diagonal(proj_dd.rs)
        @test isapprox(ComplexF64(ddd0.r, ddd0.i) * ldexp(1.0, ddd0.e), det(P_dd * A0); rtol = 1e-12)
        ddd1 = hc._qr_det_eval_mat!(proj_dd, hc.ComplexDF64.(A1))
        @test hc._det_valid(ddd1) && isapprox(ComplexF64(ddd1.r, ddd1.i) * ldexp(1.0, ddd1.e), det(P_dd * A1); rtol = 1e-12)

        # BatchQR{8} anchor exactness across all 8 lanes
        F_bqr = hc.BatchQR{8}(m_qr, n_qr)
        As_b = [Diagonal(rscales) * (randn(rng, ComplexF64, m_qr, n_qr) .+ 0.2im) for _ in 1:8]
        raw_M = reinterpret(reshape, Float64, F_bqr.M)
        for w in 1:8, j in 1:n_qr, i in 1:m_qr
            raw_M[w, i, j] = real(As_b[w][i, j])
            raw_M[8 + w, i, j] = imag(As_b[w][i, j])
        end
        hc._factorize_batch_qr_inplace!(F_bqr)
        for w in 1:8
            pb = hc._QRDetProj(m_qr, n_qr)
            db = hc._qr_anchor_from_factor!(pb, F_bqr, w)
            @test hc._det_valid(db)
            Pb = ComplexF64.(pb.Qr, pb.Qi) * Diagonal(pb.rs)
            @test isapprox(ComplexF64(db.r, db.i) * ldexp(1.0, db.e), det(Pb * As_b[w]); rtol = 1e-12)
        end

        # (b) Grassmannian >116° subspace rotation (passing through exact 90° orthogonality
        #     to Q_a(0)): _qr_maybe_reanchor! preserves determinant ratios and tracks smoothly
        @var u1 u2 c1 c2 c3
        F_rot = InterpretedSystem(System([
            c1 * (u1 - c3),
            c2 * (u1 - c3),
            u2 - 2.0,
            (u2 - 2.0) + (u1 - c3)^2,
        ]; variables = [u1, u2], parameters = [c1, c2, c3]))
        # At t=0: col 1 of J is [1, 0, 0, 0]; at t=0.5: [0, 1, 0, 0] (exact 90°!); at t=1: [-1, 2, 0, 0] (>116°)
        H_rot = ParameterHomotopy(F_rot, ComplexF64[1.0, 0.0, 1.0], ComplexF64[-1.0, 2.0, 3.0])
        o_reg = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        r_rot = track(Tracker(H_rot; options = o_reg), ComplexF64[1.0, 2.0])
        @test is_success(r_rot)
        @test norm(r_rot.x - ComplexF64[3.0, 2.0]) < 1e-12
        @test r_rot.accepted_steps <= 25 && r_rot.rejected_steps <= 3
        R_rot_b = solve(H_rot, fill(ComplexF64[1.0, 2.0], 8); targets = :regular, endgame = nothing)
        @test length(solutions(R_rot_b)) == 1
        @test norm(only(solutions(R_rot_b)) - ComplexF64[3.0, 2.0]) < 1e-12

        # Direct unit test of _qr_maybe_reanchor! ratio & phase preservation
        st_ra = hc.TrackState(zeros(ComplexF64, n_qr), 0.1, 0.8)
        hc._det_init!(st_ra, F_sqr, 1)
        A_mid = A0 + 0.1 * dA
        hc._det_newton_step!(st_ra, F_sqr, A_mid, 1, 1, hc._REGULAR_DEFAULT)
        hc._det_commit!(st_ra, 0.1)
        # Rotate subspace by 60° so cos^2 = 0.25 < 0.45 triggers re-anchor
        A_rot2 = copy(A0); A_rot2[1:4, :], A_rot2[5:8, :] = 0.5 .* A0[1:4, :] .+ 0.866 .* A0[5:8, :], -0.866 .* A0[1:4, :] .+ 0.5 .* A0[5:8, :]
        F_rot2 = hc.SplitQR(m_qr, n_qr); hc.factorize!(F_rot2, A_rot2)
        hc._det_newton_step!(st_ra, F_rot2, A_rot2, 1, 1, hc._REGULAR_DEFAULT)
        hc._det_commit!(st_ra, 0.1)
        p_ra = st_ra.history
        ratio_before = (ComplexF64(p_ra.det_curr.r, p_ra.det_curr.i) * ldexp(1.0, p_ra.det_curr.e)) /
                       (ComplexF64(p_ra.det_past.r, p_ra.det_past.i) * ldexp(1.0, p_ra.det_past.e))
        hc._qr_maybe_reanchor!(st_ra, F_rot2, 1)
        ratio_after = (ComplexF64(p_ra.det_curr.r, p_ra.det_curr.i) * ldexp(1.0, p_ra.det_curr.e)) /
                      (ComplexF64(p_ra.det_past.r, p_ra.det_past.i) * ldexp(1.0, p_ra.det_past.e))
        @test isapprox(ratio_after, ratio_before; rtol = 1e-12)

        # (c) Adversarial overdetermined close fold crossing (6×2, coupled + vanishing row +
        #     2^{±30} row scaling): 0 branch jumps in scalar SplitQR, BatchQR{8}, and DD escalation
        @var xv1 xv2 qa qb
        sc6 = exp2.(Float64[-30, 30, -20, 25, -10, 15])
        F_fold_od = InterpretedSystem(System([
            sc6[1] * (xv1^2 - qa),
            sc6[2] * (xv2^2 - qb),
            sc6[3] * ((xv1^2 - qa) + (xv2^2 - qb)),
            sc6[4] * (2 * (xv1^2 - qa) - (xv2^2 - qb)),
            sc6[5] * (xv1^2 - qa) * (xv2 + 1),
            sc6[6] * ((xv1^2 - qa) + 3 * (xv2^2 - qb)),
        ]; variables = [xv1, xv2], parameters = [qa, qb]))
        for δ in (1e-4, 1e-6, 1e-10)
            p_start = ComplexF64[1.0 + δ * im, 2.0 + 0.1im]
            p_end   = ComplexF64[-1.0 + δ * im, 3.0 - 0.2im]
            H_f = ParameterHomotopy(F_fold_od, p_start, p_end)
            # True analytic continuation along upper half-plane (Im(qa) = +δ > 0):
            # sqrt(1 + iδ) -> +i*sqrt(1 - iδ), -sqrt(1 + iδ) -> -i*sqrt(1 - iδ)
            x1_0 = sqrt(p_start[1])
            x1_1 = im * sqrt(-p_end[1]) # branch with Im > 0 continuously connected to Re > 0 via upper half-plane
            x2_0 = sqrt(p_start[2])
            x2_1 = sqrt(p_end[2])
            starts4 = [ComplexF64[s1 * x1_0, s2 * x2_0] for s1 in (1, -1) for s2 in (1, -1)]
            expected4 = [ComplexF64[s1 * x1_1, s2 * x2_1] for s1 in (1, -1) for s2 in (1, -1)]
            # Scalar SplitQR (and SplitDDQR for δ=1e-10)
            T_f = Tracker(H_f; options = o_reg)
            for (s0, exp_x) in zip(starts4, expected4)
                res = track(T_f, s0)
                @test is_success(res)
                @test norm(res.x - exp_x) < 1e-9
            end
            # 8-wide BatchQR{8} (2 copies of each branch = 8 lanes)
            R_fb = solve(H_f, vcat(starts4, starts4); targets = :regular, endgame = nothing)
            @test length(solutions(R_fb)) == 4
            for k in 1:8
                rec = R_fb.records[k]
                @test is_success(rec)
                @test norm(rec.x - expected4[mod1(k, 4)]) < 1e-9
            end
        end

        # (d) Rectangular Hadamard (m = 8 > n = 5), BatchQR{8} sparse-tape vs U8 det parity,
        #     and BatchQR{8} _packed_probe! vs _scalar_lane_probe! parity
        buf8 = zeros(Float64, 8)
        @test isapprox(hc._had_effective_dL(5 * log(1.05), fill(1.05^2, 8), ones(8), buf8, 5), log(1.05); rtol = 1e-12)
        @test isapprox(hc._had_effective_dL(log(4.0), ones(8), ones(8), buf8, 5), log(4.0); rtol = 1e-12)
        r_p8 = ones(8); r_n8 = ones(8); r_p8[3] = 16.0
        @test hc._had_effective_dL(log(4.0), r_p8, r_n8, buf8, 5) >= log(4.0) - 1e-12

        @var yv[1:5] pv[1:5]
        eqs8 = [
            yv[1]^2 - pv[1],
            yv[2]^2 - pv[2],
            yv[3]^2 - pv[3],
            yv[4]^2 - pv[4],
            yv[5]^2 - pv[5],
            (yv[1]^2 - pv[1]) + (yv[2]^2 - pv[2]) + yv[3] * (yv[4]^2 - pv[4]),
            (yv[2]^2 - pv[2]) - (yv[3]^2 - pv[3]) + yv[1] * (yv[5]^2 - pv[5]),
            (yv[4]^2 - pv[4]) + (yv[5]^2 - pv[5]) + yv[2] * (yv[1]^2 - pv[1]),
        ]
        F85 = InterpretedSystem(System(eqs8, yv, pv))
        p85_0 = ComplexF64[1.1 + 0.1im, 1.4 - 0.2im, 1.7 + 0.3im, 2.0 - 0.1im, 2.3 + 0.2im]
        p85_1 = ComplexF64[2.2 - 0.2im, 2.5 + 0.1im, 2.8 - 0.1im, 3.1 + 0.2im, 3.4 - 0.3im]
        H85 = ParameterHomotopy(F85, p85_0, p85_1)
        W85 = hc.BatchWorkspace(hc.solver_homotopy(H85))
        @test W85.lu8.tag == hc.BLU_QR && length(W85.dy2) == 8
        for w = 1:8
            W85.batch_ids[w] = w
            slot = W85.slots[w]
            slot.st.x .= randn(rng, ComplexF64, 5) .+ 0.5
            slot.x̂ .= slot.st.x .+ 0.05 .* randn(rng, ComplexF64, 5)
            slot.r′ = 0.7
            slot.iters = 0
        end
        fill!(W85.r_buf, 1.0)
        hc._pack_batch_x!(W85, 8, false)
        hc.pack_batch_homotopy!(W85, W85.homotopy, 1.0, 0.0, false, false)
        hc._evaluate_factor!(W85, o_reg, false)
        hc.batch_ldiv!(W85.Δx8, W85.lu8, W85.u8)
        hc._batch_det_init!(W85.slots, W85.batch_ids, W85.lu8, 8)
        hc._batch_had_all!(W85.slots, W85.batch_ids, W85, W85, 8, true)
        @test all(w -> W85.slots[w].st.history.had_has_curr && length(W85.slots[w].st.history.had_curr) == 8, 1:8)
        # Evaluate at x̂ and verify sparse-tape _batch_det_newton_qr! matches exact det(P * J) and dense U8
        fill!(W85.r_buf, 0.7)
        hc._pack_batch_x!(W85, 8, true)
        hc.pack_batch_homotopy!(W85, W85.homotopy, 1.0, 0.0, false, false)
        hc._evaluate_factor!(W85, o_reg, false)
        hc.batch_ldiv!(W85.Δx8, W85.lu8, W85.u8)
        hc._batch_det_newton!(W85.slots, W85.batch_ids, W85, W85.lu8, 8, o_reg.regular)
        hc._batch_had_all!(W85.slots, W85.batch_ids, W85, W85, 8, false)
        u85_sc = zeros(ComplexF64, 8); U85_sc = zeros(ComplexF64, 8, 5)
        raw_p85 = reinterpret(reshape, Float64, W85.p8)
        for w in 1:8
            slot = W85.slots[w]
            pw = ComplexF64[ComplexF64(raw_p85[w, j], raw_p85[8 + w, j]) for j in 1:5]
            ModelKit.evaluate_and_jacobian!(u85_sc, U85_sc, F85, slot.x̂, pw)
            ph = slot.st.history
            proj_w = ph.qr_proj
            P_w = ComplexF64.(proj_w.Qr, proj_w.Qi) * Diagonal(proj_w.rs)
            d_tr = ph.det_trial
            z_batch = ComplexF64(d_tr.r, d_tr.i) * ldexp(1.0, d_tr.e)
            @test hc._det_valid(d_tr) && isapprox(z_batch, det(P_w * U85_sc); rtol = 1e-12)
            ref_rn2 = Float64[sum(abs2, @view U85_sc[i, :]) for i in 1:8]
            @test ph.had_has_trial && isapprox(ph.had_trial, ref_rn2; rtol = 1e-12)
        end

        # End-to-end 8×5 BatchQR{8} solve with 32 branches
        starts32 = [ComplexF64[((mask >> (j - 1)) & 1 == 0 ? 1 : -1) * sqrt(p85_0[j]) for j in 1:5] for mask in 0:31]
        R85 = solve(H85, starts32; targets = :regular, endgame = nothing)
        @test length(solutions(R85)) == 32 && nfailed(R85) == 0

        # (e) Off-variety least-squares trap MUST still be rejected with early_newton = true
        @var tw1 tw2 td
        F_trap = InterpretedSystem(System([tw1^2 - 1, tw2^2 - 1, tw1 + tw2 - 2 + td], [tw1, tw2], [td]))
        H_trap = ParameterHomotopy(F_trap, ComplexF64[0.0], ComplexF64[1.0])
        @test !is_success(track(Tracker(H_trap; options = o_reg), ComplexF64[1.0, 1.0]))
        R_trap = solve(H_trap, fill(ComplexF64[1.0, 1.0], 8); targets = :regular, endgame = nothing)
        @test isempty(solutions(R_trap))

        # (f) SquaredSystem regular tracking (scalar + batch)
        sq85 = square_up(F85; mode = :dense, seed = 11)
        H_sq85 = ParameterHomotopy(sq85, p85_0, p85_1)
        @test hc._active_rules(H_sq85, o_reg) == hc._REGULAR_DEFAULT
        r_sq_sc = track(Tracker(H_sq85; options = o_reg), starts32[1])
        @test is_success(r_sq_sc)
        R_sq85 = solve(H_sq85, starts32; targets = :regular, endgame = nothing)
        @test length(solutions(R_sq85)) == 32 && nfailed(R_sq85) == 0
    end

    @testset "A packed QR probe preserves the other Newton residuals" begin
        @var x y z p
        # At p = 1/2 the first two equations require x = 1 and g = 0.
        # Only y = -1 can satisfy both. At the shifted probe point g
        # vanishes for either sign, so its residual cannot check this step.
        v = hc._probe_dir(1)
        g = 0.1p * (1 - p) * (2 + 3y - y^3) / 4 * (1 - ((x - 1) / v)^2)
        F = System([x - 1 + g, x - 1 - g, y^2 - 1, z^8 - 1], [x, y, z], [p])
        H = ParameterHomotopy(F, [0.0], [1.0])
        starts = [ComplexF64[1, s, cispi(j / 4)] for j = 0:7 for s in (-1, 1)]
        options = TrackerOptions(; initial_step = 0.5, max_precision = :float64,
            max_steps = 10, regular = hc._REGULAR_DEFAULT)
        for batch in (starts, reverse(starts))
            R = solve(H, batch; options, workers = 1, targets = :regular, endgame = nothing,
                certify = :none, retrack = (), detours = :none, tearing = :none, normalize = Inf)
            @test nregular(R) == 8
            @test all(i -> is_success(R.records[i]) == (batch[i][2] == -1), eachindex(batch))
        end
    end

    @testset "Policy unification, probe isolation, handoff polish, BLU_SLOT, and extreme moments" begin
        @var x y p
        F2 = InterpretedSystem(System([x^2 - p, y^2 - (p + 1)], [x, y], [p]))
        H2 = ParameterHomotopy(F2, ComplexF64[1.0], ComplexF64[4.0])
        starts2 = [ComplexF64[1.0, sqrt(2.0)], ComplexF64[-1.0, sqrt(2.0)]]

        # 1. Default policy unification: TrackerOptions() / profiles / conservative / partition / Endgame
        @test TrackerOptions().regular == hc._STRICT_RULES
        for prof in (:fast, :default, :thorough)
            @test TrackerOptions(prof).regular == hc._STRICT_RULES
            @test hc.first_pass_options(prof).regular == hc._REGULAR_DEFAULT
        end
        @test hc._tracker_options(parameters = :conservative).regular == hc._STRICT_RULES
        @test hc._PARTITION_OPTIONS.regular == hc._STRICT_RULES
        @test hc._use_det(hc.RegularPathOptions(; branch_guards = true))
        eg = hc.Endgame(H2, starts2; options = hc.first_pass_options(:default))
        for tr in (eg.tracker, eg.finish, eg.segment, eg.confirm)
            @test tr.options.regular == hc._STRICT_RULES
            @test !tr.options.regular.early_newton
            @test !tr.options.regular.expand_radius
            @test !tr.options.regular.shared_predictor
        end

        # 2. boundary_forcing cleanly controls early_newton on the boundary first pass
        @test !hc._first_pass_boundary_options(hc.first_pass_options(:default), false).regular.early_newton
        @test hc._first_pass_boundary_options(TrackerOptions(), true).regular.early_newton
        o_tay = TrackerOptions(; predictor = :taylor)
        @test hc._first_pass_boundary_options(o_tay, true) == o_tay
        S_off = Solver(H2; endgame = EndgameOptions(boundary_forcing = false))
        S_on = Solver(H2; endgame = EndgameOptions(boundary_forcing = true))
        @test !S_off.pool.Ts_first[1].options.regular.early_newton
        @test S_on.pool.Ts_first[1].options.regular.early_newton

        # 3. P0 regression: `_scalar_probe!` and `_extended_probe!` must NOT clobber
        #    T.u / B.u, cond_lower_bound, or QR orth_res[] (SplitQR & SplitDDQR)
        F_ill = InterpretedSystem(System([(x - 1) + (y - 2), (x - 1) + (1 + 1e-7) * (y - 2) + p * 0], [x, y], [p]))
        H_ill = ParameterHomotopy(F_ill, ComplexF64[0.0], ComplexF64[1.0])
        T_ill = Tracker(H_ill; options = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT))
        st_ill = hc.TrackState(ComplexF64[1.0 + 1e-5, 2.0 - 1e-5], 0.05, 0.8)
        hc.update_weights!(T_ill, st_ill.x)
        @test hc.newton_update!(T_ill, st_ill.x, 1.0, st_ill)
        nrm_ill = hc.weighted_norm(T_ill.Δx, T_ill.w)
        u_before = copy(T_ill.u)
        κ_before = hc.cond_lower_bound(T_ill, nrm_ill)
        @test κ_before > 1e4
        hc._scalar_probe!(T_ill, st_ill, true)
        @test T_ill.u == u_before
        @test hc.cond_lower_bound(T_ill, nrm_ill) === κ_before
        hc._remember_probe!(T_ill, st_ill)
        hc._scalar_probe!(T_ill, st_ill, false)
        @test T_ill.u == u_before
        @test hc.cond_lower_bound(T_ill, nrm_ill) === κ_before

        # Extended DD probe preservation
        T_ill.rung[] = hc.DOUBLE_DOUBLE
        D_ill = hc.dd_buffer(T_ill)
        D_ill.x .= st_ill.x
        D_ill.x̂ .= st_ill.x
        @test hc.extended_newton_update!(T_ill, D_ill, D_ill.x, 1.0, st_ill)
        nrm_dd = hc.weighted_norm(T_ill.Δx, T_ill.w)
        u_dd_before = copy(D_ill.u)
        κ_dd_before = hc.extended_cond_lower_bound(D_ill, T_ill.w, nrm_dd)
        hc._scalar_probe!(T_ill, st_ill, true)
        @test D_ill.u == u_dd_before
        @test hc.extended_cond_lower_bound(D_ill, T_ill.w, nrm_dd) === κ_dd_before

        # Overdetermined QR (SplitQR & SplitDDQR) orth_res[] + residual preservation
        F_qrp = InterpretedSystem(System([x^2 - p, y^2 - p - 1, x^2 + y^2 - 2p - 1], [x, y], [p]))
        H_qrp = ParameterHomotopy(F_qrp, ComplexF64[1.0], ComplexF64[3.0])
        T_qrp = Tracker(H_qrp; options = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT))
        st_qrp = hc.TrackState(ComplexF64[1.0 + 1e-4, sqrt(2.0) - 1e-4], 0.05, 0.8)
        hc.update_weights!(T_qrp, st_qrp.x)
        @test hc.newton_update!(T_qrp, st_qrp.x, 1.0, st_qrp)
        u_qr_before = copy(T_qrp.u)
        ores_before = hc.orth_residual(T_qrp.LU)
        @test ores_before > 0.0
        hc._scalar_probe!(T_qrp, st_qrp, true)
        @test T_qrp.u == u_qr_before
        @test hc.orth_residual(T_qrp.LU) === ores_before

        T_qrp.rung[] = hc.DOUBLE_DOUBLE
        D_qrp = hc.dd_buffer(T_qrp)
        D_qrp.x .= st_qrp.x
        @test hc.extended_newton_update!(T_qrp, D_qrp, D_qrp.x, 1.0, st_qrp)
        u_dqr_before = copy(D_qrp.u)
        ores_dd_before = hc.orth_residual(D_qrp.LU)
        @test ores_dd_before > 0.0
        hc._scalar_probe!(T_qrp, st_qrp, true)
        @test D_qrp.u == u_dqr_before
        @test hc.orth_residual(D_qrp.LU) === ores_dd_before

        # 4. Stale trial state cleared on retry and polish handoff completes cleanly
        st_clr = hc.TrackState(ComplexF64[1.0, 2.0], 0.1, 0.8)
        p_clr = hc._regular_history!(st_clr)
        p_clr.det_trial = hc._DET_ONE; p_clr.det_iter_k = 2; p_clr.had_has_trial = true
        hc._regular_retry!(st_clr, 0.5, 0.1)
        @test !hc._det_valid(p_clr.det_trial) && p_clr.det_iter_k == 0 && !p_clr.had_has_trial

        # Trigger batch polish handoff (low polish_cond on a mildly conditioned batch)
        o_pol = TrackerOptions(; β_τ = 0.8, polish_cond = 1e-1, regular = hc._REGULAR_DEFAULT)
        starts_pol = [ComplexF64[isodd(k) ? 1.0 : -1.0, iseven(k ÷ 2) ? sqrt(2.0) : -sqrt(2.0)] for k in 1:8]
        R_pol = solve(H2, starts_pol; options = o_pol, targets = :regular, endgame = nothing,
            certify = :none, retrack = (), detours = :none, normalize = Inf)
        @test all(is_success, R_pol.records)
        for k in 1:8
            @test norm(R_pol.records[k].x - ComplexF64[isodd(k) ? 2.0 : -2.0, iseven(k ÷ 2) ? sqrt(5.0) : -sqrt(5.0)]) < 1e-10
        end

        # 5. BLU_SLOT (n = 58): Hadamard is active on factored lanes and chord lanes do not spoof det
        @var ys[1:58]
        zys = [v^2 - p for v in ys]
        gys = sum(zys)
        F_sl = InterpretedSystem(System([zys[i] + 0.01 * gys for i in 1:58], ys, [p]))
        H_sl = ParameterHomotopy(F_sl, ComplexF64[1.0], ComplexF64[4.0])
        W_sl = hc.BatchWorkspace(hc.solver_homotopy(H_sl))
        @test hc._slot_factors(W_sl)
        o_sl = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_DEFAULT)
        for w in 1:2
            W_sl.batch_ids[w] = w
            slot = W_sl.slots[w]
            slot.st.x .= fill(ComplexF64(1.0), 58)
            slot.x̂ .= fill(ComplexF64(1.0), 58)
            slot.w .= 1.0; slot.inv_w .= 1.0
            slot.r′ = 1.0; slot.iters = 0
        end
        fill!(W_sl.r_buf, 1.0)
        hc._pack_batch_x!(W_sl, 2, false)
        hc.pack_batch_homotopy!(W_sl, W_sl.homotopy, 1.0, 0.0, false, false)
        reused_init = hc._slot_newton!(W_sl, o_sl, 2, true)
        @test reused_init == UInt8(0x00)
        hc._batch_det_init!(W_sl.slots, W_sl.batch_ids, W_sl.lu8, 2)
        hc._batch_had_all!(W_sl.slots, W_sl.batch_ids, W_sl, W_sl, 2, true)
        u_sl_ref = zeros(ComplexF64, 58); U_sl_ref = zeros(ComplexF64, 58, 58)
        ModelKit.evaluate_and_jacobian!(u_sl_ref, U_sl_ref, F_sl, fill(ComplexF64(1.0), 58), ComplexF64[1.0])
        rn2_ref = Float64[sum(abs2, @view U_sl_ref[i, :]) for i in 1:58]
        for w in 1:2
            ph = W_sl.slots[w].st.history
            @test ph.had_has_curr && isapprox(ph.had_curr, rn2_ref; rtol = 1e-12)
        end
        # Lane 1 reuses chord LU (accepted=1, iters=1, prev_nrm=1e-4, tiny residual); lane 2 refactors (iters=0)
        s1, s2 = W_sl.slots[1], W_sl.slots[2]
        s1.st.accepted = 1; s1.iters = 1; s1.prev_nrm = 1e-4
        s1.x̂ .= fill(ComplexF64(1.0 + 1e-7), 58)
        s2.st.accepted = 1; s2.iters = 0; s2.prev_nrm = Inf
        s2.x̂ .= fill(ComplexF64(1.05), 58)
        hc._pack_batch_x!(W_sl, 2, true)
        hc.pack_batch_homotopy!(W_sl, W_sl.homotopy, 1.0, 0.0, false, false)
        reused_step = hc._slot_newton!(W_sl, o_sl, 2, false)
        @test reused_step == UInt8(0x01)  # lane 1 reused chord, lane 2 factored
        hc._batch_det_newton!(W_sl.slots, W_sl.batch_ids, W_sl, W_sl.lu8, 2, o_sl.regular, reused_step)
        @test s1.st.history.det_iter_k == 0  # chord lane was NOT spoofed
        @test s2.st.history.det_iter_k == 1  # factored lane recorded det
        @test !s1.st.history.had_has_trial
        @test s2.st.history.had_has_trial

        # 6. P2 overflow-safe rescaling in `_regular_step_fast` (|X[4,1]| ~ 1e200 overflows abs2)
        d_ext = 1e-65
        α_ext = 0.5
        jet_ext = [-α_ext * d_ext^(α_ext - 1),
                   α_ext * (α_ext - 1) / 2 * d_ext^(α_ext - 2),
                   -α_ext * (α_ext - 1) * (α_ext - 2) / 6 * d_ext^(α_ext - 3)]
        X_ext = reshape(ComplexF64[1.0, jet_ext[1], jet_ext[2], jet_ext[3]], 4, 1)
        @test isinf(abs2(X_ext[4, 1]))  # confirms raw abs2 overflows Float64!
        τ_ext = abs(jet_ext[2] / jet_ext[3])
        st_ext = hc.TrackState(ComplexF64[1.0], 1.0, 0.8)
        _, _, _, _, ρ_ext = hc._regular_step_fast(X_ext, [1.0], st_ext, τ_ext, hc._REGULAR_DEFAULT)
        @test isfinite(ρ_ext) && isapprox(ρ_ext, d_ext; rtol = 1e-12)
    end

    @testset "Robustness regressions (subnormal det, Q1 Hadamard, α=3/2, n>=9 pinch, β_τ>0.8, SQ shift)" begin
        opts = TrackerOptions(; β_τ = 0.8)
        # 1. Subnormal-trap alternating-scale LU and SIMD determinant exactness
        rng = Random.MersenneTwister(303)
        for sc in ([exp2(-550.0), exp2(-500.0), exp2(525.0), exp2(525.0)],
                   [1e-160, 1e-160, 1e160, 1e160])
            A_ut = Diagonal(sc) * (Matrix{ComplexF64}(I, 4, 4) .+ 0.05 .* triu(randn(rng, ComplexF64, 4, 4), 1))
            d_ref = det(Complex{BigFloat}.(A_ut))
            F_s = hc.SplitLU(4); hc.factorize!(F_s, A_ut)
            ds = hc._det_raw(F_s, 1)
            @test hc._det_valid(ds)
            @test Float64(abs(Complex{BigFloat}(ds.r, ds.i) * ldexp(big(1.0), ds.e) - d_ref) / abs(d_ref)) < 1e-12
            BF = hc.BatchSplitLU{8}(4)
            M8 = [ModelKit.ComplexVec8(A_ut[i, j]) for i in 1:4, j in 1:4]
            hc.batch_factorize!(BF, M8)
            pr8, pi8, odd8, safe8 = hc._simd_det_split8(BF)
            @test (safe8 & UInt8(1)) == UInt8(0)
            db = hc._det_finish_fast(pr8[1], pi8[1], false, (odd8 & UInt8(1)) != UInt8(0))
            @test !hc._det_valid(db)
            dbs = hc._det_raw_scaled(BF, 1)
            @test Float64(abs(Complex{BigFloat}(dbs.r, dbs.i) * ldexp(big(1.0), dbs.e) - d_ref) / abs(d_ref)) < 1e-12
        end

        # 2. Multi-vanishing-row fold (k = 4 of 12 rows vanish simultaneously with mild drift)
        @var xv[1:12] t e
        s0 = 2 + t^2 - t^3 / 3
        eqs12 = Expression[i <= 4 ? ((xv[i] - s0)^2 - (t^2 + e^2)) : ((1 + 0.4 * t) * (xv[i] - (1 + 0.02 * i * t))) for i in 1:12]
        F12 = InterpretedSystem(System(eqs12, xv, [t, e]))
        gap12 = 1e-7; p0_12 = complex(-0.371, 0.95 * gap12); p1_12 = p0_12 + 1
        H12 = ParameterHomotopy(F12, ComplexF64[p0_12, gap12], ComplexF64[p1_12, gap12])
        rt12(s, mask) = ComplexF64[i <= 4 ? (2 + s^2 - s^3 / 3 + (((mask >> (i - 1)) & 1) == 0 ? 1 : -1) * sqrt(s^2 + gap12^2)) : (1 + 0.02 * i * s) for i in 1:12]
        T12 = Tracker(H12; options = opts)
        for mask in (0, 5, 10, 15)
            r = track(T12, rt12(p0_12, mask))
            @test is_success(r) && norm(r.x - rt12(p1_12, mask), Inf) < 1e-8
        end

        # 3. Sub-ULP real-axis pinch in n = 12 (> 8, previously failed due to n <= 8 QD cap cliff)
        @var xp[1:12]
        eqs_p = Expression[xp[1]^2 - ((t - 0.5)^2 + e^2); [xp[i] - (1 + 0.05 * i * t) for i in 2:12]]
        Fp = InterpretedSystem(System(eqs_p, xp, [t, e]))
        gap_p = 1e-18
        Hp = ParameterHomotopy(Fp, ComplexF64[0.0, gap_p], ComplexF64[1.0, gap_p])
        stp = [ComplexF64[i == 1 ? sgn * sqrt(0.25 + gap_p^2) : 1.0 for i in 1:12] for sgn in (1, -1)]
        glp = [ComplexF64[i == 1 ? sgn * sqrt(0.25 + gap_p^2) : 1.0 + 0.05 * i for i in 1:12] for sgn in (1, -1)]
        Rp = solve(Hp, stp; options = opts, targets = :regular, endgame = nothing, detours = :none,
            certify = :none, verify = :all, workers = 1, show_progress = false)
        @test all(j -> is_success(Rp.records[j]) && norm(Rp.records[j].x - glp[j], Inf) < 1e-8 &&
            Rp.records[j].reverse === :ok, 1:2)

        # 4. Mild algebraic branch point α = 3/2 (τ/3 = 2d > d) + smooth turning point (no Zeno trap)
        @var xa ya
        F_a32 = InterpretedSystem(System([(xa - (2 + t^2))^2 - ((t - 0.371)^2 + e^2)^3, ya - (1 + t)], [xa, ya], [t, e]))
        gap32 = 1e-4
        H_a32 = ParameterHomotopy(F_a32, ComplexF64[0.0 + 0.95 * gap32 * im, gap32], ComplexF64[1.0 + 0.95 * gap32 * im, gap32])
        rt32(s, sg) = ComplexF64[2 + s^2 + sg * sqrt(((s - 0.371)^2 + gap32^2)^3), 1 + s]
        for h0 in (0.031, 0.05, 0.081)
            T32 = Tracker(H_a32; options = hc.with_options(opts; initial_step = h0))
            for sg in (1, -1)
                r = track(T32, rt32(H_a32.p[1], sg))
                @test is_success(r) && norm(r.x - rt32(H_a32.q[1], sg), Inf) < 1e-8
            end
        end
        F_tp = InterpretedSystem(System([xa - ((t - 0.5)^2 + 0.01 * (t - 0.5)^3)], [xa], [t]))
        r_tp = track(Tracker(ParameterHomotopy(F_tp, ComplexF64[0.0], ComplexF64[1.0]); options = opts), ComplexF64[0.25 - 0.00125])
        @test is_success(r_tp) && r_tp.accepted_steps <= 15 && abs(r_tp.x[1] - (0.25 + 0.00125)) < 1e-12

        # 5. Shifted SQ hidden exchange at b = 0.0029, 0.050, 0.051, 0.075 across h0 jitters
        @var qx qz qy qt qe qa
        qu = 2 + qt^2 - qt^3 / 3
        qf = (qt + im * qe) * ((qx - qu)^2 - (qt^2 + qe^2))
        qg = (qz - 2)^2 - qa^2
        F_sq = InterpretedSystem(System([2 * qf + qg, qf - 3 * qg, qy^4 - 1], [qx, qz, qy], [qt, qe, qa]))
        qgap = 1.1509824544889134e-7; qsep = 0.0021370945935248837
        qroot(s, j) = ComplexF64[2 + s^2 - s^3 / 3 + (-1)^j * sqrt(s^2 + qgap^2), 2 + qsep, im^((j - 1) ÷ 2)]
        for (b_sq, h0_sq) in ((0.0029019992500172284, 0.057), (0.0029019992500172284, 0.077), (0.050, 0.05), (0.051, 0.05), (0.075, 0.05))
            qs0 = complex(-b_sq, -0.9717711525186257 * qgap)
            H_sq = ParameterHomotopy(F_sq, [qs0, qgap, qsep], [1 + qs0, qgap, qsep])
            s_sq = [qroot(qs0, j) for j in 1:8]; g_sq = [qroot(1 + qs0, j) for j in 1:8]
            R_sq = solve(H_sq, s_sq; options = hc.with_options(opts; initial_step = h0_sq),
                targets = :regular, endgame = nothing, certify = :none, retrack = (), detours = :none,
                tearing = :none, normalize = Inf, workers = 1, show_progress = false)
            @test all(j -> is_success(R_sq.records[j]) && norm(R_sq.records[j].x - g_sq[j], Inf) < 1e-8, 1:8)
        end

        # 6. Complex phase factor on fold (α = 10, 25) and β_τ = 0.85, 0.95 safety preservation
        @var xc yc
        s0c = 2 + t^2 - t^3 / 3
        for α_ph in (10.0, 25.0)
            F_cp = InterpretedSystem(System([(1 + α_ph * im * t) * ((xc - s0c)^2 - (t^2 + e^2)), yc - (1 + t^2)], [xc, yc], [t, e]))
            p0c = complex(-0.371, 0.95e-7); p1c = p0c + 1
            H_cp = ParameterHomotopy(F_cp, ComplexF64[p0c, 1e-7], ComplexF64[p1c, 1e-7])
            rtc(s, sg) = ComplexF64[2 + s^2 - s^3 / 3 + sg * sqrt(s^2 + 1e-14), 1 + s^2]
            for β_test in (0.8, 0.95)
                T_cp = Tracker(H_cp; options = hc.with_options(opts; β_τ = β_test))
                for sg in (1, -1)
                    r = track(T_cp, rtc(p0c, sg))
                    @test is_success(r) && norm(r.x - rtc(p1c, sg), Inf) < 1e-8
                end
            end
        end
    end
end
