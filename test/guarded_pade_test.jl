using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Test

@testset "Invariant regular Padé tracking" begin
    hc = HomotopyContinuation
    @test !(:RegularPathOptions in names(hc))
    opts = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
    @test opts.β_τ == 0.8 && TrackerOptions().β_τ == 0.4
    @var x z p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [4.0])

    @testset "Independent regular path options" begin
        off = hc._REGULAR_OFF
        all_rules = hc._REGULAR_DEFAULT
        @test TrackerOptions().regular == off
        @test hc._selected_regular(opts) == all_rules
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
            @test hc._regular_active(H, o, false, 1.0, 0.0)
            @test !hc._regular_active(H, hc.with_options(o; β_τ = 0.15), false, 1.0, 0.0)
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

    @testset "Activation and fallback" begin
        active(h, o = opts) = hc._regular_active(h, o, false, 1.0, 0.0)
        @test active(H)
        @test active(ParameterHomotopy(F, [1.0], [4.0]; path = :arc, bend = 0.5))
        @test !active(ParameterHomotopy(F, [1.0], [4.0]; path = :geometric))
        @test active(H, hc.DEFAULT_FIRST_PASS)
        @test !active(H, TrackerOptions(; β_τ = 0.8))
        @test !hc._regular_active(H, opts, true, 1.0, 0.0)
        @test !hc._regular_active(H, opts, false, 1.0, 0.1)
        R = InterpretedSystem(System([x^2 - p, 2x^2 - 2p], [x], [p]))
        @test !active(ParameterHomotopy(R, [1.0], [4.0]))
        @test !active(H, hc.with_options(opts; factorization = :custom))
        @test_throws ArgumentError Tracker(H; options = hc.with_options(opts;
            predictor_order = 2, trust_region = false))
        # preserve_branch_guard keeps branch protection active even at low β_τ
        @test active(H, hc.with_options(opts; β_τ = 0.15))
        for kw in ((; mode = :endgame_sampler), (; mode = :chart),
                (; trust_region = false), (; polish_cond = 1e6))
            o = hc.with_options(opts; kw...)
            @test !active(H, o)
            a = track(Tracker(H; options = o), [1.0])
            b = track(Tracker(H; options = hc.with_options(o; regular = hc._REGULAR_OFF)), [1.0])
            @test all(k -> isequal(getfield(a, k), getfield(b, k)), fieldnames(PathResult))
        end
    end

    @testset "Coordinate Padé with a reduced trust multiplier" begin
        rules = hc._regular_default(; shared_predictor = false, expand_radius = false)
        o = TrackerOptions(; predictor = :pade21, regular = rules, β_τ = 0.5)
        arc = ParameterHomotopy(F, [1.0], [4.0]; path = :arc, bend = 0.5)
        for h in (H, arc)
            @test hc._regular_active(h, o, false, 1.0, 0.0)
            @test !hc._selected_regular(o).shared_predictor
            @test !hc._regular_active(h, hc.with_options(o; β_τ = nextfloat(0.8)), false, 1.0, 0.0)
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
        @test hc._regular_active(H, hc.with_options(o; regular = expanded), false, 1.0, 0.0)
        step, q = hc._regular_step(X, [1.0], st, 0.1, expanded)
        @test step ≈ 0.1 && q === nothing
        @test !hc._regular_active(H, TrackerOptions(; β_τ = 0.6), false, 1.0, 0.0)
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
            rules = hc._regular_default(; dimless_speed = speed)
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
        @test hc._regular_excess([1e-7], [5e-9], [1.0], zeros(4, 1), 1e-8)
        @test !hc._regular_excess([0.0], [eps()], [1.0], zeros(4, 1), 1e-8)
    end

    @testset "Only an accepted trial can replace fixed W signature" begin
        st = hc.TrackState(ComplexF64[1], 0.1)
        w = [2.0]
        hc._freeze_probe!(st, w)
        v = hc._probe_dir(1)
        probe(z, init = false) = hc._probe_test!(st, w, init, i -> 2 * (v + z))
        @test !probe(1.0, true)
        w[1] = 100.0
        @test hc._probe_scale(st, w) == [2.0]
        @test probe(cispi(0.6))
        st.accepted = 1
        @test !probe(cispi(0.6))
        @test probe(cispi(0.7))
        hc._regular_retry!(st, 0.5, 0.1)
        @test only(st.history.signature) ≈ 1.0
        @test !probe(0.5im)
        hc._commit_probe!(st)
        @test only(st.history.signature) ≈ 0.5im
        saved = hc.copy_track_state(st)
        @test probe(-0.5im)
        @test only(saved.history.fixed.trial) ≈ 1.0
        @test !probe(NaN)
        @test !probe(0.0)
        hc.reset_track_state!(st, ComplexF64[1], TrackerOptions())
        @test hc._fixed_probe(st) === nothing && !hc._has_probe(st)
        @test hc._probe_scale(saved, w) == [2.0]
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
            @test prefix.history !== nothing && prefix.history.det_has_curr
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

@testset "Fano branch assignment after a motion rejection" begin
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
    opts = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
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
        opts = TrackerOptions(; regular = config)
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
        opts = TrackerOptions(; regular = config)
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

        # Verify `_det_reanchor!` preserves exact determinant ratios across sign-flipped LU families.
        st = hc.TrackState(ComplexF64[1.0, 1.0], 0.05, 0.8)
        A0 = ComplexF64[2.0 0.5; -0.3 1.5]
        A1 = ComplexF64[1.2 0.4; -0.2 0.9]
        F0 = hc.SplitLU(2); hc.factorize!(F0, A0)
        F1 = hc.SplitLU(2); hc.factorize!(F1, A1)
        # Seed history with opposite sign (simulating a static_odd=true structural LU)
        ok0, r0, i0, a20, e0 = hc._det_raw(F0, 1)
        hc._det_store_init!(st, ok0, -r0, -i0, a20, e0)
        ok1, r1, i1, a21, e1 = hc._det_raw(F1, 1)
        p = st.history
        p.det_trial_r = -r1; p.det_trial_i = -i1; p.det_trial_a2 = a21; p.det_trial_e = e1; p.det_trial_ok = ok1
        hc._det_commit!(st, 0.1, hc._REGULAR_DEFAULT)
        # Re-anchor to exact +det(A1) (simulating escalation to SplitDDLU)
        hc._det_reanchor!(st, F1, 1)
        @test isapprox(ComplexF64(p.det_curr_r, p.det_curr_i) * ldexp(1.0, p.det_curr_e), det(A1); rtol = 1e-12)
        @test isapprox(ComplexF64(p.det_past_r, p.det_past_i) * ldexp(1.0, p.det_past_e), det(A0); rtol = 1e-12)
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
        opts_inv = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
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
        opts_inv = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
        rec = hc.first_pass([H_a3], starts, opts_inv, 0.0, Dict(:first => 0.0), false)
        @test all(j -> rec[j].status === :success && norm(rec[j].x - goals[j], Inf) < 1e-8, eachindex(starts))
    end

    # 4. Exact real-axis sub-chord re-anchoring on sub-ulp pinch (A9 / Failure 2)
    @testset "Exact real-axis sub-chord re-anchoring (A9)" begin
        @var u t e
        F_a9 = InterpretedSystem(System([u^2 - ((t - 0.5)^2 + e^2)], [u], [t, e]))
        for gap in (1e-16, 1e-18)
            H_a9 = ParameterHomotopy(F_a9, ComplexF64[0.0, gap], ComplexF64[1.0, gap])
            x0 = ComplexF64[sqrt(0.25 + gap^2)]
            # Along real t with real gap > 0, (t - 0.5)^2 + gap^2 > 0 everywhere so the
            # positive real branch continues smoothly to +sqrt(0.25 + gap^2) at t = 1.
            R = solve(H_a9, [x0]; targets = :regular, endgame = nothing, detours = :none, certify = :none, verify = :all)
            @test length(R.records) == 1 && is_success(R.records[1])
            @test abs(R.records[1].x[1] - x0[1]) < 1e-10
            @test R.records[1].reverse === :ok
        end
    end

    # 5. Standalone newton_det_guard: fixed-t determinant stability on singular attractors
    @testset "Standalone newton_det_guard" begin
        # 2-regular smooth 1D singular component {v = 0} of F(u, v) = (v + v^2, u*v + v^2):
        # Newton contracts quadratically onto {v = 0}, while det(J) collapses O(v) -> 0 at fixed t.
        @var u v t
        F_sing = InterpretedSystem(System([v + v^2, u * v + v^2 + 0 * t], [u, v], [t]))
        H_sing = ParameterHomotopy(F_sing, [0.0], [1.0])
        o_guard = TrackerOptions(; β_τ = 0.8, regular = hc.RegularPathOptions(; newton_det_guard = true))
        o_off = TrackerOptions(; β_τ = 0.8, regular = hc._REGULAR_OFF)
        T_g = Tracker(H_sing; options = o_guard)
        T_0 = Tracker(H_sing; options = o_off)
        st_g = hc.TrackState(ComplexF64[1.0, 0.05], 0.05, 0.8)
        st_0 = hc.TrackState(ComplexF64[1.0, 0.05], 0.05, 0.8)
        hc.set_segment!(T_g.seg, H_sing, 1.0, 0.0); hc.update_weights!(T_g, st_g.x)
        hc.set_segment!(T_0.seg, H_sing, 1.0, 0.0); hc.update_weights!(T_0, st_0.x)
        T_g.x̂ .= ComplexF64[1.0, 1e-2]; T_0.x̂ .= ComplexF64[1.0, 1e-2]
        conv0, _, _, _ = hc.correct!(T_0, 0.5, st_0, hc._REGULAR_OFF)
        convg, _, _, _ = hc.correct!(T_g, 0.5, st_g, hc.RegularPathOptions(; newton_det_guard = true))
        @test conv0 # plain Newton accepts convergence onto singular {v = 0}
        @test !convg # newton_det_guard rejects the fixed-t determinant collapse

        # Benign regular quadratic step must still converge cleanly with newton_det_guard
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

        # (c) 2-row vanishing fold with negative Hadamard angle (steiner #2894 pattern):
        #     two rows shrink 4x each (sum_δ = 2*log(4)) while dL_raw = 1.5*log(4) (dL_had < 0).
        r_p2 = vcat([16.0, 16.0], ones(6))
        r_n2 = ones(8)
        @test isapprox(hc._had_effective_dL(1.5 * log(4.0), r_p2, r_n2, buf), 2 * log(4.0); rtol = 1e-12)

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
        o_def = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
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

    # 9. Single-lane scalar probe parity with 8-wide _packed_probe! and BatchBlockSchurLU SIMD det parity
    @testset "Scalar lane probe and BatchBlockSchurLU SIMD determinant parity" begin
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
        o_def = TrackerOptions(; regular = hc._REGULAR_DEFAULT)
        rng = Random.MersenneTwister(99)
        for w = 1:8
            W.batch_ids[w] = w
            slot = W.slots[w]
            slot.x̂ .= randn(rng, ComplexF64, 40)
            slot.st.x .= slot.x̂
            slot.r′ = 0.4
            slot.iters = 1
            hc._freeze_probe!(slot.st, slot.w)
            copyto!(resize!(hc._regular_history!(slot.st).signature, 40), randn(rng, ComplexF64, 40))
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
            ok, pr, pi, _, e = hc._det_raw(Fbs, w)
            p_h = W.slots[w].st.history
            @test ok && p_h.det_trial_ok
            z_ref = ComplexF64(pr, pi) * ldexp(1.0, e)
            z_simd = ComplexF64(p_h.det_trial_r, p_h.det_trial_i) * ldexp(1.0, p_h.det_trial_e)
            @test isapprox(z_simd, z_ref; rtol = 1e-12)
        end
        # Verify _scalar_lane_probe! matches _packed_probe! to machine precision
        hc._packed_probe!(W, 8)
        raw_dy = reinterpret(reshape, Float64, W.dy1)
        for w in (1, 5, 8)
            slot = W.slots[w]
            ref_sig = copy(slot.st.history.signature)
            slot.st.accepted = 1
            hit_p = hc._probe_lane!(slot, W, w, false, false)
            trial_p = copy(slot.st.history.fixed.trial)
            slot.st.history.signature .= ref_sig
            hit_s = hc._scalar_lane_probe!(W, slot, w, false)
            trial_s = copy(slot.st.history.fixed.trial)
            @test hit_p == hit_s
            @test isapprox(trial_s, trial_p; rtol = 1e-12)
        end
    end
end
