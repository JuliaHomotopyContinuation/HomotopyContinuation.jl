module TrackerRegressions

using HomotopyContinuation: set_scale!
using Test, LinearAlgebra, Random, HomotopyContinuation, HomotopyContinuation.ModelKit
const HC = HomotopyContinuation
@var x y p e
function compare_roots(F, a, b, g, roots, n; kw...)
    H = ParameterHomotopy(InterpretedSystem(F), [a,g], [b,g])
    R = solve(H, roots(a)[1:n]; verify=:all, certify=:full, workers=1, show_progress=false, kw...)
    goal = roots(b)
    wrong = count(r -> is_success(r) && norm(r.x - goal[r.start], Inf) > 1e-8, R.records)
    wrong, R
end
@testset "Tracking regressions" begin
    @testset "Vanishing curvature on an elapsed-time clock" begin
        X = reshape(ComplexF64[1, 1e15, 1e15, 1e45], 4, 1)
        h = HC._linear_step_bound(X, [1.0], 1.0)
        @test 1e-30 < h < 2e-23
        @test HC._linear_step_bound(X, [1.0], 1e-32) == 1e-32
        X[3] = 1e30  # A genuine nearby pole must keep its radius limit.
        @test HC._linear_step_bound(X, [1.0], 1.0) < 1e-15
        X[2] = 0
        @test HC._linear_step_bound(X, [1.0], 1.0) == 0.0
    end

    @testset "A large first correction can hide cancellation" begin
        opts = TrackerOptions(; newton_tol = 1e-8)
        # The ratio alone predicts an error below 1e-8 on the cubic peak.
        nrm, prev = 8.84e-6, 9.2e-3
        @test nrm^2 / (prev - nrm) < opts.newton_tol
        @test first(HC._newton_decision(opts, HC._REGULAR_OFF, false, false,
            2, nrm, prev)) === :continue
    end

    @testset "Packed arithmetic at width $W" for W in (2, 4, 8)
        MK = HC.ModelKit
        V = MK.ComplexVec{W}
        # Rounding the product first would give zero.
        u, v, t = ComplexF64(1 + 2.0^-27), ComplexF64(1 - 2.0^-27), -one(ComplexF64)
        @test MK.op_muladd(u, v, t) == -2.0^-54
        @test MK.lane(MK.op_muladd(V(u), V(v), V(t)), W) == -2.0^-54
        a = MK._pack_cvec(ntuple(j -> ComplexF64(j / 7, -j / 11), W))
        b = MK._pack_cvec(ntuple(j -> ComplexF64(-j / 5, j / 3), W))
        for f in ((s,t) -> MK.op_mul(s,t), (s,t) -> MK.op_mul3(s,t,s),
                (s,t) -> MK.op_mul4(t,s,s,t), (s,t) -> MK.op_mulsub(s,t,s),
                (s,t) -> MK.op_submul(s,t,t), (s,t) -> MK.op_mulmuladd(s,t,t,s))
            r = f(a,b)
            @test all(j -> isequal(MK.lane(r, j), f(MK.lane(a,j), MK.lane(b,j))), 1:W)
        end
        @test MK.op_mulmulsub(a,b,a,b) == zero(V)
        for first in (0.25, 1e-180, 1e150, 0.0)
            b = MK._pack_cvec(ntuple(j -> j == 1 ? ComplexF64(first) :
                                     ComplexF64(-j / 13, j / 3), W))
            for f in (x -> MK.op_mul(x, x), MK.op_sqr, MK.op_inv,
                      x -> MK.op_muladd(x, x, x))
                r = f(b)
                @test all(j -> isequal(MK.lane(r, j), f(MK.lane(b, j))), 1:W)
            end
            for order in (Val(true), Val(false))
                z = HC._schur_mul(a, b, order)
                @test all(j -> isequal(reim(MK.lane(z, j)),
                    HC._schur_multiplier(a.r[j], a.i[j], b.r[j], b.i[j], order)), 1:W)
            end
            r = MK.op_div(a, b)
            @test all(j -> isequal(MK.lane(r, j),
                                   MK.op_div(MK.lane(a, j), MK.lane(b, j))), 1:W)
        end
        for k in (-9, -3, -1, 0, 1, 2, 3, 5, 6, 8, 11, 24)
            r = MK.op_pow_int(a, k)
            @test all(j -> isequal(MK.lane(r, j), MK.op_pow_int(MK.lane(a, j), k)), 1:W)
        end
    end
    @testset "Flat derivatives at the boundary" begin
        g = 0.01
        h = 2p^5 - 1
        F = System([(h^2+e^2)*x^2 - (h-im*e)^2], [x], [p,e])
        roots(s) = [ComplexF64[sgn*(2s^5-1-im*g)/hypot(2s^5-1,g)] for sgn in (1,-1)]
        wrong, R = compare_roots(F, -180., 20., g, roots, 2)
        @test ndistinct_certified(R.certification) == 2
        @test all(r -> r.reverse === :ok, R.records)
        @test wrong == 0
    end
    @testset "The eighth start must preserve earlier assignments" begin
        g = 1e-22
        F = System([x^2 - (p-im*e)/(p+im*e), y^4-1], [x,y], [p,e])
        roots(s) = [ComplexF64[sgn*(s-im*g)/hypot(s,g),im^k] for k=0:3 for sgn in (-1,1)]
        for n in (7,8)
            wrong, R = compare_roots(F, -0.5, 0.5, g, roots, n)
            @test wrong == 0
            @test nregular(R) == n
        end
    end
    @testset "Rational path with a moving center" begin
        g = 1e-22
        F = System([(x-p)^2 - (p-im*e)/(p+im*e)], [x], [p,e])
        roots(s) = [ComplexF64[s+sgn*(s-im*g)/hypot(s,g)] for sgn in (-1,1)]
        wrong, R = compare_roots(F, -0.5, 0.5, g, roots, 2; endgame=nothing)
        @test wrong == 0
        @test nregular(R) == ndistinct_certified(R.certification) == 2
        @test is_complete(R) && all(r -> r.reverse === :ok, R.records)
    end
    @testset "Confirmation limit" begin
        g = 1e-18
        F = System([(p^2+e^2)*x^2 - (p-im*e)^2], [x], [p,e])
        roots(s) = [ComplexF64[sgn*(s-im*g)/hypot(s,g)] for sgn in (1,-1)]
        wrong, R = compare_roots(F, -15/16, 1/16, g, roots, 2;
            endgame=EndgameOptions(confirm_budget=50))
        @test wrong == 0
        @test !is_complete(R) && nfailed(R) == 2
        @test all(r -> r.endgame.confirmation === :max_steps, R.records)
        for target in (:regular, :isolated, :all)
            _, no_work = compare_roots(F, -15/16, 1/16, g, roots, 2;
                targets = target, endgame = EndgameOptions(target; max_total_cost = 0))
            @test !is_complete(no_work) && nfailed(no_work) == 2
        end
    end
    @testset "The initial finish respects the total cost" begin
        H = ParameterHomotopy(System([x^2-p], [x], [p]), [1.0], [4.0])
        starts = [ComplexF64[1], ComplexF64[-1]]
        E = Endgame(H, starts; options = TrackerOptions(initial_step = 0.01),
            endgame = EndgameOptions(max_total_cost = 1))
        answer = HC.endgame(E, ComplexF64[sqrt(3.7)], 0.1)
        @test answer.kind === :failed
        @test E.cost_units == 1
        defaults = EndgameOptions(:isolated)
        @test defaults.max_total_cost == EndgameOptions().max_total_cost == 2 * defaults.max_cost_units
        limited = solve(H, starts; normalize = 2, endgame = (; max_total_cost = 0),
            show_progress = false)
        @test limited.normalized === :two_stage
        @test nfailed(limited) == 2 && !is_complete(limited)
        @test all(r -> r.endgame.confirmation === :budget_exhausted && r.endgame.steps == 0,
            limited.records)
    end
    @testset "The last packed step counts before a precision change" begin
        H = ParameterHomotopy(System([x^2-p], [x], [p]), [1.0], [4.0])
        opts = TrackerOptions(initial_step = 0.01, max_cost_units = 2)
        T = Tracker(H, opts, false)
        set_scale!(T, [ComplexF64[1]])
        HC.set_segment!(T.seg, T.homotopy, 1.0, 0.0)
        s = HC.track_line(T, ComplexF64[1], 2, true)
        @test s.accepted + s.rejected == 2
        # The previous queue entry predates the last accepted step.
        s.cost_units = 1
        cfg = HC.BatchCfg(opts, false, HC._active_rules(T.homotopy, opts), nothing,
            T.s, 1.0, 0.0, false, 100, true, HC.MAX_LEVEL[opts.max_precision],
            nothing, Inf, opts.max_dd_steps)
        paused = HC._resume_drive!(T, s, cfg)
        @test paused.cost_units == paused.accepted + paused.rejected == 2
    end
    @testset "Rejected trial retains the accepted expansion" begin
        q = p - 0.5
        F = InterpretedSystem(System([(x-1)*(q^2+e)-q], [x], [p,e]))
        H = ParameterHomotopy(F,[0.,1e-200],[1.,1e-200])
        opts = TrackerOptions(; initial_step=0.5, trust_region=false, predictor=:taylor,
            residual=:float64, max_precision=:float64)
        T = Tracker(H,opts,false)
        path = init!(T,ComplexF64[-1])
        accepted = copy(T.tx.data)
        step!(path)
        @test path_info(path).rejected == 1
        @test T.tx.data == accepted
    end
end


@testset "Fused dot products use the scalar summation order" begin
    MK = ModelKit
    @var z[1:12] c[1:12]
    F = InterpretedSystem(System([sum(z .* c), sum(z[1:5] .* c[1:5]) -
        sum(z[6:12] .* c[6:12])], z, c))
    rng = Random.Xoshiro(779)
    X, P = randn(rng, ComplexF64, 12, 8), randn(rng, ComplexF64, 12, 8)
    ref = zeros(ComplexF64, 2)
    for w in (2, 4, 8)
        V = MK.ComplexVec{w}
        pack(A) = [MK._pack_cvec(ntuple(j -> A[i, j], w)) for i in axes(A, 1)]
        out = zeros(V, 2)
        MK.execute!(out, MK.tapes(F.cache, Vector{V}).eval, pack(X), pack(P))
        for j in 1:w
            MK.execute!(ref, F.cache.f64.eval, X[:, j], P[:, j])
            @test isequal(ref, MK.lane.(out, j))
        end
    end
end

@testset "One policy for the selected profile" begin
    F = System([x - p], [x], [p])
    starts = [ComplexF64[0]]
    H = ParameterHomotopy(F, LinearPath([0.0], [1.0]))
    o = (; max_steps = 30, max_cost_units = 40, max_precision = :float64)
    S = Solver(H; options = o, profile = :fast, endgame = (; boundary = 0.2), tearing = :none)
    @test S.options.regular == HC.first_pass_options(:fast).regular
    @test S.options == HC._monodromy_tracker_options(MonodromyOptions(; options = o))
    @test all(t -> t.max_steps == 30 && t.max_cost_units == 40 &&
        t.max_precision === :float64, S.retrack)
    @test S.endgame.boundary == 0.2 && S.endgame.confirm_budget == 800
    @test S.detours.mode === :none
    @test S.endgame.max_qd_detours == 0
    @test all(e -> !HC._can_extend(e), S.pool.Es)
    R = solve(H, starts; options = o, profile = :fast, endgame = (; boundary = 0.2),
        verify = :all, show_progress = false)
    @test only(R.records).reverse_interval == (0.2, 1.0)
    @test only(R.records).waypoints === nothing
    @test only(R.records).x ≈ [1.0]
    T = Tracker(H; options = TrackerOptions(floor = :start_set))
    @test_throws ArgumentError track(T, only(starts))
    set_scale!(T, starts)
    @test is_success(track(T, only(starts)))
    @test_throws DimensionMismatch track(T, [0.0, 0.0])
    @test_throws DimensionMismatch init!(T, [0.0, 0.0])
    @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_newton = 0))
    @test_throws ArgumentError Tracker(H; options = TrackerOptions(max_contraction = 1.5))
    @test_throws ArgumentError Solver(H; detours = DetourOptions(mode = :typo))
    @test Solver(H; detours = DetourOptions(max_radii = 0)).detours.mode === :none
    @test Solver(H; detours = DetourOptions(max_chords = 0)).detours.mode === :none
    @test_throws ArgumentError Solver(H; endgame = (; boundary = 1.5))

    G = ParameterHomotopy(System([x^2-p], [x], [p]), [1.0], [4.0])
    for prec in (:float64, :double_double, :quad_double)
        E = Endgame(G, [[1.0],[-1.0]]; options = TrackerOptions(max_precision = prec),
            endgame = EndgameOptions(max_dd_steps = 2, max_qd_steps = 1,
                max_cost_units = 100, confirm_budget = 50))
        chart = HC.get_chart!(E, HC.ChartSpec([[1]], [1], [1.0]))
        retry = HC._qd_confirm_tracker(E.confirm)
        for t in (chart.tracker, retry, E.confirm, E.segment, E.finish)
            @test t.options.max_precision === (prec === :float64 ? :float64 : :double_double)
            @test t.options.max_cost_units == 100
            @test (t.options.max_dd_steps, t.options.max_qd_steps) == (2,1)
        end
        @test retry.options.max_steps == 50
    end
end

@testset "A projective path can leave the automatic chart" begin
    @var a b z
    F = System([x^2 - a*z^2, x*y + (b-a)*z^2], [x,y,z], [a,b])
    starts = [[1,1,1]]
    args = (; start_parameters = [1,0], target_parameters = [2,4], seed = 12)
    S = Solver(F; args...)
    @test S.detours.mode === :local
    @test Solver(F; args..., detours = :none).detours.mode === :none
    for R in (solve(InterpretedSystem(F), starts; args..., show_progress = false),
            solve(S, starts; show_progress = false))
        @test nsolutions(R) == 1
        v = only(R.records).x
        @test v ./ v[3] ≈ [sqrt(2), -sqrt(2), 1]
    end
    straight = solve(F, starts; args..., detours = :none, show_progress = false)
    @test only(straight.records).waypoints === nothing
end

@testset "A progressing retry cannot increase an explicit work limit" begin
    F = System([x^2 - p], [x], [p])
    H = ParameterHomotopy(F, [1.0], [1e8]; path = :geometric)
    settings = (; endgame = nothing, verify = :none, certify = :none, tearing = :none)
    for o in ((; max_cost_units = 6), (; max_steps = 6))
        S = Solver(H; options = o, settings...)
        for R in (solve(H, [[1.0]]; options = o, settings...), solve(S, [[1.0]]))
            r = only(R.records)
            @test r.status === :max_steps
            @test length(r.attempts) >= 2
            @test all(a -> a.cost_units <= 6, r.attempts)
        end
    end
end

@testset "Extreme coordinate scales preserve the step" begin
    for d in (1e-3, 1e-4), scale in (1.0, 1e150, 1e-180)
        X = scale .* reshape(ComplexF64[1, -1/(2d), -1/(8d^2), -1/(16d^3)], 4, 1)
        w = [scale]
        o = HC.first_pass_options(:default)
        st = HC.TrackState(ComplexF64[scale], 0.05, 0.8)
        τ = HC.pole_distance(X, w)
        @test τ ≈ 2d
        @test first(HC._step_plan(X, w, st, τ, o, o.regular, true, HC.F64)) ≈ 0.9d
    end
end

@testset "Known assignments at the scheduling thresholds" begin
    @var v[1:6]
    F = System([z^2 - p for z in v], v, [p])
    starts = [ComplexF64[isodd(i >> j) ? -1 : 1 for j in 0:5] for i in 0:48]
    proof = certify_path(F, first(starts), [1.0], [4.0])
    @test proof.certified
    @test all(abs.(proof.end_box.center .- 2) .<= proof.end_box.radius)
    for curve in (LinearPath([1.0], [4.0]), ArcPath([1.0], [4.0]; bend = 0.15),
            GeometricPath([1.0], [4.0]))
        H = ParameterHomotopy(F, curve)
        for n in (1:9..., 15:17..., 31:33..., 47:49...)
            a = starts[1:n]
            function run_starts(xs, workers)
                solve(H, xs; workers, verify = :all, certify = :none, tearing = :none,
                    show_progress = false).records
            end
            ref = run_starts(a, 1)
            other = reverse(run_starts(reverse(a), 4))
            signature(r) = (r.status, r.kind, r.reverse, r.reverse_interval, r.waypoints,
                [(s.status, s.reason, s.accepted_steps, s.rejected_steps, s.cost_units,
                  s.factorizations, s.solves) for s in r.attempts],
                r.endgame.steps, r.endgame.confirmation)
            @test all(i -> ref[i].x ≈ 2 .* a[i] && other[i].x ≈ 2 .* a[i], eachindex(a))
            @test signature.(ref) == signature.(other)
        end
    end
end


struct Capture{T}
    tracker::T
    states::Vector{Any}
end
function HC._emit_done!(sink::Capture, i::Int, obj)
    sink.states[i] = obj isa HC.TrackState ? HC.snapshot_paused_tracker(obj, sink.tracker) : obj
    nothing
end

function trace_state(obj::HC.PausedTrackerState)
    st = obj.st
    (st.accepted, st.rejected, st.solves, st.factorizations, st.cost_units, st.x,
        st.r, st.Δt, st.β_eff, obj.rung, obj.M, obj.w, obj.tx, obj.τ)
end
trace_state(r::HC.TrackerResult) = (r.status, r.reason, r.x, r.accepted_steps, r.rejected_steps,
    r.solves, r.factorizations, r.cost_units)

function check_steps(H, starts, opts, from = 1.0, to = 0.0)
    T = Tracker(H, opts, false)
    set_scale!(T, starts)
    W = HC.BatchWorkspace(T.homotopy)
    sink = Capture(T, Vector{Any}(undef, length(starts)))
    ids = collect(eachindex(starts))
    for lim in 0:20
        HC.set_segment!(T.seg, T.homotopy, from, to)
        s = HC.track_line(T, starts[1], lim, true)
        ref = trace_state(s isa HC.TrackState ? HC.snapshot_paused_tracker(s, T) : s)
        HC.batch_track_chunk!(W, T, sink, starts, ids, from, to, lim, true)
        @test trace_state(sink.states[1]) == ref
        s isa HC.TrackerResult && break
    end
end

@testset "Draining a partial batch keeps the work counts" begin
    @var v[1:11]
    F = System([z^2 - p for z in v], v, [p])
    H = ParameterHomotopy(F, [1.0], [2.12 + im])
    starts = [ComplexF64[isodd(i >> j) ? -1 : 1 for j in 0:10] for i in 0:34]
    T = Tracker(H, HC.first_pass_options(:default), false)
    set_scale!(T, starts)
    W = HC.BatchWorkspace(T.homotopy)
    sink = Capture(T, Vector{Any}(undef, length(starts)))
    HC.batch_track_chunk!(W, T, sink, starts, collect(eachindex(starts)),
        1.0, 0.1, T.options.max_steps, false)
    for i in eachindex(starts)
        @test trace_state(sink.states[i]) == trace_state(track(T, starts[i]; to = 0.1))
    end
end

@testset "Scalar and packed step decisions" begin
    F = System([x^2-p, y^8-e], [x,y], [p,e])
    starts = [ComplexF64[sgn, cispi(k/4)] for k=0:7 for sgn in (1,-1)]
    for path in (:linear, :arc, :geometric)
        H = ParameterHomotopy(F, [1.,1.], [2.12+im,-0.5+im]; path,
            bend = path === :arc ? 0.21 : 0.)
        check_steps(H, starts, HC.first_pass_options(:default))
    end
    g, a, b = 1e-26, -15/16, 1/16
    G = System([x^2 - (p-im*e)/(p+im*e), y^8-1], [x,y], [p,e])
    H = ParameterHomotopy(G, [a,g], [b,g])
    roots(s) = [ComplexF64[sgn*(s-im*g)/hypot(s,g), cispi(k/4)] for k=0:7 for sgn in (1,-1)]
    E = Endgame(H, roots(a); options = TrackerOptions(β_τ = 0.8))
    check_steps(H, roots(b-0.1), E.confirm.options, 0.1, 0.)
end

end
