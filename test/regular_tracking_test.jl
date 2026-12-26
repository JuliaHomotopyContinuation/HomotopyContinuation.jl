using HomotopyContinuation, Test

@testset "Tracking limits on regular fibers and in the endgame" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    H = ParameterHomotopy(F, [1.0], [4.0])
    starts = [[1.0], [-1.0]]
    limits(o) = (o.max_steps, o.max_dd_steps, o.max_qd_steps, o.max_cost_units)
    generous = (10_000, 3_000, 400, 60_000)
    for profile in (:fast, :default, :thorough)
        opts = MonodromyOptions(; profile)
        main = @inferred HomotopyContinuation.Monodromy._monodromy_tracker_options(opts)
        @test main.mode == :main
        @test all(limits(main) .>= generous)
        @test main.β_τ == HomotopyContinuation.HomotopyContinuationCore.first_pass_options(profile).β_τ
        @test all(limits(HomotopyContinuation.Monodromy._monodromy_strict_options(opts)) .>= limits(main))
        S = Solver(H; profile, endgame = false, tearing = :none)
        @test S.endgame === nothing && S.pool.Es === nothing
        @test S.options == main
        @test all(o -> all(limits(o) .>= generous), S.retrack)
    end
    fast = Solver(H; profile = :fast, tearing = :none, workers = 1)
    @test limits(fast.options) == generous
    E = only(fast.pool.Es)
    @test limits(E.finish.options) == (150, 300, 30, 8_000)
    @test limits(E.segment.options) == (300, 300, 30, 8_000)
    @test limits(E.confirm.options) == (800, 300, 30, 8_000)
    @test E.tracker.options.max_precision === :quad_double
    @test all(t -> t.options.max_precision === :double_double, (E.finish, E.segment, E.confirm))

    # A path at ordinary precision cannot start a quad-double search.
    @test endgame(E, ComplexF64[sqrt(3.7)], 0.1).kind === :regular
    @test all(t -> isnothing(t.qd_buf[]), (E.finish, E.segment, E.confirm))
    # A boundary point can already require quad-double precision.
    xq = HomotopyContinuation.ComplexQD[sqrt(3.7)]
    original = copy(xq)
    @test endgame(E, xq, 0.1).kind === :regular
    @test !isnothing(E.confirm.qd_buf[]) && xq == original

    raised = EndgameOptions(:isolated, :fast; confirm_budget = 3_000)
    @test raised.max_cost_units ≥ 15 * raised.confirm_budget
    capped = EndgameOptions(:isolated, :fast; confirm_budget = 3_000, max_cost_units = 777)
    @test capped.max_cost_units == 777

    # A small custom limit in either stage must not change the other.
    custom = TrackerOptions(max_steps = 1, max_dd_steps = 1, max_qd_steps = 1, max_cost_units = 1)
    @test HomotopyContinuation.Monodromy._monodromy_tracker_options(MonodromyOptions(options = custom)) === custom
    @test_throws ArgumentError MonodromyOptions(options = TrackerOptions(mode = :endgame_sampler))
    @test_throws ArgumentError MonodromyOptions(endgame = EndgameOptions())
    eo = EndgameOptions(finish_budget = 11, segment_budget = 13, confirm_budget = 17,
        max_dd_steps = 5, max_qd_steps = 3, max_cost_units = 97)
    E = Endgame(H, starts; options = custom, endgame = eo)
    @test limits(E.tracker.options) == (1, 1, 1, 1)
    for (tracker, cap) in ((E.finish, 11), (E.segment, 13), (E.confirm, 17))
        @test tracker.options.mode == :endgame_sampler
        @test limits(tracker.options) == (cap, 5, 3, 97)
    end
    for endgame in (nothing, false)
        R = solve(H, starts; endgame, profile = :fast, verify = :none)
        @test is_complete(R) && R.endgame === nothing
        @test all(r -> isnothing(r.endgame) && r.kind === :none, R.records)
        @test all(r -> only(r.attempts).t == 1, R.records)
        MR = monodromy_solve(F, starts, [1]; endgame, graph = :petal, expected = 2,
            seed = 41, workers = 1)
        @test is_complete(MR) && nsolutions(MR) == 2
    end
    R = solve(H, starts; endgame = false, options = custom, retrack = (), verify = :none)
    @test all(r -> only(r.attempts).status === :max_steps, R.records)
    @test all(r -> only(r.attempts).cost_units == 1, R.records)

    # A small trust region gives a long, regular path with known endpoint.
    # Keep the trust region fixed so that only the limits change.
    G = System([(x - 10) * (x^2 - p)], [x], [p])
    Hmix = ParameterHomotopy(G, [1.0], [64.0])
    slow(o) = HomotopyContinuation.HomotopyContinuationCore.with_options(o; β_τ = 8e-4)
    short = slow(HomotopyContinuation.HomotopyContinuationCore.first_pass_options(:fast))
    long = slow(HomotopyContinuation.Monodromy._monodromy_tracker_options(MonodromyOptions()))
    stop = track(Tracker(Hmix; options = short), starts[1])
    @test stop.status === :max_steps && stop.reason === :budget_progressing
    done = track(Tracker(Hmix; options = long), starts[1])
    @test is_success(done) && done.accepted_steps > short.max_steps
    @test only(done.x) ≈ 8

    # A budget increase can help the slow path. Repeating the constant
    # paths with the same numerical settings cannot resolve their conflict.
    @test is_success(track(Tracker(Hmix; options = short), [10.0]))
    R = solve(Hmix, [[10.0], [10.0], [1.0]]; options = short, retrack = (long,),
        endgame = false, verify = :none, detours = :none, certify = :none)
    @test R.conflicts == [[1, 2]]
    @test [length(r.attempts) for r in R.records] == [1, 1, 2]
    @test is_success(R.records[3]) && only(R.records[3].x) ≈ 8
end
