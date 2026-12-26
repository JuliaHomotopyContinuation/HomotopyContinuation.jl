module CertifiedProgressTests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy

function check_finish(events, status, paths)
    @test first(events).kind === :start && last(events).kind === :finish
    @test count(e -> e.kind === :start, events) == count(e -> e.kind === :finish, events) == 1
    @test issorted(getproperty.(events, :elapsed))
    e = last(events)
    @test e.status === status
    @test e.paths == length(paths) == e.certified + e.failed + e.cancelled
    @test e.certified == count(r -> r.certified, paths)
    @test e.cancelled == count(r -> r.return_code === :cancelled, paths)
    @test e.steps == sum(r -> r.steps, paths; init = 0)
    @test e.rejections == sum(r -> r.rejections, paths; init = 0)
    return e
end

function check_batches(events, total, legs)
    batches = filter(e -> e.kind === :batch && e.stage === :certified_paths, events)
    @test issorted([(e.leg, e.done) for e in batches])
    @test unique([e.leg for e in batches]) == collect(1:legs)
    @test all(e -> e.legs == legs && 0 <= e.done <= e.total == total, batches)
    for leg in 1:legs
        @test any(e -> e.leg == leg && e.done == total, batches)
    end
    return
end

@testset "Certified tracking progress" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    starts = [[1], [-1]]
    loops = [[1, im, -1, -im, 1], [1, 2, 1]]
    events = NamedTuple[]
    observe(e) = push!(events, e)

    @testset "Path proofs and failures" begin
        r = certify_path(F, [1], 1, 4; progress = observe)
        @test r.certified && only(r.end_box.center) ≈ 2
        check_finish(events, :certified, [r])

        empty!(events)
        path = certify_path(F, [1], [1, 4, 9]; progress = observe)
        steps = filter(e -> e.kind === :step, events)
        @test path.certified && only(path.end_box.center) ≈ 3
        @test all(e -> e.legs == 2, steps)
        @test issorted([(e.leg, e.position) for e in steps])
        for leg in 1:2
            positions = [e.position for e in steps if e.leg == leg]
            @test first(positions) == 0 && last(positions) == 1
            @test any(t -> 0 < t < 1, positions)
        end
        @test (last(steps).steps, last(steps).rejections) == (path.steps, path.rejections)

        # A calculation inside an observer must not publish to the outer observer.
        empty!(events)
        function nested(e)
            push!(events, e)
            if e.kind === :start
                inner = certify_paths(F, starts, 1, 4; workers = 1, progress = :auto)
                @test all(r -> r.certified, inner)
            end
        end
        outer = certify_path(F, [1], 1, 4; progress = nested)
        check_finish(events, :certified, [outer])
        @test !any(e -> e.kind === :batch, events)

        # Repeat both branches to give multiple workers enough paths for several updates.
        xs = repeat(starts, 65)
        reference = certify_paths(F, xs, 1, 4; workers = 1, progress = false)
        signature(r) = (r.return_code, r.steps, r.rejections, r.end_box.center, r.end_box.radius)
        for workers in (1, 2)
            empty!(events)
            paths = certify_paths(F, xs, [1, 4]; workers, progress = observe)
            @test signature.(paths) == signature.(reference)
            check_finish(events, :certified, paths)
            check_batches(events, length(xs), 1)
            @test any(e -> e.kind === :batch && 0 < e.done < e.total, events)
        end

        empty!(events)
        bad = certify_path(F, [1], [1, 4, 9]; max_steps = 1, progress = observe)
        @test bad.return_code === :step_limit
        @test check_finish(events, :incomplete, [bad]).failed == 1
    end

    @testset "Loop permutations and inferred destinations" begin
        empty!(events)
        full = certify_monodromy_loop(F, starts, loops[1]; workers = 2, progress = observe)
        @test full.certified && full.permutation == [2, 1]
        check_batches(events, 2, 1)
        e = check_finish(events, :certified, full.path_results)
        @test (e.loops, e.certified_loops, e.inferred) == (1, 1, 0)
        @test [e.done for e in events if e.kind === :batch && e.stage === :base_fiber][[1, end]] == [0, 2]

        # With one worker the second path cannot start before the first has finished.
        empty!(events)
        short = certify_monodromy_loop(
            F, starts, loops[1]; workers = 1,
            complete_proper_fiber = true, progress = observe
        )
        @test short.certified && short.permutation == full.permutation
        @test short.inferred_last_root == 2
        e = check_finish(events, :certified, short.path_results)
        @test (e.certified, e.cancelled, e.inferred, e.failed) == (1, 1, 1, 0)

        empty!(events)
        store = MemoryCheckpoints()
        G = certify_monodromy_group(F, starts, loops; checkpoints = store, workers = 2, progress = observe)
        @test G.certified && group_order(G) == 2
        @test [l.permutation for l in G.loops] == [[2, 1], [1, 2]]
        check_batches(events, 2, 2)
        e = check_finish(events, :certified, [r for l in G.loops for r in l.path_results])
        @test (e.loops, e.certified_loops, e.inferred) == (2, 2, 0)

        # A replay checks the base roots again, but tracks no paths.
        empty!(events)
        replay = certify_monodromy_group(
            F, starts, reverse(loops);
            checkpoints = store, workers = 1, progress = observe
        )
        @test replay.certified && group_order(replay) == group_order(G)
        @test [l.permutation for l in replay.loops] == [[1, 2], [2, 1]]
        @test [e.source for e in events if e.kind === :checkpoint && e.stage === :certified_loop] ==
            [:reused, :reused]
        @test !any(e -> e.kind === :batch && e.stage === :certified_paths, events)
        e = check_finish(events, :certified, [r for l in G.loops for r in l.path_results])
        @test (e.loops, e.certified_loops) == (2, 2)

        # Two copies of a root cannot form a disjoint base fiber.
        empty!(events)
        failed = certify_monodromy_loop(F, [[1], [1]], loops[1]; progress = observe)
        @test !failed.certified && failed.return_code === :disjointness_failed
        @test isempty(failed.path_results)
        @test !any(e -> e.kind === :batch && e.stage === :certified_paths, events)
        e = check_finish(events, :incomplete, failed.path_results)
        @test e.return_code === failed.return_code
        @test (e.loops, e.certified_loops, e.paths) == (0, 0, 0)

        # The result overload generates its own loops and must forward the observer.
        R = monodromy_solve(F, [1], [1]; expected = 2, seed = 3, progress = false)
        empty!(events)
        H = certify_monodromy_group(R; nloops = 1, seed = 42, progress = observe)
        @test H.certified
        e = check_finish(events, :certified, only(H.loops).path_results)
        @test (e.loops, e.certified_loops) == (1, 1)
    end

    @testset "Checkpointed legs" begin
        store = MemoryCheckpoints()
        for (workers, cached) in ((1, false), (2, true))
            empty!(events)
            run = checkpointed_certify_paths(
                store, F, starts, [1, 4, 9];
                batch_size = 1, workers, progress = observe
            )
            @test [only(b.center) for b in run.boxes] ≈ [3, -3]
            sources = [e.source for e in events if e.kind === :checkpoint]
            @test sources == [h.source for h in run.history]
            @test length(sources) == 4 && all(s -> (s === :reused) == cached, sources)
            check_batches(events, 2, 2)
            e = last(events)
            @test e.kind === :finish && e.status === :certified
            @test (e.paths, e.certified, e.failed, e.cancelled) == (2, 2, 0, 0)
        end
        empty!(events)
        @test_throws CheckpointRejected checkpointed_certify_paths(
            store, F, starts,
            [1, 4, 9]; max_steps = 1, retry = false, progress = observe
        )
        @test first(events).kind === :start && last(events).kind === :stopped
        @test !any(e -> e.kind === :finish, events)
        io = IOBuffer()
        live = TerminalProgress(io; live = true, color = false, interval = 0)
        @test_throws CheckpointRejected checkpointed_certify_paths(
            MemoryCheckpoints(),
            F, starts, [1, 4, 9]; max_steps = 1, retry = false, progress = live
        )
        @test occursin("Stopped (CheckpointRejected)", String(take!(io)))
    end

    @testset "Output modes" begin
        # Compare actual terminal frames. Only the phase labels and durations may differ.
        function bars(run, time_label)
            io = IOBuffer()
            live = TerminalProgress(
                IOContext(io, :displaysize => (24, 120));
                live = true, color = false, interval = 0
            )
            run(live)
            output = String(take!(io))
            @test occursin(time_label, output)
            frames = replace(output, time_label => "Time:", r"\d+:\d\d:\d\d" => "h:mm:ss")
            unique([m.match for m in eachmatch(r"[━─]+ +(?:0/2 +0|2/2 +100)% +Time: h:mm:ss", frames)])
        end
        ordinary = bars(
            o -> solve(
                F, starts; start_parameters = [1], target_parameters = [4],
                progress = o
            ), "Phase time:"
        )
        certified = bars(o -> certify_paths(F, starts, 1, 4; progress = o), "Time:")
        @test length(ordinary) == 2 && ordinary == certified

        for (title, n, run) in (
                ("certified tracking", 1, (; kw...) -> certify_path(F, [1], 1, 4; kw...)),
                ("certified tracking", 2, (; kw...) -> certify_paths(F, starts, 1, 4; kw...)),
                ("certified monodromy", 2, (; kw...) -> certify_monodromy_loop(F, starts, loops[1]; kw...)),
                ("certified monodromy", 4, (; kw...) -> certify_monodromy_group(F, starts, loops; kw...)),
                (
                    "certified tracking", 2, (; kw...) -> checkpointed_certify_paths(
                        MemoryCheckpoints(), F, starts, [1, 4, 9]; kw...
                    ),
                ),
            )
            mktemp() do _, err
                redirect_stderr(err) do
                    run(progress = :auto)
                    run(progress = false)
                    run(show_progress = false)
                end
                @test position(err) == 0
                redirect_stderr(err) do
                    run(progress = true)
                    run(show_progress = true)
                end
                seekstart(err)
                @test count("$title  /  done", read(err, String)) == 2
            end
            io = IOBuffer()
            run(progress = io)
            log = String(take!(io))
            @test occursin("$title  /  done", log)
            @test !occursin('\e', log) && !occursin('\r', log)
            run(progress = TerminalProgress(io; live = true, color = false, interval = 600))
            frames = split(String(take!(io)), "$title  /  done"; limit = 2)
            @test length(frames) == 2 && occursin("# paths certified: $n", last(frames))
            if title == "certified monodromy"
                @test occursin("# endpoints matched: $n", last(frames))
                @test !occursin("accepted / rejected", last(frames))
            end
        end
        io = IOBuffer()
        certify_monodromy_loop(F, starts, loops[1]; max_steps = 1, progress = io)
        log = String(take!(io))
        @test occursin("certified monodromy  /  incomplete", log)
        @test occursin("# failed paths: 2", log)
        certify_paths(F, starts, 1, 4; max_steps = 1, progress = io)
        @test occursin("First failure: step limit", String(take!(io)))
        # A small terminal must retain the outcome, even with no room for counters.
        tiny = TerminalProgress(
            IOContext(io, :displaysize => (3, 15));
            live = true, color = false, interval = 0
        )
        certify_paths(F, starts, 1, 4; progress = tiny)
        @test endswith(String(take!(io)), "done\n2/2  100%\n")
        certify_monodromy_loop(F, starts, loops[1]; max_steps = 1, progress = tiny)
        @test occursin("incomplete\n", String(take!(io)))
    end
end

end
