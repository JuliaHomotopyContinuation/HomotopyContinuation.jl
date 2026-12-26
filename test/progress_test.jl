module GeometryProgressTests
    using Test, HomotopyContinuation
    include(joinpath(@__DIR__, "..", "lib", "NumericalAlgebraicGeometry", "test", "fixtures", "nag", "examples.jl"))

    @testset "Decomposition progress" begin
        F = example(:circle)
        @testset "Events and restart" begin
            events = NamedTuple[]
            observe(e) = push!(events, e)
            checkpoints = MemoryCheckpoints()
            # Slice events report dimensions. Regeneration events report equation indices.
            opts = (; method = :slices, seed = 17, progress = observe, checkpoints, batch_size = 2)
            D = nid(F; opts...)
            @test first(events).kind == :start
            @test last(events).kind == :finish && last(events).status == diagnose(D).status
            @test issorted(getproperty.(events, :elapsed))
            @test [e.dimension for e in events if e.kind == :layer] == [1, 0]
            @test any(e -> e.kind === :batch && 0 < e.done < e.total, events)
            @test any(e -> e.kind === :loop && e.loop > 0, events)
            @test all(
                e -> length(e.sizes) == e.groups && sum(e.sizes) == e.total,
                filter(e -> e.kind === :loop, events)
            )
            @test all(e -> !haskey(e, :group_order), events)
            @test any(e -> e.kind === :resolution && e.higher == 8 && e.unresolved == 0, events)
            @test all(e -> e.kind !== :batch || 0 <= e.done <= e.total, events)
            @test all(e -> isnothing(e.eta_seconds) || (isfinite(e.eta_seconds) && e.eta_seconds >= 0), events)
            @test last(events).eta_scope === :none && isnothing(last(events).eta_seconds)
            empty!(events)
            R = nid(F; opts...)
            @test solutions.(components(R)) == solutions.(components(D))
            @test any(e -> e.kind === :checkpoint && e.source === :reused, events)
            @test any(e -> e.kind === :loop && e.resumed, events)
            @test HomotopyContinuation.Progress.observer() === nothing
            @test_throws ArgumentError nid(F; opts..., max_paths = 1)
            @test last(events).kind == :stopped
            @test HomotopyContinuation.Progress.observer() === nothing
            @test_throws ArgumentError nid(F; progress = :bad)
            @test_throws ArgumentError TerminalProgress(interval = -1)
        end
        @testset "Equation order" begin
            for method in (:u_regeneration, :regeneration)
                io = IOBuffer()
                nid(F; method, order = [2, 1], progress = io, seed = 17)
                log = String(take!(io))
                @test occursin("Intersect with hypersurface: 1 / 2 (equation 2, degree 3)", log)
                @test occursin("Intersect with hypersurface: 2 / 2 (equation 1, degree 3)", log)
                @test occursin("Decomposing witness set: 1/2 (dimension 1, 2 points)", log)
                @test occursin("Degrees of components of dim. 1: 2 (trace test passed)", log)
                @test occursin("Status: done   3 witness points   2 components", log)
                @test !occursin('\e', log) && !occursin('\r', log)
                method === :u_regeneration && @test occursin("Track paths (segment 3/3): 1 / 1", log)
            end
        end
        @testset "Live display and redirected output" begin
            for (height, width, color) in ((22, 82, true), (24, 55, false), (7, 34, false), (3, 15, false))
                buf = IOBuffer()
                io = IOContext(buf, :displaysize => (height, width))
                output = TerminalProgress(io; live = true, color, interval = 0)
                D = nid(F; seed = 17, progress = output)
                frames = String(take!(buf))
                @test occursin("\e[1A", frames)
                @test occursin("\e[0m", frames) == color
                clean = replace(frames, r"\e\[[0-9;]*m" => "")
                panels = split(clean, r"(?:\e\[1A\r\e\[2K)+")
                @test all(panel -> count(==('\n'), panel) < height, panels)
                @test all(panel -> all(s -> textwidth(s) < width, split(panel, '\n')), panels)
                @test endswith(first(split(last(panels), '\n')), "done")
                if width >= 55
                    @test occursin("Status: trace test passed", clean)
                    @test occursin("Degrees of components of dim. 1: 2", last(panels))
                    @test occursin("Status: done", last(panels))
                end
                width == 82 && @test occursin(r"running monodromy \(\d+ loops generated, \d+ group", clean)
                @test !occursin("Group", clean) && !occursin("Order", clean)
                # Two singular endpoints of the full equations lie on the circle.
                report = diagnose(D)
                @test report.status === :recovered
                @test sum(e -> length(e.indices), report.events) == 2
                @test all(
                    e -> e.stage === :u_regeneration && e.leg == 2 &&
                        e.reason === :singular && e.action === :membership &&
                        e.outcome === :higher_dimensional, report.events
                )
                @test degrees(D) == Dict(1 => [2], 0 => [1])
                @test_throws ArgumentError nid(F; progress = output, seed = 17, max_paths = 1)
                stopped = last(readlines(IOBuffer(take!(buf))))
                @test occursin("Stopped", stopped)
                width >= 34 && @test occursin("Stopped (ArgumentError)", stopped)
            end
            io = IOBuffer()
            @test !TerminalProgress(io).live
            @test !TerminalProgress(io; color = true).color
            withenv("NO_COLOR" => "") do
                @test !TerminalProgress(io; live = true).color
            end
            mktemp() do _, err
                redirect_stderr(err) do
                    nid(F; progress = :auto)
                    nid(F; progress = false)
                end
                @test position(err) == 0
            end
        end
    end
end

module SolverProgressTests
    using Test, HomotopyContinuation

    @testset "Solver progress" begin
        @var x p
        F = System([x^2 - p], [x], [p])
        G = System([x^101 - 1], [x])
        events = NamedTuple[]
        observe(e) = push!(events, e)
        function check_run(mode)
            @test only(filter(e -> e.kind === :start, events)).mode === mode
            @test count(e -> e.kind === :finish, events) == 1
            @test last(events).kind === :finish
            @test issorted(getproperty.(events, :elapsed))
            @test isnothing(HomotopyContinuation.Progress.observer())
        end
        @testset "Standard solve with and without checkpoints" begin
            opts = (;
                start_system = :total_degree, tearing = :none, seed = 43, workers = 2,
                targets = :all, certify = :full, batch_size = 8,
            )
            store = MemoryCheckpoints()
            for checkpoints in (nothing, store, store)
                cached = checkpoints === store && !isempty(store.records)
                empty!(events)
                r = solve(G; opts..., progress = observe, checkpoints)
                check_run(:solve)
                @test last(events).regular == nregular(r) == 101
                @test last(events).certified == ndistinct_certified(certification(r))
                @test last(events).failed == nfailed(r)
                @test any(e -> e.kind === :checkpoint && e.source === :reused, events) == cached
                for stage in (:tracking, :endgame, :certification)
                    phases = filter(e -> e.kind === :batch && e.stage === stage, events)
                    counts = getproperty.(phases, :done)
                    @test issorted(counts) && first(counts) == 0 && last(counts) == 101
                    @test any(n -> 0 < n < 101, counts)
                    @test all(e -> e.eta_scope === :phase, phases)
                    @test isnothing(first(phases).eta_seconds) && last(phases).eta_seconds == 0
                    @test any(e -> !isnothing(e.eta_seconds) && e.eta_seconds > 0, phases) ==
                        (!cached || stage === :certification)
                end
            end
            empty!(events)
            S = Solver(G; start_system = :total_degree, seed = 43)
            solve(S; progress = observe)
            check_run(:solve)
            empty!(events)
            H = ParameterHomotopy(InterpretedSystem(F), [1], [2])
            solve(H, [[1.0], [-1.0]]; progress = observe)
            check_run(:solve)
            @test last(events).distinct == 2
        end

        @testset "Iterator certificates and parameter sets" begin
            # The certified boxes meet the real axis. Neither verdict is proven.
            near = System([x^2 + 1.0e-16im * x - 1], [x])
            it = solve(
                near; iterator_only = true, start_system = :total_degree, seed = 17,
                certify = :none, bitmask = BitVector([true, false])
            )
            io = IOBuffer()
            live = TerminalProgress(io; live = true, color = false, interval = 0)
            C = certify(near, it; show_progress = live)
            @test start_iterator_length(C) == 2 && npaths(C) == 1
            @test ncertified(C) == 1 && nreal_certified(C) == ncomplex_certified(C) == 0
            frames = String(take!(io))
            @test !occursin("real/complex", frames)
            panel = last(split(frames, " /  done"))
            @test occursin("Selected paths: 1", panel)
            @test occursin("# certified: 1 (0 real, 0 proven nonreal, 1 undecided)", panel)
            @test occursin("# distinct: 1 (0 real, 0 proven nonreal, 1 undecided)", panel)
            @test occursin("Phase time:", panel)

            # A summary cannot say how many pairs overlap.
            HomotopyContinuation.Progress.with(live, :certification, F, nothing; mode = :solve) do
                HomotopyContinuation.Progress.solve_stage(:certification, 3)
                CertificationSummary(3, 0, 0, 3, 0, true, 0, 0)
            end
            panel = last(split(String(take!(io)), " /  done"))
            @test occursin("# distinct (at most): 3", panel)
            @test occursin("Distinctness: not proven", panel)
            @test !occursin("# undecided pairs", panel)

            # Each parameter set produces one output row and two solutions.
            rows = solve(
                F, [[1.0], [-1.0]]; start_parameters = [1.0],
                target_parameters = [4.0, 9.0], transform_parameters = q -> [q],
                transform_result = (R, q) -> (q, nsolutions(R)), progress = live
            )
            @test rows == [(4.0, 2), (9.0, 2)]
            panel = last(split(String(take!(io)), " /  done"))
            @test occursin("Solving for 2 parameter sets", panel)
            @test occursin("# parameter sets solved: 2", panel)
            @test occursin("# solutions: 4", panel)
        end

        @testset "Discovery graph and petal" begin
            for graph in (:K4, :petal), workers in (1, 2)
                opts = (;
                    graph, seed = 3, workers, checkpoints = MemoryCheckpoints(),
                    checkpoint_interval = 0, expected = 2,
                )
                for reuse in (false, true)
                    empty!(events)
                    r = monodromy_solve(F, [1], [1]; opts..., progress = observe)
                    check_run(:monodromy)
                    snapshots = filter(e -> e.kind === :discovery, events)
                    @test issorted(getproperty.(snapshots, :paths))
                    @test first(snapshots).reused == reuse
                    @test first(snapshots).eta_scope === :target
                    @test last(snapshots).eta_seconds == 0
                    @test last(snapshots).graph === graph
                    @test last(snapshots).solutions == 2
                    @test last(events).solutions == nsolutions(r)
                    @test last(events).status === r.status
                    @test last(events).paths == r.statistics.tracked_paths
                end
            end
            empty!(events)
            r_unk = monodromy_solve(F; progress = observe, seed = 17, max_loops_no_progress = 1)
            check_run(:monodromy)
            @test last(events).status === r_unk.status === :inconclusive
            @test all(e -> isnothing(e.eta_seconds), events)
            empty!(events)
            r_rnd = monodromy_solve(F; progress = observe, seed = 17, stopping = :rounds, max_loops_no_progress = 1)
            check_run(:monodromy)
            @test last(events).status === r_rnd.status === :heuristic_stop
            @test all(e -> isnothing(e.eta_seconds), events)
            @var y
            L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
            monodromy = System([x^2 - y], [x, y])
            empty!(events)
            monodromy_solve(monodromy, [1, 1], L; progress = observe, expected = 2, seed = 17)
            check_run(:monodromy)
        end

        @testset "Output, error handling and cleanup" begin
            for (run, header, summary) in (
                    (
                        o -> solve(G; progress = o, start_system = :total_degree, seed = 43),
                        "solve  /  preparing", "# certified (distinct): 101 (101)",
                    ),
                    (
                        o -> monodromy_solve(F, [1], [1]; expected = 2, seed = 3, progress = o),
                        "monodromy  /  finding solutions", "certified solutions: 2",
                    ),
                )
                io = IOBuffer()
                run(io)
                log = String(take!(io))
                @test !occursin('\e', log) && !occursin('\r', log)
                @test occursin(header, first(eachline(IOBuffer(log))))
                @test occursin(summary, last(readlines(IOBuffer(log))))
                live = TerminalProgress(IOContext(io, :displaysize => (9, 39)); live = true, color = false, interval = 0)
                run(live)
                raw = String(take!(io))
                @test occursin("\e[1A", raw) && !occursin("\e[0m", raw)
                clean = replace(raw, r"\e\[[0-9;]*[AKm]|\r" => "")
                @test all(s -> textwidth(s) < 39, split(clean, '\n'))
                @test_throws ArgumentError run(:bad)
                mktemp() do _, err
                    redirect_stderr(err) do
                        run(false)
                        run(:auto)
                    end
                    @test position(err) == 0
                end
            end
            empty!(events)
            @test_throws ArgumentError solve(G; workers = 0, progress = observe)
            @test last(events).kind === :stopped
            @test isnothing(HomotopyContinuation.Progress.observer())
            io = IOBuffer()
            @test_throws ArgumentError monodromy_solve(G; progress = io)
            @test occursin("Stopped (ArgumentError)", String(take!(io)))
            @test isnothing(HomotopyContinuation.Progress.observer())
        end
    end
end
