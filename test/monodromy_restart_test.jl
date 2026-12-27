using HomotopyContinuation, Test

@testset "Monodromy restart" begin
    @var x p
    F = System([x^5 - p], [x], [p])
    for graph in (:K4, :petal), workers in (1, 2)
        mktempdir() do dir
            opts = (;
                graph, seed = 3, max_loops_no_progress = 3, workers,
                checkpoint_interval = 0,
            )
            paused = monodromy_solve(
                F, [1], [1]; opts..., checkpoints = dir,
                stop_callback = (_, _, s) -> s.tracked_paths >= 5
            )
            @test paused.status == :callback_stop
            @test length(readdir(dir)) in 1:2
            start_count = Ref(-1)
            resumed = monodromy_solve(
                F, [1], [1]; opts..., checkpoints = DirectoryCheckpoints(dir),
                stop_callback = (_, _, s) -> begin
                    start_count[] == -1 && (start_count[] = s.tracked_paths)
                    false
                end
            )
            # Finalization can track additional paths back to the requested fiber.
            @test 5 <= start_count[] <= paused.statistics.tracked_paths
            @test nsolutions(resumed) == 5
            @test length(readdir(dir)) == 2
            if workers == 1
                direct = monodromy_solve(F, [1], [1]; opts...)
                @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
                @test solutions(resumed) == solutions(direct)
            end
            # One old slot remains if the most recent write is lost.
            records = [
                (
                    path, HomotopyContinuation.Checkpoints._read_snapshot(
                        DirectoryCheckpoints(dir),
                        splitext(basename(path))[1]
                    ),
                ) for path in readdir(dir; join = true)
            ]
            newest = argmax(pair -> HomotopyContinuation.Checkpoints.Serialization.deserialize(IOBuffer(pair[2].payload)).generation, records)
            write(newest[1], UInt8[0])
            observe = (_, _, s) -> (start_count[] = s.tracked_paths; true)
            monodromy_solve(
                F, [1], [1]; opts..., checkpoints = DirectoryCheckpoints(dir),
                stop_callback = observe
            )
            saved = start_count[]
            monodromy_solve(
                F, [1], [1]; opts..., checkpoints = DirectoryCheckpoints(dir),
                checkpoint_revision = 2, stop_callback = observe
            )
            cold = start_count[]
            monodromy_solve(F, [1], [1]; opts..., stop_callback = observe)
            @test saved > cold
            @test cold == start_count[]
        end
    end
end

@testset "Two petal loops share one fiber" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    # A nonreal parameter avoids an extra transport to and from a generic fiber.
    base = ComplexF64[2im]
    starts = [[1 + im], [-1 - im]]
    store = MemoryCheckpoints()
    opts = (;
        graph = :petal, seed = 3, workers = 2, record_permutations = true,
        checkpoints = store, max_loops_no_progress = 1,
    )
    # Take a single-loop checkpoint with a complete permutation. Reproduce the
    # scheduling decision under the lock without depending on thread timing.
    paused = monodromy_solve(
        F, starts, base; opts...,
        stop_callback = (_, _, s) -> s.tracked_paths >= 6
    )
    @test paused.status == :callback_stop
    key = only(keys(store.records))
    entry = HomotopyContinuation.Checkpoints._read_rolling(store, key)
    saved = entry.value
    petals = HomotopyContinuation.Monodromy._saved_petals(saved)
    first_loop = only(petals)
    @test first_loop.next_oid == 3 && first_loop.n_ok == 2
    # A legacy checkpoint with an unsafe phase twist must not override
    # the current system's parameter degree check.
    unsafe = (;
        saved..., graph = (; saved.graph..., homogeneous_p = true),
        petal = HomotopyContinuation.Monodromy._make_petal(1, base, MonodromyOptions(; opts...), copy(saved.rng), true, 0),
    )
    HomotopyContinuation.Checkpoints._write_snapshot(store, key, (; entry.generation, value = unsafe))
    cold = monodromy_solve(F, starts, base; opts..., stop_callback = (_, _, _) -> true)
    @test cold.statistics.tracked_paths == 0

    next_loop(n, initial) = HomotopyContinuation.Monodromy._next_petal!(
        petals, n, initial,
        base, MonodromyOptions(; opts...), saved.rng, false
    )
    @test isnothing(next_loop(2, 1)) # no work in flight
    first_loop.inflight = 1
    @test isnothing(next_loop(2, 2)) # no growth
    @test next_loop(3, 1) === first_loop # an unassigned orbit takes priority
    second = next_loop(2, 1)
    @test second.id == 2 && second.next_oid == 1
    @test second.legs != first_loop.legs
    @test next_loop(2, 1) === second
    second.next_oid = 3
    @test isnothing(next_loop(2, 1)) && length(petals) == 2
    second.next_oid = 1

    # Model a round that discovered the second orbit in the first loop.
    # The second loop must visit both starts and preserve the first permutation.
    graph = (; saved.graph..., round_start_best_orbits = 1)
    only(saved.nodes).pool.discovered_via[2] = first_loop.id
    state = (; graph, saved.nodes, petals, saved.stats, saved.rng, saved.trace_rng, saved.workers)
    @test !HomotopyContinuation.Monodromy._valid_discovery(state)
    first_loop.inflight = 0
    second.next_oid = 4
    @test !HomotopyContinuation.Monodromy._valid_discovery(state)
    second.next_oid = 1
    @test HomotopyContinuation.Monodromy._valid_discovery(state)
    HomotopyContinuation.Checkpoints._write_snapshot(store, key, (; entry.generation, value = state))
    resumed = monodromy_solve(F, starts, base; opts...)
    @test resumed.status == :heuristic_stop
    @test resumed.statistics.tracked_paths == 12
    @test resumed.statistics.completed_cycles == 2
    @test resumed.statistics.stagnant_cycles == 1
    @test nsolutions(resumed) == ndistinct_certified(certification(resumed)) == 2
    perms = collect.(eachcol(permutations(resumed; reduced = false)))
    @test length(perms) == 2 && all(isperm, perms)
    @test first(perms) == first_loop.perm
    latest = argmax(r -> r.generation, [HomotopyContinuation.Checkpoints._read_rolling(store, k) for k in keys(store.records)])
    @test all(p -> p.next_oid == 3 && p.inflight == 0, latest.value.petals)
    # A saturated checkpoint is replayed without counting a cycle twice.
    replay = monodromy_solve(F, starts, base; opts...)
    @test replay.statistics.tracked_paths == 12
    @test replay.statistics.completed_cycles == 2
    @test collect.(eachcol(permutations(replay; reduced = false))) == perms
end

@testset "Petal loops finish short batches" begin
    @var x p
    chunk = HomotopyContinuation.HCCore.BATCH_CHUNK
    for n in (1, 2, 4, 7, 8, chunk - 1, chunk, chunk + 1, 2chunk + 3)
        # All roots are already present. A short loop away from zero gives the
        # identity permutation, so a missing or repeated start is detectable.
        F = System([x^n - p], [x], [p])
        starts = [[cis((π / 2 + 2π * k) / n)] for k in 0:(n - 1)]
        result = monodromy_solve(
            F, starts, [im]; graph = :petal, workers = 8,
            seed = 41, tearing = :none, max_loops_no_progress = 1,
            parameter_sampler = (rng, q) -> (1 + 0.05 * rand(rng)) .* q,
            record_permutations = true
        )
        @test result.status == :heuristic_stop
        @test result.statistics.completed_cycles == 1
        @test result.statistics.tracked_paths == 3n
        @test result.statistics.tracking_failures == 0
        @test permutations(result; reduced = false) == reshape(1:n, n, 1)
    end
end

@testset "Petal discovery from one start" begin
    @var x p
    F = System([x^13 - p], [x], [p])
    start = ComplexF64[cis(π / 26)]
    base = ComplexF64[im]
    for seed in (1, 3, 5)
        store = MemoryCheckpoints()
        opts = (;
            graph = :petal, workers = 4, seed, expected = 13, checkpoints = store,
            record_permutations = true, max_loops_no_progress = 50,
        )
        paused = monodromy_solve(
            F, start, base; opts...,
            stop_callback = (_, _, s) -> s.tracked_paths >= 15
        )
        # A worker may reach the target while other workers finish their batches.
        @test paused.status in (:complete, :callback_stop)
        initial = Ref(-1)
        result = monodromy_solve(
            F, start, base; opts...,
            stop_callback = (_, _, s) -> begin
                initial[] < 0 && (initial[] = s.tracked_paths)
                false
            end
        )
        if paused.status === :callback_stop
            @test initial[] == paused.statistics.tracked_paths
        end
        @test is_complete(result)
        @test nsolutions(result) == ndistinct_certified(certification(result)) == 13
        @test distinctness_proven(certification(result))
        @test all(v -> abs(only(v)^13 - im) < 1.0e-9, solutions(result))
    end
end

@testset "Restart a witness partition" begin
    @var x y
    F = System([x^3 - x - y], [x, y])
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
    W = [ComplexF64[t, 0] for t in (0, -1, 1)]
    for certified_tracking in (false, true)
        store = MemoryCheckpoints()
        opts = (; workers = 1, checkpoints = store, seed = 3, certified_tracking)
        initial = monodromy_decompose!(F, copy.(W), L; opts..., max_loops_no_progress = 1)
        full = monodromy_decompose!(F, copy.(W), L; opts...)
        @test full.loops >= initial.loops
        @test full.components == [[1, 2, 3]]
        snapshot = copy(store.records)
        again = monodromy_decompose!(F, copy.(W), L; opts...)
        @test isequal(full, again)
        @test snapshot == store.records
        # Bounded storage: trace samples + 2 rolling loop slots (+ optional tilted orientation)
        @test length(snapshot) <= (certified_tracking ? 3 : 4)
    end
end

@testset "Certified loop records" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    starts = [[1], [-1]]
    loops = [[1, im, -1, -im, 1], [1, 2, 1]]
    store = MemoryCheckpoints()
    G = certify_monodromy_group(F, starts, loops; checkpoints = store, workers = 1)
    @test group_order(G) == 2
    @test length(store.records) == 2
    records = copy(store.records)
    G2 = certify_monodromy_group(F, starts, reverse(loops); checkpoints = store, workers = 2)
    @test group_order(G2) == 2
    @test store.records == records
    bad = certify_monodromy_group(F, starts, [[1, 0, 1]]; checkpoints = store, max_steps = 32)
    @test !bad.certified
    @test length(store.records) == 2
end
