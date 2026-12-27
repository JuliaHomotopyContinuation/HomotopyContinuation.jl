using HomotopyContinuation, Test

struct InterruptedCheckpointWrite end
function HomotopyContinuation.Checkpoints.Serialization.serialize(
        s::HomotopyContinuation.Checkpoints.Serialization.AbstractSerializer,
        ::InterruptedCheckpointWrite
    )
    write(s.io, UInt8[1, 2, 3])
    throw(InterruptException())
end

@testset "Directory checkpoint streams" begin
    @test_throws ArgumentError DirectoryCheckpoints("")
    @test_throws ArgumentError DirectoryCheckpoints("   ")
    mktempdir() do dir
        path = joinpath(dir, "run")
        # A large stage handle must still refer to the original snapshot after
        # a refresh, and local changes must never modify the file.
        a = fill(UInt8(7), 128 * 1024)
        first = checkpoint!(_ -> a, path, :large, 1; validate = (x, _) -> x == a)
        again = checkpoint!(identity, path, :large, 1; validate = (x, _) -> x == a)
        @test again.source == :reused
        again.payload[end] ⊻= 0x01
        @test_throws ArgumentError checkpoint_value(again)
        @test checkpoint_value(first) == a
        replacement = checkpoint!(
            _ -> reverse(a) .+ 0x01, path, :large, 1;
            refresh = true, validate = (x, _) -> all(==(8), x)
        )
        @test checkpoint_value(first) == a
        @test all(==(8), checkpoint_value(replacement))
        @test_throws InterruptException checkpoint!(
            _ -> InterruptedCheckpointWrite(),
            path, :large, 1; refresh = true, validate = (_, _) -> true
        )
        @test readdir(path) == [first.key * ".hc"]
        @test checkpoint!(
            identity, path, :large, 1;
            validate = (x, _) -> all(==(8), x)
        ).id == replacement.id

        # A rolling write must not allocate the encoded record in memory.
        # Warm the writer and reader before measuring allocations.
        valid = v -> !isempty(v)
        log, _ = HomotopyContinuation.Checkpoints.open_rolling(path, :test_stream, 1, valid)
        v = fill(UInt8(42), 8 * 1024 * 1024)
        HomotopyContinuation.Checkpoints.save_rolling!(log, v, valid)
        key = HomotopyContinuation.Checkpoints.content_hash((log.key, 1))
        @test HomotopyContinuation.Checkpoints._read_rolling(log.store, key).value == v
        @test (@allocated HomotopyContinuation.Checkpoints.save_rolling!(log, v, valid)) < length(v) ÷ 2
        @test (@allocated HomotopyContinuation.Checkpoints._read_rolling(log.store, key)) < 2 * length(v)
        # Check compatibility with the earlier checksum and payload format.
        bytes = HomotopyContinuation.Checkpoints._checkpoint_bytes((; generation = 1, value = v))
        @test HomotopyContinuation.Checkpoints.read_checkpoint(log.store, key) == vcat(HomotopyContinuation.Checkpoints._checkpoint_digest(key, bytes), bytes)
        older = HomotopyContinuation.Checkpoints._checkpoint_bytes((; generation = 3, value = UInt8[7]))
        HomotopyContinuation.Checkpoints.write_checkpoint!(log.store, key, vcat(HomotopyContinuation.Checkpoints._checkpoint_digest(key, older), older))
        resumed, value = HomotopyContinuation.Checkpoints.open_rolling(path, :test_stream, 1, valid)
        @test resumed.generation == 3 && value == UInt8[7]
        # Never pass corrupted bytes to Julia's deserializer.
        write(joinpath(path, key * ".hc"), fill(0xff, 4096))
        fallback, value = HomotopyContinuation.Checkpoints.open_rolling(path, :test_stream, 1, valid)
        @test fallback.generation == 2 && value == v
    end
end

@testset "Stage checkpoints" begin
    mktempdir() do dir
        for store in (MemoryCheckpoints(), DirectoryCheckpoints(dir))
            fail(args...) = error("unexpected computation")
            data = [1, 2]
            first_stage = checkpoint!(identity, store, :input, data; validate = isequal)
            @test first_stage.source == :computed
            data[1] = 4
            checkpoint_value(first_stage)[2] = 5
            @test checkpoint_value(first_stage) == [1, 2]
            again = checkpoint!(fail, store, :input, [1, 2]; validate = isequal)
            @test again.source == :reused
            @test again.id == first_stage.id
            @test checkpoint!(identity, store, :input, data; validate = isequal).id != again.id
            @test checkpoint!(
                identity, store, :input, [1, 2]; revision = 2,
                validate = isequal
            ).id != again.id

            # Neither an interruption nor a failed validation may replace a good result.
            @test_throws ErrorException checkpoint!(
                fail, store, :input, [1, 2];
                validate = isequal, refresh = true
            )
            @test_throws CheckpointRejected checkpoint!(
                empty!, store, :input, [1, 2];
                validate = isequal, refresh = true
            )
            @test checkpoint!(fail, store, :input, [1, 2]; validate = isequal).id == again.id

            # A different valid output for the same key changes the dependent stage.
            root = checkpoint!(sqrt, store, :root, 4; validate = (x, y) -> x^2 == y)
            function combine(a, b)
                checkpoint!(
                    store, :combine, 1; parents = (a, b),
                    validate = (v, i, xs, y) -> v == xs[i] + y
                ) do i, xs, y
                    xs[i] + y
                end
            end
            old = combine(again, root)
            @test combine(again, root).source == :reused
            alt = checkpoint!(
                x -> -sqrt(x), store, :root, 4;
                validate = (x, y) -> x < 0 && x^2 == y
            )
            @test alt.source == :repaired
            @test alt.key == root.key && alt.id != root.id
            new = combine(again, alt)
            @test new.key != old.key && new.source == :computed
            @test checkpoint_value(new) == -1

            # A valid record stored under the wrong key must fail the checksum.
            HomotopyContinuation.Checkpoints.write_checkpoint!(store, root.key, HomotopyContinuation.Checkpoints.read_checkpoint(store, old.key))
            fixed = checkpoint!(sqrt, store, :root, 4; validate = (x, y) -> x^2 == y)
            @test fixed.source == :repaired && fixed.id == root.id
            again.payload[1] ⊻= 0x01
            @test_throws ArgumentError checkpoint_value(again)
            @test_throws ArgumentError combine(again, root)
        end
    end
end

@testset "Certified restart at a u-regeneration waypoint" begin
    @var x u t a b c
    F = System(
        [(1 - t) * (u^2 - 1) + im * t * (x^2 - 4), a * x + b * u - c],
        [x, u], [t, a, b, c]
    )
    starts = [[0, 1], [0, -1]]
    path = [[0, 1, 0, 0], [0, 1, 1, 1 // 4], [1, 1, 1, 1 // 4], [1, 0, 1, 0]]
    mktempdir() do dir
        track(points; kwargs...) = checkpointed_certify_paths(
            DirectoryCheckpoints(dir), F, starts, points; batch_size = 1, kwargs...
        )
        prefix = track(path[1:3]; workers = 1)
        @test length(prefix.history) == 4
        run = track(path; workers = 2)
        @test all(h -> h.source == :reused, run.history[1:4])
        @test all(h -> h.source == :computed, run.history[5:6])
        @test sort([real(b.center[1]) for b in run.boxes]) ≈ [-2, 2]
        @test HomotopyContinuation.CertifiedPathTracking.boxes_disjoint(run.boxes...)
        @test all(h -> h.source == :reused, track(path).history)

        # Lose one batch of the middle leg. Only its descendants must run again.
        write(joinpath(dir, run.history[3].key * ".hc"), UInt8[0])
        repaired = track(path)
        @test [h.source for h in repaired.history] ==
            [:reused, :reused, :repaired, :reused, :refreshed, :reused]
        @test [b.center for b in repaired.boxes] == [b.center for b in run.boxes]
        replay = track(path; restart_from = 2)
        @test [h.source for h in replay.history] ==
            [:reused, :reused, :refreshed, :refreshed, :refreshed, :refreshed]
        @test_throws ArgumentError track(path; restart_from = 4)
        @test_throws ArgumentError track(path; leg_options = Dict(0 => (max_steps = 1,)))
        more = track(path; leg_options = Dict(2 => (max_precision = 2048,)))
        @test [h.source for h in more.history] ==
            [:reused, :reused, :computed, :computed, :refreshed, :refreshed]
        @test all(h -> h.source != :reused, track(path; revision = 2).history)
        @test all(h -> h.source == :reused, track(path).history)
    end
end

@testset "A failed path blocks later legs" begin
    @var z p
    G = System([z^2 - p], [z], [p])
    store = MemoryCheckpoints()
    track_roots(points; starts = [[1], [-1]]) = checkpointed_certify_paths(
        store, G, starts, points; max_precision = 128, max_steps = 64
    )
    @test_throws ArgumentError track_roots([1, 4]; starts = [[1], [1]])
    @test isempty(store.records)
    err = try
        track_roots([1, 4, 0, 1])
    catch e
        e
    end
    @test err isa CheckpointRejected
    @test err.value.leg == 2 && err.value.indices == 1:2
    @test all(r -> !r.certified, err.value.results)
    @test length(store.records) == 1
    retry = track_roots([1, 4, 9])
    @test [h.source for h in retry.history] == [:reused, :computed]
    @test [real(b.center[1]) for b in retry.boxes] ≈ [3, -3]

    # A well-formed record with a valid digest can still be mathematically wrong.
    # Swap the order of the certified paths. Their starts no longer match the anchors.
    key = last(retry.history).key
    data = HomotopyContinuation.Checkpoints.read_checkpoint(store, key)
    batch = HomotopyContinuation.Checkpoints.Serialization.deserialize(IOBuffer(data[33:end]))
    reverse!(batch.results)
    bytes = HomotopyContinuation.Checkpoints._checkpoint_bytes(batch)
    HomotopyContinuation.Checkpoints.write_checkpoint!(store, key, vcat(HomotopyContinuation.Checkpoints._checkpoint_digest(key, bytes), bytes))
    fixed = track_roots([1, 4, 9])
    @test [h.source for h in fixed.history] == [:reused, :repaired]
    @test [real(b.center[1]) for b in fixed.boxes] ≈ [3, -3]

    # The same starting fiber and waypoints can belong to a different system.
    H = System([z^2 - 2p + 1], [z], [p])
    changed = checkpointed_certify_paths(
        store, H, [[1], [-1]], [1, 4, 9];
        max_precision = 128, max_steps = 64
    )
    @test all(h -> h.source != :reused, changed.history)
    @test [real(b.center[1]) for b in changed.boxes] ≈ [sqrt(17), -sqrt(17)]
end

@testset "Restart from an arbitrary-precision root box" begin
    @var x p
    # The two roots at p = 1 are separated by only 2 sqrt(10^-87).
    c = 1 // big(3) - 1 // big(10)^87
    F = System([x^2 + p * c - 1 // big(3)], [x], [p])
    starts = [[sqrt(1 / 3)]]
    mktempdir() do dir
        arrive = checkpointed_certify_paths(DirectoryCheckpoints(dir), F, starts, [0, 1])
        box = only(arrive.boxes)
        @test box.center_arb !== nothing
        @test precision(only(box.center_arb)) >= 256
        @test abs(real(only(box.center)) - sqrt(1.0e-87)) <= only(box.radius)
        back = checkpointed_certify_paths(DirectoryCheckpoints(dir), F, starts, [0, 1, 0])
        @test [h.source for h in back.history] == [:reused, :computed]
        @test real(only(only(back.boxes).center)) ≈ sqrt(1 / 3)
    end
end
