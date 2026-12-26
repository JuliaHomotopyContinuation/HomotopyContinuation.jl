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
        @test CertifiedPathTracking.boxes_disjoint(run.boxes...)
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
    data = HomotopyContinuationCore.Checkpoints.read_checkpoint(store, key)
    batch = HomotopyContinuationCore.Certification.Serialization.deserialize(IOBuffer(data[33:end]))
    reverse!(batch.results)
    bytes = HomotopyContinuationCore.Checkpoints._checkpoint_bytes(batch)
    HomotopyContinuationCore.Checkpoints.write_checkpoint!(store, key, vcat(HomotopyContinuationCore.Checkpoints._checkpoint_digest(key, bytes), bytes))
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
