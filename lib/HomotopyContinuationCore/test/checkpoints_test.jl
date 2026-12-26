using HomotopyContinuationCore, Test

struct InterruptedCheckpointWrite end
function HomotopyContinuationCore.Certification.Serialization.serialize(
        s::HomotopyContinuationCore.Certification.Serialization.AbstractSerializer,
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
        log, _ = HomotopyContinuationCore.Checkpoints._open_rolling(path, :test_stream, 1, valid)
        v = fill(UInt8(42), 8 * 1024 * 1024)
        HomotopyContinuationCore.Checkpoints._save_rolling!(log, v, valid)
        key = HomotopyContinuationCore.Checkpoints._checkpoint_hash((log.key, 1))
        @test HomotopyContinuationCore.Checkpoints._read_rolling(log.store, key).value == v
        @test (@allocated HomotopyContinuationCore.Checkpoints._save_rolling!(log, v, valid)) < length(v) ÷ 2
        @test (@allocated HomotopyContinuationCore.Checkpoints._read_rolling(log.store, key)) < 2 * length(v)
        # Check compatibility with the earlier checksum and payload format.
        bytes = HomotopyContinuationCore.Checkpoints._checkpoint_bytes((; generation = 1, value = v))
        @test HomotopyContinuationCore.Checkpoints.read_checkpoint(log.store, key) == vcat(HomotopyContinuationCore.Checkpoints._checkpoint_digest(key, bytes), bytes)
        older = HomotopyContinuationCore.Checkpoints._checkpoint_bytes((; generation = 3, value = UInt8[7]))
        HomotopyContinuationCore.Checkpoints.write_checkpoint!(log.store, key, vcat(HomotopyContinuationCore.Checkpoints._checkpoint_digest(key, older), older))
        resumed, value = HomotopyContinuationCore.Checkpoints._open_rolling(path, :test_stream, 1, valid)
        @test resumed.generation == 3 && value == UInt8[7]
        # Never pass corrupted bytes to Julia's deserializer.
        write(joinpath(path, key * ".hc"), fill(0xff, 4096))
        fallback, value = HomotopyContinuationCore.Checkpoints._open_rolling(path, :test_stream, 1, valid)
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
            HomotopyContinuationCore.Checkpoints.write_checkpoint!(store, root.key, HomotopyContinuationCore.Checkpoints.read_checkpoint(store, old.key))
            fixed = checkpoint!(sqrt, store, :root, 4; validate = (x, y) -> x^2 == y)
            @test fixed.source == :repaired && fixed.id == root.id
            again.payload[1] ⊻= 0x01
            @test_throws ArgumentError checkpoint_value(again)
            @test_throws ArgumentError combine(again, root)
        end
    end
end
