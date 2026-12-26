module SolveCheckpointTests
using HomotopyContinuationCore, Test

# Simulate a process stop immediately after publication of a complete batch.
mutable struct StopAfterWrite <: CheckpointStore
    directory::DirectoryCheckpoints
    saved::Vector{String}
    stop::Int
end
struct TestStop <: Exception end
HomotopyContinuationCore.Checkpoints.read_checkpoint(s::StopAfterWrite, key::String) = HomotopyContinuationCore.Checkpoints.read_checkpoint(s.directory, key)
function HomotopyContinuationCore.Checkpoints.write_checkpoint!(s::StopAfterWrite, key::String, bytes::Vector{UInt8})
    HomotopyContinuationCore.Checkpoints.write_checkpoint!(s.directory, key, bytes)
    push!(s.saved, key)
    return length(s.saved) == s.stop && throw(TestStop())
end

@testset "Restart first pass and endgames" begin
    @var x y
    F = System([x^19 - 1], [x])
    opts = (;
        tearing = :none, seed = 43, workers = 2,
        targets = :all, certify = :full, batch_size = 8,
    )
    @test_throws ArgumentError solve(F, TotalDegree(); opts..., batch_size = 0)
    mktempdir() do dir
        # Three tracking batches. The second stop is during the endgames.
        first = StopAfterWrite(DirectoryCheckpoints(dir), String[], 2)
        @test_throws TestStop solve(F, TotalDegree(); opts..., checkpoints = first)
        second = StopAfterWrite(DirectoryCheckpoints(dir), String[], 2)
        @test_throws TestStop solve(F, TotalDegree(); opts..., checkpoints = second)
        last = StopAfterWrite(DirectoryCheckpoints(dir), String[], 3)
        R = solve(F, TotalDegree(); opts..., checkpoints = last)
        @test length(last.saved) == 2
        @test length(unique([first.saved; second.saved; last.saved])) == 6
        @test ndistinct_certified(R.certification) == 19
        @test distinctness_proven(R.certification)
        @test all(i -> R.records[i].start == i && abs(R.records[i].x[1]^19 - 1) < 1.0e-10, 1:19)
        saved = copy(last.saved)
        again = solve(F, TotalDegree(); opts..., checkpoints = last)
        @test last.saved == saved
        @test solutions(again) == solutions(R)
        # Discard one damaged endgame without repeating its neighbors.
        HomotopyContinuationCore.Checkpoints.write_checkpoint!(last.directory, saved[1], UInt8[0])
        repair = StopAfterWrite(DirectoryCheckpoints(dir), String[], 2)
        @test nregular(solve(F, TotalDegree(); opts..., checkpoints = repair)) == 19
        @test repair.saved == saved[1:1]
        @test_throws TestStop solve(F, TotalDegree(); opts..., checkpoints = repair, checkpoint_revision = 2)
    end
    let G = System([x^5 + y - 1, y^4 + x - 1], [x, y])
        store = MemoryCheckpoints()
        R = solve(G, MultiHomogeneous(); opts..., checkpoints = store)
        @test ndistinct_certified(R.certification) == 20
        @test length(store.records) == 6
        snapshot = copy(store.records)
        again = solve(G, MultiHomogeneous(); opts..., checkpoints = store)
        @test snapshot == store.records
        @test solutions(again) == solutions(R)
    end
    # Paths in different batches land at the same singular endpoint.
    singular = System([(x - 1)^2], [x])
    store = MemoryCheckpoints()
    for _ in 1:2
        R = solve(singular, TotalDegree(); opts..., checkpoints = store, batch_size = 1)
        @test nsingular(R; counting_multiplicities = true) == 2
        @test only(R.clusters).multiplicity == 2
        @test sort(only(R.clusters).members) == [1, 2]
    end
end
end
