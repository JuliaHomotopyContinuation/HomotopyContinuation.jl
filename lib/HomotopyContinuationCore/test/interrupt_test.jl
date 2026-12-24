@testset "Interrupt recovery" begin
    @var x p
    F = System([x^32 - 1], [x])
    function stopat(stage, threshold)
        fired = Threads.Atomic{Bool}(false)
        e -> begin
            if e.kind === :batch && e.stage === stage && e.done >= threshold &&
                    !Threads.atomic_xchg!(fired, true)
                throw(InterruptException())
            end
        end
    end
    for workers in (1, 4)
        opts = (;
            workers, seed = 43, tearing = :none,
            certify = :full, endgame = nothing,
        )
        R = solve(F, TotalDegree(); opts..., progress = stopat(:tracking, 3), catch_interrupt = true)
        @test R.stopped && !is_complete(R)
        @test 3 <= nregular(R) <= 32
        @test ndistinct_certified(R.certification) == nregular(R)
        @test all(i -> R.records[i].start == i, eachindex(R.records))
        @test all(x -> abs(only(x)^32 - 1) < 1.0e-8, solutions(R))
        @test all(r -> is_success(r) || r.status === :interrupted, R.records)
        store = MemoryCheckpoints()
        R = solve(
            F, TotalDegree(); opts..., checkpoints = store, batch_size = 8, endgame = :auto,
            progress = stopat(:endgame, 8), catch_interrupt = true
        )
        @test R.stopped && !is_complete(R)
        @test nregular(R) == ndistinct_certified(R.certification) == 8
        @test count(r -> r.status === :interrupted, R.records) == 24
        reused = Ref(0)
        watch(e) = (e.kind === :checkpoint && e.source === :reused && (reused[] += 1); nothing)
        resumed = solve(
            F, TotalDegree(); opts..., checkpoints = store, batch_size = 8, endgame = :auto,
            catch_interrupt = true, progress = watch
        )
        @test reused[] == 5
        @test is_complete(resumed) && !resumed.stopped
        @test ndistinct_certified(resumed.certification) == 32
        @test_throws InterruptException solve(F, TotalDegree(); opts..., catch_interrupt = false, progress = stopat(:tracking, 3))
    end
    @test_throws ErrorException solve(F, TotalDegree(); catch_interrupt = true, stop_early_cb = r -> error("user error"))
    @test_throws InterruptException solve(F, TotalDegree(); catch_interrupt = false, stop_early_cb = r -> throw(InterruptException()))
    R = solve(F, TotalDegree(); catch_interrupt = true, stop_early_cb = r -> throw(InterruptException()))
    @test R.stopped && !is_complete(R) && nregular(R) == 1
    @test !HomotopyContinuationCore._only_interrupt(CompositeException(Any[InterruptException(), ErrorException("test")]))
    A = System([x^7 - p], [x], [p])
    starts = [ComplexF64[cispi(2k / 7)] for k in 0:6]
    H = ParameterHomotopy(InterpretedSystem(A), [1.0], [2.0])
    S = Solver(H; workers = 4, endgame = nothing, certify = :full)
    # Before the endgame, completed first-pass paths only reach the boundary.
    boundary = solve(H, starts; workers = 4, progress = stopat(:tracking, 2), catch_interrupt = true)
    @test boundary.stopped && isempty(solutions(boundary))
    for (G, kwargs) in ((H, (; workers = 4, endgame = nothing)), (S, (;)))
        R = solve(G, starts; kwargs..., progress = stopat(:tracking, 2), catch_interrupt = true)
        @test R.stopped && !is_complete(R)
        @test nregular(R) >= 2
        @test all(x -> abs(only(x)^7 - 2) < 1.0e-8, solutions(R))
    end
    @test nregular(solve(S, starts)) == 7
    seen = Int[]
    targets = solve(
        A, starts; start_parameters = [1.0], target_parameters = 2:4,
        workers = 4, catch_interrupt = true, transform_parameters = q -> begin
            push!(seen, q)
            q == 3 && throw(InterruptException())
            [Float64(q)]
        end
    )
    @test seen == [2, 3]
    @test only(targets)[2] == 2 && nregular(only(targets)[1]) == 7
    # The first of two normalization stages reaches an intermediate fiber.
    far = ParameterHomotopy(InterpretedSystem(A), [1.0], [1.0e9])
    R = solve(
        far, starts; workers = 4, endgame = nothing, catch_interrupt = true,
        progress = stopat(:tracking, 1)
    )
    @test R.stopped && !is_complete(R) && isempty(solutions(R))
end
