module RetryTests

using Test, HomotopyContinuation
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Combined retry for a quiver slice" begin
    plan = HomotopyContinuation.NumericalAlgebraicGeometry._slice_retry_plan
    for status in (:unresolved, :unconfirmed_infinity)
        action, scale, eg = plan([status, :inconsistent_cycle], false, :auto)
        @test action === :unscaled_cauchy
        @test scale === :none
        @test eg.method === :cauchy && eg.confirm === :all
        @test plan([status], false, :auto) == (:unscaled_solve, :none, :auto)
    end
    @test first(plan([:inconsistent_cycle], false, :auto)) === :cauchy_endgame
end

@testset "Automatic recovery of a certified leg" begin
    @var x p
    F = System([x^2 - p], [x], [p])
    st = MemoryCheckpoints()
    track(; kwargs...) = checkpointed_certify_paths(
        st, F, [[1], [-1]], [1, 4, 9];
        leg_options = Dict(1 => (initial_step = 1.0e-12, max_steps = 12)), kwargs...
    )
    err = try
        track(; retry = false)
    catch e
        e
    end
    @test err isa CheckpointRejected
    @test err.value.reason === :step_limit
    @test diagnose(err).status === :blocked
    @test only(diagnose(err).events).leg == 1
    @test occursin("leg 1, path 1", sprint(showerror, err))
    @test isempty(st.records)
    run = track()
    @test [only(b.center) for b in run.boxes] ≈ [3, -3]
    report = diagnose(run)
    @test report.status === :recovered
    @test [only(e.indices) for e in report.events] == [1, 2]
    @test all(e -> e.reason === :step_limit && e.outcome === :certified, report.events)
    @test all(t -> t.options.max_steps == 12 && !t.previous.certified, run.history[1].retries)
    @test isempty(run.history[2].retries)
    again = track()
    @test all(h -> h.source === :reused, again.history)
    @test diagnose(again).events == report.events
    st.records[run.history[1].key][end] ⊻= 0x01
    fixed = track()
    @test first(diagnose(fixed).events).reason === :invalid_checkpoint
    @test last(fixed.history).source === :refreshed

    # A path that already passed must not be repeated. Exhaustion of the
    # retry budget must block the next leg and leave the store unchanged.
    G = System([(x - 10) * (x^2 - p)], [x], [p])
    store = MemoryCheckpoints()
    failed = try
        checkpointed_certify_paths(store, G, [[10], [1], [-1]], [1, 9, 16]; max_steps = 4)
    catch e
        e
    end
    @test failed isa CheckpointRejected
    @test failed.value.index == 2 && failed.value.leg == 1
    @test [r.index for r in failed.value.retries] == [2, 3]
    @test diagnose(failed).status === :blocked
    @test isempty(store.records)
end

@testset "Numerical recovery and evidence" begin
    @var x
    F = System([x^2 - 1], [x])
    W = witness_set(F; dim = 0)
    @test diagnose(nid(F)).status === :ok
    left = witness_set(F, W.slice, [W.points[1]])
    right = witness_set(F, W.slice, [W.points[2]])
    @test HomotopyContinuation.NumericalAlgebraicGeometry._retains_witnesses(left, W)
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._retains_witnesses(left, right)
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._retains_witnesses(W, left)

    D = nid(example(:svw); seed = 17)
    info = diagnose(D)
    @test info.status === :recovered
    @test any(e -> e.outcome === :higher_dimensional, info.events)
    @test all(e -> e.report !== nothing, info.events)
    @test sort(degree.(components(D, 1))) == [1, 1, 1, 3]
    for e in info.events
        if e.action === :square_system && e.outcome === :trace_passed
            t = D.reports[e.report].result.retry
            @test all(t.second.verified) && !all(t.first.verified)
        end
    end
    direct = nid(example(:svw); seed = 17, retry = false)
    @test all(e -> e.action ∉ (:square_system, :new_loops, :thorough_solve), diagnose(direct).events)
    @test occursin("recovered", sprint(show, MIME"text/plain"(), info))
end

@testset "Cut next to a retained component with a common factor" begin
    # Some paths of the cut end on the retained component, where the equations are singular.
    @var x y z w
    for seed in 1:3
        D = nid(
            System([x * z, x * w], [x, y, z, w]); method = :u_regeneration,
            projective = false, seed, progress = false
        )
        @test sort([(dim(W), degree(W)) for W in components(D)]) == [(2, 1), (3, 1)]
        D = nid(
            System([x * z, x * w, y * z, y * w], [x, y, z, w]); method = :u_regeneration,
            projective = false, seed, progress = false
        )
        @test [(dim(W), degree(W)) for W in components(D)] == [(2, 1), (2, 1)]
    end
end

@testset "Isolation before deflation" begin
    # Regeneration does not find components with multiplicities.
    @var x y
    F = System([x^2 - 6x + 9], [x, y])
    checkpoints = MemoryCheckpoints()
    raw = nid(F; method = :slices, retry = false, seed = 17, checkpoints)
    @test diagnose(raw).status === :partial
    @test isempty(raw.sets)
    D = nid(F; method = :slices, seed = 17, checkpoints)
    @test diagnose(D).status === :recovered
    W = only(D.sets)
    @test degree(W) == dim(W) == 1
    @test only(W.points)[1] ≈ 3
    @test local_algebra(W).multiplicity == 2
    r = first(D.reports)
    t = only(r.decisions)
    @test t.action === :jacobian_minors && t.multiplicity == 2
    @test r.raw_statuses == first(raw.reports).statuses
    original = HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(F, F, W.slice, Vector{ComplexF64}[])
    @test HomotopyContinuation.NumericalAlgebraicGeometry._retains_clusters(original, r, r)
    empty_result = (; result = (; clusters = HomotopyContinuation.SingularCluster[]))
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._retains_clusters(original, r, empty_result)
    # Incomplete windings and counts different from the local algebra
    # must not produce isolated witnesses, even with an accurate center.
    c = only(r.result.clusters)
    full = HomotopyContinuation.HCCore.sliced_system(F, W.slice)
    for (count, ok) in ((2, false), (3, true))
        bad = HomotopyContinuation.SingularCluster(collect(1:count), c.point, count, ones(Int, count), ok; dim = 0)
        @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recover_cluster(F, F, W.slice, full, bad))
    end
    # Every point of x = 0 lies in the variety. Adding equations y = 0
    # can isolate the origin artificially.
    G = System([x^2, x * y], [x, y])
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._local_multiplicity(G, ComplexF64[0, 0], 2))
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._local_multiplicity(G, ComplexF64[1, 0], 2))
    circle = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1, seed = 17)
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._line_member(circle, ComplexF64[1, 0])
    quartic = System([y - x^4], [x, y])
    start = witness_set(quartic, LinearSubspace([1 0], [0]), [[0, 0]])
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._line_member(start, ComplexF64[1.0e-4, 1.0e-16])
end

end
