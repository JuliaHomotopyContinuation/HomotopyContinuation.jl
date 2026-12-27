@testset "A trace translation can meet an exceptional slice" begin
    HC = HomotopyContinuation
    @var x y
    L = LinearSubspace([1 0], [0])
    # Put the pole at the first trace sample. Only one of the two points
    # on the initial slice is supplied.
    _, translated, _, _ = HC.Monodromy.trace_parameters(
        HC.HCCore.subspace_to_params(L), 3:3,
        Random.Xoshiro(0), 0.2
    )
    c = ComplexF64(translated[3])
    F = System([(x - c) * y^2 - 1], [x, y])
    W = witness_set(F, L, [[0, sqrt(-1 / c)]])
    @test !isfinite(trace_test(W; seed = 0, polish = true))
    for recover in (false, true)
        layer = [W]
        reports = NamedTuple[]
        HC.NumericalAlgebraicGeometry._recover_layer!(reports, layer; seed = 0, workers = 1, trace_tol = 1.0e-6, recover)
        r = only(reports)
        @test !r.accepted
        @test only(layer).coverage === :partial
        @test degree(only(layer)) == 1
        if recover
            # This cubic has two points on x = 0 but three on a generic line.
            # The pair passes the parallel trace only. Keep the original data.
            @test isfinite(r.trace_error) && r.trace_error > 1.0e-6
            @test r.paths > 0 && r.found == 2
        else
            @test !isfinite(r.trace_error) && r.status === :skipped
        end
    end
    D = decompose(W; seed = 0, workers = 1, progress = false)
    @test ncomponents(D) == 0
end

@testset "Recover incomplete witness sets" begin
    @var x y
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
    Q = x^2 - y - 1
    G = x^3 - x - y - 6
    F = System([Q * G], [x, y])
    P = [ComplexF64[t, 0] for t in (1, 2, -1 + im * sqrt(2))]
    W = witness_set(F, L, P)
    @test trace_test(W) > 1.0e-6
    @test is_irreducible(W) === :undecided
    @test system(W) === F
    @test linear_subspace(W) === L
    for s in (41, 62, 17, 73, 109, 117, 543, 911)
        D = decompose(W; seed = s, show_progress = false, threading = false)
        V = only(witness_supersets(D))
        @test sort(degrees(D)[1]) == [2, 3]
        @test n_components(D) == 2
        @test all(is_irreducible, components(D))
        @test degree(V) == 5
        @test V.points[1:3] == P == W.points
        @test V.slice === L
        @test ndistinct_certified(certification(V)) == 5
        @test distinctness_proven(certification(V))
        @test trace_test(V) < 1.0e-6
        @test seed(D) == s
        r = last(D.reports).result
        @test r.recovery.accepted && r.recovery.initial == 3 && r.recovery.found == 5
        @test HomotopyContinuation.NumericalAlgebraicGeometry._component_partitions(D) == [r.components]
        @test diagnose(D).status === :recovered
        @test only(diagnose(D).events).indices == [4, 5]
        for part in components(D)
            H = System([degree(part) == 2 ? Q : G], [x, y])
            @test all(p -> abs(only(H(p))) < 1.0e-8, solutions(part))
        end
    end
    @test degree(W) == 3
    @test W.coverage === :supplied
    @test W.trace_status === :untested

    # A complete component passes its own trace. An absent component
    # supplies no starting point and cannot be found by a loop.
    both = [ComplexF64[t, 0] for t in (1, -1)]
    conic = WitnessSet(F, L, both)
    sub = decompose(conic; seed = 41)
    @test degrees(sub) == Dict(1 => [2])
    @test !haskey(last(sub.reports).result, :recovery)

    # A single point must not stop the search at a target count of one.
    lone = witness_set(System([Q], [x, y]), L, both[1:1])
    store = MemoryCheckpoints()
    opts = (; seed = 41, workers = 2, checkpoints = store, progress = false)
    D = decompose(lone; opts...)
    @test degrees(D) == Dict(1 => [2])
    @test only(components(D)).trace_status === :heuristic_complete
    @test last(D.reports).result.recovery.accepted
    again = decompose(lone; opts...)
    @test only(witness_supersets(again)).points == only(witness_supersets(D)).points
    @test HomotopyContinuation.NumericalAlgebraicGeometry._component_partitions(again) == HomotopyContinuation.NumericalAlgebraicGeometry._component_partitions(D)
    for limits in (
            (; recover = false), (; retry = false), (; max_loops_no_progress = 0),
            (; certified_tracking = true, max_loops_no_progress = 1),
        )
        limited = decompose(lone; seed = 41, limits...)
        @test degree(only(witness_supersets(limited))) == 1
        @test isempty(witness_sets(limited))
        @test length(witness_sets(limited; only_irreducible = false)[1]) == 1
        @test is_irreducible(only(components(limited))) === :undecided
        @test !haskey(last(limited.reports).result, :recovery)
        @test isempty(degrees(limited; only_irreducible = true))
    end

    # Reject duplicates, points on the wrong slice, and a larger set
    # which has lost one of the original labels.
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(W, [P; P]; workers = 1))
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(W, [P; [ComplexF64[0, -1]]]; workers = 1))
    lost = [both; P[2:2]; [conj.(P[3])]]
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(W, lost; workers = 1))

    # An additional equation can exclude a root of a square projection.
    extra = System([Q, x - 1], [x, y])
    q = System([Q], [x, y])
    square = HomotopyContinuation.HCCore.sliced_system(q, L)
    restricted = HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(extra, extra, L, both[1:1]; square)
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(restricted, both; workers = 1))
    rational = System([Q / (x + 1)], [x, y])
    domain = HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(rational, q, L, both[1:1])
    @test isnothing(HomotopyContinuation.NumericalAlgebraicGeometry._recovered_witness(domain, both; workers = 1))
    dependent = System([Q, 2Q], [x, y])
    projected = HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(dependent, dependent, L, both[1:1]; square, coverage = :partial)
    partial = decompose(projected; seed = 41, workers = 1, progress = false)
    recovered = only(witness_supersets(partial))
    @test last(partial.reports).result.recovery.accepted
    @test degree(recovered) == 2
    @test diagnose(partial).status === :partial
    @test any(
        e -> e.action === :recover_witnesses && e.outcome === :accepted,
        diagnose(partial).events
    )
    @test isnothing(certification(recovered))
    @test recovered.coverage === :partial
    @test recovered.square.system === square
    @test ndistinct_certified(recovered.square.certification) == 2

    # During regeneration the next equation is not yet a constraint.
    layer = [HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(extra, q, L, both[1:1]; coverage = :partial)]
    reports = NamedTuple[]
    HomotopyContinuation.NumericalAlgebraicGeometry._recover_layer!(
        reports, layer; seed = 17, workers = 1, trace_tol = 1.0e-6,
        max_loops_no_progress = 15
    )
    @test only(reports).accepted
    @test degree(only(layer)) == 2
    @test only(layer).system === extra
    @test only(layer).coverage === :partial

    # A stalled search changes the offset without rescaling its normal.
    sampler = HomotopyContinuation.Monodromy._SliceSampler(2, 1, 1.0)
    a = HomotopyContinuation.Monodromy.call_param_sampler(sampler, Random.Xoshiro(17), ComplexF64[])
    b = HomotopyContinuation.Monodromy.call_param_sampler(sampler, Random.Xoshiro(17), ComplexF64[]; scale_mult = 4.0)
    @test a[1:2] == b[1:2]
    @test 4a[3] == b[3]
end

@testset "Recover the missing circle and cubic witnesses" begin
    @var x y
    circle, cubic = x^2 + y^2 - 1, y - x^3 + 2x - 1
    F = System([circle * cubic], [x, y])
    opts = (; seed = 0x2d4c1a73, threading = false, show_progress = false)
    W = only(regeneration(F; opts...))
    C = System([circle], [x, y])
    pts = solutions(W)
    a = findall(p -> abs(only(C(p))) < 1.0e-8, pts)
    b = setdiff(eachindex(pts), a)
    partial = WitnessSet(F, linear_subspace(W), pts[[first(a), b[1], b[2]]])
    parts = decompose(partial; opts...)
    @test sort(degree.(parts)) == [2, 3]
    @test all(V -> is_irreducible(V) === true && trace_test(V) < 1.0e-6, parts)
    recovered = solutions(only(witness_supersets(parts)))
    @test length(recovered) == length(pts) == 5
    @test all(p -> any(q -> q ≈ p, recovered), pts)
    @test degree(partial) == 3
end

@testset "Witness selection and decomposition evidence" begin
    @var x y p
    F = System([x * (x - 1), x * y], [x, y])
    L = LinearSubspace([0 1], [1])
    line = WitnessSet(F, L, [[0, 1]]; is_irreducible = nothing)
    @test is_irreducible(line) === :undecided
    for flag in (true, false)
        @test_throws ArgumentError WitnessSet(F, L, [[0, 1]]; is_irreducible = flag)
    end
    opts = (; seed = 17, workers = 1, show_progress = false)
    D = nid(F; opts...)
    @test degree(D) == 1
    @test dim.(decompose(reverse(components(D)); opts...)) == reverse(dim.(components(D)))
    for dims in ([0], [1], [0, 1], Int[]), only_irreducible in (true, false)
        ws = components(D; dims, only_irreducible)
        @test all(w -> dim(w) in dims, ws)
        @test length(ws) == ncomponents(D; dims, only_irreducible) ==
            sum(length, values(witness_sets(D; dims, only_irreducible)); init = 0)
    end
    for f in (components, witness_sets, ncomponents, degrees)
        @test_throws ArgumentError f(D; dim = 1, dims = [1])
    end
    # Specialize the parameter and adjust for the chart exactly once.
    P = System([x^2 - p * y^2], [x, y], [p])
    for (sorted, order) in ((true, nothing), (false, :input), (:randomized, :randomized))
        flags = (; opts..., target_parameters = [1], max_codim = 1)
        A = only(regeneration(P; sorted, flags...))
        B = only(witness_supersets(HomotopyContinuation.regenerate(P; order, flags...)))
        @test A.projective && codim(A) == 1 && degree(A) == 2
        @test solutions(A) == solutions(B)
    end
end
