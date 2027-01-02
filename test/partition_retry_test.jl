@testset "Keep proved partition defects on retry" begin
    initial = (;
        components = [[1], [2], [3, 4]], verified = Bool[false, false, true],
        trace_statuses = [:certified_incomplete, :inconclusive, :heuristic_complete],
    )
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._compatible_partition(initial, initial)
    @test HomotopyContinuation.NumericalAlgebraicGeometry._compatible_partition(initial, (; components = [[1, 2], [3, 4]]))
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._compatible_partition(initial, (; components = [[1, 2, 3, 4]]))
    @test !HomotopyContinuation.NumericalAlgebraicGeometry._compatible_partition(initial, (; components = [[1, 2], [3], [4]]))
end

@testset "Reject links that cannot come from a permutation" begin
    parent = collect(1:5)
    closed = Bool[false, false, false, true, true]
    @test !HomotopyContinuation.Monodromy._merge_numerical_loop!(parent, [3, 3, 4, 0, 0], closed)
    # Even the unique head of a collision chain is unsafe.
    @test !HomotopyContinuation.Monodromy._merge_numerical_loop!(parent, [2, 3, 3, 0, 0], closed)
    @test !HomotopyContinuation.Monodromy._merge_numerical_loop!(parent, [2, 3, 0, 0, 0], closed)
    @test parent == collect(1:5)
    @test HomotopyContinuation.Monodromy._merge_numerical_loop!(parent, [2, 3, 1, 0, 0], closed)
    @test [HomotopyContinuation.Certification.uf_find(parent, i) for i in 1:5] == [1, 1, 1, 4, 5]
end

@testset "Require independent evidence before splitting an orbit" begin
    # Simulate one path jumping from a degree-two component to a cubic.
    # The full set and both components have zero trace.
    function sample_traces(d)
        n = length(d)
        HomotopyContinuation.Monodromy.PartitionTraces([HomotopyContinuation.ComplexDF64[v] for v in d], ones(n), trues(n), 1.0e-12, 2n)
    end
    parts(a, b) = HomotopyContinuation.Monodromy._split_trace_group!(Vector{Int}[], collect(eachindex(a.valid)), a, () -> b, 1.0e-8)
    a = sample_traces([1, 3, 5, -1, -8])
    b = sample_traces([-2, 7, 3, 2, -10])
    @test parts(a, b) == [[1, 4], [2, 3, 5]]
    @test parts(a, sample_traces([1, 2, 3, 4, -10])) == [collect(1:5)]
    b.valid[3] = false
    @test parts(a, b) == [collect(1:5)]
    c = sample_traces([1, 2, -3, 4, 5, -9])
    @test parts(c, c) == [[1, 2, 3], [4, 5, 6]]
end

@testset "Special slices and components of equal degree" begin
    @var x y
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
    opts = (; workers = 1, seed = 41)
    # Opposite pairs on y=1 have zero trace under parallel translations,
    # even though y=x^4 is irreducible.
    F = System([x^4 - y], [x, y])
    P = [ComplexF64[t, 1] for t in (1, -1, im, -im)]
    S = monodromy_decompose!(F, P, L; opts...)
    @test S.components == [[1, 2, 3, 4]]
    @test all(S.verified)
    # Two equal-degree components have the same accidental cancellation
    # on the initial slice. Both must remain separate after a restart.
    G = System([(x^2 - y) * (x^2 - 4y)], [x, y])
    Q = [ComplexF64[t, 1] for t in (1, 2, -1, -2)]
    store = MemoryCheckpoints()
    D = monodromy_decompose!(G, copy.(Q), L; opts..., checkpoints = store)
    @test D.components == [[1, 3], [2, 4]]
    @test all(D.verified)
    @test D.tracked_paths >= 5length(Q)
    snapshot = copy(store.records)
    @test isequal(monodromy_decompose!(G, copy.(Q), L; opts..., checkpoints = store), D)
    @test snapshot == store.records
end

@testset "Certified trace on a second slice orientation" begin
    @var x y
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
    opts = (; workers = 1, seed = 17, certified_tracking = true)
    F = System([x^8 - y], [x, y])
    W = [ComplexF64[cispi(2j / 8), 1] for j in 0:7]
    # Each alternating set sums to zero on every parallel translate of y = 1.
    @test certify_parallel_trace(F, W[1:2:end], L; workers = 1).status === :heuristic_complete
    initial = monodromy_decompose!(F, copy.(W), L; opts..., max_loops_no_progress = 0)
    @test initial.tracked_paths == 2length(W)
    @test all(==(:certified_incomplete), initial.trace_statuses)

    # Seed 17 first separates the two alternating sets. A new orientation
    # rejects the split. Later loops then connect all eight points.
    store = MemoryCheckpoints()
    D = monodromy_decompose!(F, copy.(W), L; opts..., checkpoints = store)
    @test D.components == [collect(1:8)]
    @test D.trace_statuses == [:heuristic_complete]
    @test all(D.verified)
    @test D.tracked_paths == (5 + 3 * D.loops) * length(W)
    snapshot = copy(store.records)
    @test isequal(monodromy_decompose!(F, copy.(W), L; opts..., checkpoints = store), D)
    @test snapshot == store.records

    # Both lines pass both checks. The two groups share the extra paths.
    G = System([x^2 - 1], [x, y])
    P = [ComplexF64[t, 1] for t in (-1, 1)]
    cache = MemoryCheckpoints()
    split() = monodromy_decompose!(
        G, copy.(P), L; opts..., max_loops_no_progress = 0,
        checkpoints = cache
    )
    lines = split()
    @test lines.components == [[1], [2]]
    @test all(lines.verified)
    @test lines.tracked_paths == 5length(P)
    snapshot = copy(cache.records)
    @test isequal(split(), lines)
    @test snapshot == cache.records
end

@testset "A failed move preserves the other witness labels" begin
    box(i) = HomotopyContinuation.CertifiedBox(ComplexF64[i], [1.0e-14], [1.0e-8])
    moved = box.(1:3)
    # Only labels 1 and 3 reached the new slice. Label 1 then failed a translation.
    first = [(; certified = i != 1, end_box = box(i + 10)) for i in (1, 3)]
    second = [(; certified = true, end_box = box(i + 20)) for i in (1, 3)]
    t = HomotopyContinuation.CertifiedPathTracking.certified_partition_traces(moved, first, second; indices = [1, 3], moved = 3)
    @test t.tracked_paths == 7
    @test t.valid == [false, false, true]
    @test t.first[3].center == [13]
    @test t.second[3].center == [23]
    status, err = HomotopyContinuation.CertifiedPathTracking.certified_trace_verdict(t, [2, 3], 1, -1, 1.0e-6)
    @test status === :inconclusive
    @test isnan(err)
end

@testset "Conjugate components and numerical witness partitions" begin
    # Both maps exchange the components. Each square is the identity.
    # Their product connects the two witnesses of each component.
    parent, anchor = collect(1:4), Int[]
    closed = falses(4)
    @test !HomotopyContinuation.Monodromy._merge_reflected_loops!(parent, [3, 4, 1, 2], closed, anchor)
    @test parent == collect(1:4)
    @test HomotopyContinuation.Monodromy._merge_reflected_loops!(parent, [4, 3, 2, 1], closed, anchor)
    @test [HomotopyContinuation.Certification.uf_find(parent, i) for i in 1:4] == [1, 1, 3, 3]

    @var x y
    F = System([(y - x^2)^2 + x^2], [x, y])
    points(b) = [
        ComplexF64[(-k + s * sqrt(complex(4b - 1))) / 2, b]
            for k in (im, -im) for s in (-1, 1)
    ]
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
    W = points(1)
    opts = (; workers = 1, seed = 41)
    trace_only = (; opts..., max_loops_no_progress = 0)
    # A real slice can reuse the first translation only with all partners.
    a = monodromy_decompose!(F, copy.(W), L; trace_only...)
    b = monodromy_decompose!(F, copy.(W), L; trace_only..., conjugation = false)
    @test (a.tracked_paths, b.tracked_paths) == (4, 8)
    @test a.verified == b.verified == falses(4)
    @test monodromy_decompose!(F, copy.(W[1:3]), L; trace_only...).tracked_paths == 6
    @test monodromy_decompose!(F, copy.(W), L; trace_only..., certify = :none).tracked_paths == 8
    G = System([y - x^2 - im * x], [x, y])
    @test monodromy_decompose!(G, copy.(W[1:2]), L; trace_only...).tracked_paths == 4

    for offset in (1, im)
        slice = LinearSubspace(ComplexF64[0 1], ComplexF64[offset])
        store = MemoryCheckpoints()
        run() = monodromy_decompose!(F, points(offset), slice; opts..., checkpoints = store)
        r = run()
        @test r.components == [[1, 2], [3, 4]]
        @test all(r.verified)
        snapshot = copy(store.records)
        @test isequal(r, run())
        @test store.records == snapshot
    end
end

@testset "A repeated permutation cannot prove a partition" begin
    @var x y
    for (n, seed) in ((2, 29), (3, 92), (2, 74))
        F = System([y - x^n], [x, y])
        L = rand_subspace(2; codim = 1, rng = Random.Xoshiro(seed))
        a, b = -L.A[1, 1] / L.A[1, 2], L.b[1] / L.A[1, 2]
        roots = n == 2 ? [(a + s * sqrt(a^2 + 4b)) / 2 for s in (-1, 1)] :
            eigvals(ComplexF64[0 0 b; 1 0 a; 0 1 0])
        W = [ComplexF64[t, t^n] for t in roots]
        store = MemoryCheckpoints()
        compute() = monodromy_decompose!(F, copy.(W), L; seed, workers = 1, checkpoints = store)
        r = compute()
        @test r.components == [collect(1:n)]
        @test all(r.verified)
        if seed == 74
            # Four triangles, two reflected maps and two trace samples.
            @test r.loops == 6
            @test r.tracked_paths == (4 * 3 + 2 * 2 + 2) * n
            # Resume between the two reflected maps.
            records = Dict(k => HomotopyContinuation.Checkpoints._read_rolling(store, k) for k in keys(store.records))
            key(g) = only(k for (k, v) in records if v isa NamedTuple && get(v, :generation, 0) == g)
            previous = records[key(5)].value
            @test length(previous.anchor) == n && isperm(previous.anchor)
            @test !HomotopyContinuation.Monodromy._valid_partition(merge(previous, (; anchor = [1, 1])))
            delete!(store.records, key(6))
            @test isequal(compute(), r)
        end
    end
end

@testset "Separate high-degree conjugate components" begin
    # The factors are y - x^n ± δi(x+1). A path swap can preserve
    # every endpoint and the trace of the union. Check the actual labels.
    @var x y
    cases = (
        (16, 43, false, 1.0), (32, 42, false, 1.0),  # duplicate endpoints
        (32, 102, false, 1.0), (32, 239, false, 1.0), # second slice swaps
        (32, 236, true, 1.0), (32, 211, false, 1.0), # complete but incorrect permutations
        (16, 315, false, 1 / 16),                       # nearby components
    )
    for (n, seed, real_slice, δ) in cases
        F = System([(y - x^n)^2 + δ^2 * (x + 1)^2], [x, y])
        rng = Random.Xoshiro(seed)
        draw() = real_slice ? 2rand(rng) - 1 : cispi(2rand(rng))
        a = 0.42 * draw()
        b = 0.84 + 0.39 * draw()
        L = LinearSubspace(ComplexF64[-a 1], ComplexF64[b])
        W = Vector{ComplexF64}[]
        for k in (im * δ, -im * δ)
            # Companion matrix of x^n + (k-a)x + k-b.
            C = zeros(ComplexF64, n, n)
            for i in 1:(n - 1)
                C[i + 1, i] = 1
            end
            C[1, n], C[2, n] = b - k, a - k
            append!(W, [ComplexF64[t, a * t + b] for t in eigvals(C)])
        end
        order = randperm(rng, 2n)
        r = monodromy_decompose!(F, W[order], L; workers = 1, seed)
        groups = [findall(<=(n), order), findall(>(n), order)]
        @test r.components == sort!(groups; by = first)
        @test all(r.verified)
    end
end

@testset "Postpone components of degree 1" begin
    MO = HomotopyContinuation.Monodromy
    # A link to a small-trace point needs two loops. Each loop counts once.
    links, closed = Dict{Tuple{Int, Int}, Int}(), falses(4)
    small = BitVector([true, false, false, false])
    @test MO._count_small_links!(links, [2, 1, 4, 3], small, closed) == 1
    @test links == Dict((1, 2) => 1)
    @test !MO._link_confirmed(links, small, 1, 2) && MO._link_confirmed(links, small, 3, 4)
    @test MO._count_small_links!(links, [2, 1, 3, 4], small, closed) == 0
    @test MO._link_confirmed(links, small, 1, 2)

    @var x y z
    planes(seed) = (; show_progress = false, threading = false, seed)
    for seed in 1:3
        # Every point of the flat cubic has a small trace.
        flat = System([z - 1.0e-7 * x^3 - 1.0e-7 * y^2], [x, y, z])
        W = witness_set(flat; dim = 2, planes(seed)...)
        @test degrees(decompose(W; planes(seed)...)) == Dict(2 => [3])
        one = witness_set(flat, linear_subspace(W), solutions(W)[1:1])
        D = decompose(one; planes(seed)...)
        @test all(C -> is_irreducible(C) === :undecided || degree(C) == 3, components(D))

        # Two quadrics that almost coincide
        q = x^2 + 2y^2 - 3z^2 + x * y - 1
        close = System([q * (q + 1.0e-5 * (x * z - y + 2))], [x, y, z])
        C = decompose(witness_set(close; dim = 2, planes(seed)...); planes(seed)...)
        @test degrees(C) == Dict(2 => [2, 2]) && all(is_irreducible, components(C))

        # Components that are linear do not have to wait.
        lines = System([(x - 1) * (y - 2) * (z + x), (x + y) * (y - 3z + 1)], [x, y, z])
        C = decompose(witness_set(lines; dim = 1, planes(seed)...); planes(seed)...)
        @test degrees(C) == Dict(1 => fill(1, 6)) && all(is_irreducible, components(C))
    end
end

@testset "New slices after a stall and one budget of loops" begin
    @var x y z
    quiet = (; show_progress = false, threading = false)
    # One point of the quartic is missing and must not be searched.
    F = System([x^4 + 2y^4 - z^4 + x * y * z - x + 3], [x, y, z])
    W = witness_set(F; dim = 2, seed = 1, quiet...)
    part = witness_set(F, linear_subspace(W), solutions(W)[1:3])
    D = decompose(part; recover = false, seed = 3, quiet...)
    @test last(D.reports).result.loops == 1000
    @test all(C -> is_irreducible(C) === :undecided, components(D))
    D = decompose(part; recover = false, max_loops_no_progress = 4, seed = 3, quiet...)
    @test last(D.reports).result.loops < 100

    # Resume a partition that has drawn new slices.
    q = x^2 + 2y^2 - 3z^2 + x * y - 1
    G = System([q * (q + 1.0e-5 * (x * z - y + 2))], [x, y, z])
    V = witness_set(G; dim = 2, seed = 1, quiet...)
    for seed in 1:6
        store = MemoryCheckpoints()
        run(; kw...) = monodromy_decompose!(
            G, copy.(solutions(V)), linear_subspace(V);
            seed, workers = 1, checkpoints = store, kw...
        )
        first = run(; max_loops_no_progress = 17, combinatorial_trace = false)
        full = run()
        @test full.loops >= first.loops
        @test sort(length.(full.components)) == [2, 2] && all(full.verified)
        @test isequal(full, run())
    end
end
