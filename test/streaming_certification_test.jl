@testset "Spatial certification across batches" begin
    @var x y
    F = System([x - 1, y^16 - 1], [x, y])
    roots = [ComplexF64[1, cispi(k / 8)] for k in 0:15]
    pts = [roots; reverse(roots); [ComplexF64[1, 0]]]
    for w in (1, 4)
        C = certify(F, pts; workers = w, batch_size = 3)
        @test ncertified(C) == 32
        @test ndistinct_certified(C) == 16
        @test distinctness_proven(C)
        for batch_size in (1, 2, 7, 64)
            S = certify(F, pts; workers = w, batch_size, summary = true)
            @test distinctness_proven(S)
            @test ncertified(S) == 32 && nfailed(S) == 1
            @test nreal_certified(S) == nreal_certified(C) == 4
            @test ncomplex_certified(S) == ncomplex_certified(C) == 28
            @test ndistinct_real_certified(S) == ndistinct_real_certified(C) == 2
            @test ndistinct_complex_certified(S) == ndistinct_complex_certified(C) == 14
            @test ndistinct_certified(S) == nduplicates(S) == 16
            @test (S.file_bytes > 0) == (S.spilled > 0) == (batch_size < 16)
        end
    end
    d = DistinctCertifiedSolutions(F)
    for (i, p) in enumerate(pts)
        add_solution!(d, p, i)
    end
    @test length(d) == nduplicates(d) == 16 && nfailed(d) == 1
    @test distinctness_proven(d)
    @test_throws ArgumentError certify(F, pts; batch_size = 0)
    @test_throws ArgumentError certify(F, pts; workers = 0)
    @test_throws DimensionMismatch certify(F, [[1.0, 1.0], [1.0]]; workers = 4, summary = true)
    @test ncertified(certify(F, roots[1:0]; summary = true)) == 0
    # The two distinct roots must also be found if the input is split between threads.
    repeated = System([x^2 - 1], [x])
    for _ in 1:10
        S = certify(
            repeated, [[1.0], [-1.0], [1.0], [-1.0]];
            summary = true, batch_size = 2, workers = 4
        )
        @test distinctness_proven(S) && ndistinct_certified(S) == nduplicates(S) == 2
    end
    # Some of these certificates require Arb. Force those boxes to disk
    # before the same points arrive again in reverse order.
    wilkinson = System([expand(prod(x - k for k in 1:20))])
    xs = [[k + 1.0e-9] for k in 1:20]
    C = certify(wilkinson, [xs; reverse(xs)]; summary = true, batch_size = 3, workers = 4)
    @test ncertified(C) == 40
    @test distinctness_proven(C) && ndistinct_certified(C) == nduplicates(C) == 20
    @test C.spilled >= 18
    @test ncomplex_certified(C) == ndistinct_complex_certified(C) == 0
    @testset "Hash collisions and unresolved proof boxes" begin
        # Both intervals cross a cell boundary. Overlap alone cannot merge them.
        G = System([x^2 - 1], [x])
        A = DistinctCertifiedSolutions(G)
        function box(i, center, radius)
            b = HomotopyContinuation.ModelKit.CDisk[HomotopyContinuation.ModelKit.CDisk(ComplexF64(center), radius)]
            HomotopyContinuation.SolutionCertificate(i, true, true, 53, ComplexF64[center], b, b)
        end
        a, b = box(1, -0.5, 0.6), box(2, 0.5, 0.6)
        @test HomotopyContinuation.Certification._insert_certificate!(A, a)[2] == :certified_distinct
        @test HomotopyContinuation.Certification._insert_certificate!(A, b)[2] == :undecided
        @test length(A) == 2 && !distinctness_proven(A)
        pool = HomotopyContinuation.FiberPool(1, ComplexF64[])
        HomotopyContinuation.Monodromy._insert_pool_point!(pool, a.solution, a, HomotopyContinuation.NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0)
        @test first(HomotopyContinuation.Monodromy._compare_certified!(pool, 1, b, nothing)) == :undecided
        # A failed attempt at higher precision must preserve the open question.
        singular = HomotopyContinuation.Certification.certify_cache(InterpretedSystem(System([x^2], [x])))
        @test first(HomotopyContinuation.Monodromy._compare_certified!(pool, 1, b, singular)) == :undecided
    end
end

@testset "Proof counts and progress for certificates" begin
    @var x
    # These two roots lie too close to the real axis to classify.
    F = System([x^2 + 1.0e-16im * x - 1], [x])
    pts = [[1.0], [-1.0], [1.0], [0.0]]
    for batch_size in (1, 8)
        S = certify(F, pts; summary = true, batch_size, progress = false)
        @test distinctness_proven(S) && ndistinct_certified(S) == 2
        @test ncertified(S) == 3 && nnotcertified(S) == 1
        @test nreal_certified(S) == ncomplex_certified(S) == 0
        @test ndistinct_real_certified(S) == ndistinct_complex_certified(S) == 0
        text = repr("text/plain", S)
        @test occursin("0 real, 0 proven nonreal, 3 undecided", text)
        @test occursin("0 real, 0 proven nonreal, 2 undecided", text)
    end
    legacy = CertificationSummary(2, 1, 0, 2, 1, true, 0, 0)
    @test !distinctness_proven(legacy)
    @test occursin("at most 2 distinct", repr("text/plain", legacy))
    @test ncomplex_certified(legacy) == ndistinct_complex_certified(legacy) == 0

    events = NamedTuple[]
    observe(e) = push!(events, e)
    G = System([x^2 + 1], [x])
    for opts in ((; progress = observe), (; show_progress = observe)), summary in (false, true)
        empty!(events)
        C = certify(G, [[im], [-im], [im]]; opts..., summary, batch_size = 1)
        @test first(events).kind == :start && last(events).kind == :finish
        batch = last(filter(e -> e.kind == :batch, events))
        @test batch.counts.nonreal_certified == ncomplex_certified(C) == 3
        @test haskey(batch.counts, :distinct_nonreal) == summary
        if summary
            @test batch.counts.distinct_nonreal == ndistinct_complex_certified(C) == 2
        end
    end
    @test_throws ArgumentError certify(G, [[im]]; progress = observe, show_progress = false)

    it = solve(
        F; iterator_only = true, start_system = :total_degree, seed = 17,
        certify = :none, progress = false
    )
    for summary in (false, true)
        empty!(events)
        C = certify(F, it; progress = observe, summary, batch_size = 1)
        @test first(events).kind == :start && last(events).kind == :finish
        @test ncertified(C) == ndistinct_certified(C) == 2
        @test nreal_certified(C) == ncomplex_certified(C) == 0
        @test count("0 real, 0 proven nonreal, 2 undecided", repr("text/plain", C)) == 2
    end
end

@testset "Parallel witness checks" begin
    @var x y
    F = System([x^16 - 1], [x, y])
    L = LinearSubspace([0.0 1.0], [0.0])
    P = [ComplexF64[cispi(k / 8), 0] for k in 0:15]
    W = witness_set(F, L, P; workers = 4)
    @test W.points == P
    @test degree(W) == ndistinct_certified(certification(W)) == 16
    @test distinctness_proven(certification(W))
    @test_throws ArgumentError witness_set(F, L, [P;P]; workers = 4)
end
