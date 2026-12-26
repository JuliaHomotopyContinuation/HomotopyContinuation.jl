@testset "Monodromy and membership interface" begin
    @var x y p
    opts = (; seed = UInt32(17), show_progress = false, threading = false)
    A = System([x^2 - p], [x], [p])
    M = monodromy_solve(A, [1.0], [1.0]; target_solutions_count = 2, opts...)
    @test nsolutions(M) == 2
    from_M = solve(M; target_parameters = [4.0], threading = false, show_progress = false)
    @test sort(only.(real_solutions(from_M))) ≈ [-2, 2]
    @test_throws DimensionMismatch solve(M, [1.0, 2.0])
    @test ndistinct_certified(certify(A, M; threading = false)) == 2
    @test_throws ArgumentError MonodromyOptions(; expected = 2, target_solutions_count = 3)

    c = x^2 + y^2 - 9
    for method in (:slices, :u_regeneration)
        D = nid([c * (x + y - 3), c * (x - y - 1)]; method, opts...)
        @test degrees(D) == Dict(1 => [2], 0 => [1])
        @test ncomponents(D) == 2
        @test ncomponents(D; dim = 1) == 1
        @test witness_supersets(D) === D.sets
        @test Set(keys(witness_sets(D))) == Set([0, 1])
        W = only(witness_sets(D; dim = 1)[1])
        @test W === only(components(D, 1))
        @test membership(W, [2, 1]) === :nonmember
        @test membership([[3, 0], [2, 1]], W; show_progress = false) == [true, false]
        @test membership([2, 1], only(components(D, 0))) === true

        io = IOBuffer()
        panel = TerminalProgress(io; live = true, color = false, interval = 0)
        @test membership(W, [2, 1]; progress = panel) === :nonmember
        @test occursin("Points checked: 1 / 1", String(take!(io)))
        @test membership(D, [2, 1]; show_progress = panel) === :member
        @test occursin("Points checked: 1 / 1", String(take!(io)))
        @test only(membership([2, 1], D; progress = panel)) === only(components(D, 0))
        @test occursin("Points checked: 1 / 1", String(take!(io)))

        events = NamedTuple[]
        hits = membership([[2, 1], [1, 1]], D; show_progress = e -> push!(events, e))
        @test only(hits[1]) === only(components(D, 0)) && isempty(hits[2])
        @test count(e -> e.kind === :start, events) == count(e -> e.kind === :finish, events) == 1
        @test [(e.done, e.total) for e in events if e.kind === :batch && e.stage === :membership] ==
            [(1, 2), (2, 2)]
        for args in ((W, [2, 1]), (D, [2, 1]), ([2, 1], D), ([[2, 1]], D))
            @test_throws ArgumentError membership(args...; progress = true, show_progress = false)
        end
    end
    W = witness_set(System([c], [x, y]); dim = 1)
    part = witness_set(W.system, W.slice, W.points[1:1])
    @test ismissing(membership(W.points[2], part))
    @test membership(part, W.points[2]) === :inconclusive
end

@testset "Boolean membership uses the v2 comparison radius" begin
    @var x y
    F = System([y], [x, y])
    W = witness_set(F, LinearSubspace([1 0], [1]), [[1, 0]])
    p = [1.0, 1.15e-8]
    @test membership(p, W) === membership(p, W; atol = 1.0e-14, rtol = sqrt(eps())) === true
    @test membership([p, [1.0, 2.0e-8]], W) == [true, false]
    @test membership(W, p) === :nonmember
    @test membership(p, W; tol = 1.0e-8) === false
    @test membership([1, 0], W; atol = 0, rtol = 0) === true
    @test membership([1, eps()], W; atol = 0, rtol = 0) === false
    V = witness_set(F, LinearSubspace([1 0], [0]), [[0, 0]]; projective = false)
    @test membership([0, 0], V; atol = 0) === true
    @test membership([0, 1.0e-12], V) === false
    @test membership(V, [0, 1.0e-12]) === :member
    @test_throws ArgumentError membership(p, W; tol = 0)
    @test_throws ArgumentError membership(p, W; tol = Inf)
    @test_throws ArgumentError membership(p, W; atol = -1)
    @test_throws ArgumentError membership(p, W; rtol = 0, tol = 1.0e-8)
end

@testset "Membership moves keep start order at batch and worker boundaries" begin
    HC = HomotopyContinuation
    @var x y
    L = LinearSubspace([1 0], [1])
    M = LinearSubspace([1 0], [2])
    for n in (8, 9, 47, 48, 49)
        starts = [ComplexF64[1, cispi(2j / n)] for j in 0:(n - 1)]
        W = witness_set(System([y^n - 1], [x, y]), L, starts)
        for workers in (1, 2)
            move(near) = HC.NumericalAlgebraicGeometry._transport_membership(
                W, M, near, 1.0e-8, UInt64(17), workers,
                nothing, 1, :auto
            )
            points, ok, hit = move(_ -> false)
            @test ok && !hit && length(points) == n
            @test all(i -> points[i] ≈ [2, starts[i][2]], eachindex(starts))
            @test last(move(p -> abs(p[2] - starts[end][2]) < 1.0e-8))
        end
    end
end

@testset "Batch membership and individual slice moves" begin
    HC = HomotopyContinuation
    @var x y z
    W = witness_set(
        System([y - x^2], [x, y]), LinearSubspace([0 1], [1]),
        [ComplexF64[-1, 1], ComplexF64[1, 1]]
    )
    # The long move can select different coordinates. The next query must
    # still start on the original slice. Also include a point off the curve.
    P = [ComplexF64[t, t^2] for t in (0.25, 2 + im, 1.0e3, -0.5, 0.25)]
    push!(P, [0, 1])
    for workers in (1, 2)
        opts = (; workers, seed = 5)
        expected = [membership(p, W; opts...) for p in P]
        @test isequal(membership(P, W; opts...), expected)
        @test isequal(membership(P, W; opts..., checkpoints = MemoryCheckpoints()), expected)
        cache = Ref{Any}(nothing)
        fields(r) = (r.start, r.status, r.kind, r.reverse, r.x, r.t, r.accuracy)
        for i in (1, 2, 4, 5)
            seed = UInt64(5)
            L = rand_subspace(P[i]; codim = 1, real = false, rng = Random.Xoshiro(seed))
            fresh = HC.NumericalAlgebraicGeometry._transport_records_impl(W, L, seed, workers, nothing, 1, :auto)
            reused = HC.NumericalAlgebraicGeometry._membership_records!(cache, W, L, seed, workers)
            @test isequal(fields.(fresh), fields.(reused))
        end
    end
    Q = witness_set([x^2 + y^2 - z^2]; dim = 1, seed = 3)
    queries = [[3, 4, 5], [0, 1, 1], [0, 1, 2], [6, 8, 10]]
    @test isequal(membership(queries, Q), [membership(p, Q) for p in queries])
end

@testset "Membership by a complete certified slice" begin
    HC = HomotopyContinuation
    @var x y z
    L = LinearSubspace([0 1], [1])
    F = System([y - x^2], [x, y])
    W = witness_set(F, L, [[-1, 1], [1, 1]])
    P = [ComplexF64[t, t^2] for t in ((2i - 65) / 128 for i in 1:64)]
    @test all(membership(P, W; threading = false))
    batch = HC.NumericalAlgebraicGeometry._MembershipBatch(W)
    @test all(p -> HC.NumericalAlgebraicGeometry._membership_status(W, p, batch) === :member, P)
    @test !isnothing(batch.proof) && isnothing(batch.pool[])
    @test isnothing(batch.trace)
    # A supplied subset cannot use the degree bound. Repeating an omitted
    # witness must not turn an inconclusive answer into a negative one.
    U = witness_set(F, L, [[1, 1]])
    @test isnothing(HC.NumericalAlgebraicGeometry._membership_proof(U, UInt64(0)))
    @test all(ismissing, membership([[-1, 1], [-1, 1]], U))
    W.points[2] .= W.points[1]
    @test isnothing(HC.NumericalAlgebraicGeometry._membership_proof(W, UInt64(0)))

    # Three witnesses do not attain the degree bound of four for these equations.
    G = System([y - x^2, z - x * y], [x, y, z])
    starts = [ComplexF64[a, a^2, 1] for a in (cispi(2k / 3) for k in 0:2)]
    T = witness_set(G, LinearSubspace([0 0 1], [1]), starts)
    @test isnothing(HC.NumericalAlgebraicGeometry._membership_proof(T, UInt64(0)))
    @test membership([[2, 4, 8], [2, 4, 9]], T) == [true, false]

    # The supplied witness represents only the line in either form.
    for f in (y * (y - x^2), y^2 - x^2 * y)
        line = witness_set(System([f], [x, y]), LinearSubspace([1 0], [1]), [[1, 0]])
        @test isnothing(HC.NumericalAlgebraicGeometry._membership_proof(line, UInt64(0)))
        @test membership([[2, 0], [2, 4]], line; workers = 1) == [true, false]
    end

    # Different floating-point evaluation orders can straddle the tolerance.
    C = witness_set(System([y - x^3], [x, y]), L, [[p[1], 1] for p in starts])
    a = ComplexF64[1.0000000024876157 + 6.1851607039570794e-9im, 1]
    @test isequal(membership([a, a], C), fill(membership(a, C), 2))

    # A tiny residual is insufficient, and a singular query needs tracking.
    M = LinearSubspace([1 0], [1])
    V = witness_set(System([y^2 - 1.0e-10], [x, y]), M, [[1, 1.0e-5], [1, -1.0e-5]])
    @test membership([[2, 0], [2, 1.0e-5]], V) == [false, true]
    cusp = witness_set(System([y^2 - x^3], [x, y]), L, [[p[1], 1] for p in starts])
    @test membership(cusp, [0, 0]) === :member
    pole = witness_set(System([y / (x - 2)], [x, y]); dim = 1, seed = 0)
    @test membership([[2, 0], [3, 0]], pole) == [false, true]
end

@testset "Membership batches keep each component separate" begin
    @var x y
    L = LinearSubspace([0 1], [1])
    points = [[0, 0], [1, 3], [0, 1], [2, 6], [0, 0]]
    for f in ((y - x^2) * (y - x^2 - 2), y^2 - 2x^2 * y + x^4 - 2y + 2x^2)
        F = System([f], [x, y])
        U = witness_set(F, L, [[-1, 1], [1, 1]])
        V = witness_set(F, L, [[-im, 1], [im, 1]])
        D = NumericalIrreducibleDecomposition([U, V])
        expected = [[U], [V], WitnessSet[], [V], [U]]
        @test [membership(p, D) for p in points] == expected
        @test membership(points, D) == expected
        @test membership(reverse(points), D; workers = 2) == reverse(expected)
        store = MemoryCheckpoints()
        @test membership(points, D; checkpoints = store) == expected
        @test !isempty(store.records)
        events = []
        @test membership(points, D; progress = e -> push!(events, e)) == expected
        @test [e.done for e in events if e.kind === :batch && e.stage === :membership] ==
            collect(eachindex(points))
        raw = NumericalIrreducibleDecomposition(F, [U, V], WitnessSet[], NamedTuple[], D.seed)
        @test membership(points, raw) == expected
        push!(raw.reports, (; stage = :restriction))
        @test all(isempty, membership([[0, 1], [0, 1]], raw))
    end
    U = witness_set(System([y - x^2], [x, y]), L, [[1, 1]])
    D = NumericalIrreducibleDecomposition([U])
    @test_logs (:warn, r"inconclusive") (:warn, r"inconclusive") all(
        isempty,
        membership([[-1, 1], [-1, 1]], D)
    )
end

@testset "Geometry Jacobian workspaces" begin
    @var x y
    F = System([y - x^2], [x, y])
    W = witness_set(F, LinearSubspace([0 1], [1]), [[-1, 1], [1, 1]])
    check(t, A) = size(A) == (2, 1) && norm(A) ≈ 1 && abs(A[2] - 2t * A[1]) < 1.0e-12
    ts = [-1.0, 0.0, 0.25, 2.0]
    tasks = [Threads.@spawn tangent_space(F, [t, t^2]) for t in ts]
    @test all(check.(ts, fetch.(tasks)))
    @test all(t -> check(t, tangent_space(W, [t, t^2])), ts)
    @test_throws ArgumentError tangent_space(F, [2, 1])
    @test sample_points(W, 0) == Vector{ComplexF64}[]
    @test sample_points(W, 1) == W.points[1:1]
    @test sample_points(W, 2) == W.points
    @test length(sample_points(W, 8; workers = 2)) == 8
end

@testset "Critical points on a witness set" begin
    @var x y
    F = System([x^2 + y^2 - 1], [x, y])
    W = witness_set(F, LinearSubspace([0 1], [0]), [[1, 0], [-1, 0]])
    r = ed_critical_points(W, [2, 0])
    @test length(r.points) == 2
    @test r.real_points == r.points
    @test sort(real.(first.(r.real_points))) ≈ [-1, 1]
end

@testset "Membership separates nearby components" begin
    @var x y
    L = LinearSubspace([1 0], [1])
    for (gap, seed, a, tol) in ((5.0e-8, 3, 2.0, 1.0e-8), (1.0e-7, 5, 1.0, 1.0e-8), (1.0e-9, 0, 2.0, 1.0e-12))
        # The expanded form has no explicit factor. It requires a slice move.
        for f in (y * (y - gap), y^2 - gap * y)
            W = witness_set(System([f], [x, y]), L, [[1, 0]])
            P = [[a, gap], [a, 0.0], [a, gap]]
            @test membership(W, P[1]; seed, tol) === :nonmember
            @test membership(W, P[2]; seed, tol) === :member
            @test membership(P, W; seed, atol = tol, rtol = tol) == [false, true, false]
            store = MemoryCheckpoints()
            @test membership(P, W; seed, tol, checkpoints = store) == [false, true, false]
            @test !isempty(store.records)
        end
    end
end

@testset "Monodromy and decomposition calls from v2 scripts" begin
    @var x y p
    @test nid === numerical_irreducible_decomposition
    @test n_components === ncomponents
    opts = (; threading = false, seed = 41, show_progress = false)
    A = System([x^2 - p], [x], [p])
    M = monodromy_solve(
        [x^2 - p], [1.0], [1.0]; variables = [x], parameters = [p],
        duplicate_check = :certified, group_action = x -> -x,
        target_solutions_count = 1, opts...
    )
    @test is_success(M)
    @test nresults(M) == ncertified_distinct(M) == 1
    @test results(M) isa Vector{PathResult}
    @test solution.(results(M)) == solutions(M)
    @test ndiscarded_uncertified(M) == 0
    @test seed(M) == 41
    @test MonodromyOptions(reuse_loops = :none).graph === :petal
    @test_throws ArgumentError MonodromyOptions(group_action = identity, symmetry = identity)
    @test_throws ArgumentError MonodromyOptions(duplicate_check = :certified, distance = (-))
    d = distinct_certified_solutions(A, [[1.0], [-1.0], [1.0]], [1.0])
    @test stats(d).duplicates == 1
    @test ncertified_distinct(d) == 2

    F = System([x^2 - y - 1], [x, y])
    W = only(regeneration(F; opts...))
    @test degree(W) == 2
    @test only(decompose([W]; opts...)).trace_status === :heuristic_complete
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
    w = WitnessSet(fixed(F), L, [[1, 0]])
    @test is_irreducible(w) === :undecided
    @test degree(only(decompose(w; opts...))) == 2
    D = nid(F; max_loops_no_progress = 0, opts...)
    @test ncomponents(D; only_irreducible = true) == 0
    @test isempty(witness_sets(D))
    @test ncomponents(D; only_irreducible = false) == 2
    @test length(witness_sets(D, 1; only_irreducible = false)[1]) == 2
end

@testset "Witness sets for a given slice and default dimension" begin
    @var x y z
    opts = (; seed = 41, threading = false)
    F, L = System([x^2 + y^2 - 5], [x, y]), LinearSubspace([1 1], [-1])
    W = witness_set(F, L; opts...)
    @test sort(real.(solutions(W))) ≈ [[-2, 1], [1, -2]]
    @test linear_subspace(W) == L
    # Use the Jacobian rank to infer the dimension when equations are dependent.
    W = witness_set(System([x^2 + y^2 - 5, 2x^2 + 2y^2 - 10], [x, y]); opts...)
    @test (dim(W), degree(W)) == (1, 2)
    @test degree(witness_set(F; codim = 1, opts...)) == 2
    @test degree(witness_set(W, L)) == 2
    @test_throws ArgumentError witness_set(F; dim = 1, codim = 1)
    # Rational equations. The numerator also vanishes on lines on which the denominator is zero
    G = System([x * y / (x * z) - 1], [x, y, z])
    @test degree(witness_set(G; opts...)) == 1
    G = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
    @test degree(witness_set(G; dim = 1, opts...)) == 4
    P = witness_set(System([x^2 + y^2 - 5z^2], [x, y, z]), LinearSubspace([1 1 1]); opts...)
    @test P.projective && degree(P) == 2
    @test_throws ArgumentError witness_set(F, rand_subspace(2; dim = 2))
    @test_throws DimensionMismatch witness_set(F, rand_subspace(3; dim = 1))
    # The slice is a point
    @test degree(witness_set(System([x - x], [x, y]), LinearSubspace([1 0; 0 1], [1, 2]))) == 1
end

@testset "Compare, copy and evaluate linear subspaces" begin
    A = LinearSubspace([1 0 3; 2 1 3], [5, -2])
    B = LinearSubspace([1 0 3; 2 1 3], [5, -2])
    @test A == B && isequal(A, B) && hash(A) == hash(B)
    @test A != translate(A, [1, 1])
    @test extrinsic(A) == extrinsic(B) && intrinsic(A) == intrinsic(B)
    C = copy(A)
    @test C == A && C.A !== A.A
    @test copy!(rand_subspace(3; codim = 2), A) == A
    @test_throws DimensionMismatch copy!(rand_subspace(3; codim = 1), A)
    @test dim(extrinsic(A)) == dim(intrinsic(A)) == 1
    @test codim(extrinsic(A)) == codim(intrinsic(A)) == 2
    p = A([0.3], Intrinsic)
    @test A(p, Extrinsic) ≈ zeros(2) atol = 1.0e-13
    @test ExtrinsicDescription(intrinsic(A))(p) ≈ zeros(2) atol = 1.0e-13
    @test intrinsic(A)([0.3]) == p
    @test translate(A, [1, 1], Extrinsic) == translate(A, [1, 1])
    @test identity.(A) === A
    @var x y z
    F = System([x + y + z], [x, y, z])
    @test length(F ∩ A) == 3
    @test only(solutions(solve(F ∩ A; show_progress = false))) ≈ [1 0 3; 2 1 3; 1 1 1] \ [5, -2, 0]
end

@testset "Decomposition as a collection and point location" begin
    @var x y z
    f = x^2 + y^2 + z^2 - 1
    F = System([f * (x - 2) * z, f * (y - 1) * z], [x, y, z])
    opts = (; seed = 1, show_progress = false, threading = false)
    N = nid(F; opts...)
    @test (dim(N), degree(N), length(N), isempty(N)) == (2, 3, 3, false)
    @test sort([(dim(W), degree(W)) for W in N]) == [(1, 1), (2, 1), (2, 2)]
    @test length(components(N; dim = 2)) == length(components(N; dims = 2:3)) == 2
    @test length(components(N; only_irreducible = true)) == 3
    degs(p) = sort([(dim(W), degree(W)) for W in membership(p, N)])
    @test degs([1, 0, 0]) == [(2, 1), (2, 2)]
    @test degs([2, 1, 5]) == [(1, 1)]
    @test isempty(membership([7, 7, 7], N))
    @test length.(membership([[1, 0, 0], [7, 7, 7]], N)) == [2, 0]
    @test [2, 1, 5] in N && !([7, 7, 7] in N)
    S = only(W for W in N if degree(W) == 2)
    # The point satisfies the equations but lies on another component
    @test [0, 0, 1] in S && !([2, 1, 5] in S)
    @test size(tangent_space(S, [1, 0, 0])) == (3, 2)
    @test_throws ArgumentError tangent_space(S, [2, 1, 5])
    @test membership(N, [1, 0, 0]) === :member && membership(N, [7, 7, 7]) === :nonmember
    @test_throws ArgumentError components(N; dim = 1, dims = 1:2)
    # Without the line, a point on it satisfies the equations but has no component
    D = NumericalIrreducibleDecomposition(N.system, N.sets, components(N, 2), N.reports, N.seed)
    @test membership(D, [2, 1, 5]) === :inconclusive
    @test_throws ArgumentError [2, 1, 5] in D
    @test_logs (:warn, r"no component contains it") membership([2, 1, 5], D)
    E = nid(System([x, x - 1], [x]); opts...)
    @test (dim(E), degree(E), length(E), isempty(E)) == (-1, 0, 0, true)
end

@testset "Intersect components of the same system" begin
    @var x y z
    f = x^2 + y^2 + z^2 - 1
    rows = [f * (x - 2) * z, f * (y - 1) * z]
    pick(N, d, k) = only(W for W in N if (dim(W), degree(W)) == (d, k))
    dd(v) = [(dim(W), degree(W)) for W in v]
    opts = (; seed = 1, show_progress = false, threading = false)
    N = nid(System(rows, [x, y, z]); opts...)
    S, P, L = pick(N, 2, 2), pick(N, 2, 1), pick(N, 1, 1)
    @test dd([S ∩ P, S ∩ z, z ∩ S]) == fill((1, 2), 3)
    @test dd([S ∩ L, P ∩ L]) == [(0, 2), (0, 1)]
    @test dd(intersect_witness_sets(S, P)) == [(1, 2)]
    @test dd(intersect_witness_sets(S, L)) == [(0, 1), (0, 1)]
    @test dd(intersect_witness_sets(P, L)) == [(0, 1)]
    @test isempty(singular_locus(S))
    @test length(ed_critical_points(S, [1.0, 2, 3]).points) == 2
    @test local_algebra(S, [0, 0, 1]).multiplicity == 1
    # Expanded equations do not separate the components. The user gets a warning.
    N = nid(System(expand.(rows), [x, y, z]); opts...)
    S, P = pick(N, 2, 2), pick(N, 2, 1)
    @test_logs (:warn, r"can be incomplete") match_mode = :any S ∩ P
    @test_logs (:warn, r"can be incomplete") match_mode = :any S ∩ z
    @test dd([S ∩ (x - y)]) == [(1, 2)]
end

@testset "A special affine line through a quadric (Breiding, Example 2.7)" begin
    @var x y z
    L = LinearSubspace([1 0 0; 0 1 0], [1, 1])
    # The finite result occurs in different path positions for these two seeds.
    for seed in (0, 17)
        W = witness_set(x * y - x^2 - z + 1; codim = 1, seed)
        store = MemoryCheckpoints()
        events = NamedTuple[]
        V = witness_set(W, L; seed, checkpoints = store, progress = e -> push!(events, e))
        @test degree(W) == 2 && degree(V) == 1
        @test V.coverage === :partial && is_irreducible(V) === :undecided
        @test only(solutions(V)) ≈ [1, 1, 1]
        @test solution(only(results(V))) == only(solutions(V))
        @test is_nonsingular(only(results(V)))
        @test ndistinct_certified(certification(V)) == 1
        @test last(events).status === :partial && last(events).witnesses == 1
        @test occursin("partial coverage", repr("text/plain", V))
        io = IOBuffer()
        replay = witness_set(W, L; seed, checkpoints = store, progress = io)
        @test occursin("partial slice", String(take!(io)))
        @test solutions(replay) == solutions(V)
        @test_throws ArgumentError move_slice(W, L; seed, checkpoints = store)
        @test degree(W) == 2
    end
    # A tangent is singular. Its two paths must not produce a regular point.
    C = witness_set(x^2 + y^2 - 1; dim = 1, seed = 17)
    @test_throws ArgumentError witness_set(C, LinearSubspace([1 0], [1]); seed = 17)
end

@testset "Staged rational decomposition (Breiding, Section 5.4)" begin
    @var x y z
    F = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
    opts = (; seed = 17, progress = false)
    sets = regeneration(F; opts...)
    W = only(sets)
    @test dim(W) == 1 && degree(W) == 4
    @test system(W) == F
    @test ndistinct_certified(certification(W)) == 4
    @test all(v -> abs(v[2] - 1) > 1.0e-8 && norm(F(v), Inf) < 1.0e-8, solutions(W))
    D = NumericalIrreducibleDecomposition(decompose(sets; opts...))
    @test degrees(D) == degrees(nid(F; opts...)) == Dict(1 => [4])

    # Clearing denominators introduces (0, 1). Do not count this pole.
    G = System([x / (y - 1), y^2 - 1], [x, y])
    A = HomotopyContinuation.regenerate(G; opts...)
    @test any(r -> r.stage === :domain && length(r.unresolved) == 1, A.reports)
    for V in (only(witness_supersets(A)), only(regeneration(G; opts...)))
        @test only(solutions(V)) ≈ [0, -1]
        @test ndistinct_certified(certification(V)) == 1
        @test V.coverage === :partial
    end
end

@testset "Witness results follow the selected points" begin
    @var x y
    F = System([x^2 + y^2 - 5], [x, y])
    L = LinearSubspace([1 1], [-1])
    opts = (; seed = 41, threading = false, show_progress = false)
    W = witness_set(F, L; opts...)
    @test results(W) isa Vector{PathResult}
    @test solution.(results(W)) == solutions(W)
    @test all(is_nonsingular, results(W))
    # A direct univariate solve need not have tracked paths.
    @test isnothing(results(WitnessSet(F, L, solutions(W))))
    @test results(WitnessSet(F, L, results(W))) == results(W)
    # Force the general slice solve, including the checkpoint replay.
    store = MemoryCheckpoints()
    for _ in 1:2
        V = witness_set(F, L; checkpoints = store, opts...)
        @test solution.(results(V)) == solutions(V)
        @test all(r -> steps(r) > 0, results(V))
        @test sort(path_number.(results(V))) == [1, 2]
    end
    moved = witness_set(W, LinearSubspace([1 0], [1]); opts...)
    @test solution.(results(moved)) == solutions(moved)
    @test sort(last.(real.(solutions(moved)))) ≈ [-2, 2]
    @test all(x -> first(x) ≈ 1, solutions(moved))
    @test all(r -> steps(r) > 0, results(moved))
    @test all(V -> solution.(results(V)) == solutions(V), decompose(moved; opts...))
    @test membership([1, 2], W; atol = 1.0e-10, rtol = 0.0) === true
    @test membership([[1, 2], [2, 2]], W; rtol = 1.0e-9) == [true, false]
    @test_throws ArgumentError membership([1, 2], W; atol = -1)
    @test_throws ArgumentError membership([1, 2], W; tol = 1.0e-5, rtol = 1.0e-5)

    # All accepted points on the same slice form one set, even for two isolated points.
    line = witness_set(System([x - 1], [x, y]); opts...)
    for cut in (intersect(W, x - 1; opts...), intersect(W, line; opts...))
        @test cut isa WitnessSet
        @test (dim(cut), degree(cut)) == (0, 2)
        @test sort(last.(real.(solutions(cut)))) ≈ [-2, 2]
        @test all(x -> first(x) ≈ 1, solutions(cut))
    end
    @test isempty(intersect(line, x - 2; opts...))
    pair = witness_set(System([(x - 1) * (y - 2)], [x, y]); opts...)
    mixed = intersect(pair, (x - 1) * (x - 3); opts...)
    @test sort([(dim(V), degree(V)) for V in mixed]) == [(0, 1), (1, 1)]
end

@testset "Decomposition seeds and undecided components" begin
    @var x y
    F = System([x^2 - y - 1], [x, y])
    opts = (; show_progress = false, threading = false)
    D = nid(F; opts...)
    @test seed(D) isa Integer && seed(D) != seed(nid(F; opts...))
    @test occursin(sprint(show, seed(D)), sprint(show, MIME"text/plain"(), D))
    replay = nid(F; seed = seed(D), max_codim = nothing, opts...)
    @test solutions(only(D)) ≈ solutions(only(replay))
    @test seed(nid(F; checkpoints = MemoryCheckpoints(), opts...)) == 0
    @test seed(NumericalIrreducibleDecomposition(components(D), 41)) == 41
    @test NumericalIrreducibleDecomposition(D) === D
    @test degree(only(regeneration(F; max_codim = nothing, seed = nothing, opts...))) == 2
    U = nid(F; max_loops_no_progress = 0, seed = 41, opts...)
    @test isempty(degrees(U)) && isempty(witness_sets(U))
    @test ncomponents(U) == n_components(U) == 0
    @test occursin("0 components and 2 undecided groups", sprint(show, MIME"text/plain"(), U))
    @test degrees(U; only_irreducible = false) == Dict(1 => [1, 1])
end

@testset "Display and progress in the interface tour" begin
    @var x y z p
    txt(r) = sprint(show, MIME"text/plain"(), r; context = :displaysize => (24, 64))
    conic = System([x^2 + y^2 - 5z^2], [x, y, z])
    W = witness_set(conic; seed = 17, progress = false)
    V = witness_set(conic; seed = 17, projective = false, progress = false)
    for (set, geometry, d, n) in [(W, "Projective", 1, 2), (V, "Affine", 2, 3)]
        title = "$geometry witness set of dimension $d and degree 2"
        @test sprint(show, set) == title
        @test startswith(txt(set), title)
        @test occursin("ambient dimension: $n", txt(set))
        @test occursin("trace test:", txt(set))
        @test occursin("random affine chart", txt(set)) == (set === W)
        @test occursin(geometry * " witness set", txt([set]))
        @test all(line -> textwidth(line) <= 64, split(txt(set), '\n'))
    end
    wide = sprint(
        io -> HomotopyContinuation.Printing.print_points(io, [fill(1.0 + 2.0im, 20)]);
        context = :displaysize => (24, 40)
    )
    @test occursin("more", wide) && textwidth(chomp(wide)) <= 40

    io = IOBuffer()
    panel = TerminalProgress(io; live = true, color = false, interval = 0)
    @test membership(first(solutions(W)), W; progress = panel)
    @test occursin("Points checked: 1 / 1", String(take!(io)))
    @test membership(solutions(W), W; progress = panel) == [true, true]
    @test occursin("Points checked: 2 / 2", String(take!(io)))
    @test_throws ArgumentError membership(solutions(W), W; progress = true, show_progress = false)
    @test_throws ArgumentError regenerate(conic; progress = panel, show_progress = false)
    @test_throws ArgumentError regeneration(conic; progress = panel, show_progress = false)

    A = System([x^2 - p], [x], [p])
    M = monodromy_solve(
        A, [1.0], [1.0]; target_solutions_count = 2,
        seed = 17, threading = false, progress = false
    )
    # Model a stop between loop reports without changing the saved statistics.
    history = deepcopy(M.statistics)
    history.solutions = [1]
    history.completed_cycles = 1
    partial = HomotopyContinuation.HomotopyContinuationCore.with_fields(M; statistics = history)
    @test occursin("solutions after each completed loop", txt(history))
    @test occursin("1 additional solution since the last recorded loop", txt(partial))
    push!(history.solutions, 2)
    @test !occursin("additional", txt(partial))
    empty!(history.solutions)
    @test !occursin("additional", txt(partial))
    s = ResultStatistics(;
        total = 4, nonsingular = 1, singular = 1,
        singular_with_multiplicity = 2, real = 2, real_nonsingular = 1,
        real_singular = 1, real_singular_with_multiplicity = 2, at_infinity = 0, unsure = 1
    )
    @test occursin("paths tracked: 4", txt(s))
    @test occursin("singular solutions with multiplicity: 2 (2 real)", txt(s))
    @test occursin("unsure endpoints: 1", txt(s))
    @test !occursin("failed", txt(s))
    @test !occursin("at infinity", txt(s))
    @test s.failed == s.at_infinity == 0
    colored = sprint(show, MIME"text/plain"(), s; context = :color => true)
    @test occursin(r"\e\[(?:0|39)m unsure endpoints: 1", colored)
    @test replace(colored, r"\e\[[0-9;]*m" => "") == txt(s)
end
