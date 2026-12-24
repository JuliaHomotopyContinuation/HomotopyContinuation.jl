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
    end
    W = witness_set(System([c], [x, y]); dim = 1)
    part = witness_set(W.system, W.slice, W.points[1:1])
    @test ismissing(membership(W.points[2], part))
    @test membership(part, W.points[2]) === :inconclusive
end

@testset "Shared public methods for v2 scripts" begin
    @var x y p
    H = HomotopyContinuation.HCCompat
    for name in (
            :seed, :trace, :trace_test, :is_irreducible, :n_components, :system,
            :linear_subspace, :is_success, :results, :nresults, :find_start_pair,
            :verify_solution_completeness, :distinct_certified_solutions, :stats,
            :fixed, :slice, :SymmetricGroup,
        )
        @test getfield(HomotopyContinuation, name) === getfield(H, name)
    end
    opts = (; threading = false, seed = 41, show_progress = false)
    A = System([x^2 - p], [x], [p])
    M = monodromy_solve(
        [x^2 - p], [1.0], [1.0]; variables = [x], parameters = [p],
        duplicate_check = :certified, group_action = x -> -x,
        target_solutions_count = 1, opts...
    )
    @test is_success(M)
    @test nresults(M) == ncertified_distinct(M) == 1
    @test results(M) == solutions(M)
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
    w = H.WitnessSet(fixed(F), L, [[1, 0]])
    @test H.is_irreducible(w) === :undecided
    @test degree(only(decompose(w; opts...))) == 2
    D = H.nid(F; max_loops_no_progress = 0, opts...)
    @test ncomponents(D) == 0
    @test isempty(H.witness_sets(D))
    @test ncomponents(D; only_irreducible = false) == 2
    @test length(H.witness_sets(D, 1; only_irreducible = false)[1]) == 2
    @test degrees(D; only_irreducible = false) == degrees(D.native)
end

@testset "Witness sets for a given slice and default dimension" begin
    @var x y z
    H = HomotopyContinuation.HCCompat
    opts = (; seed = 41, threading = false)
    F, L = System([x^2 + y^2 - 5], [x, y]), LinearSubspace([1 1], [-1])
    for witness in (witness_set, H.witness_set)
        W = witness(F, L; opts...)
        @test sort(real.(solutions(W))) ≈ [[-2, 1], [1, -2]]
        @test linear_subspace(W) == L
        # The rank of the Jacobian matrix gives the dimension, not the number of equations
        W = witness(System([x^2 + y^2 - 5, 2x^2 + 2y^2 - 10], [x, y]); opts...)
        @test (dim(W), degree(W)) == (1, 2)
        @test degree(witness(F; codim = 1, opts...)) == 2
        @test degree(witness(W, L)) == 2
        @test_throws ArgumentError witness(F; dim = 1, codim = 1)
        # Rational equations. The numerator also vanishes on lines on which the denominator is zero
        G = System([x * y / (x * z) - 1], [x, y, z])
        @test degree(witness(G; opts...)) == 1
        G = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
        @test degree(witness(G; dim = 1, opts...)) == 4
    end
    @test length(results(H.witness_set(F, L; opts...))) == 2
    P = H.witness_set(System([x^2 + y^2 - 5z^2], [x, y, z]), LinearSubspace([1 1 1]); opts...)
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
    for decompose_system in (nid, HomotopyContinuation.HCCompat.nid)
        N = decompose_system(F; opts...)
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
    end
    N = nid(F; opts...)
    @test membership(N, [1, 0, 0]) === :member && membership(N, [7, 7, 7]) === :nonmember
    @test_throws ArgumentError components(N; dim = 1, dims = 1:2)
    # Without the line, a point on it satisfies the equations but has no component
    D = NumericalDecomposition(N.system, N.sets, components(N, 2), N.reports, N.seed)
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
    @test dd(S ∩ P) == dd(S ∩ z) == dd(z ∩ S) == [(1, 2)]
    @test dd(S ∩ L) == [(0, 1), (0, 1)]
    @test dd(P ∩ L) == [(0, 1)]
    @test isempty(singular_locus(S))
    @test length(ed_critical_points(S, [1.0, 2, 3]).points) == 2
    @test local_algebra(S, [0, 0, 1]).multiplicity == 1
    # Expanded equations do not separate the components. The user gets a warning.
    N = nid(System(expand.(rows), [x, y, z]); opts...)
    S, P = pick(N, 2, 2), pick(N, 2, 1)
    @test_logs (:warn, r"can be incomplete") match_mode = :any S ∩ P
    @test_logs (:warn, r"can be incomplete") match_mode = :any S ∩ z
    @test dd(S ∩ (x - y)) == [(1, 2)]
end
