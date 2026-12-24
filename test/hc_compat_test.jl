module HCCompatTests
    using Test, LinearAlgebra
    import HomotopyContinuation
    using HomotopyContinuation.HCCompat

    @testset "Start systems and projective coordinates" begin
        @var x y z u v a b
        c = x^2 + y^2 - z^2
        P = System([c * (x + 3z), x, c * (y^2 + 2z^2)], [x, y, z])
        S, starts = total_degree(P; seed = 12)
        @test length(starts) == 12
        records = track.(S, starts)
        @test count(is_success, records) == 2
        @test path_number.(records) == 1:12
        @test all(r -> !is_success(r) || norm(P(solution(r)), Inf) < 1.0e-8, records)
        @test nsolutions(solve(P; seed = 12)) == 2
        @test_throws FiniteException(1) total_degree(System([c], [x, y, z]))
        @test_throws ArgumentError HomotopyContinuation.solve(System([x^2 - y^2], [x, y]); projective = false)
        @test_throws ArgumentError solve(System([x^2 - 1]); projective = true)
        F = System([x * y - a * u * v, x^2 - b * u^2]; parameters = [a, b], variable_groups = [[x, u], [y, v]])
        X = [[4, 2, 3, 3], [-4, 2, -3, 3]]
        for G in (F, InterpretedSystem(F))
            R = solve(G, X; p₁ = [2, 4], p₀ = [3, 5], seed = 71)
            @test nsolutions(R) == 2
            @test all(q -> norm(F(q, [3, 5]), Inf) < 1.0e-8, solutions(R))
        end
        @test X == [[4, 2, 3, 3], [-4, 2, -3, 3]]
        @test_throws ArgumentError solve(F, [[0, 0, 1, 1]]; p₁ = [2, 4], p₀ = [3, 5])
        A = System([x^2 - a], [x], [a])
        @test_throws DimensionMismatch ParameterHomotopy(A, [1], [1, 2])
        @test nsolutions(solve(ParameterHomotopy(A, [1], [4]), [[1]])) == 1
        @test nsolutions(solve(A, A, [[1]]; start_parameters = [1], target_parameters = [4])) == 1
        @test nsolutions(solve(System([u - 1]) ∘ System([x^2]))) == 2
    end

    @testset "Slices and chained iterators" begin
        @var x y p
        F = System([x^2 + y^2 - 5], [x, y])
        L, M = LinearSubspace([1 1], [-1]), LinearSubspace([1 -1], [1])
        S, X = solver_startsolutions(slice(F, L), slice(F, M); seed = 31)
        @test length(X) == 2
        @test all(r -> is_success(r) && norm(M(r.x)) < 1.0e-8, track.(S, X))
        R = solve(F; target_subspace = L, iterator_only = true, seed = UInt32(11))
        @test seed(R) == UInt32(11)
        T = solve(F, R; start_subspace = L, target_subspace = M, iterator_only = true)
        @test nsolutions(T) == 2
        A = System([x^2 - p], [x], [p])
        it = solve(A, [[-1], [1]]; p₁ = [1], p₀ = [4], iterator_only = true)
        it2 = solve(A, it; p₁ = [4], p₀ = [9], iterator_only = true)
        @test sort(only.(collect(real_solutions(it2)))) ≈ [-3, 3]
        cert = certify(A, it2, [9])
        @test ndistinct_certified(cert) == npaths(cert) == 2
        @test count(is_positive, certificates(cert)) == 1
        C = certify(System([x^2 + 1]), [[im], [-im], [im]])
        @test ncomplex_certified(C) == 3
        @test ndistinct_complex_certified(C) == 2
    end

    @testset "Projective and affine decompositions" begin
        @var x y z
        F = System([x^2 + y^2 - 5z^2], [x, y, z])
        D = nid(F; seed = UInt32(21))
        @test degrees(D) == Dict(1 => [2])
        @test seed(D) == 21
        @test ncomponents(D, 1) == 1
        W = only(witness_sets(D)[1])
        @test W.projective
        @test is_linear(linear_subspace(W))
        @test all(q -> norm(linear_subspace(W)(q)) < 1.0e-8, solutions(W))
        @test trace_test(W) < 1.0e-7
        @test membership(2 .* first(solutions(W)), W)
        @test degree(witness_set(W, LinearSubspace([1 1 1]))) == 2
        @test degrees(nid(F; projective = false)) == Dict(2 => [2])
        @test isempty(witness_sets(nid(F; max_codim = 0)))
        G = [x * (y - 1), x * (x - 1)]
        @test degree.(regeneration(G; max_codim = 1, sorted = false)) == [1]
        @test_throws ArgumentError regeneration(G; max_codim = -1)
    end
end

@testset "Budgets and failed starts" begin
    @var x p
    H = HomotopyContinuation.HCCompat
    options = H.EndgameOptions(max_endgame_steps = 0)
    F = System([x^2 - 1], [x])
    R = H.solve(F; endgame_options = options, tearing = :none, start_system = :total_degree)
    @test length(R) == nfailed(R) == 2
    @test all(r -> r.endgame.steps == 0 && r.endgame.confirmation === :budget_exhausted, R)
    @test isempty(H.witness_sets(H.nid(F; endgame_options = options)))
    A = System([x^2 - p], [x], [p])
    it = solve(
        A, [[-1], [1]]; p₁ = [1], p₀ = [4], endgame_options = options,
        tearing = :none, iterator_only = true
    )
    later = solve(A, it; p₁ = [4], p₀ = [9], iterator_only = true)
    @test length(later) == 2
    @test all(r -> r.status === :invalid_start && isempty(r.attempts), later)
    @test ncertified(certify(A, later, [9])) == 0
end

@testset "Numerical traces and duplicate classes" begin
    H = HomotopyContinuation.HCCompat
    @var x y p
    circle, cubic = x^2 + y^2 - 1, y - x^3 + 2x - 1
    F = System([circle * cubic], [x, y])
    W = only(H.regeneration(F; seed = 0x2d4c1a73))
    P = solutions(W)
    @test H.membership([P[1], ComplexF64[10.0, 10.0]], W) == [true, false]
    C = System([circle], [x, y])
    a = findall(q -> abs(only(C(q))) < 1.0e-8, P)
    b = setdiff(eachindex(P), a)
    @test length(a) == 2 && length(b) == 3
    @test H.trace_test(W, P[a]) < 1.0e-6
    @test H.trace_test(W, P[b]) < 1.0e-6
    @test H.trace_test(W, P[b[1:2]]) > 1.0e-6
    @test H.trace_test(W) < 1.0e-6
    @test sort(degree.(decompose([W]))) == [2, 3]
    partial = P[[first(a), b[1], b[2]]]
    @test H.trace_test(W, partial) > 1.0e-6
    recovered = H.monodromy_solve(
        F, partial, H.linear_subspace(W);
        seed = 0x2d4c1a73, threading = false, max_loops_no_progress = 20
    )
    @test is_success(recovered)
    @test nsolutions(recovered) == 5
    lines = System([(x - 2y) * (x + y - 3) * circle], [x, y])
    pieces = decompose(H.regeneration(lines; seed = 0x5be0f3a1))
    @test sort(degree.(pieces)) == [1, 1, 2]
    @test all(V -> H.trace_test(V) < 1.0e-6, pieces)

    # Repeated points and distinct roots with the same absolute value.
    A = System([x^2 - p], [x], [p])
    d = H.distinct_certified_solutions(
        A, [[1.0], [-1.0], [1.0]], [1.0];
        batch_size = 1, threading = false
    )
    @test H.stats(d) == (processed = 3, certified_distinct = 2, duplicates = 1, not_certified = 0)
    @test sort(real.(only.(solutions(d)))) ≈ [-1, 1]
    @test distinctness_proven(d)
    d2 = H.distinct_certified_solutions(A, [[-1.0], [1.0]], [1.0]; threading = true)
    merge!(d, d2)
    @test length(d) == 2 && nduplicates(d) == 3
    Q = System([x^2 - p * y^2], [x, y], [p])
    S = Solver(Q; start_parameters = [1], target_parameters = [4], seed = 13)
    for it in (false, true)
        R = solve(S, [[3, 3], [-5, 5]]; iterator_only = it)
        @test sort([real(q[1] / q[2]) for q in solutions(R)]) ≈ [-2, 2]
    end
    # UniquePoints is intentionally excluded from HCCompat.
    @test !(:UniquePoints in names(H))
    @test !(:search_in_radius in names(H))
    @test !(:add! in names(H))
end

@testset "Recover the missing circle and cubic witnesses through HCCompat" begin
    H = HomotopyContinuation.HCCompat
    @var x y
    circle, cubic = x^2 + y^2 - 1, y - x^3 + 2x - 1
    F = System([circle * cubic], [x, y])
    opts = (; seed = 0x2d4c1a73, threading = false, show_progress = false)
    W = only(H.regeneration(F; opts...))
    C = System([circle], [x, y])
    pts = solutions(W)
    a = findall(p -> abs(only(C(p))) < 1.0e-8, pts)
    b = setdiff(eachindex(pts), a)
    partial = H.WitnessSet(F, H.linear_subspace(W), pts[[first(a), b[1], b[2]]])
    parts = H.decompose(partial; opts...)
    @test sort(degree.(parts)) == [2, 3]
    @test all(V -> is_irreducible(V) === true && trace_test(V) < 1.0e-6, parts)
    @test degree(partial) == 3
end
