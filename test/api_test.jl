# The interface from the perspective of a user, with the names and conventions of v2.
_shown(x) = sprint(show, MIME"text/plain"(), x)
function _message(f)
    try
        f()
    catch err
        return err isa ArgumentError ? err.msg : "unexpected $(typeof(err))"
    end
    return "no error"
end

@testset "Data of a path" begin
    @var x y
    R = solve([(x - 1)^2 * (x + 2), y - x]; seed = 1, show_progress = false)
    s, r = only(singular(R)), only(nonsingular(R))
    @test multiplicity(s) == 2 && multiplicity(r) == 1
    @test cond(s) > 1.0e8 && 1 <= cond(r) < 1.0e3
    @test residual(r) < 1.0e-10 && accuracy(r) < 1.0e-10
    @test steps(r) == accepted_steps(r) + rejected_steps(r) > 0
    @test winding_number(r) in (nothing, 1)
    @test last_path_point(r) isa Tuple{Vector{ComplexF64}, Float64}
    @test length(real(R)) == 2
    @test occursin("[-2.0, -2.0]", string(r)) && occursin("condition_jacobian", _shown(r))
    # An overdetermined system has a rectangular Jacobian matrix.
    @test 1 <= cond(only(nonsingular(solve([x^2 - 1, x - 1]; show_progress = false)))) < 10
end

@testset "Data of a certificate" begin
    @var x
    C = certify([x^2 + 1], [[1.0im], [-1.0im], [1.0im]]; show_progress = false)
    @test length(distinct_certificates(C)) == length(distinct_solutions(C)) == 2
    c = first(certificates(C))
    @test is_complex(c) && !is_real(c)
    @test solution_candidate(c) ≈ solution_approximation(c) ≈ [1.0im]
    I = certified_solution_interval(c)
    @test size(I) == (1, 1) && Arblib.contains(I[1, 1], Arblib.Acb(0, 1))
    @test !is_complex(first(certificates(certify([x^2 - 1], [[1.0]]; show_progress = false))))
    bad = first(certificates(certify([x^2], [[0.0]]; show_progress = false)))
    @test !is_certified(bad) && isnothing(certified_solution_interval(bad)) &&
        isnothing(solution_approximation(bad)) && !is_complex(bad)
end

@testset "Keywords" begin
    @var x a
    F = [x^2 - 1]
    A = System([x^2 - a]; parameters = [a])
    par = (; start_parameters = [1], target_parameters = [4])
    for f in (
            () -> solve(F; show_progres = false),
            () -> solve(F; show_progres = false, stop_early_cb = _ -> false),
            () -> solve(A, [[1.0]]; par..., show_progres = false),
            () -> certify(F, [[1.0]]; show_progres = false),
            () -> nid(F; show_progres = false),
            () -> witness_set(F; dim = 0, show_progres = false),
            () -> monodromy_solve(A; target_solution_count = 2, show_progress = false),
        )
        msg = _message(f)
        @test occursin("does not accept", msg)
        @test occursin("Did you mean `show_progress`?", msg) || occursin("`target_solutions_count`?", msg)
    end
    @test occursin("Did you mean `max_steps`?", _message(() -> solve(F; tracker_options = (; max_step = 3))))
    @test occursin("does not accept", _message(() -> solve(F; endgame_options = (; abc = 3))))
    @test !occursin("Did you mean", _message(() -> solve(F; abc = 3)))
    @test occursin("target_parameters = p", _message(() -> solve(A)))
    @test occursin("target_parameters = p", _message(() -> solve(A, [1])))
    @test nsolutions(solve([x^2 - x]; only_non_zero = true, show_progress = false)) == 1
    # The v2 names in `endgame_options`
    R = solve([(x - 1)^2 * (x + 2)]; endgame_options = (; only_nonsingular = true), show_progress = false)
    @test nsolutions(R) == 1 && R.targets === :regular
    @test startswith(_shown(R), "Result with 1 solution\n") && occursin("2 paths to singular", _shown(R))
    @test nsolutions(solve(A, [[1.0]]; par..., endgame_options = (; endgame_start = 0.05))) == 1
end

@testset "Short calls" begin
    @var x y t a
    @test nsolutions(solve(x^2 - 1; show_progress = false)) == 2
    F = System([x^2 + y^2 - 1])
    L = LinearSubspace([1.0 1.0], [0.5])
    @test nsolutions(solve(F, L; show_progress = false)) == 2
    @test F[1] == F[end] == only(collect(F))
    T = Tracker(Homotopy([x^2 - (4 - 3t)], [x], t); options = (; max_steps = 500))
    @test solution(track(T, [1.0], 1, 0)) ≈ [2]
    @test solution(track(T, [1.0], 1, 0.5)) ≈ [sqrt(2.5)]
    A = System([x^2 - a]; parameters = [a])
    M = monodromy_solve(A; target_solutions_count = 2, show_progress = false)
    @test length(M) == 2 && M[1] == first(M) && M[end] == last(collect(M))
    @test verify_solution_completeness(A, M) === verify_solution_completeness(M) === true
    @test ncertified(certify(M; show_progress = false, threading = false)) == 2
    M = monodromy_solve(A; group_actions = GroupActions(s -> -s), show_progress = false)
    @test nclasses(M) == 1
    @test GroupActions(s -> (s * s,), s -> (2s, -s, 5s))(3) |> sort == sort([3, 9, 6, -3, 15, 18, -9, 45])
    G = SymmetricGroup(3)
    @test length(G) == 6 && allunique(collect(G)) && string(G) == "SymmetricGroup(3)"
    E, c = support_coefficients(System([x^2 + 3x * y - 1, y]))
    @test E == [[2 1 0; 0 1 0], [0; 1;;]] && c == [[1, 3, -1], [1]]
end

@testset "Witness sets and subspaces" begin
    @var x y
    W = witness_set([x * y]; projective = false, show_progress = false)
    @test trace_test(W; show_progress = false) < 1.0e-8
    @test degree(intersect(W, x - 1; show_progress = false)) == 1
    @test length(intersect_witness_sets(W, x - 1; show_progress = false)) == 1
    @test length(intersect_hypersurface(W, x - 1; show_progress = false)) == 1
    D = nid(x * y; projective = false, show_progress = false)
    @test length(D) == 2 && D[1] === first(D) && D[end] === last(collect(D))
    L = LinearSubspace([3.0 4.0], [5.0])
    s = _shown(L)
    @test occursin("1-dimensional affine subspace", s) && occursin("A: ", s) && occursin("b: ", s)
    @test occursin("ExtrinsicDescription", _shown(extrinsic(L)))
    @test occursin("Slice", _shown(slice(System([x * y]), L)))
end

@testset "Every important function has documentation" begin
    for name in (
            :solve, :monodromy_solve, :certify, :nid, :witness_set, :solutions, :real_solutions,
            :results, :nsolutions, :nreal, :path_results, :is_success, :newton, :paths_to_track,
            :PathResult, :Result, :TrackerResult, :Homotopy, :System, :Expression, :Variable, :total_degree, :polyhedral,
            :permutations, :certificates, :expand, Symbol("@var"), :track, :Tracker,
        )
        @test Base.Docs.hasdoc(HomotopyContinuation, name) ||
            Base.Docs.hasdoc(HomotopyContinuation.ModelKit, name)
    end
    @test startswith(string(@doc solve), "```\nsolve(F; options...)") ||
        occursin("Compute all isolated solutions", first(string(@doc solve), 600))
end

@testset "Homogeneous equations define projective varieties" begin
    @var x y z a b
    F = System([x^2 + y^2 - 5z^2], [x, y, z])
    opts = (; seed = 5, show_progress = false)
    for method in (:u_regeneration, :slices), sorted in (true, false, :randomized)
        @test degrees(nid(F; method, sorted, opts...)) == Dict(1 => [2])
    end
    @test degrees(nid(F; projective = false, opts...)) == Dict(2 => [2])
    @test isempty(nid(F; max_codim = 0, opts...))
    D = nid(F; opts...)
    W = only(D)
    @test W.projective && dim(W) == codim(W) == 1 && length(system(W)) == length(system(D)) == 1
    L = linear_subspace(W)
    @test is_linear(L) && all(p -> norm(L(p)) < 1.0e-10, solutions(W))
    @test trace_test(W) < 1.0e-8
    for c in (1, -3, 2im)
        @test c .* [1, 2, 1] in W && !(c .* [1, 1, 1] in W) && c .* [1, 2, 1] in D
    end
    @test_throws ArgumentError [0, 0, 0] in W
    @test degree(witness_set(W, LinearSubspace([1 1 1]))) == 2
    @test_throws ArgumentError witness_set(W, LinearSubspace([1 1 1], [1]))
    @test dim(witness_set(F, LinearSubspace([1 1 1]); show_progress = false)) == 1
    # A slice with constant terms cuts the affine cone.
    @test !witness_set(F, LinearSubspace([1 1 1; 1 2 3], [1, 2]); show_progress = false).projective
    @test degree(W ∩ (x - y)) == 2
    @test dim.(intersect_witness_sets(W, x - y)) == [0, 0]
    @test_throws ArgumentError W ∩ (x - 1)
    # The two witness sets are on different charts.
    V = only(nid([x - 2y + z]; seed = 9, show_progress = false))
    @test degree(W ∩ V) == 2
    @test dim.(intersect_witness_sets(W, V)) == [0, 0]
    @test size(tangent_space(W, [1, 2, 1]), 2) == 1
    # The node of a cubic.
    node = singular_locus([y^2 * z - x^3 - x^2 * z]; expected_rank = 1, opts...)
    @test [0, 0, 1] in only(node)
    @test_throws ArgumentError pseudo_witness_set(W, [x, y])

    M = monodromy_solve(F; dim = 1, opts...)
    @test nsolutions(M) == 2 && is_linear(parameters(M))
    @test nsolutions(solve(F, M; target_subspace = LinearSubspace([1 2 1]), show_progress = false)) == 2
    P = System([x^2 + a * x * y + b * y^2]; variables = [x, y], parameters = [a, b])
    for M in (monodromy_solve(P; opts...), monodromy_solve(P, [[4, 2]], [-3, 2]; opts...))
        @test nsolutions(M) == 2 && nsolutions(solve(M, [1, 2]; show_progress = false)) == 2
        @test verify_solution_completeness(P, M) === true
        @test ndistinct_certified(certify(P, M; show_progress = false)) == 2
    end
    # The line crosses the discriminant at a = -sqrt(8). A straight
    # restart can collide or reach a different start on the way back.
    for seed in (1, 3, 5, 13)
        M = monodromy_solve(P, [[4, 2]], [-3, 2]; seed, show_progress = false)
        R = solve(M, [1, 2]; verify = :all, show_progress = false)
        @test nsolutions(R) == 2
        @test all(r -> r.reverse === :ok, R.records)
        @test sort([imag(r.x[1] / r.x[2]) for r in R.records]) ≈ [-sqrt(7), sqrt(7)] / 2
    end
    H = [x^2 - y^2, x * y - y^2]
    R = solve(H; show_progress = false)
    @test nsolutions(R) == 1 && ndistinct_certified(certify(H, R; show_progress = false)) == 1
    @test nsolutions(solve([x^2, y^2]; show_progress = false)) == 0
    @test nsingular(solve([x^2, y^2]; projective = false, show_progress = false); counting_multiplicities = true) == 4
end

@testset "Random seeds" begin
    @var x y a
    F = System([x^2 + y^2 - 5, x * y - 2])
    R = solve(F; show_progress = false)
    @test seed(R) isa Integer && seed(R) != seed(solve(F; show_progress = false))
    @test occursin(string(sprint(show, seed(R))), sprint(show, MIME"text/plain"(), R))
    @test solutions(solve(F; seed = seed(R), threading = false, show_progress = false)) ≈ solutions(R)
    G = System([x^2 - a]; parameters = [a])
    @test seed(solve(G, [[1]]; start_parameters = [1], target_parameters = [2], show_progress = false)) isa Integer
    @test seed(solve([x^2 - 1], [x^2 - 2], [[1]]; seed = 4, show_progress = false)) == 4

    @testset "Examples of the documentation of version 2" begin
        @var x y a b c t
        F = System([x^2 + y^2 - 3, 2x^2 + 0.5x * y + 3y^2 - 2])
        G = System(im * [x^2 - 1, y^2 - 1])
        T = Tracker(StraightLineHomotopy(G, F))
        @test count(is_success, track.(T, [[1, 1], [-1, 1], [1, -1], [-1, -1]])) == 4

        S, starts = solver_startsolutions(F)
        @test nsolutions(solve(S, starts; show_progress = false)) == 4
        @test length(path_results(solve(S, starts[2:3]; show_progress = false))) == 2
        @test_throws ArgumentError solve(S, [[1, 1]]; show_progress = false)

        P = Tracker(
            parameter_homotopy(
                System([x^2 - a]; parameters = [a]);
                start_parameters = [1], target_parameters = [4]
            )
        )
        points = collect(iterator(P, [1.0]))
        @test first(points) == ([1.0], 1.0) && last(points)[1] ≈ [2] && last(points)[2] == 0
        @test all(((x, t),) -> x[1]^2 ≈ 4 - 3t, points)

        # All loops of the search are reported, not only those of the last round.
        c1, c2 = (x - 2)^2 + y^2 - 1, (x + 2)^2 + y^2 - 1
        for seed in 1:6
            M = monodromy_solve(
                [c1 * c2; a * x + b * y - c], [[1, 0]], [1, 1, 1]; seed,
                parameters = [a, b, c], permutations = true, show_progress = false
            )
            nsolutions(M) == 2 && @test [2, 1] in eachcol(permutations(M))
        end
        # The recorded permutations describe one labeling. Those of a cubic generate S₃.
        M = monodromy_solve(
            [x^3 + a * x + b]; parameters = [a, b],
            options = MonodromyOptions(target_solutions_count = 3, permutations = true), show_progress = false
        )
        @test nsolutions(M) == 3 && all(isperm, eachcol(permutations(M)))

        f = (x^2 + y^2 - 1) * ((x - 1)^2 + (y - 1)^2 - 1)
        N = NumericalIrreducibleDecomposition(decompose(regeneration([f]; show_progress = false); show_progress = false))
        @test degrees(N) == Dict(1 => [2, 2])
        H = on_affine_chart(System([x^2 - y^2]))
        @test size(H) == (2, 2) && nsolutions(solve(H; show_progress = false)) == 2
        @test distance([1, 2], [4, 6], EuclideanNorm()) ≈ 5 && distance([1, 2], [4, 6], InfNorm()) == 4
        @test length(unique_points([[1, 0], [1, 1.0e-3]]; distance = InfNorm(), atol = 1.0e-2)) == 1
        C = certify(F, [[1.0, 1.0], solutions(solve(F; show_progress = false))[1]]; show_progress = false)
        @test nnotcertified(C) + ncertified(C) == 2 && certificate_index(certificates(C)[2]) == 2
    end

end
