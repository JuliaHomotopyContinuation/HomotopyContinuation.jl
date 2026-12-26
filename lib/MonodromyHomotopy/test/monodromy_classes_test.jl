using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, LinearAlgebra

@testset "Monodromy on solution classes" begin
    @var x y p q
    @testset "Class comparison without symmetry generators" begin
        # The intermediate value y has two choices. Each has three preimages.
        F = System([y - x^3 + x, (x^3 - x)^2 - p], [x, y], [p])
        same = (u, v) -> isapprox(u[2], v[2]; atol = 1.0e-8)
        @test HomotopyContinuationCore._maybe_tear_system(F; mode = :aggressive).core_var_indices == [1]
        for graph in (:K4, :petal)
            r = monodromy_solve(
                F; same_class = same, expected_classes = 2,
                graph, seed = 21, workers = 2, tearing = :aggressive
            )
            @test is_complete(r)
            @test r.duplicate_check === :class
            @test !r.expand_orbits && isnothing(r.symmetry)
            @test nclasses(r) == norbits(r) == nsolutions(r) == 2
            @test ndistinct_certified(certification(r)) == 2
            @test !same(solutions(r)...)
            @test all(z -> norm(F(z, parameters(r)), Inf) < 1.0e-9, solutions(r))
            @test_throws ArgumentError verify_completeness(r)
        end
    end

    # Class membership means equality up to swapping x and y. Eliminating
    # either variable cuts the cycle. Test all three products on one fiber.
    F = System([x + y - p, (x * y)^3 - q], [x, y], [p, q])
    P = ComplexF64[1 + 3im, 2im]
    products = [P[2]^(1 / 3) * cis(2π * k / 3) for k in 0:2]
    starts = [ComplexF64[(P[1] + s * sqrt(P[1]^2 - 4a)) / 2 for s in (-1, 1)] for a in products]
    pairs = vcat(starts, reverse.(starts))
    blocks = block_permutation_classes([1:1, 2:2])
    @test length(HomotopyContinuationCore._maybe_tear_system(F).core_var_indices) == 1
    @testset "Full coordinates at each node, with and without tearing" begin
        function same(u, v, param)
            @assert length(u) == length(v) == 2
            @assert sum(u) ≈ param[1] && sum(v) ≈ param[1]
            @assert prod(u)^3 ≈ param[2] && prod(v)^3 ≈ param[2]
            blocks(u, v)
        end
        for tearing in (:safe, :none), compare in (same, blocks)
            r = monodromy_solve(
                F, pairs, P; same_class = compare,
                target_solutions_count = 3, seed = 9, workers = 1, tearing
            )
            @test is_complete(r) && nclasses(r) == 3
            @test r.statistics.tracked_paths == 0
            @test r.tearing == tearing
            @test all(u -> count(v -> blocks(u, v), solutions(r)) == 1, starts)
            @test ndistinct_certified(certification(r)) == 3
        end
        for graph in (:K4, :petal), compare in (same, blocks)
            r = monodromy_solve(
                F, first(starts), P; same_class = compare,
                expected_classes = 3, graph, seed = 41, workers = 2,
                record_permutations = true, max_loops_no_progress = 12
            )
            @test is_complete(r) && nclasses(r) == 3
            @test all(u -> count(v -> blocks(u, v), solutions(r)) == 1, starts)
            @test ndistinct_certified(certification(r)) == 3
            @test all(z -> length(z) == 2, solutions(r))
        end
        # No expansion, even for ten factorial possible orderings.
        large = block_permutation_classes([(14i + 1):(14i + 14) for i in 0:9])
        v = ComplexF64.(1:140)
        @test large(v, circshift(v, 14))
        @test !large(v, circshift(v, 1))
        @test block_permutation_classes([1:1, 2:2]; atol = 1.0, rtol = 0)([1, 0], [0, 2])
    end

    @testset "Class index restart" begin
        store = MemoryCheckpoints()
        opts = (;
            same_class = blocks, seed = 41, workers = 1, graph = :petal,
            checkpoints = store, checkpoint_interval = 0, max_loops_no_progress = 6,
        )
        stopped = monodromy_solve(
            F, first(starts), P; opts...,
            stop_callback = (_, _, s) -> s.tracked_paths >= 3
        )
        @test stopped.status == :callback_stop
        entry = HomotopyContinuationCore.Checkpoints._read_rolling(store, only(keys(store.records)))
        pool = only(entry.value.nodes).pool
        @test pool.n == 1 && all(z -> length(z) == 1, pool.points)
        @test !hasproperty(pool, :class_index)
        count_at_restart = Ref(-1)
        resumed = monodromy_solve(
            F, first(starts), P; opts...,
            stop_callback = (_, _, s) -> begin
                count_at_restart[] < 0 && (count_at_restart[] = s.tracked_paths)
                false
            end
        )
        @test count_at_restart[] >= 3
        @test nclasses(resumed) == 3
        @test all(u -> count(v -> blocks(u, v), solutions(resumed)) == 1, starts)
        @test ndistinct_certified(certification(resumed)) == 3
    end

    @testset "Reject a loss of classes on return" begin
        # Deliberately break the contract at the real target. The two
        # certified roots must not yield a complete two-class result.
        f = System([x^2 - p], [x], [p])
        r = monodromy_solve(
            f, [[1], [-1]], [1];
            same_class = (u, v, t) -> t[1] == 1 || u ≈ v,
            expected_classes = 2, seed = 3, workers = 1, graph = :K4,
            record_permutations = true, parameter_sampler = (rng, t) -> ComplexF64[im]
        )
        @test r.status === :incomplete_return
        @test nsolutions(r) == nclasses(r) == ndistinct_certified(certification(r)) == 1
        @test orbits(r) == [[1]] && isempty(permutations(r; reduced = false))
    end

    @testset "Apply the custom distance at the requested parameters" begin
        # The projection x ↦ x(x² - 1) separates the two roots away from
        # p = 1. Both roots project to zero when we return to p = 1.
        f = System([x^2 - p], [x], [p])
        project(u) = u[1] * (u[1]^2 - 1)
        dist(u, v) = abs(project(u) - project(v))
        r = monodromy_solve(
            f, [[1.0]], [1.0]; distance = dist,
            target_solutions_count = 2, seed = 0xb3910c5b151c5aaa, workers = 1,
            graph = :K4, max_loops_no_progress = 3, show_progress = false
        )
        @test r.status === :incomplete_return && !is_complete(r)
        @test nsolutions(r) == length(unique_points(solutions(r); distance = dist)) == 1
        @test ndistinct_certified(certification(r)) == 1
        @test solution(only(results(r))) == only(solutions(r))
        @test orbits(r) == [[1]]
    end

    @testset "Option contracts" begin
        @test MonodromyOptions(same_class = blocks).tearing === :safe
        @test MonodromyOptions(distance = (u, v) -> norm(u - v)).tearing === :none
        @test_throws ArgumentError MonodromyOptions(same_class = identity)
        @test_throws ArgumentError MonodromyOptions(expected_classes = 1)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, expected_classes = 0)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, expand_orbits = true)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, group_action = reverse)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, duplicate_check = :certified)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, distance = norm)
        @test_throws ArgumentError MonodromyOptions(same_class = blocks, expected_classes = 2, expected = 1)
        @test_throws ArgumentError block_permutation_classes([1:2, 2:3])
        @test_throws ArgumentError block_permutation_classes([1:2]; rtol = -1)
        @test_throws DimensionMismatch monodromy_solve(F; same_class = block_permutation_classes([1:3]))
    end
end
