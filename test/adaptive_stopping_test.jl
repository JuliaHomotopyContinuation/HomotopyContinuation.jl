using Test, HomotopyContinuation, HomotopyContinuation.ModelKit, Random

@testset "Default stop rule for parameter graphs" begin
    @test MonodromyOptions().stopping === :connected
    @test MonodromyOptions().graph === :arc_grid
    @test MonodromyOptions().max_active_nodes == 3
    @test MonodromyOptions().edges_per_pair == 3
    @test MonodromyOptions(expected = 3).stopping === :rounds
    @test MonodromyOptions(target_solutions_count = 3).stopping === :rounds
    @test MonodromyOptions(reuse_loops = :none).graph === :petal
    @test MonodromyOptions(reuse_loops = :random).graph === :K4
    @test MonodromyOptions(graph = :K4).stopping === :rounds
    @test MonodromyOptions(edges_per_pair = 1).max_active_nodes == 3
    @test MonodromyOptions(max_active_nodes = 4).max_active_nodes == 4
    @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, stopping = :unknown)
    @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, stopping = :adaptive)
    for graph in (:arc_grid,)
        for edges_per_pair in 1:5
            opts = MonodromyOptions(; graph, edges_per_pair)
            @test opts.stopping === (edges_per_pair >= 3 ? :connected : :rounds)
            @test opts.max_loops_no_progress == (edges_per_pair >= 3 ? 40 : 5)
        end
        for counts in (
                (; expected = 12), (; target_solutions_count = 12),
                (; symmetry = SymmetryGroup(x -> -x), expected_orbits = 6),
                (; group_action = x -> -x, target_solutions_count = 6),
            )
            opts = MonodromyOptions(; graph, counts...)
            @test opts.stopping === :rounds
            @test opts.max_loops_no_progress == 20
        end
        @test MonodromyOptions(; graph, stopping = :rounds).max_loops_no_progress == 5
        @test MonodromyOptions(; graph, conjugation = true).stopping === :connected
    end

    # Unknown-count LinearSubspace slice monodromy uses :K4 with a 15-round stagnation budget.
    slice_opts = HomotopyContinuation.Monodromy._monodromy_options(nothing, :slice)
    @test slice_opts.graph === :K4
    @test slice_opts.stopping === :rounds
    @test slice_opts.max_loops_no_progress == 15
    @test HomotopyContinuation.Monodromy._monodromy_options(nothing, :slice; expected = 4).max_loops_no_progress == 5
    @test HomotopyContinuation.Monodromy._monodromy_options(nothing, :slice; stopping = :rounds).max_loops_no_progress == 5
    @test HomotopyContinuation.Monodromy._monodromy_options(nothing, :slice; max_loops_no_progress = 7).max_loops_no_progress == 7

    # Regression (Breiding 2608.01966 Eq. 1.2, seed 5): curve witness slice monodromy must
    # not stop prematurely at 5 stagnant cycles while the trace test still fails.
    @var bx by bz
    F_breiding = InterpretedSystem(
        System(
            [
                (bx * by - bx^2 - bz + 1) * (bx^4 + bx^2 - by - 1) * (bx - 3) * (bx - 5),
                (bx * by - bx^2 - bz + 1) * (bx^4 + bx^2 - by - 1) * (by - 3) * (by - 5),
                (bx * by - bx^2 - bz + 1) * (bz - 3) * (bz - 5),
            ]; variables = [bx, by, bz]
        )
    )
    rng_s5 = Random.Xoshiro(UInt64(5) + 0x1000)
    rand_subspace(3; codim = 2, rng = rng_s5)
    L1_s5 = rand_subspace(3; codim = 1, rng = rng_s5)
    A1_s5, b1_s5 = extrinsic(L1_s5)
    a1x, a1y, a1z = A1_s5[1, 1], A1_s5[1, 2], A1_s5[1, 3]
    zv = 3.0 + 0im
    c0 = (a1z * zv - a1y - b1_s5[1]) / a1y
    c1 = a1x / a1y
    Cmat = ComplexF64[0 0 0 -c0; 1 0 0 -c1; 0 1 0 -1.0; 0 0 1 0]
    xv0 = first(eigvals(Cmat))
    w1_s5 = ComplexF64[xv0, xv0^4 + xv0^2 - 1.0, zv]
    R_sl1 = monodromy_solve(F_breiding, w1_s5, L1_s5; workers = 1, seed = 5)
    @test is_complete(R_sl1)
    @test nsolutions(R_sl1) == 4
end

@testset "Connected monodromy stopping" begin
    @test MonodromyOptions().max_loops_no_progress == 40
    @test MonodromyOptions(stopping = :rounds).max_loops_no_progress == 5
    opts = MonodromyOptions(graph = :arc_grid, stopping = :connected, max_active_nodes = 2)

    # Supply exact permutations to isolate the stopping rule from tracking.
    function fixture(n, config = opts)
        G = HomotopyContinuation.Monodromy._build_initial_graph(
            1, ComplexF64[im], config, Xoshiro(45);
            pool_mode = :kantorovich, cert_level = :mild, auto_escalate_arb = false,
            F_cert = nothing, homogeneous_p = false, graph_kind = :arc_grid, protected_node = 1
        )
        for node in G.nodes
            node.pool.orbit_rep_point = collect(1:n)
        end
        for e in G.edges
            e.fwd = collect(1:n)
            e.bwd = copy(e.fwd)
        end
        e = G.edges[2]
        e.fwd = circshift(e.fwd, 1)
        e.bwd = invperm(e.fwd)
        G.edges[3].fwd[1:2] = G.edges[3].bwd[1:2] = [2, 1]
        stats = HomotopyContinuation.MonodromyStatistics()
        function draw(i)
            G.nodes[last(G.active_node_ids)].p[1] = i
            HomotopyContinuation.Monodromy._validation_decision!(G.validation, G, stats, n)
        end
        @test draw(1) == (:continue, true)
        G.round_start_best_orbits = n
        G, stats, draw
    end

    @testset "Accumulate only fresh, closed loop groups" begin
        @test MonodromyOptions(stopping = :connected).stopping === :connected
        @test_throws ArgumentError MonodromyOptions(graph = :K4, stopping = :connected)
        @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, stopping = :connected, expected_orbits = 3)
        @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, stopping = :connected, edges_per_pair = 2)
        connected = MonodromyOptions(graph = :arc_grid, stopping = :connected, max_active_nodes = 2)
        @test connected.max_loops_no_progress == 40

        # A cycle on all but one point and a transposition inside that
        # cycle. Two different omissions give a transitive subgroup.
        function omit!(G, omitted)
            n = length(G.edges[1].fwd)
            ids = filter(!=(omitted), collect(1:n))
            a, b = collect(1:n), collect(1:n)
            a[ids] = circshift(ids, 1)
            b[ids[1]], b[ids[2]] = ids[2], ids[1]
            G.edges[2].fwd = a
            G.edges[2].bwd = invperm(a)
            G.edges[3].fwd = b
            G.edges[3].bwd = invperm(b)
        end
        for (n, groups) in ((1000, 2), (100, 3))
            G, stats, draw = fixture(n, connected)
            for k in 1:groups
                omit!(G, 1)
                @test first(draw(2k)) == :continue
                @test G.validation.checks.mixed == k - 1
                @test length(G.validation.parent) == n
                omit!(G, n)
                @test first(draw(2k)) == :continue # same parameter, no credit
                @test G.validation.checks.clean == 2k - 1
                @test first(draw(2k + 1)) == (k == groups ? :stop : :continue)
                @test G.validation.checks.mixed == k
                @test isempty(G.validation.parent)
            end
        end

        G, stats, draw = fixture(1000, connected)
        omit!(G, 1)
        draw(2)
        buf = IOBuffer()
        HomotopyContinuation.Checkpoints.Serialization.serialize(buf, G.validation)
        G.validation = HomotopyContinuation.Checkpoints.Serialization.deserialize(seekstart(buf))
        omit!(G, 1000)
        @test first(draw(3)) == :continue
        @test G.validation.checks.mixed == 1
        draw(4)
        stats.tracking_failures += 1
        @test draw(5) == (:continue, false)
        @test isempty(G.validation.parent) && G.validation.checks.mixed == 0
        draw(6)
        clean_before = G.validation.checks.clean
        stats.jump_collisions_repaired += 1
        @test draw(7) == (:continue, false)
        @test !isempty(G.validation.parent) && G.validation.checks.clean == clean_before
        draw(8)
        G.edges[1].bwd[1] = 2
        @test draw(9) == (:continue, false)
        @test isempty(G.validation.parent)
        G.edges[1].bwd[1] = 1

        # A late gain resets the partition. Require an extra group and
        # more clean draws than the earlier gap without a discovery.
        G, stats, draw = fixture(1000, connected)
        omit!(G, 1)
        @test all(i -> first(draw(i)) == :continue, 2:5)
        G.round_start_best_orbits -= 1
        @test first(draw(6)) == :continue
        @test isempty(G.validation.parent)
        @test G.validation.checks.late_gain && G.validation.longest_gap == 4
        G.round_start_best_orbits += 1
        G.edges[2].fwd = circshift(collect(1:1000), 1)
        G.edges[2].bwd = invperm(G.edges[2].fwd)
        @test all(i -> first(draw(i)) == :continue, 7:10)
        @test first(draw(11)) == :stop

        # Do not combine two partial partitions at different nodes.
        # The local orbit numbers can coincide while the labels differ.
        G, stats, draw = fixture(1000, connected)
        omit!(G, 1)
        draw(2)
        reverse!(G.active_node_ids)
        for e in G.edges
            e.u, e.v = e.v, e.u
        end
        omit!(G, 1000)
        # A non-fresh parameter must invalidate the old partition too.
        @test first(HomotopyContinuation.Monodromy._validation_decision!(G.validation, G, stats, 1000)) == :continue
        @test isempty(G.validation.parent)
        G.nodes[1].p[1] = 3
        @test first(HomotopyContinuation.Monodromy._validation_decision!(G.validation, G, stats, 1000)) == :continue
        @test G.validation.anchor == 2 && G.validation.checks.mixed == 0
        @test HomotopyContinuation.Certification.uf_find(G.validation.parent, 1000) == 1000

        # A refresh can give a slot a new edge ID and can change the
        # first neighbor of the newest node. Select the common anchor.
        mesh = MonodromyOptions(
            graph = :arc_grid, stopping = :connected,
            edges_per_pair = 5, max_active_nodes = 3
        )
        G, stats, _ = fixture(1000, mesh)
        for k in 1:2
            HomotopyContinuation.Monodromy._refresh_mesh!(G, ComplexF64[10 + k], mesh)
            newest = last(G.active_node_ids)
            G.nodes[newest].pool.orbit_rep_point = collect(1:1000)
            for e in G.edges
                e.bwd = e.fwd = collect(1:1000)
            end
            slots = G.nodes[newest].incident_edges
            k0 = findfirst(id -> G.edges[id].u == 1, slots)
            left, right = G.edges[slots[k0 + 1]], G.edges[slots[k0 + 2]]
            left.fwd = circshift(collect(1:1000), 1)
            left.bwd = invperm(left.fwd)
            right.fwd[1:2] = [2, 1]
            @test first(HomotopyContinuation.Monodromy._validation_decision!(G.validation, G, stats, 1000)) ==
                (k == 1 ? :continue : :stop)
        end

        # A commuting pair cannot finish a partially connected group.
        G, stats, draw = fixture(1000, connected)
        omit!(G, 1)
        draw(2)
        G.edges[2].fwd = circshift(collect(1:1000), 1)
        G.edges[2].bwd = invperm(G.edges[2].fwd)
        G.edges[3].fwd = G.edges[3].bwd = collect(1:1000)
        @test all(i -> first(draw(i)) == :continue, 3:20)
        @test G.validation.checks.mixed == 0
        @test first(draw(21)) == :stop
    end

    @var x p
    F = System([x^3 - p], [x], [p])
    a = 1 - 0.25im
    v = ComplexF64[a^(1 / 3)]
    args = (;
        graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3, seed = 31,
        workers = 1, tearing = :none, stopping = :connected, progress = false,
    )
    direct = monodromy_solve(F, v, [a]; args...)
    @test direct.status == :heuristic_stop
    @test nsolutions(direct) == 3
    @test direct.statistics.stagnant_cycles == 20
    limited = monodromy_solve(F, v, [a]; args..., max_loops_no_progress = 1)
    @test limited.status == :inconclusive
    @test !is_complete(limited) && !is_heuristic_stop(limited)
    unreachable = monodromy_solve(F, v, [a]; args..., min_solutions = 4, timeout = 5.0)
    @test unreachable.status == :inconclusive
    @test unreachable.statistics.stagnant_cycles == 40
    repeated = monodromy_solve(F, v, [a]; args..., parameter_sampler = (_, _) -> ComplexF64[-1 - 0.25im])
    @test repeated.status == :inconclusive
    store = MemoryCheckpoints()
    save = (; args..., checkpoints = store, checkpoint_interval = 0)
    paused = monodromy_solve(F, v, [a]; save..., stop_callback = (_, _, s) -> s.stagnant_cycles >= 2)
    @test paused.status == :callback_stop
    resumed = monodromy_solve(F, v, [a]; save...)
    @test resumed.status == direct.status
    @test solutions(resumed) == solutions(direct)
    @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
end

@testset "Connected stopping with a graph restart" begin
    @var x p
    F = System([x^3 - p], [x], [p])
    a = 1 - 0.25im
    v = ComplexF64[a^(1 / 3)]
    args = (;
        graph = :arc_grid, max_active_nodes = 3, edges_per_pair = 3, seed = 31,
        workers = 1, tearing = :none, progress = false,
    )
    direct = monodromy_solve(F, v, [a]; args...)
    @test direct.status == :heuristic_stop && nsolutions(direct) == 3
    limited = monodromy_solve(F, v, [a]; args..., max_loops_no_progress = 1)
    @test limited.status == :inconclusive && !is_complete(limited)
    fixed = monodromy_solve(F, v, [a]; args..., stopping = :rounds, max_loops_no_progress = 1)
    @test fixed.status === :heuristic_stop
    @test fixed.statistics.stagnant_cycles == 1
    mktempdir() do dir
        opts = (; args..., checkpoints = dir, checkpoint_interval = 0)
        paused = monodromy_solve(F, v, [a]; opts..., stop_callback = (_, _, s) -> s.stagnant_cycles >= 2)
        @test paused.status == :callback_stop
        # A checkpoint made with the default uses the resolved rule.
        resumed = monodromy_solve(F, v, [a]; opts..., stopping = :connected)
        @test resumed.status == direct.status
        @test solutions(resumed) == solutions(direct)
        @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
    end
end

@testset "A cycle can hide a second factor ($rule)" for rule in (:connected,)
    # The first four draws move only the 101st roots around zero. The
    # fifth draw exposes both signs of y. All the endpoints are distinct.
    @var x y p q
    F = InterpretedSystem(System([x^101 - p, y^2 - q], [x, y], [p, q]))
    a = 1 - 0.25im
    draws = Ref(0)
    function sample(rng, params)
        i = (draws[] += 1)
        ComplexF64[-1 - 0.01i - 0.25im, i <= 4 ? a + 0.005i : -1 - 0.25im]
    end
    r = monodromy_solve(
        F, ComplexF64[a^(1 / 101), sqrt(a)], ComplexF64[a, a];
        graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3, stopping = rule,
        seed = 31, workers = 1, tearing = :none, parameter_sampler = sample, progress = false
    )
    @test draws[] >= 5
    @test nsolutions(r) == ndistinct_certified(certification(r)) == 202
    @test r.status == :heuristic_stop
    @test !is_complete(r)
end

@testset "Connected stop loses a solution on return ($rule)" for rule in (:connected,)
    @var x y p
    F = System([p * x^2 + x - 1, y - x - 1], [x, y], [p])
    r = monodromy_solve(
        F, [1.0, 2.0], [0.0]; graph = :arc_grid, max_active_nodes = 2,
        edges_per_pair = 3, stopping = rule, workers = 1, seed = 1, tearing = :none, progress = false
    )
    @test r.status == :incomplete_return
    @test !is_heuristic_stop(r)
    @test nsolutions(r) == 1
end
