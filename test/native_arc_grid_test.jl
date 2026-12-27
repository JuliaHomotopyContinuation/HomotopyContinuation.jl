using Test, HomotopyContinuation, HomotopyContinuation.ModelKit, Random

@testset "Bounded parameter graphs" begin
    @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 1)
    @test_throws ArgumentError MonodromyOptions(graph = :arc_grid, edges_per_pair = 6)
    @test_throws ArgumentError MonodromyOptions(graph = :K4, edges_per_pair = 2)

    @testset "Node and edge slots" begin
        for g in (:arc_grid,), n in (2, 3, 4, 6), k in 1:5
            n == 2 && k == 1 && continue
            opts = MonodromyOptions(graph = g, max_active_nodes = n, edges_per_pair = k)
            rng = Xoshiro(45)
            p = ComplexF64[im]
            G = HomotopyContinuation.Monodromy._build_initial_graph(
                1, p, opts, rng; pool_mode = :kantorovich, cert_level = :mild,
                auto_escalate_arb = false, F_cert = nothing, homogeneous_p = false, graph_kind = g, protected_node = 1
            )
            @test length(G.nodes) == n
            @test G.round_cycles == length(G.edges) - length(G.nodes) + 1
            base = G.nodes[1]
            oldmax = maximum(e -> e.id, G.edges)
            for i in 1:12
                before = copy(G.edges)
                HomotopyContinuation.Monodromy._augment_graph!(G, opts, rng, p; stagnant_round = i)
                v = length(G.nodes)
                @test length(G.active_node_ids) == v <= n
                @test G.nodes[1] === base
                @test length(G.edges) == length(G.bends) == length(G.active_edge_ids) == binomial(v, 2) * k
                @test length(Set(e.id for e in G.edges)) == length(G.edges)
                @test count(e -> e.id > oldmax, G.edges) == (v - 1) * k
                @test all(j -> G.edges[j].id > oldmax || G.edges[j] === before[j], eachindex(G.edges))
                @test all(enumerate(G.edges)) do (slot, e)
                    slot in G.nodes[e.u].incident_edges && slot in G.nodes[e.v].incident_edges &&
                        HomotopyContinuation.Monodromy._edge_bend(G, slot, true) == -HomotopyContinuation.Monodromy._edge_bend(G, slot, false)
                end
                for u in 1:(v - 1), w in (u + 1):v
                    ids = findall(e -> minmax(e.u, e.v) == (u, w), G.edges)
                    @test G.bends[ids] == collect(HomotopyContinuation.Monodromy._ARC_BENDS[1:k])
                end
                oldmax = maximum(e -> e.id, G.edges)
            end
        end
    end

    # A single cubic cycle is known explicitly. Force repeated saturation
    # to exercise checkpoint restore after the scheduler has reused slots.
    @testset "Restart and permutations" begin
        @var x p
        a, b = 1 - 0.25im, -1 - 0.25im
        F = System([x^3 - p], [x], [p])
        v = ComplexF64[a^(1 / 3)]
        sampler = (rng, p) -> ComplexF64[b]
        for graph in (:arc_grid,)
            opts = (;
                graph, max_active_nodes = 3, edges_per_pair = 3, parameter_sampler = sampler,
                seed = 31, workers = 1, tearing = :none, max_loops_no_progress = 5,
                record_permutations = true, progress = false,
            )
            direct = monodromy_solve(F, v, [a]; opts...)
            @test nsolutions(direct) == 3
            @test iszero(direct.statistics.tracking_failures)
            @test any(π -> isperm(π) && all(i -> π[i] != i, 1:3), eachcol(permutations(direct; reduced = false)))
            store = MemoryCheckpoints()
            args = (; opts..., checkpoints = store, checkpoint_interval = 0)
            paused = monodromy_solve(F, v, [a]; args..., stop_callback = (_, _, s) -> s.stagnant_cycles >= 2)
            @test paused.status == :callback_stop
            first_seen = Ref(-1)
            resumed = monodromy_solve(
                F, v, [a]; args..., stop_callback = (_, _, s) -> begin
                    first_seen[] < 0 && (first_seen[] = s.tracked_paths)
                    false
                end
            )
            @test first_seen[] == paused.statistics.tracked_paths
            @test solutions(resumed) == solutions(direct)
            @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
            @test permutations(resumed; reduced = false) == permutations(direct; reduced = false)
        end
    end
end
