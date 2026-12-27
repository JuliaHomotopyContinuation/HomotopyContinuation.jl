using Test, HomotopyContinuation, HomotopyContinuation.ModelKit, Random

@testset "Native curved graph edges" begin
    @var x p
    a, b = 1 - 0.25im, -1 - 0.25im
    v = [a^(1 / 3)]
    F = System([x^3 - p], [x], [p])
    sampler = (rng, base) -> [b]
    # The line below zero and the arc above it give a single 3-cycle.
    for edges_per_pair in (2, 3), workers in (1, 2)
        opts = (;
            graph = :arc_grid, max_active_nodes = 2, edges_per_pair, workers,
            parameter_sampler = sampler, seed = 31, tearing = :none,
            stopping = :rounds, max_loops_no_progress = 2, progress = false,
        )
        r = monodromy_solve(F, v, [a]; opts..., expected = 3)
        @test is_complete(r) && nsolutions(r) == 3
        @test r.parameters == [a]
        @test ndistinct_certified(certify(F, solutions(r), [a])) == 3
        @test iszero(r.statistics.tracking_failures)
        direct = monodromy_solve(F, v, [a]; opts..., record_permutations = true)
        @test nsolutions(direct) == 3
        @test any(
            π -> isperm(π) && all(i -> π[i] != i, 1:3),
            eachcol(permutations(direct; reduced = false))
        )
        mktempdir() do dir
            # A checkpoint must keep the original direction and shape of each path.
            store = joinpath(dir, "state")
            args = (; opts..., checkpoints = store, checkpoint_interval = 0)
            paused = monodromy_solve(
                F, v, [a]; args...,
                stop_callback = (_, _, s) -> s.tracked_paths >= 2
            )
            @test paused.status === :callback_stop
            initial = Ref(-1)
            resumed = monodromy_solve(
                F, v, [a]; args...,
                stop_callback = (_, _, s) -> begin
                    initial[] == -1 && (initial[] = s.tracked_paths)
                    false
                end
            )
            @test initial[] >= 2
            @test nsolutions(resumed) == 3
            if workers == 1
                @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
                @test solutions(resumed) == solutions(direct)
            end
        end
    end

    # The inverse must retrace the same arc, also for strict collision repair.
    rng = Xoshiro(31)
    opts2 = MonodromyOptions(graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 2, parameter_sampler = sampler)
    opts3 = MonodromyOptions(graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3, parameter_sampler = sampler)
    base = ComplexF64[a]
    G = HomotopyContinuation.Monodromy._build_initial_graph(
        1, base, opts2, rng; pool_mode = :certified, cert_level = :mild,
        auto_escalate_arb = false, F_cert = InterpretedSystem(F), homogeneous_p = false,
        graph_kind = :arc_grid, protected_node = 1
    )
    G3 = HomotopyContinuation.Monodromy._build_initial_graph(
        1, base, opts3, rng; pool_mode = :certified, cert_level = :mild,
        auto_escalate_arb = false, F_cert = InterpretedSystem(F), homogeneous_p = false,
        graph_kind = :arc_grid, protected_node = 1
    )
    @test G3.bends == [0.0, -2.0, 2.0]
    @test G3.round_cycles == 2
    HomotopyContinuation.Monodromy._augment_graph!(G3, opts3, rng, base)
    @test G3.bends[G3.active_edge_ids] == [0.0, -2.0, 2.0]
    @test G.active_node_ids == [1, 2]
    @test G.bends == [0.0, -2.0]
    for node in G.nodes
        for k in 1:2
            push!(node.pool.points, ComplexF64[only(node.p)^(1 / 3) * cis(2π * k / 3)])
            push!(node.pool.orbit_rep_point, k)
        end
    end
    for fwd in (true, false)
        e = G.edges[2] = HomotopyContinuation.Monodromy.MonodromyEdge(2, 1, 2, 2, 2)
        HomotopyContinuation.Monodromy._record_edge_match!(e, fwd, 1, 1, false)
        @test HomotopyContinuation.Monodromy._record_edge_match!(e, fwd, 2, 1, false)
        job = HomotopyContinuation.Monodromy._checkout_repair_job!(G, 48)
        @test job.is_repair && job.is_fwd == fwd
        @test job.bend == (fwd ? -2.0 : 2.0)
        @test job.src_oids == [1, 2]
        @test isempty(G.edges[1].repair_queue)
    end
    HomotopyContinuation.Monodromy._augment_graph!(G, opts2, rng, base)
    @test length(G.active_node_ids) == 2 && length(G.active_edge_ids) == 2
    @test G.bends == [0.0, -2.0]
end
