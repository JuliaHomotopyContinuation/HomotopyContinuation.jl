using Test, Random, HomotopyContinuation, HomotopyContinuation.ModelKit

@testset "Monodromy worker storage" begin
    @testset "Chunk snapshots and repair order" begin
        p = ComplexF64[1]
        pool = HomotopyContinuation.FiberPool(1, p)
        append!(pool.points, [ComplexF64[i] for i in 1:4])
        append!(pool.orbit_rep_point, 4:-1:1)
        batch = HomotopyContinuation.Monodromy._ChunkStarts(4)
        append!(batch.ids, 1:4)
        HomotopyContinuation.Monodromy._load_starts!(batch, pool)
        buffers = copy(batch.points)
        @test buffers == reverse(pool.points)
        batch.points[1][1] = -1
        @test pool.points[4] == [4]
        resize!(batch.ids, 1)
        HomotopyContinuation.Monodromy._load_starts!(batch, pool)
        @test batch.points == [[4]]
        append!(batch.ids, 2:4)
        HomotopyContinuation.Monodromy._load_starts!(batch, pool)
        @test all(batch.points[i] === buffers[i] for i in 1:4)
        @test (@allocated HomotopyContinuation.Monodromy._load_starts!(batch, pool)) == 0

        opts = MonodromyOptions(graph = :K4)
        G = HomotopyContinuation.Monodromy._build_initial_graph(
            1, p, opts, Random.Xoshiro(42);
            pool_mode = :kantorovich, cert_level = :mild, auto_escalate_arb = false,
            F_cert = nothing, homogeneous_p = false, graph_kind = :K4, protected_node = 1
        )
        G.nodes[1].pool = pool
        edge = G.edges[1]
        edge.γ_u = 1.0 + 1.0im
        append!(edge.repair_queue, [(true, 1), (false, 1), (true, 2), (true, 3)])
        job = HomotopyContinuation.Monodromy._checkout_repair_job!(G, 2, batch)
        @test job.eid == 1 && job.is_fwd && job.is_repair
        @test job.src_oids == [1, 2] && job.starts == [[4], [3]]
        @test job.p_src == [1 + im] && job.p_dst == G.nodes[2].p
        @test edge.repair_queue == [(false, 1), (true, 3)]
        @test job.p_dst !== G.nodes[2].p
        # The next checkout reuses both parameter arrays in the other direction.
        push!(G.nodes[2].pool.points, ComplexF64[7])
        push!(G.nodes[2].pool.orbit_rep_point, 1)
        back = HomotopyContinuation.Monodromy._checkout_repair_job!(G, 2, batch)
        @test !back.is_fwd && back.starts == [[7]]
        @test back.p_src === job.p_src && back.p_dst === job.p_dst
        @test back.p_src == G.nodes[2].p && back.p_dst == [1 + im]
        @test edge.repair_queue == [(true, 3)]
    end

    @testset "Endpoint lifetime and batch slot reuse" begin
        @var x p
        F = InterpretedSystem(System([x^2 - p], [x], [p]))
        a, b = ComplexF64[1], ComplexF64[4]
        opts = TrackerOptions()
        w = only(HomotopyContinuation.Monodromy._make_monodromy_workers(F, a, opts, opts, true, 1, nothing, false))
        m = HomotopyContinuation.HCCore.BATCH_CHUNK
        starts = [ComplexF64[isodd(i) ? 1 : -1] for i in 1:m]
        HomotopyContinuation.Monodromy._worker_track_chunk!(w, starts, a, b, false)
        xs = [r.x for r in w.sink.results]
        @test all(i -> xs[i] ≈ 2 .* starts[i], 1:m)
        @test all(i -> xs[i] !== starts[i], 1:m)
        @test length(Set(objectid.(xs))) == m
        # Keep a pool entry and a certificate across subsequent chunks.
        prep = HomotopyContinuation.Monodromy._prepare_candidate(
            :certified, :mild, false, true, [1.0], true,
            w.cc, w.dc, xs[1], nothing, b
        )
        @test prep.ok && prep.cert.certified
        pool = HomotopyContinuation.FiberPool(1, b)
        @test first(HomotopyContinuation.Monodromy._commit_candidate!(pool, prep, 1, w.cc, w.cand_buf)) == :new
        box = copy(prep.cert.uniqueness)
        @test only(box).r >= 1.0e-8
        HomotopyContinuation.Monodromy._worker_track_chunk!(w, starts[1:11], a, b, true)
        HomotopyContinuation.Monodromy._worker_track_chunk!(w, starts, a, ComplexF64[9], false)
        @test all(i -> w.sink.results[i].x === xs[i], 1:m)
        @test all(i -> xs[i] ≈ 3 .* starts[i], 1:m)
        again = HomotopyContinuation.Monodromy._prepare_candidate(
            :certified, :mild, false, true, [1.0], true,
            w.cc, w.dc, xs[1], nothing, ComplexF64[9]
        )
        @test again.ok && again.cert.certified
        @test only(pool.points) ≈ [2]
        @test only(pool.certs).solution ≈ [2]
        @test only(pool.certs).uniqueness == box
        @test again.cert.uniqueness !== prep.cert.uniqueness
        # Force refinement after the initial Krawczyk check fails.
        rough = ComplexF64[3]
        quick = HomotopyContinuation.Certification.certify_endpoint!(
            w.cc, rough, b, 1; level = :mild,
            pre_refined = true, refine_solution = false
        )
        @test !quick.certified
        c = HomotopyContinuation.Certification.certify_endpoint!(w.cc, rough, b, 1; level = :mild, pre_refined = true)
        @test c.certified && c.solution ≈ [2]
        @test rough == [3]
    end

    @testset "Ordinary solve retains the endpoint" begin
        sink = HomotopyContinuation.HCCore.FirstPassSink(Vector{HomotopyContinuation.PathResult}(undef, 1))
        st = HomotopyContinuation.TrackState(ComplexF64[2], 0.1)
        HomotopyContinuation.HCCore._emit_endpoint!(sink, 1, st, :success, 0.0)
        st.x[1] = -2
        @test only(only(sink.records).attempts).x == [2]
    end
end

@testset "Monodromy edge scores use at most one full SIMD batch" begin
    hc = HomotopyContinuation
    w = hc.HCCore.BATCH_W
    e = hc.Monodromy.MonodromyEdge(1, 1, 2, 2w, 2w)
    for fwd in (true, false)
        arr = fwd ? e.fwd : e.bwd
        pending = fwd ? e.pending_fwd : e.pending_bwd
        original = copy(pending)
        arr[1:(w - 1)] .= -1
        @test hc.Monodromy._edge_pending_count(e, fwd) == w + 1
        @test hc.Monodromy._edge_pending_count(e, fwd, w) == w
        arr[w:(w + 1)] .= 1
        @test hc.Monodromy._edge_pending_count(e, fwd, w) == w - 1
        # A repair can release an entry previously skipped by the count.
        arr[w] = 0
        @test hc.Monodromy._edge_pending_count(e, fwd, w) == w
        @test pending == original
    end
end

@testset "Reserve the reverse direction until edge matches are known" begin
    hc = HomotopyContinuation
    opts = MonodromyOptions(graph = :arc_grid, expected = 20, workers = 4)
    for fwd in (true, false)
        G = hc.Monodromy._build_initial_graph(
            1, ComplexF64[1], opts, Random.Xoshiro(42);
            pool_mode = :kantorovich, cert_level = :mild, auto_escalate_arb = false,
            F_cert = nothing, homogeneous_p = false, graph_kind = :arc_grid, protected_node = 1
        )
        for node in G.nodes
            append!(node.pool.points, [ComplexF64[i] for i in 1:4])
            append!(node.pool.orbit_rep_point, 1:4)
        end
        e = G.edges[1]
        hc.Monodromy._edge_sync_node_size!(e, fwd, 4)
        @test hc.Monodromy._pop_edge_batch!(e, fwd, 2) == [1, 2]
        hc.Monodromy._edge_sync_node_size!(e, !fwd, 4)
        # Another worker can take a disjoint batch in the same direction.
        job = hc.Monodromy._checkout_edge_job!(G, opts, 2)
        @test job.eid == 1 && job.is_fwd == fwd && job.src_oids == [3, 4]
        @test isnothing(hc.Monodromy._checkout_edge_job!(G, opts, 2))
        # Work on other edges and strict repairs can still proceed.
        other = G.edges[2]
        hc.Monodromy._edge_sync_node_size!(other, !fwd, 1)
        @test hc.Monodromy._checkout_edge_job!(G, opts, 2).eid == 2
        push!(e.repair_queue, (!fwd, 3))
        @test hc.Monodromy._checkout_repair_job!(G, 2).is_repair
        for (src, dst) in ((1, 2), (2, 1))
            hc.Monodromy._record_edge_match!(e, fwd, src, dst, false)
        end
        if fwd
            e.inflight_fwd -= 2
        else
            e.inflight_bwd -= 2
        end
        @test isnothing(hc.Monodromy._checkout_edge_job!(G, opts, 2))
        # Assume the other two paths failed. Only unmatched reverse starts remain.
        (fwd ? e.fwd : e.bwd)[3:4] .= -2
        e.inflight_fwd = e.inflight_bwd = 0
        reverse_job = hc.Monodromy._checkout_edge_job!(G, opts, 4)
        @test reverse_job.eid == 1 && reverse_job.is_fwd == !fwd
        @test reverse_job.src_oids == [3, 4]
    end
end
