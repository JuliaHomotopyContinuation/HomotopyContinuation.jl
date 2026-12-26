@testset "Batch index for certified roots" begin
    @var x y
    F = System([x^32 - 1, y^32 - 1], [x, y])
    roots = [cispi(k/16) for k = 0:31]
    points = [ComplexF64[a, b] for a in roots for b in roots]
    # Some unverified positions and repeated roots have nonconsecutive indices.
    xs = [points; reverse(points[1:4:end])]
    insert!(xs, 1, ComplexF64[0, 0])
    insert!(xs, 200, ComplexF64[0, 0])
    C = certify(F, xs; workers = 4)
    cs = certificates(C)
    reference = HomotopyContinuation.Certification._distinct_classes_sweep(cs)
    @test HomotopyContinuation.Certification._indexed_classes(cs) == reference == (C.classes, C.undecided)
    @test distinctness_proven(C) && ndistinct_certified(C) == 1024
    @test ncertified(C) == 1280 && length(duplicate_groups(C)) == 256
    @test C.classes[1] == C.classes[200] == 0
    @test C.classes[end] == 2

    function box(i, z, radius = 1e-14, uniqueness = radius)
        mid = ComplexF64(z)
        enc = [HomotopyContinuation.HomotopyContinuationCore.CDisk(mid, radius)]
        uniq = [HomotopyContinuation.HomotopyContinuationCore.CDisk(mid, uniqueness)]
        SolutionCertificate(i, true, true, 53, [mid], enc, uniq)
    end
    failed = SolutionCertificate(1, [0.0])
    blank = fill(failed, 1024)
    @test HomotopyContinuation.HomotopyContinuationCore.distinct_classes(blank) == (zeros(Int, 1024), Tuple{Int,Int}[])
    # Check closely straddling boxes across split thresholds.
    z = 0.5
    edges = [box(1, 0); box(2, z - 1e-13, 1e-12, 4e-12);
        box(3, z + 1e-13, 1e-12, 4e-12); blank]
    @test HomotopyContinuation.Certification._indexed_classes(edges) == HomotopyContinuation.Certification._distinct_classes_sweep(edges)
    @test HomotopyContinuation.HomotopyContinuationCore.distinct_classes(edges) == HomotopyContinuation.Certification._distinct_classes_sweep(edges)
    @test first(HomotopyContinuation.HomotopyContinuationCore.distinct_classes(edges))[3] == 2
    # Wide boxes are handled directly by box-aware PackedKDTree (via max_over).
    wide = [box(1, 0, 0.1, 0.25); box(2, 0.05); blank]
    @test HomotopyContinuation.Certification._indexed_classes(wide) == HomotopyContinuation.Certification._distinct_classes_sweep(wide)
    @test HomotopyContinuation.HomotopyContinuationCore.distinct_classes(wide) == HomotopyContinuation.Certification._distinct_classes_sweep(wide)
    # Preserve undecided overlaps, including the original pair order.
    pair = [box(1, 1, 1e-12); box(2, 1 + 1.5e-12, 1e-12); blank]
    @test HomotopyContinuation.Certification._indexed_classes(pair) == HomotopyContinuation.Certification._distinct_classes_sweep(pair)
    @test HomotopyContinuation.HomotopyContinuationCore.distinct_classes(pair) == HomotopyContinuation.Certification._distinct_classes_sweep(pair)
    @test length(last(HomotopyContinuation.HomotopyContinuationCore.distinct_classes(pair))) == 1
    # Tightly clustered boxes are split cleanly via gap-aware PackedKDTree.
    crowded = [box(k, 1 + k*1e-10) for k in 1:1024]
    @test HomotopyContinuation.Certification._indexed_classes(crowded) == (collect(1:1024), Tuple{Int,Int}[])
    @test HomotopyContinuation.HomotopyContinuationCore.distinct_classes(crowded) == (collect(1:1024), Tuple{Int,Int}[])

    # Regression: >32 bit-identical centers spilling to wide_ids keep ancestor subsize exact
    T_id = HomotopyContinuation.HomotopyContinuationCore.PackedKDTree(1; is_complex = true, has_radii = true)
    id_certs = [k <= 100 ? box(k, 1.5 - 2.5im, k * 1e-6) : box(k, k * 0.1, 1e-6) for k in 1:200]
    cand_id = Int[]
    for k in 1:200
        lu = HomotopyContinuation.Certification._kd_gather_cert_for_insert!(cand_id, T_id, id_certs[k].enclosure)
        HomotopyContinuation.Certification._kd_commit_cert_path!(T_id, id_certs, k, id_certs[k].enclosure, lu)
    end
    function check_subsize(T, u)
        nd = T.nodes[u]
        nd.left < Int32(0) && return Int(nd.right)
        s = check_subsize(T, nd.left) + check_subsize(T, nd.right)
        @test Int(nd.subsize) == s
        s
    end
    @test check_subsize(T_id, T_id.root) + length(T_id.wide_ids) == 200

    # Regression: FiberPool routes items whose scaled/offset radius overflows to Inf into wide_ids
    pool_k = HomotopyContinuation.FiberPool(2, ComplexF64[]; mode = :kantorovich)
    x_huge = ComplexF64[1e200, 1e200]
    est_ov = HomotopyContinuation.HomotopyContinuationCore.NewtonEstimate(1e-12, 1e200, 1e200, 1e205)
    HomotopyContinuation.Monodromy._insert_pool_point!(pool_k, x_huge, nothing, est_ov, 0, 0)
    for k in 2:50
        HomotopyContinuation.Monodromy._insert_pool_point!(pool_k, x_huge .+ k * 1e195, nothing,
            HomotopyContinuation.HomotopyContinuationCore.NewtonEstimate(1e-12, 1e-10, 1e-10, 1e-5), 0, 0)
    end
    @test 1 in pool_k.index.wide_ids
    @test all(nd -> isfinite(nd.max_over), pool_k.index.nodes)
    HomotopyContinuation.Certification._kd_gather_scaled!(cand_id, pool_k.index, x_huge, 1e-10, pool_k.scale)
    @test 1 in cand_id
    pool_c = HomotopyContinuation.FiberPool(1, ComplexF64[]; mode = :certified)
    c_ov = SolutionCertificate(1, true, false, 53, ComplexF64[1e308],
        [HomotopyContinuation.HomotopyContinuationCore.CDisk(ComplexF64(1e308, 0.0), 1e290)],
        [HomotopyContinuation.HomotopyContinuationCore.CDisk(ComplexF64(-1e308, 0.0), 1e307)])
    HomotopyContinuation.Monodromy._insert_pool_point!(pool_c, ComplexF64[1e308], c_ov,
        HomotopyContinuation.HomotopyContinuationCore.NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0)
    @test 1 in pool_c.index.wide_ids
end
