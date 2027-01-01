# The definition: compare every pair.
function all_pairs_classes(cs)
    C = HomotopyContinuation.Certification
    ids = findall(is_certified, cs)
    classes = zeros(Int, length(cs))
    classes[ids] = ids
    open = Tuple{Int, Int}[]
    for j in ids, i in ids
        i < j || continue
        r = C._certificate_relation(cs[i], cs[j])
        r === :same && C.uf_union!(classes, i, j)
        r === :undecided && push!(open, (i, j))
    end
    foreach(k -> classes[k] = C.uf_find(classes, k), ids)
    return classes, sort!(filter(p -> classes[p[1]] != classes[p[2]], open))
end

@testset "Batch index for certified roots" begin
    @var x y
    F = System([x^32 - 1, y^32 - 1], [x, y])
    roots = [cispi(k / 16) for k in 0:31]
    points = [ComplexF64[a, b] for a in roots for b in roots]
    # Some unverified positions and repeated roots have nonconsecutive indices.
    xs = [points; reverse(points[1:4:end])]
    insert!(xs, 1, ComplexF64[0, 0])
    insert!(xs, 200, ComplexF64[0, 0])
    C = certify(F, xs; workers = 4)
    cs = certificates(C)
    reference = all_pairs_classes(cs)
    @test HomotopyContinuation.Certification.distinct_classes(cs) == reference == (C.classes, C.undecided)
    @test distinctness_proven(C) && ndistinct_certified(C) == 1024
    @test ncertified(C) == 1280 && length(duplicate_groups(C)) == 256
    @test C.classes[1] == C.classes[200] == 0
    @test C.classes[end] == 2

    function box(i, z, radius = 1.0e-14, uniqueness = radius)
        mid = ComplexF64(z)
        enc = [HomotopyContinuation.ModelKit.CDisk(mid, radius)]
        uniq = [HomotopyContinuation.ModelKit.CDisk(mid, uniqueness)]
        SolutionCertificate(i, true, true, 53, [mid], enc, uniq)
    end
    failed = SolutionCertificate(1, [0.0])
    blank = fill(failed, 1024)
    @test HomotopyContinuation.Certification.distinct_classes(blank) == (zeros(Int, 1024), Tuple{Int, Int}[])
    # Check closely straddling boxes across split thresholds.
    z = 0.5
    edges = [
        box(1, 0); box(2, z - 1.0e-13, 1.0e-12, 4.0e-12);
        box(3, z + 1.0e-13, 1.0e-12, 4.0e-12); blank
    ]
    @test HomotopyContinuation.Certification.distinct_classes(edges) == all_pairs_classes(edges)
    @test HomotopyContinuation.Certification.distinct_classes(edges) == all_pairs_classes(edges)
    @test first(HomotopyContinuation.Certification.distinct_classes(edges))[3] == 2
    # Wide boxes are handled directly by box-aware PackedKDTree (via max_over).
    wide = [box(1, 0, 0.1, 0.25); box(2, 0.05); blank]
    @test HomotopyContinuation.Certification.distinct_classes(wide) == all_pairs_classes(wide)
    @test HomotopyContinuation.Certification.distinct_classes(wide) == all_pairs_classes(wide)
    # Preserve undecided overlaps, including the original pair order.
    pair = [box(1, 1, 1.0e-12); box(2, 1 + 1.5e-12, 1.0e-12); blank]
    @test HomotopyContinuation.Certification.distinct_classes(pair) == all_pairs_classes(pair)
    @test HomotopyContinuation.Certification.distinct_classes(pair) == all_pairs_classes(pair)
    @test length(last(HomotopyContinuation.Certification.distinct_classes(pair))) == 1
    # Tightly clustered boxes are split cleanly via gap-aware PackedKDTree.
    crowded = [box(k, 1 + k * 1.0e-10) for k in 1:1024]
    @test HomotopyContinuation.Certification.distinct_classes(crowded) == (collect(1:1024), Tuple{Int, Int}[])
    @test HomotopyContinuation.Certification.distinct_classes(crowded) == (collect(1:1024), Tuple{Int, Int}[])

    # Regression: >32 bit-identical centers spilling to wide_ids keep ancestor subsize exact
    T_id = HomotopyContinuation.Certification.PackedKDTree(1)
    id_certs = [k <= 100 ? box(k, 1.5 - 2.5im, k * 1.0e-6) : box(k, k * 0.1, 1.0e-6) for k in 1:200]
    cand_id = Int[]
    for k in 1:200
        HomotopyContinuation.Certification._kd_set_box!(T_id, id_certs[k].enclosure)
        HomotopyContinuation.Certification._kd_insert!(T_id, id_certs, k)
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
    x_huge = ComplexF64[1.0e200, 1.0e200]
    est_ov = HomotopyContinuation.NewtonEstimate(1.0e-12, 1.0e200, 1.0e200, 1.0e205)
    HomotopyContinuation.Monodromy._insert_pool_point!(pool_k, x_huge, nothing, est_ov, 0, 0)
    for k in 2:50
        HomotopyContinuation.Monodromy._insert_pool_point!(
            pool_k, x_huge .+ k * 1.0e195, nothing,
            HomotopyContinuation.NewtonEstimate(1.0e-12, 1.0e-10, 1.0e-10, 1.0e-5), 0, 0
        )
    end
    @test 1 in pool_k.index.wide_ids
    @test all(nd -> isfinite(nd.max_over), pool_k.index.nodes)
    HomotopyContinuation.Certification._kd_candidates!(cand_id, HomotopyContinuation.Monodromy._set_scaled_box!(pool_k.index, x_huge, 1.0e-10, pool_k.scale))
    @test 1 in cand_id
    pool_c = HomotopyContinuation.FiberPool(1, ComplexF64[]; mode = :certified)
    c_ov = SolutionCertificate(
        1, true, false, 53, ComplexF64[1.0e308],
        [HomotopyContinuation.ModelKit.CDisk(ComplexF64(1.0e308, 0.0), 1.0e290)],
        [HomotopyContinuation.ModelKit.CDisk(ComplexF64(-1.0e308, 0.0), 1.0e307)]
    )
    HomotopyContinuation.Monodromy._insert_pool_point!(
        pool_c, ComplexF64[1.0e308], c_ov,
        HomotopyContinuation.NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0
    )
    @test 1 in pool_c.index.wide_ids

    # Regression: PackedKDTree child leaves replace collapsed split axes on discrete {±1}^k strata
    n_sign = 12
    sign_certs = Vector{SolutionCertificate}(undef, 1 << n_sign)
    for idx in 0:((1 << n_sign) - 1)
        sol = ComplexF64[isodd(idx >> b) ? 1.0 : -1.0 for b in 0:(n_sign - 1)]
        enc = [HomotopyContinuation.ModelKit.CDisk(z, 1.0e-12) for z in sol]
        uniq = [HomotopyContinuation.ModelKit.CDisk(z, 1.0e-10) for z in sol]
        sign_certs[idx + 1] = SolutionCertificate(idx + 1, true, true, 53, sol, enc, uniq)
    end
    sign_order = Random.shuffle(Random.Xoshiro(17), collect(eachindex(sign_certs)))
    T_sign = HomotopyContinuation.Certification.PackedKDTree(n_sign)
    cand_s = Int[]
    for k in sign_order
        HomotopyContinuation.Certification._kd_set_box!(T_sign, sign_certs[k].enclosure)
        HomotopyContinuation.Certification._kd_insert!(T_sign, sign_certs, k)
    end
    dead_ax2 = 0
    n_leaves = 0
    st_live = Int32[T_sign.root]
    while !isempty(st_live)
        u = pop!(st_live)
        nd = T_sign.nodes[u]
        if nd.left < Int32(0)
            ls = -nd.left
            cnt = Int(nd.right)
            cnt <= 1 && continue
            n_leaves += 1
            @test T_sign.leaf_axes[ls][1] != T_sign.leaf_axes[ls][2]
            # Every real-only {±1}^12 leaf must use real (odd) axes, never a collapsed imaginary axis.
            @test isodd(T_sign.leaf_axes[ls][1]) && isodd(T_sign.leaf_axes[ls][2])
            c2_0 = T_sign.leaf_box[1, 3, ls]
            any(i -> T_sign.leaf_box[i, 3, ls] != c2_0, 2:cnt) || (dead_ax2 += 1)
        else
            push!(st_live, nd.left)
            push!(st_live, nd.right)
        end
    end
    @test n_leaves > 0 && dead_ax2 == 0

    # Fast 2-projection batch distinctness matches both KD-tree and sweep, including
    # duplicates, undecided overlaps, overflowed projections, and hyperplane fallback.
    sign_mixed = copy(sign_certs)
    push!(sign_mixed, sign_certs[17])
    u_sol = copy(sign_certs[42].solution)
    u_sol[1] += 1.5e-12
    u_enc = [HomotopyContinuation.ModelKit.CDisk(z, 1.0e-12) for z in u_sol]
    # Narrow uniqueness on index 42 so the shifted box overlaps without containment (:undecided).
    sign_mixed[42] = SolutionCertificate(
        42, true, true, 53, sign_certs[42].solution,
        sign_certs[42].enclosure, sign_certs[42].enclosure
    )
    push!(sign_mixed, SolutionCertificate(length(sign_mixed) + 1, true, true, 53, u_sol, u_enc, copy(u_enc)))
    cls_fast, und_fast = HomotopyContinuation.Certification.distinct_classes(sign_mixed)
    cls_kd, und_kd = all_pairs_classes(sign_mixed)
    cls_sw, und_sw = all_pairs_classes(sign_mixed)
    @test (cls_fast, und_fast) == (cls_kd, und_kd) == (cls_sw, und_sw)
    @test cls_fast[length(sign_certs) + 1] == 17
    @test und_fast == [(42, length(sign_mixed))]

    # Hyperplane orthogonal to the primary hashed projection triggers KD-tree fallback cleanly.
    C_mod = HomotopyContinuation.Certification
    w1 = C_mod._batch_proj_weight(1, C_mod._PROJ_SALT_A1)
    w2 = C_mod._batch_proj_weight(2, C_mod._PROJ_SALT_A1)
    hp_certs = Vector{SolutionCertificate}(undef, 1100)
    for k in eachindex(hp_certs)
        δ = Float64(k - 550) * 1.0e-6
        sol = ComplexF64[1.0 + δ / w1, 1.0 - δ / w2]
        enc = [HomotopyContinuation.ModelKit.CDisk(z, 1.0e-12) for z in sol]
        uniq = [HomotopyContinuation.ModelKit.CDisk(z, 1.0e-10) for z in sol]
        hp_certs[k] = SolutionCertificate(k, true, true, 53, sol, enc, uniq)
    end
    @test C_mod.distinct_classes(hp_certs) ==
        all_pairs_classes(hp_certs) ==
        (collect(1:1100), Tuple{Int, Int}[])

    # Overflowed projection coordinates route through wide_ids without losing merges.
    huge_certs = [
        SolutionCertificate(
            k, true, true, 53, ComplexF64[k == 1 || k == 2 ? 1.0e308 : Float64(k)],
            [HomotopyContinuation.ModelKit.CDisk(ComplexF64(k == 1 || k == 2 ? 1.0e308 : Float64(k)), k <= 2 ? 1.0e292 : 1.0e-12)],
            [HomotopyContinuation.ModelKit.CDisk(ComplexF64(k == 1 || k == 2 ? 1.0e308 : Float64(k)), k <= 2 ? 1.0e294 : 1.0e-10)]
        ) for k in 1:1024
    ]
    cls_h, und_h = HomotopyContinuation.Certification.distinct_classes(huge_certs)
    @test (cls_h, und_h) == all_pairs_classes(huge_certs)
    @test cls_h[2] == 1 && isempty(und_h)
end
