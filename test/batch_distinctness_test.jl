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
    reference = HomotopyContinuation._distinct_classes_sweep(cs)
    @test HomotopyContinuation._indexed_classes(cs) == reference == (C.classes, C.undecided)
    @test distinctness_proven(C) && ndistinct_certified(C) == 1024
    @test ncertified(C) == 1280 && length(duplicate_groups(C)) == 256
    @test C.classes[1] == C.classes[200] == 0
    @test C.classes[end] == 2

    function box(i, z, radius = 1e-14, uniqueness = radius)
        mid = ComplexF64(z)
        enc = [HomotopyContinuation.CDisk(mid, radius)]
        uniq = [HomotopyContinuation.CDisk(mid, uniqueness)]
        Certificate(i, true, true, 53, [mid], enc, uniq)
    end
    failed = Certificate(1, [0.0])
    blank = fill(failed, 1024)
    @test HomotopyContinuation.distinct_classes(blank) == (zeros(Int, 1024), Tuple{Int,Int}[])
    # Check adjacent cells when the centers lie on opposite sides of an edge.
    a = first(HomotopyContinuation._dual_weyl_coeffs(1))[1]
    h = 0.5 / HomotopyContinuation._BATCH_CELL_INV
    z = h * (a/2) / (a-h)
    edges = [box(1, 0); box(2, z - 1e-13, 1e-12, 4e-12);
        box(3, z + 1e-13, 1e-12, 4e-12); blank]
    @test HomotopyContinuation._indexed_classes(edges) == HomotopyContinuation._distinct_classes_sweep(edges)
    @test HomotopyContinuation.distinct_classes(edges) == HomotopyContinuation._distinct_classes_sweep(edges)
    @test first(HomotopyContinuation.distinct_classes(edges))[3] == 2
    # A wide box can cover more than the adjacent cells.
    wide = [box(1, 0, 0.1, 0.25); box(2, 0.05); blank]
    @test isnothing(HomotopyContinuation._indexed_classes(wide))
    @test HomotopyContinuation.distinct_classes(wide) == HomotopyContinuation._distinct_classes_sweep(wide)
    # Preserve undecided overlaps, including the original pair order.
    pair = [box(1, 1, 1e-12); box(2, 1 + 1.5e-12, 1e-12); blank]
    @test isnothing(HomotopyContinuation._indexed_classes(pair))
    @test HomotopyContinuation.distinct_classes(pair) == HomotopyContinuation._distinct_classes_sweep(pair)
    @test length(last(HomotopyContinuation.distinct_classes(pair))) == 1
    # Many candidates in one cell can make the index more costly than sorting.
    crowded = [box(k, 1 + k*1e-10) for k in 1:1024]
    @test isnothing(HomotopyContinuation._indexed_classes(crowded))
    @test HomotopyContinuation.distinct_classes(crowded) == (collect(1:1024), Tuple{Int,Int}[])
end
