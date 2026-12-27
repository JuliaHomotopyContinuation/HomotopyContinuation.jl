@testset "Numerical point search" begin
    v = [1.0, 0.0]
    P = UniquePoints(v, :first)
    @test isnothing(search_in_radius(P, v, 0))
    @test add!(P, v, :first) == (:first, true)
    v[1] = 2.0
    @test search_in_radius(P, v, 1) === :first
    @test add!(P, v, :second, 0.5) == (:second, true)
    @test add!(P, [2.0 + 1.0e-9, 0.0], :third) == (:second, false)
    @test length(P) == 2
    @test_throws ArgumentError add!(P, [NaN, 0.0], :bad)
    @test_throws DimensionMismatch search_in_radius(P, [1.0], 0)
    @test_throws ArgumentError search_in_radius(P, v, -1)
    @test iszero(length(empty!(P)))
    pts = [[1.0 + 1im], [0im], [1im + 1.0 + 1.0e-10], [1.0e-15 + 0im], [-1im]]
    @test unique_points(pts) == pts[[1, 2, 5]]
    @test multiplicities(pts) == [[1, 3], [2, 4]]
    @test isempty(multiplicities(pts; atol = 0, rtol = 0))
    @test isempty(unique_points(Vector{Float64}[]))
    @test unique_points([[1, 2], [1, 3]]; distance = (x, y) -> abs(x[1] - y[1])) == [[1, 2]]
    @test unique_points([[0.0], [1.0e200], [1.0e200]]) == [[0.0], [1.0e200]]
    @test multiplicities(Any[[0], [1.25], [0im], [1.25 + 0im]]) == [[1, 3], [2, 4]]

    # Stress-test PackedKDTree path (tight cluster, multi-scale, discrete {+-1}^8, sorted order,
    # >32 identical points overflow, and 0-D vectors).
    P_kd = UniquePoints(zeros(ComplexF64, 8), 1)
    @test P_kd.kd !== nothing
    # >32 identical points at radius 0 trigger wide_ids overflow cleanly
    P_dup = UniquePoints([1.0, 2.0], 1)
    for k in 1:40
        id_out, ins = add!(P_dup, [1.0, 2.0], k, 0.0)
        @test ins == (k == 1)
        @test id_out == 1
    end
    @test length(P_dup) == 1
    # Tight 1e-10 cluster + sorted adversarial order + discrete hypercube vertices
    for k in 1:256
        v_sorted = ComplexF64[1.0 + k * 1.0e-10 + 0im, 2.0 + k * 1.0e-10im, 0, 0, 0, 0, 0, 0]
        id_out, ins = add!(P_kd, v_sorted, k, 1.0e-12)
        @test ins && id_out == k
    end
    for k in 1:256
        v_q = ComplexF64[1.0 + k * 1.0e-10 + 1.0e-13im, 2.0 + k * 1.0e-10im, 0, 0, 0, 0, 0, 0]
        @test search_in_radius(P_kd, v_q, 1.0e-12) == k
        @test isnothing(search_in_radius(P_kd, v_q .+ 0.5, 1.0e-12))
    end
    # Discrete {+-1}^8 vertices (256 corners)
    P_sym = UniquePoints(zeros(Float64, 8), 1)
    for m in 0:255
        v_s = Float64[(m >> (j - 1)) & 1 == 1 ? 1.0 : -1.0 for j in 1:8]
        @test add!(P_sym, v_s, m + 1, 1.0e-6) == (m + 1, true)
    end
    for m in 0:255
        v_s = Float64[(m >> (j - 1)) & 1 == 1 ? 1.0 : -1.0 for j in 1:8]
        @test search_in_radius(P_sym, v_s .+ 1.0e-8, 1.0e-6) == m + 1
    end
    # Custom L1 metric exercises optimized VoronoiTree with leaf_pdist filtering
    l1(x, y) = sum(j -> abs(x[j] - y[j]), eachindex(x))
    P_l1 = UniquePoints(zeros(Float64, 6), 1; distance = l1)
    @test isnothing(P_l1.kd) && P_l1.use_tree
    pts_l1 = [Float64[sin(i * j) for j in 1:6] for i in 1:300]
    for (i, pt) in enumerate(pts_l1)
        @test add!(P_l1, pt, i, 1.0e-6) == (i, true)
    end
    for (i, pt) in enumerate(pts_l1)
        @test search_in_radius(P_l1, pt .+ 1.0e-8, 1.0e-6) == i
        @test isnothing(search_in_radius(P_l1, pt .+ 10.0, 1.0e-6))
    end
    # Regression: subnormal/tiny Euclidean differences (< 2.2e-162) must not underflow to distance 0
    @test HomotopyContinuation.HCCore._point_distance([0.0], [1.0e-200]) == 1.0e-200
    @test HomotopyContinuation.HCCore._point_distance([0.0], [1.0e-315]) == 1.0e-315
    tiny_pts = [[0.0], [1.0e-200], [1.0e-315]]
    @test unique_points(tiny_pts; atol = 0, rtol = 0) == tiny_pts
    @test unique_points(tiny_pts; atol = 0, rtol = 0, triangle_inequality = false) == tiny_pts
    # Regression: VoronoiTree balances equidistant/discrete metrics (O(log N) depth, no O(N) chain)
    # and guards degenerate NaN custom metrics against stack overflow / OOB.
    discrete(x, y) = x == y ? 0.0 : 1.0
    P_disc = UniquePoints(zeros(Float64, 2), 1; distance = discrete)
    for k in 1:250
        @test add!(P_disc, Float64[k, 0.0], k, 0.5) == (k, true)
    end
    @test search_in_radius(P_disc, Float64[173, 0.0], 0.5) == 173
    @test isnothing(search_in_radius(P_disc, Float64[-1, 0.0], 0.5))
    vt_depth(P, u) = P.leaf_slot[u] != Int32(0) ? 0 : 1 + max(vt_depth(P, P.left[u]), vt_depth(P, P.right[u]))
    @test vt_depth(P_disc, P_disc.root) <= 12
    nan_dist(x, y) = x == y ? 0.0 : NaN
    P_nan = UniquePoints([0.0], 1; distance = nan_dist)
    for k in 1:40
        add!(P_nan, [Float64(k)], k, 0.5)
    end
    @test length(P_nan) == 40
end
