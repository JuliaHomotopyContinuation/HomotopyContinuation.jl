module ComponentGroupTests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry

@testset "Component order above the machine integer limit" begin
    # A full cycle and an adjacent transposition generate S21.
    cycle = [collect(2:21); 1]
    swap = [2; 1; collect(3:21)]
    action = NumericalAlgebraicGeometry._component_action(collect(1:21), (; generators = [cycle, swap]))
    @test group_order(action) == factorial(big(21)) > typemax(Int64)
    @test action.name == "S21"
    @test occursin("51090942171709440000", sprint(show, action))
end

@testset "Component group certificates after discovery" begin
    @var x y
    slice(t) = LinearSubspace(ComplexF64[0 1], ComplexF64[t])
    swap = slice.([1, im, -1, -im, 1])
    trivial = slice.([1, 2, 1])
    L = first(swap)
    P = [ComplexF64[1, 1], ComplexF64[-1, 1]]
    F = System([x^2 - y], [x, y])
    W = witness_set(F, L, P)

    @testset "Proof of a proposed permutation" begin
        r = certify_component_group(W; loops = [swap], generators = [[2, 1]])
        @test r.status === :verified
        @test r.group.certified && r.membership == [true] && r.same_group
        @test r.fiber_complete && r.full_symmetric
        @test group_order(r.group) == 2 && [2, 1] in r.group
        @test only(r.group.loops).inferred_last_root == 0
        @test all(p -> p.certified, only(r.group.loops).path_results)
        @test certify_component_group(W; loops = [trivial]).reason === :split_orbit
        bad = certify_component_group(W; loops = [swap], generators = [[1, 2]])
        @test bad.status === :conflict && bad.reason === :wrong_permutation
        # The identity belongs to the subgroup but this loop exchanges the two roots.
        @test only(bad.membership) && !bad.same_group
        one = witness_set(F, L, P[1:1])
        @test certify_component_group(one; loops = [swap]).status === :inconclusive
        @test certify_component_group(W; loops = [swap], max_steps = 1).status === :inconclusive
        @test_throws ArgumentError certify_component_group(W; loops = [])
        @test_throws ArgumentError certify_component_group(W; nloops = 0)
        @test_throws ArgumentError certify_component_group(W; loops = [swap[1:(end - 1)]])
        @test_throws ArgumentError certify_component_group(W; generators = [[1, 1]])
        @test_throws ArgumentError certify_component_group(W; loops = [swap], generators = [])
    end

    @testset "A certified transitive subgroup can be smaller than the symmetric group" begin
        cubic = System([x^3 - y], [x, y])
        roots = [ComplexF64[cispi(2j / 3), 1] for j in 0:2]
        C = witness_set(cubic, L, roots)
        a = certify_component_group(C; loops = [swap], generators = [[2, 3, 1]])
        @test a.status === :verified && a.fiber_complete && !a.full_symmetric
        @test group_order(a.group) == 3 && [3, 1, 2] in a.group
        @test only(a.actions).name == "C3"
        @test occursin("C3", repr("text/plain", a))
        @test [3, 1, 2] in only(a.actions) && !([2, 1, 3] in only(a.actions))
        @test !([2, 1, 3] in a.group)
        inverse = certify_component_group(C; loops = [swap], generators = [[3, 1, 2]])
        @test inverse.same_group && inverse.reason === :wrong_permutation
    end

    @testset "A shared loop can exchange points on two components together" begin
        pair = System([(x^2 - y) * ((x - 5)^2 - y)], [x, y])
        V = witness_set(pair, L, [P; [ComplexF64[6, 1], ComplexF64[4, 1]]])
        D = decompose(V; seed = 17, progress = false)
        a = only(certify_component_groups(D; loops = Dict(1 => [swap])).layers)
        @test a.status === :verified && a.fiber_complete
        @test a.group.generators == [[2, 1, 4, 3]]
        @test group_order(a.group) == 2
        @test [b.order for b in a.actions] == [2, 2]
        @test all(b -> b.name == "S2" && [2, 1] in b, a.actions)
        @test !occursin("joint", lowercase(repr("text/plain", a)))
        @test !([2, 1, 3, 4] in a.group)
    end

    @testset "Match the actual partition and check group membership" begin
        union_sys = System([(x^2 - y) * (x - 3)], [x, y])
        V = witness_set(union_sys, L, [P; [ComplexF64[3, 1]]])
        D = decompose(V; seed = 17, progress = false)
        before = deepcopy([(w.points, w.trace_status, w.coverage) for w in components(D)])
        r = certify_component_groups(
            D; loops = Dict(1 => [swap]),
            generators = Dict(1 => [[2, 1, 3]])
        )
        a = only(r.layers)
        @test r.status === :verified && a.same_group
        @test orbits(a.group) == [[1, 2], [3]]
        @test a.fiber_complete && !a.full_symmetric
        @test [b.order for b in a.actions] == [2, 1]
        groups = component_groups(r)
        @test [b.name for b in groups] == ["S2", "trivial"]
        @test group_order.(groups) == [2, 1]
        @test [b.degree for b in groups] == degree.(components(D))
        @test [2, 1] in groups[1] && !([1, 1] in groups[1])
        @test occursin(r"1 +2 +S2 +2", repr("text/plain", r))
        @test occursin(r"2 +1 +trivial +1", repr("text/plain", r))
        @test [b.generators for b in a.actions] == [[[2, 1]], [[1]]]
        @test [(w.points, w.trace_status, w.coverage) for w in components(D)] == before

        inferred = only(certify_component_groups(D; generators = Dict(1 => [[2, 1, 3]])).layers)
        @test inferred.status === :verified && inferred.same_group
        proper = only(certify_component_groups(D; generators = Dict(1 => [[1, 2, 3]])).layers)
        @test proper.reason === :proper_subgroup && all(proper.membership)
        outside = only(certify_component_groups(D; generators = Dict(1 => [[3, 2, 1]])).layers)
        @test outside.status === :inconclusive && outside.membership == [false]
        @test outside.reason === :unproved_generator
        @test occursin("inconclusive", repr("text/plain", outside))
        @test occursin("unproved generator", repr("text/plain", outside))
        @test_throws ArgumentError certify_component_groups(D; generators = Dict(2 => [[1]]))

        split = decompose(W; seed = 17, max_loops_no_progress = 0, progress = false)
        @test length(components(split)) == 2
        conflict = certify_component_groups(split; loops = Dict(1 => [swap]))
        @test conflict.status === :conflict && only(conflict.layers).reason === :cross_component
        @test component_groups(conflict) == [nothing, nothing]
        reverse!(components(D)[1].points)
        @test_throws ArgumentError certify_component_groups(D)
    end

    @testset "Coverage and checkpoint boundaries" begin
        # Overdetermined polynomial support with provable syzygies is now certified!
        extra = witness_set(System([x^2 - y, x^4 - y^2], [x, y]), L, P)
        g_extra = certify_component_group(extra; loops = [swap])
        @test g_extra.status === :verified && group_order(g_extra.group) == 2 && !g_extra.fiber_complete
        # Overdetermined support whose extra row exceeds the syzygy degree bound stays :unsupported.
        high_od = witness_set(System([x^2 - y, x^2 * y^4 - y^5], [x, y]), L, P)
        @test certify_component_group(high_od).reason === :nonsquare_slice
        unsupported = certify_component_groups(decompose(high_od; seed = 17, progress = false))
        @test unsupported.status === :unsupported
        @test all(isnothing, component_groups(unsupported))
        @test occursin("nonsquare slice", repr("text/plain", unsupported))

        # Non-complete intersections: twisted cubic cone (3 quadrics in C^4) & affine twisted cubic
        @var t0 t1 t2 t3 z
        tc_cone = System([t0 * t2 - t1^2, t1 * t3 - t2^2, t0 * t3 - t1 * t2], [t0, t1, t2, t3])
        D_cone = nid(tc_cone, TotalDegree(); dimensions = (2,), seed = 19, progress = false)
        cg_cone = certify_component_groups(D_cone; seed = 19, nloops = 6)
        @test cg_cone.status === :verified
        @test only(cg_cone.layers).full_symmetric && !only(cg_cone.layers).fiber_complete
        @test group_order(only(component_groups(cg_cone))) == 6

        tc_aff = System([x * z - y^2, y - x^2, z - x * y], [x, y, z])
        D_aff = nid(tc_aff, TotalDegree(); dimensions = (1,), seed = 23, progress = false)
        cg_aff = certify_component_groups(D_aff; seed = 23, nloops = 6)
        @test cg_aff.status === :verified
        @test group_order(only(component_groups(cg_aff))) == 6 && !only(cg_aff.layers).fiber_complete
        point = witness_set(
            System([x - 1, y], [x, y]),
            LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[]), [ComplexF64[1, 0]]
        )
        @test certify_component_groups(decompose(point; progress = false)).status === :not_applicable
        mktempdir() do dir
            opts = (; loops = [swap], checkpoints = DirectoryCheckpoints(dir))
            a = certify_component_group(W; opts...)
            files = readdir(dir; join = true)
            @test length(files) == 1
            id = stat(only(files)).inode
            b = certify_component_group(W; opts...)
            @test readdir(dir; join = true) == files && stat(only(files)).inode == id
            @test a.group.generators == b.group.generators == [[2, 1]]
            # A different proposal must still be checked on a cache hit.
            @test certify_component_group(W; opts..., generators = [[1, 2]]).status === :conflict
            @test certify_component_group(W; opts..., max_steps = 1).status === :inconclusive
            @test readdir(dir; join = true) == files
        end
        store = MemoryCheckpoints()
        first_run = certify_component_group(W; checkpoints = store, seed = 17, nloops = 5)
        second_run = certify_component_group(W; checkpoints = store, seed = 17, nloops = 9)
        @test first_run.routes == second_run.routes[1:5]
        @test length(store.records) == 9
        @test second_run.status === :verified
    end
end

end
