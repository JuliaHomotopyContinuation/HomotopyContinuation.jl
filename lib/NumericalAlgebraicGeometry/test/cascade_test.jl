module CascadeTests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, LinearAlgebra
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Codimension bound before tracking" begin
    @var x y
    F = System([x * (y - 1), x * (x - 1)], [x, y])
    for method in (:slices, :regeneration, :u_regeneration)
        @test isempty(nid(F, TotalDegree(); method, max_codim = 0).sets)
        D = nid(F, TotalDegree(); method, max_codim = 1, seed = 17)
        @test degrees(D) == Dict(1 => [1])
        @test all(r -> get(r, :dimension, 1) >= 1, D.reports)
        @test_throws ArgumentError nid(F, TotalDegree(); method, max_codim = -1)
    end
end

@testset "Intersection, deflation and real samples" begin
    @var x y
    X = witness_set(System([x^2 + y^2 - 1], [x, y]), TotalDegree(); dim = 1)
    Y = witness_set(System([y], [x, y]), TotalDegree(); dim = 1)
    D = diagonal_intersection(X, Y)
    @test degree(only(D.sets)) == 2
    @test all(p -> abs(p[2]) < 1.0e-10, only(D.sets).points)
    L = LinearSubspace([0 1], [0])
    F = System([x^2 - 2x + 1], [x, y])
    @test_throws ArgumentError deflate_witness(F, L, [[1.0, 0.0]]; max_depth = 0)
    d = deflate_witness(F, L, [[1.0, 0.0]])
    @test d.ranks == [0, 1]
    @test local_algebra(d.witnesses).multiplicity == 2
    for (c, count) in ((1, 2), (0, 1), (-1, 0))
        result = real_points_per_component(System([x^2 + y^2 - c], [x, y]), [2, 0])
        @test length(result.points) == count
        @test all(p -> abs(sum(abs2, p) - c) < 1.0e-10, result.points)
    end
end

@testset "Stable slice checkpoint keys" begin
    @var x y
    F = System([x^3 - x - y], [x, y])
    L = LinearSubspace([0 1], [0])
    for graph in (:K4, :petal)
        store = MemoryCheckpoints()
        opts = (; graph, seed = 3, workers = 1, checkpoints = store, max_loops_no_progress = 10)
        paused = monodromy_solve(F, [0, 0], L; opts..., stop_callback = (_, _, s) -> s.tracked_paths >= 5)
        @test paused.status === :callback_stop
        count = Ref(-1)
        result = monodromy_solve(
            F, [0, 0], L; opts...,
            stop_callback = (_, _, s) -> begin
                count[] == -1 && (count[] = s.tracked_paths)
                false
            end
        )
        @test count[] >= 5
        @test nsolutions(result) == 3
        @test length(store.records) == 2
    end
end

@testset "Shared factors and components in the local catalog" begin
    planes, adjacent, svw = example.(catalog_examples)
    for method in (:slices, :regeneration, :u_regeneration)
        opts = (; method, seed = 17, checkpoints = MemoryCheckpoints())
        P = nid(planes, TotalDegree(); opts...)
        @test [(dim(W), degree(W)) for W in components(P)] == [(2, 1), (2, 1)]
        @test count(W -> norm(only(W.points)[1:2]) < 1.0e-8, P.components) == 1
        @test count(W -> norm(only(W.points)[3:4]) < 1.0e-8, P.components) == 1
        @test isempty(components(P, 0))

        A = nid(adjacent, TotalDegree(); opts...)
        @test sort([(dim(W), degree(W)) for W in A.components]) == [(5, 2), (5, 2), (5, 4)]
        @test all(W -> W.trace_status === :heuristic_complete, A.components)
        @test all(i -> any(W -> all(p -> norm(p[[i, i + 4]]) < 1.0e-8, W.points), A.components), (2, 3))

        D = nid(svw, TotalDegree(); opts...)
        @test sort(degree.(components(D, 1))) == [1, 1, 1, 3]
        @test degree(only(components(D, 2))) == 2
        @test only(only(components(D, 0)).points) ≈ fill(0.5, 3)
        cubic = only(filter(W -> degree(W) == 3, components(D, 1)))
        @test all(p -> norm(p[2:3] - [p[1]^2, p[1]^3]) < 1.0e-7, cubic.points)
        @test all(W -> W.trace_status !== :inconclusive, D.components)
        for (name, result) in zip(catalog_examples, (P, A, D))
            @test all(
                d -> matches_components(name, d, [W.points for W in components(result, d)]),
                0:(nvariables(result.system) - 1)
            )
        end
    end
end

@testset "Projective components in a generic chart" begin
    @var x y z w a b
    cubic = System([x * z - y^2, x * w - y * z, y * w - z^2], [x, y, z, w])
    P = NumericalAlgebraicGeometry.projective_nid(cubic; seed = 17)
    W = only(components(P.decomposition))
    @test dim(W) == 1 && degree(W) == 3
    @test all(p -> norm(cubic(p)) < 1.0e-8, W.points)
    lines = NumericalAlgebraicGeometry.projective_nid(System([x * y], [x, y, z]); seed = 17)
    @test degree.(components(lines.decomposition)) == [1, 1]
    diagonal = System([y * a - x * b], [x, y, a, b])
    factors = [[x, y], [a, b]]
    product = NumericalAlgebraicGeometry.projective_nid(diagonal; groups = factors, seed = 17)
    @test dim(only(components(product.decomposition))) == 1
    @test length(product.patches) == 2
    @test_throws ArgumentError NumericalAlgebraicGeometry.projective_nid(diagonal; groups = [[x, y], [x, b]])
end

end
