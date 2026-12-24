module PseudoWitnessOperationsTests

using Test, HomotopyContinuationCore, MonodromyHomotopy, NumericalAlgebraicGeometry, LinearAlgebra, Random

@testset "PseudoWitnessSet: decomposition and witness-set operations" begin
    @var x y z

    @testset "decompose with fiber slices (two circles, fiber dimension 1)" begin
        W = witness_set(System([(x^2 + y^2 - 1) * ((x - 3)^2 + y^2 - 1)], [x, y, z]), TotalDegree(); dim = 2, seed = 1)
        PW = pseudo_witness_set(W, [x, y]; seed = 2)
        @test degree(PW) == 4 && fiber_dim(PW) == 1
        @test is_irreducible(PW) === :undecided
        C = decompose(PW; seed = 3)
        @test degree.(C) == [2, 2]
        @test all(c -> c.trace_status === :heuristic_complete, C)
        @test all(c -> is_irreducible(c) === true, C)
        # Each component lies on one circle.
        for c in C
            vals = [(p[1]^2 + p[2]^2 - 1, (p[1] - 3)^2 + p[2]^2 - 1) for p in image_points(c)]
            @test all(v -> abs(v[1]) < 1.0e-8, vals) || all(v -> abs(v[2]) < 1.0e-8, vals)
        end
        @test degree.(decompose([PW, PW]; seed = 3)) == [2, 2, 2, 2]
    end

    @testset "decompose with components of different degrees (cubic and line)" begin
        W = witness_set(System([y - x^2, z * (z - x^3)], [x, y, z]), TotalDegree(); dim = 1, seed = 7)
        PW = pseudo_witness_set(W, [x, z]; seed = 8)
        @test degree(PW) == 4 && fiber_dim(PW) == 0
        for s in 1:4
            @test sort(degree.(decompose(PW; seed = s))) == [1, 3]
        end
    end

    @testset "decompose under a polynomial map (irreducible image of degree 4)" begin
        # The map is injective on this circle, so the image is one curve of degree 4.
        W = witness_set(System([(x - 3)^2 + y^2 - 1], [x, y]), TotalDegree(); dim = 1, seed = 10)
        PW = pseudo_witness_set(W, PolynomialMap([x^2 + y, y^2], [x, y]); seed = 11)
        @test degree(PW) == 4
        for s in 12:14
            C = decompose(PW; seed = s)
            @test degree.(C) == [4]
            @test only(C).trace_status === :heuristic_complete
        end
    end

    @testset "decompose recovers missing lifts" begin
        W = witness_set(System([(x^2 + y^2 - 1) * ((x - 3)^2 + y^2 - 1)], [x, y, z]), TotalDegree(); dim = 2, seed = 1)
        PW = pseudo_witness_set(W, [x, y]; seed = 2)
        on_first(k) = abs(image_points(PW)[k][1]^2 + image_points(PW)[k][2]^2 - 1) < 1.0e-8
        a, b = findfirst(on_first, 1:4), findfirst(!on_first, 1:4)
        # Keep one image point on each circle.
        part = NumericalAlgebraicGeometry._pw_with(
            PW; images = PW.images[[a, b]], lifts = PW.lifts[[a, b]],
            certification = nothing, image_boxes = nothing, square = nothing, coverage = :partial
        )
        @test degree(part) == 2
        for s in 1:3
            C = decompose(part; seed = s)
            @test degree.(C) == [2, 2]
            @test all(c -> c.trace_status === :heuristic_complete, C)
        end
    end

    @testset "move_slice, sample, sample_points, trace_test" begin
        W = witness_set(System([x^2 + y^2 - 1], [x, y, z]), TotalDegree(); dim = 2, seed = 1)
        PW = pseudo_witness_set(W, [x, y]; seed = 2)
        M = rand_subspace(2; codim = 1, rng = Random.Xoshiro(5))
        P = move_slice(PW, M)
        @test degree(P) == 2 && image_slice(P) === M
        @test all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-8, image_points(P))
        @test degree(sample(PW; seed = 6)) == 2
        pts = sample_points(PW, 9; seed = 7)
        @test length(pts) == 9 && all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-8, pts)
        @test trace_test(PW) < 1.0e-6 && trace_test(PW; polish = true) < 1.0e-12
        @test trace_test(PW, [first(lifts(PW)[1])]) > 1.0e-6
        # The same functions work for witness sets.
        @test all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-8, sample_points(W, 9; seed = 7))
        @test linear_subspace(PW) === image_slice(PW)
    end

    @testset "projections, intersections and hypersurfaces" begin
        W = witness_set(System([(x^2 + y^2 - 1) * ((x - 3)^2 + y^2 - 1)], [x, y, z]), TotalDegree(); dim = 2, seed = 1)
        C = decompose(pseudo_witness_set(W, [x, y]; seed = 2); seed = 3)
        circle = C[1]
        @test image_dimension(circle, [1]).image_dim == 1
        @test degree(pseudo_witness_set(circle, [x]; seed = 4)) == 1
        @test degree(project_witness(circle, [1.0 1.0]; seed = 4)) == 1
        # One circle meets the line x = y in two points.
        pts = intersect_hypersurface(circle, x - y; seed = 5)
        @test length(pts) == 2 && all(p -> dim(p) == 0, pts)
        # The source system of `circle` contains both circles. The other one is filtered out.
        cut = slice_pseudo_witness(circle, x - y, [x, y]; seed = 5)
        @test length(cut.components) == 2 && isempty(cut.unresolved)
        Wl = witness_set(System([x - y], [x, y, z]), TotalDegree(); dim = 2, seed = 6)
        line = pseudo_witness_set(Wl, [x, y]; seed = 7)
        @test sum(degree, intersect_witness_sets(circle, line; seed = 8)) == 2
        @test sum(degree, diagonal_intersection(circle, line; seed = 9)) == 2
    end

    @testset "local_algebra of the source" begin
        @var x y u
        mults(PW; kw...) = [
            local_algebra(PW, i, j; kw...).multiplicity
                for i in eachindex(lifts(PW)) for j in eachindex(lifts(PW)[i])
        ]
        # Reduced image, but the source is double in the direction of the fibers
        PW = pseudo_witness_set(System([y - x^2, u^2], [x, y, u]), [x, y]; seed = 1)
        @test mults(PW) == [2, 2]
        @test local_algebra(PW).point == lifts(PW)[1][1]
        # Two points over each image point, and the same after moving the slices
        PW = pseudo_witness_set(System([(y - x^2)^2, u^2 - x], [x, y, u]), [x, y]; seed = 1)
        @test mults(PW) == fill(2, 4)
        @test mults(move_slice(PW, rand_subspace(2; codim = 1))) == fill(2, 4)
        # Positive-dimensional fibers need the fiber slice
        PW = pseudo_witness_set(System([(y - x^2)^3], [x, y, u]), [x, y]; seed = 1)
        @test mults(PW) == [3, 3]
        # Reduced source
        PW = pseudo_witness_set(System([y - x^2, u - x], [x, y, u]), [x, y]; seed = 1)
        @test mults(PW) == [1, 1]
        # Undecomposed witness set: the multiplicity depends on the point
        W = witness_set(System([(y - x^2)^2 * (x + y - 3)], [x, y]), TotalDegree(); dim = 1, seed = 1)
        @test sort([local_algebra(W, i).multiplicity for i in 1:degree(W)]) == [1, 2, 2]
        # Nonlinear maps
        F = System([(x^2 + y^2 - 1)^2], [x, y]); p = ComplexF64[0.6, 0.8]
        for map in (PolynomialMap(System([x^2, y], [x, y])), RationalMap([x / (y + 2), y], [x, y]))
            PW = pseudo_witness_set(F, map; seed_points = [p], seed = 1)
            @test all(==(2), mults(PW))
        end
    end
end

end
