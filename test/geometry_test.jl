module GeometryTests

using Test, HomotopyContinuation, LinearAlgebra
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Numerical algebraic geometry" begin
    @testset "Independent slices and incremental intersection" begin
        for method in (:slices, :u_regeneration, :regeneration)
            for name in examples
                F = example(name)
                store = MemoryCheckpoints()
                D = nid(F; method, seed = 17, checkpoints = store)
                for d in 0:(nvariables(F) - 1)
                    groups = [W.points for W in components(D, d)]
                    @test matches_components(name, d, groups)
                end
                for W in witness_supersets(D)
                    @test all(x -> norm(F(x), Inf) < 1.0e-6 * max(1.0, norm(x)^maximum(degrees(F))), W.points)
                    if length(W.support) > codim(W)
                        @test isnothing(certification(W))
                        @test size(W.square.system) == (ambient_dim(W), ambient_dim(W))
                        C = W.square.certification
                    else
                        @test isnothing(W.square)
                        C = certification(W)
                    end
                    @test degree(W) == ndistinct_certified(C)
                    @test distinctness_proven(C)
                end
                @test all(W -> W.trace_status in (:heuristic_complete, :not_applicable), components(D))
                if name === :circle
                    again = nid(F; method, seed = 17, checkpoints = store)
                    @test [W.points for W in components(D)] == [W.points for W in components(again)]
                    if method === :slices
                        @test diagnose(D).status === :recovered
                        r = only(filter(r -> r.stage === :slice && r.dimension == 0, D.reports))
                        @test count(==(:higher_dimensional), r.statuses) == 8
                        @test count(==(:singular), r.raw_statuses) == 8
                        @test all(t -> dim(D.sets[t.higher]) == 1, r.decisions)
                        @test diagnose(again).events == diagnose(D).events
                    else
                        @test diagnose(D).status in (:ok, :recovered)
                    end
                end
            end
        end
    end

    @testset "Square proofs and overdetermined witnesses" begin
        @var x y
        F = System([y - x^2, y^5 - x^2 * y^4], [x, y])
        store = MemoryCheckpoints()
        opts = (; dimensions = (1,), seed = 17, checkpoints = store, retry = false)
        D = nid(F; opts...)
        @test degrees(D) == Dict(1 => [2])
        @test ncertified(first(D.reports).result.certification) >= 2
        W = only(components(D))
        @test isnothing(certification(W))
        @test W.coverage === :numerical
        @test ndistinct_certified(W.square.certification) == 2
        @test all(p -> norm(F(p), Inf) < 1.0e-8, W.points)
        V = sample(W; seed = 19)
        @test isnothing(certification(V))
        @test ndistinct_certified(V.square.certification) == 2
        # A cached square solve must not bypass a requested common-zero proof.
        strict = nid(F; opts..., certify_overdetermined = true)
        @test isempty(components(strict))
        @test :unresolved in first(strict.reports).statuses
        @test isempty(components(nid(F; opts..., certified_tracking = true)))
        for method in (:slices, :u_regeneration, :regeneration)
            D = nid(example(:circle); method, seed = 17, certify_overdetermined = true)
            C = only(components(D, 1))
            @test isnothing(C.square)
            @test ndistinct_certified(certification(C)) == 2
        end
    end

    @testset "Inputs and evidence" begin
        @var x y p
        @test isempty(components(nid(System([1], [x, y]))))
        ambient = only(components(nid(System([0], [x, y]); projective = false)))
        @test dim(ambient) == 2 && degree(ambient) == 1
        @test_throws ArgumentError nid(System([x^2 - p], [x], [p]))
        d = nid(System([x^2 - p], [x], [p]); target_parameters = [1])
        @test length(components(d, 0)) == 2
        @test_throws ArgumentError nid(System([sin(x)], [x]))
        @test_throws ArgumentError nid(System([x^2 - 1], [x]); max_paths = 1)
        @test_throws ArgumentError regenerate(System([x^2 - 1], [x]); order = [2])
        @test_throws ArgumentError nid(System([x], [x]); method = :bad)
        F = System([x^2 + y^2 - 1, x - y], [x, y])
        for method in (:u_regeneration, :regeneration)
            D = nid(F; method, seed = 17, certified_tracking = true, batch_size = 1)
            @test length(components(D)) == 2
            @test all(W -> norm(F(only(W.points))) < 1.0e-10, D.components)
        end
    end

    @testset "Move, sample, and test membership" begin
        @var x y
        W = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1)
        @test W.coverage === :degree_bound
        V = sample(W; seed = 12)
        @test degree(V) == 2 && V.slice.A != W.slice.A
        back = move_slice(V, W.slice; seed = 13)
        @test all(x -> any(y -> x ≈ y, back.points), W.points)
        @test membership(W, [1, 0]) === :member
        @test membership(W, [0, 0]) === :nonmember
        events = NamedTuple[]
        observed = sample(W; seed = 12, progress = e -> push!(events, e))
        @test degree(observed) == degree(V)
        @test count(e -> e.kind === :start, events) == 1
        @test first(events).method === :move_slice
        @test last(events).kind === :finish && last(events).witnesses == 2
        @test_throws ArgumentError sample(W; progress = true, show_progress = false)
        empty!(events)
        HomotopyContinuation.Progress.with(
            e -> push!(events, e), :membership, W.system,
            nothing; mode = :membership
        ) do
            sample(W; seed = 12, show_progress = false)
        end
        @test [e.kind for e in events] == [:start, :finish]
        io = IOBuffer()
        panel = TerminalProgress(io; live = true, color = false, interval = 600)
        @test membership([[1, 0]], W; show_progress = panel) == [true]
        @test occursin("Points checked: 1 / 1", String(take!(io)))
        D = singular_locus(W; seed = 17)
        @test isempty(D)
        @test diagnose(D).status === :ok
        @test occursin("random_seed", sprint(show, MIME"text/plain"(), D))
        # The isolated singularity (1,1) of the other factor is off x = 0.
        Fline = System([expand(x * ((x * y - 1)^2 + (x - 1)^2))], [x, y])
        line = witness_set(Fline, LinearSubspace([0.0 1.0], [0.0]), [[0, 0]])
        restricted = singular_locus(line; seed = 17, show_progress = false)
        @test !isempty(witness_supersets(restricted)) && isempty(components(restricted))
        @test isempty(restricted) && isempty(collect(restricted))
        @test occursin("0 components", sprint(show, MIME"text/plain"(), restricted))

        # A restriction report has one vector of membership results per component.
        r = (; stage = :restriction, status = [[:nonmember], [:member, :inconclusive]])
        partial = NumericalIrreducibleDecomposition(D.system, D.sets, D.components, [r], D.seed)
        report = diagnose(partial)
        @test report.status === :partial
        @test only(report.events).indices == [2]
        @test occursin("membership_inconclusive", sprint(show, MIME"text/plain"(), partial))
        part = witness_set(W.system, W.slice, W.points[1:1])
        @test membership(part, W.points[2]) === :inconclusive
        @test_throws ArgumentError witness_set(W.system, W.slice, [W.points[1], W.points[1]])
        @test_throws ArgumentError witness_set(W.system, W.slice, [[0, 0]])
        @test_throws DimensionMismatch move_slice(W, rand_subspace(3; codim = 1))
        own = intersect_hypersurface(W, x^2 + y^2 - 1)
        @test degree(only(own.sets)) == 2 && dim(only(own.sets)) == 1
        cut = intersect_hypersurface(W, y)
        @test dim(only(cut.sets)) == 0 && degree(only(cut.sets)) == 2
        V = witness_set(System([y], [x, y]); dim = 1, projective = false)
        @test length(intersect_witness_sets(W, V)) == 2
    end

    @testset "Projection and projective slices" begin
        @var x y z a b c e s t
        W = witness_set(System([y^2 - x], [x, y]); dim = 1)
        P = project_witness(W, [1 0]; seed = 17)
        @test P.dimension == 1 && P.fiber_dimension == 0
        @test length(P.images) == 1 && length(P.lifts) == 2
        H = System([x * y - 1], [x, y])
        @test isempty(projection_fiber(H, [1 0], [0]).sets)
        @test length(projection_fiber(H, [1 0], [1]).components) == 1
        @test_throws ArgumentError projective_witness_sets(H, [0])
        F = System([t * a - s * b, t * b - s * c, t * c - s * e], [a, b, c, e, s, t])
        parts = projective_witness_sets(F, [(1, 0), (0, 1)]; groups = [[a, b, c, e], [s, t]], seed = 17)
        @test [part.degree for part in parts] == [3, 1]
        @test all(p -> norm(F(p)) < 1.0e-8, vcat(parts[1].points, parts[2].points))
    end

    @testset "Local algebra and critical points" begin
        @var x y z
        W = witness_set(example(:double); dim = 1)
        @test only(components(decompose(W))).trace_status === :heuristic_complete
        @test local_algebra(W).multiplicity == 2
        @test degree(sample(W; seed = 17)) == 1
        A = local_algebra(System([x^2, y^3], [x, y]), [0, 0])
        @test A.dimensions == [1, 3, 5, 6, 6] && A.multiplicity == 6
        @test local_algebra(System([x^2], [x, y]), [0, 0]; max_order = 3).status === :truncated
        @test_throws ArgumentError local_algebra(System([x^2], [x]), [1])
        G = System([z^2, z * (y + x^2)], [x, y, z])
        @test dim(only(nid(G).sets)) == 2
        S = only(singular_locus(G; expected_rank = 1, seed = 17).components)
        @test dim(S) == 1 && degree(S) == 2
        @test all(p -> abs(p[2] + p[1]^2) < 1.0e-8 && abs(p[3]) < 1.0e-8, S.points)
        node = local_branches(System([y^2 - x^2 * (x + 1)], [x, y]), [0, 0]; radius = 1.0e-3, neighborhood = 0.1)
        cusp = local_branches(System([y^2 - x^3], [x, y]), [0, 0]; radius = 1.0e-3, neighborhood = 0.1)
        @test length(node.cycles) == 2
        @test length(cusp.cycles) == 1
        crit = ed_critical_points(System([x^2 + y^2 - 1], [x, y]), [2, 0])
        @test sort([real(p[1]) for p in crit.real_points]) ≈ [-1, 1]
    end

    @testset "NumericalAlgebraicGeometry Submodule Isolation" begin
        HC = HomotopyContinuation
        @test HC.NumericalAlgebraicGeometry isa Module
        @test parentmodule(WitnessSet) === HC.NumericalAlgebraicGeometry
        @test parentmodule(NumericalIrreducibleDecomposition) === HC.NumericalAlgebraicGeometry
        @test parentmodule(PseudoWitnessSet) === HC.NumericalAlgebraicGeometry
        @test parentmodule(AuditReport) === HC.NumericalAlgebraicGeometry
        @test parentmodule(NewtonPolytopeResult) === HC.NumericalAlgebraicGeometry
        @test parentmodule(Implicitization) === HC.NumericalAlgebraicGeometry
        @test parentmodule(nid) === HC.NumericalAlgebraicGeometry
        @test parentmodule(witness_set) === HC.NumericalAlgebraicGeometry
        # Private NumericalAlgebraicGeometry internals stay encapsulated inside HC.NumericalAlgebraicGeometry
        for priv in (
                :_checked_set, :_LegTracker, :_StepSystems, :_witness_square,
                :_dd_rrqr_nullspace, :_two_approx_corank, :_hull_query_normal, :_pw_with,
            )
            @test isdefined(HC.NumericalAlgebraicGeometry, priv)
            @test !isdefined(HC, priv)
        end
    end
end

end
