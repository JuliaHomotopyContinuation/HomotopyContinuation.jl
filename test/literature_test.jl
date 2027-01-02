module LiteratureTests

using Test, LinearAlgebra, Random
include(joinpath(@__DIR__, "fixtures", "nag", "literature", "compare.jl"))
include(joinpath(@__DIR__, "fixtures", "nag", "literature", "central.jl"))

@testset "Published systems and equation checks" begin
    @test length(cases) == 114
    @test length(Set((d["equations"], get(d, "values", [])) for d in values(cases))) == length(cases)
    @test sum(d -> length(d["equations"]), values(cases)) == 442
    @test_throws ErrorException Literature.polynomial(:(sin(x)), Dict(:x => 1), identity)
    @test_throws ErrorException Literature.polynomial(:(x^(-2)), Dict(:x => 1), identity)
    @testset "$name" for name in sort(collect(keys(cases)))
        problem = system(name)
        d = problem.data
        @test !isempty(d["paper"]) && !isempty(d["section"])
        @test size(problem.F) == (length(d["equations"]), length(d["variables"]))
        for seed in (17, 29, 43)
            r = probe(problem, seed)
            @test all(<(1.0e-9), r.values)
            @test all(<(1.0e-9), r.derivatives)
        end
    end
end

@testset "Reference dimensions, degrees and witnesses" begin
    # Keep the more expensive full survey out of the default test suite.
    for name in (
            "concurrent_lines", "perturbed_lines", "pierced_spheres", "elliptope",
            "cone", "toric_surface", "whitney_umbrella", "nodal_cubic", "local_quintic",
            "double_circle", "real_line", "quadratic_discriminant", "discriminant_fiber",
            "adhm_instanton_21", "adjacent_minors_2x5", "funtf_f32_curves",
            "filter_bank_f633_surface", "breiding2026_rational_curve", "kuramoto_4cycle_torus",
            "hauenstein_biprojective_ex412", "twisted_cubic_p3",
        )
        @testset "$name" begin
            p = system(name)
            r = trial(p)
            @test r.checked && r.status in (:ok, :recovered)
            @test r.profile == get(p.data, "profile", get(p.data, "multidegrees", nothing))
            @test haskey(p.data, "multidegrees") ? ismissing(r.trace) : r.trace
        end
    end
end

@testset "Multiple witnesses on the original slices" begin
    # Count distinct geometric witnesses, then compare their multiplicities
    # with the number of paths. The catalog counts each component once.
    multiple = [
        "alrashed_ex53" => [2, 2],
        "bhl_double_real_line_mixed" => [2],
        "dayton_ultrasingular_surface_c5" => fill(4, 12),
        "hosten_shapiro_binomial" => [2, 2, 4],
        "lines_in_3space_k23prime_nonradical" => fill(2, 8),
        "macaulay_pair" => [3],
        "zeng_ultrasingular_curve_c4" => fill(4, 6),
    ]
    @testset "$name" for (name, mult) in multiple
        p = system(name)
        # Regeneration discards components with multiplicities.
        D = nid(
            p.F; projective = false, method = :slices, seed = 17, workers = 1, max_paths = 1024, progress = false,
            certify_overdetermined = true
        )
        r = check_decomposition(p, D)
        @test r.checked && r.trace && r.status === :recovered
        @test r.profile == p.data["profile"]
        found = Int[]
        for s in D.reports, t in get(s, :decisions, [])
            haskey(t, :multiplicity) || continue
            @test all(i -> s.raw_statuses[i] === :singular && s.statuses[i] === :deflated, t.indices)
            @test t.multiplicity == length(t.indices)
            W = D.sets[t.witness_set]
            @test W.slice === s.slice
            @test local_algebra(W, t.point; max_order = t.multiplicity).multiplicity == t.multiplicity
            push!(found, t.multiplicity)
        end
        @test sort(found) == mult
        if name == "macaulay_pair"
            points = [only(W.points) for W in components(D, 0)]
            @test any(x -> norm(x) < 1.0e-10, points)
            @test any(x -> norm(x - [-2, 2]) < 1.0e-10, points)
            @test_throws ArgumentError witness_set(p.F; dim = 0, seed = 17)
        end
    end
end

@testset "Membership and alternative slice solves" begin
    for (name, action) in (
            ("alrashed_ex511_spheres_parabolas", :cofactor_solve),
            ("cyclic4_embedded_points", :membership),
        )
        p = system(name)
        r = trial(p)
        @test r.status === :recovered && r.checked && r.trace
        @test r.profile == p.data["profile"]
        s = only(filter(s -> s.stage === :slice && s.dimension == 0, r.reports))
        @test all(HomotopyContinuation.NumericalAlgebraicGeometry._resolved_path, s.statuses)
        if action === :cofactor_solve
            @test s.retry.action === action && s.retry.accepted
            @test :failed in s.retry.first.statuses && s.paths < s.retry.first.paths
        else
            @test all(t -> t.action === action, s.decisions)
            @test count(==(:higher_dimensional), s.statuses) == 20
        end
    end
end

@testset "Retry without scaling for a quiver slice" begin
    # The first solve has uncertified endpoints.
    # Limit the test to this layer. No higher sets are available here,
    # so the remaining singular paths must still be reported.
    F = system("c3z3_quiver_moduli_generic").F
    D = witness_superset(F; projective = false, seed = 43, dimensions = (2,), workers = 1, max_paths = 128)
    s = only(D.reports)
    @test s.retry.accepted && s.retry.action in (:unscaled_solve, :unscaled_cauchy)
    @test :unresolved in s.retry.first.statuses
    @test all(c -> c.consistent, s.result.clusters)
    @test isempty(s.result.unsure)
    @test count(==(:singular), s.statuses) == 96
    @test diagnose(D).status === :partial && isempty(D.sets)
end

@testset "Component identity and isolated solutions" begin
    p = system("pierced_spheres")
    for method in (:slices, :u_regeneration, :regeneration)
        D = nid(p.F; projective = false, seed = 17, method, progress = false, certify_overdetermined = true)
        result = check_decomposition(p, D)
        @test result.checked && result.trace && result.profile == p.data["profile"]
        # Three degree-two groups alone cannot establish the partition.
        factors((x, y, z)) = (x^2 + y^2 + z^2 - 1, x^2 + y^2 + z^2 - 4, 100x^2 + 100y^2 + z^2 - 9)
        for i in 1:3
            @test count(W -> all(q -> abs(factors(q)[i]) < 1.0e-7, W.points), D.components) == 1
        end
    end
    D = nid(system("discriminant_fiber").F; projective = false, seed = 17, progress = false)
    for p in ([-2, 1], [2, -1])
        @test any(W -> norm(only(W.points) - p) < 1.0e-9, components(D, 0))
    end
end

@testset "Parallel trace, tangent kernel and local branches" begin
    # Leykin, Rodriguez and Sottile, Example 5. The sum of x+1 is (13-t)/3.
    W = only(nid(system("folium").F; projective = false, seed = 17, progress = false).components)
    for t in (1, 2, 3)
        V = move_slice(W, LinearSubspace([-1 2], [t]); seed = 17)
        @test degree(V) == 3
        @test sum(z[1] + 1 for z in V.points) ≈ (13 - t) / 3 atol = 1.0e-9
    end
    F = system("whitney_umbrella").F
    @test size(tangent_space(F, [0, 0, 1]), 2) == 3
    @test size(tangent_space(F, [1, 1, 1]), 2) == 2
    A = local_algebra(system("macaulay_pair").F, [0, 0])
    @test A.multiplicity == 3
    @test A.dimensions == [1, 2, 3, 3]
    for (name, center, lengths) in (
            ("concurrent_lines", [1, 0], [1, 1, 1, 1]),
            ("perturbed_lines", [1, 0], [1, 1, 1, 1]), ("nodal_cubic", [0, 0], [1, 1]),
            ("two_cusps", [0, 0], [2]),
        )
        local_result = local_branches(system(name).F, center; radius = 0.01, neighborhood = 0.15)
        @test sort(length.(local_result.cycles)) == lengths
    end
end

@testset "Central curve and disjoint support, equation (7)" begin
    p = system("central_curve")
    flats = central_flats()
    @test flats.affine == [[1, 1], [1, 1], [1, 1], [2, 1], [3, 1]]
    @test flats.at_infinity == p.data["at_infinity"]
    @test sort([flats.affine; flats.at_infinity]) ==
        [[1, 1], [1, 1], [1, 1], [1, 1], [2, 1], [2, 1], [2, 1], [2, 1], [2, 1], [3, 1], [3, 1]]
    @test sort([flats.affine; [[1, 10]]]) == p.data["profile"]
    # The first budget can leave a singleton outside the degree-ten orbit.
    # A default retry may continue that partition from its last saved loop.
    store = MemoryCheckpoints()
    opts = (; seed = 17, dimensions = (1,), checkpoints = store, progress = false)
    limited = nid(p.F; projective = false, opts..., max_loops_no_progress = 15)
    first_attempt = last(limited.reports).result
    if haskey(first_attempt, :retry)
        @test first_attempt.retry.limit == 15
    end
    resumed = nid(p.F; projective = false, opts...)
    result = last(resumed.reports).result
    @test sort(degree.(components(resumed))) == [1, 1, 1, 10]
    @test all(result.verified)
    if haskey(result, :retry)
        @test result.retry.limit <= 1000
        @test result.retry.accepted
    end
    for W in components(resumed)
        @test all(x -> (abs(x[5] * x[12]) > 1.0e-9) == (degree(W) == 10), W.points)
    end
    for seed in (17, 29)
        (; R, points) = central_slice(seed)
        @test ndistinct_certified(R.certification) == length(points) == 10
        @test distinctness_proven(R.certification)
        @test all(x -> residual_ok(p, x) && abs(x[5] * x[12]) > 1.0e-9, points)
    end
end

end
