using Test, HomotopyContinuation, HomotopyContinuation.ModelKit, Random
import Arblib

@testset "Conjugation on real parameter nodes" begin
    @var x y p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    opts = (;
        graph = :arc_grid, max_active_nodes = 2, edges_per_pair = 3,
        workers = 1, seed = 31, tearing = :none, progress = false,
    )
    @test !MonodromyOptions().conjugation
    @test last(HomotopyContinuation.Monodromy._monodromy_input(F, :unseeded)).conjugation
    @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, :unseeded; conjugation = false)).conjugation
    for mode in (:parameters, :unseeded)
        for kwargs in ((;), (; expected = 2), (; target_solutions_count = 2))
            @test last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; kwargs...)).conjugation
            @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; kwargs..., conjugation = false)).conjugation
        end
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; permutations = true)).conjugation
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; expected = 2, record_permutations = true)).conjugation
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; parameter_sampler = identity)).conjugation
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; symmetry = SymmetryGroup(z -> -z))).conjugation
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; distance = (a, b) -> abs(a[1] - b[1]))).conjugation
        @test !last(HomotopyContinuation.Monodromy._monodromy_input(F, mode; graph = :K4)).conjugation
    end
    slice = last(HomotopyContinuation.Monodromy._monodromy_input(F, :slice))
    @test slice.graph === :K4 && slice.stopping === :rounds && !slice.conjugation
    @test_throws ArgumentError MonodromyOptions(graph = :petal, conjugation = true)
    bad = System([x^2 - im * p], [x], [p])
    @test !last(HomotopyContinuation.Monodromy._monodromy_input(bad, :unseeded)).conjugation
    @test !last(HomotopyContinuation.Monodromy._monodromy_input(bad; expected = 2)).conjugation
    @test_throws ArgumentError monodromy_solve(bad, [1], [-im]; opts..., conjugation = true)

    # A real base already contains both signs after the seed is inserted.
    for mode in (:auto, :none, :full)
        r = monodromy_solve(F, [im], [-1]; opts..., conjugation = true, expected = 2, certify = mode)
        @test is_complete(r)
        @test r.statistics.tracked_paths == 0
        @test sort(imag.(only.(solutions(r)))) == [-1, 1]
        if mode !== :none
            @test distinctness_proven(certification(r))
            @test ndistinct_certified(certification(r)) == 2
        end
    end
    for (starts, q, n) in (([[im], [-im]], [-1], 2), ([[1]], [1], 1))
        r = monodromy_solve(F, starts, q; opts..., conjugation = true, expected = n)
        @test nsolutions(r) == n
        @test r.statistics.tracked_paths == 0
    end

    # No curve in this small neighborhood of -1 circles zero. Only the
    # conjugate at the real node can supply the other sign.
    a = -1 + 0.1im
    v = ComplexF64[sqrt(a)]
    fixed = (_, _) -> ComplexF64[-1]
    near = (; opts..., parameter_sampler = fixed, max_loops_no_progress = 1)
    control = monodromy_solve(F, v, [a]; near...)
    @test nsolutions(control) == 1
    for graph in (:arc_grid,), workers in (1, 2)
        r = monodromy_solve(F, v, [a]; near..., graph, workers, conjugation = true, record_permutations = true)
        @test nsolutions(r) == 2
        @test r.parameters == [a]
        @test all(z -> abs(only(z)^2 - a) < 1.0e-12, solutions(r))
        @test ndistinct_certified(certify(F, solutions(r), [a]; level = :full)) == 2
        @test all(isperm, eachcol(permutations(r; reduced = false)))
        @test all(p -> p == 1:length(p), eachcol(permutations(r)))
        @test r.statistics.tracking_failures == 0
    end
    # Honor the custom sampler. At a complex node conj(x) is not a root.
    complex = monodromy_solve(
        F, v, [a]; near..., conjugation = true,
        parameter_sampler = (_, _) -> ComplexF64[-1 + 0.2im]
    )
    @test nsolutions(complex) == 1

    # The first real draw comes after some empty checks. It reuses node
    # and edge slots, so the permanent edge IDs differ from their slots.
    # This discovery must cancel all previous stopping checks.
    for (graph, cap) in ((:arc_grid, 2),)
        draws = Ref(0)
        delayed = (_, _) -> begin
            i = (draws[] += 1)
            ComplexF64[i == 3 ? -1 : -1 + 0.001im * i]
        end
        r = monodromy_solve(
            F, v, [a]; opts..., graph, max_active_nodes = cap,
            conjugation = true, parameter_sampler = delayed, stopping = :connected
        )
        @test r.status == :heuristic_stop
        @test nsolutions(r) == ndistinct_certified(certification(r)) == 2
        @test draws[] == 23
        @test r.statistics.stagnant_cycles == 20
        @test r.statistics.tracking_failures == 0
    end

    # Keep the seed and its conjugate in one orbit if they are equivalent.
    g = SymmetryGroup(z -> -z)
    grouped = monodromy_solve(
        F, [im], [-1]; opts..., conjugation = true,
        symmetry = g, expand_orbits = true, expected_orbits = 1
    )
    @test norbits(grouped) == 1
    @test nsolutions(grouped) == 2
    @test grouped.statistics.tracked_paths == 0

    # Reflection must also preserve the actual Arb proof, not just its
    # double precision projection.
    cc = HomotopyContinuation.Certification.certify_cache(F)
    p0 = ComplexF64[-1]
    c = only(certify(F, [ComplexF64[im]], p0; level = :full).certificates)
    hi = HomotopyContinuation.Monodromy._refine_monodromy_certificate(cc, c, p0, 1, 256, true)
    @test is_certified(hi) && !isnothing(hi.arb_enclosure)
    mirror = HomotopyContinuation.Monodromy._reflected_certificate(hi, conj.(hi.solution))
    @test precision(mirror.arb_enclosure) == precision(hi.arb_enclosure)
    @test HomotopyContinuation.Certification._certificate_relation(hi, mirror) == :distinct
    other = only(certify(F, [ComplexF64[-im]], p0; level = :full).certificates)
    @test HomotopyContinuation.Certification._certificate_relation(mirror, other) == :same
    @test HomotopyContinuation.Certification._certificate_relation(hi, HomotopyContinuation.Monodromy._reflected_certificate(mirror, hi.solution)) == :same

    # Keep the same random draws after the first real node. A real base
    # uses a complex auxiliary node, avoiding an all-real line by default.
    for base in (ComplexF64[a], ComplexF64[-1])
        rng = Xoshiro(45)
        for enabled in (false, true)
            o = MonodromyOptions(graph = :arc_grid, max_active_nodes = 3, conjugation = enabled)
            G = HomotopyContinuation.Monodromy._build_initial_graph(
                1, base, o, copy(rng); pool_mode = :certified, cert_level = :mild,
                auto_escalate_arb = true, F_cert = F, homogeneous_p = false, graph_kind = :arc_grid, protected_node = 1
            )
            @test G.nodes[1].pool.real_system == isreal(only(base))
            @test G.nodes[2].pool.real_system == (enabled && !isreal(only(base)))
            ref = copy(rng)
            HomotopyContinuation.Monodromy._default_param_sampler(ref, base)
            @test G.nodes[3].p == HomotopyContinuation.Monodromy._default_param_sampler(ref, base)
        end
    end

    # The conjugate is a new root after linear elimination, too.
    torn = System([x^2 - p, y - x - 1], [x, y], [p])
    r = monodromy_solve(
        torn, [im, 1 + im], [-1]; opts..., tearing = :safe,
        conjugation = true, expected = 2
    )
    @test is_complete(r)
    @test r.statistics.tracked_paths == 0
    @test ndistinct_certified(certification(r)) == 2
    @test all(z -> abs(z[2] - z[1] - 1) < 1.0e-12, solutions(r))

    # The zero coordinate and nearly real parameter safeguards still apply.
    @test HomotopyContinuation.Monodromy._needs_base_recentering(F, [ComplexF64[im]], ComplexF64[0], cc; conjugation = true)
    @test HomotopyContinuation.Monodromy._needs_base_recentering(F, [ComplexF64[im]], ComplexF64[-1 + 1.0e-16im], cc; conjugation = true)
    @test HomotopyContinuation.Monodromy._needs_base_recentering(F, [ComplexF64[im]], ComplexF64[-1], cc)
    @test !HomotopyContinuation.Monodromy._needs_base_recentering(F, [ComplexF64[im]], ComplexF64[-1], cc; conjugation = true)

    # Persist both the real pool and the pending work on its incident edges.
    args = (; opts..., conjugation = true, stopping = :connected)
    direct = monodromy_solve(F, v, [a]; args...)
    @test direct.status == :heuristic_stop
    @test nsolutions(direct) == 2
    saved = (; args..., checkpoints = MemoryCheckpoints(), checkpoint_interval = 0)
    pause = monodromy_solve(F, v, [a]; saved..., stop_callback = (_, _, st) -> st.tracked_paths >= 1)
    @test pause.status == :callback_stop
    resumed = monodromy_solve(F, v, [a]; saved...)
    @test resumed.status == direct.status
    @test solutions(resumed) == solutions(direct)
    @test resumed.statistics.tracked_paths == direct.statistics.tracked_paths
end

@testset "Full fibers and component searches with supplied starts" begin
    @var x p
    # The graphs x = ±im*p never meet at a regular parameter. Continuation
    # cannot exchange them, but conjugation at a real parameter does.
    F = System([x^2 + p^2], [x], [p])
    opts = (; workers = 1, seed = 31, progress = false)
    r = monodromy_solve(F; opts...)
    @test ncertified_distinct(r) == nsolutions(r) == 2
    @test nsolutions(monodromy_solve(F; opts..., conjugation = false)) == 1
    a = 1 - 0.25im
    seeded = monodromy_solve(F, [im * a], [a]; opts..., conjugation = false)
    @test only(only(solutions(seeded))) ≈ im * a
    full = monodromy_solve(F, [im * a], [a]; opts...)
    @test ncertified_distinct(full) == nsolutions(full) == 2
    for target in ((; expected = 2), (; target_solutions_count = 2))
        r = monodromy_solve(F, [im], [1]; opts..., target...)
        @test is_complete(r) && ncertified_distinct(r) == 2
        @test r.statistics.tracked_paths == 0
        @test sort(imag.(only.(solutions(r)))) == [-1, 1]
    end
    @test is_complete(monodromy_solve(F; opts..., expected = 2))

    # Each component y = ±im*x has two roots. A target of two can mean
    # one component. Disable reflection to stay on the selected component.
    @var y
    G = System([x^2 - p, y^2 + p], [x, y], [p])
    selected = monodromy_solve(G, [1, im], [1]; opts..., expected = 2, conjugation = false)
    @test is_complete(selected) && ncertified_distinct(selected) == 2
    @test all(z -> z[2] ≈ im * z[1], solutions(selected))
    both = monodromy_solve(G, [1, im], [1]; opts..., expected = 4)
    @test is_complete(both) && ncertified_distinct(both) == 4
    @test count(z -> z[2] ≈ im * z[1], solutions(both)) == 2
end
