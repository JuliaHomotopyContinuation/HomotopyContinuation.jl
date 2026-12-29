using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Test

@testset "Monodromy Solver (WP-M1 .. WP-M4)" begin

    @testset "1. Input Validation & Error Contracts" begin
        @var x y z a b

        # Consistent overdetermined (m > n) now supported natively (WP-OD5)
        F_over = InterpretedSystem(
            System(
                [x^2 - a, y^2 - b, (x^2 - a) + 2 * (y^2 - b)];
                variables = [x, y], parameters = [a, b]
            )
        )
        R_over = monodromy_solve(F_over; expected = 4, seed = 1, workers = 1)
        @test nsolutions(R_over) == 4 && is_complete(R_over)

        # Underdetermined (m < n)
        F_under = InterpretedSystem(
            System(
                [x^2 + y^2 - a];
                variables = [x, y], parameters = [a]
            )
        )
        @test_throws ArgumentError monodromy_solve(F_under)

        # Parameterless (k == 0)
        F_noparam = InterpretedSystem(System([x^2 - 1, y^2 - 2]; variables = [x, y]))
        @test_throws ArgumentError monodromy_solve(F_noparam)
        @test_throws ArgumentError start_pair(F_noparam)

        # `trace_test = :always` on Vector parameter system must throw informative ArgumentError
        F_sq = InterpretedSystem(
            System(
                [x^2 - a, y^2 - b];
                variables = [x, y], parameters = [a, b]
            )
        )
        err = try
            monodromy_solve(F_sq; trace_test = :always, seed = 1, workers = 1)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("verify_completeness", sprint(showerror, err))

        # Invalid option validation
        @test_throws ArgumentError MonodromyOptions(; expected = 0)
        @test_throws ArgumentError MonodromyOptions(; expected_orbits = 2) # missing symmetry
        @test_throws ArgumentError MonodromyOptions(; max_loops_no_progress = 0)
        @test_throws ArgumentError MonodromyOptions(; min_solutions = 0)
        @test_throws ArgumentError MonodromyOptions(; timeout = 0.0)
        @test_throws ArgumentError MonodromyOptions(; trace_test = :bogus)
        @test_throws ArgumentError MonodromyOptions(; trace_tol = -1.0e-6)
        @test_throws ArgumentError MonodromyOptions(; certify = :bogus)
        @test_throws ArgumentError MonodromyOptions(; profile = :bogus)
        @test_throws ArgumentError MonodromyOptions(; tearing = :bogus)
        @test_throws ArgumentError MonodromyOptions(; workers = 0)
        @test_throws ArgumentError MonodromyOptions(; graph = :bogus)
        @test_throws ArgumentError MonodromyOptions(; max_active_nodes = 1)

        # Invalid start solution (far from zero) with check_starts = true
        R_bad = monodromy_solve(
            F_sq, ComplexF64[10.0, 10.0], ComplexF64[1.0, 1.0];
            check_starts = true, seed = 1, workers = 1
        )
        @test R_bad.status === :invalid_start
        @test !is_complete(R_bad)
        @test nsolutions(R_bad) == 0
        @test results(R_bad) isa Vector{PathResult} && isempty(results(R_bad))

        # Dimension mismatches
        @test_throws DimensionMismatch monodromy_solve(F_sq, ComplexF64[1.0], ComplexF64[1.0, 1.0])
        @test_throws DimensionMismatch monodromy_solve(F_sq, ComplexF64[1.0, 1.0], ComplexF64[1.0])
    end

    @testset "2. Exact Analytic Parameter Jacobian & 3-Tier start_pair" begin
        @var x y z p1 p2 p3 p4

        # Verify `_eval_and_param_jac!` against central finite differences on nonlinear params + defs
        @var w
        F_ad = InterpretedSystem(
            System(
                [w^2 + p1 * p2 * x - p3, y^2 - p2 * w + p1^2 * y - p4];
                variables = [x, y],
                parameters = [p1, p2, p3, p4],
                defs = [w => x * y + p1 - p2],
            )
        )
        x_test = ComplexF64[0.7 - 0.3im, -0.4 + 0.8im]
        p_test = ComplexF64[1.1 + 0.2im, -0.6 + 0.5im, 0.3 - 0.9im, 0.8 + 0.4im]
        u_ad = zeros(ComplexF64, 2)
        Jp_ad = zeros(ComplexF64, 2, 4)
        HomotopyContinuation.Monodromy._eval_and_param_jac!(u_ad, Jp_ad, F_ad, x_test, p_test)
        h = 1.0e-6
        Jp_fd = zeros(ComplexF64, 2, 4)
        u_p = zeros(ComplexF64, 2); u_m = zeros(ComplexF64, 2)
        for j in 1:4
            pp = copy(p_test); pp[j] += h
            pm = copy(p_test); pm[j] -= h
            ModelKit.evaluate!(u_p, F_ad, x_test, pp)
            ModelKit.evaluate!(u_m, F_ad, x_test, pm)
            Jp_fd[:, j] .= (u_p .- u_m) ./ (2h)
        end
        @test norm(Jp_ad - Jp_fd) < 1.0e-9

        # Tier 1: linear in p with k > n -> dense nonzero parameters (not sparse k-n zeros!)
        F_lin = InterpretedSystem(
            System(
                [
                    p1 * x^2 + p2 * x * y + p3 * y^2 + p4,
                    p2 * x^2 + p3 * y^2 + p4 * x + p1,
                ];
                variables = [x, y], parameters = [p1, p2, p3, p4]
            )
        )
        sp1 = start_pair(F_lin; rng = Random.Xoshiro(42))
        @test sp1 !== nothing
        x0, p0 = sp1
        @test norm(F_lin(x0, p0)) < 1.0e-13
        @test all(z -> abs(z) > 1.0e-4, p0) # all 4 parameters generically nonzero!

        # Tier 1 reproducibility + zero global RNG side effect
        rng_snap = copy(Random.default_rng())
        sp1_rep = start_pair(F_lin; rng = Random.Xoshiro(42))
        @test sp1_rep == sp1
        @test Random.default_rng() == rng_snap

        # Tier 1 with prior_parameters
        prior = ComplexF64[10.0 + 1.0im, -8.0 + 2.0im, 6.0 - 3.0im, 5.0 + 4.0im]
        sp_pr = start_pair(F_lin; prior_parameters = prior, rng = Random.Xoshiro(7))
        @test sp_pr !== nothing
        @test norm(F_lin(sp_pr[1], sp_pr[2])) < 1.0e-13

        # Tier 1 with parameter-free equation I_0
        F_i0 = InterpretedSystem(
            System(
                [x^2 + y^2 - 1, p1 * x + p2 * y + p3];
                variables = [x, y], parameters = [p1, p2, p3]
            )
        )
        sp_i0 = start_pair(F_i0; rng = Random.Xoshiro(11))
        @test sp_i0 !== nothing
        @test norm(F_i0(sp_i0[1], sp_i0[2])) < 1.0e-13

        # Tier 2: nonlinear in p
        F_nl = InterpretedSystem(
            System(
                [x^2 + p1^2 * y - p2^2, x * y - p1 * p2 + p2];
                variables = [x, y], parameters = [p1, p2]
            )
        )
        sp_nl = start_pair(F_nl; rng = Random.Xoshiro(19))
        @test sp_nl !== nothing
        @test norm(F_nl(sp_nl[1], sp_nl[2])) < 1.0e-13

        # Tier 2: under-parameterized (1 <= k < n)
        F_underp = InterpretedSystem(
            System(
                [x^2 + y^2 - 2, x * y - p1];
                variables = [x, y], parameters = [p1]
            )
        )
        sp_up = start_pair(F_underp; rng = Random.Xoshiro(23))
        @test sp_up !== nothing
        @test norm(F_underp(sp_up[1], sp_up[2])) < 1.0e-13

        # Tier 3: direct offset-homotopy fallback verification
        sp_t3 = HomotopyContinuation.Monodromy._start_pair_tier3(
            F_nl, ones(2), Random.Xoshiro(29),
            HomotopyContinuation.Certification.certify_cache(F_nl), 10
        )
        @test sp_t3 !== nothing
        @test norm(F_nl(sp_t3[1], sp_t3[2])) < 1.0e-12

        # Inconsistent system returns `nothing` cleanly instead of throwing TypeError
        F_inc = InterpretedSystem(System([x - x + 1]; variables = [x], parameters = [p1]))
        @test start_pair(F_inc; rng = Random.Xoshiro(1), max_tries = 1) === nothing

        # Untorn fallback when tearing prevents start_pair from finding a seed (e.g. projective M2 at seed 127)
        @var ma[1:2] mx[1:2] ms[1:2] mz mm[0:5]
        mf0 = ma[1] + ma[2]
        mf1 = ma[1] * mx[1] + ma[2] * mx[2]
        mf2 = ma[1] * (mx[1]^2 + ms[1] * mz) + ma[2] * (mx[2]^2 + ms[2] * mz)
        mf3 = ma[1] * (mx[1]^3 + 3 * ms[1] * mx[1] * mz) + ma[2] * (mx[2]^3 + 3 * ms[2] * mx[2] * mz)
        mf4 = ma[1] * (mx[1]^4 + 6 * ms[1] * mx[1]^2 * mz + 3 * ms[1]^2 * mz^2) +
            ma[2] * (mx[2]^4 + 6 * ms[2] * mx[2]^2 * mz + 3 * ms[2]^2 * mz^2)
        mf5 = ma[1] * (mx[1]^5 + 10 * ms[1] * mx[1]^3 * mz + 15 * mx[1] * ms[1]^2 * mz^2) +
            ma[2] * (mx[2]^5 + 10 * ms[2] * mx[2]^3 * mz + 15 * mx[2] * ms[2]^2 * mz^2)
        M2 = System([mf0, mf1, mf2, mf3, mf4, mf5] - mm .* mz .^ (1:6), variables = [ma; mx; ms; mz], parameters = mm)
        relabel2 = let S2 = SymmetricGroup(2)
            v -> map(p -> [v[1:2][p]..., v[3:4][p]..., v[5:6][p]..., v[7]], S2)
        end
        R_m2 = monodromy_solve(
            M2; group_action = relabel2, show_progress = false,
            threading = false, max_loops_no_progress = 10, seed = 127
        )
        @test nsolutions(R_m2) == 9
    end

    @testset "3. Determinism, Certification Modes & Stopping Semantics" begin
        @var x y a b c d
        # Generic 2-conic intersection (4 roots) and 2-cubic product (9 roots)
        F9 = InterpretedSystem(
            System(
                [x^3 - a, y^3 - b];
                variables = [x, y], parameters = [a, b]
            )
        )

        # 100% bitwise determinism at workers == 1 and zero global RNG mutation
        rng_before = copy(Random.default_rng())
        R1 = monodromy_solve(F9; expected = 9, workers = 1, seed = 2026)
        R2 = monodromy_solve(F9; expected = 9, workers = 1, seed = 2026)
        @test Random.default_rng() == rng_before
        @test is_complete(R1)
        @test R1.status === :complete
        @test nsolutions(R1) == 9
        @test solutions(R1) == solutions(R2)
        @test parameters(R1) == parameters(R2)
        @test R1.statistics.tracked_paths == R2.statistics.tracked_paths
        @test isnan(trace_error(R1))
        @test occursin("MonodromyResult", sprint(show, R1))

        # O(1) certification reuse & modes (:auto, :mild, :full, :none)
        C1 = certification(R1)
        @test C1 !== nothing
        @test ncertified(C1) == 9
        @test ndistinct_certified(C1) == 9
        @test distinctness_proven(C1)
        @test certify(R1) === C1 # exact O(1) cached object reuse!

        R_mild = monodromy_solve(F9; expected = 9, certify = :mild, workers = 1, seed = 3)
        @test ncertified(certification(R_mild)) == 9

        R_full = monodromy_solve(F9; expected = 9, certify = :full, workers = 1, seed = 3)
        @test ncertified(certification(R_full)) == 9

        R_none = monodromy_solve(F9; expected = 9, certify = :none, workers = 1, seed = 3)
        @test nsolutions(R_none) == 9
        @test certification(R_none) === nothing
        C_post = certify(R_none)
        @test ncertified(C_post) == 9 && ndistinct_certified(C_post) == 9

        # Unknown-count stopping (`:heuristic_stop`, `!is_complete`)
        R_unk = monodromy_solve(F9; workers = 1, seed = 5)
        @test R_unk.status === :heuristic_stop
        @test !is_complete(R_unk)
        @test nsolutions(R_unk) == 9
        limited = monodromy_solve(F9; workers = 1, seed = 5, max_loops_no_progress = 4)
        @test limited.status === :inconclusive && !is_complete(limited)
        # At four rounds this draw has reached only one factor. A fixed
        # budget alone cannot establish that the other roots are absent.
        @test nsolutions(limited) == ncertified_distinct(limited) == 3
        fixed = monodromy_solve(
            F9; workers = 1, seed = 5, stopping = :rounds,
            max_loops_no_progress = 4
        )
        @test fixed.status === :heuristic_stop && solutions(fixed) == solutions(limited)
        legacy = monodromy_solve(
            F9; graph = :K4, workers = 1, seed = 5,
            max_loops_no_progress = 4
        )
        @test legacy.status === :heuristic_stop && nsolutions(legacy) == 9

        @testset "Path evidence for the accepted fiber" begin
            F3 = System([x^3 - a], [x], [a])
            petal = monodromy_solve(
                F3, [-im], [im];
                graph = :petal, workers = 1, seed = 5, expected = 3
            )
            @test is_complete(petal)
            seed_record = first(results(petal))
            @test solution(seed_record) ≈ [-im]
            @test isempty(seed_record.attempts) && steps(seed_record) == 0
            @test start_solution(seed_record) ≈ [-im] && isnan(accuracy(seed_record))
            @test all(r -> steps(r) > 0, results(petal)[2:end])
            for R in (R1, R_none, legacy, petal)
                @test results(R) isa Vector{PathResult}
                @test nresults(R) == nsolutions(R) == length(results(R))
                @test solution.(results(R)) == solutions(R) == collect(R)
                @test all(is_nonsingular, results(R))
                tracked = filter(r -> !isempty(r.attempts), results(R))
                @test !isempty(tracked)
                # The automatic graph can find the other roots by conjugation.
                @test all(results(R)) do r
                    !isempty(r.attempts) || !isnothing(start_solution(r)) ||
                        any(t -> solution(t) ≈ conj.(solution(r)), tracked)
                end
                @test all(r -> steps(r) > 0 && !isnothing(start_solution(r)), tracked)
                # The worker reuses its buffers after every chunk and loop.
                @test all(r -> solution(only(r.attempts)) ≈ solution(r), tracked)
                @test all(r -> isfinite(accuracy(r)), tracked)
            end
        end
        for seed in (15, 22, 34, 38, 42)
            # Five empty rounds used to end these searches before the target.
            target = monodromy_solve(F9; workers = 1, seed, expected = 9)
            @test is_complete(target) && ncertified_distinct(target) == 9
        end

        # `stop_callback` stopping
        R_cb = monodromy_solve(
            F9; workers = 1, seed = 5,
            stop_callback = (ns, no, st) -> ns >= 3
        )
        @test R_cb.status === :callback_stop
        @test nsolutions(R_cb) >= 3

        # Accepts bare ModelKit.System directly (not just InterpretedSystem)
        F_bare = System(
            [a * x^2 + b * y^2 - 1, c * x * y + d * x - 1];
            variables = [x, y], parameters = [a, b, c, d]
        )
        R_bare = monodromy_solve(F_bare; expected = 4, workers = 1, seed = 17)
        @test is_complete(R_bare) && nsolutions(R_bare) == 4
    end

    @testset "4. Seeded Mode, Base Recentering, Multi-Start & Tier-1 Tearing" begin
        @var x1 x2 x3 x4 a b c

        # Without conjugation, a real base triggers recentering and transport back to p0.
        F_real = InterpretedSystem(
            System(
                [x1^2 + x2^2 - a, x1 * x2 - b];
                variables = [x1, x2], parameters = [a, b]
            )
        )
        p_real = Float64[5.0, 2.0]
        x_seed = ComplexF64[2.0, 1.0] # 2^2 + 1^2 = 5, 2*1 = 2
        R_rec = monodromy_solve(
            F_real, x_seed, p_real; expected = 4, workers = 1,
            seed = 9, conjugation = false
        )
        @test is_complete(R_rec)
        @test nsolutions(R_rec) == 4
        @test parameters(R_rec) == ComplexF64.(p_real)
        @test all(s -> norm(F_real(s, p_real)) < 1.0e-12, solutions(R_rec))
        @test solution.(results(R_rec)) == solutions(R_rec)
        @test all(r -> steps(r) > 0 && residual(r) < 1.0e-12, results(R_rec))
        @test certification(R_rec) !== nothing
        @test ncertified(certification(R_rec)) == 4

        # Multi-start seeding
        R_multi = monodromy_solve(
            F_real, [ComplexF64[2.0, 1.0], ComplexF64[1.0, 2.0]], p_real;
            expected = 4, workers = 1, seed = 9
        )
        @test is_complete(R_multi) && nsolutions(R_multi) == 4

        # Tier-1 tearing + certificate lifting to full 4-variable space
        F_tear = InterpretedSystem(
            System(
                [
                    x3 - 2 * x1 + x2 - 1,
                    x4 - x3 - 3 * x1 + 2,
                    x1^2 + x2 * x3 - a,
                    x2^2 + x1 * x4 - b * x1 - c,
                ];
                variables = [x1, x2, x3, x4], parameters = [a, b, c]
            )
        )
        R_torn = monodromy_solve(F_tear; expected = 4, tearing = :safe, workers = 1, seed = 13)
        @test is_complete(R_torn)
        @test nsolutions(R_torn) == 4
        @test solution.(results(R_torn)) == solutions(R_torn)
        @test all(
            s -> length(s) == 4 && norm(F_tear(s, parameters(R_torn))) < 1.0e-12,
            solutions(R_torn)
        )
        C_torn = certification(R_torn)
        @test C_torn !== nothing && ncertified(C_torn) == 4 && ndistinct_certified(C_torn) == 4
        @test all(cert -> length(cert.solution) == 4, certificates(C_torn))

        # Downstream solve(R_torn, q) + Solver(R_torn) multi-target sweep
        q1 = ComplexF64[1.7 - 0.4im, -0.9 + 1.2im, 0.5 + 0.8im]
        q2 = ComplexF64[-2.1 + 0.6im, 0.4 - 1.5im, -0.7 + 0.3im]
        S1 = solve(R_torn, q1; certify = :mild)
        @test length(solutions(S1)) == 4
        @test ncertified(S1.certification) == 4
        S1_kw = solve(R_torn; target_parameters = q1)
        @test length(solutions(S1_kw)) == 4

        sv = Solver(R_torn; workers = 1)
        S_a = solve(sv, R_torn, q1)
        S_b = solve(sv, R_torn, q2)
        @test length(solutions(S_a)) == 4 && length(solutions(S_b)) == 4
        @test all(s -> norm(F_tear(s, q2)) < 1.0e-12, solutions(S_b))
    end

    @testset "Return to the requested parameters" begin
        @var x y p
        # A regular seed at p=0, but the second root escapes to infinity.
        escape = System([p * x^2 + x - 1, y - x - 1]; variables = [x, y], parameters = [p])
        for mode in (:auto, :none)
            R = monodromy_solve(
                escape, [1.0, 2.0], [0.0]; expected = 2,
                graph = :K4, workers = 1, seed = 1, tearing = :none, certify = mode
            )
            @test R.status === :incomplete_return && !is_complete(R)
            @test nsolutions(R) == norbits(R) == 1
            @test only(solutions(R)) ≈ [1, 2]
            @test solution(only(results(R))) ≈ [1, 2]
            @test steps(only(results(R))) > 0
            @test orbits(R) == [[1]]
            @test mode === :none ? isnothing(certification(R)) : ncertified(certification(R)) == 1
        end

        # Three paths can report success although two coalesce at a double root.
        merge = System([x^3 - x^2 - p, y - x - 1]; variables = [x, y], parameters = [p])
        for tear in (:none, :safe)
            R = monodromy_solve(
                merge, [1.0, 2.0], [0.0]; expected = 3,
                graph = :K4, workers = 1, seed = 1, tearing = tear, record_permutations = true
            )
            @test R.status === :incomplete_return && !is_success(R)
            @test solution.(results(R)) == solutions(R)
            @test ndistinct_certified(certification(R)) < 3
            @test isempty(permutations(R; reduced = false))
        end

        # Both endpoints of a regular return must include the eliminated variable.
        regular = System([x^2 - p, y - x - 1]; variables = [x, y], parameters = [p])
        R = monodromy_solve(
            regular, [1.0, 2.0], [1.0]; expected = 2,
            graph = :K4, workers = 1, seed = 1, tearing = :safe
        )
        @test is_complete(R) && nsolutions(R) == 2
        @test ndistinct_certified(certification(R)) == 2
        @test all(s -> s[2] ≈ s[1] + 1, solutions(R))
        @test all(c -> c.solution ≈ solutions(R)[c.index], certificates(certification(R)))

        # Widen just the root enclosures to exercise a pair whose original
        # uniqueness boxes still identify the two roots.
        original = certification(R)
        wide = [
            HomotopyContinuation.SolutionCertificate(
                c.index, true, c.real, c.precision, c.solution,
                [HomotopyContinuation.ModelKit.CDisk(x, 2.0) for x in c.solution], c.uniqueness
            )
                for c in certificates(original)
        ]
        overlap = HomotopyContinuation.CertificationResult(wide, HomotopyContinuation.Certification.distinct_classes(wide)...)
        @test !distinctness_proven(overlap)
        stats = MonodromyStatistics()
        refined = HomotopyContinuation.Monodromy._tighten_monodromy_pairs(overlap, R.system, parameters(R), stats)
        @test stats.arb_escalations == 2
        @test all(c -> c.precision >= 512, certificates(refined))
        @test distinctness_proven(refined) && ndistinct_certified(refined) == 2
        @test all(
            i -> HomotopyContinuation.Certification._certificate_relation(
                refined.certificates[i],
                original.certificates[i]
            ) === :same, 1:2
        )
        @test HomotopyContinuation.Monodromy._tighten_monodromy_pairs(refined, R.system, parameters(R), stats) === refined
    end

    @testset "5. SymmetryGroup, block_symmetric_group, g(x,p) & Safe Orbit Expansion" begin
        @var x y z a b c

        # BFS closure of two involutions -> Klein-4 (|G| = 4) on 16-root system -> 4 orbits
        F_k4 = InterpretedSystem(
            System(
                [x^4 - a * x^2 + b, y^4 - b * y^2 + c];
                variables = [x, y], parameters = [a, b, c]
            )
        )
        G_k4 = SymmetryGroup(v -> ComplexF64[-v[1], v[2]], v -> ComplexF64[v[1], -v[2]])
        @test occursin("SymmetryGroup(2 generators", sprint(show, G_k4))
        R_sym = monodromy_solve(
            F_k4; expected_orbits = 4, symmetry = G_k4,
            workers = 1, seed = 21
        )
        @test is_complete(R_sym)
        @test norbits(R_sym) == 4
        @test nsolutions(R_sym) == 16
        @test length(orbit_representatives(R_sym)) == 4
        @test length(orbits(R_sym)) == 4
        @test all(o -> length(o) == 4, orbits(R_sym))
        @test ncertified(certification(R_sym)) == 16
        @test solution.(results(R_sym)) == solutions(R_sym)
        @test all(o -> all(i -> isempty(results(R_sym)[i].attempts), o[2:end]), orbits(R_sym))

        # Symmetry-breaking target `q_break`: `expand_orbits = true` preserves ALL 4 roots,
        # even when `R` itself was constructed with `expand_orbits = false`!
        F_brk = InterpretedSystem(
            System(
                [x^2 + c * x - a, y^2 - b];
                variables = [x, y], parameters = [a, b, c]
            )
        )
        # Restrict monodromy slice to `c = 0` where `x -> -x` is a fiber symmetry
        p0_sym = ComplexF64[2.3 + 0.7im, -1.5 + 1.1im, 0.0]
        x0_sym = ComplexF64[sqrt(p0_sym[1]), sqrt(p0_sym[2])]
        slice_c0 = (rng, _) -> ComplexF64[
            2.0 * cis(2π * rand(rng)), 2.0 * cis(2π * rand(rng)), 0.0,
        ]
        g_flip = v -> ComplexF64[-v[1], v[2]]

        R_exp = monodromy_solve(
            F_brk, x0_sym, p0_sym;
            symmetry = g_flip, parameter_sampler = slice_c0,
            expected_orbits = 2, expand_orbits = true, workers = 1, seed = 31
        )
        @test is_complete(R_exp) && norbits(R_exp) == 2 && nsolutions(R_exp) == 4

        R_unexp = monodromy_solve(
            F_brk, x0_sym, p0_sym;
            symmetry = g_flip, parameter_sampler = slice_c0,
            expected_orbits = 2, expand_orbits = false, workers = 1, seed = 31
        )
        @test is_complete(R_unexp) && norbits(R_unexp) == 2 && nsolutions(R_unexp) == 2

        q_break = ComplexF64[2.1 - 0.5im, 1.8 + 0.9im, 0.7 + 0.2im] # c != 0 breaks x -> -x!
        S_all = solve(R_exp, q_break)
        S_all_from_unexp = solve(R_unexp, q_break) # default expand_orbits = true expands first!
        S_reps_only = solve(R_exp, q_break; expand_orbits = false)
        @test length(solutions(S_all)) == 4
        @test length(solutions(S_all_from_unexp)) == 4
        @test length(solutions(S_reps_only)) == 2
        @test all(s -> norm(F_brk(s, q_break)) < 1.0e-12, solutions(S_all_from_unexp))

        # Parameter-dependent `g(x, p)` + Tier-1 tearing composition!
        # Vieta symmetry on `x^2 - a*x + b = 0`: `x -> a - x`, with torn var `z = x + y - 1`.
        F_gp = InterpretedSystem(
            System(
                [
                    z - x - y + 1,
                    x^2 - a * x + b,
                    y^3 - c * y - 1,
                ];
                variables = [x, y, z], parameters = [a, b, c]
            )
        )
        g_vieta = (v, p) -> ComplexF64[p[1] - v[1], v[2], (p[1] - v[1]) + v[2] - 1.0]
        R_gp = monodromy_solve(
            F_gp; symmetry = g_vieta, expected_orbits = 3,
            tearing = :safe, workers = 1, seed = 37
        )
        @test is_complete(R_gp)
        @test norbits(R_gp) == 3
        @test nsolutions(R_gp) == 6
        @test all(s -> norm(F_gp(s, parameters(R_gp))) < 1.0e-12, solutions(R_gp))
        @test ncertified(certification(R_gp)) == 6

        # `block_symmetric_group` S_3 permuting 3 blocks of size 1
        @var u1 u2 u3 e1 e2 e3
        F_s3 = InterpretedSystem(
            System(
                [
                    u1 + u2 + u3 - e1,
                    u1 * u2 + u1 * u3 + u2 * u3 - e2,
                    u1 * u2 * u3 - e3,
                ];
                variables = [u1, u2, u3], parameters = [e1, e2, e3]
            )
        )
        G_s3 = block_symmetric_group([[1], [2], [3]])
        @test !HomotopyContinuation.Monodromy._preserves_block_action([2, 3], G_s3)
        @test HomotopyContinuation.Monodromy._preserves_block_action([1, 2, 3], G_s3)
        @test HomotopyContinuation.Monodromy._preserves_block_action([1, 3], block_symmetric_group([[1, 2], [3, 4]]))
        R_s3 = monodromy_solve(
            F_s3; symmetry = G_s3, expected_orbits = 1,
            workers = 1, seed = 41
        )
        @test is_complete(R_s3)
        @test norbits(R_s3) == 1
        @test nsolutions(R_s3) == 6
        @test length(orbits(R_s3)) == 1 && length(orbits(R_s3)[1]) == 6

        # A partial orbit count must not hide a missing point, or vice versa.
        for (points, groups) in ((7, 1), (6, 2))
            partial = monodromy_solve(
                F_s3; symmetry = G_s3, expected = points,
                expected_orbits = groups, graph = :petal, workers = 1, seed = 41,
                max_loops_no_progress = 1
            )
            @test !is_complete(partial)
            @test nsolutions(partial) == 6 && norbits(partial) == 1
        end
    end

    @testset "6. Graph Topologies (:arc_grid, :petal), Recycling, Permutations & Schnabel CMR" begin
        @var x y a b c d e f

        # Homogeneous-linear in parameters check (used by :petal)
        F_hom = InterpretedSystem(
            System(
                [
                    a * x^2 + b * x * y + c * y^2 + d * x + e * y + f,
                    b * x^2 + c * x * y + d * y^2 + e * x + f * y + a,
                ];
                variables = [x, y], parameters = [a, b, c, d, e, f]
            )
        )
        @test HomotopyContinuation.Monodromy._is_homogeneous_in_parameters(F_hom, Random.Xoshiro(1))

        # A small constant or a high power of a sampled variable can disappear
        # in floating point. Scaling the parameters still changes the roots.
        @var w
        for expr in (x^99 - a, x * a + 1.0e-20)
            mixed = InterpretedSystem(System([expr], [x], [a]))
            @test !HomotopyContinuation.Monodromy._is_homogeneous_in_parameters(mixed, Random.Xoshiro(41))
        end
        shared = InterpretedSystem(
            System(
                [w^2 + a * b, y - x];
                variables = [x, y], parameters = [a, b], defs = [w => a * x + b]
            )
        )
        @test HomotopyContinuation.Monodromy._is_homogeneous_in_parameters(shared, Random.Xoshiro(41))

        R_grid = monodromy_solve(
            F_hom; expected = 4, graph = :arc_grid,
            record_permutations = true, workers = 1, seed = 51
        )
        @test is_complete(R_grid) && nsolutions(R_grid) == 4
        perms_red = permutations(R_grid; reduced = true)
        perms_all = permutations(R_grid; reduced = false)
        @test size(perms_all, 2) >= size(perms_red, 2)
        for π in eachcol(perms_all)
            @test sort(π) == collect(1:4)
        end
        @test allunique(eachcol(perms_red))

        # `:petal` mode + permutations
        R_pet = monodromy_solve(
            F_hom; expected = 4, graph = :petal,
            record_permutations = true, workers = 1, seed = 53
        )
        @test is_complete(R_pet) && nsolutions(R_pet) == 4
        for π in eachcol(permutations(R_pet; reduced = false))
            @test sort(π) == collect(1:4)
        end

        @testset "New solutions without a recapture sample" begin
            HC = HomotopyContinuation
            est = HC.Monodromy.SchnabelEstimator()
            @test isnan(HC.Monodromy._update_schnabel!(est, 0, 3, 0, 0, 3))
            @test HC.Monodromy._update_schnabel!(est, 8, 6, 3, 0, 9) == 16
            @test HC.Monodromy._update_schnabel!(est, 0, 4, 0, 0, 12) == 16
            @test HC.Monodromy._update_schnabel!(est, 0, 5, 0, 0, 17) == 17
            @test HC.Monodromy._update_schnabel!(est, 5, 0, 0, 0, 18) == 18
            @test est.count == 1 && est.total_R == 3

            # Use a one-batch window to force the last recaptures to expire.
            est = HC.Monodromy.SchnabelEstimator(1)
            stats = MonodromyStatistics()
            HC.Monodromy._record_schnabel_estimate!(est, stats, 8, 6, 3, 0, 9, 18)
            @test stats.estimated_solutions == 32
            HC.Monodromy._record_schnabel_estimate!(est, stats, 9, 10, 0, 0, 19, 38)
            @test isnan(stats.estimated_solutions)
            HC.Monodromy._record_schnabel_estimate!(est, stats, 19, 4, 4, 0, 19, 38)
            @test stats.estimated_solutions == 38
        end

        # Node recycling (`max_active_nodes = 3`) & cross-edge Schnabel CMR telemetry on 12-root system
        F12 = InterpretedSystem(
            System(
                [
                    x^3 + a * x * y + b * y^2 + c,
                    y^4 + d * x^2 + e * y + f,
                ];
                variables = [x, y], parameters = [a, b, c, d, e, f]
            )
        )
        R12 = monodromy_solve(
            F12; max_active_nodes = 3, max_loops_no_progress = 4,
            workers = min(2, Threads.nthreads()), seed = 61
        )
        @test nsolutions(R12) == 12
        @test isfinite(R12.statistics.estimated_solutions)
        @test nsolutions(R12) <= R12.statistics.estimated_solutions <= 24.0
        @test R12.statistics.duplicate_fast_hits > 0
    end

    @testset "7. LinearSubspace Slice Monodromy, monodromy_decompose! & verify_completeness" begin
        @var x y z a b c

        # LinearSubspace extrinsic <-> intrinsic algebra
        rng = Random.Xoshiro(77)
        L = rand_subspace(4; codim = 2, rng)
        @test ambient_dim(L) == 4 && codim(L) == 2
        A, b_v = extrinsic(L)
        Y, u0 = intrinsic(L)
        @test norm(A * A' - I) < 1.0e-13
        @test norm(Y' * Y - I) < 1.0e-13
        @test norm(A * Y) < 1.0e-13
        @test norm(A * u0 - b_v) < 1.0e-13

        L_from_intr = intrinsic_subspace(Y, u0)
        @test codim(L_from_intr) == 2 && ambient_dim(L_from_intr) == 4
        @test norm(L_from_intr.A * u0 - L_from_intr.b) < 1.0e-13

        δ = ComplexF64[0.3 - 0.2im, -0.1 + 0.4im]
        L_tr = translate(L, δ)
        @test L_tr.A == L.A && L_tr.Y == L.Y
        @test L_tr.b ≈ L.b + δ
        @test norm(L_tr.A * L_tr.u0 - L_tr.b) < 1.0e-13

        @test_throws ArgumentError rand_subspace(3; dim = 1, codim = 1)
        @test_throws ArgumentError LinearSubspace(zeros(ComplexF64, 1, 3), ComplexF64[1.0])

        # All three points are simple. The branch through zero is odd in the
        # slice offset, so a midpoint trace would accept that singleton.
        F_odd = System([x^3 - x - y], [x, y])
        L_odd = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        W_odd = [ComplexF64[t, 0] for t in (0, -1, 1)]
        R_odd = monodromy_solve(
            F_odd, W_odd[1], L_odd;
            max_loops_no_progress = 30, workers = 1, seed = 3
        )
        @test is_complete(R_odd) && nsolutions(R_odd) == 3
        @test verify_completeness(R_odd; workers = 1) === true
        singleton = MonodromyResult(
            R_odd.system, W_odd[1:1], L_odd, :heuristic_stop,
            W_odd[1:1], [[1]], nothing, true, nothing, Vector{Int}[], NaN,
            R_odd.statistics, 1, R_odd.seed, :none,
        )
        @test verify_completeness(singleton; workers = 1) === false
        initial = monodromy_decompose!(
            F_odd, copy.(W_odd), L_odd;
            max_loops_no_progress = 0, workers = 1, seed = 3
        )
        @test !any(initial.verified)
        dec_odd = monodromy_decompose!(F_odd, copy.(W_odd), L_odd; workers = 1, seed = 3)
        @test dec_odd.components == [[1, 2, 3]] && all(dec_odd.verified)

        # Slice monodromy with in-loop affine trace_test = :auto on a twisted cubic (deg 3)
        F_tc = InterpretedSystem(System([y - x^2, z - x^3]; variables = [x, y, z]))
        L_tc = rand_subspace(3; codim = 1, rng = Random.Xoshiro(81))
        Atc, btc = extrinsic(L_tc)
        # Companion matrix for Atc[3]*x^3 + Atc[2]*x^2 + Atc[1]*x - btc[1] = 0
        c0 = -btc[1] / Atc[1, 3]; c1 = Atc[1, 1] / Atc[1, 3]; c2 = Atc[1, 2] / Atc[1, 3]
        Ctc = ComplexF64[0 0 -c0; 1 0 -c1; 0 1 -c2]
        x_root = eigvals(Ctc)[1]
        w_tc0 = ComplexF64[x_root, x_root^2, x_root^3]

        R_tc = monodromy_solve(F_tc, w_tc0, L_tc; workers = 1, seed = 83)
        @test is_complete(R_tc)
        @test nsolutions(R_tc) == 3
        @test parameters(R_tc) === L_tc
        @test solution.(results(R_tc)) == solutions(R_tc)
        @test any(r -> steps(r) > 0, results(R_tc))
        @test trace_error(R_tc) < 1.0e-10
        @test verify_completeness(R_tc; trace_tol = 1.0e-12, workers = 1) === true

        # Truncated LinearSubspace result must fail verify_completeness (returns `false`)
        R_tc_trunc = MonodromyResult(
            R_tc.system, R_tc.solutions[1:2], R_tc.parameters, :heuristic_stop,
            R_tc.orbit_representatives[1:2], Vector{Int}[[1], [2]], nothing, true,
            nothing, Vector{Int}[], NaN, R_tc.statistics, 1, R_tc.seed, :none,
        )
        @test verify_completeness(R_tc_trunc; trace_tol = 1.0e-12, workers = 1) === false

        # Downstream solve(R_tc, L_target) & Solver(R_tc) on LinearSubspace
        L_tc2 = rand_subspace(3; codim = 1, rng = Random.Xoshiro(85))
        S_tc = solve(R_tc, L_tc2)
        @test length(solutions(S_tc)) == 3
        @test all(
            pt -> norm(L_tc2.A * pt - L_tc2.b) < 1.0e-12 && norm(F_tc(pt)) < 1.0e-12,
            solutions(S_tc)
        )
        sv_tc = Solver(R_tc; workers = 1)
        S_tc_sv = solve(sv_tc, R_tc, L_tc2)
        @test length(solutions(S_tc_sv)) == 3

        # `monodromy_decompose!` on Breiding 2608.01966 Eq. 1.2 (dim 2 deg 2 & dim 1 deg [4, 4])
        F_nid = InterpretedSystem(
            System(
                [
                    (x * y - x^2 - z + 1) * (x^4 + x^2 - y - 1) * (x - 3) * (x - 5),
                    (x * y - x^2 - z + 1) * (x^4 + x^2 - y - 1) * (y - 3) * (y - 5),
                    (x * y - x^2 - z + 1) * (z - 3) * (z - 5),
                ]; variables = [x, y, z]
            )
        )
        for s in (2, 25, 42)
            rng_s = Random.Xoshiro(UInt64(s) + 0x1000)
            L2 = rand_subspace(3; codim = 2, rng = rng_s)
            Y2, u2 = intrinsic(L2)
            yx, yy, yz = Y2[1, 1], Y2[2, 1], Y2[3, 1]
            ux, uy, uz = u2[1], u2[2], u2[3]
            qa = yx * yy - yx^2
            qb = ux * yy + uy * yx - 2 * ux * yx - yz
            qc = ux * uy - ux^2 - uz + 1.0
            disc = sqrt(qb^2 - 4 * qa * qc)
            W2 = Vector{ComplexF64}[
                u2 .+ Y2[:, 1] .* ((-qb + disc) / (2 * qa)),
                u2 .+ Y2[:, 1] .* ((-qb - disc) / (2 * qa)),
            ]
            d2 = monodromy_decompose!(F_nid, W2, L2; trace_tol = 1.0e-6, workers = 1, seed = s)
            @test length(d2.components) == 1 && length(d2.components[1]) == 2 && all(d2.verified)

            L1 = rand_subspace(3; codim = 1, rng = rng_s)
            A1, b1 = extrinsic(L1)
            W1 = Vector{ComplexF64}[]
            for zv in (3.0 + 0im, 5.0 + 0im)
                cc0 = (A1[1, 3] * zv - A1[1, 2] - b1[1]) / A1[1, 2]
                cc1 = A1[1, 1] / A1[1, 2]
                Cm = ComplexF64[0 0 0 -cc0; 1 0 0 -cc1; 0 1 0 -1; 0 0 1 0]
                for xv in eigvals(Cm)
                    push!(W1, ComplexF64[xv, xv^4 + xv^2 - 1.0, zv])
                end
            end
            Random.shuffle!(rng_s, W1)
            d1 = monodromy_decompose!(F_nid, W1, L1; trace_tol = 1.0e-6, workers = 1, seed = s + 1000)
            @test length(d1.components) == 2 && sort(length.(d1.components)) == [4, 4] && all(d1.verified)
        end

        # Post-hoc bilinear `verify_completeness(R)` on Vector-parameter systems:
        # complete -> `true` at 1e-12; truncated -> `false`!
        F_vec = InterpretedSystem(
            System(
                [x^2 + a * y^2 - b, x * y + c * x - 1];
                variables = [x, y], parameters = [a, b, c]
            )
        )
        R_vec = monodromy_solve(F_vec; workers = 1, seed = 91)
        @test nsolutions(R_vec) == 4
        @test verify_completeness(R_vec; trace_tol = 1.0e-12, workers = 1) === true

        R_vec_trunc = MonodromyResult(
            R_vec.system, R_vec.solutions[1:3], R_vec.parameters, :heuristic_stop,
            R_vec.orbit_representatives[1:3], Vector{Int}[[1], [2], [3]], nothing, true,
            nothing, Vector{Int}[], NaN, R_vec.statistics, 1, R_vec.seed, :none,
        )
        @test verify_completeness(R_vec_trunc; trace_tol = 1.0e-12, workers = 1) === false
    end

    @testset "8. Zero Internal Method Ambiguities" begin
        mods = (HomotopyContinuation, HomotopyContinuation.Monodromy)
        ambs = Test.detect_ambiguities(mods...)
        internal_ambs = filter(ambs) do (m1, m2)
            m1.module in mods && m2.module in mods
        end
        @test isempty(internal_ambs)
    end

    @testset "9. Monodromy Submodule Isolation" begin
        HC = HomotopyContinuation
        @test HC.Monodromy isa Module
        @test parentmodule(MonodromyResult) === HC.Monodromy
        @test parentmodule(MonodromyOptions) === HC.Monodromy
        @test parentmodule(MonodromyStatistics) === HC.Monodromy
        @test parentmodule(MonodromyDecomposition) === HC.Monodromy
        @test parentmodule(monodromy_solve) === HC.Monodromy
        @test parentmodule(start_pair) === HC.Monodromy
        # Private Monodromy internals stay encapsulated inside HC.Monodromy
        for priv in (
                :_build_initial_graph, :_validation_decision!, :SchnabelEstimator,
                :MonodromyBatchSink, :_tighten_monodromy_pairs, :_start_pair_tier3,
            )
            @test isdefined(HC.Monodromy, priv)
            @test !isdefined(HC, priv)
        end
    end
end
