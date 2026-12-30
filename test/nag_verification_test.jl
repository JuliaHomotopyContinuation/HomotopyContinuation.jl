module NAGVerificationTests

using Test, HomotopyContinuation, LinearAlgebra, Random
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Phase 1 & 2: NAG verification, live invariants, and certified glue" begin
    @testset "3-tier classification: interval refutation, DD polish, and perturbed-slice resampling" begin
        @var x y
        circle = System([x^2 + y^2 - 1], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        W = witness_set(circle, L, [ComplexF64[1, 0], ComplexF64[-1, 0]])

        # Adversarial near-miss: |h(1, 0)| = 1e-10 < 1e-8 passes Float64 _on_system,
        # but the circle is NOT contained in h = 0.
        h_miss = System([x - (1 - 1.0e-10)], [x, y])
        @test HomotopyContinuation.NumericalAlgebraicGeometry._on_system(h_miss, W.points[1]) # old Float64 check gets tricked!

        # Tier 1: Arb interval exclusion proves both points are off h_miss = 0.
        cls_t1 = HomotopyContinuation.NumericalAlgebraicGeometry._classify_on_equations(
            W.support, W.slice, h_miss, W.points;
            certs = certificates(certification(W)), resample = false, rng = Random.Xoshiro(7)
        )
        @test isempty(cls_t1.on) && cls_t1.off == [1, 2]
        @test all(==(:off_proved), cls_t1.verdicts)

        # Tier 2 + Tier 3 (without certs): DD spots 1e-10 as grey-zone and perturbed-slice
        # resampling moves (1, 0) along the circle where |h_miss| jumps to O(1e-5) -> :off_resampled!
        cls_t23 = HomotopyContinuation.NumericalAlgebraicGeometry._classify_on_equations(
            W.support, W.slice, h_miss, W.points;
            certs = nothing, resample = true, rng = Random.Xoshiro(7)
        )
        @test isempty(cls_t23.on) && cls_t23.off == [1, 2]
        @test cls_t23.verdicts[1] === :off_resampled
        @test cls_t23.verdicts[2] === :off_dd
        @test 1 in cls_t23.resampled
        @test isempty(cls_t23.grey_zone)

        # True containment collapses to ~1e-30 in DD -> :on_dd.
        cls_on = HomotopyContinuation.NumericalAlgebraicGeometry._classify_on_equations(
            W.support, W.slice, circle, W.points;
            certs = certificates(certification(W)), resample = true, rng = Random.Xoshiro(7)
        )
        @test cls_on.on == [1, 2] && isempty(cls_on.off)
        @test all(==(:on_dd), cls_on.verdicts)
        @test all(<(1.0e-26), cls_on.residuals)
    end

    @testset "Live containment trace checksum in intersect_hypersurface" begin
        @var x y
        # Near-miss intersection on y = 0 must NOT tear the circle into a bogus 1D component.
        circle = System([x^2 + y^2 - 1], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        W = witness_set(circle, L, [ComplexF64[1, 0], ComplexF64[-1, 0]])
        D_near = intersect_hypersurface(W, x - (1 - 1.0e-10); seed = 17)
        @test isempty(filter(V -> dim(V) == 1, D_near.sets))
        @test degree(only(filter(V -> dim(V) == 0, D_near.sets))) == 2
        crep = only(filter(r -> r.stage === :containment, D_near.reports))
        @test isempty(crep.keep) && length(crep.cut) == 2 && !crep.torn

        # Genuine split: (circle * line) intersected with line -> both keep and cut pass trace,
        # and redundant dim-0 cut on underdetermined reduced_support is handled cleanly!
        reducible = System([(x^2 + y^2 - 1) * (y - 2)], [x, y])
        W_red = witness_set(reducible; dim = 1, seed = 17)
        D_split = intersect_hypersurface(W_red, y - 2; seed = 23)
        crep2 = only(filter(r -> r.stage === :containment, D_split.reports))
        @test length(crep2.keep) == 1 && length(crep2.cut) == 2
        @test !crep2.torn && !isnothing(crep2.trace)
        @test crep2.trace.err_all < 1.0e-12
        @test crep2.trace.err_keep < 1.0e-12
        @test crep2.trace.err_cut < 1.0e-12
        @test degree(only(filter(V -> dim(V) == 1, D_split.sets))) == 1
        @test isempty(filter(V -> dim(V) == 0, D_split.sets))

        # Genuine mixed-dimension split: keeps line y = 2 (dim 1) AND cuts circle at x = 0.5 (dim 0)
        D_mixed = intersect_hypersurface(W_red, (y - 2) * (x - 0.5); seed = 23)
        @test degree(only(filter(V -> dim(V) == 1, D_mixed.sets))) == 1
        @test degree(only(filter(V -> dim(V) == 0, D_mixed.sets))) == 2
    end

    @testset "Overdetermined DD QR polish and squaring-perturbation confirmation" begin
        @var x y
        # True overdetermined root without low-degree syzygy (y - x^2, y^5 - x^2*y^4)
        F_true = System([y - x^2, y^5 - x^2 * y^4], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        conf_ok = HomotopyContinuation.NumericalAlgebraicGeometry._confirm_overdetermined_roots(
            F_true, L, [ComplexF64[1, 1], ComplexF64[-1, 1]];
            seed = UInt64(17)
        )
        @test all(==(:confirmed_dd), conf_ok.verdicts)
        @test all(<(1.0e-25), conf_ok.residuals)
        @test all(<(1.0e-25), conf_ok.steps)

        # Adversarial near-excess point: [1, 1] has Float64 residual 1e-9 < 1e-8 on row 3,
        # but is NOT a true common root -> DD QR fails to collapse and 2nd squaring moves it!
        F_bad = System([x^2 - 1, y^2 - 1, y - 1 - 1.0e-9], [x, y])
        L0 = LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[])
        @test HomotopyContinuation.NumericalAlgebraicGeometry._on_system(F_bad, ComplexF64[1, 1]) # passes Float64 1e-8 check
        conf_bad = HomotopyContinuation.NumericalAlgebraicGeometry._confirm_overdetermined_roots(F_bad, L0, [ComplexF64[1, 1]]; seed = UInt64(17))
        @test only(conf_bad.verdicts) === :excess_dd
        @test only(conf_bad.residuals) > 1.0e-10
    end

    @testset "Exact DD affine-plane check and delayed singleton freezing" begin
        @var x y z
        # Genuine line -> true
        F_line = System([x - 2y + 3], [x, y])
        L_line = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        Fs_line = HomotopyContinuation.HCCore.build_slice_system(F_line, 1)
        @test HomotopyContinuation.Monodromy.is_linear_component(
            InterpretedSystem(F_line), Fs_line,
            HomotopyContinuation.HCCore.subspace_to_params(L_line), ComplexF64[-1, 1], 1
        )

        # Genuine 2-plane in C^3 -> true
        F_plane = System([x + y - z], [x, y, z])
        L_plane = LinearSubspace(ComplexF64[1 0 0; 0 1 0], ComplexF64[1, 2])
        Fs_plane = HomotopyContinuation.HCCore.build_slice_system(F_plane, 2)
        @test HomotopyContinuation.Monodromy.is_linear_component(
            InterpretedSystem(F_plane), Fs_plane,
            HomotopyContinuation.HCCore.subspace_to_params(L_plane), ComplexF64[1, 2, 3], 2
        )

        # Nearly-flat parabola y - 1e-8*x^2 = 0 -> MUST return false (curved!)
        F_flat = System([y - 1.0e-8 * x^2], [x, y])
        L_flat = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        Fs_flat = HomotopyContinuation.HCCore.build_slice_system(F_flat, 1)
        @test !HomotopyContinuation.Monodromy.is_linear_component(
            InterpretedSystem(F_flat), Fs_flat,
            HomotopyContinuation.HCCore.subspace_to_params(L_flat), ComplexF64[1.0e4, 1], 1
        )

        # Monodromy decomposition on a gently curved parabola must merge both points (not freeze singletons).
        F_gentle = System([y - 1.0e-4 * x^2], [x, y])
        W_g = [ComplexF64[100.0, 1.0], ComplexF64[-100.0, 1.0]]
        r_g = monodromy_decompose!(F_gentle, copy.(W_g), L_flat; seed = 17, workers = 1)
        @test r_g.components == [[1, 2]]
        @test all(r_g.verified)
        @test r_g.merges_certified

        # A supplied point near the vertex can pass both trace tests even
        # when the other intersection is far away.
        M = LinearSubspace([1 1], [1])
        a = 2 / (1 + sqrt(1 + 4.0e-8))
        lone = witness_set(F_flat, M, [ComplexF64[a, 1.0e-8 * a^2]])
        D = decompose(lone; seed = 17, workers = 1, recover = false)
        @test isempty(degrees(D))
        @test diagnose(D).status === :partial
        other = -1.0e8 - a
        @test membership(lone, [other, 1 - other]; seed = 0, workers = 1) !== :nonmember

        # One point suffices for a genuine line in a reducible curve.
        mixed = System([(y - 1) * (x^2 - y)], [x, y])
        line = witness_set(mixed, M, [ComplexF64[0, 1]])
        @test degrees(decompose(line; seed = 17, workers = 1)) == Dict(1 => [1])
        @test membership(line, [2, 4]; seed = 17, workers = 1) === :nonmember
    end

    @testset "Certified spanning-tree merges, jump rejection, and group loop reuse" begin
        @var x y
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        # Irreducible cubic. The merges can be checked by tracking back.
        F3 = System([x^3 - y], [x, y])
        W3 = [ComplexF64[cispi(2j / 3), 1] for j in 0:2]
        r3 = monodromy_decompose!(F3, copy.(W3), L; seed = 17, workers = 1, verify_merges = :reverse)
        @test r3.components == [[1, 2, 3]] && all(r3.verified)
        @test !r3.merges_certified && r3.certified_merge_paths == 0 && r3.rejected_jumps == 0
        @test all(ml -> !ml.certified && ml.method === :reverse_verified, r3.merge_loops)
        @test_throws ArgumentError monodromy_decompose!(F3, copy.(W3), L; verify_merges = :yes)
        # By default they are certified via certify_paths.
        r3 = monodromy_decompose!(F3, copy.(W3), L; seed = 17, workers = 1)
        @test r3.components == [[1, 2, 3]]
        @test all(r3.verified)
        @test r3.merges_certified
        @test r3.certified_merge_paths > 0
        @test r3.rejected_jumps == 0
        @test !isempty(r3.merge_loops)
        @test all(ml -> ml.certified && ml.method === :certified_paths, r3.merge_loops)

        # Adversarial forged path jump across two distinct parabolas MUST be rejected by certify_paths!
        pair = System([(x^2 - y) * ((x - 5)^2 - y)], [x, y])
        W4 = [ComplexF64[1, 1], ComplexF64[-1, 1], ComplexF64[6, 1], ComplexF64[4, 1]]
        F_slice = HomotopyContinuation.HCCore.build_slice_system(pair, 1)
        p0 = HomotopyContinuation.HCCore.subspace_to_params(L)
        rng = Random.Xoshiro(17)
        pa = HomotopyContinuation.HCCore.subspace_to_params(HomotopyContinuation.HCCore.sample_scaled_subspace(2, 1, 2.0, rng))
        pb = HomotopyContinuation.HCCore.subspace_to_params(HomotopyContinuation.HCCore.sample_scaled_subspace(2, 1, 2.0, rng))
        cert = HomotopyContinuation.Monodromy._build_merge_certifier(F_slice, W4, p0, 1)
        @test !isnothing(cert)
        parent = collect(1:4)
        closed = falses(4)
        uncert = falses(4)
        mloops = NamedTuple[]
        stats = Dict(:certified_merge_paths => 0, :unverified_merges => 0, :rejected_jumps => 0)
        forged_jump = [3, 2, 1, 4] # illegal swap between parabola 1 and parabola 2!
        accepted = HomotopyContinuation.Monodromy._verify_and_apply_merges!(
            parent, closed, forged_jump,
            [p0, pa, pb, p0], forged_jump, W4, nothing, (), () -> cert, mloops, uncert, stats, 1;
            verify_merges = :certified
        )
        @test !accepted
        @test parent == collect(1:4)
        @test stats[:rejected_jumps] == 1
        @test isempty(mloops)

        # Component group certification replays recorded merge loops from D directly!
        D_pair = decompose(witness_set(pair, L, W4); seed = 17, progress = false)
        part_res = last(D_pair.reports).result
        @test part_res.merges_certified && !isempty(part_res.merge_loops)
        cg = certify_component_groups(D_pair; nloops = length(part_res.merge_loops))
        @test cg.status === :verified
        @test [a.name for a in component_groups(cg)] == ["S2", "S2"]
    end

    @testset "Certified merges of overdetermined systems use a square subsystem" begin
        @var x y z w
        H = HomotopyContinuation
        # Cone over the twisted cubic: three equations of codimension two
        F = System([x * z - y^2, x * w - y * z, y * w - z^2], [x, y, z, w])
        D = nid(F; projective = false, seed = 3, progress = false)
        info = last(r for r in D.reports if r.stage === :partition).result
        @test degrees(D) == Dict(2 => [3]) && info.merges_certified
        @test all(m -> m.certified && m.method === :certified_subsystem, info.merge_loops)
        @test only(audit(D).cards).merges === :certified_subsystem
        # Two of the original equations are enough.
        W = only(components(D))
        rows = H.Monodromy._regular_rows(F, 2, W.points)
        @test length(rows) == 2
        # No single equation is regular at both points.
        G = System([x, x + y * z, y * z * (y - z)], [x, y, z])
        @test H.Monodromy._regular_rows(System([x * y, x * z], [x, y, z]), 1, [ComplexF64[0, 0, 1], ComplexF64[0, 1, 0]]) === nothing
        C = H.Monodromy._integer_combinations(G, 2)
        @test length(C) == 2 && ModelKit.exact_system(System(C, [x, y, z])) == System(C, [x, y, z])

        # Regression (Breiding 2608.01966 Eq. 1.2, seeds 2 and 49): aligning overdetermined
        # forward loop homotopies with linear certified subsystem segments avoids homotopy-class
        # mismatch merge drops and trace_unions stalls while keeping all merges certified.
        F_br = InterpretedSystem(
            System(
                [
                    (x * y - x^2 - z + 1) * (x^4 + x^2 - y - 1) * (x - 3) * (x - 5),
                    (x * y - x^2 - z + 1) * (x^4 + x^2 - y - 1) * (y - 3) * (y - 5),
                    (x * y - x^2 - z + 1) * (z - 3) * (z - 5),
                ]; variables = [x, y, z]
            )
        )
        for s in (2, 49)
            rng_s = Random.Xoshiro(UInt64(s) + 0x1000)
            rand_subspace(3; codim = 2, rng = rng_s)
            L1 = rand_subspace(3; codim = 1, rng = rng_s)
            A1, b1 = extrinsic(L1)
            a1x, a1y, a1z = A1[1, 1], A1[1, 2], A1[1, 3]
            W1 = Vector{ComplexF64}[]
            for zv in (3.0 + 0im, 5.0 + 0im)
                c0 = (a1z * zv - a1y - b1[1]) / a1y
                c1 = a1x / a1y
                Cmat = ComplexF64[0 0 0 -c0; 1 0 0 -c1; 0 1 0 -1.0; 0 0 1 0]
                for xv in eigvals(Cmat)
                    push!(W1, ComplexF64[xv, xv^4 + xv^2 - 1.0, zv])
                end
            end
            Random.shuffle!(rng_s, W1)
            d1 = monodromy_decompose!(F_br, W1, L1; trace_tol = 1.0e-6, workers = 1, seed = s + 1000)
            @test sort(length.(d1.components)) == [4, 4]
            @test all(d1.verified)
            @test d1.merges_certified
            @test isempty(d1.trace_unions)
            @test all(m -> m.certified && m.method === :certified_subsystem, d1.merge_loops)
        end
    end

    @testset "Singular endpoints of regeneration" begin
        @var x[1:4] a b c
        singular_events(D) = filter(e -> e.reason === :singular, diagnose(D).events)
        # A component with multiplicity is discarded. The result says so.
        F = System([(a - b)^2 * (a + b - 1) + c * (a - b), c * (a - b), c * (c - 1)], [a, b, c])
        D = nid(F; seed = 1, progress = false)
        @test diagnose(D).status === :partial
        @test occursin(":slices", sprint(show, MIME"text/plain"(), diagnose(D)))
        # Endpoints on a component of larger dimension are explained.
        sphere = a^2 + b^2 + c^2 - 1
        G = System(
            [
                (b - a^2) * sphere * (a - 1 // 2), (c - a^3) * sphere * (b - 1 // 2),
                (b - a^2) * (c - a^3) * sphere * (c - 1 // 2),
            ], [a, b, c]
        )
        for seed in 1:3
            D = nid(G; seed, progress = false)
            @test degrees(D)[2] == [2] && diagnose(D).status === :recovered
            @test !isempty(singular_events(D))
            @test all(e -> e.outcome === :higher_dimensional, singular_events(D))
        end
        # The curves of cyclic4 are reduced, but an intermediate step is not.
        C = System(
            [
                sum(x), sum(x[i] * x[mod1(i + 1, 4)] for i in 1:4),
                sum(x[i] * x[mod1(i + 1, 4)] * x[mod1(i + 2, 4)] for i in 1:4), prod(x) - 1,
            ], x
        )
        @test diagnose(nid(C; seed = 1, progress = false)).status === :partial
        for seed in 1:3
            D = nid(C; sorted = :randomized, seed, progress = false)
            @test degrees(D) == Dict(1 => [2, 2])
            @test all(W -> expressions(W.system) == expressions(C), components(D))
        end
    end

    @testset "A coordinate that is only rounding noise is not a scale" begin
        @var x y z
        circle = System([z, x^2 + y^2 - 1], [x, y, z])
        W = witness_set(circle; dim = 1, seed = 1)
        starts = [p + [0, 0, 4.0e-16] for p in W.points]
        L = rand_subspace(3; codim = 1, rng = Random.Xoshiro(5))
        for intrinsic in (true, false)
            R = solve(
                circle, starts; start_subspace = W.slice, target_subspace = L, intrinsic,
                verify = :all, progress = nothing
            )
            @test all(r -> r.kind === :regular && r.reverse === :ok, R.records)
        end
        # The same for a parameter homotopy
        @var p[1:3]
        F = System([x^2 + y^2 - p[1], x * y - p[2], (z * (x + 3) + z^2 * y) * p[3]], [x, y, z], p)
        for noise in (0.0, 1.0e-18, 4.0e-16, 1.0e-11)
            R = solve(
                F, [ComplexF64[1 + im, 2, noise]]; start_parameters = [(1 + im)^2 + 4, 2 + 2im, 1],
                target_parameters = [1 - im, 2im, 1 + im], targets = :all, verify = :all, progress = nothing
            )
            @test only(R.records).kind === :regular && only(R.records).reverse === :ok
        end
    end

    @testset "Calls and options as in version 2" begin
        H = HomotopyContinuation
        @var a b c
        f = (a^2 + b^2 - 1) * ((a - 1)^2 + (b - 1)^2 - 1)
        @test degrees(nid(f; progress = false), 1) == Dict(1 => [2, 2])
        for sorted in (true, false, :randomized)
            @test degrees(nid([f * (a - 3), f * (b - 3)]; sorted, progress = false)) == Dict(1 => [2, 2], 0 => [1])
        end
        @test_throws ArgumentError nid([f]; sorted = :unknown)
        D = nid(f; max_trials_u_homotopy = 2, warning = false, progress = false)
        @test degree.(witness_sets(D)[1]) == [2, 2] && degree.(witness_supersets(D)) == [4]
        @test witness_sets(D, 1) == witness_sets(D) && isempty(witness_sets(D, 0))
        # Example 5.4 in arXiv:2608.01966
        W = only(regeneration(System([(a - 1)^2, a - 1], [a, b]); sorted = :randomized))
        @test dim(W) == 1 && degree(W) == 1
        # A failed path does not spoil the other paths of a loop.
        valid = H.Monodromy._is_valid_active_injection
        @test valid([2, 0, 1], falses(3); partial = true) && !valid([2, 0, 1], falses(3); partial = false)
        @test !valid([2, 2, 1], falses(3); partial = true)
        # The intersection fills up missing points.
        Q = System([a^2 + b^2 + c^2 - 1], [a, b, c])
        W = witness_set(Q; dim = 2, seed = 1)
        V = witness_set(Q, W.slice, W.points[1:1])
        @test degree(only(intersect_hypersurface(V, a * b - c; seed = 2).sets)) == 4
    end

    @testset "Default method of nid" begin
        @var x y
        F = System([(x^2 + y^2 - 1) * (x - 2), (x^2 + y^2 - 1) * (y - 3)], [x, y])
        stages(D) = Set(r.stage for r in D.reports)
        D = nid(F; seed = 1, progress = false)
        @test :u_regeneration in stages(D) && degrees(D) == Dict(1 => [2], 0 => [1])
        D = nid(F; seed = 1, progress = false, dimensions = (1,))
        @test :slice in stages(D) && degrees(D) == Dict(1 => [2])
    end

    @testset "Full equations in regeneration and partition" begin
        @var x y z u
        opts = (; seed = 17, workers = 1, sorted = true, show_progress = false)
        cuts(D) = [r.paths for r in D.reports if r.stage === :u_regeneration && r.leg == 1]
        function check_recovery(D, expected_dims)
            report = diagnose(D)
            @test report.status === :recovered
            @test all(
                e -> e.stage === :u_regeneration && e.leg == 2 &&
                    e.reason === :singular && e.action === :membership &&
                    e.outcome === :higher_dimensional, report.events
            )
            @test sort([e.dimension for e in report.events for _ in e.indices]) == expected_dims
            for W in witness_supersets(D)
                C = HomotopyContinuation.NumericalAlgebraicGeometry._witness_certificates(W)
                @test ndistinct_certified(C) == degree(W) && distinctness_proven(C)
            end
        end
        a = x^2 + y^2 + z^2 + u^2
        b = x^3 + y^3 + z^3 + 3u^3
        c = x^4 + y^4 + 4z^4 - u^4
        P = nid(System([a * c, b * c], [x, y, z, u]); opts...)
        @test degrees(P) == Dict(2 => [4], 1 => [6])
        # Two witnesses remain after containment. Each uses the full degree of b*c.
        @test cuts(P) == [6, 2 * 7]
        check_recovery(P, ones(Int, 8))
        @test all(w -> w.projective && length(w.support) == 3, components(P))
        p = x * y - x^2 - z + 1
        q = x^4 + x^2 - y - 1
        F = System([p * q * (x - 3) * (x - 5), p * q * (y - 3) * (y - 5), p * (z - 3) * (z - 5)], [x, y, z])
        M = nid(F; opts...)
        @test degrees(M) == Dict(2 => [2], 1 => [4, 4], 0 => ones(Int, 8))
        @test cuts(M) == [2 * 8, 4 * 8]
        check_recovery(M, [zeros(Int, 8); ones(Int, 4)])
        Z = only(filter(w -> dim(w) == 0, witness_supersets(M)))
        @test ndistinct_certified(certification(Z)) == 8
        @test all(
            t -> count(x -> x ≈ collect(t), solutions(Z)) == 1,
            Iterators.product((3, 5), (3, 5), (3, 5))
        )
        for D in (P, M)
            for r in D.reports
                r.stage === :partition && r.dimension > 0 || continue
                @test !isempty(r.result.merge_loops)
                @test all(r.result.verified) && r.result.merges_certified
                @test all(m -> m.certified, r.result.merge_loops)
            end
        end
        # Both forms give an isolated point (1, 0) and the line x = 0.
        for h in (x * (x + y - 1), x^2 + x * y - x)
            D = nid(System([x * y, h], [x, y]); opts...)
            @test cuts(D) == [2]
            @test degrees(D) == Dict(1 => [1], 0 => [1])
            @test only(only(solutions(W) for W in D if dim(W) == 0)) ≈ [1, 0]
            check_recovery(D, [0])
        end
        # The reduced system y = x+y = 0 has a regular root. It is
        # singular on the full system and belongs to the retained line.
        for vars in ([x, y], [x, y, z])
            D = nid(System([x * y, x * (x + y)], vars); projective = length(vars) == 3, opts...)
            @test degrees(D) == Dict(1 => [1])
            @test last(cuts(D)) == 2
        end
    end

    @testset "Intermediate numerical layer recovery" begin
        # Live intermediate trace check must catch an incomplete :numerical layer (not only :partial).
        @var x y
        Q = x^2 - y - 1
        extra = System([Q, x - 1], [x, y])
        q = System([Q], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        layer = [HomotopyContinuation.NumericalAlgebraicGeometry._checked_set(extra, q, L, [ComplexF64[1, 0]]; coverage = :numerical)]
        reports = NamedTuple[]
        HomotopyContinuation.NumericalAlgebraicGeometry._recover_layer!(
            reports, layer; seed = 17, workers = 1, trace_tol = 1.0e-6,
            max_loops_no_progress = 15
        )
        @test only(reports).accepted
        @test degree(only(layer)) == 2
    end

    @testset "Singular membership, unconfirmed infinity, and intersection contradictions" begin
        @var x y z
        # Singular point on a nodal cubic must return :member (not :inconclusive).
        W_node = witness_set(System([y^2 - x^2 * (x + 1)], [x, y]); dim = 1, seed = 17)
        @test membership(W_node, [0.0, 0.0]) === :member

        # Singular vertex of a cone must return :member.
        W_cone = witness_set(System([x^2 + y^2 - z^2], [x, y, z]); dim = 2, projective = false, seed = 17)
        @test membership(W_cone, [0.0, 0.0, 0.0]) === :member

        # :unconfirmed_infinity is NOT treated as a resolved path, and distinguishes
        # winding-1 / unconverged :max_steps infinities from converged higher-winding poles.
        @test !HomotopyContinuation.NumericalAlgebraicGeometry._resolved_path(:unconfirmed_infinity)
        eg_w1 = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1.0e4], 1, 1.0e-4, NaN, 1.0e-5, 2000, :max_steps)
        eg_w3 = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1.0e4], 3, 1.0e-5, NaN, 1.0e-6, 2000, :max_steps)
        eg_bad = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1.0e4], 3, 0.5, NaN, 1.0e-2, 2000, :max_steps)
        @test HomotopyContinuation.HCCore._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_w1))
        @test !HomotopyContinuation.HCCore._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_w3))
        @test HomotopyContinuation.HCCore._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_bad))

        # Clean intersect_witness_sets reports zero contradictions.
        Wc = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1, seed = 17)
        Wl = witness_set(System([y], [x, y]); dim = 1, projective = false, seed = 17)
        res = HomotopyContinuation.NumericalAlgebraicGeometry._intersect_witness_sets_report(Wc, Wl; seed = 17)
        @test length(res.components) == 2
        @test isempty(res.contradictions)
        @test length(intersect_witness_sets(Wc, Wl; seed = 17)) == 2
    end

    @testset "Progress panels start with method / stage" begin
        titles(f) = begin
            io = IOBuffer()
            f(TerminalProgress(IOContext(io, :displaysize => (40, 100)); live = true, color = false, interval = 0.0))
            lines = split(replace(String(take!(io)), r"\e\[[0-9;]*[A-Za-z]|\r" => ""), '\n')
            unique(filter(contains("  /  "), lines))
        end
        @var x y p
        C = System([x^2 + y^2 - 4, x * y - 1], [x, y])
        circle = System([x^2 + y^2 - 1], [x, y])
        T = titles(io -> nid(circle; method = :u_regeneration, seed = 1, progress = io))
        @test first(T) == "u-regeneration  /  computing witness sets"
        @test "u-regeneration  /  decomposing witness sets" in T
        @test last(T) == "u-regeneration  /  done"
        T = titles(io -> solve(C; seed = 1, progress = io))
        @test all(startswith("solve"), T) && last(T) == "solve · polyhedral  /  done"
        @test any(endswith("  /  tracking"), T)
        T = titles(io -> monodromy_solve(System([x^2 - p], [x], [p]); seed = 1, progress = io))
        @test all(startswith("monodromy"), T) && last(split(last(T), "  /  ")) == "done"
        T = titles(io -> certify(C, solutions(solve(C; progress = false)); show_progress = io))
        @test last(T) == "certification  /  done"
        W = only(components(nid(circle; seed = 1, progress = false), 1))
        T = titles(io -> membership([[1, 0], [2, 0]], W; show_progress = io))
        @test last(T) == "membership  /  done"
    end

    @testset "Numerical retries on a moving slice" begin
        HC = HomotopyContinuation
        @var x p
        F = System([x - p], [x], [p])
        H = ParameterHomotopy(InterpretedSystem(F), [1], [2])
        opts = HC.NumericalAlgebraicGeometry._RegenOpts(1, nothing, 1, true, false, 100, 64, 3, 1.0e-6, false, 2, false)
        # Identical starts force a collision. The first replacement fails the Hom2 probe.
        calls = Ref(0)
        check(w, x) = (calls[] += 1) != 3
        starts = [ComplexF64[1], ComplexF64[1]]
        info = (; stage = :u_regeneration, dimension = 0, leg = 1)
        reports = NamedTuple[]
        ends, ok = HC.NumericalAlgebraicGeometry.track_leg!(
            reports, HC.NumericalAlgebraicGeometry._LegTracker(H, 1), starts, opts;
            info, key = nothing, to_start = (_, x) -> x, to_ambient = (_, x) -> x, check
        )
        @test calls[] == 4 && !ok
        @test only(ends) ≈ [2]
        @test only(reports).probe_failed == [1]
        @test !only(only(reports).retries).result.certified
        @test path_accounting(only(reports)).failed == 1
        @test only(HC.NumericalAlgebraicGeometry._stage_replay_handles(1, only(reports))).reason === :probe_failed
        failed = NumericalIrreducibleDecomposition(F, WitnessSet[], WitnessSet[], reports, UInt64(1))
        @test any(
            e -> e.reason === :probe_failed && e.indices == [1] &&
                e.outcome === :unresolved, diagnose(failed).events
        )

        # If both replacements pass but still coincide, try another intermediate slice.
        @var y
        S = System([x - 1], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        systems = HC.NumericalAlgebraicGeometry._StepSystems(:u_regeneration, S, y - 2)
        empty!(reports)
        HC.NumericalAlgebraicGeometry.intersect_with_hypersurface!(
            reports, systems, L, [ComplexF64[1, 0], ComplexF64[1, 0]],
            Random.Xoshiro(1), opts
        )
        @test count(r -> r.stage === :u_regeneration && r.leg == 1, reports) == 2
        @test only(filter(r -> r.stage === :retry_slice, reports)).failed_report == 1
        @test first(reports).collisions == [1, 2]
        @test length(HC.NumericalAlgebraicGeometry._stage_replay_handles(1, first(reports))) == 2
        D = NumericalIrreducibleDecomposition(S, WitnessSet[], WitnessSet[], reports, UInt64(1))
        events = diagnose(D).events
        @test all(e -> e.report != 1, events)
        @test any(e -> e.reason === :collision && e.action === :retrack && e.outcome === :numerical, events)
        @test any(e -> e.reason === :duplicate_collision && e.outcome === :unresolved, events)
        @test all(e -> e.outcome !== :certified, events)
    end

    @testset "Intersection with a hypersurface" begin
        HC = HomotopyContinuation
        @var x y z
        vars = [x, y, z]
        # The curve x^2 + y^2 = 4, z = 3 in a slice of dimension 1, intersected with xy = 1.
        # The result lies on the slice without its last row.
        S = System([x^2 + y^2 - 4], vars)
        L = LinearSubspace(ComplexF64[0 0 1; 1 2 0], ComplexF64[3, 1])
        pts = solutions(solve(System([expressions(S); x + 2y - 1; z - 3], vars); progress = false))
        opts = HC.NumericalAlgebraicGeometry._RegenOpts(1, nothing, 1, true, false, 100, 64, 3, 1.0e-6, false, 5, true)
        for (method, legs) in ((:u_regeneration, [1, 2, 3]), (:regeneration, [1, 2, 1]))
            reports = NamedTuple[]
            systems = HC.NumericalAlgebraicGeometry._StepSystems(method, S, x * y - 1)
            ends = HC.NumericalAlgebraicGeometry.intersect_with_hypersurface!(reports, systems, L, pts, HC.Random.Xoshiro(1), opts)
            @test length(ends) == 4
            @test all(q -> length(q) == 3 && q[3] ≈ 3 && q[1] * q[2] ≈ 1 && q[1]^2 + q[2]^2 ≈ 4, ends)
            @test [r.leg for r in reports] == legs
            @test [r.paths for r in reports] == (method === :u_regeneration ? [4, 4, 4] : [2, 2, 4])
            @test all(r -> path_accounting(r).status === :clean, reports)
            # One of the legs changes the equation on a fixed slice.
            @test count(r -> isnothing(r.subspaces), reports) == 1
        end

        # Track a path again along the same geodesic.
        D = regenerate(System([x^2 + y^2 + z^2 - 4, x * y - 1], vars); seed = 3)
        @test dim(only(D.sets)) == 1 && degree(only(D.sets)) == 4
        for leg in (1, 3)
            k = findfirst(r -> get(r, :leg, 0) == leg, D.reports)
            reps = copy(D.reports)
            reps[k] = merge(reps[k], (; collisions = [2], coverage = :partial))
            rt = retrack(NumericalIrreducibleDecomposition(D.system, D.sets, D.components, reps, D.seed), k)
            @test rt.recovered == [2]
            @test only(rt.new_points) ≈ [r.x for b in D.reports[k].result for r in b.records][2]
            updated = rt.decomposition.reports[k]
            @test !last(updated.retries).result.certified
            @test path_accounting(updated).status === :clean
            @test any(
                e -> e.reason === :surgical_retrack && e.action === :retrack &&
                    e.outcome === :numerical, diagnose(rt.decomposition).events
            )
        end

        # Paths that end on a retained component are singular. They are dropped. Seeds 1826
        # and 5213 have regular endpoints with large coordinates. For seed 714 a path jumps
        # onto another one and a line is lost unless both are tracked again.
        for seed in [1:10; 714; 1826; 5213]
            D_ug = nid(example(:mixed); method = :u_regeneration, seed, progress = false)
            @test [sort(degree.(components(D_ug, d))) for d in (2, 1, 0)] == [[2], [4, 4], ones(Int, 8)]
        end
        # On seed 8044, two regular Hom2 endpoints can still coincide after
        # retracking. Losing the intermediate line x = 3, z = 5 costs two points.
        # The exact path of a retry can vary across platforms.
        for seed in (24, 8044)
            D = nid(example(:mixed); seed, workers = 1, progress = false)
            expected = Dict(2 => [2], 1 => [4, 4], 0 => ones(Int, 8))
            @test degrees(D) == degrees(D; only_irreducible = false) == expected
            grid = [only(solutions(W)) for W in components(D, 0)]
            @test all(
                count(v -> norm(v - [i, j, k], Inf) < 1.0e-8, grid) == 1
                    for i in (3, 5), j in (3, 5), k in (3, 5)
            )
            @test diagnose(D).status in (:ok, :recovered)
        end
        for method in (:u_regeneration, :regeneration), seed in 1:20
            D_p = nid(example(:planes); projective = false, method, seed, progress = false)
            @test [(dim(W), degree(W)) for W in D_p.components] == [(2, 1), (2, 1)]
        end

        # Chart equations are intersected first and stay fixed.
        P = System([x^2 + y^2 + z^2, x * y], vars)
        chart = projective_nid(P; method = :u_regeneration, seed = 5, progress = false)
        first_cut = first(r for r in chart.decomposition.reports if r.stage === :containment)
        @test only(expressions(first_cut.equation)) == only(chart.patches)
        @test degree.(components(chart.decomposition)) == ones(Int, 4)

        # The evaluators of a system are shared, their buffers are not.
        F1, F2 = HC.HCCore.build_slice_system(S, 2), HC.HCCore.build_slice_system(S, 2)
        @test F1.system === F2.system && F1.cache !== F2.cache
        p = HC.HCCore.subspace_to_params(L)
        spec = HC.Certification.row_scale_spec(S, L)
        literal = HC.HCCore.sliced_system(S, L)
        q = first(pts)
        @test F1(q, p) ≈ literal(q) atol = 1.0e-12
        @test HC.Certification.row_scales_at(spec, q) ≈ HC.Certification.row_scales_at(HC.Certification.row_scale_spec(literal), q)
    end

    @testset "Composed slice, projection and regeneration programs" begin
        HC = HomotopyContinuation
        @var x y z
        function check_program(E, v, p = nothing)
            # E(v,p) uses the symbolic system. Exercise both programs explicitly.
            u, J = fill(one(eltype(v)), size(E, 1)), fill(one(eltype(v)), size(E))
            evaluate!(u, E, v, p)
            @test u ≈ E.system(v, p)
            fill!(u, one(eltype(v)))
            evaluate_and_jacobian!(u, J, E, v, p)
            @test u ≈ E.system(v, p)
            @test J ≈ jacobian(E.system, v, p)
        end
        v = ComplexF64[1 + im, 0.5, 2 - im]
        F = System([x^5 + y - x * z], [x, y, z])
        E = HC.HCCore.build_slice_system(F, 2)
        worker = HC.HCCore.build_slice_system(F, 2)
        @test worker.eval_ComplexF64 !== E.eval_ComplexF64
        @test worker.eval_ComplexF64.sequence === E.eval_ComplexF64.sequence
        A = ComplexF64[0 1 0; 0 0 1]
        p = [vec(A); 0; 1]
        check_program(E, v, p)
        check_program(E, v, [vec(ComplexF64[1 im 3; 4 0 5]); 2; 3im])
        @test nreal_certified(certify(E, [ComplexF64[1, 0, 1]], p)) == 1

        program = HC.ModelKit._row_programs(F)
        push!(F, x + z)
        @test HC.ModelKit._row_programs(F) !== program
        check_program(HC.HCCore.build_slice_system(F, 1), v, ComplexF64[2, 1, 0, 3])

        L = LinearSubspace([0 0 1], [1])
        support = System([(x - 1) * (y + 1), (y - 1) * (x + 1), (x - 1) * (y - 1)], [x, y, z])
        Q = HC.NumericalAlgebraicGeometry._witness_square(support, L, false)
        @test haskey(Q.solver_cache, :evaluator)
        G = HC.HCCore.evaluator(Q)
        check_program(G, v)
        c = only(certificates(certify(G, [ComplexF64[1, 1, 1]])))
        @test is_certified(c)
        hi = HC.Certification._refine_certificate_arb!(HC.Certification.certify_cache(G), c, nothing, 1, 192, false)
        @test is_certified(hi) && HC.Certification._certificate_relation(hi, c) === :same

        # Combining the x terms rounds the coefficient. Certify the stored polynomial.
        B = HC.NumericalAlgebraicGeometry._witness_square(System([x, y, 0.1x], [x, y, z]), L, false)
        @test !haskey(B.solver_cache, :evaluator)
        d = HC.ComplexDF64.(v)
        u, w = similar(d), similar(d)
        evaluate!(u, HC.HCCore.evaluator(B), d)
        evaluate!(w, HC.ModelKit.quick_evaluator(B), d)
        @test u == w
        @test ncertified(certify(HC.HCCore.evaluator(B), [ComplexF64[0, 0, 1]])) == 1

        base = System([x^5 + y - x * z, z], [x, y, z])
        for method in (:u_regeneration, :regeneration)
            S = HC.NumericalAlgebraicGeometry._StepSystems(method, base, y^3 + x * z - 1)
            H = HC.NumericalAlgebraicGeometry.set_up_homotopy_system(S)
            t = ComplexF64.(1:nparameters(H))
            check_program(H, isnothing(S.u) ? v : [v; 2im], t)
        end
    end

    @testset "Slice endgame of a system with parameters" begin
        HC = HomotopyContinuation
        @var x y a
        F = InterpretedSystem(System([x^2 + y^2 - a], [x, y], [a]))
        V, W = LinearSubspace(ComplexF64[1 2], ComplexF64[1]), LinearSubspace(ComplexF64[1 -1], ComplexF64[0])
        H = HC.IntrinsicSubspaceHomotopy(F, V, W; p = ComplexF64[4])
        for r_e in (0.0, 0.1)
            G, q = HC.HCCore.slice_system_and_params(H, r_e)
            @test length(q) == length(HC.ModelKit.parameters(G))
            @test last(q) == 4
        end
    end

    @testset "A symmetric pair can be the entire supplied sample" begin
        @var x y
        F = System([x^4 - y], [x, y])
        L = LinearSubspace([0 1], [1])
        W = witness_set(F, L, [ComplexF64[1, 1], ComplexF64[-1, 1]])
        # The two x coordinates cancel on every parallel translate of y = 1.
        # The missing witnesses are (i, 1) and (-i, 1).
        @test trace_test(W; seed = 17, polish = true) < 1.0e-12
        @test membership(W, [im, 1]; seed = 17, workers = 1) === :inconclusive
        @test isequal(
            membership([[1, 1], [im, 1], [0, 1]], W; workers = 1),
            [true, missing, false]
        )
        for seed in (2, 7)
            D = decompose(W; seed, workers = 1)
            @test degrees(D) == Dict(1 => [4])
            @test all(
                t -> count(
                    p -> norm(p - [t, 1], Inf) < 1.0e-8,
                    solutions(only(components(D)))
                ) == 1, (1, -1, im, -im)
            )
        end
        # With fixed labels, neither tracking mode may accept the pair as a component.
        for certified_tracking in (false, true)
            D = decompose(W; seed = 2, workers = 1, certified_tracking, recover = false)
            @test isempty(degrees(D))
            @test diagnose(D).status === :partial
        end
    end

    @testset "2-orientation DD combinatorial orbit unions and honest :trace_union provenance" begin
        @var x y
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])

        # Case 1: x^4 - y = 0 on y = 1. Alternating pairs {1, -1} and {i, -i} have ZERO primary
        # trace on every parallel translate of y = 1 (which fools single-orientation trace unions!).
        # Our 2-orientation DD _combine_trace_orbits! MUST reject the fake pairs and recover [1,2,3,4].
        F4 = System([x^4 - y], [x, y])
        W4 = [ComplexF64[cispi(2j / 4), 1] for j in 0:3]
        Fs4 = HomotopyContinuation.HCCore.build_slice_system(F4, 1)
        p0 = HomotopyContinuation.HCCore.subspace_to_params(L)
        b_idx = 3:3
        pri4 = HomotopyContinuation.NumericalAlgebraicGeometry._parallel_trace_cache(F4, W4, L; seed = UInt64(17), workers = 1)
        @test HomotopyContinuation.Monodromy.partition_trace_error(pri4, [1, 3]) < 1.0e-12 # primary alone is fooled!
        sec4 = Ref{Any}(nothing)
        get_sec4() = isnothing(sec4[]) ? (sec4[] = HomotopyContinuation.Monodromy.tilted_traces(Fs4, W4, p0, b_idx, 17, 1)) : sec4[]
        thr4 = Ref{Any}(nothing)
        get_thr4() = isnothing(thr4[]) ? (thr4[] = HomotopyContinuation.Monodromy.tilted_traces(Fs4, W4, p0, b_idx, 17, 1; salt = 0xc6a4a7935bd1e995)) : thr4[]
        parent4 = collect(1:4)
        is_ver4 = falses(4)
        comp_err4 = Dict{Int, Float64}()
        uncert4 = falses(4)
        unions4 = HomotopyContinuation.Monodromy._combine_trace_orbits!(
            parent4, is_ver4, comp_err4, uncert4,
            pri4, get_sec4, get_thr4, 1.0e-6
        )
        @test length(unions4) == 1
        @test only(unions4).indices == [1, 2, 3, 4]
        @test only(unions4).trace_error < 1.0e-12
        @test all(is_ver4) && all(uncert4)

        # Case 2: two separate parabolas with 4 unmerged singletons -> finds [1,2] and [3,4], never fuses them.
        pair = System([(x^2 - y) * ((x - 5)^2 - y)], [x, y])
        Wp = [ComplexF64[1, 1], ComplexF64[-1, 1], ComplexF64[6, 1], ComplexF64[4, 1]]
        Fsp = HomotopyContinuation.HCCore.build_slice_system(pair, 1)
        prip = HomotopyContinuation.NumericalAlgebraicGeometry._parallel_trace_cache(pair, Wp, L; seed = UInt64(17), workers = 1)
        secp = Ref{Any}(nothing)
        get_secp() = isnothing(secp[]) ? (secp[] = HomotopyContinuation.Monodromy.tilted_traces(Fsp, Wp, p0, b_idx, 17, 1)) : secp[]
        thrp = Ref{Any}(nothing)
        get_thrp() = isnothing(thrp[]) ? (thrp[] = HomotopyContinuation.Monodromy.tilted_traces(Fsp, Wp, p0, b_idx, 17, 1; salt = 0xc6a4a7935bd1e995)) : thrp[]
        parentp = collect(1:4)
        is_verp = falses(4)
        comp_errp = Dict{Int, Float64}()
        uncertp = falses(4)
        unionsp = HomotopyContinuation.Monodromy._combine_trace_orbits!(
            parentp, is_verp, comp_errp, uncertp,
            prip, get_secp, get_thrp, 1.0e-6
        )
        @test sort([u.indices for u in unionsp]; by = first) == [[1, 2], [3, 4]]
        @test all(is_verp) && all(uncertp)

        # Honest provenance: :trace_union is accepted by is_irreducible but distinct from :heuristic_complete,
        # and diagnose(D) emits a :combinatorial_trace_union event.
        W_base = witness_set(F4, L, W4)
        W_tu = WitnessSet(
            W_base.system, W_base.support, W_base.slice, W_base.points,
            W_base.certification, W_base.coverage, :trace_union
        )
        @test is_irreducible(W_tu) === true
        @test W_tu.trace_status === :trace_union
        fake_part = (;
            stage = :partition, dimension = 1, result = (;
                components = [[1, 2, 3, 4]], verified = trues(1), trace_errors = [1.0e-30],
                whole_trace_error = 1.0e-30, tracked_paths = 10, loops = 1,
                merge_loops = NamedTuple[], trace_unions = unions4,
                merges_certified = false, certified_merge_paths = 0, rejected_jumps = 0,
            ),
        )
        D_tu = NumericalIrreducibleDecomposition(F4, [W_base], [W_tu], NamedTuple[fake_part], UInt64(17))
        diag_tu = diagnose(D_tu)
        @test diag_tu.status === :recovered
        @test any(e -> e.action === :combinatorial_trace_union && e.outcome === :trace_union, diag_tu.events)
    end
end

end
