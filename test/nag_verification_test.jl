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
        h_miss = System([x - (1 - 1e-10)], [x, y])
        @test HomotopyContinuation._on_system(h_miss, W.points[1]) # old Float64 check gets tricked!

        # Tier 1: Arb interval exclusion proves both points are off h_miss = 0.
        cls_t1 = HomotopyContinuation._classify_on_equations(W.support, W.slice, h_miss, W.points;
            certs = certificates(certification(W)), resample = false, rng = Random.Xoshiro(7))
        @test isempty(cls_t1.on) && cls_t1.off == [1, 2]
        @test all(==(:off_proved), cls_t1.verdicts)

        # Tier 2 + Tier 3 (without certs): DD spots 1e-10 as grey-zone and perturbed-slice
        # resampling moves (1, 0) along the circle where |h_miss| jumps to O(1e-5) -> :off_resampled!
        cls_t23 = HomotopyContinuation._classify_on_equations(W.support, W.slice, h_miss, W.points;
            certs = nothing, resample = true, rng = Random.Xoshiro(7))
        @test isempty(cls_t23.on) && cls_t23.off == [1, 2]
        @test cls_t23.verdicts[1] === :off_resampled
        @test cls_t23.verdicts[2] === :off_dd
        @test 1 in cls_t23.resampled
        @test isempty(cls_t23.grey_zone)

        # True containment collapses to ~1e-30 in DD -> :on_dd.
        cls_on = HomotopyContinuation._classify_on_equations(W.support, W.slice, circle, W.points;
            certs = certificates(certification(W)), resample = true, rng = Random.Xoshiro(7))
        @test cls_on.on == [1, 2] && isempty(cls_on.off)
        @test all(==(:on_dd), cls_on.verdicts)
        @test all(<(1e-26), cls_on.residuals)
    end

    @testset "Live containment trace checksum in intersect_hypersurface" begin
        @var x y
        # Near-miss intersection on y = 0 must NOT tear the circle into a bogus 1D component.
        circle = System([x^2 + y^2 - 1], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        W = witness_set(circle, L, [ComplexF64[1, 0], ComplexF64[-1, 0]])
        D_near = intersect_hypersurface(W, x - (1 - 1e-10); seed = 17)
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
        @test crep2.trace.err_all < 1e-12
        @test crep2.trace.err_keep < 1e-12
        @test crep2.trace.err_cut < 1e-12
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
        conf_ok = HomotopyContinuation._confirm_overdetermined_roots(F_true, L, [ComplexF64[1, 1], ComplexF64[-1, 1]];
            seed = UInt64(17))
        @test all(==(:confirmed_dd), conf_ok.verdicts)
        @test all(<(1e-25), conf_ok.residuals)
        @test all(<(1e-25), conf_ok.steps)

        # Adversarial near-excess point: [1, 1] has Float64 residual 1e-9 < 1e-8 on row 3,
        # but is NOT a true common root -> DD QR fails to collapse and 2nd squaring moves it!
        F_bad = System([x^2 - 1, y^2 - 1, y - 1 - 1e-9], [x, y])
        L0 = LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[])
        @test HomotopyContinuation._on_system(F_bad, ComplexF64[1, 1]) # passes Float64 1e-8 check
        conf_bad = HomotopyContinuation._confirm_overdetermined_roots(F_bad, L0, [ComplexF64[1, 1]]; seed = UInt64(17))
        @test only(conf_bad.verdicts) === :excess_dd
        @test only(conf_bad.residuals) > 1e-10
    end

    @testset "Exact DD affine-plane check and delayed singleton freezing" begin
        @var x y z
        # Genuine line -> true
        F_line = System([x - 2y + 3], [x, y])
        L_line = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        Fs_line = HomotopyContinuation._build_slice_system(F_line, 1)
        @test HomotopyContinuation._is_linear_component(InterpretedSystem(F_line), Fs_line,
            HomotopyContinuation._subspace_to_params(L_line), ComplexF64[-1, 1], 1)

        # Genuine 2-plane in C^3 -> true
        F_plane = System([x + y - z], [x, y, z])
        L_plane = LinearSubspace(ComplexF64[1 0 0; 0 1 0], ComplexF64[1, 2])
        Fs_plane = HomotopyContinuation._build_slice_system(F_plane, 2)
        @test HomotopyContinuation._is_linear_component(InterpretedSystem(F_plane), Fs_plane,
            HomotopyContinuation._subspace_to_params(L_plane), ComplexF64[1, 2, 3], 2)

        # Nearly-flat parabola y - 1e-8*x^2 = 0 -> MUST return false (curved!)
        F_flat = System([y - 1e-8 * x^2], [x, y])
        L_flat = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        Fs_flat = HomotopyContinuation._build_slice_system(F_flat, 1)
        @test !HomotopyContinuation._is_linear_component(InterpretedSystem(F_flat), Fs_flat,
            HomotopyContinuation._subspace_to_params(L_flat), ComplexF64[1e4, 1], 1)

        # Monodromy decomposition on a gently curved parabola must merge both points (not freeze singletons).
        F_gentle = System([y - 1e-4 * x^2], [x, y])
        W_g = [ComplexF64[100.0, 1.0], ComplexF64[-100.0, 1.0]]
        r_g = monodromy_decompose!(F_gentle, copy.(W_g), L_flat; seed = 17, workers = 1)
        @test r_g.components == [[1, 2]]
        @test all(r_g.verified)
        @test r_g.merges_certified
    end

    @testset "Certified spanning-tree merges, jump rejection, and group loop reuse" begin
        @var x y
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[1])
        # Irreducible cubic: spanning-tree merges certified via certify_paths
        F3 = System([x^3 - y], [x, y])
        W3 = [ComplexF64[cispi(2j/3), 1] for j in 0:2]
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
        F_slice = HomotopyContinuation._build_slice_system(pair, 1)
        p0 = HomotopyContinuation._subspace_to_params(L)
        rng = Random.Xoshiro(17)
        pa = HomotopyContinuation._subspace_to_params(HomotopyContinuation._sample_scaled_subspace(2, 1, 2.0, rng))
        pb = HomotopyContinuation._subspace_to_params(HomotopyContinuation._sample_scaled_subspace(2, 1, 2.0, rng))
        cert = HomotopyContinuation._build_merge_certifier(F_slice, W4, p0, nothing, 1)
        @test !isnothing(cert)
        parent = collect(1:4)
        closed = falses(4)
        uncert = falses(4)
        mloops = NamedTuple[]
        stats = Dict(:certified_merge_paths => 0, :unverified_merges => 0, :rejected_jumps => 0)
        forged_jump = [3, 2, 1, 4] # illegal swap between parabola 1 and parabola 2!
        accepted = HomotopyContinuation._verify_and_apply_merges!(parent, closed, forged_jump,
            [p0, pa, pb, p0], forged_jump, W4, nothing, (), () -> cert, mloops, uncert, stats, 1;
            verify_merges = true)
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

    @testset "Intermediate numerical layer recovery" begin
        # Live intermediate trace check must catch an incomplete :numerical layer (not only :partial).
        @var x y
        Q = x^2 - y - 1
        extra = System([Q, x - 1], [x, y])
        q = System([Q], [x, y])
        L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
        layer = [HomotopyContinuation._checked_set(extra, q, L, [ComplexF64[1, 0]]; coverage = :numerical)]
        reports = NamedTuple[]
        HomotopyContinuation._recover_layer!(reports, layer; seed = 17, workers = 1, trace_tol = 1e-6,
            max_loops_no_progress = 15)
        @test only(reports).accepted
        @test degree(only(layer)) == 2
    end

    @testset "Singular membership, unconfirmed infinity, and intersection contradictions" begin
        @var x y z
        # Singular point on a nodal cubic must return :member (not :inconclusive).
        W_node = witness_set(System([y^2 - x^2 * (x + 1)], [x, y]); dim = 1, seed = 17)
        @test membership(W_node, [0.0, 0.0]) === :member

        # Singular vertex of a cone must return :member.
        W_cone = witness_set(System([x^2 + y^2 - z^2], [x, y, z]); dim = 2, seed = 17)
        @test membership(W_cone, [0.0, 0.0, 0.0]) === :member

        # :unconfirmed_infinity is NOT treated as a resolved path, and distinguishes
        # winding-1 / unconverged :max_steps infinities from converged higher-winding poles.
        @test !HomotopyContinuation._resolved_path(:unconfirmed_infinity)
        eg_w1 = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1e4], 1, 1e-4, NaN, 1e-5, 2000, :max_steps)
        eg_w3 = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1e4], 3, 1e-5, NaN, 1e-6, 2000, :max_steps)
        eg_bad = HomotopyContinuation.EndgameResult(:at_infinity, ComplexF64[1e4], 3, 0.5, NaN, 1e-2, 2000, :max_steps)
        @test HomotopyContinuation._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_w1))
        @test !HomotopyContinuation._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_w3))
        @test HomotopyContinuation._is_unconfirmed_infinity((; kind = :at_infinity, endgame = eg_bad))

        # Clean intersect_witness_sets reports zero contradictions.
        Wc = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1, seed = 17)
        Wl = witness_set(System([y], [x, y]); dim = 1, seed = 17)
        res = HomotopyContinuation._intersect_witness_sets_report(Wc, Wl; seed = 17)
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

    @testset "Intersection with a hypersurface" begin
        HC = HomotopyContinuation
        @var x y z
        vars = [x, y, z]
        # The curve x^2 + y^2 = 4, z = 3 in a slice of dimension 1, intersected with xy = 1.
        # The result lies on the slice without its last row.
        S = System([x^2 + y^2 - 4], vars)
        L = LinearSubspace(ComplexF64[0 0 1; 1 2 0], ComplexF64[3, 1])
        pts = solutions(solve(System([expressions(S); x + 2y - 1; z - 3], vars); progress = false))
        opts = HC._RegenOpts(1, nothing, 1, true, false, 100, 64, 3, 1e-6, false)
        for (method, legs) in ((:u_regeneration, [1, 2, 3]), (:regeneration, [1, 2, 1]))
            reports = NamedTuple[]
            systems = HC._StepSystems(method, S, x * y - 1)
            ends = HC.intersect_with_hypersurface!(reports, systems, L, pts, HC.Random.Xoshiro(1), opts)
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
            rt = retrack(NumericalDecomposition(D.system, D.sets, D.components, reps, D.seed), k)
            @test rt.recovered == [2]
            @test only(rt.new_points) ≈ [r.x for b in D.reports[k].result for r in b.records][2]
        end

        # Paths that end on a retained component are singular. They are dropped. Seeds 1826
        # and 5213 have regular endpoints with large coordinates. For seed 714 a path jumps
        # onto another one and a line is lost unless both are tracked again.
        for seed in [1:10; 714; 1826; 5213]
            D_ug = nid(example(:mixed); method = :u_regeneration, seed, progress = false)
            @test [sort(degree.(components(D_ug, d))) for d in (2, 1, 0)] == [[2], [4, 4], ones(Int, 8)]
        end
        for method in (:u_regeneration, :regeneration), seed in 1:20
            D_p = nid(example(:planes); method, seed, progress = false)
            @test [(dim(W), degree(W)) for W in D_p.components] == [(2, 1), (2, 1)]
        end

        # Chart equations are intersected first and stay fixed.
        P = System([x^2 + y^2 + z^2, x * y], vars)
        chart = projective_nid(P; method = :u_regeneration, seed = 5, progress = false)
        first_cut = first(r for r in chart.decomposition.reports if r.stage === :containment)
        @test only(expressions(first_cut.equation)) == only(chart.patches)
        @test degree.(components(chart.decomposition)) == ones(Int, 4)

        # The evaluators of a system are shared, their buffers are not.
        F1, F2 = HC._build_slice_system(S, 2), HC._build_slice_system(S, 2)
        @test F1.system === F2.system && F1.cache !== F2.cache
        p = HC._subspace_to_params(L)
        spec = HC._row_scale_spec(S, L)
        literal = HC._sliced_system(S, L)
        q = first(pts)
        @test F1(q, p) ≈ literal(q) atol = 1e-12
        @test HC._row_scales_at(spec, q) ≈ HC._row_scales_at(HC._row_scale_spec(literal), q)
    end

    @testset "Slice endgame of a system with parameters" begin
        HC = HomotopyContinuation
        @var x y a
        F = InterpretedSystem(System([x^2 + y^2 - a], [x, y], [a]))
        V, W = LinearSubspace(ComplexF64[1 2], ComplexF64[1]), LinearSubspace(ComplexF64[1 -1], ComplexF64[0])
        H = HC.IntrinsicSubspaceHomotopy(F, V, W; p = ComplexF64[4])
        for r_e in (0.0, 0.1)
            G, q = HC.slice_system_and_params(H, r_e)
            @test length(q) == length(HC.ModelKit.parameters(G))
            @test last(q) == 4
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
        Fs4 = HomotopyContinuation._build_slice_system(F4, 1)
        p0 = HomotopyContinuation._subspace_to_params(L)
        b_idx = 3:3
        pri4 = HomotopyContinuation._parallel_trace_cache(F4, W4, L; seed = UInt64(17), workers = 1)
        @test HomotopyContinuation._partition_trace_error(pri4, [1, 3]) < 1e-12 # primary alone is fooled!
        sec4 = Ref{Any}(nothing)
        get_sec4() = isnothing(sec4[]) ? (sec4[] = HomotopyContinuation._tilted_traces(Fs4, W4, p0, b_idx, 17, 1)) : sec4[]
        thr4 = Ref{Any}(nothing)
        get_thr4() = isnothing(thr4[]) ? (thr4[] = HomotopyContinuation._tilted_traces(Fs4, W4, p0, b_idx, 17, 1; salt = 0xc6a4a7935bd1e995)) : thr4[]
        parent4 = collect(1:4)
        is_ver4 = falses(4)
        comp_err4 = Dict{Int,Float64}()
        uncert4 = falses(4)
        unions4 = HomotopyContinuation._combine_trace_orbits!(parent4, is_ver4, comp_err4, uncert4,
            pri4, get_sec4, get_thr4, 1e-6)
        @test length(unions4) == 1
        @test only(unions4).indices == [1, 2, 3, 4]
        @test only(unions4).trace_error < 1e-12
        @test all(is_ver4) && all(uncert4)

        # Case 2: two separate parabolas with 4 unmerged singletons -> finds [1,2] and [3,4], never fuses them.
        pair = System([(x^2 - y) * ((x - 5)^2 - y)], [x, y])
        Wp = [ComplexF64[1, 1], ComplexF64[-1, 1], ComplexF64[6, 1], ComplexF64[4, 1]]
        Fsp = HomotopyContinuation._build_slice_system(pair, 1)
        prip = HomotopyContinuation._parallel_trace_cache(pair, Wp, L; seed = UInt64(17), workers = 1)
        secp = Ref{Any}(nothing)
        get_secp() = isnothing(secp[]) ? (secp[] = HomotopyContinuation._tilted_traces(Fsp, Wp, p0, b_idx, 17, 1)) : secp[]
        thrp = Ref{Any}(nothing)
        get_thrp() = isnothing(thrp[]) ? (thrp[] = HomotopyContinuation._tilted_traces(Fsp, Wp, p0, b_idx, 17, 1; salt = 0xc6a4a7935bd1e995)) : thrp[]
        parentp = collect(1:4)
        is_verp = falses(4)
        comp_errp = Dict{Int,Float64}()
        uncertp = falses(4)
        unionsp = HomotopyContinuation._combine_trace_orbits!(parentp, is_verp, comp_errp, uncertp,
            prip, get_secp, get_thrp, 1e-6)
        @test sort([u.indices for u in unionsp]; by = first) == [[1, 2], [3, 4]]
        @test all(is_verp) && all(uncertp)

        # Honest provenance: :trace_union is accepted by is_irreducible but distinct from :heuristic_complete,
        # and diagnose(D) emits a :combinatorial_trace_union event.
        W_base = witness_set(F4, L, W4)
        W_tu = WitnessSet(W_base.system, W_base.support, W_base.slice, W_base.points,
            W_base.certification, W_base.coverage, :trace_union)
        @test is_irreducible(W_tu) === true
        @test W_tu.trace_status === :trace_union
        fake_part = (; stage = :partition, dimension = 1, result = (;
            components = [[1, 2, 3, 4]], verified = trues(1), trace_errors = [1e-30],
            whole_trace_error = 1e-30, tracked_paths = 10, loops = 1,
            merge_loops = NamedTuple[], trace_unions = unions4,
            merges_certified = false, certified_merge_paths = 0, rejected_jumps = 0))
        D_tu = NumericalDecomposition(F4, [W_base], [W_tu], NamedTuple[fake_part], UInt64(17))
        diag_tu = diagnose(D_tu)
        @test diag_tu.status === :recovered
        @test any(e -> e.action === :combinatorial_trace_union && e.outcome === :trace_union, diag_tu.events)
    end
end

end
