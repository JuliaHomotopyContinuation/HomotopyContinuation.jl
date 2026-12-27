module NAGPhase3Tests

using Test, HomotopyContinuation, LinearAlgebra, Random
using HomotopyContinuation: ComplexDF64
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Phase 3: Audit ledger, DD LDT, LVZ deflation, and surgical repair" begin
    @testset "PathAccounting conservation, EvidenceCard, PathReplayHandle, and audit(D)" begin
        # Strict conservation invariant check
        @test_throws ArgumentError PathAccounting(10, 5, 1, 0, 0, 1, 0, 0)
        pa_clean = PathAccounting(10, 6, 1, 1, 1, 1, 0, 0)
        @test pa_clean.status === :clean
        @test occursin("clean", sprint(show, pa_clean))
        pa_susp = PathAccounting(10, 6, 1, 0, 0, 1, 2, 0)
        @test pa_susp.status === :needs_resolution
        pa_loss = PathAccounting(10, 6, 1, 0, 0, 1, 1, 1)
        @test pa_loss.status === :loss

        # Exact path conservation across all 3 discovery methods on a fast mixed-dim benchmark
        # (dim 2 plane z=1, dim 1 circle z=2 & x^2+y^2=1, dim 0 four points z=3 & x^2+y^2=1 & y=x^2)
        @var x y z
        F_mix5 = System(
            [
                (z - 1) * (x^2 + y^2 - 1),
                (z - 1) * (z - 2) * (y - x^2),
                (z - 1) * (z - 2) * (z - 3),
            ], [x, y, z]
        )
        for method in (:slices, :u_regeneration, :regeneration)
            D = nid(F_mix5; method, seed = 17, progress = false)
            rep = audit(D)
            @test rep isa AuditReport
            @test !isempty(rep.accounting)
            for (sid, acc) in rep.accounting
                @test acc.regular_distinct + acc.proved_excess + acc.higher_dim +
                    acc.deflated + acc.confirmed_infinity + acc.suspicious +
                    acc.failed == acc.total_starts
            end
            @test length(rep.cards) == length(components(D)) == 6
            @test length(evidence_cards(D)) == length(components(D))
            for card in rep.cards
                @test card.worst_dd_residual <= 1.0e-22
                @test card.distinctness === :certified_disjoint
                @test card.equations in (:arb_full, :squaring_invariant_dd)
                @test card.evidence_level in (:certified_global, :trace_and_merge_verified, :cross_verified)
            end
            # Pretty-printing smoke test
            txt = sprint(show, MIME("text/plain"), rep)
            @test occursin("AuditReport(", txt)
            @test occursin("Components:", txt)
        end

        # Clean 1D smooth circle should have :clean audit status and :certified_spanning_tree merges
        D_circ = nid(System([x^2 + y^2 - 1], [x, y]); method = :u_regeneration, seed = 19, progress = false)
        rep_circ = audit(D_circ)
        @test rep_circ.status === :clean
        @test isempty(rep_circ.handles)
        @test length(rep_circ.cards) == 1
        @test rep_circ.cards[1].merges === :certified_spanning_tree
        @test rep_circ.cards[1].worst_dd_residual <= 1.0e-24
        @test rep_circ.cards[1].trace_status === :heuristic_complete

        # Unverified partition produces typed AuditFinding with exact ws_idx and RepairAction
        F_two = System([(y - x^2) * (y - x^2 - 2)], [x, y])
        W_two = witness_set(F_two; dim = 1, seed = 17)
        D_unv = decompose(W_two; seed = 17, max_loops_no_progress = 0, retry = false, recover = false)
        rep_unv = audit(D_unv)
        @test rep_unv.status === :needs_resolution
        f_tr = filter(f -> f.kind === :trace_inconclusive, rep_unv.findings)
        @test !isempty(f_tr)
        @test all(f -> f.witness_set_index == 1, f_tr)
        @test any(a -> a.verb === :refine_partition && a.kwargs.ws_idx == 1, first(f_tr).actions)
    end

    @testset "Bertini-inspired two-approx ratio tests & DD Macaulay LDT with early cutout" begin
        @var x y z
        # 1. Two-approx residual ratio test: stagnating excess vs decaying singular root
        F_exc = System([x^2 - 1, y^2 - 1, y - (1 + 1.0e-5)], [x, y])
        spec_exc = HomotopyContinuation.Certification.row_scale_spec(F_exc)
        # Excess root at (1, 1): two nearby iterates both have |f_3| ≈ 1e-5 -> ratio ≈ 1.0
        chk_exc = HomotopyContinuation.NumericalAlgebraicGeometry._two_approx_excess_check(
            spec_exc,
            ComplexDF64[1.0 + 1.0e-12, 1.0 - 1.0e-12],
            ComplexDF64[1.0 + 1.0e-10, 1.0 - 1.0e-10];
            zero_tol = 1.0e-14, max_ratio = 0.99
        )
        @test chk_exc.is_excess
        @test chk_exc.worst_ratio > 0.99

        # Genuine singular common root at (0, 0) for [x^2, x*y, y^2]: residuals decay by 100x
        F_sing = System([x^2, x * y, y^2], [x, y])
        spec_sing = HomotopyContinuation.Certification.row_scale_spec(F_sing)
        chk_sing = HomotopyContinuation.NumericalAlgebraicGeometry._two_approx_excess_check(
            spec_sing,
            ComplexDF64[1.0e-6, 1.0e-6],
            ComplexDF64[1.0e-5, 1.0e-5];
            zero_tol = 1.0e-14, max_ratio = 0.99
        )
        @test !chk_sing.is_excess
        @test chk_sing.worst_ratio < 0.1

        # 2. _dd_rrqr_nullspace and _two_approx_corank
        M_dd = ComplexDF64[1 2 3; 2 4 6; 1 0 1]
        rr = HomotopyContinuation.NumericalAlgebraicGeometry._dd_rrqr_nullspace(M_dd; rtol = 1.0e-18)
        @test rr.rank == 2
        @test size(rr.nullspace) == (3, 1)
        @test maximum(abs, ComplexF64.(M_dd * rr.nullspace)) < 1.0e-28

        # Two-approx corank on J(x) = diag(1, 2*y) at decaying y = 1e-6 vs 1e-4 -> corank 1
        F_cor = InterpretedSystem(System([x - 1, y^2], [x, y]))
        cr = HomotopyContinuation.NumericalAlgebraicGeometry._two_approx_corank(
            F_cor, ComplexF64[1.0, 1.0e-6], ComplexF64[1.0, 1.0e-4];
            sv_tol = 1.0e-12, ratio_tol = 0.99
        )
        @test cr.rank == 1
        @test cr.corank == 1

        # 3. DD local_algebra on exact isolated multiple roots
        # Multiplicity 3: <x^2, x*y, y^2> at (0, 0), Hilbert function [1, 2, 0] -> stabilizes at d=2
        la3 = local_algebra(F_sing, ComplexF64[0, 0]; max_order = 2, precision = :dd)
        @test la3.status === :numerically_stable # verifies no Bertini off-by-one bug at d == max_order!
        @test la3.multiplicity == 3
        @test la3.isolated === true
        @test la3.hilbert == [1, 2, 0]
        @test la3.sv_gap > 1.0e10

        # Multiplicity 4: <x^2, y^2> shifted away from origin at (10, -7) in DD
        F_m4 = System([(x - 10)^2, (y + 7)^2], [x, y])
        la4 = local_algebra(F_m4, ComplexF64[10, -7]; max_order = 5, precision = :dd, mult_bound = 4)
        @test la4.status === :numerically_stable
        @test la4.multiplicity == 4
        @test la4.isolated === true
        @test la4.hilbert == [1, 2, 1, 0]

        # Early-cutout non-isolation: V(x*z, y*z) = {z=0} ∪ {x=y=0} is positive-dimensional at (0,0,0)!
        F_noniso = System([x * z, y * z], [x, y, z])
        la_ni = local_algebra(F_noniso, ComplexF64[0, 0, 0]; max_order = 5, precision = :dd, mult_bound = 2)
        @test la_ni.status === :non_isolated_early
        @test la_ni.isolated === false
        @test isnothing(la_ni.multiplicity)
        @test length(la_ni.dimensions) == 2 # stopped immediately at order 1 (1 + 3 = 4 > 2)!

        # Float64 noisy singular root (~1e-12 perturbation) still works safely with precision=:dd
        la_noisy = local_algebra(
            F_m4, ComplexF64[10 + 1.0e-12, -7 - 1.0e-12];
            max_order = 5, rtol = 1.0e-9, precision = :dd
        )
        @test la_noisy.status === :numerically_stable
        @test la_noisy.multiplicity == 4
    end

    @testset "Slice-constrained LVZ lifted deflation and parallel-slice invariance" begin
        @var x y z
        # 1. Nonreduced double circle (x^2 + y^2 - 1)^2 = 0 on generic 1D slice (codim 1 in C^2)
        F_dbl = System([(x^2 + y^2 - 1)^2], [x, y])
        L1 = LinearSubspace(ComplexF64[0.3 + 0.1im 1.0 - 0.2im], ComplexF64[0.25 + 0.05im])
        # Compute a point on (x^2 + y^2 - 1) ∩ L1
        F_red = System([x^2 + y^2 - 1], [x, y])
        R_red = solve(HomotopyContinuation.HCCore.sliced_system(F_red, L1); seed = 7, certify = :full)
        pt_dbl = first(solutions(R_red))

        lvz1 = deflate_lvz(F_dbl, L1, pt_dbl; seed = 11)
        @test lvz1.regular
        @test lvz1.parallel_invariant
        @test lvz1.depth == 1
        @test !isnothing(lvz1.cert) && is_certified(lvz1.cert)
        @test norm(lvz1.ambient_point - pt_dbl, Inf) < 1.0e-12

        # Parallel-slice transport invariance: shift L1.b -> L1.b + δ and track lvz1.point on lvz1.system!
        # Because ξ is constrained to ker(L1.A), the deflated system remains regular on parallel translates!
        b_param = HomotopyContinuation.NumericalAlgebraicGeometry._aux(:lvz_b, variables(lvz1.system))
        A_lifted = lvz1.slice.A
        lifted_vars = variables(lvz1.system)
        slice_row = sum(A_lifted[1, j] * lifted_vars[j] for j in eachindex(lifted_vars)) - b_param
        # Square the lifted system if overdetermined (here m_lifted = 3, n_lifted = 3 -> square with slice!)
        n_l = length(lifted_vars)
        sys_rows = if length(lvz1.system) > n_l - 1
            HomotopyContinuation.NumericalAlgebraicGeometry._square_rows(lvz1.system, n_l - 1, Random.Xoshiro(13))
        else
            expressions(lvz1.system)
        end
        H_par = ParameterHomotopy(
            System([sys_rows; slice_row], lifted_vars, [b_param]),
            ComplexF64[L1.b[1]], ComplexF64[L1.b[1] + 0.15 - 0.08im]
        )
        R_par = solve(H_par, [lvz1.point]; targets = :all, certify = :full, tearing = :none)
        @test nregular(R_par) == 1
        x_moved = only(solutions(R_par))
        x_amb_moved = x_moved[1:2]
        # Moved ambient point lies on the underlying circle AND on the parallel translated slice!
        @test abs(x_amb_moved[1]^2 + x_amb_moved[2]^2 - 1) < 1.0e-12
        @test abs((L1.A * x_amb_moved)[1] - (L1.b[1] + 0.15 - 0.08im)) < 1.0e-12
        @test norm(x_amb_moved - pt_dbl) > 1.0e-2 # genuinely moved along the nonreduced curve!

        # 2. Overdetermined isolated multiplicity-3 singular point [x^2, x*y, y^2] at (0, 0)
        F_iso3 = System([x^2, x * y, y^2], [x, y])
        L0 = LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[])
        lvz_iso = deflate_lvz(F_iso3, L0, ComplexF64[0, 0]; seed = 21)
        @test lvz_iso.regular
        @test lvz_iso.depth >= 1
        @test !isnothing(lvz_iso.cert) && is_certified(lvz_iso.cert)
        @test norm(lvz_iso.ambient_point, Inf) < 1.0e-12

        # 3. Nonreduced space curve in C^3: [(x^2 + y^2 - 1)^2, z - x - 2*y]
        F_c3 = System([(x^2 + y^2 - 1)^2, z - x - 2 * y], [x, y, z])
        L3 = LinearSubspace(ComplexF64[0.2 0.7 -0.4], ComplexF64[0.3])
        R_c3_red = solve(
            HomotopyContinuation.HCCore.sliced_system(System([x^2 + y^2 - 1, z - x - 2 * y], [x, y, z]), L3);
            seed = 9, certify = :full
        )
        pt_c3 = first(solutions(R_c3_red))
        lvz_c3 = deflate_lvz(F_c3, L3, pt_c3; seed = 23)
        @test lvz_c3.regular
        @test !isnothing(lvz_c3.cert) && is_certified(lvz_c3.cert)
        @test norm(lvz_c3.ambient_point - pt_c3, Inf) < 1.0e-12
    end

    @testset "Surgical repair API: resolve_singular, refine_partition, retrack, retry_stage" begin
        @var x y z

        # 1. resolve_singular on a slice with unresolved singulars (expanded nonreduced double circle)
        F_dbl_curve = System([x^4 + 2 * x^2 * y^2 - 2 * x^2 + y^4 - 2 * y^2 + 1], [x, y])
        L_d1 = LinearSubspace(ComplexF64[0.25 + 0.1im 0.9 - 0.15im], ComplexF64[0.2 + 0.05im])
        W_d1, rep_d1 = HomotopyContinuation.NumericalAlgebraicGeometry._direct_slice(
            F_dbl_curve, F_dbl_curve, L_d1, Random.Xoshiro(17);
            start_system = :total_degree, seed = 17, workers = 1, checkpoints = nothing,
            checkpoint_revision = 1, max_paths = 100, batch_size = 64
        )
        @test any(==(:singular), rep_d1.statuses)
        D_dbl = NumericalIrreducibleDecomposition(
            F_dbl_curve, isempty(W_d1.points) ? WitnessSet[] : [W_d1],
            WitnessSet[], NamedTuple[rep_d1], UInt64(17)
        )
        aud_before = audit(D_dbl)
        @test aud_before.status === :needs_resolution
        @test any(f -> f.kind === :unexplained_singular, aud_before.findings)

        res_sing = resolve_singular(D_dbl; use_lvz = true, dd_ldt = true, seed = 31)
        @test res_sing.deflated > 0
        @test res_sing.remaining_singular == 0
        # Non-destructive: original D_dbl unchanged, repaired decomposition clean!
        @test audit(D_dbl).status === :needs_resolution
        @test audit(res_sing.decomposition).status === :clean

        # High-codimension (dim(L) = 7 > 6) nonreduced double root where symbolic minors & product_stratum
        # are bypassed -> resolve_singular automatically falls back to slice-constrained deflate_lvz!
        # Use exact integer/dyadic coefficients with non-integer root u1 = -3/2 so the multiplicity-2
        # root is exact in both Float64 and ComplexDF64 (no binary-rounding splitting).
        @var u1 u2 u3 u4 u5 u6 u7
        F_c7 = System(
            [
                4 * u1^2 + 12 * u1 + 9,
                2 * u2 - 4 * u1 - 1,
                2 * u3 - 6 * u1 + 1,
                2 * u4 - 2 * u1 + 3,
                2 * u5 - 4 * u1 + 5,
                2 * u6 - 2 * u1 - 5,
                2 * u7 - 6 * u1 - 7,
            ], [u1, u2, u3, u4, u5, u6, u7]
        )
        L_c7 = LinearSubspace(zeros(ComplexF64, 0, 7), ComplexF64[])
        W_c7, rep_c7 = HomotopyContinuation.NumericalAlgebraicGeometry._direct_slice(
            F_c7, F_c7, L_c7, Random.Xoshiro(17);
            start_system = :total_degree, seed = 17, workers = 1, checkpoints = nothing,
            checkpoint_revision = 1, max_paths = 100, batch_size = 64
        )
        @test any(==(:singular), rep_c7.statuses)
        D_c7 = NumericalIrreducibleDecomposition(
            F_c7, isempty(W_c7.points) ? WitnessSet[] : [W_c7],
            WitnessSet[], NamedTuple[rep_c7], UInt64(17)
        )
        res_c7 = resolve_singular(D_c7; use_lvz = true, dd_ldt = true, seed = 33)
        @test res_c7.deflated == 2
        @test res_c7.remaining_singular == 0
        @test length(res_c7.lvz_deflations) == 1
        @test only(res_c7.lvz_deflations).lvz.regular
        @test audit(res_c7.decomposition).status === :clean

        # Also test resolve_singular classifying higher-dim singulars at dim 0 for V(x*z, y*z)
        F_hz = System([x * z, y * z], [x, y, z])
        D_hz_raw = witness_superset(F_hz; seed = 17, retry = false, progress = false)
        # Reset dim-0 slice report to its raw_statuses to simulate unresolved singulars
        s0_idx = findfirst(r -> r.stage === :slice && r.dimension == 0 && haskey(r, :raw_statuses), D_hz_raw.reports)
        if !isnothing(s0_idx)
            r0 = D_hz_raw.reports[s0_idx]
            reps_raw = copy(D_hz_raw.reports)
            reps_raw[s0_idx] = merge(r0, (; statuses = copy(r0.raw_statuses), decisions = NamedTuple[], coverage = :partial))
            D_hz_unres = NumericalIrreducibleDecomposition(D_hz_raw.system, D_hz_raw.sets, D_hz_raw.components, reps_raw, D_hz_raw.seed)
            res_hz = resolve_singular(D_hz_unres, s0_idx; seed = 41)
            @test res_hz.higher_dimensional > 0
            @test res_hz.remaining_singular == 0
        end

        # 2. refine_partition: recover missing witness points & certify merges from incomplete sample
        F_two = System([(y - x^2) * (y - x^2 - 2)], [x, y])
        W_full = witness_set(F_two; dim = 1, seed = 17)
        @test degree(W_full) == 4
        # Drop 1 witness point to create an incomplete witness set and decompose without recovery/loops
        W_inc = witness_set(F_two, W_full.slice, W_full.points[1:3])
        D_inc = decompose(W_inc; seed = 17, max_loops_no_progress = 0, retry = false, recover = false)
        @test audit(D_inc).status === :needs_resolution

        ref_p = refine_partition(
            D_inc; more_loops = 30, recover_missing = true,
            certify_merges = true, seed = 29
        )
        @test 1 in ref_p.refined_sets
        @test ref_p.recovered_witnesses == 1
        D_ref = ref_p.decomposition
        # Original unchanged (non-destructive)
        @test degree(only(D_inc.sets)) == 3
        @test degree(only(D_ref.sets)) == 4
        @test sort(degree.(components(D_ref))) == [2, 2]
        # Audit is now clean (superseded :partition reports must NOT linger as findings!)
        rep_ref = audit(D_ref)
        @test rep_ref.status === :clean
        @test all(c -> c.merges === :certified_spanning_tree, rep_ref.cards)
        # Compatible with certify_component_groups!
        cg = certify_component_groups(D_ref; nloops = 10, seed = 29)
        @test cg.status === :verified

        # Also test refine_partition with confirm_overdetermined = true on twisted cubic
        F_tc = System([x^2 - y, x * y - z, y^2 - x * z], [x, y, z])
        D_tc = nid(F_tc; method = :u_regeneration, seed = 17, certify_overdetermined = false, progress = false)
        ref_od = refine_partition(D_tc; confirm_overdetermined = true, seed = 37)
        @test any(
            r -> r.stage === :overdet_confirmation && all(==(:confirmed_dd), r.verdicts),
            ref_od.decomposition.reports
        )
        @test all(c -> c.equations === :squaring_invariant_dd, evidence_cards(ref_od.decomposition))

        # Workers write the flags of neighboring points at the same time
        H = HomotopyContinuation
        pts = [ComplexF64[cispi(2k / 500), cispi(4k / 500)] for k in 1:500]
        F_dd = H.InterpretedSystem(System([x^500 - 1, y - x^2], [x, y]))
        for _ in 1:20
            r = H.NumericalAlgebraicGeometry._refine_dd_system(F_dd, pts; workers = Threads.nthreads())
            @test r.converged isa Vector{Bool} && all(r.converged)
        end

        # 3. retrack: surgically retrack a path of a :u_regeneration cut stage non-destructively
        D_ug = regenerate(System([x^2 + y^2 - 4, x * y - 1], [x, y]); method = :u_regeneration, seed = 17, progress = false)
        ug_idx = findlast(r -> r.stage === :u_regeneration && haskey(r, :starts), D_ug.reports)
        @test !isnothing(ug_idx)
        # Simulate a collision on path 1 so audit flags it and retrack(D, ug_idx) repairs it
        reps_col = copy(D_ug.reports)
        reps_col[ug_idx] = merge(reps_col[ug_idx], (; collisions = [1], coverage = :partial))
        D_ug_col = NumericalIrreducibleDecomposition(D_ug.system, D_ug.sets, D_ug.components, reps_col, D_ug.seed)
        aud_col = audit(D_ug_col)
        @test aud_col.status === :loss
        @test any(f -> f.kind === :duplicate_collision && f.path_indices == [1], aud_col.findings)
        @test !isempty(aud_col.handles) && !isnothing(first(aud_col.handles).x_start)

        rt = retrack(D_ug_col, ug_idx; certified = true)
        @test rt.retracked == [1]
        @test rt.recovered == [1]
        @test isempty(rt.still_unresolved)
        @test length(rt.new_points) == 1
        @test audit(D_ug_col).status === :loss # non-destructive!
        @test audit(rt.decomposition).status === :clean

        # 4. retry_stage on :containment and :slice stages
        W_circ = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1, seed = 17)
        D_ih = intersect_hypersurface(W_circ, x - 0.5; seed = 19)
        c_idx = findfirst(r -> r.stage === :containment, D_ih.reports)
        @test !isnothing(c_idx)
        # Mark containment as torn to confirm retry_stage(:containment) rechecks and clears it
        reps_torn = copy(D_ih.reports)
        reps_torn[c_idx] = merge(reps_torn[c_idx], (; torn = true))
        D_ih_torn = NumericalIrreducibleDecomposition(D_ih.system, D_ih.sets, D_ih.components, reps_torn, D_ih.seed)
        @test audit(D_ih_torn).status === :contradiction
        rs_c = retry_stage(D_ih_torn, c_idx; action = :recheck_containment, seed = 43)
        @test rs_c.action === :recheck_containment
        @test !rs_c.decomposition.reports[c_idx].torn

        D_sl = witness_superset(System([x^2 + y^2 - 1], [x, y]); seed = 17, progress = false)
        sl_idx = findfirst(r -> r.stage === :slice, D_sl.reports)
        @test !isnothing(sl_idx)
        rs_sl = retry_stage(D_sl, sl_idx; action = :new_slice, seed = 47)
        @test rs_sl.action === :new_slice
    end

    @testset "compare_decompositions across methods, slices, and disagreements" begin
        # 1. Exact agreement between two completely different methods & random slices on example(:mixed)
        F_mix = example(:mixed)
        D1 = nid(F_mix; method = :u_regeneration, seed = 17, progress = false)
        D2 = nid(F_mix; method = :regeneration, seed = 29, progress = false)
        cmp = compare_decompositions(D1, D2; seed = 53)
        @test cmp isa DecompositionComparison
        @test cmp.agree
        @test isempty(cmp.only_in_first)
        @test isempty(cmp.only_in_second)
        @test isempty(cmp.splits_or_merges)
        @test isempty(cmp.inconclusive)
        @test length(cmp.matches) == length(components(D1))
        @test all(m -> m.relation === :exact_match, cmp.matches)
        @test occursin("agree=true", sprint(show, cmp))

        # 2. Missing component detection
        D_miss = NumericalIrreducibleDecomposition(D2.system, D2.sets, D2.components[1:(end - 1)], D2.reports, D2.seed)
        cmp_miss = compare_decompositions(D1, D_miss; seed = 53)
        @test !cmp_miss.agree
        @test length(cmp_miss.only_in_first) == 1
        @test isempty(cmp_miss.only_in_second)

        # 3. Merged vs split component detection across different slices
        @var x y
        F_two = System([(y - x^2) * (y - x^2 - 2)], [x, y])
        D_split = nid(F_two; method = :u_regeneration, seed = 17, progress = false)
        @test length(components(D_split)) == 2
        W_fused = only(nid(F_two; method = :slices, seed = 31, progress = false).sets)
        # Construct a decomposition where the two degree-2 parabolas were mistakenly fused into 1 degree-4 component
        D_fused = NumericalIrreducibleDecomposition(F_two, [W_fused], [W_fused], NamedTuple[], UInt64(31))

        cmp_merged = compare_decompositions(D_split, D_fused; seed = 61)
        @test !cmp_merged.agree
        @test length(cmp_merged.splits_or_merges) == 1
        @test cmp_merged.splits_or_merges[1].relation === :merged_in_second
        @test sort(cmp_merged.splits_or_merges[1].first_indices) == [1, 2]

        cmp_rev = compare_decompositions(D_fused, D_split; seed = 61)
        @test !cmp_rev.agree
        @test length(cmp_rev.splits_or_merges) == 1
        @test cmp_rev.splits_or_merges[1].relation === :split_in_second
        @test sort(cmp_rev.splits_or_merges[1].second_indices) == [1, 2]
    end
end

end # module
