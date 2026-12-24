module NAGPhase4Tests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, LinearAlgebra, Random
include(joinpath(@__DIR__, "fixtures", "nag", "examples.jl"))

@testset "Phase 4: Budgeted cross-checks, automatic repair loop, and verification profiles" begin
    @var x y z
    F_two = System([(y - x^2) * (y - x^2 - 2)], [x, y])
    F_tc = System([x^2 - y, x * y - z, y^2 - x * z], [x, y, z])
    F_cd = System([(x^2 + y^2 - 1) * (x - 3), (x^2 + y^2 - 1) * (y^2 - 4)], [x, y])

    @testset "cross_check verifiers and provenance upgrades" begin
        # 1. Invalid check name rejected
        D_circ = nid(System([x^2 + y^2 - 1], [x, y]), TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        @test_throws ArgumentError cross_check(D_circ; checks = (:nonexistent,))

        # 2. :overdetermined_dd on overdetermined twisted cubic vs square circle
        D_tc = nid(F_tc, TotalDegree(); method = :u_regeneration, seed = 17, certify_overdetermined = false, progress = false)
        xc_od = cross_check(D_tc; checks = (:overdetermined_dd,), seed = 23)
        @test xc_od.passed
        @test length(xc_od.results) == 1
        @test xc_od.results[1].kind === :overdetermined_dd
        @test xc_od.results[1].severity === :ok
        cards_tc = evidence_cards(xc_od.decomposition)
        @test length(cards_tc) == 1
        @test :overdetermined_dd in cards_tc[1].cross_checks
        @test cards_tc[1].evidence_level === :cross_verified

        xc_sq = cross_check(D_circ; checks = (:overdetermined_dd,), seed = 23)
        @test xc_sq.passed
        @test xc_sq.results[1].severity === :ok

        # 3. :degree_slice on mixed-dimensional system (dim 2 + dim 1 + dim 0 on example(:mixed) and dim 1 + dim 0 on F_cd)
        D_cd = nid(F_cd, TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        xc_ds = cross_check(D_cd; checks = (:degree_slice,), seed = 29)
        @test xc_ds.passed
        @test xc_ds.extra_paths > 0
        @test all(r -> r.passed && r.severity === :ok, xc_ds.results)
        @test all(c -> :degree_slice in c.cross_checks, evidence_cards(xc_ds.decomposition))
        @test !any(f -> f.kind === :cross_check_failed, audit(xc_ds.decomposition).findings)

        xc_ds_circ = cross_check(D_circ; checks = (:degree_slice,), seed = 29)
        @test xc_ds_circ.passed
        @test audit(xc_ds_circ.decomposition).status === :clean

        # Adversarial :degree_slice catches a bogus component partition across two parabolas
        D_two = nid(F_two, TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        W_two = only(D_two.sets)
        @test degree(W_two) == 4
        # Build a deliberately scrambled partition pairing 1 point from each parabola
        part_rep = findlast(r -> r.stage === :partition, D_two.reports)
        good_groups = D_two.reports[part_rep].result.components
        @test length(good_groups) == 2 && length(good_groups[1]) == 2 && length(good_groups[2]) == 2
        bad_groups = [[good_groups[1][1], good_groups[2][1]], [good_groups[1][2], good_groups[2][2]]]
        bad_info = merge(D_two.reports[part_rep].result, (; components = bad_groups, verified = [true, true]))
        bad_reps = copy(D_two.reports)
        bad_reps[part_rep] = merge(bad_reps[part_rep], (; result = bad_info))
        D_scrambled = NumericalDecomposition(D_two.system, D_two.sets, D_two.components, bad_reps, D_two.seed)
        xc_bad = cross_check(D_scrambled; checks = (:degree_slice,), seed = 31)
        @test !xc_bad.passed
        @test xc_bad.results[1].severity === :contradiction
        @test audit(xc_bad.decomposition).status === :contradiction

        # 4. :component_groups (verified on smooth hypersurface, honestly skipped when unsupported)
        xc_cg = cross_check(D_two; checks = (:component_groups,), nloops = 10, seed = 37)
        @test xc_cg.passed
        @test xc_cg.results[1].passed && xc_cg.results[1].severity === :ok
        @test all(c -> :component_groups in c.cross_checks, evidence_cards(xc_cg.decomposition))

        # 5. :fresh_slice_count (budget skip + clean pass + missed-component contradiction)
        xc_skip = cross_check(D_two; checks = (:fresh_slice_count,), max_slice_paths = 1, seed = 41)
        @test xc_skip.passed # skipped checks do not falsely fail
        @test all(r -> r.severity === :skipped && r.extra_paths == 0, xc_skip.results)

        xc_fsc = cross_check(D_two; checks = (:fresh_slice_count,), max_slice_paths = 64, seed = 41)
        @test xc_fsc.passed
        @test any(r -> r.dimension == 1 && r.passed, xc_fsc.results)

        # Build internally-clean decomposition missing one of the two parabolas!
        C_one = components(D_two)[1]
        D_missing_one = decompose(C_one; seed = 17)
        @test audit(D_missing_one).status === :clean # invisible to internal audits!
        xc_miss = cross_check(D_missing_one; checks = (:fresh_slice_count,), max_slice_paths = 64, seed = 43)
        @test !xc_miss.passed
        fsc_d1 = only(filter(r -> r.dimension == 1, xc_miss.results))
        @test fsc_d1.severity === :contradiction
        @test length(fsc_d1.details.missed_points) == 2

        # 6. :alternate_method on example(:mixed)
        D_mix = nid(example(:mixed), TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        xc_alt = cross_check(D_mix; checks = (:alternate_method,), seed = 47)
        @test xc_alt.passed
        @test length(xc_alt.results) == 1
        @test xc_alt.results[1].details.alt_method === :regeneration
        @test xc_alt.results[1].details.comparison.agree
        @test all(
            c -> :alternate_method in c.cross_checks &&
                c.evidence_level in (:cross_verified, :certified_global),
            evidence_cards(xc_alt.decomposition)
        )
        @test occursin("CrossCheckResult(", sprint(show, xc_alt.results[1]))
    end

    @testset "repair_decomposition automatic surgical repair loop" begin
        # 1. Incomplete witness set + unverified partition -> auto-repaired to :clean
        W_full = witness_set(F_two, TotalDegree(); dim = 1, seed = 17)
        W_inc = witness_set(F_two, W_full.slice, W_full.points[1:3])
        D_inc = decompose(W_inc; seed = 17, max_loops_no_progress = 0, retry = false, recover = false)
        rep_inc = repair_decomposition(D_inc; max_rounds = 3, seed = 53)
        @test rep_inc isa RepairReport
        @test rep_inc.initial_status === :needs_resolution
        @test rep_inc.final_status === :clean
        @test degree(only(rep_inc.decomposition.sets)) == 4
        @test sort(degree.(components(rep_inc.decomposition))) == [2, 2]
        @test degree(only(D_inc.sets)) == 3 # non-destructive!
        @test occursin("RepairReport(", sprint(show, rep_inc))

        # 2. Collision loss on :u_regeneration -> auto-repaired via retrack
        D_ug = regenerate(System([x^2 + y^2 - 4, x * y - 1], [x, y]); method = :u_regeneration, seed = 17, progress = false)
        ug_idx = findlast(r -> r.stage === :u_regeneration && haskey(r, :starts), D_ug.reports)
        reps_col = copy(D_ug.reports)
        reps_col[ug_idx] = merge(reps_col[ug_idx], (; collisions = [1], coverage = :partial))
        D_col = NumericalDecomposition(D_ug.system, D_ug.sets, D_ug.components, reps_col, D_ug.seed)
        rep_col = repair_decomposition(D_col; max_rounds = 2, seed = 59)
        @test rep_col.initial_status === :loss
        @test rep_col.final_status === :clean
        @test any(s -> s.verb === :retrack && s.improved, rep_col.steps)

        # 3. Unresolved high-codimension singular cluster (dim(L) = 7) -> auto-repaired via resolve_singular (LVZ!)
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
        W_c7, rep_c7 = NumericalAlgebraicGeometry._direct_slice(
            F_c7, F_c7, L_c7, Random.Xoshiro(17);
            alg = TotalDegree(), seed = 17, workers = 1, checkpoints = nothing,
            checkpoint_revision = 1, max_paths = 100, batch_size = 64
        )
        D_c7 = NumericalDecomposition(
            F_c7, isempty(W_c7.points) ? WitnessSet[] : [W_c7],
            WitnessSet[], NamedTuple[rep_c7], UInt64(17)
        )
        rep_sing = repair_decomposition(D_c7; max_rounds = 2, seed = 61)
        @test rep_sing.initial_status === :needs_resolution
        @test rep_sing.final_status === :clean
        @test any(s -> s.verb === :resolve_singular && s.improved, rep_sing.steps)

        # 4. Torn containment contradiction -> auto-repaired via retry_stage
        W_circ = witness_set(System([x^2 + y^2 - 1], [x, y]), TotalDegree(); dim = 1, seed = 17)
        D_ih = intersect_hypersurface(W_circ, x - 0.5; seed = 19)
        c_idx = findfirst(r -> r.stage === :containment, D_ih.reports)
        reps_torn = copy(D_ih.reports)
        reps_torn[c_idx] = merge(reps_torn[c_idx], (; torn = true))
        D_torn = NumericalDecomposition(D_ih.system, D_ih.sets, D_ih.components, reps_torn, D_ih.seed)
        rep_torn = repair_decomposition(D_torn; max_rounds = 2, seed = 67)
        @test rep_torn.initial_status === :contradiction
        @test rep_torn.final_status === :clean
        @test any(s -> s.verb === :retry_stage && s.improved, rep_torn.steps)
    end

    @testset "verify_decomposition profiles and end-to-end self-healing" begin
        D_two = nid(F_two, TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        @test_throws ArgumentError verify_decomposition(D_two; level = :bogus)

        # 1. Clean decomposition across :standard, :thorough, and :paranoid
        for lvl in (:standard, :thorough, :paranoid)
            vr = verify_decomposition(D_two; level = lvl, seed = 71)
            @test vr isa VerificationReport
            @test vr.level === lvl
            @test vr.status === :verified
            @test vr.audit.status === :clean
            @test vr.evidence_level in (:cross_verified, :certified_global)
            txt = sprint(show, MIME("text/plain"), vr)
            @test occursin("VerificationReport(", txt)
            @test occursin("Cross-checks:", txt)
        end

        # 2. Self-heal a SILENTLY missed component (audit == :clean before verify_decomposition!)
        C_one = components(D_two)[1]
        D_missing = decompose(C_one; seed = 17)
        @test audit(D_missing).status === :clean
        @test length(components(D_missing)) == 1

        # Under :thorough, :fresh_slice_count spots the missing parabola and self-heals!
        vr_th = verify_decomposition(D_missing; level = :thorough, max_slice_paths = 64, seed = 73)
        @test vr_th.status === :repaired_and_verified
        @test vr_th.audit.status === :clean
        @test sort(degree.(components(vr_th.decomposition))) == [2, 2]
        @test vr_th.evidence_level === :cross_verified
        @test any(s -> s.verb === :adopt_fresh_slice && s.improved, vr_th.repairs)

        # Under :paranoid, :alternate_method spots the missing parabola via compare_decompositions and self-heals!
        vr_pa = verify_decomposition(D_missing; level = :paranoid, seed = 79)
        @test vr_pa.status === :repaired_and_verified
        @test vr_pa.audit.status === :clean
        @test sort(degree.(components(vr_pa.decomposition))) == [2, 2]
        @test vr_pa.evidence_level === :cross_verified
        @test any(s -> s.verb === :adopt_alt_component && s.improved, vr_pa.repairs)

        # 3. Self-heal an ENTIRE MISSED DIMENSION under :paranoid
        D_cd_full = nid(F_cd, TotalDegree(); method = :u_regeneration, seed = 17, progress = false)
        @test length(components(D_cd_full, 1)) == 1 && length(components(D_cd_full, 0)) == 2
        # Drop dim 0 completely!
        W_cd1 = only(filter(W -> dim(W) == 1, D_cd_full.sets))
        D_no_dim0 = decompose(W_cd1; seed = 17)
        @test isempty(components(D_no_dim0, 0))
        vr_dim0 = verify_decomposition(D_no_dim0; level = :paranoid, seed = 83)
        @test vr_dim0.status === :repaired_and_verified
        @test length(components(vr_dim0.decomposition, 1)) == 1
        @test length(components(vr_dim0.decomposition, 0)) == 2
        @test vr_dim0.audit.status === :clean

        # 4. Self-heal a FUSED component (two degree-2 parabolas mistakenly grouped as 1 degree-4 component)
        W_fused = only(nid(F_two, TotalDegree(); method = :slices, seed = 31, progress = false).sets)
        D_fused = NumericalDecomposition(F_two, [W_fused], [W_fused], NamedTuple[], UInt64(31))
        vr_fused = verify_decomposition(D_fused; level = :paranoid, seed = 89)
        @test vr_fused.status === :repaired_and_verified
        @test sort(degree.(components(vr_fused.decomposition))) == [2, 2]
        @test vr_fused.audit.status === :clean

        # 5. nid(...; verify = :standard | :thorough | :paranoid) integration
        @test_throws ArgumentError nid(F_two, TotalDegree(); verify = :invalid_level, progress = false)
        D_nid_th = nid(F_cd, TotalDegree(); method = :u_regeneration, verify = :thorough, seed = 17, progress = false)
        @test audit(D_nid_th).status === :clean
        @test length(components(D_nid_th)) == 3
        @test all(c -> c.evidence_level in (:cross_verified, :certified_global), evidence_cards(D_nid_th))

        D_nid_pa = nid(F_two, TotalDegree(); method = :u_regeneration, verify = :paranoid, seed = 19, progress = false)
        @test audit(D_nid_pa).status === :clean
        @test sort(degree.(components(D_nid_pa))) == [2, 2]
        @test all(c -> :alternate_method in c.cross_checks, evidence_cards(D_nid_pa))
    end
end

end # module
