@testset "SIMD linear algebra and determinant guards" begin
    HC = HomotopyContinuation
    MK = HC.ModelKit
    rng = Random.Xoshiro(571)

    function check_lanes(factors, scalar, matrices)
        W = length(matrices)
        V = MK.ComplexVec{W}
        pack(f) = V(ntuple(w -> real(f(w)), W), ntuple(w -> imag(f(w)), W))
        m, n = size(first(matrices))
        A = [pack(w -> matrices[w][i, j]) for i = 1:m, j = 1:n]
        xs = [randn(rng, ComplexF64, n) for _ = 1:W]
        bs = [matrices[w] * xs[w] for w = 1:W]
        B = [pack(w -> bs[w][i]) for i = 1:m]
        X = Vector{V}(undef, n)
        F = HC.HomotopyContinuationCore.BatchSolverLU(factors)
        @test F isa HC.HomotopyContinuationCore.BatchSolverLU{W}
        HC.HomotopyContinuationCore.batch_factorize!(F, A)
        @test all(F.nonsingular)
        HC.HomotopyContinuationCore.batch_ldiv!(X, F, B)
        dest = HC.HomotopyContinuationCore.SolverLU(scalar)
        # Lane order and slot order differ, including for QR projections.
        ids = collect(W:-1:1)
        slots = [HC.HomotopyContinuationCore.BatchSlot(m, n, deepcopy(scalar)) for _ = 1:W]
        HC.HomotopyContinuationCore._batch_det_init!(slots, ids, F, W)
        for w = 1:W
            @test MK.lane.(X, w) ≈ xs[w]
            @test HC.HomotopyContinuationCore.try_extract_lane!(dest, F, w)
            @test ldiv!(similar(xs[w]), dest, bs[w]) ≈ xs[w]
            if m > n
                state = slots[ids[w]].st
                HC.HomotopyContinuationCore._qr_maybe_reanchor!(state, F, w)
                p = state.history
                proj = p.qr_proj
                P = ComplexF64.(proj.Qr, proj.Qi) * Diagonal(proj.rs)
                curr = ComplexF64(p.det_curr_r, p.det_curr_i) * ldexp(1.0, p.det_curr_e)
                @test p.det_has_curr && curr ≈ det(P * matrices[w])
            end
        end
        m == n || return
        # Include the sign of each lane's row permutations.
        HC.HomotopyContinuationCore._batch_det_newton!(slots, ids, F, W, HC.HomotopyContinuationCore._REGULAR_DEFAULT)
        for w = 1:W
            state = slots[ids[w]].st
            p = state.history
            ok, re, im, _, e = HC.HomotopyContinuationCore._det_raw(F, w)
            trial = ComplexF64(p.det_trial_r, p.det_trial_i) * ldexp(1.0, p.det_trial_e)
            @test ok && p.det_trial_ok && trial ≈ ComplexF64(re, im) * ldexp(1.0, e)
            HC.HomotopyContinuationCore._det_sync_handoff_sign!(state, F, HC.HomotopyContinuationCore.SolverLU(HC.SplitLU(n)))
            if F.tag == HC.HomotopyContinuationCore.BLU_CONST_ROW
                @test !p.det_has_curr
            else
                curr = ComplexF64(p.det_curr_r, p.det_curr_i) * ldexp(1.0, p.det_curr_e)
                @test p.det_has_curr && curr ≈ det(matrices[w])
            end
        end
    end

    groups = [(1, 2, 3, 1, 2), (4, 5, 6, 3, 4)]
    schur = (groups, [5, 6])
    block = (; blocks = [([1, 2, 3], [1, 2]), ([4, 5, 6], [3, 4])],
        global_rows = Int[], globals = [5, 6])
    band = (; kl = 1, ku = 1, rperm = [2, 1, 3, 4, 5, 6], cperm = collect(1:6))
    rows = [i <= 4 ? [1:i; 5; 6] : collect(1:6) for i = 1:6]
    tri = HC.LA._build_tri_schur_spec(rows, 6, collect(1:4), collect(1:4))
    @var x[1:16]
    C = InterpretedSystem(System([x[1:8] .+ x[9:16]; x[9:16].^2 .+ x[1:8]], x))
    cr = HC.LA._detect_const_row_schur(C, 16)
    @testset "Width $W" for W in (2, 4, 8)
        @test length(HC.HomotopyContinuationCore.BatchSolverLU(Val(:slot), Val(W)).nonsingular) == W
        # Force scaled determinant arithmetic. Swapping the last lane's rows
        # must trip the sign guard for that lane only.
        V = MK.ComplexVec{W}
        F = HC.HomotopyContinuationCore.BatchSolverLU(HC.HomotopyContinuationCore.BatchSplitLU{W}(2))
        A = [V(0x1p260) V(0); V(0) V(1)]
        ids = collect(1:W)
        slots = [HC.HomotopyContinuationCore.BatchSlot(2, HC.SplitLU(2)) for _ = ids]
        HC.HomotopyContinuationCore.batch_factorize!(F, A)
        HC.HomotopyContinuationCore._batch_det_newton!(slots, ids, F, W, HC.HomotopyContinuationCore._REGULAR_DEFAULT)
        for slot in slots
            slot.iters = 1
        end
        last_lane = V(ntuple(i -> Float64(i == W), W), zero(V).i)
        keep = one(V) - last_lane
        HC.HomotopyContinuationCore.batch_factorize!(F, [A[1, 1] * keep last_lane; A[1, 1] * last_lane keep])
        hard, _ = HC.HomotopyContinuationCore._batch_det_newton!(slots, ids, F, W, HC.HomotopyContinuationCore._REGULAR_DEFAULT)
        @test hard == UInt8(1) << (W - 1)

        check_lanes(HC.HomotopyContinuationCore.BatchSplitLU{W}(12), HC.SplitLU(12),
            [randn(rng, ComplexF64, 12, 12) for _ = 1:W])
        check_lanes(HC.HomotopyContinuationCore.BatchQR{W}(12, 9), HC.HomotopyContinuationCore.SplitQR(12, 9),
            [randn(rng, ComplexF64, 12, 9) for _ = 1:W])
        As = [randn(rng, ComplexF64, 6, 6) for _ = 1:W]
        for A in As
            A[1:3, 3:4] .= 0
            A[4:6, 1:2] .= 0
        end
        check_lanes(HC.HomotopyContinuationCore.BatchSchurLU{W}(schur), HC.HomotopyContinuationCore.SchurLU(schur), As)
        check_lanes(HC.HomotopyContinuationCore.BatchBlockSchurLU{W}(block, 6), HC.HomotopyContinuationCore.BlockSchurLU(block, 6), As)
        check_lanes(HC.HomotopyContinuationCore.BatchBandedLU{W}(band, 6), HC.HomotopyContinuationCore.BandedLU(band, 6),
            [triu(tril(randn(rng, ComplexF64, 6, 6), 1), -1)[band.rperm, :] for _ = 1:W])
        check_lanes(HC.HomotopyContinuationCore.BatchTriSchurLU{W}(tri), HC.HomotopyContinuationCore.TriSchurLU(tri),
            [[j in rows[i] ? randn(rng, ComplexF64) : 0im for i = 1:6, j = 1:6] for _ = 1:W])
        check_lanes(HC.HomotopyContinuationCore.BatchConstRowSchurLU{W}(cr), HC.HomotopyContinuationCore.ConstRowSchurLU(cr),
            [[I(8) I(8); I(8) Diagonal(randn(rng, ComplexF64, 8))] for _ = 1:W])
    end
end
