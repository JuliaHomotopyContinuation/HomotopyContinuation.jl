using HomotopyContinuation: polyhedral_start_system
@testset "MixedSubdivisions v2" begin
    PH = HomotopyContinuation.PolyhedralHomotopy
    MS = PH.MixedSubdivisions
    @test pkgversion(MS).major == 2
    # A high interior term has no effect on the subdivision. Its height
    # exceeds Int32. Check the full path from refinement to toric gaps.
    A = [Int32[0 4 0 1; 0 0 4 1], Int32[0 3 0 1; 0 0 3 1]]
    w = [Int64[0,0,0,2^40], Int64[0,0,0,2^42]]
    for threaded in (false, true)
        cells, heights = MS.fine_refinement(A, w; rng = Random.Xoshiro(17), threads = threaded)
        @test heights isa Vector{Vector{Int64}}
        @test maximum(maximum, heights) > typemax(Int32)
        @test sum(MS.volume, cells) == 12
        balanced, lower = MS.fine_refinement(A, w; rng = Random.Xoshiro(17), threads = threaded, balance = true)
        @test sort(getfield.(cells, :indices)) == sort(getfield.(balanced, :indices))
        @test maximum(maximum, lower) < maximum(maximum, heights)
        for (cs, h) in ((cells, heights), (balanced, lower)), cell in cs
            V = Matrix{Int32}(undef, 2, 2)
            for i in 1:2
                a, b = cell.indices[i]
                V[i,:] = A[i][:,a] - A[i][:,b]
            end
            L, U = PH.column_hnf(V)
            offsets = Int32[1,5,9]
            gaps = PH.exact_cell_exponents(A, h, cell, L, U, offsets)
            @test gaps == PH._exact_cell_exponents_typed(BigInt, A, h, cell, L, U, offsets)
            @test minimum(filter(>(0), first(gaps))) == 1.0
        end
    end
    @var x y
    F = System([x^2 + y - 2, x + y^2 - 2], [x,y])
    @test mixed_volume(F; workers = 2) == 4
    for G in (F, System([x^2 + 2.0^-30*y - 2, x + y^2 - 2], [x,y]))
        for balance in (true, false)
            rng = Random.Xoshiro(24)
            ref = copy(Random.default_rng())
            _, singles = polyhedral_start_system(G; rng, balance, workers = 1)
            @test rand(copy(Random.default_rng())) == rand(ref)
            _, threaded = polyhedral_start_system(G; rng = Random.Xoshiro(24), balance, workers = 2)
            @test length(singles) == length(threaded) == 4
            @test collect(singles) == collect(threaded)
        end
    end
    @test_throws ArgumentError polyhedral_start_system(F; seed = 1, rng = Random.Xoshiro(1))
    opts = (; seed = 17, workers = 2, balance = true, start_system = :polyhedral)
    for R in (solve(F; opts...), solve(Solver(F; opts...)))
        @test nsolutions(R) == 4
        @test ndistinct_certified(R.certification) == 4
        @test all(q -> norm(F(q), Inf) < 1e-8, solutions(R))
    end
end

@testset "PolyhedralHomotopy submodule boundary" begin
    PH = HomotopyContinuation.PolyhedralHomotopy
    @test parentmodule(PH) === PH
    @test !isdefined(HomotopyContinuation, :MixedSubdivisions)
    @test HomotopyContinuation.mixed_volume === PH.MixedSubdivisions.mixed_volume
    @test parentmodule(HomotopyContinuation.ToricHomotopy) === PH
    @test parentmodule(HomotopyContinuation.ToricStartPoint) === PH
    @test parentmodule(HomotopyContinuation.PolyhedralStartSolutionsIterator) === PH
    @test HomotopyContinuation.PolyhedralTracker === HomotopyContinuation.Solver{HomotopyContinuation.ToricHomotopy}
    @test parentmodule(HomotopyContinuation.polyhedral_start_system) === PH
    @var x y
    F = System([x^2 + y - 2, x + y^2 - 2], [x, y])
    H, _ = polyhedral_start_system(F; seed = 3)
    @test HomotopyContinuation.HomotopyContinuationCore.solver_homotopy(H) isa HomotopyContinuation.HomotopyContinuationCore.OpaqueHomotopy
    @test HomotopyContinuation.HomotopyContinuationCore.unwrap_homotopy(HomotopyContinuation.HomotopyContinuationCore.solver_homotopy(H)) === H
    @test HomotopyContinuation.HomotopyContinuationCore._has_reuse_homotopy_eval(H)
    # SIMD batch kernels on ToricHomotopy must allocate 0 bytes after init.
    let W = HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace(H, Val(8))
        @test typeof(W) === HomotopyContinuation.HomotopyContinuationCore.BatchWorkspace{8}
        @test W.homotopy isa HomotopyContinuation.HomotopyContinuationCore.OpaqueHomotopy
        HomotopyContinuation.HomotopyContinuationCore.init_batch_homotopy!(W, H)
        for w = 1:8
            W.slots[w].path_idx = min(w, length(H.cell_of_path))
            W.batch_ids[w] = w
            W.r_buf[w] = 0.5
        end
        function _toric_batch_allocs(W, H_arg)
            HomotopyContinuation.HomotopyContinuationCore.pack_batch_homotopy!(W, H_arg, 1.0, 0.0, false, true)
            HomotopyContinuation.HomotopyContinuationCore.batch_eval_and_jac!(W, H_arg)
            HomotopyContinuation.HomotopyContinuationCore.batch_taylor!(W, H_arg, Val(3), W.tx3; incremental = true)
            (
                @allocated(HomotopyContinuation.HomotopyContinuationCore.pack_batch_homotopy!(W, H_arg, 1.0, 0.0, false, true)),
                @allocated(HomotopyContinuation.HomotopyContinuationCore.batch_eval_and_jac!(W, H_arg)),
                @allocated(HomotopyContinuation.HomotopyContinuationCore.batch_taylor!(W, H_arg, Val(3), W.tx3; incremental = true)),
            )
        end
        @test _toric_batch_allocs(W, H) == (0, 0, 0)
        @test _toric_batch_allocs(W, W.homotopy) == (0, 0, 0)
    end
    S, _ = polyhedral(F; seed = 3)
    @test S isa PolyhedralTracker
    mods = (HomotopyContinuation, HomotopyContinuation.ModelKit, PH)
    internal_ambs = [(m1, m2) for (m1, m2) in Test.detect_ambiguities(mods...)
                     if m1.module in mods && m2.module in mods]
    @test isempty(internal_ambs)
end
