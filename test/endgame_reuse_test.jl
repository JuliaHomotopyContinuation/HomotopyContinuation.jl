@testset "Reuse the boundary Jacobian on the regular finish" begin
    HC = HomotopyContinuation
    @var x p
    F = System([x^2 - p], [x], [p])
    H = ParameterHomotopy(F, [1.0], [4.0])
    starts = [ComplexF64[1], ComplexF64[-1]]
    E = Endgame(H, starts; certify_level = :full)
    B = track(E.tracker, first(starts); to = E.options.boundary)
    @test is_success(B)
    handoff = HC.HomotopyContinuationCore._boundary_start!(E, B)
    @test handoff isa HC.HomotopyContinuationCore._BoundaryStart
    # Pause before the first trial. The predictor, weights and correction for
    # the initial branch test must match a fresh start on the shorter chord.
    st = HC.HomotopyContinuationCore.drive_line(E.confirm, handoff.state, 0, true)
    fresh = Endgame(H, starts; certify_level = :full)
    HC.set_segment!(fresh.confirm.seg, fresh.homotopy, fresh.options.boundary, 0.0)
    ref = HC.HomotopyContinuationCore.track_line(fresh.confirm, B.x, 0, true)
    @test st.factorizations == 0 && ref.factorizations == 1
    @test st.solves == ref.solves
    @test isequal(E.confirm.tx.data, fresh.confirm.tx.data)
    @test isequal(E.confirm.Δx, fresh.confirm.Δx)
    @test isequal(E.confirm.w, fresh.confirm.w)
    @test E.confirm.τ[] == fresh.confirm.τ[]
    @test st.x !== B.x

    # The next path must not use a previous root, a stale Jacobian or a
    # factorization at a different Newton iterate.
    old = copy(B.x)
    B.x[1] = nextfloat(real(B.x[1]))
    @test HC.HomotopyContinuationCore._boundary_start!(E, B) === :compute
    B.x .= old
    E.tracker.LU.split.nonsingular[] = false
    @test HC.HomotopyContinuationCore._boundary_start!(E, B) === :compute
    C = track(E.tracker, last(starts); to = E.options.boundary)
    @test HC.HomotopyContinuationCore._boundary_start!(E, B) === :compute
    @test HC.HomotopyContinuationCore._boundary_start!(E, C) isa HC.HomotopyContinuationCore._BoundaryStart
    no_polish = Endgame(H, starts; options = TrackerOptions(final_newton = 0))
    D = track(no_polish.tracker, first(starts); to = no_polish.options.boundary)
    @test HC.HomotopyContinuationCore._boundary_start!(no_polish, D) === :compute

    # Compare each labelled branch near a turn. A set comparison alone can
    # miss a swap. Keep the results across successive uses of the same worker.
    for δ in (1e-4im, -1e-4im)
        a, b = 0.95 + δ, -0.05 + δ
        h = ParameterHomotopy(F, [a], [b])
        seeds = [ComplexF64[s * sqrt(a)] for s in (1, -1)]
        warm = Endgame(h, seeds; certify_level = :full)
        cold = Endgame(h, seeds; certify_level = :full)
        results = [track_endgame(warm, s) for s in seeds]
        for ((path, y), sign) in zip(results, (1, -1))
            z = endgame(cold, path.x)
            @test is_success(path) && y.kind === :regular
            @test y.x ≈ [sign * sqrt(b)]
            @test all(k -> isequal(getfield(y, k), getfield(z, k)), fieldnames(EndgameResult))
        end
        @test is_certified(warm.last_cert)
    end
    # A pause can lead to the singular branch of the endgame.
    singular = Endgame(ParameterHomotopy(F, [1.0], [0.0]), starts;
        endgame = EndgameOptions(finish_budget = 1))
    path, y = track_endgame(singular, first(starts))
    z = endgame(singular, path.x)
    @test y.kind === z.kind === :singular
    @test y.winding == z.winding == 2
    @test y.steps == z.steps
    @test isequal(y.x, z.x)
end
