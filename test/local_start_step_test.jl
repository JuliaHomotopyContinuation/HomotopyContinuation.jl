@testset "Path identity on short regeneration segments" begin
    HC = HomotopyContinuation
    @var x p u
    F = System([x^2 - p], [x], [p])
    E = only(HC.NumericalAlgebraicGeometry._LegTracker(ParameterHomotopy(F, [1.0], [1.5]), 1).workers)
    probe = track(E.tracker, [1.0], 1.0, 0.99)
    @test is_success(probe) && solution(probe) ≈ [sqrt(1.005)]

    # Pass close to the branch point on either side. An unordered comparison
    # of the two roots at the end cannot detect a branch swap.
    for δ in (0.01im, -0.01im, 1.0e-5im, -1.0e-5im)
        a, b = 0.05 + δ, -0.05 + δ
        H = ParameterHomotopy(F, [a], [a + 10 * (b - a)])
        E = only(HC.NumericalAlgebraicGeometry._LegTracker(H, 1).workers)
        for sign in (-1, 1)
            start = [sign * sqrt(a)]
            proof = certify_path(F, start, [a], [b])
            @test proof.certified
            r = track(E.tracker, start, 1.0, 0.9)
            @test is_success(r)
            @test solution(r) ≈ proof.end_box.center
            @test solution(r) ≈ [sign * sqrt(b)]
            back = track(E.tracker, solution(r), 0.9, 1.0)
            @test is_success(back)
            @test solution(back) ≈ start
        end
    end

    # Move the linear cut from u = 11 to u = 21. At the endgame boundary
    # u = 20, the first three derivatives of the turning term vanish.
    # The two continuous branches stay exactly two units apart.
    b = 0.11
    e = 0.015 * b^5
    s(t) = t^5 - b^5
    m(t) = 2 + t / 8 + 0.01 * (t^2 + 0.9t^3)
    branch(t, sign) = ComplexF64[m(t) + sign * (s(t) - im * e) / hypot(s(t), e), t + 20]
    t = u - 20
    f = (s(t)^2 + e^2) * (x - m(t))^2 - (s(t) - im * e)^2
    S = HC.NumericalAlgebraicGeometry._StepSystems(:regeneration, System([f], [x, u]), u - 21)
    K = LinearSubspace(zeros(ComplexF64, 0, 2), ComplexF64[])
    frame = [vec(K.Y); K.u0]
    ℓ = ComplexF64[0, 1, 11]
    H = ParameterHomotopy(HC.NumericalAlgebraicGeometry._on_slice(S, 2), [frame; 1; 0; ℓ], [frame; 0; 1; ℓ])
    starts = [branch(-9.0, sign) for sign in (-1, 1)]
    target = [branch(1.0, sign) for sign in (-1, 1)]
    for batch_size in (1, 2)
        opts = (; batch_size, checkpoints = nothing, checkpoint_revision = 1)
        info = (; stage = :regeneration, dimension = 0, leg = 1)
        ends, ok = HC.NumericalAlgebraicGeometry.track_leg!(
            NamedTuple[], HC.NumericalAlgebraicGeometry._LegTracker(H, 1), starts, opts;
            info, key = nothing, to_start = (_, x) -> K.Y' * (x - K.u0),
            to_ambient = (_, v) -> K.Y * v + K.u0
        )
        @test ok && length(ends) == 2
        @test all(isapprox.(ends, target))
    end
end
