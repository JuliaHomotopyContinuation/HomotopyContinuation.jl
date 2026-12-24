@testset "Local first step on short regeneration segments" begin
    HC = HomotopyContinuation
    X = zeros(ComplexF64, 4, 2)
    w = ones(2)
    step(τ = 4.0) = HC._local_start_step(X, w, τ, 0.05)
    @test step() == 0.05 # no speed estimate
    X[2, 1] = 0.01
    @test step() == 0.5
    @test step(0.1) == 0.05
    X[3, 1] = 0.1
    @test step() == 0.05 # sharp turn
    X[3, 1] = 0.01
    @test step() == 0.25
    X[4, 2] = 1
    @test step() == 0.05 # a flat coordinate can hide a turn
    X[4, 2] = NaN
    @test step() == 0.05

    @var x p
    F = System([x^2 - p], [x], [p])
    E = only(HC._LegTracker(ParameterHomotopy(F, [1.0], [1.5]), 1).workers)
    local_step = track(E.tracker, [1.0], 1.0, 0.99)
    E.tracker.local_start_step = false
    ordinary = track(E.tracker, [1.0], 1.0, 0.99)
    @test is_success(local_step) && is_success(ordinary)
    @test solution(local_step) ≈ solution(ordinary) ≈ [sqrt(1.005)]
    @test local_step.accepted_steps < ordinary.accepted_steps

    # Pass close to the branch point on either side. An unordered comparison
    # of the two roots at the end cannot detect a branch swap.
    for δ in (0.01im, -0.01im, 1e-5im, -1e-5im)
        a, b = 0.05 + δ, -0.05 + δ
        H = ParameterHomotopy(F, [a], [a + 10*(b-a)])
        E = only(HC._LegTracker(H, 1).workers)
        @test E.tracker.local_start_step && E.confirm.local_start_step
        @test !E.segment.local_start_step
        @test !only(HC._LegTracker(H, 1; retracking = true).workers).tracker.local_start_step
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
end
