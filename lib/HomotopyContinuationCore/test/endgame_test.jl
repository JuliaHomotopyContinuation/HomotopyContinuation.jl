# Endgame test set: total-degree homotopies of small systems with known endpoint structure
# (v2 test/endgame_test.jl, Griewank–Osborne, Dayton–Zeng multiplicity suite, and
# constructed controls), written as parameter homotopies
#   eqᵢ = aᵢ fᵢ(x) + bᵢ (xᵢ^dᵢ - 1),  (a, b): (0, γ) → (1, 0),
# starts = roots of unity. Expected counts: regular, singular endpoints (and their winding
# numbers), at infinity.

function td_homotopy(xs, f, degs; seed = 1234)
    n = length(xs)
    @var a[1:n] b[1:n]
    G = System([a[i] * f[i] + b[i] * (xs[i]^degs[i] - 1) for i in 1:n], xs, [a; b])
    γ = cis.(2π .* rand(MersenneTwister(seed), n))
    H = ParameterHomotopy(InterpretedSystem(G), ComplexF64[zeros(n); γ], ComplexF64[ones(n); zeros(n)])
    roots = [cis.(2π .* (0:(d - 1)) ./ d) for d in degs]
    return (H, vec([collect(ComplexF64, s) for s in Iterators.product(roots...)]))
end

function run_endgame(xs, f, degs; scale = nothing, kw...)
    H, starts = td_homotopy(xs, f, degs)
    if scale !== nothing
        # the same homotopy in the units x = D u: starts u = x ./ D
        G = H.F.system
        u = [Variable(Symbol(:u, i)) for i in eachindex(xs)]
        Gu = System(subs(expressions(G), xs => scale .* u), u, parameters(G))
        H = ParameterHomotopy(InterpretedSystem(Gu), H.p, H.q)
        starts = [s ./ scale for s in starts]
    end
    E = Endgame(H, starts; endgame = EndgameOptions(; kw...))
    rs = [last(track_endgame(E, s)) for s in starts]
    return rs
end
nkind(rs, k) = count(r -> r !== nothing && r.kind === k, rs)
counts(rs) = (
    nkind(rs, :regular), nkind(rs, :singular), nkind(rs, :at_infinity),
    count(r -> r === nothing || r.kind === :failed, rs),
)
windings(rs) = sort([r.winding for r in rs if r !== nothing && r.kind === :singular])

@testset "endgame" begin
    @var x y z
    @testset "(x - 10)^$d" for d in (2, 6)
        rs = run_endgame([x], [(x - 10)^d], [d])
        @test counts(rs) == (0, d, 0, 0)
        @test windings(rs) == fill(d, d)
        @test all(r -> abs(r.x[1] - 10) < 1.0e-9, rs)
    end
    @testset "Hyperbolic 6,6" begin
        f = [0.75x^4 + 1.5x^2 - 2.5x^2 * z^2 + 0.75 - 2.5z^2 + 0.75z^4, 10x^2 * z + 10z - 6z^3]
        rs = run_endgame([x, z], f, [4, 3])
        @test counts(rs) == (0, 12, 0, 0)
        @test windings(rs) == fill(3, 12)
        @test all(r -> norm(r.x - [im, 0]) < 1.0e-9 || norm(r.x - [-im, 0]) < 1.0e-9, rs)
    end
    @testset "Singular 1" begin
        f = [x^2 + 2y^2 + 2im * y, (18 + 3im) * x * y + 7im * y^2 - (3 - 18im) * x - 14y - 7im]
        rs = run_endgame([x, y], f, [2, 2])
        @test counts(rs) == (1, 3, 0, 0)
        @test windings(rs) == [3, 3, 3]
    end
    @testset "Griewank–Osborne" begin
        rs = run_endgame([x, y], [29 // 16 * x^3 - 2x * y, x^2 - y], [3, 2])
        @test counts(rs) == (0, 3, 3, 0)
        @test windings(rs) == [3, 3, 3]
        @test all(r -> r.kind !== :singular || norm(r.x) < 1.0e-10, rs)
    end
    @testset "x³ = y² = 0" begin
        rs = run_endgame([x, y], [x^3, y^2], [3, 2])
        @test counts(rs) == (0, 6, 0, 0)
        @test windings(rs) == fill(6, 6)
    end
    @testset "two paths at infinity" begin
        # v2 "Beyond Polyhedral Homotopy Example": equal quadratic parts
        f = [2.3x^2 + 1.2y^2 + 3x - 2y + 3, 2.3x^2 + 1.2y^2 + 5x + 2y - 5]
        @test counts(run_endgame([x, y], f, [2, 2])) == (2, 0, 2, 0)
        # quadratic parts 1e-8 apart: the two large roots (|x| ≈ 1e8) are finite
        g = [2.3x^2 + 1.2y^2 + 3x - 2y + 3, 2.3 * (1 + 1.0e-8) * x^2 + 1.2y^2 + 5x + 2y - 5]
        @test counts(run_endgame([x, y], g, [2, 2])) == (4, 0, 0, 0)
    end
    @testset "units" begin
        # x = D u with D from 1e-6 to 1e6: the same verdicts. The two large roots of g
        # (|x| ≈ 1e8, finite) are at |u| ≈ 1e14 for D = 1e-6, and at |u| ≈ 1e2 relative to
        # the starts' scale; the infinity test compares |uᵢ| / σᵢ, not |uᵢ|.
        g = [2.3x^2 + 1.2y^2 + 3x - 2y + 3, 2.3 * (1 + 1.0e-8) * x^2 + 1.2y^2 + 5x + 2y - 5]
        for D in ([1.0e-6, 1.0e-6], [1.0e6, 1.0e-6])
            @test counts(run_endgame([x, y], g, [2, 2]; scale = D)) == (4, 0, 0, 0)
            rs = run_endgame(
                [x, y], [29 // 16 * x^3 - 2x * y, x^2 - y], [3, 2]; scale = D,
                method = :cauchy
            )
            @test counts(rs) == (0, 3, 3, 0)
            @test windings(rs) == [3, 3, 3]
        end
    end
    @testset "looks singular, looks large" begin
        @test counts(run_endgame([x], [x^2 - 1.0e-12], [2])) == (2, 0, 0, 0)
        @test counts(run_endgame([x], [1.0e-6x^2 - x + 1], [2])) == (2, 0, 0, 0)
    end
    @testset "regular zero at 1e60" begin
        # plain tracking reaches the regular zero (1e60, -1e40) (well conditioned once
        # scaled); the samples look at infinity: regular all the same (#414 has regular zeros
        # up to 1e21 that the samples call at infinity or singular)
        f = [1.0e-20x^2 + x * y + 1, 1.0e-20y^2 - x + y - 3]
        rs = run_endgame([x, y], f, [2, 2])
        @test counts(rs) == (4, 0, 0, 0)
        @test any(r -> abs(r.x[1] / 1.0e60 - 1) < 1.0e-10 && abs(r.x[2] / 1.0e40 + 1) < 1.0e-10, rs)
    end
    @testset "winding number family d = $d" for d in (2, 4)
        # v2 test: d + 1 finite solutions, the rest at infinity
        f = [(0.257x^d - 0.139y) * (-1.73x - 0.199y) + 1, (0.257x^d - 0.139y) * (1.79x - 1.32y) + 1]
        @test counts(run_endgame([x, y], f, [d + 1, d + 1])) == (d + 1, 0, d * (d + 1), 0)
    end
    @testset "Dayton–Zeng cbms1, cbms2, mth191" begin
        rs = run_endgame([x, y, z], [x^3 - y * z, y^3 - x * z, z^3 - x * y], [3, 3, 3])
        @test counts(rs) == (16, 11, 0, 0)
        rs = run_endgame(
            [x, y, z], [
                x^3 - 3x^2 * y + 3x * y^2 - y^3 - z^2,
                z^3 - 3z^2 * x + 3z * x^2 - x^3 - y^2, y^3 - 3y^2 * z + 3y * z^2 - z^3 - x^2,
            ], [3, 3, 3]
        )
        @test counts(rs) == (6, 8, 13, 0)
        rs = run_endgame([x, y, z], [x^3 + y^2 + z^2 - 1, x^2 + y^3 + z^2 - 1, x^2 + y^2 + z^3 - 1], [3, 3, 3])
        @test counts(rs) == (15, 12, 0, 0)
        @test windings(rs) == fill(2, 12)
    end
    @testset "high winding numbers (stress test pow_8_1, pow_9_1)" begin
        # powers of random linear forms through p: one point of multiplicity and winding k.
        # pow_8_1: Cauchy loops at ρ ≈ 4e-4 enclose other branch points (pole fraction 29,
        # m = 6), the zone (m = 8) starts at 6e-6; the pole rule called all 8 infinite.
        # pow_9_1: winding 9 > the old max_winding 8, all 9 paths failed.
        for (k, a, b, p) in (
                (
                    8, (0.564083462234769 - 0.42424812902599834im, 0.7137321620540517 + 0.43022215180581436im),
                    (0.5719039422267886 + 0.3036277032232688im, -0.43795204726557624 + 0.679228918705073im),
                    (-1.3746192819258465 + 0.7904837763445253im, -0.037558562932663984 + 1.260123513180234im),
                ),
                (
                    9, (-0.25955700811427945 + 1.510173102583331im, -0.10830682583619979 + 0.7442556982684448im),
                    (-0.4395959280583165 - 0.1726986795514796im, -0.6207657393163555 - 1.1886026352183896im),
                    (0.5986239879654716 + 0.1233915575799099im, -1.1836275286501787 + 1.2070393329360782im),
                ),
            )
            L(c) = c[1] * (x - p[1]) + c[2] * (y - p[2])
            rs = run_endgame([x, y], [L(a)^k, L(b)], [k, 1])
            @test counts(rs) == (0, k, 0, 0)
            @test windings(rs) == fill(k, k)
            @test all(r -> norm(r.x - collect(p)) < 1.0e-8, rs)
        end
        # stress test uni_pow10: one path came out "singular" with winding 1 at 0.29 from
        # the root (residual 4e-6); the residual test turns it into a failed estimate
        a = 0.9868165061091047 - 0.28924361776192903im
        rs = run_endgame([x], [(x - a)^10], [10])
        @test counts(rs) == (0, 10, 0, 0)
        @test all(r -> abs(r.x[1] - a) < 1.0e-8, rs)
    end
    @testset "adaptive sheet budget" begin
        @var p
        for (m, expected_turns) in ((15, 15), (17, 17), (33, 0))
            H = ParameterHomotopy(InterpretedSystem(System([x^m - p], [x], [p])), [1.0], [0.0])
            E = Endgame(H, [[1.0]]; endgame = EndgameOptions(confirm = :none))
            turns, samples = HomotopyContinuationCore.cauchy_loops!(E, ComplexF64[0.1^(1 / m)], 0.1)
            @test turns == expected_turns
            @test length(samples) == E.options.cauchy_points * (turns > 0 ? turns : 16)
            if m == 17
                r = endgame(E, ComplexF64[0.1^(1 / m)], 0.1)
                @test r.kind === :singular && r.winding == m && abs(r.x[1]) < 1.0e-10
                E16 = Endgame(H, [[1.0]]; endgame = EndgameOptions(max_winding = 16))
                @test first(HomotopyContinuationCore.cauchy_loops!(E16, ComplexF64[0.1^(1 / m)], 0.1)) == 0
            end
        end
    end
    @testset "Wilkinson 12" begin
        rs = run_endgame([x], [prod(x - i for i in 1:12)], [12])
        @test counts(rs) == (12, 0, 0, 0)
        @test sort(round.(Int, real.(first.(r.x for r in rs)))) == 1:12
    end
    @testset "power series and Cauchy alone" begin
        rs = run_endgame([x, y], [29 // 16 * x^3 - 2x * y, x^2 - y], [3, 2]; method = :cauchy)
        @test counts(rs) == (0, 3, 3, 0)
        @test all(r -> r.kind !== :singular || norm(r.x) < 1.0e-14, rs)
        rs = run_endgame([x], [(x - 10)^2], [2]; method = :power_series)
        @test counts(rs) == (0, 2, 0, 0)
    end
    @testset "resume a confirmation without replaying its finish prefix" begin
        @var p
        # x=1/p looks like a pole for many decades but reaches 1e20 at the target.
        H = ParameterHomotopy(InterpretedSystem(System([p * x - 1], [x], [p])), [1.0], [1.0e-20])
        x₀ = ComplexF64[10]
        o = EndgameOptions(finish_budget = 4, confirm = :none)
        E = Endgame(H, [[1.0]]; endgame = o)
        R = endgame(E, x₀, 0.1)
        @test R.kind === :at_infinity
        replay = HomotopyContinuationCore.confirm(E, x₀, 0.1, R)
        # With a short finish, the samples cannot distinguish this root from a pole.
        E = Endgame(H, [[1.0]]; endgame = EndgameOptions(:isolated, :fast; finish_budget = 4))
        estimate = endgame(E, x₀, 0.1)
        @test estimate.kind === :at_infinity
        @test estimate.confirmation === :unconfirmed_infinity
        @test HomotopyContinuationCore._is_unconfirmed_infinity((; kind = estimate.kind, endgame = estimate))
        E = Endgame(H, [[1.0]]; endgame = EndgameOptions(finish_budget = 4))
        resumed = endgame(E, x₀, 0.1)
        @test estimate.steps < resumed.steps
        @test resumed.kind === replay.kind === :regular
        @test resumed.x == replay.x
        @test resumed.confirmation === replay.confirmation === :success
        @test resumed.steps == replay.steps - o.finish_budget
    end
    @testset "Confirmation counts unsuccessful precision retries" begin
        @var p
        H = ParameterHomotopy(InterpretedSystem(System([p * x - 1], [x], [p])), [1.0], [0.0])
        hc = HomotopyContinuationCore
        # The pole has no finite endpoint. Bypass chart rescue to exercise
        # the fallback that retains the original verdict after retries.
        for allow_detour in (false, true)
            E = Endgame(H, [[1.0]])
            E.chart_sys = nothing
            E.steps = 7
            R = hc.EndgameResult(:failed, ComplexF64[10], 1, Inf, NaN, 0.1, 7)
            r = HomotopyContinuationCore.confirm(E, ComplexF64[10], 0.1, R; allow_detour)
            @test r.kind === :failed && r.confirmation === :step_size_too_small
            @test E.steps > 7
            @test r.steps == E.steps
        end
    end
    @testset "Quad-double confirmation budgets" begin
        hc = HomotopyContinuationCore
        @test EndgameOptions().confirm === EndgameOptions(:isolated).confirm === :all
        @test EndgameOptions(:isolated, :fast).confirm === :finite
        @test EndgameOptions(:isolated, :fast; confirm = :all).confirm === :all
        @test EndgameOptions(:regular, :fast).confirm === EndgameOptions(:all, :fast).confirm === :all
        for o in (EndgameOptions(), EndgameOptions(:isolated, :fast), EndgameOptions(:isolated))
            @test (o.max_qd_retries, o.max_qd_detours) == (0, 0)
            @test !o.allow_cauchy_qd
        end
        thorough = EndgameOptions(:isolated, :thorough)
        @test thorough.confirm === :all
        @test thorough.allow_cauchy_qd
        @test EndgameOptions(:regular).confirm === EndgameOptions(:all).confirm === :all
        @test EndgameOptions(:isolated, :thorough; confirm = :none).confirm === :none
        @test (thorough.max_qd_retries, thorough.max_qd_detours) == (2, 6)
        @test HomotopyContinuationCore.with_options(thorough; max_qd_detours = 0).max_qd_detours == 0
        @var p
        H = ParameterHomotopy(InterpretedSystem(System([p * x - 1], [x], [p])), [1.0], [0.0])
        function retry_steps(n, m; allow_detour = true)
            o = EndgameOptions(max_qd_retries = n, max_qd_detours = m)
            E = Endgame(H, [[1.0]]; endgame = o)
            E.chart_sys = nothing
            E.steps = 7
            R = hc.EndgameResult(:failed, ComplexF64[10], 1, Inf, NaN, 0.1, 7)
            prefix = hc.TrackerResult(:step_size_too_small, ComplexF64[1.0e8], 0.9, Inf, 5, 2, 0, 0)
            r = HomotopyContinuationCore.confirm(E, ComplexF64[10], 0.1, R; prefix, allow_detour)
            @test r.kind === :failed && r.confirmation === :step_size_too_small
            @test r.steps == E.steps
            r.steps - 7
        end
        direct = retry_steps(1, 0)
        @test retry_steps(0, 0) == 0 < direct
        @test retry_steps(1, 6; allow_detour = false) == direct
        @test direct < retry_steps(1, 1) < retry_steps(2, 1) < retry_steps(2, 6)
    end
    @testset "infinity geometries and adversarial huge finite controls" begin
        @var p
        # (a) Mixed (P^1)^2 subset infinity: x = 1/p -> inf, y = 1e-8 + p -> 1e-8
        H_sub = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1, y - 1.0e-8 - p], [x, y], [p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        E_sub = Endgame(H_sub, [ComplexF64[1.0, 1.0 + 1.0e-8]])
        _, r_sub = track_endgame(E_sub, ComplexF64[1.0, 1.0 + 1.0e-8])
        @test r_sub.kind === :at_infinity

        # (b) Adversarial huge finite control with mixed scale: x = 1e21, y = 1e-8 + 1e-21
        H_big = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1, y - 1.0e-8 - p], [x, y], [p])),
            ComplexF64[1.0], ComplexF64[1.0e-21]
        )
        E_big = Endgame(H_big, [ComplexF64[1.0, 1.0 + 1.0e-8]])
        _, r_big = track_endgame(E_big, ComplexF64[1.0, 1.0 + 1.0e-8])
        @test r_big.kind === :regular
        @test abs(r_big.x[1] / 1.0e21 - 1) < 1.0e-10 && abs(r_big.x[2] / 1.0e-8 - 1) < 1.0e-10

        # (c) Toric / weighted infinity: x = 1/p -> inf, y = sqrt(p) -> 0 (x * y^2 = 1)
        H_tor = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1, x * y^2 - 1], [x, y], [p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        E_tor = Endgame(H_tor, [ComplexF64[1.0, 1.0], ComplexF64[1.0, -1.0]])
        rs_tor = [last(track_endgame(E_tor, ComplexF64[1.0, s])) for s in (1.0, -1.0)]
        @test all(r -> r.kind === :at_infinity, rs_tor)

        # (d) Mid-path blowup returning to finite regular O(1) root
        H_mid = ParameterHomotopy(
            InterpretedSystem(System([((p - 0.5)^2 + 1.0e-12) * x - 1], [x], [p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        E_mid = Endgame(H_mid, [ComplexF64[1 / (0.25 + 1.0e-12)]])
        _, r_mid = track_endgame(E_mid, ComplexF64[1 / (0.25 + 1.0e-12)])
        @test r_mid.kind === :regular && abs(r_mid.x[1] - 4.0) < 1.0e-10
    end
    @testset "Rung 4: certified-at-infinity, DD Hermite, ray reuse, LVZ deflation" begin
        @var p
        # 1. Rigorous certified-at-infinity on ℙ¹, ℙ², and subset (ℙ¹ × ℂ)
        H1 = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1], [x], [p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        _, r1 = track_endgame(Endgame(H1, [ComplexF64[1.0]]), ComplexF64[1.0])
        @test r1.kind === :at_infinity && r1.confirmation === :certified_infinity

        f2 = [2.3x^2 + 1.2y^2 + 3x - 2y + 3, 2.3x^2 + 1.2y^2 + 5x + 2y - 5]
        rs2 = run_endgame([x, y], f2, [2, 2])
        @test count(r -> r.kind === :at_infinity && r.confirmation === :certified_infinity, rs2) == 2

        Hsub = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1, y - 1.0e-8 - p], [x, y], [p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        _, rsub = track_endgame(
            Endgame(Hsub, [ComplexF64[1.0, 1.0 + 1.0e-8]]),
            ComplexF64[1.0, 1.0 + 1.0e-8]
        )
        @test rsub.kind === :at_infinity && rsub.confirmation === :certified_infinity

        # Coupled adversarial huge finite root (Float64 ball coupling noise > |z₁| = 1e-25;
        # Arb precision tightening in certify_chart_endpoint! proves 0 ∉ enc[1] -> :regular!)
        H_cpl = ParameterHomotopy(
            InterpretedSystem(System([p * x - 1 + 1.0e-10 * y, y - 1 - p], [x, y], [p])),
            ComplexF64[1.0], ComplexF64[1.0e-25]
        )
        s_cpl = ComplexF64[1.0 - 2.0e-10, 2.0]
        _, r_cpl = track_endgame(Endgame(H_cpl, [s_cpl]), s_cpl)
        @test r_cpl.kind === :regular
        @test abs(r_cpl.x[1] / ((1.0 - 1.0e-10) * 1.0e25) - 1) < 1.0e-10
        @test abs(r_cpl.x[2] - 1.0) < 1.0e-10

        # 2. DD Hermite extrapolation accuracy at tiny radii (c ~ 1e-11)
        cs = [1.0e-10, 2.5e-11, 6.25e-12]
        m = 3
        s_dd = [HomotopyContinuationCore.s_of_dd(c, m) for c in cs]
        a0, a1, a2, a3 = HomotopyContinuationCore.ComplexDF64(1.0 + 0.5im), HomotopyContinuationCore.ComplexDF64(0.7 - 0.3im),
            HomotopyContinuationCore.ComplexDF64(-0.4 + 0.2im), HomotopyContinuationCore.ComplexDF64(0.25 + 0.1im)
        X_dd = [HomotopyContinuationCore.ComplexDF64[a0 + a1 * s + a2 * s^2 + a3 * s^3] for s in s_dd]
        D_dd = [HomotopyContinuationCore.ComplexDF64[a1 + 2 * a2 * s + 3 * a3 * s^2] for s in s_dd]
        est_dd = HomotopyContinuationCore.hermite(s_dd, X_dd, D_dd, zero(HomotopyContinuationCore.Float64x2))
        @test Float64(abs(est_dd[1] - a0)) < 1.0e-24

        # 3. Cauchy radial sample reuse saves radial tracking steps
        H_pow, starts_pow = td_homotopy([x], [(x - 1)^8], [8])
        E_pow = Endgame(H_pow, starts_pow; endgame = EndgameOptions(confirm = :none))
        rb_pow = track(E_pow.tracker, starts_pow[1]; to = 0.1)
        ray_cs = Float64[]
        ray_xs = Vector{ComplexF64}[]
        HomotopyContinuationCore.power_series_endgame(E_pow, rb_pow.x, 0.1; ray_cs, ray_xs)
        @test length(ray_cs) ≥ 3
        E_pow.steps = 0
        R_fresh = HomotopyContinuationCore.cauchy_endgame(E_pow, rb_pow.x, 0.1)
        steps_fresh = E_pow.steps
        E_pow.steps = 0
        R_reuse = HomotopyContinuationCore.cauchy_endgame(E_pow, rb_pow.x, 0.1; ray_cs, ray_xs)
        steps_reuse = E_pow.steps
        @test R_reuse.kind === R_fresh.kind === :singular
        @test abs(R_reuse.x[1] - 1.0) < 1.0e-10
        @test steps_reuse < steps_fresh

        # 4. Iterated LVZ singular deflation: isolated singularities vs positive-dimensional
        # (a) Griewank-Osborne (mult 3, corank 1 -> 1 stage)
        S_go = System([29 // 16 * x^3 - 2x * y, x^2 - y], [x, y])
        c_go = HomotopyContinuationCore.DeflationCache(S_go, InterpretedSystem(S_go), ComplexF64[])
        r_go = HomotopyContinuationCore.deflate_singular!(c_go, ComplexF64[1.0e-3, -1.0e-3])
        @test r_go.converged && r_go.isolated && norm(r_go.x) < 1.0e-13

        # (b) Univariate triple root (x - 10)^3 (2 deflation stages)
        S_u3 = System([(x - 10)^3], [x])
        c_u3 = HomotopyContinuationCore.DeflationCache(S_u3, InterpretedSystem(S_u3), ComplexF64[])
        r_u3 = HomotopyContinuationCore.deflate_singular!(c_u3, ComplexF64[10.0 + 1.0e-3im])
        @test r_u3.converged && r_u3.isolated && abs(r_u3.x[1] - 10.0) < 1.0e-13

        # (c) Dayton-Zeng mth191 (mult 2 isolated zero at (0, 1, 0))
        S_mth = System([x^3 + y^2 + z^2 - 1, x^2 + y^3 + z^2 - 1, x^2 + y^2 + z^3 - 1], [x, y, z])
        c_mth = HomotopyContinuationCore.DeflationCache(S_mth, InterpretedSystem(S_mth), ComplexF64[])
        r_mth = HomotopyContinuationCore.deflate_singular!(c_mth, ComplexF64[1.0e-3, 1.0 + 1.0e-3im, -1.0e-3])
        @test r_mth.converged && r_mth.isolated && norm(r_mth.x - [0, 1, 0]) < 1.0e-13

        # (d) Positive-dimensional curve y = x^2: must NOT claim isolated!
        S_pos = System([x^2 - y, (x^2 - y) * (x + y - 1)], [x, y])
        c_pos = HomotopyContinuationCore.DeflationCache(S_pos, InterpretedSystem(S_pos), ComplexF64[])
        r_pos = HomotopyContinuationCore.deflate_singular!(c_pos, ComplexF64[0.5, 0.25])
        @test !r_pos.isolated

        # (e) Row- and column-scaling invariance of LVZ deflation (2^20 spread)
        c_go = Rational{BigInt}[1 // 1024, 1024]
        d_go = Rational{BigInt}[1024, 1 // 1024]
        S_go_sc = System(
            [
                c_go[1] * subs(expressions(S_go)[1], Dict(x => d_go[1] * x, y => d_go[2] * y)),
                c_go[2] * subs(expressions(S_go)[2], Dict(x => d_go[1] * x, y => d_go[2] * y)),
            ], [x, y]
        )
        c_go_sc = HomotopyContinuationCore.DeflationCache(
            S_go_sc, InterpretedSystem(S_go_sc), ComplexF64[];
            σ = 1.0 ./ Float64.(d_go)
        )
        r_go_sc = HomotopyContinuationCore.deflate_singular!(c_go_sc, ComplexF64[1.0e-3, -1.0e-3] ./ Float64.(d_go))
        @test r_go_sc.converged && r_go_sc.isolated && norm(Float64.(d_go) .* r_go_sc.x) < 1.0e-13

        c_mth = Rational{BigInt}[1024, 1 // 1024, 64]
        d_mth = Rational{BigInt}[1 // 512, 1024, 1 // 256]
        S_mth_sc = System(
            [
                c_mth[i] * subs(
                    expressions(S_mth)[i],
                    Dict(x => d_mth[1] * x, y => d_mth[2] * y, z => d_mth[3] * z)
                )
                    for i in 1:3
            ], [x, y, z]
        )
        c_mth_sc = HomotopyContinuationCore.DeflationCache(
            S_mth_sc, InterpretedSystem(S_mth_sc), ComplexF64[];
            σ = 1.0 ./ Float64.(d_mth)
        )
        r_mth_sc = HomotopyContinuationCore.deflate_singular!(
            c_mth_sc,
            ComplexF64[1.0e-3, 1.0 + 1.0e-3im, -1.0e-3] ./ Float64.(d_mth)
        )
        @test r_mth_sc.converged && r_mth_sc.isolated
        @test norm(Float64.(d_mth) .* r_mth_sc.x - [0, 1, 0]) < 1.0e-13

        S_pos_sc = System(
            [
                c_go[1] * subs(expressions(S_pos)[1], Dict(x => d_go[1] * x, y => d_go[2] * y)),
                c_go[2] * subs(expressions(S_pos)[2], Dict(x => d_go[1] * x, y => d_go[2] * y)),
            ], [x, y]
        )
        c_pos_sc = HomotopyContinuationCore.DeflationCache(
            S_pos_sc, InterpretedSystem(S_pos_sc), ComplexF64[];
            σ = 1.0 ./ Float64.(d_go)
        )
        r_pos_sc = HomotopyContinuationCore.deflate_singular!(c_pos_sc, ComplexF64[0.5, 0.25] ./ Float64.(d_go))
        @test !r_pos_sc.isolated

        # 5. Chart re-selection when a non-pivot coordinate in a projective group outgrows pivot
        # At p = 1: (x, y) = (1, 1); at p = 0.001: x = 1000, y ≈ 201 (both diverging -> [[1,2]],
        # piv = [1]); as p → 0: y / x → 2000.2 > 1e3 -> re-pivots to [[1,2]], piv = [2] and
        # certifies a simple root at infinity `(z₁, z₂) = (1 / 2000.2, 0)`.
        H_repiv = ParameterHomotopy(
            InterpretedSystem(
                System(
                    [p * x - 1, y - 2.0e6 * (0.0010001 - p) * (x - 1) - 1],
                    [x, y], [p]
                )
            ),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        _, r_repiv = track_endgame(
            Endgame(H_repiv, [ComplexF64[1.0, 1.0]]),
            ComplexF64[1.0, 1.0]
        )
        @test r_repiv.kind === :at_infinity && r_repiv.confirmation === :certified_infinity

        # 6. Hermite-accelerated Cauchy endgame: O(ρ^(2n)) order vs O(ρ^n) on (x - 2)^m - p*(1 + x)^m = 0
        # Exact Puiseux series: x(p) = 2 + 3 * Σ_{j>=1} p^{j/m}, so for n points/loop:
        #   plain Cauchy error   = 3 * ρ^n / (1 - ρ^n)
        #   Hermite Cauchy error = 3 * ρ^(2n) / (1 - ρ^n)^2
        for m_ord in (2, 3, 5)
            S_hc = System([(x - 2)^m_ord - p * (1 + x)^m_ord], [x], [p])
            H_hc = ParameterHomotopy(InterpretedSystem(S_hc), ComplexF64[1.0], ComplexF64[0.0])
            ρ1, ρ2 = 0.04, 0.02
            s1_exact = (2.0 + ρ1^(1 / m_ord)) / (1.0 - ρ1^(1 / m_ord))
            s1 = ComplexF64[s1_exact + 1.0e-4]
            E_hc = Endgame(
                H_hc, [s1]; endgame = EndgameOptions(;
                    method = :cauchy,
                    cauchy_points = 4, confirm = :none
                )
            )
            # Refine s1 cleanly at p = ρ1 before running the loop
            x_ρ1 = copy(s1)
            for _ in 1:3
                x_ρ1 = HomotopyContinuationCore.refine_with_derivative!(E_hc.tracker, x_ρ1, ρ1)[1]
            end
            m1, xs1, xs1_dd, cdx1_dd, ok1 = HomotopyContinuationCore.cauchy_loops_hermite!(E_hc, x_ρ1, ρ1)
            @test m1 == m_ord && ok1
            N1 = length(xs1)
            est_plain_1 = sum(xs1) ./ N1
            est_herm_1_dd = sum(v[1] for v in xs1_dd) / N1 -
                (m1 / N1^2) * sum(v[1] for v in cdx1_dd)
            r_step = track(E_hc.segment, x_ρ1; from = ρ1, to = ρ2)
            @test is_success(r_step)
            m2, xs2, xs2_dd, cdx2_dd, ok2 = HomotopyContinuationCore.cauchy_loops_hermite!(E_hc, r_step.x, ρ2)
            @test m2 == m_ord && ok2
            N2 = length(xs2)
            est_herm_2_dd = sum(v[1] for v in xs2_dd) / N2 -
                (m2 / N2^2) * sum(v[1] for v in cdx2_dd)
            err_plain_1 = abs(est_plain_1[1] - 2.0)
            err_herm_1 = Float64(abs(est_herm_1_dd - HomotopyContinuationCore.ComplexDF64(2.0)))
            err_herm_2 = Float64(abs(est_herm_2_dd - HomotopyContinuationCore.ComplexDF64(2.0)))
            # Hermite cancels O(ρ^4) -> O(ρ^8): strictly more accurate than plain mean and
            # error drops by ~2^8 = 256× (far above 2^4 = 16×) when halving ρ
            @test err_herm_1 < 1.0e-4 * err_plain_1
            @test 200.0 < err_herm_1 / err_herm_2 < 320.0
            # Full cauchy_endgame converges accurately to x = 2 with winding m_ord
            R_hc = endgame(E_hc, x_ρ1, ρ1)
            @test R_hc.kind === :singular && R_hc.winding == m_ord
            @test abs(R_hc.x[1] - 2.0) < 1.0e-12
        end
        # Scaling invariance of Hermite Cauchy (2^20 variable/equation scale)
        d_hc = 1024.0
        c_hc = 1 / 1024.0
        S_hc_sc = System([c_hc * ((d_hc * x - 2)^3 - p * (1 + d_hc * x)^3)], [x], [p])
        H_hc_sc = ParameterHomotopy(InterpretedSystem(S_hc_sc), ComplexF64[1.0], ComplexF64[0.0])
        ρ_sc = 0.04
        s_sc = ComplexF64[((2.0 + ρ_sc^(1 / 3)) / (1.0 - ρ_sc^(1 / 3))) / d_hc]
        E_hc_sc = Endgame(
            H_hc_sc, [s_sc]; endgame = EndgameOptions(;
                method = :cauchy,
                cauchy_points = 4, confirm = :none
            )
        )
        x_sc = HomotopyContinuationCore.refine_with_derivative!(E_hc_sc.tracker, s_sc, ρ_sc)[1]
        R_hc_sc = endgame(E_hc_sc, x_sc, ρ_sc)
        @test R_hc_sc.kind === :singular && R_hc_sc.winding == 3
        @test abs(d_hc * R_hc_sc.x[1] - 2.0) < 1.0e-12
    end
    @testset "Wave 0C deflation overhaul" begin
        @var w1 w2 w3 w4
        # 1. cyclic-4 embedded ultrasingular point (1, 1, -1, -1): refined to 16 digits AND
        #    honestly marked isolated == false (passes through smooth 1D branches).
        S_cyc4 = System(
            [
                w1 + w2 + w3 + w4,
                w1 * w2 + w2 * w3 + w3 * w4 + w4 * w1,
                w1 * w2 * w3 + w2 * w3 * w4 + w3 * w4 * w1 + w4 * w1 * w2,
                w1 * w2 * w3 * w4 - 1,
            ], [w1, w2, w3, w4]
        )
        c_cyc4 = HomotopyContinuationCore.DeflationCache(S_cyc4, InterpretedSystem(S_cyc4), ComplexF64[])
        x_cyc4_ex = ComplexF64[1.0, 1.0, -1.0, -1.0]
        r_cyc4 = HomotopyContinuationCore.deflate_singular!(c_cyc4, x_cyc4_ex .+ ComplexF64[1.0e-4, -2.0e-4, 1.5e-4, -1.0e-4im])
        @test r_cyc4.converged && !r_cyc4.isolated
        @test norm(r_cyc4.x - x_cyc4_ex) < 1.0e-13

        # 2. Semiregular 1D curve & 2D surface endpoints: polished to 16 digits at stage == 0
        #    with isolated == false and 0 LVZ doublings.
        S_circ = System([x^2 + y^2 - 1, (x^2 + y^2 - 1) * (x + 2y)], [x, y])
        c_circ = HomotopyContinuationCore.DeflationCache(S_circ, InterpretedSystem(S_circ), ComplexF64[])
        r_circ = HomotopyContinuationCore.deflate_singular!(c_circ, ComplexF64[0.6 + 1.0e-3, 0.8 - 1.0e-3])
        @test r_circ.converged && !r_circ.isolated && r_circ.stages == 0
        @test abs(r_circ.x[1]^2 + r_circ.x[2]^2 - 1) < 1.0e-14

        S_surf = System([x^2 + y^2 - 1, (x^2 + y^2 - 1) * z, (x^2 + y^2 - 1) * (x + z)], [x, y, z])
        c_surf = HomotopyContinuationCore.DeflationCache(S_surf, InterpretedSystem(S_surf), ComplexF64[])
        r_surf = HomotopyContinuationCore.deflate_singular!(c_surf, ComplexF64[0.6 + 1.0e-3, 0.8 - 1.0e-3, 1.5 + 1.0e-3])
        @test r_surf.converged && !r_surf.isolated && r_surf.stages == 0
        @test abs(r_surf.x[1]^2 + r_surf.x[2]^2 - 1) < 1.0e-14

        # Guard check: isolated high-order root [x - 1, (x - 1) + y^3] must NOT be misclassified
        # as positive-dimensional by the Stage-0 semiregular probe.
        S_iso3 = System([x - 1, (x - 1) + y^3], [x, y])
        c_iso3 = HomotopyContinuationCore.DeflationCache(S_iso3, InterpretedSystem(S_iso3), ComplexF64[])
        r_iso3 = HomotopyContinuationCore.deflate_singular!(c_iso3, ComplexF64[1.0 + 1.0e-4, 1.0e-3im])
        @test r_iso3.converged && r_iso3.isolated
        @test norm(r_iso3.x - [1.0, 0.0]) < 1.0e-13

        # 3. High-order / symmetric isolated singularities:
        #    DZ1 (μ = 131), (x - 10)^5, Running Example 1, and symmetric corank-2.
        S_dz1 = System(
            [
                w1^4 - w2 * w3 * w4,
                w2^4 - w1 * w3 * w4,
                w3^4 - w1 * w2 * w4,
                w4^4 - w1 * w2 * w3,
            ], [w1, w2, w3, w4]
        )
        c_dz1 = HomotopyContinuationCore.DeflationCache(S_dz1, InterpretedSystem(S_dz1), ComplexF64[])
        r_dz1 = HomotopyContinuationCore.deflate_singular!(c_dz1, ComplexF64[1.0e-4, -1.0e-4im, 2.0e-4, -1.5e-4])
        @test r_dz1.converged && r_dz1.isolated && norm(r_dz1.x) < 1.0e-13

        S_u5 = System([(x - 10)^5], [x])
        c_u5 = HomotopyContinuationCore.DeflationCache(S_u5, InterpretedSystem(S_u5), ComplexF64[])
        r_u5 = HomotopyContinuationCore.deflate_singular!(c_u5, ComplexF64[10.0 + 1.0e-3im])
        @test r_u5.converged && r_u5.isolated && abs(r_u5.x[1] - 10.0) < 1.0e-13

        S_run1 = System([y^3, x^2 * y^2, x^4 + x^3 * y], [x, y])
        c_run1 = HomotopyContinuationCore.DeflationCache(S_run1, InterpretedSystem(S_run1), ComplexF64[])
        r_run1 = HomotopyContinuationCore.deflate_singular!(c_run1, ComplexF64[1.0e-4, -1.0e-4im])
        @test r_run1.converged && r_run1.isolated && norm(r_run1.x) < 1.0e-13

        # 4. 2N-variable directional higher-order LVZ (no vanishing rows; d₀ = 3 and d₀ = 4):
        #    verify 1-stage convergence to 16 digits!
        for k_ho in (3, 4)
            S_ho = System([y - x^k_ho, y + x^k_ho], [x, y])
            c_ho = HomotopyContinuationCore.DeflationCache(S_ho, InterpretedSystem(S_ho), ComplexF64[])
            r_ho = HomotopyContinuationCore.deflate_singular!(c_ho, ComplexF64[1.0e-3 + 1.0e-4im, -1.0e-4])
            @test r_ho.converged && r_ho.isolated && r_ho.stages == 1
            @test norm(r_ho.x) < 1.0e-13
        end

        # 5. Corank-1 singular root at n = 28 > 24: terminal bordered-minor D_det stage
        n_big = 28
        @var xv[1:n_big]
        eqs_big = Vector{Expression}(undef, n_big)
        eqs_big[1] = (xv[1] - 2)^2 + (xv[2] - 1)
        eqs_big[2] = (xv[2] - 1) - (xv[1] - 2)^2
        for i in 3:n_big
            eqs_big[i] = xv[i] - 1 - 0.1 * (xv[i - 1] - 1) + 0.05 * (xv[1] - 2)
        end
        S_big = System(eqs_big, xv)
        c_big = HomotopyContinuationCore.DeflationCache(S_big, InterpretedSystem(S_big), ComplexF64[])
        x_big_ex = ComplexF64[i == 1 ? 2.0 : 1.0 for i in 1:n_big]
        x_big_0 = copy(x_big_ex)
        x_big_0[1] += 1.0e-3 + 5.0e-4im
        x_big_0[2] -= 5.0e-4
        r_big = HomotopyContinuationCore.deflate_singular!(c_big, x_big_0)
        @test r_big.converged && r_big.isolated
        @test norm(r_big.x - x_big_ex) < 1.0e-13

        # 6. Exact Scaled invariance across cyclic-4, semiregular, directional higher-order, & D_det
        d4 = Rational{BigInt}[256, 1 // 128, 64, 1 // 256]
        c4 = Rational{BigInt}[1 // 512, 128, 1 // 64, 512]
        S_cyc4_sc = System(
            [
                c4[i] * subs(
                    expressions(S_cyc4)[i],
                    Dict(w1 => d4[1] * w1, w2 => d4[2] * w2, w3 => d4[3] * w3, w4 => d4[4] * w4)
                )
                    for i in 1:4
            ], [w1, w2, w3, w4]
        )
        c_cyc4_sc = HomotopyContinuationCore.DeflationCache(
            S_cyc4_sc, InterpretedSystem(S_cyc4_sc), ComplexF64[];
            σ = 1.0 ./ Float64.(d4)
        )
        r_cyc4_sc = HomotopyContinuationCore.deflate_singular!(
            c_cyc4_sc,
            (x_cyc4_ex .+ ComplexF64[1.0e-4, -2.0e-4, 1.5e-4, -1.0e-4im]) ./ Float64.(d4)
        )
        @test r_cyc4_sc.converged && !r_cyc4_sc.isolated
        @test norm(Float64.(d4) .* r_cyc4_sc.x - x_cyc4_ex) < 1.0e-13

        d2 = Rational{BigInt}[512, 1 // 512]
        c2 = Rational{BigInt}[1 // 1024, 1024]
        S_ho4_sc = System(
            [
                c2[1] * (d2[2] * y - (d2[1] * x)^4),
                c2[2] * (d2[2] * y + (d2[1] * x)^4),
            ], [x, y]
        )
        c_ho4_sc = HomotopyContinuationCore.DeflationCache(
            S_ho4_sc, InterpretedSystem(S_ho4_sc), ComplexF64[];
            σ = 1.0 ./ Float64.(d2)
        )
        r_ho4_sc = HomotopyContinuationCore.deflate_singular!(
            c_ho4_sc,
            ComplexF64[1.0e-3 + 1.0e-4im, -1.0e-4] ./ Float64.(d2)
        )
        @test r_ho4_sc.converged && r_ho4_sc.isolated && r_ho4_sc.stages == 1
        @test norm(Float64.(d2) .* r_ho4_sc.x) < 1.0e-13

        d_big = [isodd(i) ? 64.0 : 1 / 64.0 for i in 1:n_big]
        c_big_s = [isodd(i) ? 1 / 128.0 : 128.0 for i in 1:n_big]
        subs_big = Dict(xv[i] => d_big[i] * xv[i] for i in 1:n_big)
        S_big_sc = System([c_big_s[i] * subs(eqs_big[i], subs_big) for i in 1:n_big], xv)
        c_big_sc = HomotopyContinuationCore.DeflationCache(
            S_big_sc, InterpretedSystem(S_big_sc), ComplexF64[];
            σ = 1.0 ./ d_big
        )
        r_big_sc = HomotopyContinuationCore.deflate_singular!(c_big_sc, x_big_0 ./ d_big)
        @test r_big_sc.converged && r_big_sc.isolated
        @test norm(d_big .* r_big_sc.x - x_big_ex) < 1.0e-13
    end
    @testset "Wave 0D weighted-projective charts and boundary QR" begin
        @var p
        # 1. 2012.04255 Exp. 3 geometry: P_{1,1,2} with v = (-1, -1, -2).
        #    Unweighted P^3 collapses to the singular basepoint (0, 0, 0), whereas weighted
        #    P_{1,1,2} with birational pivot p = 1 (w_p = 1) certifies :certified_infinity.
        S_w112 = System([p * x - 1, y - 2x - 1, z - 3x^2 - x], [x, y, z], [p])
        H_w112 = ParameterHomotopy(InterpretedSystem(S_w112), ComplexF64[1.0], ComplexF64[0.0])
        s_w112 = ComplexF64[1.0, 3.0, 4.0]
        # Verify unweighted P^3 fails simple certification at (0,0,0), while weighted certifies!
        spec_w = HomotopyContinuationCore.choose_chart_spec(
            ComplexF64[1.0e4, 2.0e4, 3.0e8], ones(3);
            v = [-1.0, -1.0, -2.0], allow_weighted = true
        )
        @test spec_w !== nothing && spec_w.weights == [1, 1, 2] && spec_w.weights[spec_w.pivots[1]] == 1
        spec_u = HomotopyContinuationCore.choose_chart_spec(
            ComplexF64[1.0e4, 2.0e4, 3.0e8], ones(3);
            v = [-1.0, -1.0, -2.0], allow_weighted = false
        )
        @test spec_u !== nothing && spec_u.weights == [1, 1, 1]
        bu = HomotopyContinuationCore.make_chart_bundle(S_w112, H_w112, spec_u, TrackerOptions())
        verdict_u, _, _ = HomotopyContinuationCore.certify_chart_endpoint!(bu, ComplexF64[0.0, 0.0, 0.0], H_w112.q)
        @test verdict_u === :uncertified
        _, r_w112 = track_endgame(Endgame(H_w112, [s_w112]), s_w112)
        @test r_w112.kind === :at_infinity && r_w112.confirmation === :certified_infinity

        # 2. Non-unit-minimum weighted blowup: v = (-2, -3) => w = (2, 3) on
        #    x^3 - y^2 - 1 = 0, p*y - x = 0 (no branch points on (0, 1]; diverging branch
        #    x ~ p^-2, y ~ p^-3; two finite branches -> (0, ±i)).
        S_w23 = System([x^3 - y^2 - 1, p * y - x], [x, y], [p])
        H_w23 = ParameterHomotopy(InterpretedSystem(S_w23), ComplexF64[1.0], ComplexF64[0.0])
        r_cub = ComplexF64[
            1.465571231876768,
            -0.23278561593838401 + 0.7925519925154478im,
            -0.23278561593838401 - 0.7925519925154478im,
        ]
        starts_w23 = [ComplexF64[r, r] for r in r_cub]
        E_w23 = Endgame(H_w23, starts_w23)
        res_w23 = [track_endgame(E_w23, s)[2] for s in starts_w23]
        @test all(!isnothing, res_w23)
        inf_w23 = filter(r -> r.kind === :at_infinity, res_w23)
        @test length(inf_w23) == 1
        @test inf_w23[1].confirmation === :certified_infinity
        @test count(r -> r.kind === :regular, res_w23) == 2

        # 3. Huge multi-scale finite root (x, y) ~ (ε^-1, 2ε^-2) with ε = 1e-8:
        #    weighted chart certifies :finite_certified -> :regular.
        ε_fin = 1.0e-8
        S_fin = System([(p + ε_fin) * x - 1, y - 2x^2 - 1], [x, y], [p])
        H_fin = ParameterHomotopy(InterpretedSystem(S_fin), ComplexF64[1.0], ComplexF64[0.0])
        x0_f = 1.0 / (1.0 + ε_fin)
        s_fin = ComplexF64[x0_f, 2 * x0_f^2 + 1]
        _, r_fin = track_endgame(Endgame(H_fin, [s_fin]), s_fin)
        @test r_fin.kind === :regular
        @test abs(r_fin.x[1] - 1.0e8) / 1.0e8 < 1.0e-12
        @test abs(r_fin.x[2] - (2.0e16 + 1)) / 2.0e16 < 1.0e-12

        # 4. Scaled invariance of weighted charts (P_{1,1,2}, w=(2,3), and huge finite root)
        d_w = [256.0, 1 / 128.0, 64.0]
        c_w = [1 / 512.0, 128.0, 1 / 64.0]
        S_w112_sc = System(
            [
                c_w[1] * (p * (d_w[1] * x) - 1),
                c_w[2] * (d_w[2] * y - 2 * (d_w[1] * x) - 1),
                c_w[3] * (d_w[3] * z - 3 * (d_w[1] * x)^2 - d_w[1] * x),
            ], [x, y, z], [p]
        )
        H_w112_sc = ParameterHomotopy(InterpretedSystem(S_w112_sc), ComplexF64[1.0], ComplexF64[0.0])
        s_w112_sc = s_w112 ./ d_w
        _, r_w112_sc = track_endgame(Endgame(H_w112_sc, [s_w112_sc]), s_w112_sc)
        @test r_w112_sc.kind === :at_infinity && r_w112_sc.confirmation === :certified_infinity

        # 5. Row-scale-invariant boundary QR on a :dependent boundary system
        #    f₁ = (y - 2)*x + 1, f₂ = (y - 2)*x + p*x - 1 => x = 2/p, y = 2 - p/2.
        #    In chart x = σ₁/z₁, y = σ₂*z₂ at p = 0, z₁ = 0: both equations restrict to
        #    (σ₂*z₂ - 2) = 0 (`length(active) == 2 > n_R == 1`, `bc.mode === :dependent`).
        S_dep = System(
            [
                (y - 2) * x + 1,
                (y - 2) * x + p * x - 1,
            ], [x, y], [p]
        )
        S_dep_sc = System(
            [
                (1.0 / 2^20) * ((y - 2) * x + 1),
                Float64(2^20) * ((y - 2) * x + p * x - 1),
            ], [x, y], [p]
        )
        for (S_d, s_d) in ((S_dep, ComplexF64[2.0, 1.5]), (S_dep_sc, ComplexF64[2.0, 1.5]))
            H_d = ParameterHomotopy(InterpretedSystem(S_d), ComplexF64[1.0], ComplexF64[0.0])
            E_d = Endgame(H_d, [s_d])
            _, r_d = track_endgame(E_d, s_d)
            @test r_d.kind === :at_infinity && r_d.confirmation === :certified_infinity
            # Confirm the :dependent branch of certify_chart_endpoint! was actually exercised
            @test any(
                b -> b !== nothing && any(
                    bc -> bc.mode === :dependent,
                    values(b.boundary_cache)
                ), values(E_d.charts)
            )
        end
    end
    @testset "Wave 0E cRATIO high-winding hint and fixed-patch guard" begin
        @var p
        # 1. High-winding singular targets with max_winding = nothing and method = :power_series
        #    (no Cauchy fallback): (x - 1)^20 - p = 0 (m = 20) and (x - 1)^24 - p^5 = 0 (m = 24).
        for (m_hi, k_hi) in ((20, 1), (24, 5))
            S_hi = System([(x - 1)^m_hi - p^k_hi], [x], [p])
            H_hi = ParameterHomotopy(InterpretedSystem(S_hi), ComplexF64[1.0], ComplexF64[0.0])
            s_hi = ComplexF64[2.0]
            E_hi = Endgame(
                H_hi, [s_hi]; endgame = EndgameOptions(;
                    method = :power_series, max_winding = nothing, confirm = :none
                )
            )
            _, r_hi = track_endgame(E_hi, s_hi)
            @test r_hi !== nothing
            @test r_hi.kind === :singular && r_hi.winding == m_hi
            @test abs(r_hi.x[1] - 1.0) < 1.0e-10
        end
        # Non-monomial high-winding Puiseux series (x - 1)^20 - p*(1 + x) = 0 (plain + scaled)
        d_hi = 1024.0
        for sc_hi in (1.0, d_hi)
            S_nm = System([((sc_hi * x - 1)^20 - p * (1 + sc_hi * x)) / sc_hi], [x], [p])
            H_nm = ParameterHomotopy(InterpretedSystem(S_nm), ComplexF64[1.0], ComplexF64[0.0])
            # Exact root at p = 1 near x_unscaled ≈ 2.054 (refine via 4 Newton steps)
            u0 = 2.05
            for _ in 1:6
                u0 -= ((u0 - 1)^20 - (1 + u0)) / (20 * (u0 - 1)^19 - 1)
            end
            s_nm = ComplexF64[u0 / sc_hi]
            E_nm = Endgame(
                H_nm, [s_nm]; endgame = EndgameOptions(;
                    method = :power_series, max_winding = nothing, confirm = :none
                )
            )
            _, r_nm = track_endgame(E_nm, s_nm)
            @test r_nm !== nothing
            @test r_nm.kind === :singular && r_nm.winding == 20
            @test abs(sc_hi * r_nm.x[1] - 1.0) < 1.0e-9
        end

        # 2. Adversarial singular target sitting directly on the default fixed patch hyperplane
        #    1 + E.a ⋅ x = 0: both power_series and cauchy must detect cancellation, switch to
        #    a safe aligned patch, and recover the singular target instead of :at_infinity.
        #    Build a probe Endgame first to read its exact fixed patch E.a[1] for σ = 1.
        S_probe = System([x - p], [x], [p])
        E_probe = Endgame(
            ParameterHomotopy(InterpretedSystem(S_probe), ComplexF64[1.0], ComplexF64[0.0]),
            [ComplexF64[1.0]]
        )
        x_pole = -inv(E_probe.a[1]) # exact zero of 1 + E.a[1] * x
        @test abs(1.0 + E_probe.a[1] * x_pole) < 1.0e-14
        # Build (x - x_pole)^3 - p = 0 starting at p = 1 from x = x_pole + 1 (same scale σ)
        S_adv = System([(x - x_pole)^3 - p], [x], [p])
        H_adv = ParameterHomotopy(InterpretedSystem(S_adv), ComplexF64[1.0], ComplexF64[0.0])
        s_adv = ComplexF64[x_pole + 1.0]
        # Pass scale = [1.0] so E_adv.a[1] == E_probe.a[1] and 1 + E_adv.a[1] * x_pole == 0 exactly!
        for meth in (:power_series, :cauchy)
            E_adv = Endgame(
                H_adv, [s_adv]; scale = [1.0],
                endgame = EndgameOptions(; method = meth, confirm = :none)
            )
            @test abs(1.0 + E_adv.a[1] * x_pole) < 1.0e-14
            _, r_adv = track_endgame(E_adv, s_adv)
            @test r_adv !== nothing
            @test r_adv.kind === :singular && r_adv.winding == 3
            @test abs(r_adv.x[1] - x_pole) < 1.0e-11
        end
    end
    @testset "Batch 1 regressions: vanishing-row check_regular, hyperplane scale, chart Inf" begin
        @var bx by bp
        # 1. check_regular with vanishing/subnormal singular row must not crash LAPACK or
        #    inflate the row into a false regular verdict (spring_2d_k5_minus_p3_u_e).
        S_sub = System([bx^2 - 1 + bp, by^3 + bp], [bx, by], [bp])
        H_sub = ParameterHomotopy(InterpretedSystem(S_sub), ComplexF64[1.0], ComplexF64[0.0])
        E_sub = Endgame(H_sub, [ComplexF64[1.0, 1.0]])
        for y_tiny in (0.0, 1.0e-40, 1.0e-160) # 3*(1e-160)^2 = 3e-320 (subnormal -> inv = Inf)
            ok_sub, _, _, _ = HomotopyContinuationCore.check_regular(
                E_sub, ComplexF64[1.0, y_tiny];
                pre_refined = true, pre_acc = 0.0
            )
            @test !ok_sub
        end

        # 2. _propose_group_weights must guard Inf valuation ratios (no DivideError 1//0).
        w_inf = HomotopyContinuationCore._propose_group_weights([1, 2], [-1.0e308, -0.5], [1.0e10, 1.0e3], 2)
        @test w_inf === nothing || all(wi -> wi >= 1, w_inf)
        w_huge = HomotopyContinuationCore._propose_group_weights([1, 2], [-1.0e100, -1.0e-250], [1.0e10, 1.0e3], 2)
        @test w_huge === nothing || all(wi -> wi >= 1, w_huge)

        # 3. compute_scale! ignores numerical zeros on invariant coordinate hyperplanes
        #    while remaining strictly scale-invariant (spring_3d_k4).
        starts_hp = vcat(
            [ComplexF64[1.0 + 0.01k, 1.0e-34 * k] for k in 1:60],
            [ComplexF64[2.0 + 0.01k, 3.0 + 0.01k] for k in 1:40],
        )
        s_hp = HomotopyContinuationCore.compute_scale!(zeros(2), starts_hp)
        @test 1.0 < s_hp[1] < 2.5
        @test 3.0 < s_hp[2] < 3.5
        d_hp = [1.0e-6, 1.0e8]
        s_hp_sc = HomotopyContinuationCore.compute_scale!(zeros(2), [d_hp .* v for v in starts_hp])
        @test s_hp_sc ≈ d_hp .* s_hp rtol = 1.0e-12
    end
    @testset "Batch 2 & 3 regressions: vanishing-grad residual, pole-growth guard, fractional inf" begin
        @var vx vy vp
        # 1. Vanishing-gradient row in residual_ratio (torn KSS(10) mult-638):
        #    F₁(1,1) = 0 and ∇F₁(1,1) = 0 identically; Float64 cancellation noise at
        #    x ≈ (1, 1) must not trigger a spurious O(1) residual_ratio.
        S_vg = System(
            [
                vx^3 - 3vx^2 + 3vx - 1 + (vy - 1)^3 + vp,
                (vx - 1) * (vy - 1) + (vy - 1)^2 + vp,
            ], [vx, vy], [vp]
        )
        H_vg = ParameterHomotopy(InterpretedSystem(S_vg), ComplexF64[1.0], ComplexF64[0.0])
        E_vg = Endgame(H_vg, [ComplexF64[2.0, 2.0]])
        x_near = ComplexF64[1.0 + 1.0e-15, 1.0 - 1.0e-15]
        @test HomotopyContinuationCore.residual_ratio(E_vg, x_near) < 1.0e-6

        # 2. Bounded perturbed cluster must not be misclassified as :at_infinity by
        #    cauchy_endgame's negative-mode pole check (Zeng empirical Ex. 1).
        S_zeng = System([(vx - 1)^3 - 1.0e-9 * (vx - 1) - vp, vy - 1 - vp], [vx, vy], [vp])
        H_zeng = ParameterHomotopy(InterpretedSystem(S_zeng), ComplexF64[1.0], ComplexF64[0.0])
        s_zeng = ComplexF64[2.0 + 1.0e-9 / 3, 2.0]
        # Refine start at vp = 1
        for _ in 1:6
            f1 = (s_zeng[1] - 1)^3 - 1.0e-9 * (s_zeng[1] - 1) - 1.0
            df1 = 3 * (s_zeng[1] - 1)^2 - 1.0e-9
            s_zeng[1] -= f1 / df1
        end
        E_zeng = Endgame(H_zeng, [s_zeng])
        _, r_zeng = track_endgame(E_zeng, s_zeng)
        @test r_zeng !== nothing
        @test r_zeng.kind !== :at_infinity && r_zeng.kind !== :failed
        @test abs(r_zeng.x[1] - 1.0) < 1.0e-3

        # 3. Fractional-power Puiseux branch to infinity x ~ c^(-1/6) (cyclic9_mult4_posdim):
        #    classified as :at_infinity with low step count (no 2,000-step affine DD confirm).
        S_fr = System([vp * vx^6 - 1 - 0.1 * vp * vx], [vx], [vp])
        H_fr = ParameterHomotopy(InterpretedSystem(S_fr), ComplexF64[1.0], ComplexF64[0.0])
        s_fr = ComplexF64[1.0]
        for _ in 1:6
            s_fr[1] -= (s_fr[1]^6 - 1 - 0.1 * s_fr[1]) / (6 * s_fr[1]^5 - 0.1)
        end
        E_fr = Endgame(H_fr, [s_fr])
        _, r_fr = track_endgame(E_fr, s_fr)
        @test r_fr !== nothing
        @test r_fr.kind === :at_infinity
        @test r_fr.steps < 600
    end
    @testset "Batch 4 regressions: rational denominator poles and classify jump guard" begin
        @var rx ry rp
        # Rational system with a genuine pole at rx = 0 at target rp = 0:
        # Along the homotopy, branch 1 approaches the regular root (1, 0), while branch 2
        # follows rx(c) = rp + O(rp²) → 0 with ry(c) = 0 identically (since rx - rp = rx²),
        # hitting the finite denominator pole 1/rx (|F| ~ 1/c, |J| ~ 1/c²) at target rp = 0.
        S_rat = System(
            [
                rx * (rx - 1) + rp,
                ry^2 - 2 + (rx - rp) / rx^2,
            ], [rx, ry], [rp]
        )
        p0_r = ComplexF64[0.15 + 0.1im]
        H_rat = ParameterHomotopy(InterpretedSystem(S_rat), p0_r, ComplexF64[0.0])
        E_rat = Endgame(H_rat, [ComplexF64[1.0, 1.0]])
        # Exact pole (NaN/Inf) and near-pole (|F| ~ 1/D, |J| ~ 1/D²) must return Inf, never 0.0.
        @test isinf(HomotopyContinuationCore.residual_ratio(E_rat, ComplexF64[0.0, 1.0]))
        @test isinf(HomotopyContinuationCore.residual_ratio(E_rat, ComplexF64[1.0e-12, 1.0]))
        @test HomotopyContinuationCore._is_rational_pole_local(E_rat, ComplexF64[1.0e-12, 1.0])
        @test !HomotopyContinuationCore._is_rational_pole_local(E_rat, ComplexF64[1.0, 1.0])

        r0_pole = (1 - sqrt(1 - 4 * p0_r[1])) / 2
        r0_reg = (1 + sqrt(1 - 4 * p0_r[1])) / 2
        R_rat = solve(
            H_rat, [ComplexF64[r0_pole, 1.0], ComplexF64[r0_reg, 1.0]];
            endgame = EndgameOptions(), certify = :mild
        )
        @test nregular(R_rat) == 1 && ncertified(R_rat.certification) == 1
        @test nsingular(R_rat) == 0 && nfailed(R_rat) == 0 && nat_infinity(R_rat) == 1
        @test isempty(R_rat.conflicts) && isempty(R_rat.unsure)

        # Batch 5 Issue #3: check_regular must not accept a singular root at κ ∈ [1e12, 1e15]
        # via uncertified Float64 perturbation contraction when a certifier is available.
        @var sx sy sp
        S_sg = System([(sx - 1)^2 + sp, sy - 2 + sp], [sx, sy], [sp])
        H_sg = ParameterHomotopy(InterpretedSystem(S_sg), ComplexF64[1.0], ComplexF64[0.0])
        E_sg = Endgame(H_sg, [ComplexF64[2.0, 1.0]]; certify_level = :mild)
        ok_sg, _, _, _ = HomotopyContinuationCore.check_regular(
            E_sg, ComplexF64[1.0 + 1.0e-14, 2.0];
            pre_refined = true, pre_acc = 0.0
        )
        @test !ok_sg
    end
    @testset "Batch 7 & 8 regressions: positive-dim ridges, vanishing chart rows, Arb guards" begin
        @var px py pp
        # Batch 7 Issue #1 & Batch 8 Issue #2: smooth 1D curve x² + y² = 1 with a vanishing
        # second row (x² + y² - 1)² = 0 must be rejected as non-regular by `check_regular`
        # (both δ_ref = 0.1 row reference and tangent-drift / positive-dim tangent probe).
        S_ridge = System(
            [
                (px^2 + py^2 - 1) + pp * (px - 2),
                (px^2 + py^2 - 1)^2 + pp * (py - 3),
            ], [px, py], [pp]
        )
        H_ridge = ParameterHomotopy(InterpretedSystem(S_ridge), ComplexF64[1.0], ComplexF64[0.0])
        E_ridge = Endgame(H_ridge, [ComplexF64[1.0, 1.0]]; certify_level = :mild)
        pt_ridge = ComplexF64[cos(0.7) + 1.0e-15, sin(0.7) - 1.0e-15]
        ok_r, _, _, κ_r = HomotopyContinuationCore.check_regular(E_ridge, pt_ridge; pre_refined = true, pre_acc = 0.0)
        @test !ok_r
        @test κ_r > 1.0e12

        # Isolated ill-conditioned regular root (κ ~ 1e13) must STILL be certified regular
        # and must NOT trigger `_is_positive_dim_tangent`.
        S_ill = System(
            [
                (px - 1) + (py - 2) + pp,
                (px - 1) + (1.0 + 1.0e-13) * (py - 2) - pp,
            ], [px, py], [pp]
        )
        H_ill = ParameterHomotopy(InterpretedSystem(S_ill), ComplexF64[1.0], ComplexF64[0.0])
        E_ill = Endgame(H_ill, [ComplexF64[1.0, 2.0]]; certify_level = :mild)
        ok_ill, y_ill, _, _ = HomotopyContinuationCore.check_regular(
            E_ill, ComplexF64[1.0, 2.0];
            pre_refined = true, pre_acc = 0.0
        )
        @test ok_ill
        @test norm(y_ill - ComplexF64[1.0, 2.0]) < 1.0e-12

        # Batch 7 Issue #2: chart_boundary_residual on a vanishing singular boundary row
        # where BOTH F̃ᵢ(zb) = 0 and ∇F̃ᵢ(zb) = 0 must use reference Jacobian scaling (not 0/0).
        @var cz1 cz2 cp
        S_cb = System(
            [
                cz1^2 * (cz2 - 1) + cp,
                (cz2 - 1)^2 + cz1 * (cz2 + 2) + cp,
            ], [cz1, cz2], [cp]
        )
        H_cb = ParameterHomotopy(InterpretedSystem(S_cb), ComplexF64[1.0], ComplexF64[0.0])
        spec_cb = HomotopyContinuationCore.ChartSpec([[1, 2]], [1], [1.0, 1.0])
        b_cb = HomotopyContinuationCore.ChartBundle(
            spec_cb, S_cb, H_cb.F, H_cb, HomotopyContinuationCore.Tracker(H_cb),
            nothing, true, Dict{Vector{Int}, HomotopyContinuationCore.BoundaryProofCache}(), nothing
        )
        bres = HomotopyContinuationCore.chart_boundary_residual(b_cb, ComplexF64[1.0e-15, 1.0 + 1.0e-15], [1], ComplexF64[0.0])
        @test bres < 1.0e-12

        # Batch 8 Issue #2: _chart_boundary_is_positive_dim returns true on a boundary
        # hyperplane (`J_R == 0`) and on a curved 1D circle inside `{z[1] = 0}`, and false
        # on an isolated boundary point.
        S_pd_bdry = System(
            [
                cz1 * (cz2 - 3) + cp,
                cz1 * (cz2 + 1) + cp,
            ], [cz1, cz2], [cp]
        )
        H_pd_bdry = ParameterHomotopy(InterpretedSystem(S_pd_bdry), ComplexF64[1.0], ComplexF64[0.0])
        b_pd_bdry = HomotopyContinuationCore.ChartBundle(
            spec_cb, S_pd_bdry, H_pd_bdry.F, H_pd_bdry,
            HomotopyContinuationCore.Tracker(H_pd_bdry), nothing, true,
            Dict{Vector{Int}, HomotopyContinuationCore.BoundaryProofCache}(), nothing
        )
        @test HomotopyContinuationCore._chart_boundary_is_positive_dim(
            b_pd_bdry, ComplexF64[1.0e-30, 0.5], [1],
            ComplexF64[0.0]
        )
        @test !HomotopyContinuationCore._chart_boundary_is_positive_dim(
            b_cb, ComplexF64[1.0e-30, 1.0], [1],
            ComplexF64[0.0]
        )
        @var cz3
        S_circ_bdry = System(
            [
                (cz2^2 + cz3^2 - 1) + cz1 * (cz2 + 2) + cp,
                (cz2^2 + cz3^2 - 1) * (cz2 - 3) + cz1 * (cz3 - 1) + cp,
                (cz2^2 + cz3^2 - 1) * (cz3 + 4) + cz1 * (cz2 + cz3) + cp,
            ], [cz1, cz2, cz3], [cp]
        )
        H_circ_bdry = ParameterHomotopy(InterpretedSystem(S_circ_bdry), ComplexF64[1.0], ComplexF64[0.0])
        spec_circ = HomotopyContinuationCore.ChartSpec([[1, 2, 3]], [1], [1.0, 1.0, 1.0])
        b_circ = HomotopyContinuationCore.ChartBundle(
            spec_circ, S_circ_bdry, H_circ_bdry.F, H_circ_bdry,
            HomotopyContinuationCore.Tracker(H_circ_bdry), nothing, true,
            Dict{Vector{Int}, HomotopyContinuationCore.BoundaryProofCache}(), nothing
        )
        @test HomotopyContinuationCore._chart_boundary_is_positive_dim(
            b_circ,
            ComplexF64[1.0e-30, cos(0.8), sin(0.8)], [1], ComplexF64[0.0]
        )
    end
    @testset "Batch 9 regressions: zero-coord check_regular, 0/0 rational poles, univariate mult-18" begin
        # 1. Regular simple root with exact-zero coordinates must not suffer 1e12 column-scale
        #    inflation in `check_regular` under either `certify_level = :mild` or `:none`.
        @var z1 z2 z3 z4 zp
        S_zero = System(
            [
                (z1 - 1) + 2z2 + 3z3 + zp,
                z2 + 0.5z3 + 0.1 * (z4 + 10) - zp,
                z3 - 0.2z2 + 0.3 * (z1 - 1) + zp,
                (z4 + 10) + 4z2 - 2z3 + zp,
            ], [z1, z2, z3, z4], [zp]
        )
        H_zero = ParameterHomotopy(InterpretedSystem(S_zero), ComplexF64[1.0], ComplexF64[0.0])
        pt_zero = ComplexF64[1.0, 0.0, 0.0, -10.0]
        for clvl in (:mild, :none)
            E_z = Endgame(H_zero, [ComplexF64[2.0, 1.0, -1.0, -8.0]]; certify_level = clvl)
            ok_z, y_z, _, κ_z = HomotopyContinuationCore.check_regular(E_z, pt_zero; pre_refined = true, pre_acc = 0.0)
            @test ok_z
            @test norm(y_z - pt_zero) < 1.0e-12
            if clvl === :none
                @test κ_z < 1.0e4
            end
        end

        # 2. Genuine 0/0 removable rational pole (N(±i) = D(±i) = 0 in dN/dx - (N/D)*dD/dx):
        #    at rp = 0, F(x) = (x^2 + 1)*(2x - 3) + 0/0 at x = ±i, so x = 1.5 is the unique
        #    finite regular root while x = ±i must be classified as :at_infinity (:rational_pole).
        @var rx rp
        N_expr = (rx^2 + 1) * (rx^2 - 3rx + 2) + rp * (rx^3 + 0.5rx + 1)
        D_expr = rx^2 + 1
        dN_expr = ModelKit.differentiate([N_expr], [rx])[1]
        dD_expr = ModelKit.differentiate([D_expr], [rx])[1]
        S_r0 = System([dN_expr - (N_expr / D_expr) * dD_expr], [rx], [rp])
        p0_r0 = ComplexF64[0.3 + 0.4im]
        H_r0 = ParameterHomotopy(InterpretedSystem(S_r0), p0_r0, ComplexF64[0.0])
        # Find the 3 finite roots of S_r0 at p = p0_r0 via cleared-denominator polynomial
        # N'(x)*D(x) - N(x)*D'(x) = 0 (degree 3 in x: wait, degree 4 -> 3 finite roots? Let's
        # check via companion matrix of cleared numerator!)
        # Cleared numerator at p0: (rx^2+1)^2*(2rx-3) + p0*((3rx^2+0.5)*(rx^2+1) - (rx^3+0.5rx+1)*2rx)
        # = (2rx-3)*(rx^4+2rx^2+1) + p0*(rx^4 + 2.5rx^2 - 2rx + 0.5)
        # = 2rx^5 + (p0-3)rx^4 + 4rx^3 + (2.5p0-6)rx^2 + (2-2p0)rx + (0.5p0-3) (degree 5 -> 5 starts!)
        p0v = p0_r0[1]
        coeffs_r0 = ComplexF64[0.5p0v - 3, 2 - 2p0v, 2.5p0v - 6, 4.0, p0v - 3, 2.0]
        C_r0 = zeros(ComplexF64, 5, 5)
        for k in 1:4
            C_r0[k + 1, k] = 1.0
        end
        for k in 1:5
            C_r0[k, 5] = -coeffs_r0[k] / coeffs_r0[6]
        end
        S0_r0 = [ComplexF64[z] for z in eigvals(C_r0)]
        for cm in (:mild, :none)
            R_r0 = solve(H_r0, S0_r0; endgame = EndgameOptions(), certify = cm, workers = 1)
            @test nregular(R_r0) == 1 && nsingular(R_r0) == 0 && nfailed(R_r0) == 0
            @test nat_infinity(R_r0) == 4
            @test isempty(R_r0.conflicts) && isempty(R_r0.unsure)
            reg_x = [r.x[1] for r in R_r0.records if r.status === :success]
            @test abs(only(reg_x) - 1.5) < 1.0e-12
            if cm === :mild
                @test ncertified(R_r0.certification) == 1
            end
        end

        # 3. Univariate high-multiplicity isolated zero x^18 - p^7 = 0: must deflate cleanly
        #    with `converged = true` and `isolated = true` (zero variable doublings).
        @var ux up
        S_u18 = System([ux^18 - up^7], [ux], [up])
        F_u18 = InterpretedSystem(S_u18)
        c_u18 = HomotopyContinuationCore.DeflationCache(S_u18, F_u18, ComplexF64[0.0])
        r_u18 = HomotopyContinuationCore.deflate_singular!(c_u18, ComplexF64[1.0e-3 + 1.0e-3im])
        @test r_u18.converged && r_u18.isolated && abs(r_u18.x[1]) < 1.0e-13
        H_u18 = ParameterHomotopy(F_u18, ComplexF64[1.0], ComplexF64[0.0])
        S0_u18 = [ComplexF64[cis(2π * k / 18)] for k in 0:17]
        R_u18 = solve(H_u18, S0_u18; endgame = EndgameOptions(), certify = :mild, workers = 1)
        @test nsingular(R_u18; counting_multiplicities = true) == 18 && nfailed(R_u18) == 0 && length(R_u18.clusters) == 1
        @test R_u18.clusters[1].multiplicity == 18 && R_u18.clusters[1].consistent
        @test R_u18.clusters[1].isolated === true && norm(R_u18.clusters[1].point) < 1.0e-13

        # 4. Rank-0 embedded pinch point on a non-reduced 1D curve (Batch 12 Issue #1):
        #    F1 = C^2*(x^2+y^2-1), F2 = C*(x+y) at C = 0, x+y = 0 (∇F1 = ∇F2 = 0):
        #    `_probe_embedded_positive_dim!` must NOT falsely report `isolated = true`.
        @var nr_x nr_y nr_p
        C_nr = nr_x^3 - nr_x * nr_y^2 + nr_y + 1
        S_nr = System(
            [C_nr^2 * (nr_x^2 + nr_y^2 - 1) + nr_p, C_nr * (nr_x + nr_y)],
            [nr_x, nr_y], [nr_p]
        )
        F_nr = InterpretedSystem(S_nr)
        c_nr = HomotopyContinuationCore.DeflationCache(S_nr, F_nr, ComplexF64[0.0])
        # Exact rank-0 point on C = 0 and x + y = 0: x = 1, y = -1 => C = 1 - 1 - 1 + 1 = 0
        r_nr = HomotopyContinuationCore.deflate_singular!(c_nr, ComplexF64[1.0 + 1.0e-5, -1.0 - 1.0e-5])
        @test r_nr.isolated == false

        # 5. Shifted large-coordinate isolated corank-2 mult-4 zero (Batch 12 Issue #2):
        #    Stage-1 LVZ Jacobian has moderate conditioning sv_rel[end] ∈ (1e-9, 1e-4];
        #    must still converge in 1 stage with `isolated = true` (not fail into stage 2/3).
        @var c4_u c4_v c4_w c4_z c4_t
        S_c4 = System(
            [
                (c4_u - 26)^2 + 1.0e-3 * (c4_v + 33)^2 + c4_t,
                (c4_v + 33)^2 + 1.0e-3 * (c4_u - 26)^2,
                c4_w - 2 * c4_u + 1.0e-2 * c4_v^2,
                c4_z + 3 * c4_v - 1.0e-2 * c4_u^2,
            ], [c4_u, c4_v, c4_w, c4_z], [c4_t]
        )
        F_c4 = InterpretedSystem(S_c4)
        c_c4 = HomotopyContinuationCore.DeflationCache(S_c4, F_c4, ComplexF64[0.0])
        pt_c4 = ComplexF64[26.0, -33.0, 52.0 - 10.89, 99.0 + 6.76]
        r_c4 = HomotopyContinuationCore.deflate_singular!(c_c4, pt_c4 .+ ComplexF64[1.0e-4, -1.0e-4, 1.0e-4, -1.0e-4])
        @test r_c4.converged && r_c4.isolated && r_c4.stages == 1
        @test norm(r_c4.x - pt_c4) < 1.0e-11

        # 6. High-winding monomial power-law convergence to origin (Batch 12 Issue #4):
        #    x1^5 * x2^3 = c, x1^2 * x2^11 = c => x1 ~ c^(8/49), x2 ~ c^(3/49) (winding 49 > 32).
        #    `_power_law_singular_limit` resolves to exact (0, 0) in power_series_endgame.
        @var pl_x pl_y pl_c
        S_pl = System([pl_x^5 * pl_y^3 - pl_c, pl_x^2 * pl_y^11 - pl_c], [pl_x, pl_y], [pl_c])
        F_pl = InterpretedSystem(S_pl)
        H_pl = ParameterHomotopy(F_pl, ComplexF64[1.0], ComplexF64[0.0])
        E_pl = Endgame(H_pl, [ComplexF64[1.0, 1.0]])
        r_pl_tr, r_pl_eg = HomotopyContinuationCore.track_endgame(E_pl, ComplexF64[1.0, 1.0])
        @test is_success(r_pl_tr) && r_pl_eg !== nothing
        @test r_pl_eg.kind === :singular && norm(r_pl_eg.x) < 1.0e-12 && r_pl_eg.steps < 500
        r_pl_def = HomotopyContinuationCore.endgame(E_pl, r_pl_tr.x, E_pl.options.boundary; defer_singular = true)
        @test r_pl_def.kind === :singular && norm(r_pl_def.x) < 1.0e-12 && r_pl_def.steps < 250

        # 7. Removable 0/0 rational pole with concurrent large multiplier (Batch 13 Issue #2):
        #    p -> 0 while another coordinate grows past 1e4 * σ; `_is_rational_denom_zero`
        #    must fire unconditionally (without the 1e4*σ ceiling) and classify `:at_infinity`.
        @var rp_x rp_lam rp_t
        S_rp = System(
            [
                (rp_x^2 - rp_t^2) / (rp_x + rp_t),
                rp_lam * (rp_x + 1.0e-6) - 1,
            ], [rp_x, rp_lam], [rp_t]
        )
        F_rp = InterpretedSystem(S_rp)
        H_rp = ParameterHomotopy(F_rp, ComplexF64[1.0], ComplexF64[0.0])
        s0_rp = [ComplexF64[1.0, 1.0 / (1.0 + 1.0e-6)]]
        R_rp = solve(H_rp, s0_rp; endgame = EndgameOptions(), certify = :mild)
        @test nat_infinity(R_rp) == 1 && nfailed(R_rp) == 0
        @test R_rp.records[1].endgame.steps < 500

        # 8. Order-5 isolated pinch singularity (Batch 13 Issue #3):
        #    `f(x, y) = (y^2 - 3x^2)^3 + x^8 + y^8`, `∇f = 0` has isolated zero at (0, 0) where
        #    |F| ~ 1e-15 in the ε = 1e-3 ball; Euler residual + trailing-SV check must keep `isolated = true`.
        @var mo_x mo_y mo_t
        f_mo = (mo_y^2 - 3 * mo_x^2)^3 + mo_x^8 + mo_y^8
        S_mo = System(
            [
                ModelKit.differentiate(f_mo, mo_x) + mo_t,
                ModelKit.differentiate(f_mo, mo_y),
            ], [mo_x, mo_y], [mo_t]
        )
        F_mo = InterpretedSystem(S_mo)
        c_mo = HomotopyContinuationCore.DeflationCache(S_mo, F_mo, ComplexF64[0.0])
        @test !HomotopyContinuationCore._probe_embedded_positive_dim!(c_mo, ComplexF64[0.0, 0.0], 1.0e-4)

        # 8b. Ultra-high-order isolated singularity with order-10 approximate curve (Al-Rashed Ex 5.8):
        #     along f1 = f2 = 0, f3 ~ x^10 ~ 1e-32 at |x| = 5e-4, so micro-step continuation out
        #     to ~0.07 is required to reject the fake positive-dimensional branch.
        @var ar_x ar_y ar_z ar_t
        S_ar = System(
            [
                (ar_x^3 + ar_z) * (ar_x^2 - ar_y) + ar_x^4 + ar_t,
                (ar_x^3 + ar_y) * (ar_x^2 - ar_z) + ar_y^3,
                (ar_x^3 + ar_z) * (ar_x^3 + ar_y) * (ar_z^2 - ar_y) + ar_z^5,
            ], [ar_x, ar_y, ar_z], [ar_t]
        )
        F_ar = InterpretedSystem(S_ar)
        c_ar = HomotopyContinuationCore.DeflationCache(S_ar, F_ar, ComplexF64[0.0])
        @test !HomotopyContinuationCore._probe_embedded_positive_dim!(c_ar, zeros(ComplexF64, 3), 1.0e-4)

        # 9. Embedded pinch point on a 2D excess plane with tiny O(ε) emergent singular value
        #    (Batch 13 Issue #4): `F = (p, (l1 - l2)*w, w^2)` in 4 vars `(p, l1, l2, w)` has a
        #    2D plane `{p = 0, w = 0}` where rank drops from 2 to 1 along the pinch `l1 == l2`;
        #    `_probe_embedded_positive_dim!` must detect `isolated = false` at `(0, 1, 1, 0)`.
        @var ep_p ep_l1 ep_l2 ep_w ep_t
        S_ep = System(
            [
                ep_p + ep_t,
                (ep_l1 - ep_l2) * ep_w + ep_w^2,
                ep_w^2,
                ep_p * ep_l1 + (ep_l1 - ep_l2) * ep_w,
            ], [ep_p, ep_l1, ep_l2, ep_w], [ep_t]
        )
        F_ep = InterpretedSystem(S_ep)
        c_ep = HomotopyContinuationCore.DeflationCache(S_ep, F_ep, ComplexF64[0.0])
        @test HomotopyContinuationCore._probe_embedded_positive_dim!(c_ep, ComplexF64[0.0, 1.0, 1.0, 0.0], 1.0e-4)

        # 10. Rational infinity early confirmation skip (Batch 13 Issue #5):
        #     `1/x - t = 0` diverges as `x = 1/t -> ∞` with `|Ẑ[1]|/‖Ẑ‖ < 1e-13`;
        #     must classify `:at_infinity` quickly without burning confirm_budget steps.
        @var ri_x ri_t
        S_ri = System([1 / ri_x - ri_t], [ri_x], [ri_t])
        F_ri = InterpretedSystem(S_ri)
        H_ri = ParameterHomotopy(F_ri, ComplexF64[1.0], ComplexF64[0.0])
        R_ri = solve(H_ri, [ComplexF64[1.0]]; endgame = EndgameOptions(), certify = :mild)
        @test nat_infinity(R_ri) == 1 && nfailed(R_ri) == 0
        @test R_ri.records[1].endgame.steps < 100
    end
    @testset "WP-A3: SystemGeometry cache, denominator valuation & ball check" begin
        @var gx gy gp
        S_poly = System([gx^2 + gy - gp, gy^2 - 1], [gx, gy], [gp])
        g1 = HomotopyContinuationCore.system_geometry(S_poly)
        g2 = HomotopyContinuationCore.system_geometry(S_poly)
        @test g1 === g2 && g1.is_polynomial && g1.n_denoms == 0

        # Rational system with denominator D(x, y) = x^2 - 1 and concurrent huge y
        S_rat3 = System([1 / (gx^2 - 1) - gp, gy - 1.0e7], [gx, gy], [gp])
        gr1 = HomotopyContinuationCore.system_geometry(S_rat3)
        gr2 = HomotopyContinuationCore.system_geometry(S_rat3)
        @test gr1 === gr2 && !gr1.is_polynomial && gr1.n_denoms == 1

        F_rat3 = InterpretedSystem(S_rat3)
        H_rat3 = ParameterHomotopy(F_rat3, ComplexF64[1.0], ComplexF64[0.0])
        E_rat3 = Endgame(H_rat3, [ComplexF64[2.0, 1.0]])
        @test E_rat3.denom_state !== nothing
        # Collapsing denominator x(c) = 1 + c at c = 1e-5 with concurrent y = 1e7 (> 1e4*σ):
        # D(x) = 2c + c^2 ~ 2e-5, Ḋ = 2(1+c) => v(D) ≈ +1.0 > 0.15 -> MUST trigger collapse!
        @test HomotopyContinuationCore.is_rational_denom_collapse(
            E_rat3, ComplexF64[1.0 + 1.0e-5, 1.0e7];
            dx_dc = ComplexF64[1.0, 0.0], c = 1.0e-5, thresh = 1.0e-4
        )
        # Same small |D| but moving AWAY from pole (dx_dc = -1 => v(D) ≈ -1.0 < 0.15) -> must NOT fire!
        @test !HomotopyContinuationCore.is_rational_denom_collapse(
            E_rat3, ComplexF64[1.0 + 1.0e-5, 1.0];
            dx_dc = ComplexF64[-1.0, 0.0], c = 1.0e-5, thresh = 1.0e-4
        )
        # Huge finite point where D ~ 1e14 >> D_ref_sigma ~ O(1) -> must NOT falsely fire!
        @test !HomotopyContinuationCore.is_rational_denom_collapse(
            E_rat3, ComplexF64[1.0e7, 1.0e7];
            dx_dc = ComplexF64[0.0, 0.0], c = 1.0e-5, thresh = 1.0e-4
        )
        # Ball-enclosure check 0 ∉ D_k(X)
        enc_bad = HomotopyContinuationCore.CDisk[HomotopyContinuationCore.CDisk(1.0 + 0im, 1.0e-6), HomotopyContinuationCore.CDisk(2.0 + 0im, 1.0e-6)]
        enc_good = HomotopyContinuationCore.CDisk[HomotopyContinuationCore.CDisk(2.0 + 0im, 1.0e-6), HomotopyContinuationCore.CDisk(2.0 + 0im, 1.0e-6)]
        @test !HomotopyContinuationCore.denom_enclosure_nonzero(E_rat3.denom_state, enc_bad, ComplexF64[0.0], nothing)
        @test HomotopyContinuationCore.denom_enclosure_nonzero(E_rat3.denom_state, enc_good, ComplexF64[0.0], nothing)
    end
    @testset "WP-A4: unified LM+Local-Euler branch probe & 3-valued LVZ deflation" begin
        # 1. Rank-0 embedded pinch on non-reduced 1D curve short-circuits at Stage 0 with dim == 1
        @var a4_x a4_y a4_p
        C_a4 = a4_x^3 - a4_x * a4_y^2 + a4_y + 1
        S_a4_nr = System(
            [C_a4^2 * (a4_x^2 + a4_y^2 - 1) + a4_p, C_a4 * (a4_x + a4_y)],
            [a4_x, a4_y], [a4_p]
        )
        c_a4_nr = HomotopyContinuationCore.DeflationCache(S_a4_nr, InterpretedSystem(S_a4_nr), ComplexF64[0.0])
        r_a4_nr = HomotopyContinuationCore.deflate_singular!(c_a4_nr, ComplexF64[1.0, -1.0])
        @test r_a4_nr.converged && r_a4_nr.isolated === false && r_a4_nr.dim == 1 && r_a4_nr.stages == 0

        # 2. 2D embedded pinch with O(ε²) emergent transverse SV (sym4x4_rank2 pattern):
        #    F = (u - v^2, (a - b)^2 * (u - v^2), (u - v^2)^2, w * (u - v^2)) in (u, v, a, b)
        #    wait: 4 vars (u, v, a, b), 4 eqs with 3D smooth locus {u = v^2} and pinch at a = b
        @var q_u q_v q_a q_b q_p
        S_quad = System(
            [
                (q_u - q_v^2) * (q_a - q_b)^2 + q_p,
                (q_u - q_v^2)^2 + (q_a - q_b)^2 * (q_u - q_v^2),
                (q_u - q_v^2) * (q_a + 1),
                (q_u - q_v^2) * (q_b - 2),
            ], [q_u, q_v, q_a, q_b], [q_p]
        )
        c_quad = HomotopyContinuationCore.DeflationCache(S_quad, InterpretedSystem(S_quad), ComplexF64[0.0])
        ok_q, d_q, x_q = HomotopyContinuationCore._probe_deflation_posdim!(c_quad, ComplexF64[1.0, 1.0, 0.5, 0.5], 1.0e-6)
        @test ok_q && d_q == 3 && abs(x_q[1] - x_q[2]^2) < 1.0e-11

        # 3. 3-valued exhaustion: exhausting max_stages on a high-mult isolated zero MUST return
        #    `isolated === nothing` and `dim === nothing` (NEVER `false`)!
        @var ex_x ex_y ex_p
        S_exh = System([ex_x^3 + ex_y^4 + ex_p, ex_x^2 * ex_y + ex_y^5], [ex_x, ex_y], [ex_p])
        c_exh = HomotopyContinuationCore.DeflationCache(S_exh, InterpretedSystem(S_exh), ComplexF64[0.0])
        r_exh = HomotopyContinuationCore.deflate_singular!(c_exh, ComplexF64[1.0e-3, -1.0e-3]; max_stages = 0)
        @test !r_exh.converged && r_exh.isolated === nothing && r_exh.dim === nothing

        # 4. Early dim >= 1 drop in targets = :isolated vs witness retention in targets = :all
        @var pd_x pd_y
        H_pd_solve, S_pd_starts = td_homotopy(
            [pd_x, pd_y],
            [pd_x^2 + pd_y^2 - 1, (pd_x^2 + pd_y^2 - 1) * (pd_x + 2pd_y)], [2, 3]
        )
        R_pd_iso = solve(H_pd_solve, S_pd_starts; targets = :isolated, certify = :mild, workers = 1)
        R_pd_all = solve(H_pd_solve, S_pd_starts; targets = :all, certify = :mild, workers = 1)
        @test is_complete(R_pd_iso) && isempty(R_pd_iso.clusters)
        @test is_complete(R_pd_all) && !isempty(R_pd_all.clusters) &&
            all(c -> c.dim == 1, R_pd_all.clusters)
    end
    @testset "WP-A5: adaptive-stride DD Hermite Puiseux (1..64) & Cauchy caps" begin
        # 1. Monomial high-winding branch x1^5*x2^3 = c, x1^2*x2^11 = c (true winding 49):
        #    unified adaptive-stride DD Hermite MUST recover true integer winding 49 (no fake w=1)!
        @var a5_x a5_y a5_c
        S_a5 = System([a5_x^5 * a5_y^3 - a5_c, a5_x^2 * a5_y^11 - a5_c], [a5_x, a5_y], [a5_c])
        H_a5 = ParameterHomotopy(InterpretedSystem(S_a5), ComplexF64[1.0], ComplexF64[0.0])
        E_a5 = Endgame(
            H_a5, [ComplexF64[1.0, 1.0]];
            endgame = EndgameOptions(:isolated, :default; confirm = :none)
        )
        r_a5_tr, r_a5_eg = HomotopyContinuationCore.track_endgame(E_a5, ComplexF64[1.0, 1.0])
        @test is_success(r_a5_tr) && r_a5_eg !== nothing
        @test r_a5_eg.kind === :singular && r_a5_eg.winding == 49
        @test norm(r_a5_eg.x) < 1.0e-12 && r_a5_eg.steps < 250

        # 2. Hard Cauchy caps: `max_unclosed_radii` & `max_total_cost` stop unclosed loops promptly
        @var c5_x c5_p
        H_c5 = ParameterHomotopy(
            InterpretedSystem(System([c5_x^33 - c5_p], [c5_x], [c5_p])),
            ComplexF64[1.0], ComplexF64[0.0]
        )
        E_cap = Endgame(
            H_c5, [ComplexF64[1.0]];
            endgame = EndgameOptions(
                :isolated, :fast; method = :cauchy,
                confirm = :none, max_unclosed_radii = 1, max_total_cost = 1_500
            )
        )
        r_cap = HomotopyContinuationCore.cauchy_endgame(E_cap, ComplexF64[0.1^(1 / 33)], 0.1)
        @test r_cap.kind === :failed && E_cap.cost_units ≤ 2_500 && E_cap.steps < 400
    end
    @testset "invalid options" begin
        H, starts = td_homotopy([x], [(x - 10)^2], [2])
        @test_throws ArgumentError Endgame(H, starts; endgame = EndgameOptions(method = :pade))
        @test_throws ArgumentError Endgame(H, starts; endgame = EndgameOptions(confirm = :suspect))
    end
end

@testset "Rational endpoint recovery" begin
    @var x p
    F = InterpretedSystem(System([1 / x - p], [x], [p]))
    H = ParameterHomotopy(F, [1.0], [2.0])
    starts = [ComplexF64[1.0]]
    thorough = EndgameOptions(:isolated, :thorough)
    @test thorough.rational_recovery_budget == 2048
    @test EndgameOptions(:isolated, :default).rational_recovery_budget == 0
    E = Endgame(H, starts; endgame = thorough, certify_level = :full)
    ds = E.denom_state
    ball = HomotopyContinuationCore.CDisk
    # Euclidean disk containment: |0.6 + 0.6im| < 1 < |0.8 + 0.8im|, |1.0 + 0im| == 1.
    @test !HomotopyContinuationCore.denom_enclosure_nonzero(ds, [ball(0.6 + 0.6im, 1.0)], H.q, nothing)
    @test HomotopyContinuationCore.denom_enclosure_nonzero(ds, [ball(0.8 + 0.8im, 1.0)], H.q, nothing)
    @test !HomotopyContinuationCore._box_excludes_zero(ball(1.0 + 0im, 1.0))
    @test HomotopyContinuationCore._box_interior_contains_zero(ball(0.6 + 0.6im, 1.0))
    @test !HomotopyContinuationCore._box_interior_contains_zero(ball(0.8 + 0.8im, 1.0))
    @test !HomotopyContinuationCore._box_interior_contains_zero(ball(1.0 + 0im, 1.0))
    @test !HomotopyContinuationCore._box_interior_contains_zero(ModelKit.NODISK)
    @test HomotopyContinuationCore.denom_enclosure_nonzero(ds, [ball(0.1)], H.q, [3.0])
    b = ds.ball_x[1]
    @test abs(BigFloat(real(b.m)) - 3 * BigFloat(0.1)) ≤ b.r

    # Supply a provisional verdict at x = 1/(2 - r). The exact target is 1/2.
    function recover(
            E; n = 1, owner = :none, ext = nothing, reason = :rational_pole,
            certify = true
        )
        r = E.options.boundary
        boundary = [ComplexF64[1 / (2 - r)] for _ in 1:n]
        bx = HomotopyContinuationCore.ExtPoint[ext for _ in 1:n]
        certs = Vector{Union{Nothing, SolutionCertificate}}(nothing, n)
        records = [PathResult(i, :success, copy(boundary[i]), 2, TrackerResult[], :ok) for i in 1:n]
        for rec in records
            HomotopyContinuationCore.set_verdict!(rec, EndgameResult(:at_infinity, rec.x, 1, NaN, NaN, r, 7, reason))
        end
        if owner !== :none
            kind = owner === :uncertified ? :regular : owner
            HomotopyContinuationCore.set_verdict!(records[1], EndgameResult(kind, ComplexF64[0.5], 1, 0.0, 1.0, 0.0, 4))
            owner === :regular && (certs[1] = only(HomotopyContinuationCore.certify(F, [records[1].x], H.q).certificates))
        end
        HomotopyContinuationCore._recover_rational_endpoints!(
            records, [E], boundary, bx, r, TrackerOptions(),
            certify ? certs : nothing
        )
        records[end], certs[end]
    end
    for reason in (:rational_pole, :step_size_too_small)
        rec, cert = recover(E; reason)
        @test is_success(rec) && rec.x ≈ [0.5]
        @test rec.endgame.confirmation === :rational_recovered && rec.endgame.steps > 7
        @test is_certified(cert) && cert.real
        @test rec.stage == 2 && rec.reverse === :ok && isempty(rec.attempts)
    end
    for owner in (:none, :regular, :uncertified, :singular)
        rec, cert = recover(E; n = 2, owner)
        @test rec.kind === :at_infinity && cert === nothing
    end
    @test first(recover(E; certify = false)).endgame.steps == 7
    @test first(recover(E; reason = :certified_infinity)).endgame.steps == 7
    @test first(recover(E; ext = HomotopyContinuationCore.ComplexQD[1 / 1.9])).endgame.steps == 7
    for eg in (
            EndgameOptions(:isolated, :fast), EndgameOptions(; confirm = :none),
            EndgameOptions(; rational_recovery_budget = 0),
        )
        e = Endgame(H, starts; endgame = eg, certify_level = :full)
        @test first(recover(e)).endgame.steps == 7
    end
    @test_throws ArgumentError Endgame(
        H, starts;
        endgame = EndgameOptions(; rational_recovery_budget = -1)
    )

    # Final certification can be pending for another path. A certifiable
    # owner of a different root must not block recovery.
    G = InterpretedSystem(System([(x^2 - p) / x], [x], [p]))
    H2 = ParameterHomotopy(G, [1.0], [2.0])
    E2 = Endgame(
        H2, [ComplexF64[-1.0], ComplexF64[1.0]];
        endgame = thorough, certify_level = :full
    )
    r = thorough.boundary
    b2 = [ComplexF64[-sqrt(2 - r)], ComplexF64[sqrt(2 - r)]]
    recs = [PathResult(i, :success, copy(b2[i]), 0, TrackerResult[], :none) for i in 1:2]
    HomotopyContinuationCore.set_verdict!(
        recs[1], EndgameResult(
            :regular, ComplexF64[-sqrt(2.0)], 1,
            0.0, 1.0, 0.0, 2
        )
    )
    HomotopyContinuationCore.set_verdict!(
        recs[2], EndgameResult(
            :at_infinity, b2[2], 1, NaN, NaN, r, 7,
            :rational_pole
        )
    )
    pending = Vector{Union{Nothing, SolutionCertificate}}(nothing, 2)
    HomotopyContinuationCore._recover_rational_endpoints!(
        recs, [E2], b2, HomotopyContinuationCore.ExtPoint[nothing, nothing],
        r, TrackerOptions(), pending
    )
    @test all(is_success, recs)
    @test all(c -> c !== nothing && is_certified(c), pending)
    @test recs[2].x ≈ [sqrt(2.0)]
end

@testset "Share chart programs across solves and keep separate workspaces" begin
    hc = HomotopyContinuationCore
    @var x y p
    S = System([p * x - 1.25, y - 2x - 1], [x, y], [p])
    spec = HomotopyContinuationCore.ChartSpec([[1, 2]], [1], ones(2))
    function bundle_for(S, q, spec)
        H = ParameterHomotopy(InterpretedSystem(S), [2.0], [q])
        HomotopyContinuationCore.make_chart_bundle(S, H, spec, TrackerOptions(); templates = HomotopyContinuationCore._solve_chart_templates(H))
    end
    # Initialize the chart expressions before checking reuse.
    bundle_for(S, 0.0, spec)
    b1 = bundle_for(S, 0.0, spec)
    b2 = bundle_for(S, 1.25, HomotopyContinuationCore.ChartSpec([[1, 2]], [1], ones(2)))
    @test b1.template === b2.template
    @test b1.F.cache !== b2.F.cache
    @test b1.tracker !== b2.tracker
    @test b1.boundary_cache !== b2.boundary_cache
    @test b1.cert_cache === b2.cert_cache === nothing
    function verdict(b, z)
        first(HomotopyContinuationCore.certify_chart_endpoint!(b, z, HomotopyContinuationCore._chart_target_params(b)))
    end
    r1 = Threads.@spawn verdict(b1, ComplexF64[0, 2])
    r2 = Threads.@spawn verdict(b2, ComplexF64[1, 3])
    @test fetch(r1) === :certified_infinity
    @test fetch(r2) === :finite_certified
    @test b1.cert_cache !== b2.cert_cache
    @test b1.F.certification_system.cache !== b2.F.certification_system.cache
    @test verdict(b1, ComplexF64[0, 2]) === :certified_infinity
    @test bundle_for(copy(S), 0.0, spec).template !== b1.template
    other = HomotopyContinuationCore.ChartSpec([[1, 2]], [1], ones(2), [1, 2])
    @test bundle_for(S, 0.0, other).template !== b1.template
    scaled = HomotopyContinuationCore.ChartSpec([[1, 2]], [1], [2.0, 1.0])
    @test bundle_for(S, 0.0, scaled).template !== b1.template
    @test verdict(b2, ComplexF64[1, 3]) === :finite_certified

    H = ParameterHomotopy(InterpretedSystem(S), [2.0], [1.25])
    templates = HomotopyContinuationCore._solve_chart_templates(H)
    @test templates === HomotopyContinuationCore._solve_chart_templates(H)
    @test templates.capacity == HomotopyContinuationCore._CHART_TEMPLATE_LIMIT
    @test_throws ArgumentError HomotopyContinuationCore.SingleFlightCache{Int, Int}(0)
    small = HomotopyContinuationCore.SingleFlightCache{Int, Int}(2)
    for i in 1:4
        @test HomotopyContinuationCore._singleflight_get!(() -> i, small, i) == i
        @test length(small.data) == min(i, 2)
    end
    ModelKit.with_arena() do
        @test templates !== HomotopyContinuationCore._solve_chart_templates(H)
    end
    @test templates === HomotopyContinuationCore._solve_chart_templates(H)
    ModelKit.unique_variable(:chart_test)
    @test templates !== HomotopyContinuationCore._solve_chart_templates(H)
end

@testset "Two-node winding errors match generic Hermite interpolation" begin
    hc = HomotopyContinuationCore
    rng = MersenneTwister(574)
    cs = [0.1 * 0.25^k for k in 0:18]
    for n in (1, 4, 11, 33)
        zs = [hc.ComplexDF64.(randn(rng, ComplexF64, n)) for c in cs]
        dzs = [hc.ComplexDF64.(randn(rng, ComplexF64, n) ./ c) for c in cs]
        work = similar(zs[1])
        for j in (3, 10, 19), μ in 1:HomotopyContinuationCore.WINDING_BASE
            Δ = HomotopyContinuationCore._adaptive_stride(μ, j, 2)
            pred = HomotopyContinuationCore._hermite_dd_eval(cs, zs, dzs, (j - 2Δ, j - Δ), μ, HomotopyContinuationCore.s_of_dd(cs[j], μ))
            @test isequal(
                HomotopyContinuationCore._winding_error!(work, cs, zs, dzs, j, Δ, μ),
                Float64(maximum(abs, pred .- zs[j]))
            )
        end
    end
end
