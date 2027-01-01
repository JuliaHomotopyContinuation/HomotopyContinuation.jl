# a system type `certify` does not know (certifiable returns nothing)
struct OpaqueSystem{S}
    F::S
end

@testset "Target parameters without a starting parameter vector" begin
    @var x y a b c
    F = System([x^2 + y^2 - 1, a * x + b * y + c]; parameters = [a, b, c])
    start = [-0.6 - 0.8im, -1.2 + 0.4im]
    opts = (; seed = 41, show_progress = false)
    R = solve(F, start; target_parameters = [1, 2, 3], opts...)
    @test nsolutions(R) == 2
    @test all(q -> norm(F(q, [1, 2, 3]), Inf) < 1.0e-10, solutions(R))
    @test verify_solution_completeness(F, solutions(R), [1, 2, 3]) === true

    A = System([x^2 - a], [x], [a])
    it = solve(InterpretedSystem(A), [[2.0]]; target_parameters = [4.0], iterator_only = true, opts...)
    @test sort(only.(collect(real_solutions(it)))) ≈ [-2, 2]
    @test only(solutions(solve(A, [1.0]; p₁ = [1.0], target_parameters = [4.0], opts...))) ≈ [2]
    @test_throws ArgumentError solve(A, [1.0]; start_parameters = [1.0], opts...)
    @test_throws ArgumentError solve(System([x^2 - 4]), [2.0]; target_parameters = [4.0], opts...)
end

@testset "Parameter homotopies need enough equations in each coordinate system" begin
    @var x y z u v a b
    opts = (; p₁ = [1, 0], p₀ = [2, 4], show_progress = false)
    F = System([x^2 - a], [x, y], [a, b])
    @test_throws FiniteException(1) solve(F, [[1, 1]]; opts...)
    P = System([x * y + (b - a) * z^2], [x, y, z], [a, b])
    @test_throws FiniteException(1) solve(P, [[1, 1, 1]]; opts...)
    @test_throws FiniteException(2) solve(P, [[1, 1, 1]]; projective = false, opts...)
    M = System([x * y - a * u * v]; parameters = [a, b], variable_groups = [[x, u], [y, v]])
    @test_throws FiniteException(1) solve(M, [[1, 1, 1, 1]]; opts...)
    @test_throws FiniteException(1) total_degree(System([x^2 + y^2 - z^2], [x, y, z]))
end

@testset "boundary finish preserves sheet order" begin
    # ±A/D² never meet on the real path. Both have zero first three derivatives
    # at p=0, but each reaches its opposite at p=1/2 and p=1. A half-chord from
    # the boundary can therefore have zero Newton correction on the wrong sheet.
    @var x p
    function curve(t)
        w = t * (3 - 2t)
        u, v = w^4, (1 - w)^4
        (v^2 - u^2 + 4im * u * v, (u + v)^2)
    end
    a, d = curve(p)
    F = InterpretedSystem(System([(d * x)^2 - a^2]; variables = [x], parameters = [p]))
    a₀, d₀ = curve(big(-9))
    s = ComplexF64(a₀ // d₀)
    for forcing in (false, true)
        R = solve(
            ParameterHomotopy(F, [-9], [1]), [[s], [-s]];
            endgame = EndgameOptions(boundary_forcing = forcing), certify = :full
        )
        @test [only(r.x) for r in R.records] ≈ [-1, 1]
        @test ndistinct_certified(R.certification) == 2
    end
end

@testset "permuted block-local system" begin
    @var x[1:3] y[1:3] z[1:3] p
    vars = vcat(x, y, z); perm = [7, 1, 4, 8, 2, 5, 9, 3, 6]
    lifted(X, t) = vcat(X, [sum(X) + t * a for a in X], [sum(j * X[j] for j in 1:3) + t * a^2 for a in X])
    vals = lifted(x, p)
    eqs = Expression[]
    for i in 1:3
        u, v, q = y[i] - vals[3 + i], z[i] - vals[6 + i], x[i]^2 - (1 + i * p)^2
        append!(eqs, [u + v + q, p * u + v, 2u - 3v + q])
    end
    F = InterpretedSystem(System(eqs[[4, 2, 6, 7, 8, 1, 3, 9, 5]]; variables = vars[perm], parameters = [p]))
    points(t) = [
        ComplexF64.(lifted([s[i] * (1 + i * t) for i in 1:3], t)[perm])
            for s in vec(collect(Iterators.product(ntuple(_ -> (-1, 1), 3)...)))
    ]
    withenv("HC_SCHUR" => "1") do
        t = 0.25 + 0.375im
        R = solve(ParameterHomotopy(F, [0], [t]), points(0); certify = :full)
        @test ndistinct_certified(R.certification) == 8
        @test all(r.x ≈ truth for (r, truth) in zip(R.records, points(t)))
    end
end

@testset "solve" begin
    @var x y a b
    F = System([x^2 + y^2 - a, x * y - b], [x, y], [a, b])
    p, q = ComplexF64[5, 2], ComplexF64[3 + 1im, -1 + 0.5im]
    S = [ComplexF64[1, 2], ComplexF64[2, 1], ComplexF64[-1, -2], ComplexF64[-2, -1]]
    H = ParameterHomotopy(InterpretedSystem(F), p, q)

    # defaults: β_τ = 0.8 first pass, endgame, mild certification
    R = solve(H, S)
    @test is_complete(R)
    @test length(solutions(R)) == 4
    @test all(x -> norm(F(x, q)) < 1.0e-12, solutions(R))
    @test all(r -> r.kind === :regular, R.records)
    @test ndistinct_certified(R.certification) == 4
    @test all(r -> r.stage == 0 && length(r.attempts) == 1 && r.reverse === :none, R.records)
    # opaque non-InterpretedSystem needs certify = :none
    @test_throws ArgumentError solve(ParameterHomotopy(OpaqueSystem(F), p, q), S)
    # certification in Arb where the balls do not suffice
    R = solve(H, S; certify = :full)
    @test is_complete(R) && ncertified(R.certification) == 4
    @test ndistinct_certified(R.certification) == 4

    # argument errors
    @test_throws ArgumentError solve(H, S; verify = :some)
    @test_throws ArgumentError solve(H, S; certify = :strict)
    @test_throws ArgumentError solve(H, S; normalize_path = :line)

    # failed first pass: every path is tracked again, then checked by tracking back
    R = solve(H, S; options = TrackerOptions(max_steps = 3))
    @test all(r -> r.attempts[1].status === :max_steps, R.records)
    @test is_complete(R)
    @test all(r -> r.stage == 1 && r.reverse === :ok, R.records)
    # a failed path gets one retrack, not one per stage
    R = solve(
        H, S; options = TrackerOptions(max_steps = 2),
        retrack = (TrackerOptions(max_steps = 3), TrackerOptions())
    )
    @test all(r -> length(r.attempts) == 2, R.records) && !any(is_success, R.records)

    # two starts on the same path: the conflict cannot be resolved by retracking, so it is
    # reported, the set is not called complete, and solutions lists the point once
    R = solve(
        H, [S; [S[1]]]; options = TrackerOptions(),
        endgame = nothing, expected = 4
    )
    @test R.conflicts == [[1, 5]]
    # stage 1 equals the first pass: skipped, the two members are tracked at stage 2
    @test [length(r.attempts) for r in R.records] == [2, 1, 1, 1, 2]
    @test R.records[1].stage == R.records[5].stage == 2
    @test !is_complete(R)
    @test length(solutions(R)) == 4
    # with the endgame and no retrack stages, the conflict is reported the same way
    R = solve(H, [S; [S[1]]]; retrack = ())
    @test R.conflicts == [[1, 5]] && !is_complete(R) && length(solutions(R)) == 4
    # Workers must preserve start order and reconcile duplicates across partitions.
    # Repeat start 2 as path 5 (different tasks with two workers).
    R = solve(H, [S; [S[2]]]; workers = 2, retrack = ())
    @test R.conflicts == [[2, 5]] && ndistinct_certified(R.certification) == 4
    @test getfield.(R.records, :start) == 1:5

    # no start solutions: an empty result
    for eg in (nothing, EndgameOptions())
        R = solve(H, Vector{ComplexF64}[]; endgame = eg)
        @test isempty(R.records) && isempty(solutions(R))
        @test ncertified(R.certification) == 0
    end

    # a lone endpoint the duplicate detector cannot decide: y is 0 at two of the three zeros,
    # so its weight is tiny and the zero (1, 3) is "unconverged" by the estimate. solve
    # certifies it (whatever `certify` says), so the set is complete
    @var u v c d
    G = System([u^3 - c, v - d * (u^2 + u + 1)], [u, v], [c, d])
    Hl = ParameterHomotopy(InterpretedSystem(G), ComplexF64[1, 0], ComplexF64[1, 1])
    Sl = [ComplexF64[cis(2π * k / 3), 0] for k in 0:2]
    for eg in (nothing, EndgameOptions()), cert in (:none, :mild)
        R = solve(Hl, Sl; endgame = eg, certify = cert)
        @test isempty(R.unsure) && is_complete(R) && length(solutions(R)) == 3
        @test duplicates!(G, solutions(R), [1, 1]).unconverged ==
            [findfirst(x -> abs(x[2] - 3) < 1.0e-12, solutions(R))]
    end

    # certification of the solution set (rigorous, set-level)
    # without endgame and certification: tracked straight to t = 1
    R = solve(H, S; endgame = nothing, certify = :none)
    @test is_complete(R) && R.certification === nothing

    @testset "endgame" begin
        # total-degree homotopy as a parameter homotopy (see endgame_test.jl)
        function td(f, degs)
            n = length(degs)
            @var u[1:n] c[1:n] d[1:n]
            G = System([c[i] * f(u)[i] + d[i] * (u[i]^degs[i] - 1) for i in 1:n], u, [c; d])
            γ = cis.(2π .* rand(MersenneTwister(1234), n))
            H = ParameterHomotopy(InterpretedSystem(G), ComplexF64[zeros(n); γ], ComplexF64[ones(n); zeros(n)])
            roots = [cis.(2π .* (0:(k - 1)) ./ k) for k in degs]
            (H, vec([collect(ComplexF64, s) for s in Iterators.product(roots...)]))
        end
        # Griewank–Osborne: a triple root at 0 (one cycle of winding number 3), 3 at infinity
        H, S = td(u -> [29 // 16 * u[1]^3 - 2u[1] * u[2], u[1]^2 - u[2]], [3, 2])
        R = solve(H, S; endgame = EndgameOptions())
        @test (nregular(R), nsingular(R; counting_multiplicities = true), nat_infinity(R), nfailed(R)) == (0, 3, 3, 0)
        @test length(R.clusters) == 1
        @test R.clusters[1].multiplicity == 3 && R.clusters[1].windings == [3, 3, 3]
        @test R.clusters[1].consistent && R.clusters[1].isolated === true
        @test norm(R.clusters[1].point) < 1.0e-13
        @test all(r -> r.kind === :singular ? r.cluster == 1 : r.cluster == 0, R.records)
        @test is_complete(R) && isempty(solutions(R))
        # a triple root and a regular zero 0.01 apart wind as one 4-cycle down to r ≈ 1e-8
        # (#574): the 3 singular paths form a complete 3-cycle, the 4th path is regular
        H, S = td(u -> [u[1]^3 * (u[1] - 0.01)], [4])
        R = solve(H, S)
        @test (nregular(R), nsingular(R; counting_multiplicities = true), nat_infinity(R), nfailed(R)) == (1, 3, 0, 0)
        @test length(R.clusters) == 1 && R.clusters[1].windings == [3, 3, 3]
        @test is_complete(R) && abs(only(only(solutions(R))) - 0.01) < 1.0e-12
        # stress test sparse6: 8 regular, 10 at infinity. The confirmation of diverging
        # paths 3, 5, 13, 14, 16, 18 tracked onto other paths' zeros (12 "regular") and
        # the retrack stages did not separate them
        H, S = td(
            u -> [
                (-1.6179540609110024 + 0.6713719975048097im) +
                    (-0.32518049588299974 + 1.5672078993056653im) * u[1] * u[3] +
                    (0.35747435956695733 - 0.47369042949303075im) * u[2] * u[3] +
                    (1.189897532408315 + 1.8870799910222003im) * u[3]^2,
                (-0.08359612723768882 + 1.0888614178076117im) +
                    (1.1459210379156386 - 0.866744281997398im) * u[1]^2 * u[2] +
                    (-0.9933824988174438 + 1.969196169760589im) * u[1]^3 +
                    (0.1224822186034498 + 0.2899249440528922im) * u[1] * u[3],
                (-0.8744377512964386 - 0.10342056816820744im) +
                    (0.4248526573305612 - 0.08751114452197815im) * u[1] * u[3]^2 +
                    (-1.3504535606020072 + 0.0732522567310765im) * u[1]^2 +
                    (0.17302006113631987 - 0.9041354372078858im) * u[1],
            ], [2, 3, 3]
        )
        R = solve(H, S)
        @test (nregular(R), nsingular(R; counting_multiplicities = true), nat_infinity(R), nfailed(R)) == (8, 0, 10, 0)
        @test is_complete(R)
        # parameters that change by up to 1e30 relative to their targets: solve runs through
        # a generic intermediate point (normalize), with the same records and counts
        # start: decoupled, z² = 1 and w² = 1 (c₂ = c₅ = 0); target z² + w = 1, w² + z = 1
        # has the 4 regular zeros w ∈ {0, 1, (-1 ± √5)/2}, z = 1 - w²
        @var z w c[1:6]
        G = InterpretedSystem(
            System(
                [c[1] * z^2 + c[2] * w - c[3], c[4] * w^2 + c[5] * z - c[6]],
                [z, w], c
            )
        )
        p = ComplexF64[1.0e30, 0, 1.0e30, 1, 0, 1]
        H = ParameterHomotopy(G, p, ones(ComplexF64, 6))
        starts = [ComplexF64[a, b] for a in (1, -1) for b in (1, -1)]
        R = solve(H, starts)
        @test R.normalized === :two_stage
        @test nregular(R) == 4 && is_complete(R)
        @test [r.start for r in R.records] == 1:4
        @test solve(H, starts; normalize = Inf).normalized === :none
        # bidirectional normalization trigger: |q| >> |p| (with p != 0) also normalizes
        p_small = ComplexF64[1.0e-8, 0, 1.0e-8, 1, 0, 1]
        R_up = solve(ParameterHomotopy(G, p_small, ones(ComplexF64, 6)), starts)
        @test R_up.normalized === :two_stage && nregular(R_up) == 4 && is_complete(R_up)
        # every path fails the first stage: the records keep those failures
        o = TrackerOptions(max_steps = 2)
        Rf = solve(H, starts; options = o, retrack = (o,))
        @test [r.start for r in Rf.records] == 1:4 && nfailed(Rf) == 4 && !is_complete(Rf)
        @test all(r -> r.kind === :failed && r.status === :max_steps, Rf.records)
        # the geometric parameter path instead, in one stage: the same 4 zeros, and every
        # path tracks back to its start along the same curve
        Rg = solve(H, starts; normalize_path = :geometric, verify = :all)
        @test Rg.normalized === :geometric
        @test nregular(Rg) == 4 && is_complete(Rg)
        @test all(r -> r.reverse === :ok, Rg.records)
        @test all(
            r -> r.reverse === :ok, solve(
                H, starts; normalize_path = :geometric,
                verify = :all, endgame = nothing
            ).records
        )
        @test all(
            x -> any(y -> norm(x - y) < 1.0e-8, [r.x for r in R.records]),
            [r.x for r in Rg.records]
        )
        # two regular solutions, two at infinity; expected regular count
        H, S = td(
            u -> [
                2.3u[1]^2 + 1.2u[2]^2 + 3u[1] - 2u[2] + 3,
                2.3u[1]^2 + 1.2u[2]^2 + 5u[1] + 2u[2] - 5,
            ], [2, 2]
        )
        R = solve(H, S; endgame = EndgameOptions(), expected = 2, certify = :mild)
        @test (nregular(R), nsingular(R; counting_multiplicities = true), nat_infinity(R), nfailed(R)) == (2, 0, 2, 0)
        @test is_complete(R)
        @test ndistinct_certified(R.certification) == 2
        # Valuation-guided projective chart + Krawczyk boundary proof certifies both
        # diverging paths at infinity rigorously (0 unconfirmed).
        @test nunconfirmed(R) == 0
        @test count(
            r -> r.kind === :at_infinity && r.endgame.confirmation === :certified_infinity,
            R.records
        ) == 2
        # A skipped check and a check that exhausts its budget are both unresolved.
        Rs = solve(
            H, S; endgame = EndgameOptions(finish_budget = 1, confirm_budget = 2, confirm = :finite),
            expected = 2, certify = :mild
        )
        @test nunconfirmed(Rs) == 2
        @test count(
            r -> r.kind === :at_infinity && r.endgame.confirmation === :unconfirmed_infinity,
            Rs.records
        ) == 2
        Ru = solve(
            H, S; endgame = EndgameOptions(finish_budget = 1, confirm_budget = 2),
            expected = 2, certify = :mild
        )
        @test nunconfirmed(Ru) == 2
        @test count(
            r -> r.kind === :at_infinity && r.endgame.confirmation === :max_steps,
            Ru.records
        ) == 2
        @test !is_complete(solve(H, S; endgame = EndgameOptions(), expected = 3))
        # without endgame nothing changes: the kinds stay :none
        @test all(
            r -> r.kind === :none && r.endgame === nothing,
            solve(H, S; endgame = nothing).records
        )
    end
end

@testset "non-polynomial system above Float64" begin
    # sin, exp, cos in double-double residuals (they threw before), and exp(x) as a factor
    # of a product of three terms (the tape builder threw on E^x)
    @var x y p[1:2]
    F = InterpretedSystem(
        System(
            [x^2 - p[1] + 0.1 * sin(x * y), y^2 - p[2] + 0.1 * exp(x) * cos(y)];
            variables = [x, y], parameters = p
        )
    )
    p₀, p₁ = [1.3 + 0.2im, 0.7 - 0.5im], [-0.4 + 1.1im, 0.9 + 0.3im]
    S = [[s * sqrt(p₀[1]), t * sqrt(p₀[2])] for s in (1, -1) for t in (1, -1)]
    u, U = zeros(ComplexF64, 2), zeros(ComplexF64, 2, 2)
    for s in S, _ in 1:20 # Newton onto F at p₀
        evaluate_and_jacobian!(u, U, F, s, p₀)
        s .-= U \ u
    end
    H = ParameterHomotopy(F, p₀, p₁)
    T = Tracker(H; options = TrackerOptions(residual = :double_double))
    rs = [track(T, s) for s in S]
    @test all(is_success, rs)
    R = solve(H, S)
    @test is_complete(R) && length(solutions(R)) == 4
    @test ndistinct_certified(R.certification) == 4
    @test all(z -> any(r -> norm(r.x - z) < 1.0e-10, rs), solutions(R))
end

@testset "workers determinism with endgame and singular clusters" begin
    @var x y a[1:2] b[1:2]
    # Griewank-Osborne (3 singular in 3-cycle, 3 at infinity) + a regular case
    G = InterpretedSystem(
        System(
            [
                a[1] * (29 // 16 * x^3 - 2x * y) + b[1] * (x^3 - 1),
                a[2] * (x^2 - y) + b[2] * (y^2 - 1),
            ], [x, y], [a; b]
        )
    )
    γ = cis.(2π .* rand(MersenneTwister(1234), 2))
    H = ParameterHomotopy(G, ComplexF64[0, 0, γ[1], γ[2]], ComplexF64[1, 1, 0, 0])
    starts = vec([ComplexF64[cis(2π * j / 3), cis(2π * k / 2)] for j in 0:2, k in 0:1])
    R1 = solve(H, starts; workers = 1)
    R2 = solve(H, starts; workers = 2)
    @test length(R1.records) == length(R2.records)
    for (r1, r2) in zip(R1.records, R2.records)
        @test (r1.start, r1.status, r1.kind, r1.winding, r1.cluster, r1.stage, r1.reverse) ==
            (r2.start, r2.status, r2.kind, r2.winding, r2.cluster, r2.stage, r2.reverse)
        @test isequal(r1.x, r2.x)
    end
    @test R1.conflicts == R2.conflicts && R1.unsure == R2.unsure
    @test length(R1.clusters) == length(R2.clusters) == 1
    @test R1.clusters[1].members == R2.clusters[1].members
    @test R1.clusters[1].windings == R2.clusters[1].windings
end

@testset "batch tracker and multi-worker bitwise determinism (>= 64 paths)" begin
    # 64-path system spanning multiple BATCH_CHUNK=48 chunks, testing InterpretedSystem
    # with and without endgame, verify=:all, and workers = 1, 2, 4.
    @var x[1:3] c[1:3] d[1:3]
    eqs = [
        c[1] * (x[1]^4 - x[2] - 1) + d[1] * (x[1]^4 - 1),
        c[2] * (x[2]^4 - x[3] - 2) + d[2] * (x[2]^4 - 1),
        c[3] * (x[3]^4 - x[1] - 3) + d[3] * (x[3]^4 - 1),
    ]
    S = System(eqs, x, [c; d])
    γ = cis.(2π .* rand(MersenneTwister(2025), 3))
    p0 = ComplexF64[0, 0, 0, γ[1], γ[2], γ[3]]
    p1 = ComplexF64[1, 1, 1, 0, 0, 0]
    r4 = [cis(2π * k / 4) for k in 0:3]
    starts = vec([ComplexF64[a, b, e] for a in r4, b in r4, e in r4]) # 64 starts

    for F_ctor in (InterpretedSystem,)
        H = ParameterHomotopy(F_ctor(S), p0, p1)
        R1 = solve(H, starts; workers = 1, verify = :all, certify = :mild)
        @test is_complete(R1) && nregular(R1) == 64 && ndistinct_certified(R1.certification) == 64
        @test all(r -> r.reverse === :ok, R1.records)
        for nw in (2, 4)
            Rn = solve(H, starts; workers = nw, verify = :all, certify = :mild)
            @test length(Rn.records) == 64
            for (r1, r2) in zip(R1.records, Rn.records)
                @test (r1.start, r1.status, r1.kind, r1.winding, r1.cluster, r1.stage, r1.reverse) ==
                    (r2.start, r2.status, r2.kind, r2.winding, r2.cluster, r2.stage, r2.reverse)
                @test isequal(r1.x, r2.x)
                @test length(r1.attempts) == length(r2.attempts)
                @test (
                    r1.attempts[1].accepted_steps, r1.attempts[1].rejected_steps,
                    r1.attempts[1].factorizations, r1.attempts[1].solves,
                ) ==
                    (
                    r2.attempts[1].accepted_steps, r2.attempts[1].rejected_steps,
                    r2.attempts[1].factorizations, r2.attempts[1].solves,
                )
            end
            @test R1.conflicts == Rn.conflicts && R1.unsure == Rn.unsure
            @test R1.certification.classes == Rn.certification.classes
        end
    end

    # Also test endgame = nothing + parallel certify with workers = 2
    H_int = ParameterHomotopy(InterpretedSystem(S), p0, p1)
    Rn1 = solve(H_int, starts; endgame = nothing, workers = 1, certify = :mild)
    Rn2 = solve(H_int, starts; endgame = nothing, workers = 2, certify = :mild)
    @test is_complete(Rn1) && ndistinct_certified(Rn1.certification) == 64
    for (r1, r2) in zip(Rn1.records, Rn2.records)
        @test isequal(r1.x, r2.x)
    end
    @test Rn1.certification.classes == Rn2.certification.classes

    # Row/column scaling hook (`batch_eval_system` + `batch_scaling`) matches plain
    mutable struct TestScaledBatch{S}
        F::S
        c::Vector{Float64}
        d::Vector{Float64}
    end
    HomotopyContinuation.LA.batch_eval_system(G::TestScaledBatch) = HomotopyContinuation.LA.batch_eval_system(G.F)
    HomotopyContinuation.LA.batch_scaling(G::TestScaledBatch) = (G.c, G.d)
    HomotopyContinuation.worker_system(G::TestScaledBatch) = TestScaledBatch(HomotopyContinuation.worker_system(G.F), G.c, G.d)
    Base.size(G::TestScaledBatch) = size(G.F)
    ModelKit.parameters(G::TestScaledBatch) = ModelKit.parameters(G.F)
    function ModelKit.evaluate_and_jacobian!(u, U, G::TestScaledBatch, y, p = nothing)
        ModelKit.evaluate_and_jacobian!(u, U, G.F, G.d .* y, p)
        u .*= G.c; U .*= G.c; U .*= transpose(G.d)
        nothing
    end
    function ModelKit.evaluate!(u, G::TestScaledBatch, y, p = nothing)
        ModelKit.evaluate!(u, G.F, G.d .* y, p)
        u .*= G.c
        u
    end
    function ModelKit.taylor!(u, v::Val, G::TestScaledBatch, ty::ModelKit.TaylorVector, p; kw...)
        ModelKit.taylor!(u, v, G.F, typeof(ty)(ty.data .* transpose(G.d)), p; kw...)
        u .*= G.c
        u
    end
    c_sc = [1.0e3, 1.0e-2, 1.0e2]
    d_sc = [1.0e-3, 1.0e2, 1.0e-1]
    Gs = TestScaledBatch(InterpretedSystem(S), c_sc, d_sc)
    Hs = ParameterHomotopy(Gs, p0, p1)
    starts_s = [s ./ d_sc for s in starts]
    Rs = solve(Hs, starts_s; workers = 2, verify = :all, certify = :none)
    @test is_complete(Rs) && nregular(Rs) == 64
    @test all(r -> r.reverse === :ok, Rs.records)
    R_plain = solve(H_int, starts; verify = :all, certify = :none)
    for (r1, r2) in zip(R_plain.records, Rs.records)
        @test norm(r1.x .- d_sc .* r2.x) < 1.0e-11
    end

    # Scaled wrapper preserves projective charts (certified-at-infinity + huge finite roots)
    # and LVZ deflation (`isolated === true`) identically to unwrapped InterpretedSystem
    @var px py pp
    S_huge = System([pp * px - 1 + 1.0e-10 * py, py - 1 - pp], [px, py], [pp])
    G_huge = TestScaledBatch(InterpretedSystem(S_huge), [1.0e3, 1.0e-3], [1.0e-3, 1.0e3])
    s_huge = ComplexF64[1.0 - 2.0e-10, 2.0]
    E_huge = Endgame(
        ParameterHomotopy(G_huge, ComplexF64[1.0], ComplexF64[1.0e-25]),
        [s_huge ./ G_huge.d]
    )
    @test E_huge.poly_sys !== nothing && E_huge.coord_scale == G_huge.d
    _, r_huge = track_endgame(E_huge, s_huge ./ G_huge.d)
    @test r_huge.kind === :regular
    @test abs((G_huge.d[1] * r_huge.x[1]) / ((1.0 - 1.0e-10) * 1.0e25) - 1) < 1.0e-10
    @test abs(G_huge.d[2] * r_huge.x[2] - 1.0) < 1.0e-10

    G_inf = TestScaledBatch(
        InterpretedSystem(System([pp * px - 1, py - 1 - pp], [px, py], [pp])),
        [1.0e-2, 1.0e3], [1.0e3, 1.0e-3]
    )
    E_inf = Endgame(
        ParameterHomotopy(G_inf, ComplexF64[1.0], ComplexF64[0.0]),
        [ComplexF64[1.0, 2.0] ./ G_inf.d]
    )
    _, r_inf = track_endgame(E_inf, ComplexF64[1.0, 2.0] ./ G_inf.d)
    @test r_inf.kind === :at_infinity && r_inf.confirmation === :certified_infinity

    # Scaled Griewank-Osborne: LVZ deflation runs on Scaled wrapper and matches plain
    @var u v a[1:2] b[1:2]
    Fgo = InterpretedSystem(
        System(
            [
                a[1] * (29 // 16 * u^3 - 2u * v) + b[1] * (u^3 - 1),
                a[2] * (u^2 - v) + b[2] * (v^2 - 1),
            ], [u, v], [a; b]
        )
    )
    γ2 = cis.(2π .* rand(MersenneTwister(1234), 2))
    Hgo = ParameterHomotopy(Fgo, ComplexF64[0, 0, γ2[1], γ2[2]], ComplexF64[1, 1, 0, 0])
    Sgo = vec([ComplexF64[cis(2π * j / 3), cis(2π * k / 2)] for j in 0:2, k in 0:1])
    Rgo_p = solve(Hgo, Sgo; certify = :none)
    Ggo = TestScaledBatch(Fgo, [1.0e3, 1.0e-3], [1.0e-3, 1.0e3])
    Rgo_s = solve(ParameterHomotopy(Ggo, Hgo.p, Hgo.q), [s ./ Ggo.d for s in Sgo]; certify = :none)
    @test length(Rgo_s.clusters) == length(Rgo_p.clusters) == 1
    @test Rgo_s.clusters[1].isolated === true
    @test Rgo_s.clusters[1].multiplicity == Rgo_p.clusters[1].multiplicity == 3
    @test norm(Ggo.d .* Rgo_s.clusters[1].point) < 1.0e-13
    @test nat_infinity(Rgo_s) == nat_infinity(Rgo_p) == 3
    @test [r.kind for r in Rgo_s.records] == [r.kind for r in Rgo_p.records]

    # Scale-invariant singular clustering (`clusters` with `σ`) and outlier robustness
    pts_plain = [
        ComplexF64[1.0e-6, 16.0im],
        ComplexF64[1.0e-6, -16.0im],
        ComplexF64[1.0e-6, 1.0e20],
        ComplexF64[1.0e-6 + 1.0e-12, 16.0im + 1.0e-8],
    ]
    d_cl = [1.0e-3, 1.0e3]
    pts_sc = [p ./ d_cl for p in pts_plain]
    σ_plain = HomotopyContinuation.HCCore._median_scale(pts_plain)
    σ_sc = HomotopyContinuation.HCCore._median_scale(pts_sc)
    @test HomotopyContinuation.HCCore.clusters(pts_plain, collect(1:4); rtol = 1.0e-5, σ = σ_plain) == [[1, 4]]
    @test HomotopyContinuation.HCCore.clusters(pts_sc, collect(1:4); rtol = 1.0e-5, σ = σ_sc) == [[1, 4]]

    # Post-deflation cluster merge: two pre-deflation split clusters near triple root (0,0)
    Ego = Endgame(Hgo, Sgo)
    recs_go = [
        PathResult(
            i, :singular, ComplexF64[0, 0], 0, TrackerResult[], :none, :singular, 3,
            i <= 2 ? 1 : 2, nothing
        ) for i in 1:3
    ]
    split_cl = [
        SingularCluster([1, 2], ComplexF64[2.0e-4, 1.0e-5], 2, [3, 3], false, nothing),
        SingularCluster([3], ComplexF64[-2.0e-4, -1.0e-5], 1, [3], false, nothing),
    ]
    merged_cl = HomotopyContinuation.HCCore.deflate_clusters!(split_cl, recs_go, Ego, 1.0e-4)
    @test length(merged_cl) == 1
    @test merged_cl[1].members == [1, 2, 3] && merged_cl[1].consistent && merged_cl[1].isolated === true
    @test norm(merged_cl[1].point) < 1.0e-13
    @test all(r -> r.cluster == 1, recs_go)

    # Semiregular positive-dim cluster: deflate_clusters! keeps 16-digit polished point while
    # recording isolated === false.
    @var su sv sp
    F_semi = InterpretedSystem(
        System(
            [su^2 + sv^2 - 1 + sp, (su^2 + sv^2 - 1) * (su + 2sv) + sp],
            [su, sv], [sp]
        )
    )
    E_semi = Endgame(
        ParameterHomotopy(F_semi, ComplexF64[1.0], ComplexF64[0.0]),
        [ComplexF64[1.0, 0.0]]
    )
    recs_semi = [
        PathResult(
            1, :singular, ComplexF64[0.6 + 1.0e-3, 0.8 - 1.0e-3], 0, TrackerResult[],
            :none, :singular, 2, 1, nothing
        ),
    ]
    cl_semi = [SingularCluster([1], ComplexF64[0.6 + 1.0e-3, 0.8 - 1.0e-3], 1, [2], false, nothing)]
    out_semi = HomotopyContinuation.HCCore.deflate_clusters!(cl_semi, recs_semi, E_semi, 1.0e-4)
    @test length(out_semi) == 1 && out_semi[1].isolated === false
    @test abs(out_semi[1].point[1]^2 + out_semi[1].point[2]^2 - 1) < 1.0e-14

    # Sub-Float64 root cluster (Imbach-Pan-Yap family): z1^10 - (s*z1 - 1)^4 = 0, z2^2*z1^2 - 1 = 0
    # At s = 2^24, 8 roots sit in a cluster of relative radius 2^-60 (below Float64 eps = 2^-53)
    # around z1 = 2^-24; tracking must preserve extended precision across stages/endgame and
    # certify all 20 roots as rigorously distinct via Arb enclosures.
    @var cz1 cz2 cs
    F_cl = InterpretedSystem(
        System(
            [cz1^10 - (cs * cz1 - 1)^4, cz2^2 * cz1^2 - 1],
            [cz1, cz2], [cs]
        )
    )
    p0_val = ComplexF64(0.37 + 0.51im)
    p0_cl = ComplexF64[p0_val]
    p1_cl = ComplexF64[Float64(2^24)]
    # Exact roots of z1^10 - (p0_val * z1 - 1)^4 = 0 via 10×10 companion matrix
    C_comp = zeros(ComplexF64, 10, 10)
    for k in 1:9
        C_comp[k + 1, k] = 1.0
    end
    C_comp[1, 10] = 1.0
    C_comp[2, 10] = -4.0 * p0_val
    C_comp[3, 10] = 6.0 * p0_val^2
    C_comp[4, 10] = -4.0 * p0_val^3
    C_comp[5, 10] = p0_val^4
    S0_cl = Vector{ComplexF64}[]
    for z1k in eigvals(C_comp)
        for sgn in (1.0, -1.0)
            push!(S0_cl, ComplexF64[z1k, sgn / z1k])
        end
    end
    H_cl = ParameterHomotopy(F_cl, p0_cl, p1_cl)
    R_cl1 = solve(H_cl, S0_cl; endgame = EndgameOptions(), certify = :mild, workers = 1)
    @test is_complete(R_cl1)
    @test nregular(R_cl1) == 20 && nfailed(R_cl1) == 0
    @test isempty(R_cl1.conflicts) && isempty(R_cl1.unsure)
    @test ncertified(R_cl1.certification) == 20
    @test ndistinct_certified(R_cl1.certification) == 20
    @test isempty(R_cl1.certification.undecided)
    R_cl2 = solve(H_cl, S0_cl; endgame = EndgameOptions(), certify = :mild, workers = 2)
    @test all(
        i -> R_cl1.records[i].x == R_cl2.records[i].x &&
            R_cl1.records[i].x_ext == R_cl2.records[i].x_ext, eachindex(R_cl1.records)
    )

    # Non-reduced positive-dimensional singular component (plane_quartic_3torsion_C1):
    # singleton w > 1 paths landing at distinct points on the singular curve must not waste
    # thousands of steps in confirm_doubtful! / rewind_inconsistent!.
    @var px py pp
    F_nr = InterpretedSystem(
        System(
            [
                (px^2 + py^2 - 1)^3 + pp * (px - 2),
                (px^2 + py^2 - 1)^2 * (px + 2py) + pp * (py + 1),
            ],
            [px, py], [pp]
        )
    )
    H_nr = ParameterHomotopy(F_nr, ComplexF64[0.3 + 0.2im], ComplexF64[0.0])
    # Find one clean start solution at p0 via Newton from a generic seed
    x_nr = ComplexF64[1.2 + 0.3im, -0.5 + 0.4im]
    u_nr = zeros(ComplexF64, 2); J_nr = zeros(ComplexF64, 2, 2)
    for _ in 1:15
        ModelKit.evaluate_and_jacobian!(u_nr, J_nr, F_nr, x_nr, H_nr.p)
        x_nr .-= J_nr \ u_nr
    end
    @test norm(u_nr) < 1.0e-12
    R_nr = solve(H_nr, [x_nr]; endgame = EndgameOptions(), certify = :mild)
    @test nsingular(R_nr) == 1 && nfailed(R_nr) == 0
    @test abs(R_nr.records[1].x[1]^2 + R_nr.records[1].x[2]^2 - 1.0) < 1.0e-6
    @test R_nr.records[1].endgame.steps < 1000

    # Batch 4: Torn large-norm Arb certificate lifting (h2_model_reduction non-dyadic).
    # Linear variable tz = tx + 2*ty is eliminated by tearing; at p1 = 1e-16 the finite
    # root sits at ||x|| ~ 1e16 where Float64 lifting loses precision unless Arb enclosures
    # are lifted directly.
    @var tx ty tz tp
    F_tl = InterpretedSystem(
        System(
            [
                tp * tx - 0.3,
                ty^2 - 0.7 - tp * tx,
                tz - tx - 2 * ty - 0.1,
            ], [tx, ty, tz], [tp]
        )
    )
    p0_tl = ComplexF64[0.5 + 0.2im]
    p1_tl = ComplexF64[1.0e-16]
    tx0 = 0.3 / p0_tl[1]
    ty0_a = sqrt(0.7 + 0.3)
    S0_tl = [
        ComplexF64[tx0, ty0_a, tx0 + 2 * ty0_a + 0.1],
        ComplexF64[tx0, -ty0_a, tx0 - 2 * ty0_a + 0.1],
    ]
    H_tl = ParameterHomotopy(F_tl, p0_tl, p1_tl)
    R_tl_auto = solve(H_tl, S0_tl; endgame = EndgameOptions(), certify = :mild, tearing = :auto)
    R_tl_none = solve(H_tl, S0_tl; endgame = EndgameOptions(), certify = :mild, tearing = :none)
    @test nregular(R_tl_auto) == 2 && nregular(R_tl_none) == 2
    @test ncertified(R_tl_auto.certification) == 2
    @test ndistinct_certified(R_tl_auto.certification) == 2
    @test nreal_certified(R_tl_auto.certification) == 2
    @test ncertified(R_tl_none.certification) == 2

    # Batch 6 Issue #1: _solve_torn certificate writeback must map cert index through ok_idx,
    # never overwriting an earlier :at_infinity / :singular record's coordinates or aliasing eg.x.
    @var ti_x ti_y ti_z ti_p
    F_ti = InterpretedSystem(
        System(
            [
                (ti_p * ti_x - 1) * (ti_x - 2),
                ti_y^2 - 1,
                ti_z - ti_x - ti_y,
            ], [ti_x, ti_y, ti_z], [ti_p]
        )
    )
    p0_ti = ComplexF64[0.5 + 0.1im]
    p1_ti = ComplexF64[0.0]
    x_inf0 = 1.0 / p0_ti[1]
    # Put the diverging (:at_infinity) start at index 1 BEFORE the regular starts at indices 2, 3!
    S0_ti = [
        ComplexF64[x_inf0, 1.0, x_inf0 + 1.0],
        ComplexF64[2.0, 1.0, 3.0],
        ComplexF64[2.0, -1.0, 1.0],
    ]
    R_ti = solve(
        ParameterHomotopy(F_ti, p0_ti, p1_ti), S0_ti;
        endgame = EndgameOptions(), certify = :mild, tearing = :auto
    )
    @test nat_infinity(R_ti) == 1 && nregular(R_ti) == 2 && ncertified(R_ti.certification) == 2
    @test R_ti.records[1].status === :at_infinity
    @test norm(R_ti.records[1].x) > 1.0e2
    @test norm(R_ti.records[1].x - R_ti.records[2].x) > 1.0e2
    @test R_ti.records[1].x !== R_ti.records[1].endgame.x

    # Batch 6 Issues #2/#3: complex dogleg detour rescues a path stalled at a tight mid-path
    # pole (c = 0.5, width 1e-18) cleanly and deterministically without burning 10,000 QD steps.
    @var dx dp
    F_det = InterpretedSystem(System([((dp - 0.5)^2 + 1.0e-18) * dx - 1], [dx], [dp]))
    H_det = ParameterHomotopy(F_det, ComplexF64[1.0], ComplexF64[0.0])
    s0_det = [ComplexF64[1.0 / (0.25 + 1.0e-18)]]
    R_det1 = solve(H_det, s0_det; endgame = EndgameOptions(), certify = :mild, workers = 1)
    @test is_complete(R_det1) && nregular(R_det1) == 1 && ncertified(R_det1.certification) == 1
    @test abs(R_det1.records[1].x[1] - 4.0) < 1.0e-12
    @test sum(a -> a.accepted_steps + a.rejected_steps, R_det1.records[1].attempts) < 2000

    # Batch 8 Issue #1: SingleFlightCache guarantees exactly one concurrent builder per key
    # and never deadlocks waiters if a builder throws.
    sf = HomotopyContinuation.HCCore.SingleFlightCache{Int, Int}()
    builds = Threads.Atomic{Int}(0)
    gate = Base.Event()
    tasks = [
        Threads.@spawn HomotopyContinuation.HCCore._singleflight_get!(sf, 42) do
            Threads.atomic_add!(builds, 1)
            wait(gate)
            1337
        end for _ in 1:8
    ]
    sleep(0.02)
    notify(gate)
    vals = fetch.(tasks)
    @test builds[] == 1
    @test all(==(1337), vals)
    # Builder failure cleans up inflight entry so a subsequent call succeeds.
    @test_throws ErrorException HomotopyContinuation.HCCore._singleflight_get!(sf, 99) do
        error("transient failure")
    end
    @test HomotopyContinuation.HCCore._singleflight_get!(() -> 77, sf, 99) == 77

    # Multi-worker determinism on an excess-component system (smooth 1D circle + isolated root).
    @var ex ey ep
    γ_ex = ComplexF64(0.37 + 0.91im)
    F_ex = InterpretedSystem(
        System(
            [
                (1 - ep) * (ex^2 + ey^2 - 1) * (ex - 2) + ep * γ_ex * (ex^3 - 0.7),
                (1 - ep) * (ex^2 + ey^2 - 1) * (ey - 3) + ep * γ_ex * (ey^3 - 0.5),
            ], [ex, ey], [ep]
        )
    )
    r1_ex = 0.7^(1 / 3)
    r2_ex = 0.5^(1 / 3)
    S0_ex = [ComplexF64[r1_ex * cis(2π * k / 3), r2_ex * cis(2π * m / 3)] for k in 0:2, m in 0:2][:]
    H_ex = ParameterHomotopy(F_ex, ComplexF64[1.0], ComplexF64[0.0])
    R_ex1 = solve(H_ex, S0_ex; endgame = EndgameOptions(), certify = :mild, workers = 1)
    R_ex4 = solve(H_ex, S0_ex; endgame = EndgameOptions(), certify = :mild, workers = 4)
    @test nregular(R_ex1) == 1 && ncertified(R_ex1.certification) == 1
    @test nsingular(R_ex1) > 0 && nfailed(R_ex1) == 0
    @test length(R_ex1.records) == length(R_ex4.records)
    @test all(
        i -> R_ex1.records[i].status === R_ex4.records[i].status &&
            R_ex1.records[i].x == R_ex4.records[i].x, eachindex(R_ex1.records)
    )

    # Batch 9 Issue #2b: solve reconciles uncertified regular endpoints into R.unsure
    # when certification rejects them (e.g. endgame = nothing on a double root with certify = :full).
    @var ux_u up_u
    F_unc = InterpretedSystem(System([(ux_u - 1)^2 - up_u], [ux_u], [up_u]))
    H_unc = ParameterHomotopy(F_unc, ComplexF64[0.25], ComplexF64[0.0])
    R_unc = solve(H_unc, [ComplexF64[1.5], ComplexF64[0.5]]; endgame = nothing, certify = :full)
    @test ncertified(R_unc.certification) == 0
    @test !isempty(R_unc.unsure)

    # Batch 13 Issue #1: nonlinear degree-increasing tearing on tiny (n <= 4) multiscale systems
    # must be rejected by `_maybe_tear_system` so catastrophic cancellation never kills large roots.
    @var bl_x1 bl_x2 bl_x3 bl_e1 bl_e2
    S_bl = System(
        [
            bl_e1 * bl_x1 - 1,
            (bl_x2 - bl_x3)^2 - bl_e2 * (bl_x1 + bl_x2 + 1),
            bl_x2 - (2 + bl_x1 * bl_x3 - bl_x3^3),
        ], [bl_x1, bl_x2, bl_x3], [bl_e1, bl_e2]
    )
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_bl) === nothing
    F_bl = InterpretedSystem(S_bl)
    p0_bl = ComplexF64[1.0e-4, 1.0e-4]
    p1_bl = ComplexF64[1.0e-6, 1.0e-6]
    # Polish start near x1 = 1e4, x2 ≈ x3 ≈ 100 at p0_bl -> tracks to x1 = 1e6, x2 ≈ x3 ≈ 1e3.
    x_bl0 = ComplexF64[1.0e4, 100.0, 100.0]
    u_bl = zeros(ComplexF64, 3); J_bl = zeros(ComplexF64, 3, 3)
    for _ in 1:15
        ModelKit.evaluate_and_jacobian!(u_bl, J_bl, F_bl, x_bl0, p0_bl)
        x_bl0 .-= J_bl \ u_bl
    end
    H_bl = ParameterHomotopy(F_bl, p0_bl, p1_bl)
    R_bl = solve(H_bl, [x_bl0]; endgame = EndgameOptions(), certify = :mild, tearing = :auto)
    @test nregular(R_bl) == 1 && nfailed(R_bl) == 0 && ncertified(R_bl.certification) == 1
    @test abs(R_bl.records[1].x[1] - 1.0e6) / 1.0e6 < 1.0e-10
end

@testset "WP-A1: targets x profile transparent options and SingularCluster.dim" begin
    # 1. Transparent constructors, surgical overrides, and auto-flooring
    to_fast = TrackerOptions(:fast; β_τ = 0.25)
    @test to_fast.β_τ == 0.25 && to_fast.max_cost_units == 8_000
    to_raised = TrackerOptions(:fast; max_steps = 12_000)
    @test to_raised.max_steps == 12_000 && to_raised.max_cost_units ≥ 12_000

    eg_reg = EndgameOptions(:regular, :default)
    @test !eg_reg.run_puiseux && !eg_reg.run_cauchy && eg_reg.chart_mode === :rescue_only
    @test !eg_reg.check_cycles && eg_reg.drop_positive_dim

    eg_iso = EndgameOptions(:isolated, :default; max_winding = 96, max_unclosed_radii = 6)
    @test eg_iso.run_puiseux && eg_iso.run_cauchy && eg_iso.chart_mode === :fast_infinity
    @test eg_iso.max_winding == 96 && eg_iso.max_unclosed_radii == 6 && eg_iso.drop_positive_dim
    eg_raised = EndgameOptions(:isolated, :fast; confirm_budget = 3_000)
    @test eg_raised.max_total_cost ≥ 15 * 3_000

    def_reg = DeflationOptions(:regular, :default)
    @test !def_reg.enabled
    def_iso = DeflationOptions(:isolated, :thorough; max_stages = 5)
    @test def_iso.enabled && def_iso.drop_positive_dim && def_iso.max_stages == 5 && def_iso.max_vars == 64

    det_def = DetourOptions(:default)
    @test det_def.mode === :local && det_def.max_radii == 2
    det_th = DetourOptions(:thorough)
    @test det_th.mode === :local && det_th.max_radii == 4 && det_th.max_chords == 8

    @test_throws ArgumentError TrackerOptions(:bogus)
    @test_throws ArgumentError EndgameOptions(:bogus, :default)
    @test_throws ArgumentError DeflationOptions(:isolated, :bogus)
    @test_throws ArgumentError DetourOptions(:default; mode = :bogus)

    # 2. Mixed system: 1 regular root + 1 isolated multiplicity-2 singular root
    #    f1 = (x - 1)^2 * (x - 3) + p1, f2 = y - x + p2
    #    At p = (0, 0): regular root (3, 3) and mult-2 isolated singular root (1, 1).
    @var tx ty tp1 tp2
    S_mix = System([(tx - 1)^2 * (tx - 3) + tp1, ty - tx + tp2], [tx, ty], [tp1, tp2])
    F_mix = InterpretedSystem(S_mix)
    p_start = ComplexF64[0.37 + 0.41im, -0.19 + 0.23im]
    p_targ = ComplexF64[0.0, 0.0]
    # Find all 3 starts at p_start via companion matrix for (x-1)^2*(x-3) + p1 = 0
    # = x^3 - 5x^2 + 7x - 3 + p1
    C_mat = ComplexF64[0 0 3 - p_start[1]; 1 0 -7; 0 1 5]
    xs0 = eigvals(C_mat)
    starts_mix = [ComplexF64[r, r - p_start[2]] for r in xs0]
    H_mix = ParameterHomotopy(F_mix, p_start, p_targ)

    R_reg = solve(H_mix, starts_mix; targets = :regular, profile = :default)
    R_iso = solve(H_mix, starts_mix; targets = :isolated, profile = :default)
    R_all = solve(H_mix, starts_mix; targets = :all, profile = :default)

    @test R_reg.targets === :regular && is_complete(R_reg)
    @test R_iso.targets === :isolated && is_complete(R_iso)
    @test R_all.targets === :all && is_complete(R_all)
    # Invariant I1: identical regular root count across all 3 targets
    @test ndistinct_certified(R_reg.certification) == 1
    @test ndistinct_certified(R_iso.certification) == 1
    @test ndistinct_certified(R_all.certification) == 1
    @test isempty(R_reg.clusters)
    # Invariant I2: identical isolated singular clusters (dim == 0) in :isolated and :all
    @test length(R_iso.clusters) == 1 && length(R_all.clusters) == 1
    @test R_iso.clusters[1].dim == 0 && R_iso.clusters[1].isolated === true
    @test R_all.clusters[1].dim == 0 && R_all.clusters[1].isolated === true
    @test R_iso.clusters[1].multiplicity == 2 && R_all.clusters[1].multiplicity == 2

    # 3. Positive-dimensional circle component dropped in :isolated, kept with dim == 1 in :all
    #    f1 = (x^2 + y^2 - 1) * (x - 2) + p1, f2 = (x^2 + y^2 - 1) * (y - 3) + p2
    @var px py pp1 pp2
    S_pd = System(
        [(px^2 + py^2 - 1) * (px - 2) + pp1, (px^2 + py^2 - 1) * (py - 3) + pp2],
        [px, py], [pp1, pp2]
    )
    F_pd = InterpretedSystem(S_pd)
    # Construct exact generic complex start on the perturbed circle (x^2+y^2-1 = δ) + regular root near (2, 3)
    δ_c = 0.02 + 0.03im
    s_cir = ComplexF64[0.6 * sqrt(1.0 + δ_c), 0.8 * sqrt(1.0 + δ_c)]
    q_pd0 = ComplexF64[-δ_c * (s_cir[1] - 2.0), -δ_c * (s_cir[2] - 3.0)]
    s_reg = ComplexF64[2.0, 3.0]
    u_tmp = zeros(ComplexF64, 2); J_tmp = zeros(ComplexF64, 2, 2)
    for _ in 1:20
        ModelKit.evaluate_and_jacobian!(u_tmp, J_tmp, F_pd, s_reg, q_pd0)
        s_reg .-= J_tmp \ u_tmp
    end
    H_pd = ParameterHomotopy(F_pd, q_pd0, ComplexF64[0.0, 0.0])
    Rp_reg = solve(H_pd, [s_reg, s_cir]; targets = :regular)
    Rp_iso = solve(H_pd, [s_reg, s_cir]; targets = :isolated)
    Rp_all = solve(H_pd, [s_reg, s_cir]; targets = :all)
    @test ndistinct_certified(Rp_reg.certification) == 1
    @test ndistinct_certified(Rp_iso.certification) == 1
    @test ndistinct_certified(Rp_all.certification) == 1
    @test is_complete(Rp_reg) && is_complete(Rp_iso)
    @test isempty(Rp_iso.clusters)
    @test length(Rp_all.clusters) == 1 && Rp_all.clusters[1].dim == 1 && Rp_all.clusters[1].isolated === false
end

@testset "Disjoint bilinear elimination with supplied starts" begin
    @var a b c d z w p
    system(eq1, eq2, term = z * c) = System(
        [
            eq1, eq2, term + a^2 - p, z * d + b^2 - p, w * a + c^2 - p, w * b + d^2 - p,
        ], [a, b, c, d, z, w], [p]
    )
    param_tear(F) = HomotopyContinuation.HCCore._maybe_tear_system(F; parameter_homotopy = true)
    F = system(z - a * b, w - c * d)
    # Degree 2 -> 3, six variables -> four. Generating new starts would
    # increase the total-degree path count from 2^6 to 3^4.
    @test HomotopyContinuation.HCCore._maybe_tear_system(F) === nothing
    @test paths_to_track(F; start_system = :total_degree, target_parameters = [2.5]) == 64
    @test param_tear(F).core_var_indices == [1, 2, 3, 4]
    @test param_tear(system(a * b - z, w + c * d)) !== nothing
    for G in (
            system(z - a * b, w - a * d), system(z - a * b, w - z * d),
            system(z - a^2, w - c * d), system(z - 2a * b, w - c * d),
            system(2z - 2a * b, w - c * d), system(z - p * a * b, w - c * d),
            system(z - a * b, w - c * d, z^2),
        )
        @test param_tear(G) === nothing
    end

    # Two eliminations meet the 20% threshold at ten variables only.
    @var v[1:5]
    padded(k) = System(
        vcat(F.expressions, [v[i]^2 - p for i in 1:k]),
        vcat(F.variables, v[1:k]), [p]
    )
    @test param_tear(padded(4)) !== nothing
    @test param_tear(padded(5)) === nothing

    q = ComplexF64[2.5]
    H = ParameterHomotopy(InterpretedSystem(F), ComplexF64[2], q)
    starts = [ones(ComplexF64, 6)]
    S = Solver(H; certify = :mild)
    @test S.torn !== nothing
    @test Solver(H; tearing = :none).torn === nothing
    ref = solve(H, starts; tearing = :none, certify = :mild)
    for R in (solve(H, starts; tearing = :auto, certify = :mild), solve(S, starts))
        @test nregular(R) == 1
        @test ndistinct_certified(R.certification) == 1
        @test R.records[1].x ≈ ref.records[1].x
        @test norm(evaluate(F, R.records[1].x, q), Inf) < 1.0e-12
    end
end

@testset "WP-A2: safe all-n tearing, per-path untorn fallback, and upfront normalization" begin
    # 1. Safe tearing rejects degree-increasing chains of nonlinear substitutions,
    # while :aggressive allows it when core_max_deg ≤ 4 * orig_max_deg.
    @var v[1:6] q
    S_deg_up = System(
        [
            v[1] - (v[2]^2 + v[3]),
            v[2] - (v[3]^2 + v[4]),
            v[1]^2 + v[2] + v[3] - q,
            v[2]^2 + v[4] - 1,
            v[3]^2 + v[5] - 2,
            v[4]^2 + v[5]^2 + v[6]^2 - 3,
        ], v, [q]
    )
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_deg_up; mode = :safe) === nothing
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_deg_up; mode = :aggressive) !== nothing

    # 2. Safe tearing accepts pure affine-linear tearing even for n = 3 eliminating 1 var.
    @var a1 a2 a3 qa
    S_aff = System([a3 - (2a1 - a2), a1^2 + a2 * a1 + a3 - qa, a2^2 + a1^2 - 5], [a1, a2, a3], [qa])
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_aff; mode = :safe) !== nothing

    # 3. Safe tearing rejects nonlinear same-degree tearing eliminating fewer than max(2, n ÷ 5) vars.
    @var b[1:6] qb
    S_small_elim = System(
        [
            b[1] - (b[2]^2 + b[3]),
            b[1] + b[2]^2 + b[3] - qb,
            b[2]^2 + b[3]^2 - 2,
            b[3]^2 + b[4]^2 - 3,
            b[4]^2 + b[5]^2 - 4,
            b[5]^2 + b[6]^2 - 5,
        ], b, [qb]
    )
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_small_elim; mode = :safe) === nothing
    @test HomotopyContinuation.HCCore._maybe_tear_system(S_small_elim; mode = :aggressive) !== nothing

    # 4. Per-path untorn fallback merges a partial conflict/unsure subset cleanly without
    # dropping the untouched torn paths (test duplicate start creating a 2-path conflict).
    F_aff = InterpretedSystem(S_aff)
    p0a = ComplexF64[2.0 + 0.1im]
    p1a = ComplexF64[2.5]
    H_aff = ParameterHomotopy(F_aff, p0a, p1a)
    # Compute 2 distinct exact starts on S_aff at p0a via Newton
    s_affs = Vector{ComplexF64}[]
    for (g1, g2) in ((1.0 + 0.1im, 2.0 - 0.1im), (-1.5 - 0.2im, 1.5 + 0.1im))
        x = ComplexF64[g1, g2, 2g1 - g2]
        u = zeros(ComplexF64, 3); J = zeros(ComplexF64, 3, 3)
        for _ in 1:15
            evaluate_and_jacobian!(u, J, F_aff, x, p0a)
            x .-= J \ u
        end
        @test norm(evaluate(S_aff, x, p0a)) < 1.0e-13
        push!(s_affs, x)
    end
    @test norm(s_affs[1] - s_affs[2]) > 0.1
    # Add a deliberate duplicate of start 1 so paths [1, 3] conflict -> I_bad = [1, 3],
    # while path 2 stays intact from the torn solve and merges back cleanly.
    starts_dup = [s_affs[1], s_affs[2], copy(s_affs[1])]
    R_fb = solve(H_aff, starts_dup; tearing = :safe, certify = :mild)
    @test nregular(R_fb) == 3
    @test ndistinct_certified(R_fb.certification) == 2
    @test R_fb.conflicts == [[1, 3]]
    @test isempty(R_fb.unsure)
    @test [r.start for r in R_fb.records] == [1, 2, 3]

    # 5. Upfront normalization: ρ_p > 1e6 chooses :two_stage by default (:auto) to preserve
    # Padé(2,1) rational exactness across extreme scales, while explicit :geometric overrides it.
    @var z1 z2 cp[1:4]
    G_nz = InterpretedSystem(System([cp[1] * z1^2 - cp[2], cp[3] * z2^2 - cp[4]], [z1, z2], cp))
    p_nz = ComplexF64[1.0e8, 1.0e8, 1.0, 1.0]
    q_nz = ComplexF64[1.0, 2.0, 1.0, 3.0]
    starts_nz = [ComplexF64[a, b] for a in (1, -1) for b in (1, -1)]
    H_nz = ParameterHomotopy(G_nz, p_nz, q_nz)
    R_auto_norm = solve(H_nz, starts_nz)
    @test R_auto_norm.normalized === :two_stage && nregular(R_auto_norm) == 4 && is_complete(R_auto_norm)
    R_geo_expl = solve(H_nz, starts_nz; normalize_path = :geometric)
    @test R_geo_expl.normalized === :geometric && nregular(R_geo_expl) == 4 && is_complete(R_geo_expl)
    @test_throws ArgumentError solve(H_nz, starts_nz; tearing = :bogus)
    @test_throws ArgumentError solve(H_nz, starts_nz; normalize_path = :bogus)
end

@testset "Parameter path selection depends only on the scale threshold" begin
    # The old 32-start pilot missed the narrow turn and changed all 256 assignments.
    @var x y p e
    F = InterpretedSystem(System([x^2 - (p^2 + e^2), y^128 - 1], [x, y], [p, e]))
    H = ParameterHomotopy(F, [-1.0, 1.0e-18], [16.0, 1.0e-18])
    starts = [ComplexF64[s, cispi(k / 64)] for k in 0:127 for s in (1, -1)]
    for R in (
            solve(H, starts; certify = :none),
            solve(Solver(H; certify = :none), starts),
            solve(H, starts; normalize = 16.0, certify = :none),
        )
        @test R.normalized === :none
        @test nregular(R) == length(starts)
        @test all(r -> r.x ≈ [16 * starts[r.start][1], starts[r.start][2]], R.records)
    end
    G = InterpretedSystem(System([x^2 - p], [x], [p]))
    L = ParameterHomotopy(G, [1.0], [16.0])
    S = [ComplexF64[1], ComplexF64[-1]]
    @test solve(L, S; normalize = 15).normalized === :two_stage
    @test solve(Solver(L; normalize = 15, normalize_path = :geometric), S).normalized === :geometric
    @test solve(L, S; normalize = Inf, normalize_path = :geometric).normalized === :none
    for path in (:geometric, :arc)
        H_path = ParameterHomotopy(G, [1.0], [16.0]; path)
        @test solve(H_path, S; normalize = 15).normalized === :none
    end
end

@testset "WP-A6: local checkpoint bypass and reverse_check parity" begin
    # Mid-path square-root branch pinch at c = 0.5 - 1e-15im: with capped precision/budget
    # on straight-line tracking, both paths stall near c = 0.5 with :pinched_singularity
    # and clean checkpoints, then local checkpoint bypass routes around c = 0.5 ± iδ and
    # reverse_check! confirms exact round-trip (:ok) along the recorded bypass waypoints.
    @var xp yp cp
    S_bp = System([xp^2 - (cp - 0.5 + 1.0e-18im), yp - (xp + cp)], [xp, yp], [cp])
    F_bp = InterpretedSystem(S_bp)
    H_bp = ParameterHomotopy(F_bp, ComplexF64[1.0], ComplexF64[0.0])
    r0 = sqrt(0.5 + 1.0e-18im)
    starts_bp = [ComplexF64[r0, r0 + 1.0], ComplexF64[-r0, -r0 + 1.0]]
    o_first = TrackerOptions(; max_precision = :float64, max_steps = 60)
    o_ret = TrackerOptions(; max_precision = :float64, max_steps = 100)
    R_bp = solve(
        H_bp, starts_bp; options = o_first, retrack = (o_ret,),
        detours = :local, verify = :all, certify = :mild, tearing = :none
    )
    @test is_complete(R_bp)
    @test nregular(R_bp) == 2
    @test ndistinct_certified(R_bp.certification) == 2
    @test all(r -> r.reverse === :ok, R_bp.records)
    # First attempt stalled at the pinch and saved a clean checkpoint; bypass succeeded on attempt 2+
    @test all(
        r -> length(r.attempts) ≥ 2 && !is_success(r.attempts[1]) &&
            r.attempts[1].reason === :pinched_singularity &&
            r.attempts[1].chk_x !== nothing, R_bp.records
    )
end

@testset "WP-A7: reusable Solver API, retargeting & bitwise parity" begin
    # 1. Batch + scalar bitwise parity, repeated retargeting (monodromy round-trip),
    #    caller homotopy immutability, and allocation reduction vs one-shot solve.
    @var x1 x2 x3 c1 c2 c3
    S3 = System(
        [
            x1^2 + 0.3 * x2 - c1,
            x2^2 + 0.2 * x3 - c2,
            x3^2 + 0.1 * x1 - c3,
        ], [x1, x2, x3], [c1, c2, c3]
    )
    F3 = InterpretedSystem(S3)
    p0 = ComplexF64[1.2 + 0.3im, 0.9 - 0.4im, 1.5 + 0.2im]
    pa = ComplexF64[0.8 - 0.5im, 1.4 + 0.2im, 0.7 + 0.6im]
    pb = ComplexF64[1.6 + 0.1im, 0.6 + 0.7im, 1.1 - 0.5im]
    # Compute all 8 exact starts at p0
    starts8 = Vector{ComplexF64}[]
    let u = zeros(ComplexF64, 3), J = zeros(ComplexF64, 3, 3)
        for s1 in (1, -1), s2 in (1, -1), s3 in (1, -1)
            x = ComplexF64[s1 * sqrt(p0[1]), s2 * sqrt(p0[2]), s3 * sqrt(p0[3])]
            for _ in 1:20
                evaluate_and_jacobian!(u, J, F3, x, p0)
                x .-= J \ u
            end
            @test norm(evaluate(S3, x, p0)) < 1.0e-13
            push!(starts8, x)
        end
    end

    H_orig = ParameterHomotopy(F3, copy(p0), copy(pa))
    p0_snap, pa_snap = copy(H_orig.p), copy(H_orig.q)
    R_oneshot = solve(H_orig, starts8; targets = :isolated, certify = :mild, verify = :all, workers = 1)
    S_reuse = Solver(H_orig; targets = :isolated, certify = :mild, verify = :all, workers = 1)
    @test occursin("Solver(3 equations in 3 variables", repr(S_reuse))
    R_reuse = solve(S_reuse, starts8)
    @test is_complete(R_reuse) && ndistinct_certified(R_reuse.certification) == 8
    @test all(i -> R_reuse.records[i].x == R_oneshot.records[i].x, 1:8)
    @test all(r -> r.reverse === :ok, R_reuse.records)

    # Monodromy loop p0 -> pa -> pb -> p0 reusing S_reuse across 3 distinct parameter pairs
    R_leg1 = solve(S_reuse, starts8; start_parameters = p0, target_parameters = pa, expected = 8)
    @test is_complete(R_leg1) && ndistinct_certified(R_leg1.certification) == 8
    X1 = [r.x for r in R_leg1.records]
    R_leg2 = solve(S_reuse, X1; start_parameters = pa, target_parameters = pb, expected = 8)
    @test is_complete(R_leg2) && ndistinct_certified(R_leg2.certification) == 8
    X2 = [r.x for r in R_leg2.records]
    R_leg3 = solve(S_reuse, X2; start_parameters = pb, target_parameters = p0, expected = 8)
    @test is_complete(R_leg3) && ndistinct_certified(R_leg3.certification) == 8
    @test all(r -> any(s -> norm(r.x - s) < 1.0e-11, starts8), R_leg3.records)
    # Caller's original H_orig was NOT mutated by retargeting S_reuse
    @test H_orig.p == p0_snap && H_orig.q == pa_snap

    # Also test Solver(System; ...) with endgame = nothing & verify = :all (reversed homotopy pool)
    S_noeg = Solver(S3; targets = :regular, endgame = nothing, certify = :mild, verify = :all)
    R_n1 = solve(S_noeg, starts8; start_parameters = p0, target_parameters = pa, expected = 8)
    R_n2 = solve(S_noeg, [r.x for r in R_n1.records]; start_parameters = pa, target_parameters = p0, expected = 8)
    @test is_complete(R_n1) && is_complete(R_n2)
    @test all(r -> r.reverse === :ok, R_n1.records) && all(r -> r.reverse === :ok, R_n2.records)

    # Fewer starts than workers & multi-worker parity (if multiple threads available, or workers = 2)
    S_w2 = Solver(
        F3; start_parameters = p0, target_parameters = pa,
        targets = :isolated, certify = :mild, workers = 2
    )
    R_sub = solve(S_w2, starts8[1:1]; start_parameters = p0, target_parameters = pa)
    @test nregular(R_sub) == 1 && R_sub.records[1].x == R_oneshot.records[1].x

    # 2. Torn reusable Solver parity across repeated parameter pairs
    @var a1 a2 a3 qa
    S_torn = System([a3 - (2a1 - a2), a1^2 + a2 * a1 + a3 - qa, a2^2 + a1^2 - 5], [a1, a2, a3], [qa])
    F_torn = InterpretedSystem(S_torn)
    pt0, pt1, pt2 = ComplexF64[2.0 + 0.1im], ComplexF64[2.5], ComplexF64[1.7 - 0.2im]
    s_t = Vector{ComplexF64}[]
    let u = zeros(ComplexF64, 3), J = zeros(ComplexF64, 3, 3)
        for (g1, g2) in ((1.0 + 0.1im, 2.0 - 0.1im), (-1.5 - 0.2im, 1.5 + 0.1im))
            x = ComplexF64[g1, g2, 2g1 - g2]
            for _ in 1:15
                evaluate_and_jacobian!(u, J, F_torn, x, pt0)
                x .-= J \ u
            end
            push!(s_t, x)
        end
    end
    S_tsol = Solver(
        F_torn; start_parameters = pt0, target_parameters = pt1,
        tearing = :safe, certify = :mild
    )
    @test S_tsol.torn !== nothing
    Rt_one = solve(ParameterHomotopy(F_torn, pt0, pt1), s_t; tearing = :safe, certify = :mild)
    Rt_s1 = solve(S_tsol, s_t)
    @test ndistinct_certified(Rt_s1.certification) == 2
    @test all(i -> norm(Rt_s1.records[i].x - Rt_one.records[i].x) < 1.0e-13, 1:2)
    Rt_s2 = solve(S_tsol, [r.x for r in Rt_s1.records]; start_parameters = pt1, target_parameters = pt2)
    Rt_one2 = solve(ParameterHomotopy(F_torn, pt1, pt2), [r.x for r in Rt_s1.records]; tearing = :safe, certify = :mild)
    @test ndistinct_certified(Rt_s2.certification) == 2
    @test all(i -> norm(Rt_s2.records[i].x - Rt_one2.records[i].x) < 1.0e-13, 1:2)

    # 3. Rational system + geometric path retargeting (verifies DenomEvalState & DD log ratios refresh)
    @var xr yr qr1 qr2
    S_rat = System([xr^2 - xr - qr1, yr - (xr - 2) / (xr - qr2)], [xr, yr], [qr1, qr2])
    F_rat = InterpretedSystem(S_rat)
    pr0 = ComplexF64[2.0 + 0.1im, 1.5 + 0.2im]
    pr1 = ComplexF64[6.0, 2.5]
    pr2 = ComplexF64[6.0, 3.0]
    sr0 = [
        let r = (1 + s * sqrt(1 + 4pr0[1])) / 2
            ComplexF64[r, (r - 2) / (r - pr0[2])]
        end for s in (1, -1)
    ]
    S_rsol = Solver(
        F_rat; start_parameters = pr0, target_parameters = pr1, path = :geometric,
        targets = :isolated, certify = :mild, tearing = :none
    )
    Rr1 = solve(S_rsol, sr0)
    @test is_complete(Rr1) && ndistinct_certified(Rr1.certification) == 2
    # Retarget to pr2 = [6.0, 3.0]: branch xr = 3 hits denominator pole (xr - qr2 = 0),
    # while branch xr = -2 stays regular at (-2, 4/5)!
    x1_rat = [r.x for r in Rr1.records]
    Rr2 = solve(S_rsol, x1_rat; start_parameters = pr1, target_parameters = pr2)
    Rr2_one = solve(
        ParameterHomotopy(F_rat, pr1, pr2; path = :geometric), x1_rat;
        targets = :isolated, certify = :mild, tearing = :none
    )
    @test is_complete(Rr2)
    @test ndistinct_certified(Rr2.certification) == 1
    @test nat_infinity(Rr2) == 1
    @test ndistinct_certified(Rr2_one.certification) == 1 && nat_infinity(Rr2_one) == 1

    # 4. Reusable Solver avoids workspace reallocation on warm repeated solves
    solve(S_reuse, starts8; start_parameters = p0, target_parameters = pa)
    solve(H_orig, starts8; targets = :isolated, certify = :mild, verify = :all, workers = 1)
    alloc_reuse = @allocated solve(S_reuse, starts8; start_parameters = p0, target_parameters = pa)
    alloc_one = @allocated solve(H_orig, starts8; targets = :isolated, certify = :mild, verify = :all, workers = 1)
    @test alloc_reuse < alloc_one

    # 5. Reusable Solver retargeting cached ChartBundles across polynomial infinity paths
    @var xi yi qi1 qi2
    S_inf = System([qi1 * xi^2 - xi + qi2, yi - xi - 1], [xi, yi], [qi1, qi2])
    F_inf = InterpretedSystem(S_inf)
    pi0 = ComplexF64[1.0 + 0.2im, 0.3 - 0.1im]
    # Target 1 (complex): qi1 = 0 sends one root to infinity via a projective chart
    pi1 = ComplexF64[0.0, 0.4 + 0.15im]
    # Target 2 (real): qi1 = 0 sends one root to infinity and flips real_system false -> true
    pi2 = ComplexF64[0.0, 0.5]
    disc0 = sqrt(1 - 4 * pi0[1] * pi0[2])
    s_inf = [
        let r = (1 + s * disc0) / (2 * pi0[1])
            ComplexF64[r, r + 1]
        end for s in (1, -1)
    ]
    S_isol = Solver(
        F_inf; start_parameters = pi0, target_parameters = pi1,
        targets = :all, certify = :mild, tearing = :none, workers = 1
    )
    Ri1 = solve(S_isol, s_inf)
    @test is_complete(Ri1) && ndistinct_certified(Ri1.certification) == 1 && nat_infinity(Ri1) == 1
    @test !isempty(S_isol.pool.Es[1].charts)
    # Repeat with same target (keeps cached ChartBundle & boundary_cache) and retarget complex -> real
    Ri1b = solve(S_isol, s_inf)
    @test is_complete(Ri1b) && ndistinct_certified(Ri1b.certification) == 1 && nat_infinity(Ri1b) == 1
    Ri2 = solve(S_isol, s_inf; start_parameters = pi0, target_parameters = pi2)
    @test is_complete(Ri2) && ndistinct_certified(Ri2.certification) == 1 && nat_infinity(Ri2) == 1
    @test count(c -> c.real, Ri2.certification.certificates) == 1

    # 6. Reusable Solver chart cache distinguishes power-of-2 start-set scales σ (ChartKey)
    #    Retarget from a start fiber with |x| ~ 1 to one with |x| ~ 100 toward a huge root |x| = 1e6.
    pi_a = ComplexF64[1.0 + 0.1im, 1.0]
    pi_b = ComplexF64[0.01 + 0.002im, 1.0]
    pi_q = ComplexF64[1.0e-6, 1.0]
    sa = [
        let r = (1 + s * sqrt(1 - 4 * pi_a[1] * pi_a[2])) / (2 * pi_a[1])
            ComplexF64[r, r + 1]
        end for s in (1, -1)
    ]
    sb = [
        let r = (1 + s * sqrt(1 - 4 * pi_b[1] * pi_b[2])) / (2 * pi_b[1])
            ComplexF64[r, r + 1]
        end for s in (1, -1)
    ]
    S_sc = Solver(
        F_inf; start_parameters = pi_a, target_parameters = pi_q,
        targets = :regular, certify = :mild, tearing = :none
    )
    Rsc_a = solve(S_sc, sa)
    Rsc_b = solve(S_sc, sb; start_parameters = pi_b, target_parameters = pi_q)
    Rsc_b_one = solve(
        ParameterHomotopy(F_inf, pi_b, pi_q), sb;
        targets = :regular, certify = :mild, tearing = :none
    )
    @test ndistinct_certified(Rsc_a.certification) == 2
    @test ndistinct_certified(Rsc_b.certification) == 2
    @test ndistinct_certified(Rsc_b_one.certification) == 2
end

@testset "WP-A8: default targets = :isolated, Stage>=1 LVZ pos-dim & torn :regular rescue" begin
    # 1. Default `solve` and `Solver` use `targets = :isolated`: keep regular + 0D singular,
    #    drop positive-dimensional components (while `targets = :all` retains them).
    @var x y q1 q2
    # At q = (0, 0): isolated double root at (2, 0), regular root at (-2, 0), and 1D circle x^2 + y^2 = 1?
    # Simpler clean mixed system: f1 = (x^2 + y^2 - 1) * (x - 2)^2 - q1, f2 = (x^2 + y^2 - 1) * (y - 3) - q2
    # Wait: at q = (0, 0), V = circle {x^2+y^2=1} (dim 1) ∪ isolated double point (2, 3) (dim 0, mult 2)!
    S_mix8 = System([(x^2 + y^2 - 1) * (x - 2)^2 - q1, (x^2 + y^2 - 1) * (y - 3) - q2], [x, y], [q1, q2])
    F_mix8 = InterpretedSystem(S_mix8)
    p0_8 = ComplexF64[-0.01 + 0.002im, 0.03 + 0.004im]
    q0_8 = ComplexF64[0.0, 0.0]
    starts_8 = Vector{ComplexF64}[]
    let u = zeros(ComplexF64, 2), J = zeros(ComplexF64, 2, 2)
        for g in (
                ComplexF64[2.05 + 0.02im, 3.01 - 0.01im],
                ComplexF64[1.95 - 0.02im, 2.99 + 0.01im],
                ComplexF64[1.0 + 0.05im, 0.0 + 0.05im],
                ComplexF64[-0.6 + 0.05im, 0.8 - 0.05im],
                ComplexF64[0.0 - 0.05im, -1.0 + 0.05im],
                ComplexF64[0.8 + 0.05im, -0.6 + 0.05im],
            )
            z = copy(g)
            for _ in 1:30
                evaluate_and_jacobian!(u, J, F_mix8, z, p0_8)
                z .-= J \ u
            end
            if norm(u) < 1.0e-12 && all(s -> norm(s - z) > 1.0e-4, starts_8)
                push!(starts_8, z)
            end
        end
    end
    @test length(starts_8) ≥ 4
    H_mix8 = ParameterHomotopy(F_mix8, p0_8, q0_8)
    R_def = solve(H_mix8, starts_8)
    S_def = Solver(H_mix8)
    Rs_def = solve(S_def, starts_8)
    R_all8 = solve(H_mix8, starts_8; targets = :all)
    @test R_def.targets === :isolated
    @test S_def.targets === :isolated && Rs_def.targets === :isolated
    # Both default solve and Solver retain the 0D double root at (2, 3) and drop the 1D circle
    @test length(R_def.clusters) == 1 && R_def.clusters[1].dim == 0 && R_def.clusters[1].multiplicity == 2
    @test norm(R_def.clusters[1].point - ComplexF64[2.0, 3.0]) < 1.0e-10
    @test length(Rs_def.clusters) == 1 && Rs_def.clusters[1].dim == 0 && Rs_def.clusters[1].multiplicity == 2
    # `targets = :all` retains the 1D circle witness cluster(s) in addition to the 0D double root
    @test any(c -> c.dim == 0 && c.multiplicity == 2, R_all8.clusters)
    @test any(c -> c.dim !== nothing && c.dim ≥ 1, R_all8.clusters)

    # 2. Stage >= 1 LVZ geometric positive-dim detection on a non-reduced 1D curve
    #    (no vanishing rows, corank 2 > dim 1 at Stage 0; reduced 1D curve at Stage 1 LVZ).
    @var u v w
    S_nr1d = System(
        [
            (u - v^2) + (v - w^2)^2,
            (u - v^2) - (v - w^2)^2,
            (u - v^2) + 3 * (v - w^2)^2,
        ], [u, v, w]
    )
    F_nr1d = InterpretedSystem(S_nr1d)
    cache_nr = HomotopyContinuation.HCCore.DeflationCache(S_nr1d, F_nr1d, ComplexF64[]; σ = ones(Float64, 3))
    t_pt = 1.2 + 0.3im
    x_on_curve = ComplexF64[t_pt^4, t_pt^2, t_pt] .+ ComplexF64[1.0e-7, -1.0e-7, 1.0e-7]
    dres_nr = HomotopyContinuation.HCCore.deflate_singular!(
        cache_nr, x_on_curve;
        options = DeflationOptions(:all, :default)
    )
    @test dres_nr.converged
    @test dres_nr.isolated === false
    @test dres_nr.dim !== nothing && dres_nr.dim ≥ 1

    # 3. Torn `targets = :regular` rescues interior Stage-1 failures (`r.endgame === nothing`)
    #    while still skipping endgame non-regular drops.
    @var t1 t2 t3 qp
    # Eliminated linear variable t3 = t1 + t2; core system in (t1, t2)
    S_tr = System([t3 - (t1 + t2), t1^2 - qp, t2^2 - (qp + 1)], [t1, t2, t3], [qp])
    F_tr = InterpretedSystem(S_tr)
    p_tr0, p_tr1 = ComplexF64[1.0 + 0.1im], ComplexF64[2.0]
    s_tr = [
        let r1 = s1 * sqrt(p_tr0[1]), r2 = s2 * sqrt(p_tr0[1] + 1)
            ComplexF64[r1, r2, r1 + r2]
        end for s1 in (1, -1) for s2 in (1, -1)
    ]
    H_tr = ParameterHomotopy(F_tr, p_tr0, p_tr1)
    R_tr_reg = solve(H_tr, s_tr; targets = :regular, tearing = :safe, certify = :mild)
    @test is_complete(R_tr_reg) && ndistinct_certified(R_tr_reg.certification) == 4
    # Force an interior Stage-1 failure in core with tiny max_steps, verifying untorn fallback runs
    # (when `targets = :regular`, `r.endgame === nothing` enters `bad_set`).
    R_tr_tiny = solve(
        H_tr, s_tr; targets = :regular, tearing = :safe,
        options = TrackerOptions(; max_steps = 1), retrack = (), certify = :mild
    )
    @test R_tr_tiny.targets === :regular

    # 4. Mixed-precision DD transverse verification distinguishes true subspace-transverse
    #    1D components (e.g. `tm^2 - 2 = 0` with Float64 quantization residual ~1e-16) from
    #    1-ULP perturbed curves that actually have isolated regular zeros (e.g. copositivity).
    @var tm tx ty
    S_trans_true = System(
        [
            (tx^2 + ty^2 - 1)^2 + (tm^2 - 2),
            (tx^2 + ty^2 - 1) * (tx + 2),
            tm^2 - 2,
        ], [tm, tx, ty]
    )
    F_trans_true = InterpretedSystem(S_trans_true)
    x_tt = ComplexF64[sqrt(2.0), 1.0, 0.0]
    σ_t = ones(Float64, 3)
    rr_t = Float64[10.0, 10.0, 10.0]
    ok_tt, d_tt, _ = HomotopyContinuation.HCCore.probe_positive_dim_branch!(
        F_trans_true,
        HomotopyContinuation.HCCore._make_dd_eval_fn(F_trans_true, nothing), x_tt, nothing, σ_t, rr_t;
        eval_dd_ext! = HomotopyContinuation.HCCore._make_dd_eval_ext_fn(F_trans_true, nothing)
    )
    @test ok_tt && d_tt == 1

    # Perturb the squared circle by 1e-15 * ty so (sqrt(2), 1, 0) is an isolated regular zero
    S_trans_fake = System(
        [
            (tx^2 + ty^2 - 1)^2 + (tm^2 - 2) + 1.0e-15 * ty,
            (tx^2 + ty^2 - 1) * (tx + 2),
            tm^2 - 2,
        ], [tm, tx, ty]
    )
    F_trans_fake = InterpretedSystem(S_trans_fake)
    ok_tf, _, _ = HomotopyContinuation.HCCore.probe_positive_dim_branch!(
        F_trans_fake,
        HomotopyContinuation.HCCore._make_dd_eval_fn(F_trans_fake, nothing), x_tt, nothing, σ_t, rr_t;
        eval_dd_ext! = HomotopyContinuation.HCCore._make_dd_eval_ext_fn(F_trans_fake, nothing)
    )
    @test !ok_tf
end

@testset "WP-A9 endgame & DD kernel optimizations" begin
    # 1. Forward-mode Jacobian (`jvp!` with `I`) matches `evaluate_and_jacobian!`
    @var a1 a2 a3 p1 p2
    S_jf = System(
        [
            a1^3 + p1 * a1 * a2 - a3^2 + p2,
            a2^2 - p2 * a1 * a3 + a1 + a2 + a3,
            (a1 + a2)^2 * a3 - p1 * a2^3 - 1,
        ], [a1, a2, a3], [p1, p2]
    )
    F_jf = InterpretedSystem(S_jf)
    x_jf = ComplexF64[0.7 + 0.2im, -0.4 + 0.5im, 1.1 - 0.3im]
    p_jf = ComplexF64[0.9 - 0.1im, -0.6 + 0.4im]
    u_ref, J_ref = zeros(ComplexF64, 3), zeros(ComplexF64, 3, 3)
    ModelKit.evaluate_and_jacobian!(u_ref, J_ref, F_jf, x_jf, p_jf)
    u_fwd, J_fwd = zeros(ComplexF64, 3), zeros(ComplexF64, 3, 3)
    ModelKit.jvp!(u_fwd, J_fwd, F_jf, x_jf, LinearAlgebra.I, p_jf)
    @test norm(u_fwd - u_ref) ≤ 1.0e-14 * norm(u_ref)
    @test norm(J_fwd - J_ref) ≤ 1.0e-14 * norm(J_ref)

    # 2. ComplexDF64 fast incremental linear-parameter Taylor matches generic TaylorVector{4}
    CF = HomotopyContinuation.ComplexDF64
    x_dd = CF.(x_jf)
    x1_dd = CF[CF(0.05, -0.02), CF(-0.03, 0.04), CF(0.02, 0.01)]
    x2_dd = CF[CF(-0.01, 0.005), CF(0.007, -0.004), CF(-0.002, 0.003)]
    p0_dd = CF.(p_jf)
    dp_dd = CF[CF(-0.3, 0.2), CF(0.5, -0.1)]
    tx1 = ModelKit.TaylorVector{1}(CF, 3)
    tx2 = ModelKit.TaylorVector{2}(CF, 3)
    tx3 = ModelKit.TaylorVector{3}(CF, 3)
    tp2 = ModelKit.TaylorVector{2}(CF, 2)
    tx4_1 = ModelKit.TaylorVector{4}(CF, 3)
    tx4_2 = ModelKit.TaylorVector{4}(CF, 3)
    tx4_3 = ModelKit.TaylorVector{4}(CF, 3)
    tp4 = ModelKit.TaylorVector{4}(CF, 2)
    for i in 1:3
        tx1.data[1, i] = tx2.data[1, i] = tx3.data[1, i] =
            tx4_1.data[1, i] = tx4_2.data[1, i] = tx4_3.data[1, i] = x_dd[i]
        tx2.data[2, i] = tx3.data[2, i] = tx4_2.data[2, i] = tx4_3.data[2, i] = x1_dd[i]
        tx3.data[3, i] = tx4_3.data[3, i] = x2_dd[i]
    end
    for i in 1:2
        tp2.data[1, i] = tp4.data[1, i] = p0_dd[i]
        tp2.data[2, i] = tp4.data[2, i] = dp_dd[i]
    end
    uf1, uf2, uf3 = zeros(CF, 3), zeros(CF, 3), zeros(CF, 3)
    ug1, ug2, ug3 = zeros(CF, 3), zeros(CF, 3), zeros(CF, 3)
    ModelKit.taylor!(uf1, Val(1), F_jf, tx1, tp2; incremental = false)
    ModelKit.taylor!(uf2, Val(2), F_jf, tx2, tp2; incremental = true)
    ModelKit.taylor!(uf3, Val(3), F_jf, tx3, tp2; incremental = true)
    ModelKit.taylor!(ug1, Val(1), F_jf, tx4_1, tp4; incremental = false)
    ModelKit.taylor!(ug2, Val(2), F_jf, tx4_2, tp4; incremental = false)
    ModelKit.taylor!(ug3, Val(3), F_jf, tx4_3, tp4; incremental = false)
    @test Float64(norm(uf1 - ug1) / norm(ug1)) < 1.0e-29
    @test Float64(norm(uf2 - ug2) / norm(ug2)) < 1.0e-29
    @test Float64(norm(uf3 - ug3) / norm(ug3)) < 1.0e-29

    # 3. Fused DD parameter interpolation, reuse_at, and slope cache invalidation on retarget!
    q_jf = ComplexF64[0.2 + 0.7im, 1.3 - 0.5im]
    H_jf = ParameterHomotopy(F_jf, p_jf, q_jf)
    S_seg = HomotopyContinuation.HCCore.make_segment(H_jf)
    B_dd = HomotopyContinuation.HCCore.Extended{CF}(H_jf, 3)
    HomotopyContinuation.set_segment!(S_seg, H_jf, 0.25, 0.0)
    HomotopyContinuation.HCCore.extended_parameters_at!(B_dd.p, S_seg, H_jf, 0.4, B_dd.L)
    HomotopyContinuation.HCCore.extended_taylor_params!(B_dd, S_seg, H_jf, 0.4; reuse_at = true)
    dp_exp1 = CF[CF(-0.25) * (CF(p_jf[i]) - CF(q_jf[i])) for i in 1:2]
    @test Float64(norm(B_dd.tp_lin.data[2, :] - dp_exp1)) < 1.0e-30
    # Retargeting must bump H.version and invalidate cached slope
    q_new = ComplexF64[-1.1 + 0.2im, 0.4 + 0.9im]
    HomotopyContinuation.retarget_homotopy!(H_jf, p_jf, q_new)
    HomotopyContinuation.HCCore.extended_parameters_at!(B_dd.p, S_seg, H_jf, 0.4, B_dd.L)
    HomotopyContinuation.HCCore.extended_taylor_params!(B_dd, S_seg, H_jf, 0.4; reuse_at = true)
    dp_exp2 = CF[CF(-0.25) * (CF(p_jf[i]) - CF(q_new[i])) for i in 1:2]
    @test Float64(norm(B_dd.tp_lin.data[2, :] - dp_exp2)) < 1.0e-30

    # 4. Scale-invariant DD homogeneous contraction check: singular (corank 1 & 2) vs regular
    @var u1 u2 tp
    # Corank-2 singularity at (1, 1) when tp = 0
    S_c2 = System(
        [(u1 - 1)^2 + (u2 - 1)^3 - tp, (u1 - 1) * (u2 - 1) + (u2 - 1)^2 - tp],
        [u1, u2], [tp]
    )
    F_c2 = InterpretedSystem(S_c2)
    E_c2 = HomotopyContinuation.Endgame(
        ParameterHomotopy(F_c2, ComplexF64[1.0], ComplexF64[0.0]),
        [ComplexF64[2.0, 2.0]]; endgame = EndgameOptions(:regular, :default)
    )
    @test HomotopyContinuation.HCCore._dd_linear_singular_check!(E_c2, ComplexF64[1.0, 1.0])

    # Tightly-conditioned regular zero (Δ = 1e-6) must NEVER be misclassified as singular
    S_reg_tight = System([(u1 - 1)^2 - 1.0e-12 - tp, (u2 - 1) - tp], [u1, u2], [tp])
    F_rt = InterpretedSystem(S_reg_tight)
    E_rt = HomotopyContinuation.Endgame(
        ParameterHomotopy(F_rt, ComplexF64[1.0], ComplexF64[0.0]),
        [ComplexF64[2.0, 2.0]]; endgame = EndgameOptions(:regular, :default)
    )
    @test !HomotopyContinuation.HCCore._dd_linear_singular_check!(E_rt, ComplexF64[1.0 + 1.0e-6, 1.0])

    # 5. `_dd_polish_target!` must never clobber `E.confirm.seg` (resumed after DD pause)
    HomotopyContinuation.set_segment!(E_rt.confirm.seg, E_rt.homotopy, 0.1, 0.0)
    seg_before = E_rt.confirm.seg.seg
    xd_pol = HomotopyContinuation.HCCore._dd_polish_target!(E_rt, ComplexF64[1.0 + 1.0e-6 + 1.0e-8, 1.0 + 1.0e-8])
    @test xd_pol !== nothing
    @test E_rt.confirm.seg.seg == seg_before
end

@testset "Independent paths in large SIMD batches" begin
    hc = HomotopyContinuation
    for n in (0, 1, 47, 48, 49, 1600, 4608, 4895, 4896, 8652, 11904, 33280)
        chunks = hc.HCCore._first_pass_chunks(n)
        ranges = [hc.HCCore._first_pass_range(chunks, c) for c in 1:chunks.count]
        @test collect(Iterators.flatten(ranges)) == 1:n
        @test all(r -> !isempty(r) && (last(r) == n || length(r) % hc.HCCore.BATCH_W == 0), ranges)
    end
    chunks = hc.HCCore._first_pass_chunks(10000)
    @test length(hc.HCCore._first_pass_range(chunks, 1)) == 6 * hc.HCCore.BATCH_CHUNK
    @test length(hc.HCCore._first_pass_range(chunks, chunks.count - 1)) == 2 * hc.HCCore.BATCH_CHUNK
    @var x y p
    F = System([x^40 - p, y^40 - p], [x, y], [p])
    H = ParameterHomotopy(InterpretedSystem(F), [1.0], [1.1])
    roots = [cispi(j / 20) for j in 0:39]
    starts = [ComplexF64[a, b] for a in roots for b in roots]
    R1 = solve(H, starts; workers = 1, certify = :none, show_progress = false)
    R2 = solve(H, starts; workers = 2, certify = :none, show_progress = false)
    @test nregular(R1) == nregular(R2) == length(starts)
    @test all(
        i -> R1.records[i].start == i &&
            R1.records[i].x ≈ 1.1^(1 / 40) .* starts[i], eachindex(starts)
    )
    @test all(r -> first(r.attempts).accepted_steps > 0, R1.records)
    @test all(i -> isequal(R1.records[i].x, R2.records[i].x), eachindex(starts))
end

@testset "The batch endgame keeps the two regular branches separate" begin
    @var x y p
    # For p from 1 to 0, u = 1 - 10p runs from -9 to 1. The imaginary
    # part of a(u) vanishes only at 0 and 1, where a(u) is nonzero.
    # A full step at u = 0 can exchange the branches without losing a root.
    a(u) = 1 + 0.01u^2 + 0.001u^3 - 2.02u^4 + 2im * u^4 * (1 - u)
    F = System([x^2 - a(1 - 10p)^2, y^4 - 1], [x, y], [p])
    H = ParameterHomotopy(InterpretedSystem(F), [1.0], [0.0])
    points(u) = [ComplexF64[s * a(u), q] for s in (-1, 1) for q in (1, im, -1, -im)]
    starts, targets = points(-9.0), points(1.0)
    R = solve(H, starts; workers = 1, certify = :none, show_progress = false)
    @test nregular(R) == 8
    for (i, r) in enumerate(R.records)
        @test r.start == i
        @test r.x ≈ targets[i]
    end
end

# A custom system without a `worker_system` method. The buffer is shared if it is not copied.
struct BufferedSystem{S}
    F::S
    y::Vector{ComplexF64}
end
Base.size(G::BufferedSystem) = size(G.F)
ModelKit.parameters(G::BufferedSystem) = ModelKit.parameters(G.F)
function ModelKit.evaluate_and_jacobian!(u, U, G::BufferedSystem, x, p = nothing)
    G.y .= x
    yield()
    ModelKit.evaluate_and_jacobian!(u, U, G.F, x == G.y ? x : fill(NaN + 0im, length(x)), p)
    return nothing
end
ModelKit.evaluate!(u, G::BufferedSystem, x, p = nothing) = ModelKit.evaluate!(u, G.F, x, p)
ModelKit.taylor!(u, v::Val, G::BufferedSystem, x::ModelKit.TaylorVector, p; kw...) =
    ModelKit.taylor!(u, v, G.F, x, p; kw...)

@testset "Copy custom systems for several threads" begin
    @var x y a b
    F = System([x^8 - a, y^4 - b * x], [x, y], [a, b])
    p, q = ComplexF64[1, 1], ComplexF64[2 + im, 3 - im]
    starts = [[cispi(k / 4), cispi(k / 16 + l / 2)] for k in 0:7 for l in 0:3]
    G = BufferedSystem(InterpretedSystem(F), zeros(ComplexF64, 2))
    copied = HomotopyContinuation.worker_system(G)
    @test copied.y !== G.y && copied.F.jac_ComplexF64 !== G.F.jac_ComplexF64
    H = ParameterHomotopy(G, p, q)
    @test HomotopyContinuation.HCCore._default_workers(H) == Threads.nthreads(:default)
    R = solve(H, starts; certify = :none, threading = false, show_progress = false)
    @test nsolutions(R) == 32 && all(x -> norm(F(x, q)) < 1.0e-10, solutions(R))
    for kw in ((;), (; threading = true), (; workers = 4))
        T = solve(H, starts; certify = :none, show_progress = false, kw...)
        @test [r.x for r in T.records] == [r.x for r in R.records]
    end
end

@testset "Parallel start validation and residual fill" begin
    @var x y a b
    F = InterpretedSystem(System([x^16 - a, y^16 - b], [x, y], [a, b]))
    p = ComplexF64[1.0, 1.0]
    q = ComplexF64[1.5 + 0.2im, 0.8 - 0.3im]
    H = ParameterHomotopy(F, p, q)
    # 256 roots (> chunk size 64) with interspersed invalid starts at known indices.
    valid_pts = [ComplexF64[cispi(k / 8), cispi(l / 8)] for k in 0:15 for l in 0:15]
    starts = copy(valid_pts)
    bad_expected = [1, 64, 65, 130, 200, 256]
    for idx in bad_expected
        starts[idx] = ComplexF64[5.0 + idx * 0.01, -3.0]
    end
    bad1 = HomotopyContinuation.HCCore._invalid_starts(H, starts, nothing, 1)
    bad4 = HomotopyContinuation.HCCore._invalid_starts(H, starts, nothing, 4)
    @test bad1 == bad_expected
    @test bad4 == bad1

    # Wrong-length start still throws DimensionMismatch synchronously under multi-worker validation.
    starts_dim = copy(valid_pts)
    starts_dim[150] = ComplexF64[1.0]
    @test_throws DimensionMismatch HomotopyContinuation.HCCore._invalid_starts(H, starts_dim, nothing, 4)

    # Full solve with workers = 1 vs workers = 4 produces identical residuals, condition numbers, and statuses.
    R1 = solve(H, starts; targets = :regular, endgame = nothing, certify = :none, workers = 1, show_progress = false)
    R4 = solve(H, starts; targets = :regular, endgame = nothing, certify = :none, workers = 4, show_progress = false)
    @test length(R1.records) == length(R4.records) == length(starts)
    @test findall(r -> r.status === :invalid_start, R4.records) == bad_expected
    @test all(
        i -> R1.records[i].status === R4.records[i].status &&
            isequal(R1.records[i].residual, R4.records[i].residual) &&
            isequal(R1.records[i].cond, R4.records[i].cond),
        eachindex(R1.records)
    )

    # Direct `_fill_residuals!` parity on both square and overdetermined systems.
    recs1 = [deepcopy(r) for r in R1.records]
    recs4 = [deepcopy(r) for r in R1.records]
    for r in recs1
        r.residual = NaN; r.cond = NaN
    end
    for r in recs4
        r.residual = NaN; r.cond = NaN
    end
    HomotopyContinuation.HCCore._fill_residuals!(recs1, F, q, 1)
    HomotopyContinuation.HCCore._fill_residuals!(recs4, F, q, 4)
    @test all(
        i -> isequal(recs1[i].residual, recs4[i].residual) &&
            isequal(recs1[i].cond, recs4[i].cond),
        eachindex(recs1)
    )
    F_over = InterpretedSystem(System([x^16 - a, y^16 - b, x^16 + y^16 - a - b], [x, y], [a, b]))
    HomotopyContinuation.HCCore._fill_residuals!(recs1, F_over, q, 1)
    HomotopyContinuation.HCCore._fill_residuals!(recs4, F_over, q, 4)
    @test all(
        i -> isequal(recs1[i].residual, recs4[i].residual) &&
            isequal(recs1[i].cond, recs4[i].cond),
        eachindex(recs1)
    )
end

# A retrack that succeeds in Float64 must not keep the extended-precision point of an
# earlier failed attempt: certification reads `x_ext` and would check the wrong point.
@testset "retracked endpoints carry no stale extended-precision point" begin
    # Lagrange equations of a maximum likelihood problem (11 equations, 9 unknowns)
    @var p[1:6] l[1:3] u[1:6]
    p0, p1, p2, p3, p4, p5 = p
    f = [
        p0 + p1 + p2 + p3 + p4 + p5 - 1,
        20p0 * p2 * p4 - 10p0 * p3^2 - 8p1^2 * p4 + 4p1 * p2 * p3 - p2^3,
        100p0 * p2 * p5 - 20p0 * p3 * p4 - 40p1^2 * p5 + 4p1 * p2 * p4 + 2p1 * p3^2 - p2^2 * p3,
        100p0 * p3 * p5 - 40p0 * p4^2 - 20p1 * p2 * p5 + 4p1 * p3 * p4 + 2p2^2 * p4 - p2 * p3^2,
        20p1 * p3 * p5 - 8p1 * p4^2 - 10p2^2 * p5 + 4p2 * p3 * p4 - p3^3,
    ]
    A = [
        +        -3 + im 9 + 6im -9 - 6im 9 + 5im 2 - 5im
        +        -5 + 7im 5im -1 + 3im -7 -7 + 2im
        +        -3 - 2im 1 + 4im 9 + 3im 1 - 5im 3 + 5im
    ]
    likelihood = [p[i] * sum(conj(A[j, k]) * differentiate(f[k], p[i]) * l[j] for j in 1:3, k in 1:5) - u[i] for i in 1:6]
    F = System([likelihood; f], [p; l], u)
    start_parameters = ComplexF64[
        1.2234278559508496 + 0.14824187890443705im,
        -3.7801576688836778 + 1.7813615338138642im,
        -0.3504604606446421 - 6.008114377302947im,
        1.2729731820685184 + 0.76818640373082im,
        -8.204517609796383 - 4.085684140997358im,
        2.3757240964863424 - 0.8648081585318335im,
    ]
    target_parameters = ComplexF64[
        0.42679217934573893 + 0.35741750408395934im,
        1.020545097571848 + 0.84284607971737im,
        2.286391430959236 + 1.7516372841195966im,
        1.4918194624361671 + 1.3909830861311339im,
        0.9597123767161189 + 0.6547159510204813im,
        0.1967395335267339 + 0.19617477552651438im,
    ]
    starts = [
        ComplexF64[
            0.0011383045416663029 - 0.006296704438149647im,
            0.06761784763916097 - 0.03170044798343274im,
            0.1617929559848292 - 0.029125596584564976im,
            0.357895217345565 - 0.058242069960561534im,
            0.3158261969679705 + 0.0799606184139952im,
            0.09572947752080807 + 0.0454042005527137im,
            -18.89395698011959 + 4.783656374127741im,
            0.4736837759212438 - 3.8566728375487944im,
            4.7036509678264515 + 12.726228136689183im,
        ],
        ComplexF64[
            0.0045392319852100155 - 0.00019018908304318564im,
            0.03706783974121225 - 0.06028764555392508im,
            0.28104715780246636 + 0.056754940852711794im,
            0.10497046344106958 - 0.14495968466754308im,
            0.5691084936981265 + 0.07957044902256627im,
            0.003266813331915246 + 0.06911212942923327im,
            -1.4658554240538573 - 0.4975451181540393im,
            -0.22843686141119837 - 0.9828209681139785im,
            -1.4298871654954257 + 4.957565392785473im,
        ],
        ComplexF64[
            0.005533543836417984 + 0.002723963102453747im,
            0.04741973835501224 - 0.007128447776581432im,
            0.18152478641077294 - 0.06335034464664302im,
            0.35621373231245623 - 0.06764828491416029im,
            0.3188099164191932 + 0.05805595397700585im,
            0.09049828266614736 + 0.07734716025792515im,
            12.624686615363938 - 4.0222553593697015im,
            5.6768416649756706 + 0.5734556842628427im,
            -8.200417069308575 - 17.10103596387763im,
        ],
    ]
    H = ParameterHomotopy(F, start_parameters, target_parameters)
    R = solve(
        H, starts; targets = :regular, certify = :full, verify = :none,
        endgame = nothing, tearing = :none, show_progress = false
    )
    @test nsolutions(R) == 3
    @test isempty(R.unsure)
    @test ndistinct_certified(R.certification) == 3
    @test all(R.records) do r
        r.x_ext === nothing || isapprox(ComplexF64.(r.x_ext), r.x; rtol = 1.0e-8)
    end
end
