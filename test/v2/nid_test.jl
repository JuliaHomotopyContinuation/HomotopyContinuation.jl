@testset "Numerical Irreducible Decomposition" begin
    @testset "Union of 1 2-dim, 2 1-dim and 8 points" begin
        @var x, y, z
        p = (x * y - x^2) + 1 - z
        q = x^4 + x^2 - y - 1
        F = [
            p * q * (x - 3) * (x - 5)
            p * q * (y - 3) * (y - 5)
            p * (z - 3) * (z - 5)
        ]

        W = regeneration(F)
        @test degree.(W) == [2, 8, 8]

        dec = decompose(W)
        @test all(is_irreducible, dec)

        # sorting
        W = regeneration(F; sorted = false, show_progress = false)
        @test degree.(W) == [2, 8, 8]

        # limited codimension
        W = regeneration(F; max_codim = 2, show_progress = false)
        @test degree.(W) == [2, 8]

        # no threading
        N = nid(F; threading = false, show_progress = false)
        @test isa(N, NumericalIrreducibleDecomposition)

        # bad seed
        s = UInt32(62)
        N = nid(F; seed = s, show_progress = false)
        degs = degrees(N)
        @test seed(N) == s
        @test degs[2] == [2]
        @test degs[1] == [4, 4]

        N = nid(F; seed = nothing, show_progress = false)
        @test seed(N) isa UInt64  # v3 records the generated seed.

        # options
        N_fails = nid(
            F;
            endgame_options = EndgameOptions(; finish_budget = 1, segment_budget = 1, confirm_budget = 1, max_total_cost = 0),
            show_progress = false,
        )
        @test isempty(witness_sets(N_fails))

        N2 = nid(
            F;
            monodromy_options = MonodromyOptions(; trace_test_tol = 1.0e-5),
            show_progress = false,
        )
        @test isa(N2, NumericalIrreducibleDecomposition)

        N = nid(F; show_monodromy_progress = true, show_progress = false)
        @test isa(N, NumericalIrreducibleDecomposition)

        N = nid(F; warning = false, show_progress = false)
        @test isa(N, NumericalIrreducibleDecomposition)

        # number of components
        @test ncomponents(N2) == 11
        @test ncomponents(N2, dims = [1, 2]) == 3
        @test ncomponents(N2, 1) == 2
        @test n_components(N2) == 11
        @test n_components(N2, dims = [1, 2]) == 3
        @test n_components(N2, 1) == 2
    end

    @testset "randomization" begin
        @var x y
        f = System([(x - 1)^2; x - 1], variables = [x, y])
        N = nid(f; sorted = :randomized, show_progress = false)
        degs = degrees(N)
        @test degs[1] == [1]
    end

    @testset "rational systems" begin
        @var x y z
        g = System([x^2 + y^2 - z; x / (y - 1) + y + z - 1], variables = [x, y, z])
        N = nid(g)
        W = first(witness_sets(N)[1])
        @test ncomponents(N) == 1
        @test degree(W) == 4
        p = randn(3)
        q = solutions(W)[1]
        @test !membership(p, W)
        @test membership(q, W)
        U = intersect(W, x / (y - 1) + y + z - 1)
        @test degree(U) == 4
        V = intersect(W, x * y^3 - z^4 + x^3 - 8)
        @test degree(V) == 16
    end

    @testset "Hypersurface of degree 5" begin
        @var x[1:4]
        f = rand_poly(ComplexF64, x, 5)
        Hyp = System([f], variables = x)

        N_Hyp = numerical_irreducible_decomposition(Hyp, show_progress = false)
        @test degrees(N_Hyp) == Dict(3 => [5])
        @test ncomponents(N_Hyp) == 1
    end

    @testset "Curve of degree 6" begin
        @var x[1:3]
        f = rand_poly(ComplexF64, x, 2)
        g = rand_poly(ComplexF64, x, 3)
        Curve = System([f; g], variables = x)

        N_Curve = nid(Curve, show_progress = false)
        @test degrees(N_Curve) == Dict(1 => [6])
        @test ncomponents(N_Curve) == 1
    end

    @testset "Homogeneous systems" begin
        @var x[1:4]

        a = x[1]^2 + x[2]^2 + x[3]^2 + x[4]^2
        b = x[1]^3 + x[2]^3 + 2x[3]^3 + 3x[4]^3
        c = x[1]^4 + 2x[2]^4 + 4x[3]^4 - x[4]^4
        G = System([a * c; b * c]; variables = x)
        N = nid(G; show_progress = false)
        @test degrees(N) == Dict(2 => [4], 1 => [6])
        @test ncomponents(N) == 2

        Ws = witness_sets(N)
        W1, W2 = Ws[1][1], Ws[2][1]
        @test all(W -> W.projective, [W1; W2])
        @test all(W -> is_linear(linear_subspace(W)), [W1; W2])
    end

    @testset "Overdetermined Test" begin
        @var x y z
        TwistedCubicSphere =
            [x * z - y^2; y - z^2; x - y * z; rand_poly(ComplexF64, [x; y; z], 1)]

        N_TwistedCubicSphere = nid(TwistedCubicSphere)
        @test degrees(N_TwistedCubicSphere) == Dict(0 => [1, 1, 1])
        @test ncomponents(N_TwistedCubicSphere) == 3
    end

    @testset "Three Lines" begin
        ###  Example from
        ### https://bertini.nd.edu/BertiniExamples/Chap8PositiveDimensional/ThreeLines.input
        @var x, y, z
        f = x * z + y
        g = y * z + x
        ThreeLines = System([f; g], variables = [x; y; z])

        N_ThreeLines = nid(ThreeLines, show_progress = false)
        @test degrees(N_ThreeLines) == Dict(1 => [1; 1; 1])
        @test ncomponents(N_ThreeLines) == 3
    end

    @testset "ACR" begin
        @var xx_Di, xx_Da, xx_Ya, xx_Yi
        @var xx_CXY, xx_CXYp, xx_G, xx_CNA, xx_X
        @var xx_A, xx_N, xx_CXA, xx_T, xx_CXT, xx_Xp


        F_ACR = [
            -(5 / 3) * xx_Di + (2 / 3) * xx_Da,
            (5 / 3) * xx_Di - (2 / 3) * xx_Da,
            -(1 / 3) * xx_Ya * xx_X - (2 / 3) * xx_Ya +
                (5 / 6) * xx_Yi +
                (6 / 5) * xx_CXY +
                4 * xx_CXYp,
            -8 * xx_Da * xx_Yi + (5 / 7) * xx_G * xx_CNA + (2 / 3) * xx_Ya -
                (49 / 30) * xx_Yi,
            8 * xx_Da * xx_Yi - (5 / 7) * xx_G * xx_CNA + (4 / 5) * xx_Yi,
            8 * xx_Da * xx_Yi - (5 / 7) * xx_G * xx_CNA +
                (2 / 3) * xx_A * xx_N +
                (4 / 5) * xx_Yi - (8 / 3) * xx_CNA,
            -(2 / 3) * xx_A * xx_N - (7 / 8) * xx_A * xx_X +
                (8 / 3) * xx_CNA +
                (5 / 7) * xx_CXA,
            -(2 / 3) * xx_A * xx_N + (8 / 3) * xx_CNA - (5 / 2) * xx_N + 1,
            -(1 / 3) * xx_Ya * xx_X - (7 / 8) * xx_A * xx_X - xx_X * xx_T - (4 / 3) * xx_X +
                (6 / 5) * xx_CXY +
                3 * xx_CXT +
                (5 / 7) * xx_CXA +
                1,
            (1 / 3) * xx_Ya * xx_X - (26 / 5) * xx_CXY,
            4 * xx_CXY - 4 * xx_CXYp,
            4 * xx_CXYp - 5 * xx_Xp,
            -xx_X * xx_T + 3 * xx_CXT,
            xx_X * xx_T - 3 * xx_CXT,
            (7 / 8) * xx_A * xx_X - (5 / 7) * xx_CXA,
        ]

        N_ACR = nid(F_ACR, show_progress = false)
        @test degrees(N_ACR) == Dict(4 => [7])
    end


    @testset "Union of a sphere, a line, and a point" begin
        @var x, y, z

        S = [x^2 + y^2 + z^2 - 1] #The sphere
        L = [2 * x - z, 2 * y - z] #The line (t,t,2t)
        P = [x + y + 2 * z - 4, y - z, x - z] #The point (1,1,1)

        F = System([s * l * p for s in S for l in L for p in P])

        NID =
            numerical_irreducible_decomposition(F; seed = 0x7a4845b9, show_progress = false)

        @test ncomponents(NID, 0) == 1
        @test degrees(NID)[0] == [1]
    end

    @testset "trace test with cached point traces" begin
        @var x y
        circle, cubic = x^2 + y^2 - 1, y - x^3 + 2x - 1
        line1, line2 = x - 2y, x + y - 3
        # v2.24.1 lines 314-412. Keep the two fixtures, seeds and assertion lines.
        # v3 caches the defects on one slice and checks unions on tilted slices.
        function setup(f, seed)
            W = only(regeneration(System([f]); show_progress = false, seed))
            P = solutions(W)
            S = HC.NumericalAlgebraicGeometry._slice_data(W, Random.Xoshiro(seed))
            b = HC.Monodromy.slice_trace_indices(S.family)
            primary = HC.NumericalAlgebraicGeometry._parallel_trace_cache(W.support, P, W.slice; seed)
            second = HC.Monodromy.tilted_traces(S.F, P, S.p0, b, seed, 1; family = S.family)
            third = HC.Monodromy.tilted_traces(
                S.F, P, S.p0, b, seed, 1;
                family = S.family, salt = 0xc6a4a7935bd1e995
            )
            W, P, (; primary, second, third, S), MonodromyOptions().trace_tol
        end
        on(g, P) = findall(p -> abs(System([g], [x, y])(p)[1]) < 1.0e-8, P)
        function linear(W, P, S, i)
            HC.Monodromy.slice_is_linear(
                S.family, HC.InterpretedSystem(system(W)), S.F, S.p0,
                P[i], UInt64(0x5be0f3a1)
            )
        end
        function combine(P, PT, tol, orbits)
            parent = collect(eachindex(P))
            for orbit in orbits, j in orbit
                HC.HomotopyContinuationCore.Certification.uf_union!(parent, first(orbit), j)
            end
            verified = falses(length(P))
            unproved = falses(length(P))
            unions = HC.Monodromy._combine_trace_orbits!(
                parent, verified, Dict{Int, Float64}(),
                unproved, PT.primary, () -> PT.second, () -> PT.third, tol
            )
            # A numerical union has no certified path between its constituent orbits.
            sort([u.indices for u in unions]), verified, unproved
        end
        function split_group(PT, ids, tol)
            HC.Monodromy._split_trace_group!(Vector{Int}[], ids, PT.primary, () -> PT.second, tol)
        end
        # Two components, each split into several orbits.
        W, P, PT, tol = setup(circle * cubic, 0x2d4c1a73)
        A, B = on(circle, P), on(cubic, P)
        trace(I) = HC.Monodromy.partition_trace_error(PT.primary, I)
        @test trace(A) < tol && trace(B) < tol && trace(B[1:2]) > tol
        orbits = [[A[1]], [A[2]], B[1:2], [B[3]]]
        groups, verified, unproved = combine(P, PT, tol, orbits)
        @test groups == sort([A, B]) && all(verified) && all(unproved) &&
            sort(degree.(decompose(W; seed = 0x2d4c1a73, show_progress = false))) == [2, 3]
        # A zero trace alone does not establish minimality.
        AB = sort([A; B])
        @test split_group(PT, A, tol) == [A] && HC.Monodromy.partition_trace_error(PT.second, A) < tol
        @test trace(AB) < tol && !isnothing(HC.Monodromy._trace_split(AB, PT.primary, () -> PT.second, tol))
        @test Set(Set.(split_group(PT, AB, tol))) == Set([Set(A), Set(B)])
        mixed = [[A[1], B[1]], [A[2]; B[2:3]]]
        @test isempty(first(combine(P, PT, tol, mixed)))

        # A singleton with a small trace is not a union of orbits.

        # v2 used allow_single_point. v3 checks linearity separately from orbit unions.
        W, P, PT, tol = setup(line1 * line2 * circle, 0x5be0f3a1)
        l1, l2, C = only(on(line1, P)), only(on(line2, P)), on(circle, P)
        @test Set(i for i in eachindex(P) if trace([i]) < tol) == Set([l1, l2])
        groups, verified, _ = combine(P, PT, tol, [[i] for i in eachindex(P)])
        is_line = [linear(W, P, PT.S, i) for i in eachindex(P)]
        @test groups == [sort(C)] && all(verified[C])
        @test !verified[l1] && !verified[l2]
        @test is_line[l1] && is_line[l2] && !any(is_line[C])
        part = monodromy_decompose!(system(W), copy.(P), W.slice; seed = 0x5be0f3a1, workers = 1)
        closed = falses(length(P))
        for (g, passed) in zip(part.components, part.verified)
            passed && length(g) == 1 && (closed[only(g)] = true)
        end
        parent = collect(eachindex(P))
        jump = copy(parent)
        jump[l1], jump[l2] = l2, l1
        swap!() = HC.Monodromy._merge_numerical_loop!(parent, jump, closed)
        @test findall(closed) == sort([l1, l2]) && !swap!() && parent == eachindex(P)
        # v2 joined them on the second swap. v3 keeps them closed. Open labels can merge.
        active = copy(parent)
        @test !swap!() && parent == eachindex(P) && HC.Monodromy._merge_numerical_loop!(active, jump, falses(length(P))) &&
            HC.HomotopyContinuationCore.Certification.uf_find(active, l1) == HC.HomotopyContinuationCore.Certification.uf_find(active, l2)
    end

    @testset "trace_precheck!" begin
        @var x y
        F = System([(x^2 + y^2 - 1) * (y - x^3 + 2x - 1)])
        _, opts = HC.Monodromy._monodromy_input(F, :slice; seed = 0x2d4c1a73, workers = 1)
        W = only(regeneration(F; show_progress = false, seed = opts.seed))
        P, L = solutions(W), linear_subspace(W)
        S = HC.NumericalAlgebraicGeometry._slice_data(W, Random.Xoshiro(opts.seed))
        b = HC.Monodromy.slice_trace_indices(S.family)
        # v3 uses this polished trace before it runs a loop.
        precheck(Q) = HC.Slices.parallel_trace_error(
            S.F, Q, S.p0, b,
            Random.Xoshiro(opts.seed ⊻ 0x243f6a8885a308d3); workers = 1, polish = true
        )
        full = HC.Monodromy._monodromy_solve_subspace(system(W), P, L; opts)
        @test precheck(P) < opts.trace_tol && is_success(full) && full.statistics.tracked_paths == 0
        @test opts.trace_tol < precheck(P[1:3]) < Inf
        @test let M = HC.Monodromy._monodromy_solve_subspace(system(W), P[1:3], L; opts)
            is_success(M) && M.statistics.tracked_paths > 0 && nresults(M) == length(P) == 5
        end
    end
end
