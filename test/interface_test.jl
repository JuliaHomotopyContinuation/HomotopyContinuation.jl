struct _NoWorkerHomotopy <: HomotopyContinuation.AbstractHomotopy end
HomotopyContinuation.HomotopyContinuationCore.has_worker_homotopy(::_NoWorkerHomotopy) = false
struct _CopiedHomotopy <: HomotopyContinuation.AbstractHomotopy end

@testset "Solver interface" begin
    @var x p t
    G = System([x^2 - 1], [x])
    F = System([x^2 - 4], [x])
    A = System([x^2 - p], [x], [p])
    H = Homotopy([x^2 - (4 - 3t)], [x], t)
    starts = [[-1.0], [1.0]]
    opts = (; seed = UInt32(17), threading = false, show_progress = false)
    par = (; start_parameters = [1.0], target_parameters = [4.0])
    roots(r) = sort(real.(only.(collect(solutions(r)))))
    for run in (
            (; kw...) -> solve(G, F, starts; opts..., kw...),
            (; kw...) -> solve(A, starts; opts..., par..., kw...),
            (; kw...) -> solve(H, starts; opts..., kw...),
            (; kw...) -> solve(F; opts..., kw...),
        )
        it = run(; iterator_only = true)
        @test roots(it) ≈ [-2, 2]
        @test nsolutions(it) == nresults(it) == ntracked(it) == 2
        @test bitmask(it) === nothing
        @test count(bitmask(is_real, it)) == 2
        @test sort(only.(collect(real_solutions(it)))) ≈ [-2, 2]
        mask = Bool[false, true]
        it2 = run(; iterator_only = true, bitmask = mask)
        mask[2] = false
        @test bitmask(it2) == [false, true]
        @test path_number(only(bitmask_filter(is_real, it2))) == 2
        @test length(bitmask_filter(_ -> false, it2)) == 0
        @test nresults(it2; only_real = true, only_nonsingular = true) == 1
        @test length(start_solutions(it2)) == 2
        @test ndistinct_certified(certify(F, it; threading = true, show_progress = false)) == 2
        R = run(; stop_early_cb = _ -> true)
        @test R.stopped && !is_complete(R) && length(R) == 1
        @test path_number(first(R)) == 1
        @test ncertified(certification(R)) == 1
        @test roots(run(; stop_early_cb = _ -> false)) ≈ [-2, 2]
        @test_throws ArgumentError run(; bitmask = mask)
        @test_throws DimensionMismatch run(; iterator_only = true, bitmask = [true])
        @test_throws ArgumentError run(; iterator_only = true, stop_early_cb = _ -> true)
    end
    @test only(roots(solve(A, [1.0]; opts..., par...))) ≈ 2
    @test_throws ArgumentError solve(F; progress = false, show_progress = false)
    @test_throws ArgumentError solve(F; threading = true, workers = 1)
    # As in v2, all threads are used unless `threading = false`.
    HC = HomotopyContinuation
    n = Threads.nthreads(:default)
    @test HC.HomotopyContinuationCore._default_workers() == HC.HomotopyContinuationCore._worker_count(nothing, nothing) == n
    @test HC.HomotopyContinuationCore._default_workers(false) == HC.HomotopyContinuationCore._worker_count(nothing, false) == 1
    # A custom homotopy is copied for each thread, unless it opts out.
    @test HC.HomotopyContinuationCore._default_workers(_CopiedHomotopy()) == n
    @test HC.HomotopyContinuationCore._default_workers(_NoWorkerHomotopy()) == 1
    @test_throws ArgumentError solve(F; options = TrackerOptions(), tracker_options = TrackerOptions())
    @test_throws ArgumentError solve(A, starts; par..., iterator_only = true, catch_interrupt = true)
    @test_throws DimensionMismatch solve(A, starts; start_parameters = [1.0], target_parameters = [2, 3])
    @test_throws ErrorException solve(A, starts; par..., stop_early_cb = _ -> error("callback"))
    paused = solve(A, starts; par..., catch_interrupt = true, stop_early_cb = _ -> throw(InterruptException()))
    @test paused.stopped && !is_complete(paused) && nregular(paused) == 1

    @test roots(solve([x^2 - 1], [x^2 - 4], starts; opts...)) ≈ [-2, 2]
    @test paths_to_track([x^2 - 4]) == 2
    @test ncertified(certify([x^2 - 4], [2.0])) == 1
    @test_throws DimensionMismatch solve(A, [[1.0, 2.0]]; par...)
    @test_throws DimensionMismatch first(solve(A, [[1.0, 2.0]]; par..., iterator_only = true))
    @test_throws DimensionMismatch solve(A, [Float64[]]; par...)
    @test nsolutions(solve(F; tracker_options = TrackerOptions(), endgame_options = EndgameOptions())) == 2

    @testset "Solver construction and solve settings" begin
        plain(r) = sprint(show, MIME"text/plain"(), r)
        for (make, method) in ((polyhedral, :polyhedral), (total_degree, :total_degree))
            S, xs = make(F; seed = 17)
            @test seed(S) == 17 && occursin("construction seed → 17", plain(S))
            @test occursin("start system → $method", plain(S))
            it = solve(S, xs; iterator_only = true)
            selected = solve(S, xs[2:2]; iterator_only = true)
            @test length(selected) == 1
            @test solution(only(selected)) ≈ solution(track(S, xs[2]))
            stopped = solve(S, xs; stop_early_cb = _ -> true)
            @test stopped.stopped && ntracked(stopped) == 1
            for R in (solve(S, xs), solve(S), it, selected, bitmask_filter(is_success, it), stopped)
                @test seed(R) == 17 && R.seed_from_solver && R.start_system === method
                @test occursin("construction_seed: 17", plain(R))
                @test occursin("start_system: :$method", plain(R))
                @test !occursin("random_seed", plain(R))
            end
            @test roots(it) ≈ roots(solve(S, xs)) ≈ [-2, 2]
            for R in (
                    solve(F; seed = 17, start_system = method, iterator_only = true),
                    solve(F; seed = 17, start_system = method, stop_early_cb = _ -> false),
                )
                @test seed(R) == 17 && !R.seed_from_solver && R.start_system === method
                @test occursin("random_seed: 17", plain(R))
            end
        end
        # A solver without a recorded seed still knows its actual start method.
        unseeded = Solver(F)
        R = solve(unseeded)
        @test isnothing(seed(unseeded)) && isnothing(seed(R)) && !occursin("seed", plain(R))
        @test R.start_system === :total_degree

        # With groups, total_degree builds a multihomogeneous start system.
        @var y z w
        grouped = System([x^2 - z^2, y^2 - w^2]; variable_groups = [[x, z], [y, w]])
        S, xs = total_degree(grouped; seed = 2)
        for r in (solve(S, xs), solve(S, xs; iterator_only = true))
            @test r.start_system === :multihomogeneous && seed(r) == 2
            @test r.projective_groups == [[1, 2], [3, 4]] && nsolutions(r) == 4
        end

        # Both immediate and delayed construction of a generic fiber keep its method.
        for method in (:total_degree, nothing)
            S = Solver(A; start_system = method, seed = UInt32(11))
            it = solve(S; target_parameters = [4.0], iterator_only = true)
            R = solve(S; target_parameters = [9.0])
            @test seed(R) === seed(it) === UInt32(11)
            @test it.start_system === R.start_system === :total_degree
            @test roots(R) ≈ [-3, 3] && roots(it) ≈ [-2, 2]
            supplied = solve(S, starts; par...)
            @test supplied.start_system === :none && !occursin("start_system", plain(supplied))
            @test seed(supplied) === UInt32(11) && supplied.seed_from_solver
        end
        S, xs = solver_startsolutions(
            A; generic_parameters = [1.0], target_parameters = [4.0],
            seed = 8, start_system = :total_degree
        )
        @test solve(S, xs).start_system === :total_degree
        @test solve(S, copy(xs)).start_system === :none
        @test seed(solve(S, xs)) == 8
        B, ys = solver_startsolutions(G, F, starts; gamma = nothing, seed = 13)
        @test seed(solve(B, ys)) == 13
        @test seed(solve(H, starts; seed = 9)) == 9
        # A sweep uses reusable solvers internally. Its seed belongs to the public call.
        pairs = solve(
            A, starts; start_parameters = [1.0], target_parameters = [[4.0], [9.0]],
            seed = 19, show_progress = false
        )
        @test all(r -> seed(r) == 19 && !r.seed_from_solver && r.start_system === :none, first.(pairs))
    end

    @testset "Independent targets" begin
        for targets in ([[4.0], [9.0]], [[9.0], [4.0]])
            its = solve(
                A, starts; opts..., start_parameters = [1.0], target_parameters = targets,
                iterator_only = true
            )
            @test all(it -> it isa ResultIterator, its)
            @test solver(its[1]) !== solver(its[2])
            for i in [2, 1, 2]
                z = sqrt(only(targets[i]))
                @test roots(its[i]) ≈ [-z, z]
            end
        end
        its = solve(
            A, starts; opts..., start_parameters = [1.0], target_parameters = [2, 3],
            transform_parameters = q -> [q^2], iterator_only = true, bitmask = [false, true]
        )
        @test [only(roots(it)) for it in its] ≈ [2, 3]
        pairs = solve(
            A, starts; start_parameters = [1.0], target_parameters = [[4.0], [9.0]],
            stop_early_cb = _ -> true, show_progress = false
        )
        @test all(pair -> first(pair).stopped && nsolutions(first(pair)) == 1, pairs)
        S = Solver(A; par..., threading = false)
        it = solve(S, starts; iterator_only = true)
        @test roots(solve(S, starts; target_parameters = [9.0])) ≈ [-3, 3]
        @test roots(it) ≈ [-2, 2]
        @test roots(solve(Solver(F); iterator_only = true)) ≈ [-2, 2]
        io = IOBuffer()
        solve(A, starts; start_parameters = [1.0], target_parameters = [[4.0], [9.0]], progress = io)
        @test occursin("# parameter sets solved: 2", String(take!(io)))

        # No intermediate redraw. The final panel still needs the last batch.
        live = TerminalProgress(io; live = true, color = false, interval = 600)
        solve(A, starts; start_parameters = [1.0], target_parameters = [[4.0], [9.0]], progress = live)
        panel = last(split(String(take!(io)), " /  done"))
        @test occursin("# parameter sets solved: 2", panel)
        @test occursin("# paths tracked: 4", panel)
        @test occursin("# solutions: 4", panel)
        paths = solve(F; opts..., iterator_only = true, start_system = :total_degree, certify = :none)
        C = certify(F, paths; batch_size = 1, show_progress = live)
        panel = last(split(String(take!(io)), " /  done"))
        @test occursin("Total # paths tracked: $(npaths(C))", panel)
        @test occursin("Selected paths: $(npaths(C))", panel)
    end

    @testset "Result operations" begin
        R = solve(F; opts...)
        @test path_results(R) == collect(R) == R.records
        @test path_number(R[end]) == 2
        @test results(solution, R; only_real = true, only_nonsingular = true) == solutions(R)
        @test nresults(R; only_real = true) == nreal(R; atol = 1.0e-6) == length(nonsingular(R)) == 2
        @test isempty(singular(R)) && isempty(at_infinity(R)) && isempty(failed(R))
        @test nnonsingular(R) == nfinite(R) == ntracked(R) == 2
        @test_throws ArgumentError real_solutions(R; atol = -1)
        @test is_real(R[1]) && is_nonsingular(R[1]) && is_finite(R[1])
        @test !is_failed(R[1]) && !is_singular(R[1]) && !is_at_infinity(R[1])
        @test nsolutions(solve([x^2 + 1]; opts...); only_real = true) == 0
        @test ncertified(certify(F, R; show_progress = false, threading = false)) == 2
        @test ncertified(certify(A, [2.0]; target_parameters = [4.0])) == 1
        @test ncertified(certify(F, R[1])) == 1
        @test ncertified(certify(F, path_results(R))) == 2
        @test_throws ArgumentError certify(A, [[2.0]], [4.0]; target_parameters = [9.0])
        repeated = solve(A, [[1.0], [1.0], [-1.0]]; par..., opts...)
        @test nsolutions(repeated) == 2
        @test nsolutions(repeated; multiple_results = true) == 3
        @test length(solutions(repeated; multiple_results = true)) == 3
    end

    @testset "Typed start-system algorithm dispatch" begin
        @var x y
        F = System([x^2 + y^2 - 1, x * y - 0.2])
        for alg in (TotalDegree(), MultiHomogeneous(), AutoStartSystem(), Polyhedral(), AutoPolyhedral())
            @test paths_to_track(F, alg) == 4
            R = solve(F, alg; progress = false)
            @test nsolutions(R) == 4
            S = Solver(F, alg)
            @test nsolutions(solve(S)) == 4
            S_st, starts = solver_startsolutions(F, alg)
            @test length(starts) == 4
            @test is_success(track(S_st, starts[1]))
        end
        G = System([x^2 + y^2 - 1])
        W = witness_set(G, TotalDegree(); dim = 1)
        @test degree(W) == 2
        WS = witness_superset(G, TotalDegree(); dimensions = (1,))
        @test length(WS.sets) == 1
        D = nid(G, TotalDegree(); progress = false)
        @test ncomponents(D) == 1

        # Sparse system where mixed volume < Bezout/m-homogeneous bound distinguishes
        # AutoPolyhedral() from AutoStartSystem().
        @var u v
        F_sparse = System([u^2 * v - 1, u * v^2 - 1], [u, v])
        @test paths_to_track(F_sparse, Polyhedral()) < paths_to_track(F_sparse, TotalDegree())
        @test paths_to_track(F_sparse, AutoPolyhedral()) <= paths_to_track(F_sparse, AutoStartSystem())

        # Slice solver_startsolutions preserves start_system keyword forwarding.
        L1 = rand_subspace(2; codim = 1)
        L2 = rand_subspace(2; codim = 1)
        S_sl, X_sl = solver_startsolutions(slice(G, L1), slice(G, L2); start_system = :total_degree, seed = 7)
        @test length(X_sl) == 2
        @test is_success(track(S_sl, X_sl[1]))

        # NAG operations preserve start_system keyword forwarding.
        crit = ed_critical_points(G, [2.0, 0.0]; start_system = :total_degree, seed = 7)
        @test length(crit.points) == 2
        @var p q r
        P = projective_nid(System([p^2 + q^2 - r^2], [p, q, r]); start_system = :total_degree, seed = 7)
        @test ncomponents(P.decomposition) == 1
    end

    @testset "Typed SolveOptions and EnumX modes" begin
        @var x y a
        F = System([x^2 + y^2 - 1, x * y - 0.2], [x, y])
        sopts = SolveOptions(;
            targets = SolveTargets.Regular,
            profile = SolveProfile.Fast,
            verify = VerifyMode.None,
            certify = CertifyMode.Mild,
            tearing = TearingMode.None,
            endgame = EndgameMode.Disabled,
            detours = DetourMode.Disabled,
        )
        @test sopts isa SolveOptions{Nothing, Tuple{}, Nothing}
        start_opts = StartSystemOptions(; scaling = ScalingMode.Auto, seed = UInt32(17))
        R_td = solve(F, TotalDegree(), sopts; start_options = start_opts, progress = false)
        @test nsolutions(R_td) == 4
        @test R_td.targets === :regular
        R_poly = solve(F, Polyhedral(), sopts; start_options = start_opts, progress = false)
        @test nsolutions(R_poly) == 4
        S_td = Solver(F, TotalDegree(), sopts; start_options = start_opts)
        @test S_td.targets === SolveTargets.Regular
        @test S_td.profile === SolveProfile.Fast
        @test S_td.verify === VerifyMode.None
        @test S_td.certify === CertifyMode.Mild
        @test nsolutions(solve(S_td)) == 4

        # EnumX and Symbol preset constructors produce identical EndgameOptions / DeflationOptions
        for (te, ts) in (
                    (SolveTargets.Isolated, :isolated),
                    (SolveTargets.Regular, :regular),
                    (SolveTargets.All, :all),
                ), (pe, ps) in (
                    (SolveProfile.Default, :default),
                    (SolveProfile.Fast, :fast),
                    (SolveProfile.Thorough, :thorough),
                )
            @test EndgameOptions(te, pe) == EndgameOptions(ts, ps)
            @test EndgameOptions(te, pe; confirm_budget = 5_000) == EndgameOptions(ts, ps; confirm_budget = 5_000)
            @test HomotopyContinuationCore.DeflationOptions(te, pe) ==
                HomotopyContinuationCore.DeflationOptions(ts, ps)
        end
        @test EndgameOptions(SolveTargets.Isolated, SolveProfile.Default).chart_mode === :fast_infinity

        # solver_startsolutions accepts both EnumX and Symbol kwargs
        S_ss, st_ss = solver_startsolutions(
            F, TotalDegree(); targets = SolveTargets.Regular, profile = SolveProfile.Fast, seed = 17
        )
        @test S_ss.targets === SolveTargets.Regular
        @test is_success(track(S_ss, st_ss[1]))
        S_ss_sym, _ = solver_startsolutions(F, TotalDegree(); targets = :regular, profile = :fast, seed = 17)
        @test S_ss_sym.targets === SolveTargets.Regular

        # ToricHomotopy uses default_solve_options(::ToricHomotopy) and _dispatch_solve_homotopy
        H_toric, st_toric = PolyhedralHomotopy.polyhedral_start_system(F)
        R_toric = solve(H_toric, st_toric; progress = false)
        @test nsolutions(R_toric) == 4
        @test R_toric.targets === :regular

        Fp = System([x^2 - a], [x], [a])
        Hp = ParameterHomotopy(InterpretedSystem(Fp), ComplexF64[1.0], ComplexF64[4.0])
        Rp = solve(Hp, [ComplexF64[-1.0], ComplexF64[1.0]], sopts; progress = false)
        @test nsolutions(Rp) == 2
        Sp = Solver(Hp, sopts)
        @test nsolutions(solve(Sp, [ComplexF64[-1.0], ComplexF64[1.0]])) == 2
        @test_throws ArgumentError solve(F, TotalDegree(); options = nothing, tracker_options = TrackerOptions())
        @test_throws ArgumentError solve(F, TotalDegree(); flatten = true)

        # Eager solve(F, alg, opts) rejects multi-target StartSystemOptions; use solve_many / result_iterator
        @test_throws ArgumentError solve(
            Fp, TotalDegree(), sopts;
            start_options = StartSystemOptions(; target_parameters = [[4.0], [9.0]]),
            progress = false
        )
        it_td = result_iterator(F, TotalDegree(), sopts; start_options = start_opts)
        @test nsolutions(it_td) == 4
        it_h = result_iterator(Hp, [ComplexF64[-1.0], ComplexF64[1.0]], sopts)
        @test nsolutions(it_h) == 2
        res_many = solve_many(
            Fp, [ComplexF64[-1.0], ComplexF64[1.0]], [[4.0], [9.0]], sopts;
            start_parameters = [1.0], progress = false
        )
        @test res_many isa Vector{Result} && length(res_many) == 2
        @test sort(real.(only.(solutions(res_many[2])))) ≈ [-3.0, 3.0]
        res_many_ab = solve_many(
            Fp, TotalDegree(), [[4.0], [9.0]], sopts;
            start_options = StartSystemOptions(; seed = UInt32(17)), progress = false
        )
        @test res_many_ab isa Vector{Result} && length(res_many_ab) == 2
        @test sort(real.(only.(solutions(res_many_ab[1])))) ≈ [-2.0, 2.0]
        res_many_s = solve_many(Sp, [ComplexF64[-1.0], ComplexF64[1.0]], [[4.0], [9.0]]; progress = false)
        @test res_many_s isa Vector{Result} && length(res_many_s) == 2

        # only_torus filters coordinate-hyperplane endpoints in parametric result_iterator and solve_many
        Ft = System([x * (x - a)], [x], [a])
        sopts_torus = SolveOptions(; certify = CertifyMode.None)
        start_torus = StartSystemOptions(; only_torus = true, seed = UInt32(17))
        St = Solver(Ft, TotalDegree(), sopts_torus; start_options = start_torus)
        @test nsolutions(result_iterator(St; target_parameters = [2.0])) == 1
        @test nsolutions(result_iterator(St; target_parameters = [0.0])) == 0
        res_many_torus = solve_many(
            Ft, TotalDegree(), [[0.0], [2.0], [3.0]], sopts_torus;
            start_options = start_torus, progress = false
        )
        @test map(nsolutions, res_many_torus) == [0, 1, 1]

        # Subspace solve_many
        Fs = System([x^2 + y^2 - 1], [x, y])
        L0 = LinearSubspace([1.0 0.0], [0.0])
        L1 = LinearSubspace([1.0 0.0], [0.5])
        L2 = LinearSubspace([0.0 1.0], [0.0])
        res_many_sub = solve_many(
            Fs, [ComplexF64[0.0, 1.0], ComplexF64[0.0, -1.0]], [L1, L2], sopts;
            start_subspace = L0, progress = false
        )
        @test res_many_sub isa Vector{Result} && map(nsolutions, res_many_sub) == [2, 2]
    end

    @testset "Zero internal method ambiguities" begin
        pkgs = (
            HomotopyContinuation,
            HomotopyContinuation.ModelKit,
            HomotopyContinuationCore,
            PolyhedralHomotopy,
            CertifiedPathTracking,
            MonodromyHomotopy,
            NumericalAlgebraicGeometry,
        )
        ambs = Test.detect_ambiguities(pkgs...)
        internal = filter(a -> (a[1].module in pkgs) && (a[2].module in pkgs), ambs)
        @test isempty(internal)
    end
end
