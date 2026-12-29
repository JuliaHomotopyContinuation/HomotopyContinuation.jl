using HomotopyContinuation
using Test

@testset "Typed Public API Seam" begin
    @var x y p q
    F = System([x^2 + y - 1, x * y - 0.5], [x, y])
    Fp = System([x^2 + y - p, x * y - q], [x, y], [p, q])
    opts = SolveOptions(; seed = 1, threading = false, progress = ProgressMode.OFF)

    @testset "Concrete types & display" begin
        @test isconcretetype(typeof(opts))
        @test typeof(opts) === SolveOptions{Nothing}
        @test TotalDegree() isa AbstractStartSystem
        @test MultiHomogeneous() isa AbstractStartSystem
        @test Polyhedral() isa AbstractStartSystem
        @test AutoStartSystem() isa AbstractStartSystem
        @test TotalDegree() isa AbstractAlgorithm

        for obj in (
                opts, TotalDegree(), MultiHomogeneous(), Polyhedral(), AutoStartSystem(),
                ProfileMode.DEFAULT, TargetMode.ISOLATED, CertifyMode.AUTO,
                VerifyMode.RETRACKED, ScalingMode.AUTO, TearingMode.AUTO,
                ProjectiveMode.AUTO, ProgressMode.OFF,
            )
            @test !isempty(sprint(show, obj))
            @test !isempty(sprint(show, MIME"text/plain"(), obj))
        end

        opts_alt = SolveOptions(;
            seed = 42,
            workers = 1,
            only_torus = true,
            balance = true,
            scaling = ScalingMode.NONE,
            tearing = TearingMode.NONE,
            projective = ProjectiveMode.AFFINE,
            targets = TargetMode.REGULAR,
            profile = ProfileMode.FAST,
            verify = VerifyMode.NONE,
            certify = CertifyMode.NONE,
            progress = ProgressMode.OFF,
        )
        @test typeof(opts_alt) === typeof(opts) === SolveOptions{Nothing}
    end

    @testset "Inferred ab-initio solve & paths_to_track" begin
        for alg in (AutoStartSystem(), TotalDegree(), MultiHomogeneous(), Polyhedral())
            R = @inferred Result solve(F, alg, opts)
            @test nsolutions(R) == 3
            n = @inferred Int paths_to_track(F, alg, opts)
            @test n >= 3
        end
    end

    @testset "Inferred parameter continuation, Solver, solve_many & ToricHomotopy" begin
        p0 = [1.5, 0.5]
        q1 = [2.0, 0.6]
        qs = [[2.0, 0.6], [2.5, 0.7]]
        R_start = @inferred Result solve(Fp, TotalDegree(), opts; target_parameters = p0)
        starts = solutions(R_start)
        @test length(starts) == 3

        R_param = @inferred Result solve(Fp, starts, opts; start_parameters = p0, target_parameters = q1)
        @test nsolutions(R_param) == 3

        H = ParameterHomotopy(Fp, p0, q1)
        R_H = @inferred Result solve(H, starts, opts)
        @test nsolutions(R_H) == 3

        S = Solver(Fp; start_parameters = p0, target_parameters = q1, workers = 1)
        R_S = @inferred Result solve(S, starts, opts; target_parameters = q1)
        @test nsolutions(R_S) == 3

        S_ab = Solver(F; workers = 1)
        R_Sab = @inferred Result solve(S_ab, opts)
        @test nsolutions(R_Sab) == 3

        Rs = @inferred Vector{Result} solve_many(Fp, starts, qs, opts; start_parameters = p0)
        @test length(Rs) == 2
        @test all(r -> nsolutions(r) == 3, Rs)

        Rs_ab = @inferred Vector{Result} solve_many(Fp, TotalDegree(), qs, opts)
        @test length(Rs_ab) == 2
        @test all(r -> nsolutions(r) == 3, Rs_ab)

        H_toric, toric_starts = HomotopyContinuation.PolyhedralHomotopy.polyhedral_start_system(F; seed = 1)
        opts_reg = SolveOptions(;
            targets = TargetMode.REGULAR, verify = VerifyMode.NONE,
            certify = CertifyMode.NONE, endgame = false, threading = false,
            progress = ProgressMode.OFF,
        )
        R_toric = @inferred Result solve(H_toric, toric_starts, opts_reg)
        @test nsolutions(R_toric) == 3
    end

    @testset "result_iterator & inferred certify" begin
        it = result_iterator(F, TotalDegree(), opts)
        @test it isa ResultIterator
        @test length(collect(solutions(it))) == 3

        R = @inferred Result solve(F, TotalDegree(), opts)
        C = @inferred CertificationResult certify(F, R)
        @test ndistinct_certified(C) == 3
        CS = @inferred CertificationSummary certify(F, R; summary = true)
        @test ndistinct_certified(CS) == 3

        C_pts = @inferred CertificationResult certify(F, solutions(R))
        @test ndistinct_certified(C_pts) == 3
        CS_pts = @inferred CertificationSummary certify(F, solutions(R); summary = true)
        @test ndistinct_certified(CS_pts) == 3

        copts = @inferred CertifyOptions CertifyOptions(; threading = false, progress = ProgressMode.OFF)
        C_typed = @inferred CertificationResult certify(F, R, copts)
        @test ndistinct_certified(C_typed) == 3
        CS_typed = @inferred CertificationSummary certify_summary(F, R, copts)
        @test ndistinct_certified(CS_typed) == 3
        dsols = @inferred Vector{Vector{ComplexF64}} distinct_solutions(C_typed)
        @test length(dsols) == 3
    end

    @testset "Wave 4 concrete seams across Layers 5-11" begin
        it = result_iterator(F, TotalDegree(), opts)
        item = @inferred Union{Nothing, Tuple{PathResult, Int}} iterate(it)
        @test item !== nothing
        @test item[1] isa PathResult

        R = solve(F, TotalDegree(), opts)
        nr = @inferred NewtonResult newton(F, solutions(R)[1])
        @test nr.return_code === :success

        @var u v t
        G = System([u^2 - 1, v - 1]; variables = [u, v])
        F2 = System([u^2 - 2, v - 3]; variables = [u, v])
        R_gf = @inferred Result solve(G, F2, [[1.0 + 0im, 1.0 + 0im], [-1.0 + 0im, 1.0 + 0im]], opts)
        @test nsolutions(R_gf) == 2
        H_mk = Homotopy([t * (u^2 - 1) + (1 - t) * (u^2 - 2), t * (v - 1) + (1 - t) * (v - 3)], [u, v], t)
        R_mk = @inferred Result solve(H_mk, [[1.0 + 0im, 1.0 + 0im], [-1.0 + 0im, 1.0 + 0im]], opts)
        @test nsolutions(R_mk) == 2

        @var z c
        Fc = System([z^2 - c]; variables = [z], parameters = [c])
        sp = @inferred Tuple{Vector{ComplexF64}, Vector{ComplexF64}} start_pair(Fc)
        mopts = MonodromyOptions(; workers = 1, seed = 1)
        MR = @inferred MonodromyResult monodromy_solve(Fc, [sp[1]], sp[2], mopts; progress = false)
        @test nsolutions(MR) == 2

        ctopts = @inferred CertifiedTrackOptions CertifiedTrackOptions(; threading = false, progress = false)
        cpr = @inferred CertifiedPathResult certify_path(Fc, [ComplexF64(1.0)], [ComplexF64(1.0)], [ComplexF64(2.0)], ctopts)
        @test cpr.certified
        cprs = @inferred Vector{CertifiedPathResult} certify_paths(Fc, [[ComplexF64(1.0)], [ComplexF64(-1.0)]], [ComplexF64(1.0)], [ComplexF64(2.0)], ctopts)
        @test length(cprs) == 2 && all(r -> r.certified, cprs)

        @var w1 w2
        F_line = System([w1^2 + w2^2 - 1]; variables = [w1, w2])
        D_ws = @inferred NumericalIrreducibleDecomposition witness_superset(F_line; threading = false, progress = false, seed = 1)
        D_nid = @inferred NumericalIrreducibleDecomposition nid(F_line; threading = false, progress = false, seed = 1)
        @test length(components(D_nid)) == 1
        @test !isempty(D_ws.sets)

        # Custom TrackerOptions{Tag} and :options alias
        struct _TestFactorTag end
        tr_tag = TrackerOptions(; factorization = _TestFactorTag())
        o_tag = @inferred SolveOptions{_TestFactorTag} SolveOptions(; tracker_options = tr_tag, workers = 1)
        @test o_tag.has_custom_tracker && o_tag.tracker_options === tr_tag
        o_alias = @inferred SolveOptions{Nothing} SolveOptions(; options = TrackerOptions(; max_steps = 500), workers = 1)
        @test o_alias.has_custom_tracker && o_alias.tracker_options.max_steps == 500

        # Parameter-length validation and multithreaded solve_many
        @test_throws DimensionMismatch solve(Fc, [[ComplexF64(1.0)]], opts; start_parameters = [1.0, 2.0], target_parameters = [2.0])
        @test_throws DimensionMismatch solve_many(Fc, [[ComplexF64(1.0)]], [[2.0, 3.0]], opts; start_parameters = [1.0])
        R_many_mt = @inferred Vector{Result} solve_many(
            Fc, [[ComplexF64(1.0)], [ComplexF64(-1.0)]],
            [[ComplexF64(k)] for k in 2:9],
            SolveOptions(; workers = 2, seed = 1, progress = ProgressMode.OFF);
            start_parameters = [ComplexF64(1.0)],
        )
        @test length(R_many_mt) == 8 && all(r -> nsolutions(r) == 2, R_many_mt)

        # ProjectiveMode.AFFINE / PROJECTIVE in CertifyOptions and finite-endpoint guard
        copts_aff = @inferred CertifyOptions CertifyOptions(; projective = ProjectiveMode.AFFINE, threading = false, progress = ProgressMode.OFF)
        @test ndistinct_certified(certify(F, R, copts_aff)) == 3
        R_inf = solve(System([u^2 - 1, u - 2]; variables = [u]), TotalDegree(), opts)
        if any(r -> !is_finite(r), results(R_inf))
            @test_throws ArgumentError certify(System([u^2 - 1, u - 2]; variables = [u]), results(R_inf), copts_aff)
        end
    end
end
