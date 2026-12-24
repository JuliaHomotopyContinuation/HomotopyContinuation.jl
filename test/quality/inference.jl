using Test
using LinearAlgebra: ldiv!
using Random: MersenneTwister
using HomotopyContinuation
using HomotopyContinuation: ModelKit, HomotopyContinuationCore, MonodromyHomotopy
using HomotopyContinuationCore:
    DeflationOptions, DetourOptions, SplitLU, default_retrack,
    default_solve_options, factorize!, first_pass_options, retarget_homotopy!
using MonodromyHomotopy: MonodromyOptions

@testset "Public constructors infer" begin
    @testset "Start system algorithms" begin
        @test @inferred(TotalDegree()) isa TotalDegree
        @test @inferred(Polyhedral()) isa Polyhedral
        @test @inferred(MultiHomogeneous()) isa MultiHomogeneous
        @test @inferred(AutoStartSystem()) isa AutoStartSystem
    end

    @testset "Options" begin
        @test @inferred(TrackerOptions()) isa TrackerOptions
        @test @inferred(EndgameOptions()) isa EndgameOptions
        @test @inferred(EndgameOptions(SolveTargets.Isolated, SolveProfile.Default)) isa EndgameOptions
        @test @inferred(DeflationOptions()) isa DeflationOptions
        @test @inferred(DeflationOptions(SolveTargets.Isolated, SolveProfile.Default)) isa DeflationOptions
        @test @inferred(DetourOptions()) isa DetourOptions
        @test @inferred(DetourOptions(SolveProfile.Default)) isa DetourOptions
        @test @inferred(SolveOptions()) isa SolveOptions{Nothing, Tuple{}, Nothing}
        @test @inferred(
            SolveOptions(;
                targets = SolveTargets.Regular,
                profile = SolveProfile.Fast,
                verify = VerifyMode.None,
                certify = CertifyMode.Mild,
                tearing = TearingMode.None,
                endgame = EndgameMode.Disabled,
                detours = DetourMode.Disabled,
            )
        ) isa SolveOptions{Nothing, Tuple{}, Nothing}
        make_eg_opts(flag::Bool) = SolveOptions(; endgame = flag)
        @test @inferred(make_eg_opts(true)) isa SolveOptions{Nothing, Tuple{}, Nothing}
        @test @inferred(make_eg_opts(false)) isa SolveOptions{Nothing, Tuple{}, Nothing}
        make_ret_opts(r::Vector{TrackerOptions{Nothing}}) = SolveOptions(; retrack = r)
        @test @inferred(make_ret_opts([TrackerOptions()])) isa
            SolveOptions{Nothing, Vector{TrackerOptions{Nothing}}, Nothing}
        @test @inferred(first_pass_options(SolveProfile.Default)) isa TrackerOptions{Nothing}
        @test @inferred(default_retrack(SolveProfile.Default)) isa Vector{TrackerOptions{Nothing}}
        @test @inferred(StartSystemOptions()) isa StartSystemOptions{Nothing, Nothing, Nothing}
        @test @inferred(MonodromyOptions()) isa MonodromyOptions
    end

    @testset "rand_subspace" begin
        rng = MersenneTwister(1)
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; dim = 1)
        ) isa LinearSubspace{ComplexF64}
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; dim = 1, real = true, rng)
        ) isa LinearSubspace{Float64}
        @test @inferred(
            Union{LinearSubspace{ComplexF64}, LinearSubspace{Float64}},
            rand_subspace(3; codim = 1, rng)
        ) isa LinearSubspace{ComplexF64}
    end
end

@testset "Core numerical kernels infer" begin
    @var x y a b
    F_sq = System([x^2 + y - 1, x * y - 0.5], [x, y])
    F_p = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    IS_sq = @inferred InterpretedSystem(F_sq)
    IS_p = @inferred InterpretedSystem(F_p)

    u = zeros(ComplexF64, 2)
    U = zeros(ComplexF64, 2, 2)
    xv = ComplexF64[0.7, -0.3]
    pv = ComplexF64[1.0, 0.0]
    qv = ComplexF64[2.0, 4.0]
    tx = ModelKit.TaylorVector{4}(ComplexF64, 2)
    tx[1] = (xv[1], 1.0 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)
    tx[2] = (xv[2], 0.5 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)

    @test @inferred(evaluate!(u, IS_sq, xv)) === u
    @test @inferred(evaluate_and_jacobian!(u, U, IS_sq, xv)) === nothing
    @test @inferred(taylor!(u, Val(3), IS_sq, tx)) === u
    @test @inferred(evaluate!(u, IS_p, xv, pv)) === u
    @test @inferred(evaluate_and_jacobian!(u, U, IS_p, xv, pv)) === nothing

    LU = @inferred SplitLU(2)
    A = ComplexF64[2.0 1.0; 1.0 3.0]
    bvec = ComplexF64[1.0, 2.0]
    @test @inferred(factorize!(LU, A)) === LU
    @test @inferred(ldiv!(u, LU, bvec)) === u

    H = @inferred ParameterHomotopy(IS_p, pv, qv)
    @test @inferred(default_solve_options(H)) isa SolveOptions{Nothing, Tuple{}, Nothing}
    @test @inferred(retarget_homotopy!(H, pv, qv)) === H

    T = @inferred Tracker(H)
    @test @inferred(track(T, ComplexF64[1.0, 1.0])) isa PathResult
    @test @inferred(Union{Nothing, NewtonResult}, newton(IS_sq, xv)) isa NewtonResult
end

@testset "Result accessors infer concretely" begin
    @var x y
    F = System([x^2 + y - 1, x * y - 0.5], [x, y])
    R = solve(F, TotalDegree(); seed = UInt32(1), threading = false, show_progress = false)
    @test R isa SolveResult
    @test @inferred(solutions(R)) isa Vector{Vector{ComplexF64}}
    @test @inferred(real_solutions(R)) isa Vector{Vector{Float64}}
    @test @inferred(path_results(R)) isa Vector{PathRecord}
    @test @inferred(nsolutions(R)) isa Int
    @test @inferred(nreal(R)) isa Int
    @test @inferred(nfinite(R)) isa Int
    @test @inferred(nsingular(R)) isa Int
    @test @inferred(nnonsingular(R)) isa Int

    C = @inferred(certify(F, R; threading = false, show_progress = false))
    @test C isa CertificationResult
    certify_summary_check(sys, res) =
        certify(sys, res; threading = false, show_progress = false, summary = true)
    @test @inferred(certify_summary_check(F, R)) isa CertificationSummary
    @test @inferred(certificates(C)) isa Vector{Certificate}
    @test @inferred(ndistinct_certified(C)) isa Int
end

@testset "Typed Core solve verbs infer" begin
    @var x y a b
    F = System([x^2 + y - 1, x * y - 0.5], [x, y])
    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    IS_p = InterpretedSystem(Fp)
    pv = ComplexF64[1.0, 0.0]
    qv = ComplexF64[2.0, 4.0]
    H = ParameterHomotopy(IS_p, pv, qv)
    starts = [ComplexF64[1.0, 1.0], ComplexF64[-1.0, -1.0]]
    opts = SolveOptions(;
        targets = SolveTargets.Regular,
        profile = SolveProfile.Fast,
        verify = VerifyMode.None,
        certify = CertifyMode.Mild,
        tearing = TearingMode.None,
        endgame = EndgameMode.Disabled,
        detours = DetourMode.Disabled,
    )
    sopt = StartSystemOptions(; seed = UInt32(1))

    @test @inferred(solve(F, TotalDegree(), opts; start_options = sopt, progress = false)) isa SolveResult
    @test @inferred(solve(F, Polyhedral(), opts; start_options = sopt, progress = false)) isa SolveResult
    @test @inferred(solve(H, starts, opts; progress = false)) isa SolveResult

    S_par = Solver(H, opts)
    S_ab = Solver(F, TotalDegree(), opts; start_options = sopt)
    @test @inferred(solve(S_par, starts; progress = false)) isa SolveResult
    @test @inferred(solve(S_par, starts; target_parameters = qv, progress = false)) isa SolveResult
    @test @inferred(solve(S_ab; progress = false)) isa SolveResult

    S_par_boot = Solver(Fp, TotalDegree(), opts; start_options = sopt, start_parameters = pv, target_parameters = qv)
    @test @inferred(solve(S_par_boot; target_parameters = qv, progress = false)) isa SolveResult

    it_par = @inferred(result_iterator(S_par, starts))
    @test it_par isa ResultIterator
    @test @inferred(Union{Nothing, Tuple{PathRecord, Int}}, iterate(it_par)) isa Tuple{PathRecord, Int}
    it_ab = @inferred(result_iterator(S_ab))
    @test it_ab isa ResultIterator

    rt_ab = Base.infer_return_type(
        (F, alg, o) -> result_iterator(F, alg, o; start_options = sopt),
        Tuple{typeof(F), TotalDegree, typeof(opts)}
    )
    @test rt_ab !== Union{} && rt_ab <: ResultIterator
    rt_h = Base.infer_return_type(result_iterator, Tuple{typeof(H), typeof(starts), typeof(opts)})
    @test rt_h !== Union{} && rt_h <: ResultIterator

    targets_p = [pv, qv]
    @test @inferred(
        solve_many(Fp, starts, targets_p, opts; start_parameters = pv, progress = false)
    ) isa Vector{SolveResult}
    @test @inferred(
        solve_many(Fp, TotalDegree(), targets_p, opts; start_options = sopt, progress = false)
    ) isa Vector{SolveResult}
    @test @inferred(solve_many(S_par, starts, targets_p; progress = false)) isa Vector{SolveResult}
    @test @inferred(solve_many(S_par_boot, targets_p; progress = false)) isa Vector{SolveResult}

    F_sub = System([x^2 + y^2 - 1], [x, y])
    L0 = LinearSubspace([1.0 0.0], [0.0])
    L1 = LinearSubspace([1.0 0.0], [0.5])
    @test @inferred(
        solve_many(
            F_sub, [ComplexF64[0.0, 1.0], ComplexF64[0.0, -1.0]], [L1], opts;
            start_subspace = L0, progress = false
        )
    ) isa Vector{SolveResult}
end
