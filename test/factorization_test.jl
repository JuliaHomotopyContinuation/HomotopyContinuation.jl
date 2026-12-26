module _FactorizationTest

using HomotopyContinuation, LinearAlgebra, Test

struct SplitTag end

function HomotopyContinuation.HomotopyContinuationCore.factorization_workspace(tag::SplitTag, H, default)
    HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace(tag, default, HomotopyContinuation.SplitLU(size(H, 2)))
end
HomotopyContinuation.HomotopyContinuationCore.factorize_jacobian!(w::HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace{SplitTag}, J) =
    HomotopyContinuation.factorize!(w.factors, J)

struct DenseTag
    calls::Threads.Atomic{Int}
    mode::Symbol
end
DenseTag(mode = :normal) = DenseTag(Threads.Atomic{Int}(0), mode)

function HomotopyContinuation.HomotopyContinuationCore.factorization_workspace(tag::DenseTag, H, default)
    size(H, 1) == size(H, 2) || error("square only")
    tag.mode === :decline && return nothing
    work = zeros(ComplexF64, size(H))
    HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace(tag, default, lu!(work; check = false), work)
end

function HomotopyContinuation.HomotopyContinuationCore.factorize_jacobian!(w::HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace{DenseTag}, J)
    Threads.atomic_add!(w.tag.calls, 1)
    if w.tag.mode === :alternate
        J[1, 1] == 2 && return nothing
        J[1, 1] == 3 && return lu!(fill!(w.data, 0); check = false)
    elseif w.tag.mode === :bad_size
        return lu(ones(ComplexF64, 1, 1))
    elseif w.tag.mode === :broken
        error("custom solver failed")
    end
    lu!(copyto!(w.data, J); check = false)
end

function check_kernel(T, A, rhs)
    @test isconcretetype(fieldtype(typeof(T), :LU))
    w = T.LU
    x = similar(rhs)
    @test (@inferred HomotopyContinuation.factorize!(w, A)) === w
    @test (@inferred issuccess(w))
    @test (@inferred ldiv!(x, w, rhs)) ≈ A \ rhs
    @test (@inferred HomotopyContinuation.HomotopyContinuationCore.ldiv_adjoint!(x, w, rhs)) ≈ A' \ rhs
    @test (@allocated HomotopyContinuation.factorize!(w, A)) == 0
    @test (@allocated ldiv!(x, w, rhs)) == 0
    @test (@allocated HomotopyContinuation.HomotopyContinuationCore.ldiv_adjoint!(x, w, rhs)) == 0
end

@testset "Positional tracker options" begin
    o = TrackerOptions(; factorization = SplitTag())
    names = fieldnames(typeof(o))
    before = TrackerOptions((getfield(o, f) for f in names if f !== :regular)...)
    @test before == o
    untagged = TrackerOptions((getfield(o, f) for f in names if f !== :factorization)...)
    @test untagged == TrackerOptions()
end

@testset "Tagged tracker factorizations" begin
    @var x y a b
    F = System([x^2 - a, y^2 - b], [x, y], [a, b])
    H = ParameterHomotopy(F, [1, 1], [4, 9])
    tag = DenseTag()
    options = TrackerOptions(; factorization = tag)
    A = ComplexF64[2+im 3; 4im 1-im]
    rhs = ComplexF64[1, 2im]

    @testset "Default trackers keep the precompiled solver type" begin
        T = typeof(@inferred Tracker(H))
        @test fieldtype(T, :options) === TrackerOptions{Nothing}
        @test fieldtype(T, :LU) === HomotopyContinuation.HomotopyContinuationCore.SolverLU
        for profile in (:fast, :default, :thorough)
            opts = @inferred HomotopyContinuation.HomotopyContinuationCore.first_pass_options(profile)
            @test typeof(@inferred Tracker(H, opts, true)) === T
            @test all(o -> typeof(o) === TrackerOptions{Nothing}, HomotopyContinuation.HomotopyContinuationCore.default_retrack(profile))
        end
        pool = Solver(H; workers = 2, verify = :all).pool
        @test eltype(pool.Ts_first) === T
        @test all(ts -> eltype(ts) === T, pool.Ts_retrack)
        @test eltype(pool.Ts_rev) === T
        for name in (:tracker, :finish, :confirm, :segment)
            @test fieldtype(eltype(pool.Es), name) === T
        end
        for opts in (MonodromyOptions(), MonodromyOptions(options = TrackerOptions()))
            fast = @inferred HomotopyContinuation.Monodromy._monodromy_tracker_options(opts)
            strict = @inferred HomotopyContinuation.Monodromy._monodromy_strict_options(opts)
            @test typeof(@inferred Tracker(H, fast, false)) === T
            @test typeof(@inferred Tracker(H, strict, false)) === T
        end
    end

    @testset "Concrete factors and allocation-free solves" begin
        @test TrackerOptions(initial_step = 1).initial_step === 1.0
        standard = @inferred Tracker(H)
        @test HomotopyContinuation.HomotopyContinuationCore.can_batch_track(standard)
        check_kernel(standard, A, rhs)
        special = Tracker(H; options = TrackerOptions(factorization = SplitTag()))
        @test special.LU isa HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace{SplitTag}
        check_kernel(special, A, rhs)
        @test (@inferred track(special, ComplexF64[1, 1])).x == track(standard, ComplexF64[1, 1]).x
    end

    @testset "Newton, Taylor coefficients and condition estimation" begin
        T = Tracker(H; options)
        @test !HomotopyContinuation.HomotopyContinuationCore.can_batch_track(T)
        r = @inferred track(T, ComplexF64[1, 1])
        @test is_success(r) && r.x ≈ [2, 3]
        @test tag.calls[] == r.factorizations > 0
        @test r.solves > r.factorizations
        @test isfinite(HomotopyContinuation.HomotopyContinuationCore.equilibrated_condest_f64(T))
        original = copy(A)
        @inferred HomotopyContinuation.factorize!(T.LU, A)
        @test A == original
        @test (@inferred ldiv!(similar(rhs), T.LU, rhs)) ≈ A \ rhs
        @test (@inferred HomotopyContinuation.HomotopyContinuationCore.ldiv_adjoint!(similar(rhs), T.LU, rhs)) ≈ A' \ rhs
    end

    @testset "Decline the system or one matrix" begin
        decline = TrackerOptions(; factorization = DenseTag(:decline))
        @test HomotopyContinuation.HomotopyContinuationCore.can_batch_track(Tracker(H; options = decline))
        over = System([x - a, 2x - 2a], [x], [a])
        qr = Tracker(ParameterHomotopy(over, [1], [2]); options)
        @test qr.LU.tag == HomotopyContinuation.HomotopyContinuationCore.LU_QR
        T = Tracker(H; options = TrackerOptions(factorization = DenseTag(:alternate)))
        for i in 1:4
            J = ComplexF64[i im; 0 2]
            @inferred HomotopyContinuation.factorize!(T.LU, J)
            @test issuccess(T.LU)
            @test T.LU.use_default == (i in (2, 3))
            @test ldiv!(similar(rhs), T.LU, rhs) ≈ J \ rhs
            @test HomotopyContinuation.HomotopyContinuationCore.ldiv_adjoint!(similar(rhs), T.LU, rhs) ≈ J' \ rhs
        end
        HomotopyContinuation.factorize!(T.LU, zeros(ComplexF64, 2, 2))
        @test !issuccess(T.LU)
        bad = Tracker(H; options = TrackerOptions(factorization = DenseTag(:bad_size)))
        @test_throws DimensionMismatch track(bad, [1, 1])
        broken = Tracker(H; options = TrackerOptions(factorization = DenseTag(:broken)))
        @test_throws ErrorException track(broken, [1, 1])
    end

    @testset "Solver pools, retargeting and monodromy" begin
        # This system normally uses SIMD for eight or more starts.
        G = System([x^9 - a], [x], [a])
        base = ComplexF64[im]
        starts = [[cis((π / 2 + 2π * k) / 9)] for k in 0:8]
        K = ParameterHomotopy(G, base, [2im])
        S = Solver(K; options, targets = :regular, workers = 2,
            certify = :full, verify = :none, endgame = nothing)
        @test all(o -> o.factorization === tag, S.retrack)
        @test !HomotopyContinuation.HomotopyContinuationCore._can_batch_track(S.pool.Ts_first)
        if length(S.pool.Ts_first) > 1
            @test S.pool.Ts_first[1].LU.data !== S.pool.Ts_first[2].LU.data
        end
        mixed = Solver(K; options, retrack = (TrackerOptions(),), workers = 1)
        @test mixed.pool.Ts_retrack[1][1].LU isa HomotopyContinuation.HomotopyContinuationCore.SolverLU
        @test mixed.pool.Es[1].confirm.LU isa HomotopyContinuation.HomotopyContinuationCore.FactorizationWorkspace{DenseTag}
        for q in (2im, 3im)
            tag.calls[] = 0
            R = solve(S, starts; target_parameters = [q])
            @test tag.calls[] > 0
            @test length(solutions(R)) == 9
            @test all(v -> abs(only(v)^9 - q) < 1e-10, solutions(R))
        end
        tag.calls[] = 0
        M = monodromy_solve(G, starts, base; graph = :petal, workers = 2, seed = 41,
            max_loops_no_progress = 1, tracker_options = (; factorization = tag),
            parameter_sampler = (rng, q) -> (1 + 0.05 * rand(rng)) .* q)
        @test tag.calls[] > 0
        @test M.statistics.tracked_paths == 27
        @test M.statistics.tracking_failures == 0
        @test ndistinct_certified(certification(M)) == 9
    end
end

end
