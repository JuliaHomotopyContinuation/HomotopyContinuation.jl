module _HomotopyProtocolTest
    using HomotopyContinuationCore, HomotopyContinuationCore.ModelKit
    using HomotopyContinuationCore: ComplexDF64, ComplexQD

    # General non-parameter homotopy H(x, c) = γ * c * G(x) + (1 - c) * F(x)
    # where c = 1 is the start system G(x) = 0 and c = 0 is the target system F(x) = 0.
    mutable struct LinearTimeSeg
        seg::Tuple{ComplexF64, ComplexF64}
        c::ComplexF64
        dc::ComplexF64
        chord::Bool
    end

    struct GeneralInterpretedHomotopy <: HomotopyContinuationCore.AbstractSolverHomotopy
        H_int::ModelKit.InterpretedHomotopy
        F_target::ModelKit.InterpretedSystem
        q_target::Union{Nothing, Vector{ComplexF64}}
        F_slice::ModelKit.InterpretedSystem
    end

    function make_general_homotopy(
            F_sys::ModelKit.System, G_sys::ModelKit.System;
            γ::ComplexF64 = ComplexF64(0.731, 0.682)
        )
        vars = ModelKit.variables(F_sys)
        ModelKit.@var _t_hom
        H_exprs = ModelKit.Expression[
            γ * _t_hom * ModelKit.expressions(G_sys)[i] +
                (1 - _t_hom) * ModelKit.expressions(F_sys)[i]
                for i in eachindex(ModelKit.expressions(F_sys))
        ]
        H_mk = ModelKit.Homotopy(H_exprs, vars, _t_hom)
        H_int = ModelKit.InterpretedHomotopy(H_mk)
        F_target = ModelKit.InterpretedSystem(F_sys)
        F_slice = ModelKit.InterpretedSystem(ModelKit.System(H_exprs, vars, [_t_hom]))
        return GeneralInterpretedHomotopy(H_int, F_target, nothing, F_slice)
    end

    @inline function _ext_c_and_dc(::Type{E}, S::LinearTimeSeg, at::HomotopyContinuationCore.StartTime) where {E}
        caE = convert(E, S.seg[1])
        dcE = convert(E, S.seg[2]) - caE
        return (caE + convert(real(E), at.t) * dcE, dcE)
    end
    @inline function _ext_c_and_dc(::Type{E}, S::LinearTimeSeg, r::Float64) where {E}
        if !S.chord
            return (convert(E, r), convert(E, -1))
        end
        caE = convert(E, S.seg[1])
        cbE = convert(E, S.seg[2])
        cE = r == 0.0 ? cbE : r == 1.0 ? caE : cbE + convert(real(E), r) * (caE - cbE)
        return (cE, cbE - caE)
    end

    Base.size(H::GeneralInterpretedHomotopy) = size(H.H_int)
    HomotopyContinuationCore.has_worker_homotopy(::GeneralInterpretedHomotopy) = true
    function HomotopyContinuationCore.worker_homotopy(H::GeneralInterpretedHomotopy)
        cache_h = ModelKit.TapeCache(
            ModelKit.interpreter(ComplexF64, H.H_int.eval_ComplexF64),
            ModelKit.interpreter(ComplexF64, H.H_int.jac_ComplexF64),
        )
        H_w = ModelKit.InterpretedHomotopy(H.H_int.homotopy, cache_h)
        F_t = HomotopyContinuationCore.worker_system(H.F_target)
        F_s = H.F_slice === H.F_target ? F_t : HomotopyContinuationCore.worker_system(H.F_slice)
        return GeneralInterpretedHomotopy(H_w, F_t, H.q_target, F_s)
    end
    HomotopyContinuationCore.can_reverse(::GeneralInterpretedHomotopy) = false
    HomotopyContinuationCore.supports_complex_detours(::GeneralInterpretedHomotopy) = true
    HomotopyContinuationCore.make_segment(::GeneralInterpretedHomotopy) =
        LinearTimeSeg((ComplexF64(1), ComplexF64(0)), ComplexF64(1), ComplexF64(-1), false)
    function HomotopyContinuationCore.set_segment!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, ca::Number, cb::Number)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S.chord = !(ca == 1 && cb == 0)
        S.dc = ComplexF64(cb) - ComplexF64(ca)
        S.c = ComplexF64(ca)
        return S
    end
    function HomotopyContinuationCore.set_remaining!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, r::Float64)
        S.c = S.chord ? S.seg[2] + r * (S.seg[1] - S.seg[2]) : ComplexF64(r)
        return S
    end
    function HomotopyContinuationCore.set_remaining!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, clock::HomotopyContinuationCore.StartTime)
        S.c = S.seg[1] + clock.t * S.dc
        return S
    end
    @inline function HomotopyContinuationCore.homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, x::AbstractVector, at, ::Nothing = nothing
        )
        HomotopyContinuationCore.set_remaining!(S, H, at)
        ModelKit.evaluate_and_jacobian!(u, U, H.H_int, x, S.c)
        return nothing
    end
    @inline function HomotopyContinuationCore.homotopy_eval_and_jac!(
            u::Vector{E}, U::Matrix{E},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, x::Vector{E}, at, ::HomotopyContinuationCore.Extended{E}
        ) where {E}
        cE, _ = _ext_c_and_dc(E, S, at)
        ModelKit.evaluate_and_jacobian!(u, U, H.H_int, x, cE)
        return nothing
    end
    @inline function HomotopyContinuationCore.homotopy_eval!(
            u::Vector{ComplexDF64}, H::GeneralInterpretedHomotopy,
            S::LinearTimeSeg, x::Vector{ComplexDF64}, at, ::HomotopyContinuationCore.DDResidualBuf; reuse_at::Bool = false
        )
        cE, _ = _ext_c_and_dc(ComplexDF64, S, at)
        ModelKit.evaluate!(u, H.H_int, x, cE)
        return nothing
    end
    @inline function HomotopyContinuationCore.homotopy_eval!(
            u::Vector{E}, H::GeneralInterpretedHomotopy,
            S::LinearTimeSeg, x::Vector{E}, at, ::HomotopyContinuationCore.Extended{E}; reuse_at::Bool = false
        ) where {E}
        cE, _ = _ext_c_and_dc(E, S, at)
        ModelKit.evaluate!(u, H.H_int, x, cE)
        return nothing
    end
    @inline function HomotopyContinuationCore.homotopy_prepare_taylor!(H::GeneralInterpretedHomotopy, S::LinearTimeSeg, at, ::Nothing)
        HomotopyContinuationCore.set_remaining!(S, H, at)
        return nothing
    end
    @inline HomotopyContinuationCore.homotopy_prepare_taylor!(::GeneralInterpretedHomotopy, ::LinearTimeSeg, at, ::HomotopyContinuationCore.Extended) = nothing
    @inline function HomotopyContinuationCore.homotopy_taylor!(
            u::Vector{ComplexF64}, ::Val{K},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, tx, at, ::Nothing;
            incremental::Bool = false
        ) where {K}
        ModelKit.taylor!(u, Val(K), H.H_int, tx, (S.c, S.dc); incremental)
        return nothing
    end
    @inline function HomotopyContinuationCore.homotopy_taylor!(
            u::Vector{E}, ::Val{K},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, tx, at, ::HomotopyContinuationCore.Extended{E};
            incremental::Bool = false
        ) where {K, E}
        cE, dcE = _ext_c_and_dc(E, S, at)
        ModelKit.taylor!(u, Val(K), H.H_int, tx, (cE, dcE); incremental)
        return nothing
    end

    HomotopyContinuationCore.target_system_and_params(H::GeneralInterpretedHomotopy) = (H.F_target, H.q_target)
    HomotopyContinuationCore.slice_system_and_params(H::GeneralInterpretedHomotopy, r_e::Real) =
        r_e == 0 ? (H.F_target, H.q_target) : (H.F_slice, ComplexF64[ComplexF64(r_e)])
    HomotopyContinuationCore.slice_params_ext(H::GeneralInterpretedHomotopy, r_e::Real) =
        r_e == 0 ? H.q_target : ComplexDF64[ComplexDF64(r_e)]
    HomotopyContinuationCore.chart_source_system(H::GeneralInterpretedHomotopy) =
        ModelKit.analyze_system(H.F_slice.system).is_polynomial ? H.F_slice.system : nothing
    function HomotopyContinuationCore.chart_homotopy(
            ::GeneralInterpretedHomotopy, ::HomotopyContinuationCore.ChartSpec,
            F_chart::ModelKit.InterpretedSystem
        )
        csys = F_chart.system
        ps = ModelKit.parameters(csys)
        length(ps) == 1 || return nothing
        H_mk = ModelKit.Homotopy(
            ModelKit.expressions(csys), ModelKit.variables(csys), ps[1];
            defs = ModelKit.definitions(csys)
        )
        H_int = ModelKit.InterpretedHomotopy(H_mk)
        return GeneralInterpretedHomotopy(H_int, F_chart, ComplexF64[0.0], F_chart)
    end

    # 8-wide SIMD batch tracking hooks
    function HomotopyContinuationCore.can_batch_track(H::GeneralInterpretedHomotopy, opts::TrackerOptions)
        return opts.residual !== :double_double && opts.predictor_order == 3 &&
            1 ≤ size(H.H_int, 1) ≤ HomotopyContinuationCore.BATCH_MAX_DENSE_N
    end
    HomotopyContinuationCore.batch_eval_target(H::GeneralInterpretedHomotopy) = H.H_int
    @inline function HomotopyContinuationCore.set_batch_chord!(
            W::HomotopyContinuationCore.BatchWorkspace, ::GeneralInterpretedHomotopy,
            ca::Float64, cb::Float64, ::Bool
        )
        W.dt8[] = HomotopyContinuationCore.ComplexVec8(ComplexF64(cb - ca))
        return nothing
    end
    @inline function HomotopyContinuationCore.pack_batch_homotopy!(
            W::HomotopyContinuationCore.BatchWorkspace, ::GeneralInterpretedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, ::Bool
        )
        r_buf = W.r_buf
        d = ca - cb
        re = ntuple(w -> @inbounds(is_chord ? (cb + r_buf[w] * d) : r_buf[w]), Val(8))
        im = ntuple(_ -> 0.0, Val(8))
        W.t8[] = HomotopyContinuationCore.ComplexVec8(re, im)
        return nothing
    end
    @inline function HomotopyContinuationCore.batch_eval_and_jac!(W::HomotopyContinuationCore.BatchWorkspace, ::GeneralInterpretedHomotopy)
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, W.F_int, W.x8, W.t8[])
        return nothing
    end
    @inline function HomotopyContinuationCore.batch_taylor!(
            W::HomotopyContinuationCore.BatchWorkspace, ::GeneralInterpretedHomotopy,
            ::Val{K}, tx; incremental::Bool = false
        ) where {K}
        ModelKit.taylor!(W.u8, Val(K), W.F_int, tx, (W.t8[], W.dt8[]); incremental)
        return nothing
    end
end

@testset "Float64 chord corrections" begin
    HC = HomotopyContinuationCore
    opts = TrackerOptions(residual = :float64, max_precision = :float64)
    @testset "Subspace residuals for $kind" for (kind, n) in (
            (ExtrinsicSubspaceHomotopy, 8), (IntrinsicSubspaceHomotopy, 10),
            (IntrinsicSubspaceProjectiveHomotopy, 9),
        )
        # Two constraints give eight tracking coordinates in each representation.
        m = n - 2
        @var x[1:n]
        F = InterpretedSystem(System([x[i]^2 + x[end] * x[i] + x[end - 1] - 1 for i in 1:m], x))
        rng = Xoshiro(12345)
        V = LinearSubspace([zeros(ComplexF64, 2, m) Matrix{ComplexF64}(I, 2, 2)], zeros(ComplexF64, 2))
        W = rand_subspace(n; codim = 2, rng)
        H = kind(F, V, W; rng)
        z = HC.start_coordinates(H, [ones(ComplexF64, m); zeros(ComplexF64, 2)])
        T = Tracker(H; options = opts)
        u = similar(T.u)
        @test length(z) == HC.CHORD_CORRECT_MIN_N
        HC.homotopy_eval_and_jac!(T.u, T.U, T.homotopy, T.seg, z, 0.42, nothing)
        z1 = 1.01 .* z
        HC.homotopy_eval!(u, T.homotopy, T.seg, z1, 0.42, nothing; reuse_at = true)
        HC.homotopy_eval_and_jac!(T.u, T.U, T.homotopy, T.seg, z1, 0.42, nothing)
        @test u ≈ T.u
        HC.homotopy_eval!(u, T.homotopy, T.seg, z, 0.37, nothing)
        HC.homotopy_eval_and_jac!(T.u, T.U, T.homotopy, T.seg, z, 0.37, nothing)
        @test u ≈ T.u

        r = track(T, z)
        @test is_success(r)
        y = HC.target_extrinsic(H, r.x)
        f = zeros(ComplexF64, m)
        ModelKit.evaluate!(f, F, y)
        @test norm(f, Inf) < 1.0e-10
        @test norm(W.A * y - W.b, Inf) < 1.0e-10
    end

    @testset "Joint evaluation only" begin
        n = HC.CHORD_CORRECT_MIN_N
        @var x[1:n]
        G = System([xi^2 - 1 for xi in x], x)
        F = System([xi^2 - 2 for xi in x], x)
        H = _HomotopyProtocolTest.make_general_homotopy(F, G)
        T = Tracker(H; options = opts)
        z = ones(ComplexF64, n)
        st = HC.TrackState(copy(z), 0.05)
        @test !HC.chord_newton_update!(T, z, 0.5, st)
        @test st.solves == 0
        r = track(T, z)
        @test is_success(r)
        @test norm(r.x .^ 2 .- 2, Inf) < 1.0e-10
    end
end

@testset "AbstractSolverHomotopy protocol (GeneralInterpretedHomotopy)" begin
    make_general_homotopy = _HomotopyProtocolTest.make_general_homotopy

    @testset "SIMD batch tracking + :full Krawczyk + workers=1 vs 4 determinism" begin
        ModelKit.@var x1 x2
        F_sys = ModelKit.System([x1^3 - 2x1 + x2 - 0.5, x2^3 - x1 - 3x2 + 0.3], [x1, x2])
        G_sys = ModelKit.System([x1^3 - 1, x2^3 - 1], [x1, x2])
        H = make_general_homotopy(F_sys, G_sys)
        roots3 = [cis(2π * k / 3) for k in 0:2]
        starts = [ComplexF64[a, b] for a in roots3 for b in roots3] # 9 ≥ BATCH_MIN_PATHS (8)

        @test HomotopyContinuationCore.can_batch_track(H, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        R1 = solve(H, starts; verify = :all, certify = :full, workers = 1)
        @test is_complete(R1)
        @test nregular(R1) == 9
        @test ndistinct_certified(R1.certification) == 9
        @test all(r -> r.reverse === :ok, R1.records)

        # Also test non-endgame reverse check when can_reverse(H) == false
        R_noeg = solve(H, starts; endgame = nothing, verify = :all, certify = :mild, workers = 1)
        @test is_complete(R_noeg)
        @test nregular(R_noeg) == 9
        @test all(r -> r.reverse === :ok, R_noeg.records)

        # Multithreaded bitwise determinism
        R4 = solve(H, starts; verify = :all, certify = :full, workers = 4)
        @test nregular(R4) == 9
        @test ndistinct_certified(R4.certification) == 9
        for k in eachindex(starts)
            @test R4.records[k].x == R1.records[k].x
            @test R4.records[k].status === R1.records[k].status
        end

        # Zero-allocation Tracker inner step verification on GeneralInterpretedHomotopy
        T = Tracker(H)
        set_scale!(T, starts)
        st = HomotopyContinuationCore.TrackState(copy(starts[1]), 0.05)
        HomotopyContinuationCore.set_segment!(T.seg, H, 1.0, 0.0)
        T.rung[] = HomotopyContinuationCore.F64
        HomotopyContinuationCore.newton_update!(T, st.x, 1.0, st)
        HomotopyContinuationCore.taylor_coefficients!(T, st.x, 1.0, st)
        @test (@allocated HomotopyContinuationCore.newton_update!(T, st.x, 0.9, st)) == 0
        @test (@allocated HomotopyContinuationCore.taylor_coefficients!(T, st.x, 0.9, st)) == 0
        T.rung[] = HomotopyContinuationCore.DOUBLE_DOUBLE
        D = HomotopyContinuationCore.dd_buffer(T)
        D.x .= HomotopyContinuationCore.ComplexDF64.(starts[1])
        HomotopyContinuationCore.extended_newton_update!(T, D, D.x, 1.0, st)
        HomotopyContinuationCore.taylor_coefficients!(T, D.x, 1.0, st)
        @test (@allocated HomotopyContinuationCore.extended_newton_update!(T, D, D.x, 0.9, st)) == 0
        @test (@allocated HomotopyContinuationCore.taylor_coefficients!(T, D.x, 0.9, st)) == 0
    end

    @testset "Projective charts (certified infinity + large finite root)" begin
        ModelKit.@var x1 x2
        G_sys = ModelKit.System([x1^2 - 1, x2^2 - 1], [x1, x2])
        starts = [ComplexF64[a, b] for a in (-1.0, 1.0) for b in (-1.0, 1.0)]

        # 1 finite regular root + 3 paths diverging to infinity (resolved via projective charts)
        F_inf = ModelKit.System([x1 + 2x2 - 1, 2x1 - x2 + 3], [x1, x2])
        H_inf = make_general_homotopy(F_inf, G_sys)
        R_inf = solve(H_inf, starts; certify = :full)
        @test is_complete(R_inf)
        @test nregular(R_inf) == 1
        @test nat_infinity(R_inf) == 3
        @test ndistinct_certified(R_inf.certification) == 1
        @test any(
            r -> r.kind === :at_infinity && r.endgame !== nothing &&
                r.endgame.confirmation in (:certified_infinity, :chart_infinity, :singular_infinity), R_inf.records
        )

        # Large finite roots at |x1| ≈ 1e12 alongside O(1) roots
        F_big = ModelKit.System([1.0e-12 * x1^2 - x1 + 1, x2^2 - 2x2 + 1 - 1.0e-6], [x1, x2])
        H_big = make_general_homotopy(F_big, G_sys)
        R_big = solve(H_big, starts; certify = :full)
        @test is_complete(R_big)
        @test nregular(R_big) == 4
        @test ndistinct_certified(R_big.certification) == 4
        @test count(x -> abs(x[1]) > 1.0e11, solutions(R_big)) == 2
    end

    @testset "DD / QD precision escalation + Arb certification" begin
        ModelKit.@var x1 x2
        G_sys = ModelKit.System([x1^2 - 1, x2^2 - 1], [x1, x2])
        starts = [ComplexF64[a, b] for a in (-1.0, 1.0) for b in (-1.0, 1.0)]
        # Roots at (±1e-18, ±1e-18) vs start scale O(1): forces DD/QD escalation and Arb certification
        F_tight = ModelKit.System([x1^2 - 1.0e-36, x2^2 - 1.0e-36], [x1, x2])
        H_tight = make_general_homotopy(F_tight, G_sys)
        R_tight = solve(H_tight, starts; certify = :full)
        @test is_complete(R_tight)
        @test nregular(R_tight) == 4
        @test ndistinct_certified(R_tight.certification) == 4
    end

    @testset "Isolated singular roots + LVZ deflation" begin
        ModelKit.@var x1 x2
        G_sys = ModelKit.System([x1^2 - 1, x2^2 - 1], [x1, x2])
        starts = [ComplexF64[a, b] for a in (-1.0, 1.0) for b in (-1.0, 1.0)]
        # Two isolated multiplicity-2 singular roots at (1, +1) and (1, -1)
        F_sing = ModelKit.System([(x1 - 1)^2, x2^2 - 1], [x1, x2])
        H_sing = make_general_homotopy(F_sing, G_sys)
        R_sing = solve(H_sing, starts; certify = :full)
        @test is_complete(R_sing)
        @test nregular(R_sing) == 0
        @test nsingular(R_sing) == 4
        @test length(R_sing.clusters) == 2
        for cl in R_sing.clusters
            @test cl.multiplicity == 2
            @test cl.consistent
            @test cl.isolated === true
            @test abs(cl.point[1] - 1.0) < 1.0e-11
            @test abs(abs(cl.point[2]) - 1.0) < 1.0e-11
        end
    end

    @testset "_build_solver_pool(H) with custom batch_eval_target" begin
        ModelKit.@var x1 x2
        G_sys = ModelKit.System([x1^2 - 1, x2^2 - 1], [x1, x2])
        F_sys = ModelKit.System([x1^2 - 2, x2^2 - 3], [x1, x2])
        H = make_general_homotopy(F_sys, G_sys)
        pool = HomotopyContinuationCore._build_solver_pool(
            H, TrackerOptions(), TrackerOptions[],
            HomotopyContinuationCore.VerifyMode.None,
            HomotopyContinuationCore.CertifyMode.None, nothing, 1
        )
        @test pool.Ws_ref[] !== nothing
        @test length(pool.Ws_ref[]) == 1
    end
end
