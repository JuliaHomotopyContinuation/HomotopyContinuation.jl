module _HomotopyProtocolTest
    using HomotopyContinuation, HomotopyContinuation.ModelKit
    using HomotopyContinuation: ComplexDF64, ComplexQD, AbstractSolverHomotopy

    # General non-parameter homotopy H(x, c) = γ * c * G(x) + (1 - c) * F(x)
    # where c = 1 is the start system G(x) = 0 and c = 0 is the target system F(x) = 0.
    mutable struct LinearTimeSeg
        seg::Tuple{ComplexF64,ComplexF64}
        c::ComplexF64
        dc::ComplexF64
        chord::Bool
    end

    struct GeneralInterpretedHomotopy <: HomotopyContinuation.AbstractSolverHomotopy
        H_int::ModelKit.InterpretedHomotopy
        F_target::ModelKit.InterpretedSystem
        q_target::Union{Nothing,Vector{ComplexF64}}
        F_slice::ModelKit.InterpretedSystem
    end

    function make_general_homotopy(F_sys::ModelKit.System, G_sys::ModelKit.System;
            γ::ComplexF64 = ComplexF64(0.731, 0.682))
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
        GeneralInterpretedHomotopy(H_int, F_target, nothing, F_slice)
    end

    @inline function _ext_c_and_dc(::Type{E}, S::LinearTimeSeg, at::HomotopyContinuation.StartTime) where {E}
        caE = convert(E, S.seg[1])
        dcE = convert(E, S.seg[2]) - caE
        (caE + convert(real(E), at.t) * dcE, dcE)
    end
    @inline function _ext_c_and_dc(::Type{E}, S::LinearTimeSeg, r::Float64) where {E}
        if !S.chord
            return (convert(E, r), convert(E, -1))
        end
        caE = convert(E, S.seg[1])
        cbE = convert(E, S.seg[2])
        cE = r == 0.0 ? cbE : r == 1.0 ? caE : cbE + convert(real(E), r) * (caE - cbE)
        (cE, cbE - caE)
    end

    Base.size(H::GeneralInterpretedHomotopy) = size(H.H_int)
    HomotopyContinuation.has_worker_homotopy(::GeneralInterpretedHomotopy) = true
    function HomotopyContinuation.worker_homotopy(H::GeneralInterpretedHomotopy)
        cache_h = ModelKit.TapeCache(
            ModelKit.interpreter(ComplexF64, H.H_int.eval_ComplexF64),
            ModelKit.interpreter(ComplexF64, H.H_int.jac_ComplexF64),
        )
        H_w = ModelKit.InterpretedHomotopy(H.H_int.homotopy, cache_h)
        F_t = HomotopyContinuation.worker_system(H.F_target)
        F_s = H.F_slice === H.F_target ? F_t : HomotopyContinuation.worker_system(H.F_slice)
        GeneralInterpretedHomotopy(H_w, F_t, H.q_target, F_s)
    end
    HomotopyContinuation.can_reverse(::GeneralInterpretedHomotopy) = false
    HomotopyContinuation.supports_complex_detours(::GeneralInterpretedHomotopy) = true
    HomotopyContinuation.make_segment(::GeneralInterpretedHomotopy) =
        LinearTimeSeg((ComplexF64(1), ComplexF64(0)), ComplexF64(1), ComplexF64(-1), false)
    function HomotopyContinuation.set_segment!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, ca::Number, cb::Number)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S.chord = !(ca == 1 && cb == 0)
        S.dc = ComplexF64(cb) - ComplexF64(ca)
        S.c = ComplexF64(ca)
        S
    end
    function HomotopyContinuation.set_remaining!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, r::Float64)
        S.c = S.chord ? S.seg[2] + r * (S.seg[1] - S.seg[2]) : ComplexF64(r)
        S
    end
    function HomotopyContinuation.set_remaining!(S::LinearTimeSeg, ::GeneralInterpretedHomotopy, clock::HomotopyContinuation.StartTime)
        S.c = S.seg[1] + clock.t * S.dc
        S
    end
    @inline function HomotopyContinuation.homotopy_eval_and_jac!(u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, x::AbstractVector, at, ::Nothing = nothing)
        HomotopyContinuation.set_remaining!(S, H, at)
        ModelKit.evaluate_and_jacobian!(u, U, H.H_int, x, S.c)
        nothing
    end
    @inline function HomotopyContinuation.homotopy_eval_and_jac!(u::Vector{E}, U::Matrix{E},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, x::Vector{E}, at, ::HomotopyContinuation.Extended{E}) where {E}
        cE, _ = _ext_c_and_dc(E, S, at)
        ModelKit.evaluate_and_jacobian!(u, U, H.H_int, x, cE)
        nothing
    end
    @inline function HomotopyContinuation.homotopy_eval!(u::Vector{ComplexDF64}, H::GeneralInterpretedHomotopy,
            S::LinearTimeSeg, x::Vector{ComplexDF64}, at, ::HomotopyContinuation.DDResidualBuf; reuse_at::Bool = false)
        cE, _ = _ext_c_and_dc(ComplexDF64, S, at)
        ModelKit.evaluate!(u, H.H_int, x, cE)
        nothing
    end
    @inline function HomotopyContinuation.homotopy_eval!(u::Vector{E}, H::GeneralInterpretedHomotopy,
            S::LinearTimeSeg, x::Vector{E}, at, ::HomotopyContinuation.Extended{E}; reuse_at::Bool = false) where {E}
        cE, _ = _ext_c_and_dc(E, S, at)
        ModelKit.evaluate!(u, H.H_int, x, cE)
        nothing
    end
    @inline function HomotopyContinuation.homotopy_prepare_taylor!(H::GeneralInterpretedHomotopy, S::LinearTimeSeg, at, ::Nothing)
        HomotopyContinuation.set_remaining!(S, H, at)
        nothing
    end
    @inline HomotopyContinuation.homotopy_prepare_taylor!(::GeneralInterpretedHomotopy, ::LinearTimeSeg, at, ::HomotopyContinuation.Extended) = nothing
    @inline function HomotopyContinuation.homotopy_taylor!(u::Vector{ComplexF64}, ::Val{K},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, tx, at, ::Nothing;
            incremental::Bool = false) where {K}
        ModelKit.taylor!(u, Val(K), H.H_int, tx, (S.c, S.dc); incremental)
        nothing
    end
    @inline function HomotopyContinuation.homotopy_taylor!(u::Vector{E}, ::Val{K},
            H::GeneralInterpretedHomotopy, S::LinearTimeSeg, tx, at, ::HomotopyContinuation.Extended{E};
            incremental::Bool = false) where {K,E}
        cE, dcE = _ext_c_and_dc(E, S, at)
        ModelKit.taylor!(u, Val(K), H.H_int, tx, (cE, dcE); incremental)
        nothing
    end

    HomotopyContinuation.target_system_and_params(H::GeneralInterpretedHomotopy) = (H.F_target, H.q_target)
    HomotopyContinuation.slice_system_and_params(H::GeneralInterpretedHomotopy, r_e::Real) =
        r_e == 0 ? (H.F_target, H.q_target) : (H.F_slice, ComplexF64[ComplexF64(r_e)])
    HomotopyContinuation.slice_params_ext(H::GeneralInterpretedHomotopy, r_e::Real) =
        r_e == 0 ? H.q_target : ComplexDF64[ComplexDF64(r_e)]
    HomotopyContinuation.chart_source_system(H::GeneralInterpretedHomotopy) =
        ModelKit.analyze_system(H.F_slice.system).is_polynomial ? H.F_slice.system : nothing
    function HomotopyContinuation.chart_homotopy(::GeneralInterpretedHomotopy, ::HomotopyContinuation.ChartSpec,
            F_chart::ModelKit.InterpretedSystem)
        csys = F_chart.system
        ps = ModelKit.parameters(csys)
        length(ps) == 1 || return nothing
        H_mk = ModelKit.Homotopy(ModelKit.expressions(csys), ModelKit.variables(csys), ps[1];
            defs = ModelKit.definitions(csys))
        H_int = ModelKit.InterpretedHomotopy(H_mk)
        GeneralInterpretedHomotopy(H_int, F_chart, ComplexF64[0.0], F_chart)
    end

    # 8-wide SIMD batch tracking hooks
    function HomotopyContinuation.can_batch_track(H::GeneralInterpretedHomotopy, opts::TrackerOptions)
        opts.residual !== :double_double && opts.predictor_order == 3 &&
            1 ≤ size(H.H_int, 1) ≤ HomotopyContinuation.BATCH_MAX_DENSE_N
    end
    HomotopyContinuation.batch_eval_target(H::GeneralInterpretedHomotopy) = H.H_int
    @inline function HomotopyContinuation.set_batch_chord!(W::HomotopyContinuation.BatchWorkspace, ::GeneralInterpretedHomotopy,
            ca::Float64, cb::Float64, ::Bool)
        W.dt8[] = HomotopyContinuation.ComplexVec8(ComplexF64(cb - ca))
        nothing
    end
    @inline function HomotopyContinuation.pack_batch_homotopy!(W::HomotopyContinuation.BatchWorkspace, ::GeneralInterpretedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, ::Bool)
        r_buf = W.r_buf
        d = ca - cb
        re = ntuple(w -> @inbounds(is_chord ? (cb + r_buf[w] * d) : r_buf[w]), Val(8))
        im = ntuple(_ -> 0.0, Val(8))
        W.t8[] = HomotopyContinuation.ComplexVec8(re, im)
        nothing
    end
    @inline function HomotopyContinuation.batch_eval_and_jac!(W::HomotopyContinuation.BatchWorkspace, H::GeneralInterpretedHomotopy)
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, H.H_int, W.x8, W.t8[])
        nothing
    end
    @inline function HomotopyContinuation.batch_taylor!(W::HomotopyContinuation.BatchWorkspace, H::GeneralInterpretedHomotopy,
            ::Val{K}, tx; incremental::Bool = false) where {K}
        ModelKit.taylor!(W.u8, Val(K), H.H_int, tx, (W.t8[], W.dt8[]); incremental)
        nothing
    end

    # isbitstype custom homotopy + GC stress test (proves Ref/Ptr ABI + GC.@preserve safety)
    struct IsBitsLinearQuad <: HomotopyContinuation.AbstractSolverHomotopy
        target::Float64
        trigger_gc::Bool
    end
    Base.size(::IsBitsLinearQuad) = (1, 1)
    HomotopyContinuation.make_segment(::IsBitsLinearQuad) = HomotopyContinuation.make_chord_segment()
    function HomotopyContinuation.homotopy_eval!(u::Vector{E}, H::IsBitsLinearQuad,
            S::HomotopyContinuation.ChordSegment, x::Vector{E}, at, B) where {E}
        c, omc, _ = HomotopyContinuation._chord_c_omc_dc(E, S, at)
        u[1] = x[1]^2 - (c + omc * convert(E, H.target))
        nothing
    end
    function HomotopyContinuation.homotopy_eval_and_jac!(u::Vector{E}, U::Matrix{E},
            H::IsBitsLinearQuad, S::HomotopyContinuation.ChordSegment, x::Vector{E}, at, B) where {E}
        H.trigger_gc && GC.gc(false)
        HomotopyContinuation.homotopy_eval!(u, H, S, x, at, B)
        U[1, 1] = 2 * x[1]
        nothing
    end
    HomotopyContinuation.homotopy_prepare_taylor!(::IsBitsLinearQuad,
            ::HomotopyContinuation.ChordSegment, at, B) = nothing
    function HomotopyContinuation.homotopy_taylor!(u::Vector{E}, ::Val{K}, H::IsBitsLinearQuad,
            S::HomotopyContinuation.ChordSegment, tx, at, B; incremental = false) where {E,K}
        _, _, dc = HomotopyContinuation._chord_c_omc_dc(E, S, at)
        u[1] = K == 1 ? -(convert(E, 1.0 - H.target)) * dc :
               K == 2 ? tx[1, 2]^2 : 2 * tx[1, 2] * tx[1, 3]
        nothing
    end
end

@testset "OpaqueHomotopy native @cfunction vtable & shared scalar tracker" begin
    @var x p
    custom = _HomotopyProtocolTest.make_general_homotopy(System([x^2-4], [x]), System([x^2-1], [x]))
    G = ParameterHomotopy(System([x^2-p], [x], [p]), [1], [4]; path = :geometric)
    T = Tracker(custom)
    V = Tracker(G)
    @test HomotopyContinuation.AnonymousHomotopy === HomotopyContinuation.OpaqueHomotopy
    @test T.homotopy isa HomotopyContinuation.OpaqueHomotopy
    @test typeof(T) === typeof(V)
    @test typeof(T.seg.inner) !== typeof(V.seg.inner)
    @test HomotopyContinuation.can_batch_track(T)
    @test HomotopyContinuation.worker_homotopy(T.homotopy).inner.H_int !== custom.H_int

    function callback_pass(T, u, U, x, tx, at, buf)
        H, S = T.homotopy, T.seg
        HomotopyContinuation.set_remaining!(S, H, at)
        HomotopyContinuation.homotopy_eval_and_jac!(u, U, H, S, x, at, buf)
        HomotopyContinuation.homotopy_prepare_taylor!(H, S, at, buf)
        HomotopyContinuation.homotopy_taylor!(u, Val(1), H, S, tx, at, buf)
        HomotopyContinuation._chord_residual!(u, H, S, x, at, buf, false)
    end
    function check_calls(T, W, x, tx, at, buf)
        callback_pass(T, W.u, W.U, x, tx, at, buf)
        @test (@allocated callback_pass(T, W.u, W.U, x, tx, at, buf)) == 0
    end
    function check_mixed(A)
        D = HomotopyContinuation.dd_res_buffer(A)
        HomotopyContinuation.homotopy_eval!(D.u, A.homotopy, A.seg, D.x, 0.2, D)
        @test (@allocated HomotopyContinuation.homotopy_eval!(D.u, A.homotopy, A.seg, D.x, 0.2, D)) == 0
    end
    for (idx, A) in enumerate((T, V))
        start = ComplexF64[1]
        r = track(A, start)
        @test is_success(r) && solution(r) ≈ ComplexF64[2]
        @test track(A, solution(r), 0, 1).solution ≈ start
        # Custom GeneralInterpretedHomotopy omits Float64 residual; ParameterHomotopy implements it.
        has_res = HomotopyContinuation._chord_residual!(A.u, A.homotopy, A.seg, start, 0.25, nothing, false)
        @test has_res == (idx == 2)
        is_lin = HomotopyContinuation.homotopy_is_linear_t(A.homotopy)
        for at in (0.25, HomotopyContinuation.StartTime(1e-20))
            check_calls(A, A, start, is_lin ? A.tx1 : A.tx, at, nothing)
            for B in (HomotopyContinuation.dd_buffer(A), HomotopyContinuation.qd_buffer(A))
                B.x .= start
                check_calls(A, B, B.x, is_lin ? B.tx1 : B.tx, at, B)
            end
        end
        check_mixed(A)
    end

    # isbitstype custom homotopy + GC stress test (proves Ref/Ptr ABI + GC.@preserve safety)
    @test isbitstype(_HomotopyProtocolTest.IsBitsLinearQuad)
    T_bits = Tracker(_HomotopyProtocolTest.IsBitsLinearQuad(9.0, false))
    @test typeof(T_bits) === typeof(T)
    r_bits = track(T_bits, ComplexF64[1.0])
    @test is_success(r_bits) && solution(r_bits)[1] ≈ 3.0
    check_calls(T_bits, T_bits, ComplexF64[1.0], T_bits.tx1, 0.5, nothing)

    T_gc = Tracker(_HomotopyProtocolTest.IsBitsLinearQuad(9.0, true))
    r_gc = track(T_gc, ComplexF64[1.0])
    @test is_success(r_gc) && solution(r_gc)[1] ≈ 3.0

    # Dynamic bend[] toggling on ParameterHomotopy(..., path = :arc)
    H_arc = ParameterHomotopy(System([x^2 - p], [x], [p]), [1], [4]; path = :arc, bend = 0.0)
    T_arc = Tracker(H_arc)
    @test HomotopyContinuation.homotopy_is_linear_t(T_arc.homotopy)
    @test is_success(track(T_arc, ComplexF64[1.0]))
    H_arc.bend[] = 0.25
    @test !HomotopyContinuation.homotopy_is_linear_t(T_arc.homotopy)
    r_arc = track(T_arc, ComplexF64[1.0])
    @test is_success(r_arc) && solution(r_arc)[1] ≈ 2.0
    check_calls(T_arc, T_arc, ComplexF64[1.0], T_arc.tx, 0.5, nothing)
    H_arc.bend[] = 0.0
    @test HomotopyContinuation.homotopy_is_linear_t(T_arc.homotopy)
    check_calls(T_arc, T_arc, ComplexF64[1.0], T_arc.tx1, 0.5, nothing)

    # Shared BatchWorkspace{N} type & 0 B opaque batch vtable across arbitrary homotopies
    W_custom = HomotopyContinuation.BatchWorkspace(custom, Val(8))
    W_param = HomotopyContinuation.BatchWorkspace(G, Val(8))
    @test W_custom isa HomotopyContinuation.BatchWorkspace{8}
    @test typeof(W_custom) === typeof(W_param)
    @test W_custom.homotopy isa HomotopyContinuation.OpaqueHomotopy
    @test W_param.homotopy isa HomotopyContinuation.OpaqueHomotopy
    @test !isdefined(HomotopyContinuation, :SolverHomotopy)
    function _batch_vtable_allocs(W)
        H = W.homotopy
        fill!(W.r_buf, 0.5)
        HomotopyContinuation.set_batch_chord!(W, H, 1.0, 0.0, false)
        HomotopyContinuation.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)
        HomotopyContinuation.batch_eval_and_jac!(W, H)
        HomotopyContinuation.batch_taylor!(W, H, Val(1), W.tx1; incremental = false)
        HomotopyContinuation.batch_taylor!(W, H, Val(2), W.tx2; incremental = true)
        HomotopyContinuation.batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
        (
            @allocated(HomotopyContinuation.set_batch_chord!(W, H, 1.0, 0.0, false)),
            @allocated(HomotopyContinuation.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)),
            @allocated(HomotopyContinuation.batch_eval_and_jac!(W, H)),
            @allocated(HomotopyContinuation.batch_taylor!(W, H, Val(1), W.tx1; incremental = false)),
            @allocated(HomotopyContinuation.batch_taylor!(W, H, Val(2), W.tx2; incremental = true)),
            @allocated(HomotopyContinuation.batch_taylor!(W, H, Val(3), W.tx3; incremental = true)),
        )
    end
    @test _batch_vtable_allocs(W_custom) == (0, 0, 0, 0, 0, 0)
    @test _batch_vtable_allocs(W_param) == (0, 0, 0, 0, 0, 0)
end

@testset "Float64 chord corrections" begin
    HC = HomotopyContinuation
    opts = TrackerOptions(residual = :float64, max_precision = :float64)
    @testset "Subspace residuals for $kind" for (kind, n) in (
            (ExtrinsicSubspaceHomotopy, 8), (IntrinsicSubspaceHomotopy, 10),
            (IntrinsicSubspaceProjectiveHomotopy, 9))
        # Two constraints give eight tracking coordinates in each representation.
        m = n - 2
        @var x[1:n]
        F = InterpretedSystem(System([x[i]^2 + x[end]*x[i] + x[end-1] - 1 for i = 1:m], x))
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
        @test norm(f, Inf) < 1e-10
        @test norm(W.A * y - W.b, Inf) < 1e-10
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
        @test norm(r.x .^ 2 .- 2, Inf) < 1e-10
    end
end

@testset "AbstractSolverHomotopy protocol (GeneralInterpretedHomotopy)" begin
    make_general_homotopy = _HomotopyProtocolTest.make_general_homotopy

    @testset "SIMD batch tracking + :full Krawczyk + workers=1 vs 4 determinism" begin
        ModelKit.@var x1 x2
        F_sys = ModelKit.System([x1^3 - 2x1 + x2 - 0.5, x2^3 - x1 - 3x2 + 0.3], [x1, x2])
        G_sys = ModelKit.System([x1^3 - 1, x2^3 - 1], [x1, x2])
        H = make_general_homotopy(F_sys, G_sys)
        roots3 = [cis(2π * k / 3) for k = 0:2]
        starts = [ComplexF64[a, b] for a in roots3 for b in roots3] # 9 ≥ BATCH_MIN_PATHS (8)

        @test HomotopyContinuation.can_batch_track(H, HomotopyContinuation.DEFAULT_FIRST_PASS)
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
        # (measured inside a compiled helper so `@allocated` does not define fresh top-level
        # closure types between warmup and measurement, which would bump Julia's world age).
        T = Tracker(H)
        HomotopyContinuation.set_scale!(T, starts)
        st = HomotopyContinuation.TrackState(copy(starts[1]), 0.05)
        HomotopyContinuation.set_segment!(T.seg, H, 1.0, 0.0)
        D = HomotopyContinuation.dd_buffer(T)
        D.x .= HomotopyContinuation.ComplexDF64.(starts[1])
        function _tracker_step_allocs(T, D, st)
            T.rung[] = HomotopyContinuation.F64
            HomotopyContinuation.newton_update!(T, st.x, 1.0, st)
            HomotopyContinuation.taylor_coefficients!(T, st.x, 1.0, st)
            a1 = @allocated HomotopyContinuation.newton_update!(T, st.x, 0.9, st)
            a2 = @allocated HomotopyContinuation.taylor_coefficients!(T, st.x, 0.9, st)
            T.rung[] = HomotopyContinuation.DOUBLE_DOUBLE
            HomotopyContinuation.extended_newton_update!(T, D, D.x, 1.0, st)
            HomotopyContinuation.taylor_coefficients!(T, D.x, 1.0, st)
            a3 = @allocated HomotopyContinuation.extended_newton_update!(T, D, D.x, 0.9, st)
            a4 = @allocated HomotopyContinuation.taylor_coefficients!(T, D.x, 0.9, st)
            (a1, a2, a3, a4)
        end
        @test _tracker_step_allocs(T, D, st) == (0, 0, 0, 0)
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
        @test any(r -> r.kind === :at_infinity && r.endgame !== nothing &&
            r.endgame.confirmation in (:certified_infinity, :chart_infinity, :singular_infinity), R_inf.records)

        # Large finite roots at |x1| ≈ 1e12 alongside O(1) roots
        F_big = ModelKit.System([1e-12 * x1^2 - x1 + 1, x2^2 - 2x2 + 1 - 1e-6], [x1, x2])
        H_big = make_general_homotopy(F_big, G_sys)
        R_big = solve(H_big, starts; certify = :full)
        @test is_complete(R_big)
        @test nregular(R_big) == 4
        @test ndistinct_certified(R_big.certification) == 4
        @test count(x -> abs(x[1]) > 1e11, solutions(R_big)) == 2
    end

    @testset "DD / QD precision escalation + Arb certification" begin
        ModelKit.@var x1 x2
        G_sys = ModelKit.System([x1^2 - 1, x2^2 - 1], [x1, x2])
        starts = [ComplexF64[a, b] for a in (-1.0, 1.0) for b in (-1.0, 1.0)]
        # Roots at (±1e-18, ±1e-18) vs start scale O(1): forces DD/QD escalation and Arb certification
        F_tight = ModelKit.System([x1^2 - 1e-36, x2^2 - 1e-36], [x1, x2])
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
        @test nsingular(R_sing; counting_multiplicities = true) == 4
        @test length(R_sing.clusters) == 2
        for cl in R_sing.clusters
            @test cl.multiplicity == 2
            @test cl.consistent
            @test cl.isolated === true
            @test abs(cl.point[1] - 1.0) < 1e-11
            @test abs(abs(cl.point[2]) - 1.0) < 1e-11
        end
    end
end
