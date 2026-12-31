using Test, HomotopyContinuation, HomotopyContinuation.ModelKit
@testset "Native quadratic parameter paths" begin
    @var x p
    a, b = 1 - 0.25im, -1 - 0.25im
    F = InterpretedSystem(System([x^3 - p], [x], [p]))
    v = ComplexF64[a^(1 / 3)]
    y = track(Tracker(ParameterHomotopy(F, [a], [b])), v)
    @test is_success(y)
    H = ParameterHomotopy(F, [b], [a]; path = :arc, bend = 1)
    @test_throws ArgumentError ParameterHomotopy(F, [b], [a]; bend = 1)
    @test_throws ArgumentError ParameterHomotopy(F, [b], [a]; path = :arc, bend = Inf)
    @test length(H.p) == length(H.q) == nparameters(F) == 1
    @test HomotopyContinuation.HCCore.can_batch_track(H, TrackerOptions())
    @test HomotopyContinuation.HCCore.worker_homotopy(H).bend !== H.bend
    S = HomotopyContinuation.HCCore.make_segment(H)
    for r in (0.0, 0.25, 0.5, 0.75, 1.0)
        t = 1 - r
        val = b + (t + im * t * r) * (a - b)
        @test only(HomotopyContinuation.HCCore.parameters_at(H, r)) ≈ val
        @test HomotopyContinuation.HCCore.parameters_at(reverse(H), t) ≈ [val]
        HomotopyContinuation.HCCore.set_remaining!(S, H, r)
        @test S.tp.data[:, 1] ≈ [val, (1 + im * (2r - 1)) * (a - b), -im * (a - b), 0]
        for E in (HomotopyContinuation.ComplexDF64, HomotopyContinuation.ComplexQD)
            B = HomotopyContinuation.HCCore.Extended{E}(H, 1)
            HomotopyContinuation.HCCore.extended_parameters_at!(B.p, S, H, r, B.L)
            HomotopyContinuation.HCCore.extended_taylor_params!(B, S, H, r)
            @test ComplexF64.(B.tp.data) ≈ S.tp.data
            @test ComplexF64(only(B.p)) ≈ val
        end
    end
    r = track(Tracker(H), y.x)
    @test is_success(r) && r.x ≈ v .* cis(-2π / 3)
    @test track(Tracker(reverse(H)), r.x).x ≈ y.x
    @test track(Tracker(H), HomotopyContinuation.ComplexDF64.(y.x)).x ≈ r.x
    @test track(Tracker(H), HomotopyContinuation.ComplexQD.(y.x)).x ≈ r.x
    for m in (8, 11, 48)
        starts = [y.x .* cis(2π * k / 3) for k in 1:m]
        for (c, d) in ((1.0, 0.0), (1.0, 0.625))
            T = Tracker(H)
            W = HomotopyContinuation.HCCore.BatchWorkspace(H)
            sink = HomotopyContinuation.Monodromy.MonodromyBatchSink(Vector{TrackerResult}(undef, m))
            HomotopyContinuation.HCCore.batch_track_chunk!(W, T, sink, starts, 1:m, c, d, T.options.max_steps, false)
            for k in 1:m
                rs = track(T, starts[k]; from = c, to = d)
                @test is_success(rs) && is_success(sink.results[k])
                @test sink.results[k].x ≈ rs.x
                @test sink.results[k].accepted_steps == rs.accepted_steps
            end
        end
    end
end

@testset "Monodromy retries a small step from the original solution" begin
    @var x p
    F = InterpretedSystem(System([x^2 - p], [x], [p]))
    a, b = ComplexF64[1], ComplexF64[2]
    # Require one full step to sqrt(2). The correction cannot reach this
    # tolerance in Float64. Defer the usual mid-step precision change.
    options = TrackerOptions(
        initial_step = 1.0, min_step = 0.8, trust_region = false,
        max_newton = 8, newton_tol = 1.0e-22, stall_factor = 0.0, stall_rejections = 100,
        max_precision = :double_double
    )
    H = ParameterHomotopy(F, a, b; path = :arc)
    raw = track(Tracker(H; options), ComplexF64[1])
    @test raw.status === :step_size_too_small
    worker(opts) = only(
        HomotopyContinuation.Monodromy._make_monodromy_workers(
            F, a, opts, opts, false,
            1, nothing, false; arc = true
        )
    )
    for cap in (:float64, :double_double)
        w = worker(HomotopyContinuation.HCCore.with_options(options; max_precision = cap))
        @test w.can_batch_fast
        for m in (1, 2, 4, 8), strict in (false, true)
            starts = [ComplexF64[isodd(i) ? 1 : -1] for i in 1:m]
            @test HomotopyContinuation.Monodromy._worker_track_chunk!(w, starts, a, b, strict) == m
            for i in 1:m
                r = w.sink.results[i]
                if cap === :float64
                    @test r.status === :step_size_too_small
                else
                    @test is_success(r)
                    @test only(r.x) ≈ (isodd(i) ? sqrt(2) : -sqrt(2))
                end
            end
        end
    end

    # A limit that rules out the very first step also blocks the retry.
    # Record one retry and keep the original diagnostics.
    w = worker(HomotopyContinuation.HCCore.with_options(options; min_step = 2.0))
    @test_logs (:debug, "monodromy_precision_retry") min_level = Base.CoreLogging.Debug HomotopyContinuation.Monodromy._worker_track_chunk!(
        w, [ComplexF64[1]], a, b, false, 2.0
    )
    @test w.sink.results[1].status === :step_size_too_small
    @test w.sink.results[1].t == 0.0
end

@testset "Arc weights after a change of bend or endpoints" begin
    HC = HomotopyContinuation
    @var x p[1:3]
    F = InterpretedSystem(System([x^2 - sum(p)], [x], p))
    a = ComplexF64[2, -1 + im, 3im]
    b = ComplexF64[-im, 1, 4]
    for path in (:linear, :geometric)
        @test ParameterHomotopy(F, a, b; path).arc_weights === nothing
    end
    # Workers can start on a straight edge and then track arcs in either direction.
    H = HC.HCCore.worker_homotopy(ParameterHomotopy(F, a, b; path = :arc))
    weights = H.arc_weights
    @test weights == HC.HCCore._arc_weight.(1:3)
    S = HC.HCCore.make_segment(H)
    W = HC.HCCore.BatchWorkspace(H)
    W.r_buf .= range(0.0, 1.0; length = HC.HCCore.BATCH_W)
    for (start, target, bend) in ((a, b, 0.75), (b, a, -1.5))
        H.bend[] = bend
        HC.retarget_homotopy!(H, start, target)
        @test H.arc_weights === weights
        HC.HCCore.init_batch_homotopy!(W, H)
        HC.HCCore.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)
        for (lane, r) in enumerate(W.r_buf)
            HC.HCCore.set_remaining!(S, H, r)
            @test [ModelKit.lane(v, lane) for v in W.p8] ≈ S.pt
            @test map(v -> ModelKit.lane(v, lane), W.tp_arc.data) ≈ S.tp.data
        end
        r = 0.375
        HC.HCCore.set_remaining!(S, H, r)
        value, deriv = similar(a), similar(a)
        HC.HCCore.homotopy_params_and_deriv!(value, deriv, H, r)
        expected = target .+ (r .- im .* bend .* weights .* r .* (1 - r)) .* (start .- target)
        @test S.pt ≈ expected
        @test value ≈ expected
        @test deriv ≈ -S.tp.data[2, :]
        @test HC.HCCore.parameters_at(reverse(H), 1 - r) ≈ expected
        for E in (HC.ComplexDF64, HC.ComplexQD)
            B = HC.HCCore.Extended{E}(H, 1)
            HC.HCCore.extended_parameters_at!(B.p, S, H, r, B.L)
            HC.HCCore.extended_taylor_params!(B, S, H, r)
            @test ComplexF64.(B.p) ≈ expected
            @test ComplexF64.(B.tp.data) ≈ S.tp.data
        end
    end
end

@testset "Partial Newton and Taylor batches on curved paths" begin
    HC = HomotopyContinuation
    @var x y p q
    F = InterpretedSystem(System([x^2 - p, y^2 - q], [x, y], [p, q]))
    a, b = ComplexF64[1, 4], ComplexF64[4, 9]
    H = ParameterHomotopy(F, a, b; path = :arc, bend = 0.125)
    W = HC.HCCore.BatchWorkspace(H)
    T = Tracker(H)
    opts = T.options
    sink = HC.Monodromy.MonodromyBatchSink(Vector{TrackerResult}(undef, 8))
    starts = [ComplexF64[isodd(i) ? -1 : 1, i <= 2 ? -2 : 2] for i in 1:4]
    for m in 1:4
        A = HC.HCCore._batch_buffers(W, m, opts)
        @test A === W
        @test HC.HCCore._width(A) == HC.HCCore.BATCH_W
        @test HC.HCCore._batch_buffers(W, m, HC.HCCore.with_options(opts; polish_cond = 1.0e5)) === W
        @test A.slots === W.slots
        HC.HCCore.batch_track_chunk!(W, T, sink, starts, 1:m, 1.0, 0.0, opts.max_steps, false)
        for i in 1:m
            r = sink.results[i]
            @test is_success(r)
            @test r.x ≈ starts[i] .* [2, 1.5]
        end
    end
    @test HC.HCCore._batch_buffers(W, 5, opts) === W
    H.bend[] = 0.0
    @test HC.HCCore._batch_buffers(W, 2, opts) === W
    H.bend[] = -0.5
    HC.retarget_homotopy!(H, b, a)
    HC.HCCore.init_batch_homotopy!(W, H)
    for m in (2, 4)
        A = HC.HCCore._batch_buffers(W, m, opts)
        W.r_buf .= range(0.0, 1.0; length = HC.HCCore.BATCH_W)
        for B in (A, W)
            HC.HCCore.pack_batch_homotopy!(B, B.homotopy, 0.875, 0.25, true, true)
        end
        for lane in 1:m
            @test map(v -> ModelKit.lane(v, lane), A.tp_arc.data) ==
                map(v -> ModelKit.lane(v, lane), W.tp_arc.data)
        end
    end
    H2 = ParameterHomotopy(
        InterpretedSystem(System([sin(x) - p], [x], [p])),
        ComplexF64[0], ComplexF64[1]; path = :arc, bend = 0.25
    )
    W2 = HC.HCCore.BatchWorkspace(H2)
    @test HC.HCCore._batch_buffers(W2, 1, opts) === W2
end

@testset "Scalar arc parameters retain the complex formula" begin
    HC = HomotopyContinuation
    @var x p[1:3]
    F = InterpretedSystem(System([x^2 - sum(p)], [x], p))
    H = ParameterHomotopy(
        F, ComplexF64[0, 1, 3im], ComplexF64[0, 1 + im, -2];
        path = :arc, bend = 0.25
    )
    S = HC.HCCore.make_segment(H)
    for bend in (-0.5, 0.25), r in (-0.0, 0.0, 1.0e-14, 0.25, 0.5, 0.75, 1.0)
        H.bend[] = bend
        HC.HCCore.set_remaining!(S, H, r)
        fp, lin, quad, d, z, d2 = HC.HCCore._arc_base(S, r, ComplexF64)
        for i in eachindex(H.p)
            j = complex(0.0, bend * H.arc_weights[i])
            diff = H.p[i] - H.q[i]
            offset = (lin - j * quad) * diff
            @test S.d[i] === offset
            @test isequal(
                S.tp.data[:, i], ComplexF64[
                    (fp ? H.p[i] : H.q[i]) + offset,
                    (-d * (1.0 + j * z)) * diff, (j * d2) * diff, 0,
                ]
            )
        end
    end
end

@testset "Packed arc parameters keep the scalar operation order" begin
    HC = HomotopyContinuation
    @var x p[1:7]
    F = InterpretedSystem(System([x^2 - sum(p)], [x], p))
    rng = Random.Xoshiro(762)
    H = ParameterHomotopy(
        F, randn(rng, ComplexF64, 7), randn(rng, ComplexF64, 7);
        path = :arc, bend = -0.375
    )
    W = HC.HCCore.BatchWorkspace(H)
    opts = Tracker(H).options
    for m in (2, 4, 8), (a, b) in ((1.0, 0.0), (0.25, 0.9375)), taylor in (false, true)
        B = HC.HCCore._batch_buffers(W, m, opts)
        B.r_buf .= (1.0, 0.0, 0.5, 0.25, 0.875, 1.0e-14, 0.71, 0.9)
        d = a - b
        HC.HCCore.pack_batch_homotopy!(B, B.homotopy, a, b, true, taylor)
        for w in 1:m, j in eachindex(H.p)
            c = B.r_buf[w] == 1.0 ? a : muladd(B.r_buf[w], d, b)
            s = c > 0.5 ? c - 1 : c
            q = c > 0.5 ? H.p[j] : H.q[j]
            dr, di = reim(H.p[j] - H.q[j])
            α = H.bend[] * H.arc_weights[j]
            y = α * c * (1 - c)
            value = q + complex(s * dr + y * di, s * di - y * dr)
            @test isequal(ModelKit.lane(B.p8[j], w), value)
            if taylor
                slope = -d * α * (2c - 1)
                quad = α * (d * d)
                @test isequal(
                    map(v -> ModelKit.lane(v, w), B.tp_arc.data[:, j]),
                    ComplexF64[
                        value, complex(-d * dr - slope * di, -d * di + slope * dr),
                        complex(-quad * di, quad * dr), 0,
                    ]
                )
            end
        end
    end
end

@testset "Compacted degree-2 arc predictor parity (poly pdeg=1/2, rational, chord switch)" begin
    HC = HomotopyContinuation
    rng = Random.Xoshiro(844)
    @var x[1:3] p[1:4]
    systems = (
        # Affine in p (pdeg = 1, bilinear p*x dot products)
        System(
            [
                p[1] * x[1]^2 + p[2] * x[1] * x[2] + p[3] * x[3] - p[4],
                p[2] * x[2]^2 - p[1] * x[3]^2 + p[4] * x[1] - 1,
                x[1] * x[2] + x[2] * x[3] + p[3] * x[2] - p[1],
            ], x, p
        ),
        # Nonlinear in p (pdeg = 2)
        System(
            [
                p[1]^2 * x[1] + p[2] * p[3] * x[2]^2 - p[4]^2,
                (p[1] + p[2]) * x[2] * x[3] - p[3]^2 * x[1] + 1,
                x[1]^2 + x[2]^2 + x[3]^2 - p[1] * p[4] - p[2],
            ], x, p
        ),
        # Rational in x and p (`is_rat_ops`)
        System(
            [
                (p[1] * x[1] + p[2]) / (x[2] + p[3] + 2) - x[3],
                (x[1]^2 + p[4]) / (x[3] + p[1] + 3) - x[2],
                x[1] + x[2] + x[3] - p[2] * p[3],
            ], x, p
        ),
    )
    for sys in systems
        F = InterpretedSystem(sys)
        p0 = randn(rng, ComplexF64, 4) .+ 2.0
        p1 = randn(rng, ComplexF64, 4) .+ 2.0
        H = ParameterHomotopy(F, p0, p1; path = :arc, bend = 0.375)
        W = HC.HCCore.BatchWorkspace(H)
        HC.HCCore.init_batch_homotopy!(W, H)
        tape = ModelKit.arc_predictor_tape(F.cache, ModelKit.ComplexVec8)
        u_fast = zeros(ModelKit.ComplexVec8, 3)
        u_ref = zeros(ModelKit.ComplexVec8, 3)
        for (ca, cb, is_chord) in ((1.0, 0.0, false), (0.8, 0.2, true))
            HC.HCCore.set_batch_chord!(W, H, ca, cb, is_chord)
            @test W.arc_chord_ready
            for step in 1:2
                for w in 1:8
                    W.r_buf[w] = 0.05 + 0.9 * rand(rng)
                end
                HC.HCCore._pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights, true)
                HC.HCCore._pack_arc_params_into!(W.p_arc, 0, W, ca, cb)
                HC.HCCore._pack_arc_p1_from_r!(W, ca, cb)
                for i in 1:3
                    v0 = ModelKit.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8))
                    v1 = ModelKit.ComplexVec8(ntuple(_ -> 0.1 * randn(rng), 8), ntuple(_ -> 0.1 * randn(rng), 8))
                    v2 = ModelKit.ComplexVec8(ntuple(_ -> 0.01 * randn(rng), 8), ntuple(_ -> 0.01 * randn(rng), 8))
                    W.tx1.data[1, i] = v0
                    W.tx2.data[1, i] = v0; W.tx2.data[2, i] = v1
                    W.tx3.data[1, i] = v0; W.tx3.data[2, i] = v1; W.tx3.data[3, i] = v2
                end
                tag = (objectid(W), W.slope_gen)
                for (K, tx) in ((1, W.tx1), (2, W.tx2), (3, W.tx3))
                    ModelKit.taylor!(u_ref, Val(K), F, tx, W.tp_arc, K > 1, true)
                    ModelKit.execute_arc_predictor_fast!(
                        u_fast, Val(K), tape, tx, W.p_arc, W.p_arc_quad, tag, K > 1
                    )
                    for i in 1:3, w in 1:8
                        a = ModelKit.lane(u_ref[i], w)
                        b = ModelKit.lane(u_fast[i], w)
                        @test isapprox(b, a; rtol = 1.0e-12, atol = 1.0e-12)
                    end
                end
            end
        end
    end
end
