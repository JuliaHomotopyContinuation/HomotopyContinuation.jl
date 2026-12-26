@testset "ModelKit SIMD tapes" begin
    @var x[1:4] p[1:4]
    shared = p[1] * x[1] + p[2] * x[2]
    tail = p[3] * x[3] - p[4] * x[4]
    poly = System([shared + tail, shared * x[4] + tail, (x[2] + p[3])^5 - shared,
        2x[1] * x[3] * x[4] + x[2]^3 - tail], x, p)
    d = x .- circshift(x, -1) .+ p
    rat = System([sum(p ./ d) - 1, x[1] / d[1] - x[2] / d[2] + 1 / d[1]^2,
        x[2] / d[2] - x[3] / d[3], 1 / d[3]^2 + 1 / d[4]^2], x, p)

    # Pack the same eight paths in groups of N. Each path has distinct data.
    function packed_outputs(F, X, P, slope, ::Val{N}) where {N}
        V = ModelKit.ComplexVec{N}
        t = @inferred ModelKit.tapes(F.cache, Vector{V})
        pred = @inferred ModelKit._predictor_tape(F.cache, V)
        @test t === ModelKit.tapes(F.cache, Vector{V})
        @test pred === ModelKit._predictor_tape(F.cache, V)
        @test size(pred.tape, 1) == 4 && eltype(pred.tape) === V
        @test eltype(t.jac.tape) === V
        @test t.eval.sequence.is_poly_ops || t.jac.fused !== nothing
        @test t.taylor === nothing
        # Rows 1:20 hold values and Jacobians. Rows 21:32 and 33:44 hold
        # the three predictor coefficients for straight and curved paths.
        out = zeros(ComplexF64, 44, 8)
        u = zeros(V, 4)
        J = ones(V, 4, 4)
        for offset in 0:N:7
            pack(A, i, j) = ModelKit._pack_cvec(ntuple(w -> A[i, j, offset+w], Val(N)))
            tx = [pack(X, i, j) for i in 1:3, j in 1:4]
            tp = [pack(P, i, j) for i in 1:4, j in 1:4]
            pr = t.jac.sequence.parameters_range
            if t.jac.fused === nothing
                ModelKit.execute!(u, J, t.jac, tx[1, :], tp[1, :])
            else
                t.jac.tape[pr] = tp[1, :]
                ModelKit.execute_preloaded_p!(u, J, t.jac, tx[1, :])
            end
            for w in 1:N
                out[1:20, offset+w] = ModelKit.lane.(vcat(u, vec(J)), w)
            end
            for k in 1:3
                ModelKit.execute_linear_predictor_fast!(u, Val(k), pred, TaylorVector{k}(tx),
                    t.jac.tape, slope, (UInt(7), 1), k > 1, first(pr) - 1)
                for w in 1:N
                    out[17+4k:20+4k, offset+w] = ModelKit.lane.(u, w)
                end
            end
            if t.eval.sequence.is_poly_ops
                for k in 1:3
                    ModelKit._arc_predict!(u, t, Val(k), TaylorVector{k}(tx), TaylorVector{4}(tp))
                    for w in 1:N
                        out[29+4k:32+4k, offset+w] = ModelKit.lane.(u, w)
                    end
                end
            end
        end
        out
    end

    rng = Random.Xoshiro(883)
    X = randn(rng, ComplexF64, 3, 4, 8)
    P = randn(rng, ComplexF64, 4, 4, 8)
    slope = randn(rng, ComplexF64, 4)
    for system in (poly, rat)
        F = InterpretedSystem(system)
        C = F.cache
        @test C.simd2 === C.simd4 === C.simd8 === nothing
        @test C.predictor2 === C.predictor4 === C.predictor === nothing
        @test isnothing(C.predictor_plan)
        out = packed_outputs(F, X, P, slope, Val(2))
        plan = C.predictor_plan
        @test plan isa ModelKit._PredictorPlan
        @test C.simd4 === C.simd8 === C.predictor4 === C.predictor === nothing
        # The compiler can fuse muladd differently for each width.
        out4 = packed_outputs(F, X, P, slope, Val(4))
        @test all(isapprox.(out, out4; atol = 2e-14, rtol = 2e-14))
        @test C.simd8 === C.predictor === nothing
        out8 = packed_outputs(F, X, P, slope, Val(8))
        @test all(isapprox.(out, out8; atol = 2e-14, rtol = 2e-14))
        @test C.predictor === ModelKit._predictor_tape(C)
        @test isempty(C.other)
        @test C.predictor_plan === plan
        for (t, other) in ((C.predictor2, C.predictor4), (C.predictor4, C.predictor))
            @test t.lin_k2 === other.lin_k2 === plan.k2
            @test t.tape !== other.tape
            @test t.dirty_high !== other.dirty_high
            @test t.slope_tag !== other.slope_tag
        end
        full = ModelKit.taylor_tape(C.simd2)
        @test full !== C.predictor2 && full.lin_k2 !== plan.k2
        @test size(full.tape, 1) == ModelKit.TAYLOR_MAX_ORDER + 1
        worker = HomotopyContinuation.worker_system(F)
        fresh = ModelKit._predictor_tape(worker.cache, ModelKit.ComplexVec4)
        @test fresh.tape !== C.predictor4.tape
        @test fresh.slope_tag !== C.predictor4.slope_tag
        # Compare each lane with a scalar evaluation on the original system.
        u, J = zeros(ComplexF64, 4), zeros(ComplexF64, 4, 4)
        for i in 1:8
            evaluate_and_jacobian!(u, J, F, X[1, :, i], P[1, :, i])
            @test out[1:20, i] ≈ vcat(u, vec(J)) rtol = 1e-12
            tp = TaylorVector{2}(vcat(permutedims(P[1, :, i]), permutedims(slope)))
            for k in 1:3
                taylor!(u, Val(k), F, TaylorVector{k}(X[:, :, i]), tp)
                @test out[17+4k:20+4k, i] ≈ u rtol = 1e-12
                if system === poly
                    taylor!(u, Val(k), F, TaylorVector{k}(X[:, :, i]), TaylorVector{4}(P[:, :, i]))
                    @test out[29+4k:32+4k, i] ≈ u rtol = 1e-12
                end
            end
        end
    end
end

@testset "The packed linear predictor preserves scalar rounding" begin
    MK = ModelKit
    @var z[1:12] c[1:12]
    F = InterpretedSystem(System([sum(z .* c), sum(z[1:5] .* c[1:5]) -
        sum(z[6:12] .* c[6:12]), z[1]^3 + c[2] * z[3] * c[4] * z[5]], z, c))
    rng = Random.Xoshiro(779)
    X = randn(rng, ComplexF64, 3, 12, 8)
    P = randn(rng, ComplexF64, 12, 8)
    slope = randn(rng, ComplexF64, 12)
    for w in (2, 4, 8)
        V = MK.ComplexVec{w}
        pred = MK._predictor_tape(F.cache, V)
        packed = [MK._pack_cvec(ntuple(j -> X[k, i, j], w)) for k in 1:3, i in 1:12]
        p0 = [MK._pack_cvec(ntuple(j -> P[i, j], w)) for i in 1:12]
        out = ntuple(_ -> zeros(V, 3), 3)
        for k in 1:3
            MK.execute_linear_predictor_fast!(out[k], Val(k), pred, TaylorVector{k}(packed),
                p0, slope, (UInt(779), 1), k > 1)
        end
        ref = zeros(ComplexF64, 3)
        for j in 1:w
            tp = TaylorVector{2}(permutedims(hcat(P[:, j], slope)))
            for k in 1:3
                MK.taylor!(ref, Val(k), F, TaylorVector{k}(X[:, :, j]), tp; incremental = k > 1)
                @test isequal(ref, MK.lane.(out[k], j))
            end
        end
    end
end
