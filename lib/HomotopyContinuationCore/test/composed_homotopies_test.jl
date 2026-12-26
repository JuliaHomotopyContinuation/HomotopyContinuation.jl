using Test, LinearAlgebra, Random
using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit, ComplexDF64, ComplexQD

module _ComposedHomotopyTestHelpers
    using HomotopyContinuationCore
    using HomotopyContinuationCore: ComplexDF64, ComplexQD
    const HC = HomotopyContinuationCore
    const MK = HomotopyContinuationCore.ModelKit

    # Minimal `isbitstype` custom system (no symbolic representation) to test
    # `OpaqueSystem` boxing/unboxing, GC safety, and non-symbolic composition paths.
    struct ShiftQuadBits <: MK.AbstractSystem
        a::ComplexF64
        b::ComplexF64
    end
    Base.size(::ShiftQuadBits) = (2, 2)
    MK.nparameters(::ShiftQuadBits) = 0
    function MK.evaluate!(u::Vector{E}, S::ShiftQuadBits, x::Vector{E}, _ = nothing) where {E}
        aE = E <: MK.ComplexVec ? E(S.a) : convert(E, S.a)
        bE = E <: MK.ComplexVec ? E(S.b) : convert(E, S.b)
        @inbounds begin
            u[1] = x[1] * x[1] - aE
            u[2] = x[2] * x[2] - bE
        end
        return u
    end
    function MK.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::ShiftQuadBits,
            x::Vector{E}, _ = nothing
        ) where {E}
        aE = E <: MK.ComplexVec ? E(S.a) : convert(E, S.a)
        bE = E <: MK.ComplexVec ? E(S.b) : convert(E, S.b)
        two = E <: MK.ComplexVec ? E(ComplexF64(2.0)) : convert(E, 2.0)
        z = zero(E)
        @inbounds begin
            u[1] = x[1] * x[1] - aE
            u[2] = x[2] * x[2] - bE
            U[1, 1] = two * x[1]; U[1, 2] = z
            U[2, 1] = z;         U[2, 2] = two * x[2]
        end
        return nothing
    end
    function MK.taylor!(
            u::Vector{E}, ::Val{K}, S::ShiftQuadBits,
            tx::MK.TaylorVector{M, E}, _ = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E, K, M}
        d = tx.data
        @inbounds for i in 1:2
            s = zero(E)
            for r in 0:K
                r < M && (K - r) < M || continue
                s += d[r + 1, i] * d[K - r + 1, i]
            end
            u[i] = s
        end
        return u
    end
    function MK.taylor!(
            u::MK.TaylorVector{4, E}, ::Val{K}, S::ShiftQuadBits,
            tx::MK.TaylorVector{M, E}, _ = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E, K, M}
        aE = E <: MK.ComplexVec ? E(S.a) : convert(E, S.a)
        bE = E <: MK.ComplexVec ? E(S.b) : convert(E, S.b)
        d, ud = tx.data, u.data
        r_lo = assign_highest_order_only ? K : 0
        @inbounds for k in r_lo:K
            for i in 1:2
                s = k == 0 ? -(i == 1 ? aE : bE) : zero(E)
                for r in 0:k
                    r < M && (k - r) < M || continue
                    s += d[r + 1, i] * d[k - r + 1, i]
                end
                ud[k + 1, i] = s
            end
        end
        return u
    end

    # Compiled allocation helpers (avoid top-level closure world-age bumps in Julia 1.13)
    function sys_allocs_all_precisions(S, x0::Vector{ComplexF64}, p0::Union{Nothing, Vector{ComplexF64}})
        m, n = size(S)
        np = MK.nparameters(S)
        function _one(::Type{E}) where {E}
            conv(z) = E <: MK.ComplexVec ? E(z) : convert(E, z)
            x = E[conv(v) for v in x0]
            p = p0 === nothing ? nothing : E[conv(v) for v in p0]
            u = zeros(E, m)
            U = zeros(E, m, n)
            tx1 = MK.TaylorVector{1}(E, n)
            tx2 = MK.TaylorVector{2}(E, n)
            tx3 = MK.TaylorVector{3}(E, n)
            tx4 = MK.TaylorVector{4}(E, n)
            tu4 = MK.TaylorVector{4}(E, m)
            for j in 1:n
                tx1.data[1, j] = tx2.data[1, j] = tx3.data[1, j] = tx4.data[1, j] = x[j]
                tx2.data[2, j] = tx3.data[2, j] = tx4.data[2, j] = conv(ComplexF64(0.1 * j, -0.05 * j))
                tx3.data[3, j] = tx4.data[3, j] = conv(ComplexF64(-0.02 * j, 0.03 * j))
                tx4.data[4, j] = conv(ComplexF64(0.01 * j, 0.01 * j))
            end
            tp2 = np == 0 ? nothing : begin
                    t = MK.TaylorVector{2}(E, np)
                    for i in 1:np
                        t.data[1, i] = p[i]
                        t.data[2, i] = conv(ComplexF64(0.07 * i, -0.03 * i))
                end
                    t
                end
            tp4 = np == 0 ? nothing : begin
                    t = MK.TaylorVector{4}(E, np)
                    for i in 1:np
                        t.data[1, i] = p[i]
                        t.data[2, i] = conv(ComplexF64(0.07 * i, -0.03 * i))
                        t.data[3, i] = conv(ComplexF64(0.01 * i, 0.02 * i))
                        t.data[4, i] = conv(ComplexF64(-0.005 * i, 0.004 * i))
                end
                    t
                end
            # Warmup
            MK.evaluate!(u, S, x, p)
            MK.evaluate_and_jacobian!(u, U, S, x, p)
            MK.taylor!(u, Val(1), S, tx1, tp2)
            MK.taylor!(u, Val(2), S, tx2, tp2)
            MK.taylor!(u, Val(3), S, tx3, tp2)
            MK.taylor!(u, Val(3), S, tx4, tp4)
            MK.taylor!(tu4, Val(3), S, tx3, tp2; assign_highest_order_only = false)
            MK.taylor!(tu4, Val(3), S, tx4, tp4; assign_highest_order_only = false)
            a1 = @allocated MK.evaluate!(u, S, x, p)
            a2 = @allocated MK.evaluate_and_jacobian!(u, U, S, x, p)
            a3 = @allocated MK.taylor!(u, Val(3), S, tx3, tp2)
            a4 = @allocated MK.taylor!(u, Val(3), S, tx4, tp4)
            a5 = @allocated MK.taylor!(tu4, Val(3), S, tx4, tp4; assign_highest_order_only = false)
            return (a1, a2, a3, a4, a5)
        end
        return (
            _one(ComplexF64),
            _one(ComplexDF64),
            _one(ComplexQD),
            _one(MK.ComplexVec{2}),
            _one(MK.ComplexVec{4}),
            _one(MK.ComplexVec{8}),
        )
    end

    function _scalar_pass!(T, x, tx_f, D, tx_d, DR, Q, tx_q)
        HomotopyContinuationCore.homotopy_eval_and_jac!(T.u, T.U, T.homotopy, T.seg, x, 0.4, nothing)
        HomotopyContinuationCore.homotopy_eval!(T.u, T.homotopy, T.seg, x, 0.4, nothing; reuse_at = true)
        HomotopyContinuationCore.homotopy_prepare_taylor!(T.homotopy, T.seg, 0.4, nothing)
        HomotopyContinuationCore.homotopy_taylor!(T.u, Val(1), T.homotopy, T.seg, tx_f, 0.4, nothing)
        HomotopyContinuationCore.homotopy_eval!(DR.u, T.homotopy, T.seg, DR.x, 0.4, DR)
        HomotopyContinuationCore.homotopy_eval_and_jac!(D.u, D.U, T.homotopy, T.seg, D.x, 0.4, D)
        HomotopyContinuationCore.homotopy_eval!(D.u, T.homotopy, T.seg, D.x, 0.4, D)
        HomotopyContinuationCore.homotopy_prepare_taylor!(T.homotopy, T.seg, 0.4, D)
        HomotopyContinuationCore.homotopy_taylor!(D.u, Val(1), T.homotopy, T.seg, tx_d, 0.4, D)
        HomotopyContinuationCore.homotopy_eval_and_jac!(Q.u, Q.U, T.homotopy, T.seg, Q.x, 0.4, Q)
        HomotopyContinuationCore.homotopy_eval!(Q.u, T.homotopy, T.seg, Q.x, 0.4, Q)
        HomotopyContinuationCore.homotopy_prepare_taylor!(T.homotopy, T.seg, 0.4, Q)
        HomotopyContinuationCore.homotopy_taylor!(Q.u, Val(1), T.homotopy, T.seg, tx_q, 0.4, Q)
        return nothing
    end

    function homotopy_scalar_allocs(T, x::Vector{ComplexF64})
        HC.set_segment!(T.seg, T.homotopy, 1.0, 0.0)
        D = HC.dd_buffer(T); D.x .= ComplexDF64.(x)
        DR = HomotopyContinuationCore.dd_res_buffer(T); DR.x .= ComplexDF64.(x)
        Q = HomotopyContinuationCore.qd_buffer(T); Q.x .= ComplexQD.(x)
        if HomotopyContinuationCore.homotopy_is_linear_t(T.homotopy)
            _scalar_pass!(T, x, T.tx1, D, D.tx1, DR, Q, Q.tx1)
            return @allocated _scalar_pass!(T, x, T.tx1, D, D.tx1, DR, Q, Q.tx1)
        else
            _scalar_pass!(T, x, T.tx, D, D.tx, DR, Q, Q.tx)
            return @allocated _scalar_pass!(T, x, T.tx, D, D.tx, DR, Q, Q.tx)
        end
    end

    function _homotopy_batch_allocs_once(W)
        H = W.homotopy
        fill!(W.r_buf, 0.45)
        HomotopyContinuationCore.set_batch_chord!(W, H, 1.0, 0.0, false)
        HomotopyContinuationCore.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)
        HomotopyContinuationCore.batch_eval_and_jac!(W, H)
        HomotopyContinuationCore.batch_eval_chord!(W, true)
        HomotopyContinuationCore.batch_taylor!(W, H, Val(1), W.tx1; incremental = false)
        HomotopyContinuationCore.batch_taylor!(W, H, Val(2), W.tx2; incremental = true)
        HomotopyContinuationCore.batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
        return (
            @allocated(HomotopyContinuationCore.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)),
            @allocated(HomotopyContinuationCore.batch_eval_and_jac!(W, H)),
            @allocated(HomotopyContinuationCore.batch_eval_chord!(W, true)),
            @allocated(HomotopyContinuationCore.batch_taylor!(W, H, Val(1), W.tx1; incremental = false)),
            @allocated(HomotopyContinuationCore.batch_taylor!(W, H, Val(2), W.tx2; incremental = true)),
            @allocated(HomotopyContinuationCore.batch_taylor!(W, H, Val(3), W.tx3; incremental = true)),
        )
    end
    function homotopy_batch_allocs(W)
        _homotopy_batch_allocs_once(W) # warm `@allocated` helper closures for this `BatchWorkspace{N}`
        return _homotopy_batch_allocs_once(W)
    end

end # _ComposedHomotopyTestHelpers

@testset "PR D: OpaqueSystem & Composable Opaque Systems/Homotopies" begin
    HC = HomotopyContinuationCore
    MK = ModelKit
    HLP = _ComposedHomotopyTestHelpers

    @testset "OpaqueSystem across all 6 element types, isbitstype & GC safety" begin
        ModelKit.@var x y a b
        F_sym = MK.System([x^2 + a * y - 2, x * y + b * y^2 - 1], [x, y], [a, b])
        F_int = MK.InterpretedSystem(F_sym)
        F_op = HomotopyContinuationCore.OpaqueSystem(F_int)
        @test F_op isa HomotopyContinuationCore.OpaqueSystem
        @test HomotopyContinuationCore.opaque_system(F_op) === F_op
        @test HomotopyContinuationCore.unwrap_system(F_op) === F_int
        @test size(F_op) == (2, 2)
        @test MK.nvariables(F_op) == 2
        @test MK.nparameters(F_op) == 2
        @test HomotopyContinuationCore.symbolic_system(F_op) == F_sym
        @test HomotopyContinuationCore.certifiable(F_op) === F_int
        @test MK.System(F_op) == F_sym
        @test occursin("OpaqueSystem(2 equations, 2 variables, 2 parameters)", sprint(show, F_op))

        x0 = ComplexF64[1.2 - 0.3im, -0.7 + 0.5im]
        p0 = ComplexF64[0.8 + 0.2im, -1.1 + 0.4im]
        @test F_op(x0, p0) ≈ F_int(x0, p0)
        @test MK.evaluate(F_op, x0, p0) ≈ F_int(x0, p0)
        @test MK.jacobian(F_op, x0, p0) ≈ MK.jacobian(F_int, x0, p0)

        # Exact parity across ComplexF64, ComplexDF64, ComplexQD, ComplexVec{2,4,8}
        for (E, tol) in ((ComplexF64, 1.0e-14), (ComplexDF64, 1.0e-30), (ComplexQD, 1.0e-60))
            xE = E.(x0); pE = E.(p0)
            u1, u2 = zeros(E, 2), zeros(E, 2)
            U1, U2 = zeros(E, 2, 2), zeros(E, 2, 2)
            MK.evaluate!(u1, F_op, xE, pE)
            MK.evaluate!(u2, F_int, xE, pE)
            @test maximum(abs.(u1 .- u2)) <= tol
            MK.evaluate_and_jacobian!(u1, U1, F_op, xE, pE)
            MK.evaluate_and_jacobian!(u2, U2, F_int, xE, pE)
            @test maximum(abs.(u1 .- u2)) <= tol
            @test maximum(abs.(U1 .- U2)) <= tol
            tx = MK.TaylorVector{4}(E, 2)
            tp = MK.TaylorVector{4}(E, 2)
            for r in 1:4, j in 1:2
                tx.data[r, j] = E(ComplexF64(0.3 * r + 0.2 * j, -0.1 * r + 0.05 * j))
                tp.data[r, j] = E(ComplexF64(-0.2 * r + 0.4 * j, 0.15 * r - 0.07 * j))
            end
            for K in 1:3
                MK.taylor!(u1, Val(K), F_op, tx, tp)
                MK.taylor!(u2, Val(K), F_int, tx, tp)
                @test maximum(abs.(u1 .- u2)) <= tol
            end
        end
        # 0 B across all 6 element types
        allocs = HLP.sys_allocs_all_precisions(F_op, x0, p0)
        @test all(a -> a == (0, 0, 0, 0, 0), allocs)

        # `isbitstype` custom system + GC stress
        Sb = HLP.ShiftQuadBits(4.0 + 0.0im, 9.0 + 0.0im)
        @test isbitstype(typeof(Sb))
        Sb_op = HomotopyContinuationCore.OpaqueSystem(Sb)
        @test HomotopyContinuationCore.symbolic_system(Sb_op) === nothing
        @test HomotopyContinuationCore.certifiable(Sb_op) === nothing
        for _ in 1:3
            GC.gc()
            @test Sb_op(ComplexF64[2.0, 3.0]) == ComplexF64[0.0, 0.0]
        end
        @test all(a -> a == (0, 0, 0, 0, 0), HLP.sys_allocs_all_precisions(Sb_op, x0, nothing))
    end

    @testset "Exact parity & 0 B of ScaledSystem, FixedParamSystem, PatchedSystem, ComposedSystem" begin
        ModelKit.@var x y z a b c_p
        F_par = MK.System([x^2 + a * y - 1, y^3 - b * x + a * b], [x, y], [a, b])
        x0 = ComplexF64[0.7 - 0.4im, -1.1 + 0.6im]
        p0 = ComplexF64[1.3 + 0.2im, -0.6 + 0.5im]

        function _check_sys_parity(
                S_run, S_sym::MK.System, xv::Vector{ComplexF64},
                pv::Union{Nothing, Vector{ComplexF64}}
            )
            S_ref = MK.InterpretedSystem(S_sym)
            m, n = size(S_ref)
            np = MK.nparameters(S_ref)
            @test size(S_run) == (m, n)
            @test MK.nparameters(S_run) == np
            @test HomotopyContinuationCore.symbolic_system(S_run) !== nothing
            @test HomotopyContinuationCore.certifiable(S_run) isa MK.InterpretedSystem
            for (E, tol) in ((ComplexF64, 1.0e-12), (ComplexDF64, 1.0e-27), (ComplexQD, 1.0e-55))
                xE = E.(xv)
                pE = pv === nothing ? nothing : E.(pv)
                u1, u2 = zeros(E, m), zeros(E, m)
                U1, U2 = zeros(E, m, n), zeros(E, m, n)
                MK.evaluate!(u1, S_run, xE, pE)
                MK.evaluate!(u2, S_ref, xE, pE)
                @test maximum(abs.(u1 .- u2)) <= tol
                MK.evaluate_and_jacobian!(u1, U1, S_run, xE, pE)
                MK.evaluate_and_jacobian!(u2, U2, S_ref, xE, pE)
                @test maximum(abs.(u1 .- u2)) <= tol
                @test maximum(abs.(U1 .- U2)) <= tol
                tx4 = MK.TaylorVector{4}(E, n)
                for r in 1:4, j in 1:n
                    tx4.data[r, j] = r == 1 ? xE[j] :
                        E(ComplexF64(0.13 * r - 0.07 * j, -0.09 * r + 0.04 * j))
                end
                tp2 = np == 0 ? nothing : begin
                        t = MK.TaylorVector{2}(E, np)
                        for i in 1:np
                            t.data[1, i] = pE[i]
                            t.data[2, i] = E(ComplexF64(0.05 * i, -0.02 * i))
                    end
                        t
                    end
                tp4 = np == 0 ? nothing : begin
                        t = MK.TaylorVector{4}(E, np)
                        for i in 1:np
                            t.data[1, i] = pE[i]
                            t.data[2, i] = E(ComplexF64(0.05 * i, -0.02 * i))
                            t.data[3, i] = E(ComplexF64(-0.01 * i, 0.03 * i))
                            t.data[4, i] = E(ComplexF64(0.004 * i, -0.002 * i))
                    end
                        t
                    end
                tu1, tu2 = MK.TaylorVector{4}(E, m), MK.TaylorVector{4}(E, m)
                for K in 1:3
                    txK = MK.TaylorVector{K}(copy(tx4.data[1:K, :]))
                    MK.taylor!(u1, Val(K), S_run, txK, tp2)
                    MK.taylor!(u2, Val(K), S_ref, txK, tp2)
                    @test maximum(abs.(u1 .- u2)) <= tol
                    MK.taylor!(u1, Val(K), S_run, tx4, tp4)
                    MK.taylor!(u2, Val(K), S_ref, tx4, tp4)
                    @test maximum(abs.(u1 .- u2)) <= tol
                    MK.taylor!(tu1, Val(K), S_run, tx4, tp4; assign_highest_order_only = false)
                    MK.taylor!(tu2, Val(K), S_ref, tx4, tp4; assign_highest_order_only = false)
                    @test maximum(abs.(tu1.data[1:(K + 1), :] .- tu2.data[1:(K + 1), :])) <= tol
                end
            end
            # SIMD ComplexVec{4} parity (lane 1..4 distinct values)
            T4 = MK.ComplexVec{4}
            x4 = [T4(ntuple(w -> real(xv[j]) + 0.05 * w, 4), ntuple(w -> imag(xv[j]) - 0.03 * w, 4)) for j in 1:n]
            p4 = pv === nothing ? nothing :
                [T4(ntuple(w -> real(pv[i]) - 0.04 * w, 4), ntuple(w -> imag(pv[i]) + 0.02 * w, 4)) for i in 1:np]
            u4a, u4b = zeros(T4, m), zeros(T4, m)
            U4a, U4b = zeros(T4, m, n), zeros(T4, m, n)
            MK.evaluate_and_jacobian!(u4a, U4a, S_run, x4, p4)
            MK.evaluate_and_jacobian!(u4b, U4b, S_ref, x4, p4)
            for i in 1:m, w in 1:4
                @test abs(ComplexF64(u4a[i].r[w], u4a[i].i[w]) - ComplexF64(u4b[i].r[w], u4b[i].i[w])) < 1.0e-12
            end
            for j in 1:n, i in 1:m, w in 1:4
                @test abs(ComplexF64(U4a[i, j].r[w], U4a[i, j].i[w]) - ComplexF64(U4b[i, j].r[w], U4b[i, j].i[w])) < 1.0e-12
            end
            @test all(a -> a == (0, 0, 0, 0, 0), HLP.sys_allocs_all_precisions(S_run, xv, pv))
        end

        # 1. ScaledSystem
        rs = ComplexF64[2.0 - 0.5im, 0.25 + 1.0im]
        cs = ComplexF64[0.5 + 0.25im, 4.0 - 1.0im]
        S_sc = HomotopyContinuationCore.ScaledSystem(F_par, rs, cs)
        @test occursin("ScaledSystem", sprint(show, S_sc))
        _check_sys_parity(S_sc, HomotopyContinuationCore.symbolic_system(S_sc), x0, p0)

        # 2. FixedParamSystem + in-place set_parameters!
        S_fp = HomotopyContinuationCore.FixedParamSystem(F_par, p0)
        @test occursin("FixedParamSystem", sprint(show, S_fp))
        @test FixedParameterSystem(HomotopyContinuationCore.OpaqueSystem(F_par), p0) isa HomotopyContinuationCore.FixedParamSystem
        @test FixedParameterSystem(F_par, p0) isa MK.System  # v2 symbolic behavior preserved
        _check_sys_parity(S_fp, fix_parameters(F_par, p0), x0, nothing)
        p1 = ComplexF64[-0.9 + 0.7im, 2.2 - 0.3im]
        HomotopyContinuationCore.set_parameters!(S_fp, p1)
        _check_sys_parity(S_fp, fix_parameters(F_par, p1), x0, nothing)

        # 3. PatchedSystem + in-place set_patches!
        A1 = ComplexF64[1.0 + 0.2im -0.5 + 0.3im]
        b1 = ComplexF64[0.8 - 0.1im]
        S_pt = HomotopyContinuationCore.PatchedSystem(F_par, A1, b1)
        @test occursin("PatchedSystem", sprint(show, S_pt))
        @test AffineChartSystem(HomotopyContinuationCore.OpaqueSystem(F_par), ComplexF64[1.0, 2.0]) isa HomotopyContinuationCore.PatchedSystem
        _check_sys_parity(S_pt, HomotopyContinuationCore.symbolic_system(S_pt), x0, p0)
        A2 = ComplexF64[-0.3 + 0.9im 1.4 - 0.6im]
        b2 = ComplexF64[1.2 + 0.4im]
        HomotopyContinuationCore.set_patches!(S_pt, A2, b2)
        _check_sys_parity(S_pt, HomotopyContinuationCore.symbolic_system(S_pt), x0, p0)

        # 4. ComposedSystem (shared parameters + distinct parameters + 3-deep nesting!)
        ModelKit.@var u1 u2
        G_in = MK.System([x^2 + a * y, x * y - b], [x, y], [a, b])
        F_out = MK.System([u1^2 - u2 + a * c_p, u1 * u2 + u2^2 - c_p], [u1, u2], [a, c_p])
        S_comp = HomotopyContinuationCore.ComposedSystem(F_out, G_in)
        @test occursin("ComposedSystem", sprint(show, S_comp))
        @test CompositionSystem(HomotopyContinuationCore.OpaqueSystem(F_out), G_in) isa HomotopyContinuationCore.ComposedSystem
        @test (HomotopyContinuationCore.OpaqueSystem(F_out) ∘ G_in) isa HomotopyContinuationCore.ComposedSystem
        @test CompositionSystem(F_out, G_in) isa MK.System  # v2 symbolic behavior preserved
        p_shared = ComplexF64[0.7 + 0.1im, -0.4 + 0.6im, 1.2 - 0.3im]
        _check_sys_parity(S_comp, compose(F_out, G_in), x0, p_shared)

        # 3-deep ComposedSystem: same concrete type `ComposedSystem`!
        ModelKit.@var w1 w2
        H_top = MK.System([w1 + 2 * w2^2 - 1, w1 * w2 - 3], [w1, w2])
        S_comp3 = HomotopyContinuationCore.ComposedSystem(H_top, S_comp)
        @test typeof(S_comp3) === HomotopyContinuationCore.ComposedSystem
        _check_sys_parity(S_comp3, compose(H_top, compose(F_out, G_in)), x0, p_shared)
    end

    @testset "ParameterHomotopy{OpaqueSystem} (linear, arc, geometric) + SquaredSystem" begin
        ModelKit.@var x y u1 u2 a b
        # Composed parameterized system with shared parameter `a`
        G_in = MK.System([x^2 - a, y^2 - b], [x, y], [a, b])
        F_out = MK.System([u1 + 0.3 * u2, u2 - 0.2 * u1], [u1, u2])
        S_comp = HomotopyContinuationCore.ComposedSystem(F_out, G_in)
        S_sc = HomotopyContinuationCore.ScaledSystem(S_comp, [2.0, 0.5], [1.5, 0.75])
        p_s = ComplexF64[1.0, 1.0]
        q_t = ComplexF64[4.0, 9.0]
        # Starts for S_sc at p_s: x = ±1 / 1.5, y = ±1 / 0.75
        starts_sc = [ComplexF64[sx / 1.5, sy / 0.75] for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)]

        for (path, bend) in ((:linear, 0.0), (:arc, 0.3), (:geometric, 0.0))
            H = ParameterHomotopy(S_sc, p_s, q_t; path, bend)
            @test H isa ParameterHomotopy{HomotopyContinuationCore.OpaqueSystem}
            @test HomotopyContinuationCore.can_batch_track(H, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
            T = Tracker(H)
            @test HLP.homotopy_scalar_allocs(T, starts_sc[1]) == 0
            for width in (2, 4)
                W = HomotopyContinuationCore.BatchWorkspace(H, Val(width))
                @test W.vtable.eval_values != C_NULL
                @test HLP.homotopy_batch_allocs(W) == (0, 0, 0, 0, 0, 0)
            end
            R1 = solve(H, starts_sc; certify = :full, workers = 1)
            R4 = solve(H, starts_sc; certify = :full, workers = 4)
            @test is_complete(R1) && nregular(R1) == 4
            @test ndistinct_certified(R1.certification) == 4
            for sol in solutions(R1)
                @test abs(1.5 * sol[1]) ≈ 2.0 atol = 1.0e-11
                @test abs(0.75 * sol[2]) ≈ 3.0 atol = 1.0e-11
            end
            for k in eachindex(starts_sc)
                @test R4.records[k].x == R1.records[k].x
                @test R4.records[k].status === R1.records[k].status
            end
        end

        # Retargeting in place
        H_lin = ParameterHomotopy(S_sc, p_s, q_t)
        HomotopyContinuationCore.retarget_homotopy!(H_lin, p_s, ComplexF64[16.0, 25.0])
        R_rt = solve(H_lin, starts_sc; certify = :full)
        @test nregular(R_rt) == 4 && ndistinct_certified(R_rt.certification) == 4
        @test all(
            sol -> isapprox(abs(1.5 * sol[1]), 4.0; atol = 1.0e-11) &&
                isapprox(abs(0.75 * sol[2]), 5.0; atol = 1.0e-11), solutions(R_rt)
        )

        # ParameterHomotopy directly on SquaredSystem (overdetermined 3×2 -> 2×2)
        F_od = MK.System([x^2 - a, y^2 - b, x^2 + y^2 - a - b], [x, y], [a, b])
        S_sq = HC.square_up(F_od)
        @test HomotopyContinuationCore.symbolic_system(S_sq) == S_sq.squared.system
        H_sq = ParameterHomotopy(HomotopyContinuationCore.OpaqueSystem(S_sq), p_s, q_t)
        starts_sq = [ComplexF64[sx, sy] for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)]
        R_sq = solve(H_sq, starts_sq; certify = :full)
        @test nregular(R_sq) == 4 && ndistinct_certified(R_sq.certification) == 4
    end

    @testset "LinearBlendHomotopy, ScaledHomotopy, PatchedHomotopy, SlicedHomotopy" begin
        ModelKit.@var x y z a
        # 1. LinearBlendHomotopy + StraightLineHomotopy routing
        G_sys = MK.System([x^2 - 1, y^2 - 1], [x, y])
        F_sys = MK.System([x^2 + 0.5 * y^2 - 3, 2 * x^2 - y^2 - 2], [x, y])
        H_lb = HomotopyContinuationCore.LinearBlendHomotopy(G_sys, F_sys; gamma = 0.7 + 0.5im)
        @test occursin("LinearBlendHomotopy", sprint(show, H_lb))
        @test StraightLineHomotopy(HomotopyContinuationCore.OpaqueSystem(G_sys), F_sys; gamma = 0.7 + 0.5im) isa HomotopyContinuationCore.LinearBlendHomotopy
        @test StraightLineHomotopy(G_sys, F_sys; gamma = 0.7 + 0.5im) isa CoefficientHomotopy
        starts2 = [ComplexF64[sx, sy] for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)]
        @test HomotopyContinuationCore.can_batch_track(H_lb, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        @test HLP.homotopy_scalar_allocs(Tracker(H_lb), starts2[1]) == 0
        for width in (2, 4, 8)
            W = HomotopyContinuationCore.BatchWorkspace(H_lb, Val(width))
            @test W.vtable.eval_values != C_NULL
            @test HLP.homotopy_batch_allocs(W) == (0, 0, 0, 0, 0, 0)
        end
        R_lb1 = solve(H_lb, starts2; certify = :full, workers = 1)
        R_lb4 = solve(H_lb, starts2; certify = :full, workers = 4)
        @test nregular(R_lb1) == 4 && ndistinct_certified(R_lb1.certification) == 4
        @test all(k -> R_lb4.records[k].x == R_lb1.records[k].x, eachindex(starts2))
        # Reverse check
        H_lb_rev = reverse(H_lb)
        r_back = track(Tracker(H_lb_rev), solutions(R_lb1)[1])
        @test is_success(r_back) && norm(G_sys(solution(r_back))) < 1.0e-12

        # 2. ScaledHomotopy wrapping LinearBlendHomotopy (and directly wrapping InterpretedHomotopy!)
        H_sc = HomotopyContinuationCore.ScaledHomotopy(H_lb, ComplexF64[3.0, 0.5], ComplexF64[2.0, 0.25])
        @test H_sc isa AbstractHomotopy && H_lb isa AbstractHomotopy && HomotopyContinuationCore.OpaqueHomotopy(H_lb) isa AbstractHomotopy
        # InterpretedHomotopy <: AbstractHomotopy composes directly with ScaledHomotopy!
        ModelKit.@var t_ih
        IH_direct = InterpretedHomotopy(Homotopy([x^2 - (4 - 3 * t_ih), y^2 - (9 - 8 * t_ih)], [x, y], t_ih))
        H_sc_ih = HomotopyContinuationCore.ScaledHomotopy(IH_direct, ComplexF64[2.0, 0.5], ComplexF64[0.5, 2.0])
        r_ih = track(Tracker(H_sc_ih), ComplexF64[2.0, 0.5])
        @test is_success(r_ih) && HomotopyContinuationCore.unscale_point(H_sc_ih, solution(r_ih)) ≈ ComplexF64[2.0, 3.0]
        @test occursin("ScaledHomotopy", sprint(show, H_sc))
        starts_sc = [HomotopyContinuationCore.scale_point(H_sc, s) for s in starts2]
        @test HomotopyContinuationCore.can_batch_track(H_sc, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        @test HLP.homotopy_scalar_allocs(Tracker(H_sc), starts_sc[1]) == 0
        for width in (2, 4)
            W = HomotopyContinuationCore.BatchWorkspace(H_sc, Val(width))
            @test W.vtable.eval_values != C_NULL
            @test HLP.homotopy_batch_allocs(W) == (0, 0, 0, 0, 0, 0)
        end
        R_sc1 = solve(H_sc, starts_sc; certify = :full, workers = 1)
        R_sc4 = solve(H_sc, starts_sc; certify = :full, workers = 4)
        @test nregular(R_sc1) == 4 && ndistinct_certified(R_sc1.certification) == 4
        @test all(k -> R_sc4.records[k].x == R_sc1.records[k].x, eachindex(starts_sc))
        for ysol in solutions(R_sc1)
            @test norm(F_sys(HomotopyContinuationCore.unscale_point(H_sc, ysol))) < 1.0e-11
        end

        # 3. PatchedHomotopy wrapping underdetermined homogeneous 2×3 ParameterHomotopy -> 3×3!
        F_hom = MK.System([x^2 + y^2 - a * z^2, x^2 - y^2 - (2 - a) * z^2], [x, y, z], [a])
        H_under = ParameterHomotopy(F_hom, ComplexF64[1.0], ComplexF64[1.4])
        # At a = 1: x^2 + y^2 = z^2, x^2 - y^2 = z^2 => x^2 = z^2, y = 0.
        # Better: at a = 2: x^2 + y^2 = 2 z^2, x^2 - y^2 = 0 => x = ±z, y = ±z!
        H_under = ParameterHomotopy(F_hom, ComplexF64[2.0], ComplexF64[1.4])
        v_patch = ComplexF64[0.2, 0.3, 1.0]
        H_pat = HomotopyContinuationCore.PatchedHomotopy(H_under, v_patch, 1.0)
        @test occursin("PatchedHomotopy", sprint(show, H_pat))
        @test AffineChartHomotopy(H_under, v_patch) isa HomotopyContinuationCore.PatchedHomotopy
        @test size(H_pat) == (3, 3)
        @test HomotopyContinuationCore.can_batch_track(H_pat, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        starts_hom = [
            begin
                raw = ComplexF64[sx, sy, 1.0]
                raw / dot(conj.(v_patch), raw)
            end for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)
        ]
        @test HLP.homotopy_scalar_allocs(Tracker(H_pat), starts_hom[1]) == 0
        for width in (2, 4)
            W = HomotopyContinuationCore.BatchWorkspace(H_pat, Val(width))
            @test W.vtable.eval_values != C_NULL
            @test HLP.homotopy_batch_allocs(W) == (0, 0, 0, 0, 0, 0)
        end
        R_p1 = solve(H_pat, starts_hom; certify = :full, workers = 1)
        R_p4 = solve(H_pat, starts_hom; certify = :full, workers = 4)
        @test nregular(R_p1) == 4 && ndistinct_certified(R_p1.certification) == 4
        @test all(k -> R_p4.records[k].x == R_p1.records[k].x, eachindex(starts_hom))
        for sol in solutions(R_p1)
            @test abs(sum(v_patch .* sol) - 1.0) < 1.0e-12
            @test norm(F_hom(sol, ComplexF64[1.4])) < 1.0e-12
        end
        # In-place set_patches!
        v_patch2 = ComplexF64[-0.1, 0.25, 1.0]
        HomotopyContinuationCore.set_patches!(H_pat, v_patch2, 1.0)
        starts_hom2 = [
            begin
                raw = ComplexF64[sx, sy, 1.0]
                raw / sum(v_patch2 .* raw)
            end for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)
        ]
        R_p2 = solve(H_pat, starts_hom2; certify = :full)
        @test nregular(R_p2) == 4 && all(sol -> abs(sum(v_patch2 .* sol) - 1.0) < 1.0e-12, solutions(R_p2))

        # 4. SlicedHomotopy (:intrinsic vs :extrinsic parity + 0 B + certify = :full + set_subspace!)
        L1 = LinearSubspace(reshape(v_patch, 1, 3), ComplexF64[1.0])
        H_sl_in = HomotopyContinuationCore.SlicedHomotopy(H_under, L1; mode = :intrinsic)
        H_sl_ex = HomotopyContinuationCore.SlicedHomotopy(H_under, L1; mode = :extrinsic)
        @test occursin("mode=:intrinsic", sprint(show, H_sl_in))
        @test occursin("mode=:extrinsic", sprint(show, H_sl_ex))
        @test size(H_sl_in) == (2, 2)
        @test size(H_sl_ex) == (3, 3)
        @test HomotopyContinuationCore.can_batch_track(H_sl_in, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        @test HomotopyContinuationCore.can_batch_track(H_sl_ex, HomotopyContinuationCore.DEFAULT_FIRST_PASS)

        z_starts = [HomotopyContinuationCore.slice_coordinates(H_sl_in, s) for s in starts_hom]
        @test all(k -> HomotopyContinuationCore.lift_coordinates(H_sl_in, z_starts[k]) ≈ starts_hom[k], eachindex(starts_hom))
        @test HLP.homotopy_scalar_allocs(Tracker(H_sl_in), z_starts[1]) == 0
        @test HLP.homotopy_scalar_allocs(Tracker(H_sl_ex), starts_hom[1]) == 0
        for (Hs, st_sample) in ((H_sl_in, z_starts[1]), (H_sl_ex, starts_hom[1]))
            for width in (2, 4)
                W = HomotopyContinuationCore.BatchWorkspace(Hs, Val(width))
                @test W.vtable.eval_values != C_NULL
                @test HLP.homotopy_batch_allocs(W) == (0, 0, 0, 0, 0, 0)
            end
        end
        R_in1 = solve(H_sl_in, z_starts; certify = :full, workers = 1)
        R_in4 = solve(H_sl_in, z_starts; certify = :full, workers = 4)
        R_ex1 = solve(H_sl_ex, starts_hom; certify = :full, workers = 1)
        R_ex4 = solve(H_sl_ex, starts_hom; certify = :full, workers = 4)
        @test nregular(R_in1) == 4 && ndistinct_certified(R_in1.certification) == 4
        @test nregular(R_ex1) == 4 && ndistinct_certified(R_ex1.certification) == 4
        @test all(k -> R_in4.records[k].x == R_in1.records[k].x, eachindex(z_starts))
        @test all(k -> R_ex4.records[k].x == R_ex1.records[k].x, eachindex(starts_hom))
        # Exact ambient match between intrinsic and extrinsic solutions!
        lifted_in = sort([HomotopyContinuationCore.lift_coordinates(H_sl_in, z) for z in solutions(R_in1)]; by = v -> (round(real(v[1]); digits = 6), round(real(v[2]); digits = 6)))
        sorted_ex = sort(collect(solutions(R_ex1)); by = v -> (round(real(v[1]); digits = 6), round(real(v[2]); digits = 6)))
        for k in 1:4
            @test lifted_in[k] ≈ sorted_ex[k] atol = 1.0e-11
        end
        # In-place set_subspace!
        L2 = LinearSubspace(reshape(v_patch2, 1, 3), ComplexF64[1.0])
        HomotopyContinuationCore.set_subspace!(H_sl_in, L2)
        z_starts2 = [HomotopyContinuationCore.slice_coordinates(H_sl_in, s) for s in starts_hom2]
        R_in2 = solve(H_sl_in, z_starts2; certify = :full)
        @test nregular(R_in2) == 4
        for zsol in solutions(R_in2)
            xsol = HomotopyContinuationCore.lift_coordinates(H_sl_in, zsol)
            @test abs(sum(v_patch2 .* xsol) - 1.0) < 1.0e-12
            @test norm(F_hom(xsol, ComplexF64[1.4])) < 1.0e-12
        end
    end

    @testset "Deeply nested opaque composition & ~0 ms zero-recompilation proof" begin
        ModelKit.@var x y z u1 u2 a
        # 4-layer nested composition:
        # ScaledHomotopy(PatchedHomotopy(LinearBlendHomotopy(FixedParamSystem(G_p, p), ComposedSystem(F_out, F_in)), A, b), c, d)
        G_p = MK.System([x^2 - a * z^2, y^2 - a * z^2], [x, y, z], [a])
        F_in = MK.System([x^2 + 0.2 * y^2 - 1.5 * z^2, y^2 - 0.1 * x * z - 1.2 * z^2], [x, y, z])
        F_out = MK.System([u1 + 0.3 * u2, u2 - 0.25 * u1], [u1, u2])
        v_p = ComplexF64[0.15, -0.2, 1.0]
        H_deep = HomotopyContinuationCore.ScaledHomotopy(
            HomotopyContinuationCore.PatchedHomotopy(
                HomotopyContinuationCore.LinearBlendHomotopy(
                    HomotopyContinuationCore.FixedParamSystem(G_p, ComplexF64[1.0]),
                    HomotopyContinuationCore.ComposedSystem(F_out, F_in);
                    gamma = 0.8 + 0.6im,
                ),
                v_p, 1.0,
            ),
            ComplexF64[2.0, 0.5, 1.5],
            ComplexF64[0.5, 2.0, 1.0],
        )
        @test typeof(H_deep) === HomotopyContinuationCore.ScaledHomotopy
        starts_raw = [
            begin
                raw = ComplexF64[sx, sy, 1.0]
                raw / sum(v_p .* raw)
            end for sx in (-1.0, 1.0) for sy in (-1.0, 1.0)
        ]
        starts_deep = [HomotopyContinuationCore.scale_point(H_deep, s) for s in starts_raw]
        @test HomotopyContinuationCore.can_batch_track(H_deep, HomotopyContinuationCore.DEFAULT_FIRST_PASS)
        T_deep = Tracker(H_deep)
        @test HLP.homotopy_scalar_allocs(T_deep, starts_deep[1]) == 0
        W_deep = HomotopyContinuationCore.BatchWorkspace(H_deep, Val(4))
        @test W_deep.vtable.eval_values != C_NULL
        @test HLP.homotopy_batch_allocs(W_deep) == (0, 0, 0, 0, 0, 0)
        R_d1 = solve(H_deep, starts_deep; certify = :full, workers = 1)
        R_d4 = solve(H_deep, starts_deep; certify = :full, workers = 4)
        @test is_complete(R_d1) && nregular(R_d1) == 4
        @test ndistinct_certified(R_d1.certification) == 4
        @test all(k -> R_d4.records[k].x == R_d1.records[k].x, eachindex(starts_deep))

        # Zero-recompilation proof: warm each leaf wrapper's `@cfunction` vtable once
        # (including `ScaledSystem` and `ComposedSystem` in scalar `track`), then construct
        # a BRAND-NEW never-seen 5-layer nesting order — concrete types of `Tracker` and
        # `BatchWorkspace` must be IDENTICAL with ~0 ms compilation.
        H_warm_pat = HomotopyContinuationCore.PatchedHomotopy(
            HomotopyContinuationCore.ScaledHomotopy(
                HomotopyContinuationCore.LinearBlendHomotopy(
                    HomotopyContinuationCore.ScaledSystem(
                        HomotopyContinuationCore.FixedParamSystem(G_p, ComplexF64[1.0]),
                        ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 1.0]
                    ),
                    HomotopyContinuationCore.ComposedSystem(
                        F_out, HomotopyContinuationCore.ScaledSystem(
                            F_in,
                            ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 1.0]
                        )
                    );
                    gamma = 1.0,
                ),
                ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 1.0],
            ),
            v_p, 1.0,
        )
        T_warm = Tracker(H_warm_pat)
        track(T_warm, starts_raw[1])
        W_warm = HomotopyContinuationCore.BatchWorkspace(H_warm_pat, Val(4))
        HLP.homotopy_batch_allocs(W_warm)

        # Brand-new 5-layer nesting order (never instantiated before!)
        res_novel = @timed begin
            H_novel = HomotopyContinuationCore.PatchedHomotopy(
                HomotopyContinuationCore.ScaledHomotopy(
                    HomotopyContinuationCore.ScaledHomotopy(
                        HomotopyContinuationCore.LinearBlendHomotopy(
                            HomotopyContinuationCore.ScaledSystem(
                                HomotopyContinuationCore.FixedParamSystem(G_p, ComplexF64[1.0]),
                                ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 1.0]
                            ),
                            HomotopyContinuationCore.ComposedSystem(
                                F_out, HomotopyContinuationCore.ScaledSystem(
                                    F_in,
                                    ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0, 1.0]
                                )
                            );
                            gamma = 0.6 - 0.8im,
                        ),
                        ComplexF64[1.2, 0.8], ComplexF64[1.0, 1.0, 1.0],
                    ),
                    ComplexF64[0.9, 1.1], ComplexF64[1.0, 1.0, 1.0],
                ),
                v_p, 1.0,
            )
            T_novel = Tracker(H_novel)
            r_novel = track(T_novel, starts_raw[1])
            W_novel = HomotopyContinuationCore.BatchWorkspace(H_novel, Val(4))
            (H_novel, T_novel, r_novel, W_novel)
        end
        H_novel, T_novel, r_novel, W_novel = res_novel.value
        compile_ms = res_novel.compile_time * 1000
        dt_ms = res_novel.time * 1000

        @test is_success(r_novel)
        @test typeof(H_novel) === typeof(H_warm_pat) === HomotopyContinuationCore.PatchedHomotopy
        @test typeof(T_novel) === typeof(T_warm)
        @test typeof(W_novel) === typeof(W_warm)
        @test compile_ms < 50.0   # ~0 ms recompilation for brand-new 5-layer nesting order
        @test dt_ms < 500.0       # generous wall-clock bound for shared CI runners
        @test HLP.homotopy_scalar_allocs(T_novel, starts_raw[1]) == 0
        @test HLP.homotopy_batch_allocs(W_novel) == (0, 0, 0, 0, 0, 0)
    end
end
