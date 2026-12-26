module SIMDTestHomotopies

using Test, HomotopyContinuationCore, PolyhedralHomotopy, Random
const HC = HomotopyContinuationCore
const MK = HC.ModelKit

function compare_lanes(H, W, ::Val{N}) where {N}
    m, n = size(H)
    V = MK.ComplexVec{N}
    @test HomotopyContinuationCore._width(W) == N
    @test eltype(W.x8) === eltype(W.U8) === eltype(W.tx3.data) === V
    if H isa ParameterHomotopy
        for (t, p) in ((0.0, H.q), (1.0, H.p))
            fill!(W.r_buf, t)
            HomotopyContinuationCore.pack_batch_homotopy!(W, H, 1.0, 0.0, false, true)
            @test all(w -> MK.lane.(W.p8, w) == p, 1:N)
        end
    end
    a, b = 0.875, 0.125
    W.r_buf .= range(0.125, 0.875; length = N)
    X = randn(Xoshiro(17), ComplexF64, 3, n, N)
    for w in 1:N
        W.batch_ids[w] = w
        W.slots[w].path_idx = H isa PolyhedralHomotopy.ToricHomotopy ? mod1(w, length(H.cell_of_path)) : w
    end
    for (k, tx) in enumerate((W.tx1, W.tx2, W.tx3)), j in 1:n, i in 1:k
        tx.data[i, j] = V(ntuple(w -> real(X[i, j, w]), N), ntuple(w -> imag(X[i, j, w]), N))
    end
    W.x8 .= W.tx1.data[1, :]
    HomotopyContinuationCore.set_batch_chord!(W, W.homotopy, a, b, true)
    HomotopyContinuationCore.pack_batch_homotopy!(W, W.homotopy, a, b, true, false)
    if H isa ParameterHomotopy && H.path === :linear
        # A fused Jacobian can store its parameters inside a larger tape.
        sentinel = V(17.0 + 2.0im)
        dest = fill(sentinel, W.np + 2)
        HomotopyContinuationCore._pack_batch_params_into!(dest, 1, W, a, b, true)
        @test dest == [sentinel; W.p8; sentinel]
    end
    HomotopyContinuationCore.batch_eval_and_jac!(W, W.homotopy)
    y = copy(W.u8)
    HomotopyContinuationCore.pack_batch_homotopy!(W, W.homotopy, a, b, true, true)
    coeffs = map(1:3, (W.tx1, W.tx2, W.tx3)) do k, tx
        HomotopyContinuationCore.batch_taylor!(W, W.homotopy, Val(k), tx; incremental = k > 1)
        copy(W.u8)
    end
    seg = HomotopyContinuationCore.make_segment(H)
    HC.set_segment!(seg, H, a, b)
    u, J = zeros(ComplexF64, m), zeros(ComplexF64, m, n)
    for w in 1:N
        HomotopyContinuationCore.set_active_path!(H, W.slots[w].path_idx)
        r = W.r_buf[w]
        HomotopyContinuationCore.homotopy_eval_and_jac!(u, J, H, seg, X[1, :, w], r, nothing)
        @test MK.lane.(y, w) ≈ u rtol = 1.0e-12 atol = 1.0e-13
        @test MK.lane.(W.U8, w) ≈ J rtol = 1.0e-12 atol = 1.0e-13
        HomotopyContinuationCore.homotopy_prepare_taylor!(H, seg, r, nothing)
        for k in 1:3
            tx = MK.TaylorVector{k}(X[1:k, :, w])
            HomotopyContinuationCore.homotopy_taylor!(u, Val(k), H, seg, tx, r, nothing; incremental = k > 1)
            @test MK.lane.(coeffs[k], w) ≈ u rtol = 1.0e-12 atol = 1.0e-13
        end
    end
    return
end

@testset "Packed homotopies at two, four and eight lanes" begin
    @var x y p q
    F = System([x^2 + y - 1, y^2 + x - 2], [x, y])
    G = InterpretedSystem(System([x^2 + p * y, y^2 + q * x - p], [x, y], [p, q]))
    curve = InterpretedSystem(System([x^2 + y^2 - p], [x, y], [p]))
    V = LinearSubspace([1 2], [1])
    L = LinearSubspace([1 -1], [0])
    toric = first(PolyhedralHomotopy.polyhedral_start_system(F; seed = 7))
    for H in (
            ParameterHomotopy(G, [4, 3], [1, 0]),
            ParameterHomotopy(G, [4, 3], [1, 0]; path = :arc, bend = 0.25),
            ParameterHomotopy(G, [4, 3], [1, 0]; path = :geometric),
            first(HomotopyContinuationCore.total_degree_start_system(F; seed = 7)),
            first(HomotopyContinuationCore.multihomogeneous_start_system(F; variable_groups = [[x], [y]], seed = 7)),
            toric, HC.CoefficientHomotopy(toric.F_target_scaled, toric.F_generic),
            HC.ExtrinsicSubspaceHomotopy(curve, V, L; p = [4], rng = Xoshiro(7)),
            HC.IntrinsicSubspaceHomotopy(curve, V, L; p = [4], rng = Xoshiro(7)),
            HC.IntrinsicSubspaceProjectiveHomotopy(curve, V, L; p = [4], rng = Xoshiro(7)),
        )
        # All three workspaces must stay valid on the same worker.
        workspaces = map(n -> HomotopyContinuationCore.BatchWorkspace(H, Val(n)), (2, 4, 8))
        for (W, n) in zip(workspaces, (2, 4, 8))
            compare_lanes(H, W, Val(n))
        end
    end
end

end
