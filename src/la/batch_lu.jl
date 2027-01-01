# W-wide cross-path SIMD LU factorizations (`BatchSplitLU{W}` and `BatchSchurLU{W}`).

# Exact FMA ordering matching `SplitLU` (`muladd(-ar, br, muladd(ai, bi, cr))`).
@inline function _fnmadd(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i; br, bi = b.r, b.i; cr, ci = c.r, c.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(-ar[w], br[w], muladd(ai[w], bi[w], cr[w]))), Val(W)),
        ntuple(w -> @inbounds(muladd(-ar[w], bi[w], muladd(-ai[w], br[w], ci[w]))), Val(W)),
    )
end
@inline function _cmul_vec(a::ComplexVec{W}, b::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i; br, bi = b.r, b.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(ar[w], br[w], -ai[w] * bi[w])), Val(W)),
        ntuple(w -> @inbounds(muladd(ar[w], bi[w], ai[w] * br[w])), Val(W)),
    )
end

# Certification needs an explicit approximate inverse. Each lane solves
# against a different column of the identity with the same scalar LU factors.
struct _InverseBlock
    perm::Vector{Int}
    x::Vector{ComplexVec8}
end
_inverse_block(n) = !WASM_BUILD && 8 <= n < LAPACK_INV_MIN ?
    _InverseBlock(Vector{Int}(undef, n), Vector{ComplexVec8}(undef, n)) : nothing

@noinline function _inverse_div_safe(y::ComplexVec8, ir, ii, ar, ai)
    return ModelKit.pack_cvec(
        ntuple(
            w ->
            ComplexF64(_cdiv_cached(y.r[w], y.i[w], ir, ii, ar, ai)...), Val(8)
        )
    )
end

@inline function _inverse_div(y::ComplexVec8, ir, ii, ar, ai)
    q = _cmul_vec(y, ComplexVec8(complex(ir, ii)))
    # Use the same fallback as _cdiv_cached for small or nonfinite quotients.
    ok = true
    @inbounds for w in 1:8
        ok &= isfinite(q.r[w]) & isfinite(q.i[w]) &
            ((abs(q.r[w]) > 1.0e-290) | (abs(q.i[w]) > 1.0e-290) | ((y.r[w] == 0) & (y.i[w] == 0)))
    end
    return ok ? q : _inverse_div_safe(y, ir, ii, ar, ai)
end

function _inverse_columns!(C::Matrix{ComplexF64}, F::SplitLU, work::_InverseBlock)
    perm, x = work.perm, work.x
    R, I = F.re, F.im
    n = length(perm)
    size(C) == size(F) == (n, n) && length(x) == n ||
        _la_dimension_error("incompatible inverse workspace")
    !F.use_lapack && LinearAlgebra.issuccess(F) ||
        throw(ArgumentError("expected a successful split LU factorization"))
    # P*A = L*U. Solve L*U*X = I, then place the columns of X*P in C.
    @inbounds for i in 1:n
        perm[i] = i
    end
    @inbounds for i in 1:n
        p = F.ipiv[i]
        perm[i], perm[p] = perm[p], perm[i]
    end
    @inbounds for first_col in 1:8:n
        width = min(n - first_col + 1, 8)
        fill!(x, zero(ComplexVec8))
        for t in 1:width
            x[first_col + t - 1] = ComplexVec8(ntuple(w -> Float64(w == t), Val(8)), zero(ComplexVec8).i)
        end
        for j in first_col:(n - 1)
            xj = x[j]
            for i in (j + 1):n
                x[i] = _fnmadd(ComplexVec8(complex(R[i, j], I[i, j])), xj, x[i])
            end
        end
        for j in n:-1:1
            y = _inverse_div(x[j], F.inv_re[j], F.inv_im[j], R[j, j], I[j, j])
            x[j] = y
            for i in 1:(j - 1)
                x[i] = _fnmadd(ComplexVec8(complex(R[i, j], I[i, j])), y, x[i])
            end
        end
        for i in 1:n, t in 1:width
            C[i, perm[first_col + t - 1]] = ModelKit.lane(x[i], t)
        end
    end
    return C
end

# Preallocated block-inverse workspace for structured Schur LU factorizations
# (`ConstRowSchurLU`, `BlockSchurLU`, `TriSchurLU`): inverts the small inner Schur
# complement once via `_inverse_columns!` / `inv_matrix!` and assembles the full
# approximate inverse via bulk matrix products instead of `n` scalar `ldiv!` calls.
struct _StructInvWork
    block::Union{Nothing, _InverseBlock}
    Sinv::Matrix{ComplexF64}
    M1::Matrix{ComplexF64}
    M2::Matrix{ComplexF64}
    M3::Matrix{ComplexF64}
    M4::Matrix{ComplexF64}
    M5::Matrix{ComplexF64}
    M6::Matrix{ComplexF64}
    es::Vector{ComplexF64}
    Δs::Vector{ComplexF64}
end

function _structured_inv_work(F::SolverLU)
    WASM_BUILD && return nothing
    t = F.tag
    if t == LU_CONST_ROW
        cr = F.const_row::ConstRowSchurLU
        k, m = cr.spec.k, cr.spec.m
        (k > 0 && m > 0) || return nothing
        Kmat = Matrix{ComplexF64}(undef, k, m)
        Kr, Ki = cr.spec.Kr, cr.spec.Ki
        @inbounds for idx in eachindex(Kmat)
            Kmat[idx] = ComplexF64(Kr[idx], Ki[idx])
        end
        return _StructInvWork(
            _inverse_block(m),
            Matrix{ComplexF64}(undef, m, m),
            Kmat,
            Matrix{ComplexF64}(undef, m, k),
            Matrix{ComplexF64}(undef, m, k),
            Matrix{ComplexF64}(undef, k, m),
            Matrix{ComplexF64}(undef, k, k),
            Matrix{ComplexF64}(undef, 0, 0),
            Vector{ComplexF64}(undef, m),
            Vector{ComplexF64}(undef, m),
        )
    elseif t == LU_BLOCK_SCHUR
        bs = F.block_schur::BlockSchurLU
        g = length(bs.globals)
        (g > 0 && !isempty(bs.blocks)) || return nothing
        n = bs.n
        maxm = 0; maxl = 0; maxd = 0
        for blk in bs.blocks
            bm = length(blk.rows); bl = length(blk.lcols)
            bm > maxm && (maxm = bm)
            bl > maxl && (maxl = bl)
            (bm - bl) > maxd && (maxd = bm - bl)
        end
        return _StructInvWork(
            _inverse_block(g),
            Matrix{ComplexF64}(undef, g, g),
            Matrix{ComplexF64}(undef, g, n),
            Matrix{ComplexF64}(undef, maxl, n),
            Matrix{ComplexF64}(undef, maxl, g),
            Matrix{ComplexF64}(undef, maxm, maxm),
            Matrix{ComplexF64}(undef, max(1, maxd), maxm),
            Matrix{ComplexF64}(undef, g, maxm),
            Vector{ComplexF64}(undef, g),
            Vector{ComplexF64}(undef, g),
        )
    elseif t == LU_TRI_SCHUR
        ts = F.tri_schur::TriSchurLU
        k, g = ts.spec.k, ts.spec.g
        (k > 0 && g > 0) || return nothing
        return _StructInvWork(
            _inverse_block(g),
            Matrix{ComplexF64}(undef, g, g),
            Matrix{ComplexF64}(undef, k, k),
            Matrix{ComplexF64}(undef, k, g),
            Matrix{ComplexF64}(undef, g, k),
            Matrix{ComplexF64}(undef, g, k),
            Matrix{ComplexF64}(undef, k, g),
            Matrix{ComplexF64}(undef, 0, 0),
            Vector{ComplexF64}(undef, g),
            Vector{ComplexF64}(undef, g),
        )
    end
    return nothing
end

@inline function _invert_inner_schur!(Sinv::Matrix{ComplexF64}, S::SplitLU, work::_StructInvWork)
    if work.block !== nothing && !S.use_lapack && LinearAlgebra.issuccess(S)
        return _inverse_columns!(Sinv, S, work.block)
    end
    return inv_matrix!(Sinv, S, work.es, work.Δs)
end

@noinline function _inv_const_row!(
        C::Matrix{ComplexF64}, F::ConstRowSchurLU, work::_StructInvWork,
        e::Vector{ComplexF64}, Δ::Vector{ComplexF64}
    )
    if F.use_dense[]
        return inv_matrix!(C, F.dense_lu::SplitLU, e, Δ)
    end
    spec = F.spec
    k, m = spec.k, spec.m
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    invBr, invBi = spec.invBr, spec.invBi
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    vr, vi = F.j11_vr, F.j11_vi
    Sinv, Kmat, W, X21, X12, X11 = work.Sinv, work.M1, work.M2, work.M3, work.M4, work.M5
    _invert_inner_schur!(Sinv, F.lu, work)
    @inbounds begin
        for c in 1:k, r in 1:m
            sr = 0.0; si = 0.0
            for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                l = Int(c11[p])
                ar, ai = vr[p], vi[p]
                br, bi = invBr[l, c], invBi[l, c]
                sr = muladd(ar, br, muladd(-ai, bi, sr))
                si = muladd(ar, bi, muladd(ai, br, si))
            end
            W[r, c] = ComplexF64(sr, si)
        end
        LinearAlgebra.mul!(X21, Sinv, W, -1.0 + 0.0im, 0.0 + 0.0im)
        LinearAlgebra.mul!(X12, Kmat, Sinv, -1.0 + 0.0im, 0.0 + 0.0im)
        for idx in eachindex(X11)
            X11[idx] = ComplexF64(invBr[idx], invBi[idx])
        end
        LinearAlgebra.mul!(X11, Kmat, X21, -1.0 + 0.0im, 1.0 + 0.0im)
        for c in 1:k
            col = const_rows[c]
            for i in 1:k
                C[p1_cols[i], col] = X11[i, c]
            end
            for j in 1:m
                C[p2_cols[j], col] = X21[j, c]
            end
        end
        for r in 1:m
            col = nl_rows[r]
            for i in 1:k
                C[p1_cols[i], col] = X12[i, r]
            end
            for j in 1:m
                C[p2_cols[j], col] = Sinv[j, r]
            end
        end
    end
    return C
end

@noinline function _inv_block_schur!(
        C::Matrix{ComplexF64}, F::BlockSchurLU, work::_StructInvWork,
        e::Vector{ComplexF64}, Δ::Vector{ComplexF64}
    )
    if F.fallback[]
        return inv_matrix!(C, F.dense, e, Δ)
    end
    n = F.n
    globals = F.globals
    g = length(globals)
    grows = F.global_rows
    Sinv, Xg, Z, Umat, Yblk, Rblk, Xgsub =
        work.Sinv, work.M1, work.M2, work.M3, work.M4, work.M5, work.M6
    _invert_inner_schur!(Sinv, F.lu, work)
    @inbounds begin
        for blk in F.blocks
            rows = blk.rows
            m = length(rows); l = length(blk.lcols)
            Lr, Li, piv = blk.Lr, blk.Li, blk.piv
            Yb = view(Yblk, 1:m, 1:m)
            fill!(Yb, zero(ComplexF64))
            for j in 1:m
                Yb[j, j] = one(ComplexF64)
            end
            for k in 1:l
                p = piv[k]
                if p != k
                    for j in 1:m
                        Yb[k, j], Yb[p, j] = Yb[p, j], Yb[k, j]
                    end
                end
            end
            for k in 1:l, j in 1:m
                yk = Yb[k, j]
                (real(yk) == 0.0 && imag(yk) == 0.0) && continue
                yr, yi = reim(yk)
                for i in (k + 1):m
                    lr, li = Lr[i, k], Li[i, k]
                    zi = Yb[i, j]
                    Yb[i, j] = ComplexF64(
                        muladd(-lr, yr, muladd(li, yi, real(zi))),
                        muladd(-lr, yi, muladd(-li, yr, imag(zi))),
                    )
                end
            end
            lcols = blk.lcols
            for j in 1:m
                col = rows[j]
                for i in 1:l
                    C[lcols[i], col] = Yb[i, j]
                end
            end
            d = m - l
            if d > 0
                s_off = blk.s_offset
                Rb = view(Rblk, 1:d, 1:m)
                for j in 1:m, i in 1:d
                    Rb[i, j] = Yb[l + i, j]
                end
                Sb = view(Sinv, 1:g, (s_off + 1):(s_off + d))
                Xb = view(Xgsub, 1:g, 1:m)
                LinearAlgebra.mul!(Xb, Sb, Rb)
                for j in 1:m
                    col = rows[j]
                    for i in 1:g
                        Xg[i, col] = Xb[i, j]
                    end
                end
            else
                for j in 1:m
                    col = rows[j]
                    for i in 1:g
                        Xg[i, col] = zero(ComplexF64)
                    end
                end
            end
        end
        if !isempty(grows)
            ng = length(grows)
            g_off = g - ng
            for j in 1:ng
                col = grows[j]
                for i in 1:g
                    Xg[i, col] = Sinv[i, g_off + j]
                end
            end
        end
        for col in 1:n, i in 1:g
            C[globals[i], col] = Xg[i, col]
        end
        for blk in F.blocks
            rows = blk.rows
            m = length(rows); l = length(blk.lcols); lcols = blk.lcols
            Lr, Li, Ur, Ui = blk.Lr, blk.Li, blk.Ur, blk.Ui
            Um = view(Umat, 1:l, 1:g)
            for j in 1:g, i in 1:l
                Um[i, j] = ComplexF64(Ur[j, i], Ui[j, i])
            end
            Zb = view(Z, 1:l, 1:n)
            LinearAlgebra.mul!(Zb, Um, Xg, -1.0 + 0.0im, 0.0 + 0.0im)
            for j in 1:m
                col = rows[j]
                for i in 1:l
                    Zb[i, col] += C[lcols[i], col]
                end
            end
            for col in 1:n
                for k in l:-1:1
                    ir, ii = Lr[k, k], Li[k, k]
                    rk, ik = reim(Zb[k, col])
                    zr = muladd(rk, ir, -ik * ii)
                    zi = muladd(rk, ii, ik * ir)
                    Zb[k, col] = ComplexF64(zr, zi)
                    for i in 1:(k - 1)
                        ur, ui = Lr[i, k], Li[i, k]
                        ci = Zb[i, col]
                        Zb[i, col] = ComplexF64(
                            muladd(-ur, zr, muladd(ui, zi, real(ci))),
                            muladd(-ur, zi, muladd(-ui, zr, imag(ci))),
                        )
                    end
                end
                for i in 1:l
                    C[lcols[i], col] = Zb[i, col]
                end
            end
        end
    end
    return C
end

@noinline function _inv_tri_schur!(
        C::Matrix{ComplexF64}, F::TriSchurLU, work::_StructInvWork,
        e::Vector{ComplexF64}, Δ::Vector{ComplexF64}
    )
    if F.fallback[]
        return inv_matrix!(C, F.dense, e, Δ)
    end
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
    l_vr, l_vi = F.l_vr, F.l_vi
    b_vr, b_vi = F.b_vr, F.b_vi
    inv_dr, inv_di = F.inv_dr, F.inv_di
    Wr, Wi = F.Wr, F.Wi
    Sinv, Linv, Wmat, Mmat, X21, X12 =
        work.Sinv, work.M1, work.M2, work.M3, work.M4, work.M5
    _invert_inner_schur!(Sinv, F.lu, work)
    @inbounds begin
        fill!(Linv, zero(ComplexF64))
        for c in 1:k
            Linv[c, c] = ComplexF64(inv_dr[c], inv_di[c])
            for i in (c + 1):k
                sr = 0.0; si = 0.0
                for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                    j = Int(l_ci[p])
                    j < c && continue
                    ar, ai = l_vr[p], l_vi[p]
                    xr, xi = reim(Linv[j, c])
                    sr = muladd(-ar, xr, muladd(ai, xi, sr))
                    si = muladd(-ar, xi, muladd(-ai, xr, si))
                end
                if sr != 0.0 || si != 0.0
                    dr, di = inv_dr[i], inv_di[i]
                    Linv[i, c] = ComplexF64(muladd(sr, dr, -si * di), muladd(sr, di, si * dr))
                end
            end
        end
        for c in 1:k, r in 1:g
            sr = 0.0; si = 0.0
            for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                j = Int(b_ci[p])
                j < c && continue
                ar, ai = b_vr[p], b_vi[p]
                xr, xi = reim(Linv[j, c])
                sr = muladd(ar, xr, muladd(-ai, xi, sr))
                si = muladd(ar, xi, muladd(ai, xr, si))
            end
            Mmat[r, c] = ComplexF64(sr, si)
        end
        LinearAlgebra.mul!(X21, Sinv, Mmat, -1.0 + 0.0im, 0.0 + 0.0im)
        for idx in eachindex(Wmat)
            Wmat[idx] = ComplexF64(Wr[idx], Wi[idx])
        end
        LinearAlgebra.mul!(X12, Wmat, Sinv, -1.0 + 0.0im, 0.0 + 0.0im)
        LinearAlgebra.mul!(Linv, Wmat, X21, -1.0 + 0.0im, 1.0 + 0.0im)
        for c in 1:k
            col = tri_rows[c]
            for i in 1:k
                C[tri_cols[i], col] = Linv[i, c]
            end
            for r in 1:g
                C[rem_cols[r], col] = X21[r, c]
            end
        end
        for r in 1:g
            col = rem_rows[r]
            for i in 1:k
                C[tri_cols[i], col] = X12[i, r]
            end
            for j in 1:g
                C[rem_cols[j], col] = Sinv[j, r]
            end
        end
    end
    return C
end

function _structured_inverse!(
        C::Matrix{ComplexF64}, F::SolverLU, work::_StructInvWork,
        e::Vector{ComplexF64}, Δ::Vector{ComplexF64}
    )
    t = F.tag
    if t == LU_CONST_ROW
        return _inv_const_row!(C, F.const_row::ConstRowSchurLU, work, e, Δ)
    elseif t == LU_BLOCK_SCHUR
        return _inv_block_schur!(C, F.block_schur::BlockSchurLU, work, e, Δ)
    elseif t == LU_TRI_SCHUR
        return _inv_tri_schur!(C, F.tri_schur::TriSchurLU, work, e, Δ)
    end
    return inv_matrix!(C, F, e, Δ)
end

@inline function _compatible_solver_lu(a::SolverLU, b::SolverLU)::Bool
    t = a.tag
    (t == b.tag && LinearAlgebra.issuccess(a)) || return false
    if t == LU_SPLIT
        return size(a.split::SplitLU) == size(b.split::SplitLU)
    elseif t == LU_SCHUR
        sa, sb = a.schur::SchurLU, b.schur::SchurLU
        return length(sa.globals) == length(sb.globals) && length(sa.groups) == length(sb.groups)
    elseif t == LU_CONST_ROW
        return (a.const_row::ConstRowSchurLU).spec === (b.const_row::ConstRowSchurLU).spec
    elseif t == LU_BLOCK_SCHUR
        ba, bb = a.block_schur::BlockSchurLU, b.block_schur::BlockSchurLU
        return ba.n == bb.n && length(ba.globals) == length(bb.globals) &&
            length(ba.blocks) == length(bb.blocks)
    elseif t == LU_TRI_SCHUR
        return (a.tri_schur::TriSchurLU).spec === (b.tri_schur::TriSchurLU).spec
    elseif t == LU_BANDED
        ba, bb = a.banded::BandedLU, b.banded::BandedLU
        return ba.n == bb.n && ba.kl == bb.kl && ba.ku == bb.ku
    end
    return false
end

# ---------------------------------------------------------------------------
# W-wide SIMD SplitLU (`BatchSplitLU{W}`)
# ---------------------------------------------------------------------------
mutable struct BatchSplitLU{W}
    const n::Int
    const M::Matrix{ComplexVec{W}}       # (n, n) LU factors with panel-local pivots in L
    const ipiv::Matrix{Int}              # (W, n) per-lane pivot rows
    const invd::Vector{ComplexVec{W}}    # (n,) cached 1 / U[k, k] for division-free solves
    const xbuf::Vector{ComplexVec{W}}    # (n,) scratch solve vector
    const nonsingular::Vector{Bool}      # (W,)
end

function BatchSplitLU{W}(n::Int) where {W}
    z = zero(ComplexVec{W})
    return BatchSplitLU{W}(n, fill(z, n, n), zeros(Int, W, n), fill(z, n), fill(z, n), fill(false, W))
end

# Keep earlier columns of L in the row order of their two-column panel for the
# generic/rank-2 path; apply subsequent pivots during forward substitution.
@inline _batch_panel_start(k) = isodd(k) ? k : k - 1

@inline function _batch_swap_rows_range!(raw, k, p, col_lo, col_hi, w, W)
    p == k && return
    wi = W + w
    @inbounds for j in col_lo:col_hi
        raw[w, k, j], raw[w, p, j] = raw[w, p, j], raw[w, k, j]
        raw[wi, k, j], raw[wi, p, j] = raw[wi, p, j], raw[wi, k, j]
    end
    return nothing
end

const _V2 = NTuple{2, Float64}

@inline _load_c2(p::Ptr{Float64}) = (unsafe_load(Ptr{_V2}(p)), unsafe_load(Ptr{_V2}(p + 64)))

@inline function _store_c2(p::Ptr{Float64}, r::_V2, i::_V2)
    unsafe_store!(Ptr{_V2}(p), r)
    unsafe_store!(Ptr{_V2}(p + 64), i)
    return nothing
end

# Exact FMA ordering matching `_fnmadd` on 2 lanes (1 NEON 128-bit vector per component).
@inline function _fnmadd2(lr::_V2, li::_V2, ur::_V2, ui::_V2, cr::_V2, ci::_V2)
    nr = (
        muladd(-lr[1], ur[1], muladd(li[1], ui[1], cr[1])),
        muladd(-lr[2], ur[2], muladd(li[2], ui[2], cr[2])),
    )
    ni = (
        muladd(-lr[1], ui[1], muladd(-li[1], ur[1], ci[1])),
        muladd(-lr[2], ui[2], muladd(-li[2], ur[2], ci[2])),
    )
    return (nr, ni)
end

# Branchless pointer-based row swap across all 8 lanes on columns `col_lo:col_hi`.
@inline function _swap_rows_range_ptr8!(
        M::Matrix{ComplexVec8}, kp::NTuple{8, Int}, k::Int,
        nrows::Int, col_lo::Int, col_hi::Int
    )
    col_lo > col_hi && return nothing
    p1, p2, p3, p4, p5, p6, p7, p8 = kp
    (
        p1 == k && p2 == k && p3 == k && p4 == k &&
            p5 == k && p6 == k && p7 == k && p8 == k
    ) && return nothing
    if p1 == p2 && p1 == p3 && p1 == p4 && p1 == p5 && p1 == p6 && p1 == p7 && p1 == p8
        @inbounds for j in col_lo:col_hi
            M[k, j], M[p1, j] = M[p1, j], M[k, j]
        end
        return nothing
    end
    GC.@preserve M begin
        base = Ptr{Float64}(pointer(M))
        col_bytes = nrows << 7
        off_k = (k - 1) << 7
        o1 = (p1 - 1) << 7; o2 = (p2 - 1) << 7; o3 = (p3 - 1) << 7; o4 = (p4 - 1) << 7
        o5 = (p5 - 1) << 7; o6 = (p6 - 1) << 7; o7 = (p7 - 1) << 7; o8 = (p8 - 1) << 7
        col = base + (col_lo - 1) * col_bytes
        for _ in col_lo:col_hi
            pk = col + off_k
            q1 = col + o1
            a = unsafe_load(pk, 1);  b = unsafe_load(q1, 1);  unsafe_store!(pk, b, 1);  unsafe_store!(q1, a, 1)
            a = unsafe_load(pk, 9);  b = unsafe_load(q1, 9);  unsafe_store!(pk, b, 9);  unsafe_store!(q1, a, 9)
            q2 = col + o2
            a = unsafe_load(pk, 2);  b = unsafe_load(q2, 2);  unsafe_store!(pk, b, 2);  unsafe_store!(q2, a, 2)
            a = unsafe_load(pk, 10); b = unsafe_load(q2, 10); unsafe_store!(pk, b, 10); unsafe_store!(q2, a, 10)
            q3 = col + o3
            a = unsafe_load(pk, 3);  b = unsafe_load(q3, 3);  unsafe_store!(pk, b, 3);  unsafe_store!(q3, a, 3)
            a = unsafe_load(pk, 11); b = unsafe_load(q3, 11); unsafe_store!(pk, b, 11); unsafe_store!(q3, a, 11)
            q4 = col + o4
            a = unsafe_load(pk, 4);  b = unsafe_load(q4, 4);  unsafe_store!(pk, b, 4);  unsafe_store!(q4, a, 4)
            a = unsafe_load(pk, 12); b = unsafe_load(q4, 12); unsafe_store!(pk, b, 12); unsafe_store!(q4, a, 12)
            q5 = col + o5
            a = unsafe_load(pk, 5);  b = unsafe_load(q5, 5);  unsafe_store!(pk, b, 5);  unsafe_store!(q5, a, 5)
            a = unsafe_load(pk, 13); b = unsafe_load(q5, 13); unsafe_store!(pk, b, 13); unsafe_store!(q5, a, 13)
            q6 = col + o6
            a = unsafe_load(pk, 6);  b = unsafe_load(q6, 6);  unsafe_store!(pk, b, 6);  unsafe_store!(q6, a, 6)
            a = unsafe_load(pk, 14); b = unsafe_load(q6, 14); unsafe_store!(pk, b, 14); unsafe_store!(q6, a, 14)
            q7 = col + o7
            a = unsafe_load(pk, 7);  b = unsafe_load(q7, 7);  unsafe_store!(pk, b, 7);  unsafe_store!(q7, a, 7)
            a = unsafe_load(pk, 15); b = unsafe_load(q7, 15); unsafe_store!(pk, b, 15); unsafe_store!(q7, a, 15)
            q8 = col + o8
            a = unsafe_load(pk, 8);  b = unsafe_load(q8, 8);  unsafe_store!(pk, b, 8);  unsafe_store!(q8, a, 8)
            a = unsafe_load(pk, 16); b = unsafe_load(q8, 16); unsafe_store!(pk, b, 16); unsafe_store!(q8, a, 16)
            col += col_bytes
        end
    end
    return nothing
end

@inline _swap_rows_ptr8!(M::Matrix{ComplexVec8}, kp::NTuple{8, Int}, k::Int, nrows::Int, ncols::Int = nrows) =
    _swap_rows_range_ptr8!(M, kp, k, nrows, 1, ncols)

@inline function _apply_swap_col8!(
        col::Ptr{Float64}, off_k::Int,
        o1::Int, o2::Int, o3::Int, o4::Int, o5::Int, o6::Int, o7::Int, o8::Int
    )
    pk = col + off_k
    q1 = col + o1
    a = unsafe_load(pk, 1);  b = unsafe_load(q1, 1);  unsafe_store!(pk, b, 1);  unsafe_store!(q1, a, 1)
    a = unsafe_load(pk, 9);  b = unsafe_load(q1, 9);  unsafe_store!(pk, b, 9);  unsafe_store!(q1, a, 9)
    q2 = col + o2
    a = unsafe_load(pk, 2);  b = unsafe_load(q2, 2);  unsafe_store!(pk, b, 2);  unsafe_store!(q2, a, 2)
    a = unsafe_load(pk, 10); b = unsafe_load(q2, 10); unsafe_store!(pk, b, 10); unsafe_store!(q2, a, 10)
    q3 = col + o3
    a = unsafe_load(pk, 3);  b = unsafe_load(q3, 3);  unsafe_store!(pk, b, 3);  unsafe_store!(q3, a, 3)
    a = unsafe_load(pk, 11); b = unsafe_load(q3, 11); unsafe_store!(pk, b, 11); unsafe_store!(q3, a, 11)
    q4 = col + o4
    a = unsafe_load(pk, 4);  b = unsafe_load(q4, 4);  unsafe_store!(pk, b, 4);  unsafe_store!(q4, a, 4)
    a = unsafe_load(pk, 12); b = unsafe_load(q4, 12); unsafe_store!(pk, b, 12); unsafe_store!(q4, a, 12)
    q5 = col + o5
    a = unsafe_load(pk, 5);  b = unsafe_load(q5, 5);  unsafe_store!(pk, b, 5);  unsafe_store!(q5, a, 5)
    a = unsafe_load(pk, 13); b = unsafe_load(q5, 13); unsafe_store!(pk, b, 13); unsafe_store!(q5, a, 13)
    q6 = col + o6
    a = unsafe_load(pk, 6);  b = unsafe_load(q6, 6);  unsafe_store!(pk, b, 6);  unsafe_store!(q6, a, 6)
    a = unsafe_load(pk, 14); b = unsafe_load(q6, 14); unsafe_store!(pk, b, 14); unsafe_store!(q6, a, 14)
    q7 = col + o7
    a = unsafe_load(pk, 7);  b = unsafe_load(q7, 7);  unsafe_store!(pk, b, 7);  unsafe_store!(q7, a, 7)
    a = unsafe_load(pk, 15); b = unsafe_load(q7, 15); unsafe_store!(pk, b, 15); unsafe_store!(q7, a, 15)
    q8 = col + o8
    a = unsafe_load(pk, 8);  b = unsafe_load(q8, 8);  unsafe_store!(pk, b, 8);  unsafe_store!(q8, a, 8)
    a = unsafe_load(pk, 16); b = unsafe_load(q8, 16); unsafe_store!(pk, b, 16); unsafe_store!(q8, a, 16)
    return nothing
end

@noinline function _batch_pivot_lane_safe!(raw, raw_invd, ipiv, ok, k, n, col_lo, col_hi, w, W)
    wi = W + w
    @inbounds begin
        p = k
        mmax = max(abs(raw[w, k, k]), abs(raw[wi, k, k]))
        for i in (k + 1):n
            m = max(abs(raw[w, i, k]), abs(raw[wi, i, k]))
            if m > mmax
                p = i; mmax = m
            end
        end
        ipiv[w, k] = p
        if mmax == 0.0 || !isfinite(mmax)
            ok[w] = false
            raw_invd[w, k] = 0.0; raw_invd[wi, k] = 0.0
            return
        end
        _batch_swap_rows_range!(raw, k, p, col_lo, col_hi, w, W)
        sh = -exponent(mmax)
        pr = ldexp(raw[w, k, k], sh)
        pi = ldexp(raw[wi, k, k], sh)
        d = pr * pr + pi * pi
        ir = ldexp(pr / d, sh)
        ii = ldexp(-pi / d, sh)
        if !isfinite(ir) || !isfinite(ii)
            ok[w] = false
            raw_invd[w, k] = 0.0; raw_invd[wi, k] = 0.0
            return
        end
        raw_invd[w, k] = ir; raw_invd[wi, k] = ii
    end
    return nothing
end

# Keep each lane's pivot and squared magnitude in registers. A tie keeps the first row.
@inline function _batch_pivot_step(kp, amax, a, i, ::Val{W}) where {W}
    rows = ntuple(w -> ifelse(a[w] > amax[w], i, kp[w]), Val(W))
    mags = ntuple(w -> ifelse(a[w] > amax[w], a[w], amax[w]), Val(W))
    return rows, mags
end

@noinline function _batch_pivot_column_range!(F::BatchSplitLU{W}, k::Int, col_lo::Int, col_hi::Int) where {W}
    n, M, ipiv, invd = F.n, F.M, F.ipiv, F.invd
    raw = reinterpret(reshape, Float64, M)
    @inbounds begin
        kp = ntuple(_ -> k, Val(W))
        amax = abs2(M[k, k])
        for i in (k + 1):n
            kp, amax = _batch_pivot_step(kp, amax, abs2(M[i, k]), i, Val(W))
        end
        if all(a -> 1.0e-290 < a < 1.0e290, amax)
            for w in 1:W
                ipiv[w, k] = kp[w]
            end
            if !WASM_BUILD && W == 8
                _swap_rows_range_ptr8!(M, kp, k, n, col_lo, col_hi)
            else
                for w in 1:W
                    _batch_swap_rows_range!(raw, k, kp[w], col_lo, col_hi, w, W)
                end
            end
            z = M[k, k]
            invd[k] = ComplexVec{W}(ModelKit.vdiv(z.r, amax), ModelKit.vdiv(ModelKit.vneg(z.i), amax))
        else
            raw_invd = reinterpret(reshape, Float64, invd)
            for w in 1:W
                am = amax[w]
                if 1.0e-290 < am < 1.0e290
                    ipiv[w, k] = kp[w]
                    _batch_swap_rows_range!(raw, k, kp[w], col_lo, col_hi, w, W)
                    raw_invd[w, k] = raw[w, k, k] / am
                    raw_invd[W + w, k] = -raw[W + w, k, k] / am
                else
                    _batch_pivot_lane_safe!(raw, raw_invd, ipiv, F.nonsingular, k, n, col_lo, col_hi, w, W)
                end
            end
        end
        invp = invd[k]
        for i in (k + 1):n
            M[i, k] = _cmul_vec(M[i, k], invp)
        end
    end
    return nothing
end

@inline _batch_pivot_column_panel!(F::BatchSplitLU{W}, k::Int) where {W} =
    _batch_pivot_column_range!(F, k, _batch_panel_start(k), F.n)

function _factorize_batch_split_inplace!(F::BatchSplitLU{W}) where {W}
    n, M = F.n, F.M
    fill!(F.nonsingular, true)
    @inbounds begin
        for k in 1:n
            _batch_pivot_column_panel!(F, k)
            j = k + 1
            while j + 1 ≤ n
                b1 = M[k, j]; b2 = M[k, j + 1]
                for i in (k + 1):n
                    l = M[i, k]
                    M[i, j] = _fnmadd(l, b1, M[i, j])
                    M[i, j + 1] = _fnmadd(l, b2, M[i, j + 1])
                end
                j += 2
            end
            if j == n
                b1 = M[k, j]
                for i in (k + 1):n
                    M[i, j] = _fnmadd(M[i, k], b1, M[i, j])
                end
            end
        end
    end
    return F
end

# Resolve two pivots before updating the remaining columns. Keep the two
# subtractions in the same order as in the single-pivot loop.
function _factorize_batch_rank2_inplace!(F::BatchSplitLU)
    n, M = F.n, F.M
    fill!(F.nonsingular, true)
    @inbounds for k in 1:2:n
        _batch_pivot_column_panel!(F, k)
        k == n && break
        b = M[k, k + 1]
        for i in (k + 1):n
            M[i, k + 1] = _fnmadd(M[i, k], b, M[i, k + 1])
        end
        _batch_pivot_column_panel!(F, k + 1)
        # The second pivot can move the multiplier in column k.
        p = M[k + 1, k]
        for j in (k + 2):n
            u = M[k, j]
            v = _fnmadd(p, u, M[k + 1, j])
            M[k + 1, j] = v
            for i in (k + 2):n
                M[i, j] = _fnmadd(M[i, k + 1], v, _fnmadd(M[i, k], u, M[i, j]))
            end
        end
    end
    return F
end

function batch_factorize!(F::BatchSplitLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    copyto!(F.M, A)
    return _factor_batch_split!(F)
end

@inline _factor_batch_split!(F::BatchSplitLU) = _factorize_batch_rank2_inplace!(F)

function _ldiv_batch_split_vec!(X::Vector{ComplexVec{W}}, F::BatchSplitLU{W}) where {W}
    n, M, ipiv, invd = F.n, F.M, F.ipiv, F.invd
    raw_x = reinterpret(reshape, Float64, X)
    @inbounds begin
        j = 1
        while j < n
            # The second pivot also permutes the first column of this panel.
            for i in j:min(j + 1, n - 1)
                for w in 1:W
                    p = ipiv[w, i]
                    wi = W + w
                    raw_x[w, i], raw_x[w, p] = raw_x[w, p], raw_x[w, i]
                    raw_x[wi, i], raw_x[wi, p] = raw_x[wi, p], raw_x[wi, i]
                end
            end
            b1 = X[j]
            b2 = _fnmadd(M[j + 1, j], b1, X[j + 1])
            X[j + 1] = b2
            for i in (j + 2):n
                X[i] = _fnmadd(M[i, j + 1], b2, _fnmadd(M[i, j], b1, X[i]))
            end
            j += 2
        end
        j = n
        while j ≥ 1
            y1 = _cmul_vec(X[j], invd[j])
            X[j] = y1
            j == 1 && break
            y2 = _cmul_vec(_fnmadd(M[j - 1, j], y1, X[j - 1]), invd[j - 1])
            X[j - 1] = y2
            for i in 1:(j - 2)
                X[i] = _fnmadd(M[i, j - 1], y2, _fnmadd(M[i, j], y1, X[i]))
            end
            j -= 2
        end
    end
    return X
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSplitLU{W}, B::Vector{ComplexVec{W}}) where {W}
    X === B || copyto!(X, B)
    return _ldiv_batch_split_vec!(X, F)
end

# Scalar solvers expect all row swaps to have been applied to L.
function _apply_panel_pivots!(A, ipiv, w, n)
    @inbounds for k in 3:(n - 1)
        p = ipiv[w, k]
        p == k && continue
        for j in 1:(_batch_panel_start(k) - 1)
            A[k, j], A[p, j] = A[p, j], A[k, j]
        end
    end
    return nothing
end

function extract_lane!(dest::SplitLU, src::BatchSplitLU{W}, w::Int) where {W}
    n = src.n
    if dest.use_lapack
        # A large Schur complement can cross the scalar LAPACK threshold.
        # Its solve reads packed LU factors and one-based BLAS pivots.
        @inbounds for j in 1:n
            dest.lapack_ipiv[j] = src.ipiv[w, j]
            for i in 1:n
                dest.lapack_A[i, j] = ModelKit.lane(src.M[i, j], w)
            end
        end
        _apply_panel_pivots!(dest.lapack_A, src.ipiv, w, n)
        dest.nonsingular[] = src.nonsingular[w]
        return dest
    end
    dR, dI, dipiv, dinv_re, dinv_im = dest.re, dest.im, dest.ipiv, dest.inv_re, dest.inv_im
    raw = reinterpret(reshape, Float64, src.M)
    sipiv = src.ipiv
    wi = W + w
    @inbounds for j in 1:n, i in 1:n
        dR[i, j] = raw[w, i, j]
        dI[i, j] = raw[wi, i, j]
    end
    _apply_panel_pivots!(dR, sipiv, w, n)
    _apply_panel_pivots!(dI, sipiv, w, n)
    @inbounds for i in 1:n
        dipiv[i] = sipiv[w, i]
        dr, di = dR[i, i], dI[i, i]
        d = dr * dr + di * di
        if 1.0e-290 < d < 1.0e290
            dinv_re[i] = dr / d
            dinv_im[i] = -di / d
        else
            dinv_re[i] = NaN
            dinv_im[i] = NaN
        end
    end
    dest.nonsingular[] = src.nonsingular[w]
    return dest
end

# ---------------------------------------------------------------------------
# W-wide SIMD SchurLU{W}
# ---------------------------------------------------------------------------
struct BatchSchurLU{W}
    K::Int
    groups::Vector{NTuple{5, Int}}
    globals::Vector{Int}
    piv::Array{Int, 3}
    ip::Vector{ComplexVec{W}}
    m::Vector{ComplexVec{W}}
    n_mul::Vector{ComplexVec{W}}
    t::Vector{ComplexVec{W}}
    iq::Vector{ComplexVec{W}}
    w_mul::Vector{ComplexVec{W}}
    u1::Matrix{ComplexVec{W}}
    u2::Matrix{ComplexVec{W}}
    y1::Vector{ComplexVec{W}}
    y2::Vector{ComplexVec{W}}
    lu::BatchSplitLU{W}
    fallback::Vector{Bool}
    nonsingular::Vector{Bool}
    dense_lus::Vector{SplitLU}
    dense_A::Matrix{ComplexF64}
    dense_b::Vector{ComplexF64}
    dense_x::Vector{ComplexF64}
end

function BatchSchurLU{W}(p) where {W}
    groups, globals = p
    K = length(groups); n = 3K; z = zero(ComplexVec{W})
    return BatchSchurLU{W}(
        K, groups, globals, zeros(Int, W, 3, K),
        fill(z, K), fill(z, K), fill(z, K), fill(z, K), fill(z, K), fill(z, K),
        fill(z, K, K), fill(z, K, K), fill(z, K), fill(z, K),
        BatchSplitLU{W}(K), fill(false, W), fill(false, W),
        [SplitLU(n) for _ in 1:W],
        zeros(ComplexF64, n, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
    )
end

@noinline function _dense_lane_factorize!(F::BatchSchurLU{W}, A::Matrix{ComplexVec{W}}, w::Int) where {W}
    n = 3 * F.K; dA = F.dense_A
    rawA = reinterpret(reshape, Float64, A); wi = W + w
    @inbounds for j in 1:n, i in 1:n
        dA[i, j] = ComplexF64(rawA[w, i, j], rawA[wi, i, j])
    end
    F.fallback[w] = true
    factorize!(F.dense_lus[w], dA)
    F.nonsingular[w] = LinearAlgebra.issuccess(F.dense_lus[w])
    return nothing
end

@inline function _gather3(
        Aa::ComplexVec{W}, Ab::ComplexVec{W}, Ac::ComplexVec{W},
        piv::Array{Int, 3}, row::Int, i::Int, a0::Int, b0::Int
    ) where {W}
    rr = ntuple(Val(W)) do w
        @inbounds begin
            p = piv[w, row, i]
            ifelse(p == a0, Aa.r[w], ifelse(p == b0, Ab.r[w], Ac.r[w]))
        end
    end
    ri = ntuple(Val(W)) do w
        @inbounds begin
            p = piv[w, row, i]
            ifelse(p == a0, Aa.i[w], ifelse(p == b0, Ab.i[w], Ac.i[w]))
        end
    end
    return ComplexVec{W}(rr, ri)
end

function batch_factorize!(F::BatchSchurLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    K = F.K
    u1, u2, S, globals, piv = F.u1, F.u2, F.lu.M, F.globals, F.piv
    rawA = reinterpret(reshape, Float64, A)
    raw_ip = reinterpret(reshape, Float64, F.ip)
    raw_m = reinterpret(reshape, Float64, F.m)
    raw_n = reinterpret(reshape, Float64, F.n_mul)
    raw_t = reinterpret(reshape, Float64, F.t)
    raw_iq = reinterpret(reshape, Float64, F.iq)
    raw_wm = reinterpret(reshape, Float64, F.w_mul)
    fb = F.fallback
    @inbounds for w in 1:W
        fb[w] = false
    end
    @inbounds for i in 1:K
        a0, b0, c0, h, k = F.groups[i]
        for w in 1:W
            fb[w] && continue
            wi = W + w
            ok, pa, pb, pc, ipr, ipi, mr, mi, nr, ni, tr, ti, iqr, iqi, wr, wi_ = _schur_elim32(
                a0, b0, c0,
                rawA[w, a0, h], rawA[wi, a0, h],
                rawA[w, b0, h], rawA[wi, b0, h],
                rawA[w, c0, h], rawA[wi, c0, h],
                rawA[w, a0, k], rawA[wi, a0, k],
                rawA[w, b0, k], rawA[wi, b0, k],
                rawA[w, c0, k], rawA[wi, c0, k], Val(true),
            )
            if !ok
                fb[w] = true
            else
                piv[w, 1, i] = pa; piv[w, 2, i] = pb; piv[w, 3, i] = pc
                raw_ip[w, i] = ipr; raw_ip[wi, i] = ipi
                raw_m[w, i] = mr;  raw_m[wi, i] = mi
                raw_n[w, i] = nr;  raw_n[wi, i] = ni
                raw_t[w, i] = tr;  raw_t[wi, i] = ti
                raw_iq[w, i] = iqr; raw_iq[wi, i] = iqi
                raw_wm[w, i] = wr;  raw_wm[wi, i] = wi_
            end
        end
        mv, nv, wv = F.m[i], F.n_mul[i], F.w_mul[i]
        for j in 1:K
            s = globals[j]
            Aa, Ab, Ac = A[a0, s], A[b0, s], A[c0, s]
            av = _gather3(Aa, Ab, Ac, piv, 1, i, a0, b0)
            bv = _gather3(Aa, Ab, Ac, piv, 2, i, a0, b0)
            cv = _gather3(Aa, Ab, Ac, piv, 3, i, a0, b0)
            bb = _fnmadd(mv, av, bv)
            u1[j, i] = av; u2[j, i] = bb
            S[i, j] = _fnmadd(wv, bb, _fnmadd(nv, av, cv))
        end
    end
    _factor_batch_split!(F.lu)
    @inbounds for w in 1:W
        if fb[w] || !F.lu.nonsingular[w]
            _dense_lane_factorize!(F, A, w)
        else
            F.nonsingular[w] = true
        end
    end
    return F
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSchurLU{W}, B::Vector{ComplexVec{W}}) where {W}
    K = F.K
    u1, u2, y1, y2, xg, piv, fb = F.u1, F.u2, F.y1, F.y2, F.lu.xbuf, F.piv, F.fallback
    @inbounds for i in 1:K
        a0, b0, c0, _, _ = F.groups[i]
        Ba, Bb, Bc = B[a0], B[b0], B[c0]
        av = _gather3(Ba, Bb, Bc, piv, 1, i, a0, b0)
        bv = _gather3(Ba, Bb, Bc, piv, 2, i, a0, b0)
        cv = _gather3(Ba, Bb, Bc, piv, 3, i, a0, b0)
        dr = _fnmadd(F.m[i], av, bv)
        y1[i] = av; y2[i] = dr
        xg[i] = _fnmadd(F.w_mul[i], dr, _fnmadd(F.n_mul[i], av, cv))
    end
    _ldiv_batch_split_vec!(xg, F.lu)
    @inbounds for i in 1:K
        X[F.globals[i]] = xg[i]
        s1 = y1[i]
        for j in 1:K
            s1 = _fnmadd(u1[j, i], xg[j], s1)
        end
        s2 = y2[i]
        for j in 1:K
            s2 = _fnmadd(u2[j, i], xg[j], s2)
        end
        v = _cmul_vec(s2, F.iq[i])
        X[F.groups[i][5]] = v
        X[F.groups[i][4]] = _cmul_vec(_fnmadd(F.t[i], v, s1), F.ip[i])
    end
    @inbounds for w in 1:W
        fb[w] && _dense_lane_ldiv!(X, F, B, w)
    end
    return X
end

@noinline function _dense_lane_ldiv!(
        X::Vector{ComplexVec{W}}, F::BatchSchurLU{W},
        B::Vector{ComplexVec{W}}, w::Int
    ) where {W}
    n = 3 * F.K; db, dx = F.dense_b, F.dense_x
    rawB = reinterpret(reshape, Float64, B)
    rawX = reinterpret(reshape, Float64, X)
    wi = W + w
    @inbounds for i in 1:n
        db[i] = ComplexF64(rawB[w, i], rawB[wi, i])
    end
    LinearAlgebra.ldiv!(dx, F.dense_lus[w], db)
    @inbounds for i in 1:n
        rawX[w, i], rawX[wi, i] = reim(dx[i])
    end
    return nothing
end

function extract_lane!(dest::SchurLU, src::BatchSchurLU{W}, w::Int) where {W}
    if src.fallback[w]
        dest.fallback[] = true
        s = src.dense_lus[w]
        if s.use_lapack
            copyto!(dest.dense.lapack_A, s.lapack_A)
            copyto!(dest.dense.lapack_ipiv, s.lapack_ipiv)
        else
            copyto!(dest.dense.re, s.re)
            copyto!(dest.dense.im, s.im)
            copyto!(dest.dense.ipiv, s.ipiv)
            copyto!(dest.dense.inv_re, s.inv_re)
            copyto!(dest.dense.inv_im, s.inv_im)
        end
        dest.dense.nonsingular[] = s.nonsingular[]
        return dest
    end
    K = src.K
    dest.fallback[] = false
    raw_ip = reinterpret(reshape, Float64, src.ip)
    raw_m = reinterpret(reshape, Float64, src.m)
    raw_n = reinterpret(reshape, Float64, src.n_mul)
    raw_t = reinterpret(reshape, Float64, src.t)
    raw_iq = reinterpret(reshape, Float64, src.iq)
    raw_wm = reinterpret(reshape, Float64, src.w_mul)
    raw_u1 = reinterpret(reshape, Float64, src.u1)
    raw_u2 = reinterpret(reshape, Float64, src.u2)
    wi = W + w
    @inbounds for i in 1:K
        dest.piv[1, i] = src.piv[w, 1, i]
        dest.piv[2, i] = src.piv[w, 2, i]
        dest.piv[3, i] = src.piv[w, 3, i]
        dest.loc[1, i] = ComplexF64(raw_ip[w, i], raw_ip[wi, i])
        dest.loc[2, i] = ComplexF64(raw_m[w, i], raw_m[wi, i])
        dest.loc[3, i] = ComplexF64(raw_n[w, i], raw_n[wi, i])
        dest.loc[4, i] = ComplexF64(raw_t[w, i], raw_t[wi, i])
        dest.loc[5, i] = ComplexF64(raw_iq[w, i], raw_iq[wi, i])
        dest.loc[6, i] = ComplexF64(raw_wm[w, i], raw_wm[wi, i])
        for j in 1:K
            dest.u1r[j, i] = raw_u1[w, j, i]; dest.u1i[j, i] = raw_u1[wi, j, i]
            dest.u2r[j, i] = raw_u2[w, j, i]; dest.u2i[j, i] = raw_u2[wi, j, i]
        end
    end
    extract_lane!(dest.lu, src.lu, w)
    return dest
end

# Invert factored SplitLU / SplitDDLU in-place into dst (zero allocations)
function _invert_split_lu!(dst::Matrix{T}, lu, rhs::Vector{T}, block = nothing) where {T}
    n = size(dst, 1)
    LinearAlgebra.issuccess(lu) || return false
    if block !== nothing
        _inverse_columns!(dst, lu, block)
        return all(isfinite, dst)
    end
    if T === ComplexF64 && lu isa SplitLU && USE_LAPACK && n >= LAPACK_INV_MIN
        try
            _inv_matrix_lapack!(dst, lu)
            return all(isfinite, dst)
        catch err
            err isa LinearAlgebra.SingularException || rethrow()
            return false
        end
    end
    @inbounds for j in 1:n
        fill!(rhs, zero(T))
        rhs[j] = one(T)
        LinearAlgebra.ldiv!(view(dst, :, j), lu, rhs)
        for i in 1:n
            isfinite(dst[i, j]) || return false
        end
    end
    return true
end
