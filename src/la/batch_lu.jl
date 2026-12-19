# W-wide cross-path SIMD LU factorizations (`BatchSplitLU{W}` and `BatchSchurLU{W}`).

using .ModelKit: ComplexVec, ComplexVec8

# Exact FMA ordering matching `SplitLU` (`muladd(-ar, br, muladd(ai, bi, cr))`).
@inline function _fnmadd(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i; br, bi = b.r, b.i; cr, ci = c.r, c.i
    ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(-ar[w], br[w], muladd(ai[w], bi[w], cr[w]))), Val(W)),
        ntuple(w -> @inbounds(muladd(-ar[w], bi[w], muladd(-ai[w], br[w], ci[w]))), Val(W)),
    )
end
@inline function _cmul_vec(a::ComplexVec{W}, b::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i; br, bi = b.r, b.i
    ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(ar[w], br[w], -ai[w] * bi[w])), Val(W)),
        ntuple(w -> @inbounds(muladd(ar[w], bi[w],  ai[w] * br[w])), Val(W)),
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
    ModelKit._pack_cvec(ntuple(w ->
        ComplexF64(_cdiv_cached(y.r[w], y.i[w], ir, ii, ar, ai)...), Val(8)))
end

@inline function _inverse_div(y::ComplexVec8, ir, ii, ar, ai)
    q = _cmul_vec(y, ComplexVec8(complex(ir, ii)))
    # Use the same fallback as _cdiv_cached for small or nonfinite quotients.
    ok = true
    @inbounds for w = 1:8
        ok &= isfinite(q.r[w]) & isfinite(q.i[w]) &
            ((abs(q.r[w]) > 1e-290) | (abs(q.i[w]) > 1e-290) | ((y.r[w] == 0) & (y.i[w] == 0)))
    end
    ok ? q : _inverse_div_safe(y, ir, ii, ar, ai)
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
    @inbounds for i = 1:n
        perm[i] = i
    end
    @inbounds for i = 1:n
        p = F.ipiv[i]
        perm[i], perm[p] = perm[p], perm[i]
    end
    @inbounds for first_col = 1:8:n
        width = min(n - first_col + 1, 8)
        fill!(x, zero(ComplexVec8))
        for t = 1:width
            x[first_col + t - 1] = ComplexVec8(ntuple(w -> Float64(w == t), Val(8)), zero(ComplexVec8).i)
        end
        for j = first_col:n-1
            xj = x[j]
            for i = j+1:n
                x[i] = _fnmadd(ComplexVec8(complex(R[i, j], I[i, j])), xj, x[i])
            end
        end
        for j = n:-1:1
            y = _inverse_div(x[j], F.inv_re[j], F.inv_im[j], R[j, j], I[j, j])
            x[j] = y
            for i = 1:j-1
                x[i] = _fnmadd(ComplexVec8(complex(R[i, j], I[i, j])), y, x[i])
            end
        end
        for i = 1:n, t = 1:width
            C[i, perm[first_col + t - 1]] = ModelKit.lane(x[i], t)
        end
    end
    C
end

# ---------------------------------------------------------------------------
# W-wide SIMD SplitLU (`BatchSplitLU{W}`)
# ---------------------------------------------------------------------------
struct BatchSplitLU{W}
    n::Int
    M::Matrix{ComplexVec{W}}       # (n, n) LU factors with panel-local pivots in L
    ipiv::Matrix{Int}              # (W, n) per-lane pivot rows
    invd::Vector{ComplexVec{W}}    # (n,) cached 1 / U[k, k] for division-free solves
    xbuf::Vector{ComplexVec{W}}    # (n,) scratch solve vector
    nonsingular::Vector{Bool}      # (W,)
end

function BatchSplitLU{W}(n::Int) where {W}
    z = zero(ComplexVec{W})
    BatchSplitLU{W}(n, fill(z, n, n), zeros(Int, W, n), fill(z, n), fill(z, n), fill(false, W))
end

# Keep earlier columns of L in the row order of their two-column panel.
# Apply subsequent pivots to the right-hand side during the forward solve.
@inline _batch_panel_start(k) = isodd(k) ? k : k - 1

@inline function _batch_swap_rows!(raw, k, p, n, w, W)
    p == k && return
    wi = W + w
    @inbounds for j = _batch_panel_start(k):n
        raw[w, k, j],  raw[w, p, j]  = raw[w, p, j],  raw[w, k, j]
        raw[wi, k, j], raw[wi, p, j] = raw[wi, p, j], raw[wi, k, j]
    end
    nothing
end

@noinline function _batch_pivot_lane_safe!(raw, raw_invd, ipiv, ok, k, n, w, W)
    wi = W + w
    @inbounds begin
        p = k
        mmax = max(abs(raw[w, k, k]), abs(raw[wi, k, k]))
        for i = k+1:n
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
        _batch_swap_rows!(raw, k, p, n, w, W)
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
    nothing
end

# Keep each lane's pivot and squared magnitude in registers. A tie keeps the first row.
@inline function _batch_pivot_step(kp, amax, a, i, ::Val{W}) where {W}
    rows = ntuple(w -> ifelse(a[w] > amax[w], i, kp[w]), Val(W))
    mags = ntuple(w -> ifelse(a[w] > amax[w], a[w], amax[w]), Val(W))
    rows, mags
end

@inline function _batch_pivot_column!(F::BatchSplitLU{W}, k::Int) where {W}
    n, M, ipiv, invd = F.n, F.M, F.ipiv, F.invd
    raw = reinterpret(reshape, Float64, M)
    @inbounds begin
        kp = ntuple(_ -> k, Val(W))
        amax = abs2(M[k, k])
        for i = k+1:n
            kp, amax = _batch_pivot_step(kp, amax, abs2(M[i, k]), i, Val(W))
        end
        if all(a -> 1e-290 < a < 1e290, amax)
            for w = 1:W
                ipiv[w, k] = kp[w]
            end
            for w = 1:W
                _batch_swap_rows!(raw, k, kp[w], n, w, W)
            end
            z = M[k, k]
            invd[k] = ComplexVec{W}(ModelKit._vdiv(z.r, amax), ModelKit._vdiv(ModelKit._vneg(z.i), amax))
        else
            raw_invd = reinterpret(reshape, Float64, invd)
            for w = 1:W
                am = amax[w]
                if 1e-290 < am < 1e290
                    ipiv[w, k] = kp[w]
                    _batch_swap_rows!(raw, k, kp[w], n, w, W)
                    raw_invd[w, k] = raw[w, k, k] / am
                    raw_invd[W + w, k] = -raw[W + w, k, k] / am
                else
                    _batch_pivot_lane_safe!(raw, raw_invd, ipiv, F.nonsingular, k, n, w, W)
                end
            end
        end
        invp = invd[k]
        for i = k+1:n
            M[i, k] = _cmul_vec(M[i, k], invp)
        end
    end
    nothing
end

function _factorize_batch_split_inplace!(F::BatchSplitLU)
    n, M = F.n, F.M
    fill!(F.nonsingular, true)
    @inbounds begin
        for k = 1:n
            _batch_pivot_column!(F, k)
            j = k + 1
            while j + 1 ≤ n
                b1 = M[k, j]; b2 = M[k, j + 1]
                for i = k+1:n
                    l = M[i, k]
                    M[i, j]     = _fnmadd(l, b1, M[i, j])
                    M[i, j + 1] = _fnmadd(l, b2, M[i, j + 1])
                end
                j += 2
            end
            if j == n
                b1 = M[k, j]
                for i = k+1:n
                    M[i, j] = _fnmadd(M[i, k], b1, M[i, j])
                end
            end
        end
    end
    F
end

# Resolve two pivots before updating the remaining columns. Keep the two
# subtractions in the same order as in the single-pivot loop.
function _factorize_batch_rank2_inplace!(F::BatchSplitLU)
    n, M = F.n, F.M
    fill!(F.nonsingular, true)
    @inbounds for k = 1:2:n
        _batch_pivot_column!(F, k)
        k == n && break
        b = M[k, k + 1]
        for i = k+1:n
            M[i, k + 1] = _fnmadd(M[i, k], b, M[i, k + 1])
        end
        _batch_pivot_column!(F, k + 1)
        # The second pivot can move the multiplier in column k.
        p = M[k + 1, k]
        for j = k+2:n
            u = M[k, j]
            v = _fnmadd(p, u, M[k + 1, j])
            M[k + 1, j] = v
            for i = k+2:n
                M[i, j] = _fnmadd(M[i, k + 1], v, _fnmadd(M[i, k], u, M[i, j]))
            end
        end
    end
    F
end

const BATCH_RANK2_LU_MIN = 10

function batch_factorize!(F::BatchSplitLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    copyto!(F.M, A)
    _factor_batch_split!(F)
end

@inline function _factor_batch_split!(F::BatchSplitLU)
    F.n >= BATCH_RANK2_LU_MIN ? _factorize_batch_rank2_inplace!(F) : _factorize_batch_split_inplace!(F)
end

function _ldiv_batch_split_vec!(X::Vector{ComplexVec{W}}, F::BatchSplitLU{W}) where {W}
    n, M, ipiv, invd = F.n, F.M, F.ipiv, F.invd
    raw_x = reinterpret(reshape, Float64, X)
    @inbounds begin
        j = 1
        while j < n
            # The second pivot also permutes the first column of this panel.
            for i = j:min(j + 1, n - 1)
                for w = 1:W
                    p = ipiv[w, i]
                    wi = W + w
                    raw_x[w, i],  raw_x[w, p]  = raw_x[w, p],  raw_x[w, i]
                    raw_x[wi, i], raw_x[wi, p] = raw_x[wi, p], raw_x[wi, i]
                end
            end
            b1 = X[j]
            b2 = _fnmadd(M[j + 1, j], b1, X[j + 1])
            X[j + 1] = b2
            for i = j+2:n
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
            for i = 1:j-2
                X[i] = _fnmadd(M[i, j - 1], y2, _fnmadd(M[i, j], y1, X[i]))
            end
            j -= 2
        end
    end
    X
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSplitLU{W}, B::Vector{ComplexVec{W}}) where {W}
    X === B || copyto!(X, B)
    _ldiv_batch_split_vec!(X, F)
end

# Scalar solvers expect all row swaps to have been applied to L.
function _apply_panel_pivots!(A, ipiv, w, n)
    @inbounds for k = 3:n-1
        p = ipiv[w, k]
        p == k && continue
        for j = 1:(_batch_panel_start(k) - 1)
            A[k, j], A[p, j] = A[p, j], A[k, j]
        end
    end
    nothing
end

function extract_lane!(dest::SplitLU, src::BatchSplitLU{W}, w::Int) where {W}
    n = src.n
    if dest.use_lapack
        # A large Schur complement can cross the scalar LAPACK threshold.
        # Its solve reads packed LU factors and one-based BLAS pivots.
        @inbounds for j = 1:n
            dest.lapack_ipiv[j] = src.ipiv[w, j]
            for i = 1:n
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
    @inbounds for j = 1:n, i = 1:n
        dR[i, j] = raw[w, i, j]
        dI[i, j] = raw[wi, i, j]
    end
    _apply_panel_pivots!(dR, sipiv, w, n)
    _apply_panel_pivots!(dI, sipiv, w, n)
    @inbounds for i = 1:n
        dipiv[i] = sipiv[w, i]
        dr, di = dR[i, i], dI[i, i]
        d = dr * dr + di * di
        if 1e-290 < d < 1e290
            dinv_re[i] = dr / d
            dinv_im[i] = -di / d
        else
            dinv_re[i] = NaN
            dinv_im[i] = NaN
        end
    end
    dest.nonsingular[] = src.nonsingular[w]
    dest
end

# ---------------------------------------------------------------------------
# W-wide SIMD SchurLU{W}
# ---------------------------------------------------------------------------
struct BatchSchurLU{W}
    K::Int
    groups::Vector{NTuple{5,Int}}
    globals::Vector{Int}
    piv::Array{Int,3}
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
    BatchSchurLU{W}(
        K, groups, globals, zeros(Int, W, 3, K),
        fill(z, K), fill(z, K), fill(z, K), fill(z, K), fill(z, K), fill(z, K),
        fill(z, K, K), fill(z, K, K), fill(z, K), fill(z, K),
        BatchSplitLU{W}(K), fill(false, W), fill(false, W),
        [SplitLU(n) for _ = 1:W],
        zeros(ComplexF64, n, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
    )
end

@noinline function _dense_lane_factorize!(F::BatchSchurLU{W}, A::Matrix{ComplexVec{W}}, w::Int) where {W}
    n = 3 * F.K; dA = F.dense_A
    rawA = reinterpret(reshape, Float64, A); wi = W + w
    @inbounds for j = 1:n, i = 1:n
        dA[i, j] = ComplexF64(rawA[w, i, j], rawA[wi, i, j])
    end
    F.fallback[w] = true
    factorize!(F.dense_lus[w], dA)
    F.nonsingular[w] = LinearAlgebra.issuccess(F.dense_lus[w])
    nothing
end

@inline function _gather3(Aa::ComplexVec{W}, Ab::ComplexVec{W}, Ac::ComplexVec{W},
        piv::Array{Int,3}, row::Int, i::Int, a0::Int, b0::Int) where {W}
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
    ComplexVec{W}(rr, ri)
end

function batch_factorize!(F::BatchSchurLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    K = F.K
    u1, u2, S, globals, piv = F.u1, F.u2, F.lu.M, F.globals, F.piv
    rawA   = reinterpret(reshape, Float64, A)
    raw_ip = reinterpret(reshape, Float64, F.ip)
    raw_m  = reinterpret(reshape, Float64, F.m)
    raw_n  = reinterpret(reshape, Float64, F.n_mul)
    raw_t  = reinterpret(reshape, Float64, F.t)
    raw_iq = reinterpret(reshape, Float64, F.iq)
    raw_wm = reinterpret(reshape, Float64, F.w_mul)
    fb = F.fallback
    @inbounds for w = 1:W
        fb[w] = false
    end
    @inbounds for i = 1:K
        a0, b0, c0, h, k = F.groups[i]
        for w = 1:W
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
                raw_m[w, i]  = mr;  raw_m[wi, i]  = mi
                raw_n[w, i]  = nr;  raw_n[wi, i]  = ni
                raw_t[w, i]  = tr;  raw_t[wi, i]  = ti
                raw_iq[w, i] = iqr; raw_iq[wi, i] = iqi
                raw_wm[w, i] = wr;  raw_wm[wi, i] = wi_
            end
        end
        mv, nv, wv = F.m[i], F.n_mul[i], F.w_mul[i]
        for j = 1:K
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
    _factorize_batch_split_inplace!(F.lu)
    @inbounds for w = 1:W
        if fb[w] || !F.lu.nonsingular[w]
            _dense_lane_factorize!(F, A, w)
        else
            F.nonsingular[w] = true
        end
    end
    F
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSchurLU{W}, B::Vector{ComplexVec{W}}) where {W}
    K = F.K
    u1, u2, y1, y2, xg, piv, fb = F.u1, F.u2, F.y1, F.y2, F.lu.xbuf, F.piv, F.fallback
    @inbounds for i = 1:K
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
    @inbounds for i = 1:K
        X[F.globals[i]] = xg[i]
        s1, s2 = y1[i], y2[i]
        for j = 1:K
            g = xg[j]
            s1 = _fnmadd(u1[j, i], g, s1)
            s2 = _fnmadd(u2[j, i], g, s2)
        end
        v = _cmul_vec(s2, F.iq[i])
        X[F.groups[i][5]] = v
        X[F.groups[i][4]] = _cmul_vec(_fnmadd(F.t[i], v, s1), F.ip[i])
    end
    @inbounds for w = 1:W
        fb[w] && _dense_lane_ldiv!(X, F, B, w)
    end
    X
end

@noinline function _dense_lane_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSchurLU{W},
        B::Vector{ComplexVec{W}}, w::Int) where {W}
    n = 3 * F.K; db, dx = F.dense_b, F.dense_x
    rawB = reinterpret(reshape, Float64, B)
    rawX = reinterpret(reshape, Float64, X)
    wi = W + w
    @inbounds for i = 1:n
        db[i] = ComplexF64(rawB[w, i], rawB[wi, i])
    end
    LinearAlgebra.ldiv!(dx, F.dense_lus[w], db)
    @inbounds for i = 1:n
        rawX[w, i], rawX[wi, i] = reim(dx[i])
    end
    nothing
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
    raw_m  = reinterpret(reshape, Float64, src.m)
    raw_n  = reinterpret(reshape, Float64, src.n_mul)
    raw_t  = reinterpret(reshape, Float64, src.t)
    raw_iq = reinterpret(reshape, Float64, src.iq)
    raw_wm = reinterpret(reshape, Float64, src.w_mul)
    raw_u1 = reinterpret(reshape, Float64, src.u1)
    raw_u2 = reinterpret(reshape, Float64, src.u2)
    wi = W + w
    @inbounds for i = 1:K
        dest.piv[1, i] = src.piv[w, 1, i]
        dest.piv[2, i] = src.piv[w, 2, i]
        dest.piv[3, i] = src.piv[w, 3, i]
        dest.loc[1, i] = ComplexF64(raw_ip[w, i], raw_ip[wi, i])
        dest.loc[2, i] = ComplexF64(raw_m[w, i],  raw_m[wi, i])
        dest.loc[3, i] = ComplexF64(raw_n[w, i],  raw_n[wi, i])
        dest.loc[4, i] = ComplexF64(raw_t[w, i],  raw_t[wi, i])
        dest.loc[5, i] = ComplexF64(raw_iq[w, i], raw_iq[wi, i])
        dest.loc[6, i] = ComplexF64(raw_wm[w, i], raw_wm[wi, i])
        for j = 1:K
            dest.u1r[j, i] = raw_u1[w, j, i]; dest.u1i[j, i] = raw_u1[wi, j, i]
            dest.u2r[j, i] = raw_u2[w, j, i]; dest.u2i[j, i] = raw_u2[wi, j, i]
        end
    end
    extract_lane!(dest.lu, src.lu, w)
    dest
end
