"""
    SplitQR(m, n; equilibrate = m == n)

Workspace for the Householder QR factorization of a complex `m × n` (`m ≥ n`) matrix
with power-of-2 row equilibration (`D_r A = Q R`) if `equilibrate = true`. Real and imaginary parts are stored
as separate `Float64` matrices so inner dot-product and rank-2 reflector update loops
vectorize cleanly over rows.
"""
struct SplitQR
    m::Int
    n::Int
    equilibrate::Bool
    re::Matrix{Float64}
    im::Matrix{Float64}
    τr::Vector{Float64}
    τi::Vector{Float64}
    invd::Vector{Float64}
    br::Vector{Float64}
    bi::Vector{Float64}
    row_scale::Vector{Float64}
    orth_res::Base.RefValue{Float64}
    nonsingular::Base.RefValue{Bool}
end

# Row scaling changes the least-squares problem of an overdetermined system. A row whose
# gradient vanishes on the variety would be blown up to norm one near it, and Newton's method
# does not converge there. Scale the rows of square systems only.
function SplitQR(m::Integer, n::Integer; equilibrate::Bool = m == n)
    mi, ni = Int(m), Int(n)
    mi >= ni >= 0 || throw(ArgumentError("SplitQR requires m >= n >= 0, got ($mi, $ni)"))
    return SplitQR(
        mi, ni, equilibrate,
        zeros(mi, ni), zeros(mi, ni),
        zeros(ni), zeros(ni), zeros(ni),
        zeros(mi), zeros(mi),
        ones(mi), Ref(0.0), Ref(false),
    )
end

Base.size(F::SplitQR) = (F.m, F.n)
LinearAlgebra.issuccess(F::SplitQR) = F.nonsingular[]
# Residual of the last least-squares solve, relative to the size of the matrix (its largest
# pivot): it does not change when the system is multiplied by a constant.
@inline orth_residual(F::SplitQR) = F.orth_res[]
@inline orth_residual(::Any) = 0.0

# Zero-extra-flop orthogonal-residual guard for overdetermined (m > n) Gauss–Newton:
# on any consistent branch u ≈ J Δx, the triangle inequality gives
#   |u_i| / (Σ_j |J_{i,j}| w_j) ≤ ‖Δx‖_w
# independent of κ, row scaling D_r, and column scaling D_c. At an off-variety least-squares
# stationary point (Jᴴ D_r² u = 0, u ≠ 0), ‖Δx‖_w → 0 while the row-normalized residual stays O(1).
@inline function _overdet_consistent_step(
        U::AbstractMatrix, u::AbstractVector, LU,
        w::Vector{Float64}, nrm::Float64, tol::Float64; endpoint::Bool = false
    )
    m, n = size(U)
    m == n && return true
    ores = orth_residual(LU)
    ores == 0.0 && return true
    min_w = Inf
    @inbounds for j in 1:n
        wj = w[j]
        wj < min_w && (min_w = wj)
    end
    ores ≤ 1.0e-12 * min_w && return true
    r_eq = 0.0
    @inbounds for i in 1:m
        ai = abs(ComplexF64(u[i]))
        ai == 0.0 && continue
        s = 0.0
        for j in 1:n
            s += abs(ComplexF64(U[i, j])) * w[j]
        end
        if s > 0.0
            ri = ai / s
            r_eq = max(r_eq, ri)
        else
            return false
        end
    end
    bound = endpoint ? max(1.0e-8, 64.0 * max(nrm, 1.0e-12)) : max(1.0e-4, 64.0 * max(nrm, tol))
    return r_eq ≤ bound
end

# Shared scalar Householder reflector algebra (used by SplitQR and BatchQR).
@inline function _householder_step_f64(ar::Float64, ai::Float64, ν::Float64)
    β = -copysign(ν, ar)
    v1r = ar - β
    v1i = ai
    v1a = muladd(v1r, v1r, v1i * v1i)
    iv1r = v1r / v1a
    iv1i = -v1i / v1a
    inv_β = 1.0 / β
    return (β, iv1r, iv1i, (β - ar) * inv_β, ai * inv_β, inv_β)
end

@inline function _qr_apply_vec!(R, I, br, bi, k::Int, m::Int, tk_r::Float64, tk_i::Float64)
    return @inbounds begin
        sr, si = br[k], bi[k]
        @simd ivdep for i in (k + 1):m
            ur, ui = R[i, k], I[i, k]
            vr, vi = br[i], bi[i]
            sr = muladd(ur, vr, muladd(ui, vi, sr))
            si = muladd(ur, vi, muladd(-ui, vr, si))
        end
        wr = muladd(tk_r, sr, -tk_i * si)
        wi = muladd(tk_r, si, tk_i * sr)
        br[k] -= wr
        bi[k] -= wi
        @simd ivdep for i in (k + 1):m
            ur, ui = R[i, k], I[i, k]
            br[i] = muladd(-ur, wr, muladd(ui, wi, br[i]))
            bi[i] = muladd(-ur, wi, muladd(-ui, wr, bi[i]))
        end
    end
end

# 1 / (largest pivot) from the inverted pivots; zeros mark singular columns.
@inline function _inv_scale(invd::AbstractVector)
    s = Inf
    @inbounds for k in eachindex(invd)
        v = abs(_lead_f64(invd[k]))
        v > 0.0 && (s = min(s, v))
    end
    return isfinite(s) ? s : 1.0
end
@inline _lead_f64(x::Number) = Float64(real(x))

# The exponent limit keeps the power of two normal. Multiplication then
# applies the same binary shift to every component of a row.
@inline _qr_row_scale(v::Float64) =
    isfinite(v) && v > 0.0 ? ldexp(1.0, clamp(-exponent(v), -950, 950)) : 1.0

function _unpack_and_equilibrate_qr!(F::SplitQR, A::AbstractMatrix{<:Complex})
    m, n = F.m, F.n
    R, I, rs = F.re, F.im, F.row_scale
    if !F.equilibrate
        @inbounds for j in 1:n, i in 1:m
            a = A[i, j]
            R[i, j] = real(a)
            I[i, j] = imag(a)
        end
        fill!(rs, 1.0)
        return F
    end
    fill!(rs, 0.0)
    @inbounds for j in 1:n
        @simd ivdep for i in 1:m
            a = A[i, j]
            R[i, j] = real(a)
            I[i, j] = imag(a)
            rs[i] = max(rs[i], abs(R[i, j]), abs(I[i, j]))
        end
    end
    @inbounds for i in 1:m
        rs[i] = _qr_row_scale(rs[i])
    end
    @inbounds for j in 1:n
        @simd ivdep for i in 1:m
            R[i, j] *= rs[i]
            I[i, j] *= rs[i]
        end
    end
    return F
end

@noinline function _qr_reflector_safe!(R, I, τr, τi, invd, k::Int, m::Int)
    @inbounds begin
        mmax = 0.0
        for i in k:m
            v = max(abs(R[i, k]), abs(I[i, k]))
            if !isfinite(v)
                τr[k] = 0.0; τi[k] = 0.0; invd[k] = 0.0
                return false
            end
            v > mmax && (mmax = v)
        end
        if mmax == 0.0
            τr[k] = 0.0; τi[k] = 0.0; invd[k] = 0.0
            return false
        end
        sh = -exponent(mmax)
        s = 0.0
        for i in k:m
            rr = ldexp(R[i, k], sh)
            ii = ldexp(I[i, k], sh)
            s = muladd(rr, rr, muladd(ii, ii, s))
        end
        β_s, iv1r, iv1i, tr, ti, inv_β_s =
            _householder_step_f64(ldexp(R[k, k], sh), ldexp(I[k, k], sh), sqrt(s))
        for i in (k + 1):m
            rr = ldexp(R[i, k], sh)
            ii = ldexp(I[i, k], sh)
            R[i, k] = muladd(rr, iv1r, -ii * iv1i)
            I[i, k] = muladd(rr, iv1i, ii * iv1r)
        end
        β = ldexp(β_s, -sh)
        inv_β = ldexp(inv_β_s, sh)
        if !isfinite(β) || !isfinite(inv_β)
            τr[k] = 0.0; τi[k] = 0.0; invd[k] = 0.0
            return false
        end
        R[k, k] = β; I[k, k] = 0.0
        τr[k] = tr; τi[k] = ti; invd[k] = inv_β
    end
    return true
end

function factorize!(F::SplitQR, A::AbstractMatrix{<:Complex})
    m, n = F.m, F.n
    size(A) == (m, n) || _la_dimension_error("expected a ", m, " × ", n, " matrix, got ", size(A))
    n == 0 && (F.nonsingular[] = true; F.orth_res[] = 0.0; return F)
    _unpack_and_equilibrate_qr!(F, A)
    return _factorize_split_qr_inplace!(F)
end

function _factorize_split_qr_inplace!(F::SplitQR)
    m, n = F.m, F.n
    R, I = F.re, F.im
    τr, τi, invd = F.τr, F.τi, F.invd
    nonsingular = true
    @inbounds for k in 1:n
        s = 0.0
        @simd ivdep for i in k:m
            rr = R[i, k]; ii = I[i, k]
            s = muladd(rr, rr, muladd(ii, ii, s))
        end
        if 1.0e-290 < s < 1.0e290
            β, iv1r, iv1i, tr, ti, inv_β = _householder_step_f64(R[k, k], I[k, k], sqrt(s))
            @simd ivdep for i in (k + 1):m
                rr, ii = R[i, k], I[i, k]
                R[i, k] = muladd(rr, iv1r, -ii * iv1i)
                I[i, k] = muladd(rr, iv1i, ii * iv1r)
            end
            R[k, k] = β; I[k, k] = 0.0
            τr[k] = tr; τi[k] = ti; invd[k] = inv_β
        else
            if !_qr_reflector_safe!(R, I, τr, τi, invd, k, m)
                nonsingular = false
                continue
            end
        end

        tk_r, tk_i = τr[k], τi[k]
        j = k + 1
        while j + 3 <= n
            s1r, s1i = R[k, j], I[k, j]
            s2r, s2i = R[k, j + 1], I[k, j + 1]
            s3r, s3i = R[k, j + 2], I[k, j + 2]
            s4r, s4i = R[k, j + 3], I[k, j + 3]
            @simd ivdep for i in (k + 1):m
                ur, ui = R[i, k], I[i, k]
                a1r, a1i = R[i, j], I[i, j]
                a2r, a2i = R[i, j + 1], I[i, j + 1]
                a3r, a3i = R[i, j + 2], I[i, j + 2]
                a4r, a4i = R[i, j + 3], I[i, j + 3]
                s1r = muladd(ur, a1r, muladd(ui, a1i, s1r))
                s1i = muladd(ur, a1i, muladd(-ui, a1r, s1i))
                s2r = muladd(ur, a2r, muladd(ui, a2i, s2r))
                s2i = muladd(ur, a2i, muladd(-ui, a2r, s2i))
                s3r = muladd(ur, a3r, muladd(ui, a3i, s3r))
                s3i = muladd(ur, a3i, muladd(-ui, a3r, s3i))
                s4r = muladd(ur, a4r, muladd(ui, a4i, s4r))
                s4i = muladd(ur, a4i, muladd(-ui, a4r, s4i))
            end
            w1r = muladd(tk_r, s1r, -tk_i * s1i); w1i = muladd(tk_r, s1i, tk_i * s1r)
            w2r = muladd(tk_r, s2r, -tk_i * s2i); w2i = muladd(tk_r, s2i, tk_i * s2r)
            w3r = muladd(tk_r, s3r, -tk_i * s3i); w3i = muladd(tk_r, s3i, tk_i * s3r)
            w4r = muladd(tk_r, s4r, -tk_i * s4i); w4i = muladd(tk_r, s4i, tk_i * s4r)
            R[k, j] -= w1r; I[k, j] -= w1i
            R[k, j + 1] -= w2r; I[k, j + 1] -= w2i
            R[k, j + 2] -= w3r; I[k, j + 2] -= w3i
            R[k, j + 3] -= w4r; I[k, j + 3] -= w4i
            @simd ivdep for i in (k + 1):m
                ur, ui = R[i, k], I[i, k]
                R[i, j] = muladd(-ur, w1r, muladd(ui, w1i, R[i, j]))
                I[i, j] = muladd(-ur, w1i, muladd(-ui, w1r, I[i, j]))
                R[i, j + 1] = muladd(-ur, w2r, muladd(ui, w2i, R[i, j + 1]))
                I[i, j + 1] = muladd(-ur, w2i, muladd(-ui, w2r, I[i, j + 1]))
                R[i, j + 2] = muladd(-ur, w3r, muladd(ui, w3i, R[i, j + 2]))
                I[i, j + 2] = muladd(-ur, w3i, muladd(-ui, w3r, I[i, j + 2]))
                R[i, j + 3] = muladd(-ur, w4r, muladd(ui, w4i, R[i, j + 3]))
                I[i, j + 3] = muladd(-ur, w4i, muladd(-ui, w4r, I[i, j + 3]))
            end
            j += 4
        end
        while j + 1 <= n
            s1r, s1i = R[k, j], I[k, j]
            s2r, s2i = R[k, j + 1], I[k, j + 1]
            @simd ivdep for i in (k + 1):m
                ur, ui = R[i, k], I[i, k]
                a1r, a1i = R[i, j], I[i, j]
                a2r, a2i = R[i, j + 1], I[i, j + 1]
                s1r = muladd(ur, a1r, muladd(ui, a1i, s1r))
                s1i = muladd(ur, a1i, muladd(-ui, a1r, s1i))
                s2r = muladd(ur, a2r, muladd(ui, a2i, s2r))
                s2i = muladd(ur, a2i, muladd(-ui, a2r, s2i))
            end
            w1r = muladd(tk_r, s1r, -tk_i * s1i); w1i = muladd(tk_r, s1i, tk_i * s1r)
            w2r = muladd(tk_r, s2r, -tk_i * s2i); w2i = muladd(tk_r, s2i, tk_i * s2r)
            R[k, j] -= w1r; I[k, j] -= w1i
            R[k, j + 1] -= w2r; I[k, j + 1] -= w2i
            @simd ivdep for i in (k + 1):m
                ur, ui = R[i, k], I[i, k]
                R[i, j] = muladd(-ur, w1r, muladd(ui, w1i, R[i, j]))
                I[i, j] = muladd(-ur, w1i, muladd(-ui, w1r, I[i, j]))
                R[i, j + 1] = muladd(-ur, w2r, muladd(ui, w2i, R[i, j + 1]))
                I[i, j + 1] = muladd(-ur, w2i, muladd(-ui, w2r, I[i, j + 1]))
            end
            j += 2
        end
        if j == n
            _qr_apply_vec!(R, I, view(R, :, j), view(I, :, j), k, m, tk_r, tk_i)
        end
    end
    F.nonsingular[] = nonsingular
    F.orth_res[] = 0.0
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::SplitQR, b::AbstractVector)
    m, n = F.m, F.n
    length(b) == m || _la_dimension_error("expected RHS of length ", m, ", got ", length(b))
    length(x) == n || _la_dimension_error("expected output of length ", n, ", got ", length(x))
    R, I = F.re, F.im
    τr, τi, invd = F.τr, F.τi, F.invd
    br, bi, rs = F.br, F.bi, F.row_scale
    @inbounds begin
        for i in 1:m
            sc = rs[i]
            bi_val = b[i]
            br[i] = sc * real(bi_val)
            bi[i] = sc * imag(bi_val)
        end
        for k in 1:n
            _qr_apply_vec!(R, I, br, bi, k, m, τr[k], τi[k])
        end
        ores = 0.0
        for i in (n + 1):m
            v = hypot(br[i], bi[i])
            ores = max(ores, v)
        end
        F.orth_res[] = ores * _inv_scale(invd)
        for j in n:-1:1
            id = invd[j]
            yr = br[j] * id; yi = bi[j] * id
            br[j] = yr; bi[j] = yi
            @simd ivdep for i in 1:(j - 1)
                ur, ui = R[i, j], I[i, j]
                br[i] = muladd(-ur, yr, muladd(ui, yi, br[i]))
                bi[i] = muladd(-ur, yi, muladd(-ui, yr, bi[i]))
            end
        end
        for i in 1:n
            x[i] = complex(br[i], bi[i])
        end
    end
    return x
end

function ldiv_adjoint!(y::AbstractVector{<:Complex}, F::SplitQR, ξ::AbstractVector)
    m, n = F.m, F.n
    length(ξ) == n || _la_dimension_error("expected input of length ", n, ", got ", length(ξ))
    length(y) == m || _la_dimension_error("expected output of length ", m, ", got ", length(y))
    R, I = F.re, F.im
    τr, τi, invd = F.τr, F.τi, F.invd
    br, bi, rs = F.br, F.bi, F.row_scale
    @inbounds begin
        for j in 1:n
            v = ξ[j]
            sr, si = real(v), imag(v)
            for k in 1:(j - 1)
                ur, ui = R[k, j], I[k, j]
                zr, zi = br[k], bi[k]
                sr = muladd(-ur, zr, muladd(-ui, zi, sr))
                si = muladd(-ur, zi, muladd(ui, zr, si))
            end
            id = invd[j]
            br[j] = sr * id; bi[j] = si * id
        end
        for i in (n + 1):m
            br[i] = 0.0; bi[i] = 0.0
        end
        for k in n:-1:1
            _qr_apply_vec!(R, I, br, bi, k, m, τr[k], -τi[k])
        end
        for i in 1:m
            sc = rs[i]
            y[i] = complex(sc * br[i], sc * bi[i])
        end
    end
    return y
end
