# Extended-precision LU (`ExtendedLU{E}`, `SplitDDLU`) unified via storage traits,
# plus shared LU contract helpers (`ldiv_adjoint!`, `inv_matrix!`, `condest_1norm!`).

_lead_abs2(z::Complex) = abs2(ComplexF64(z))

# Bit-exact power-of-2 scaling for extended-precision scalars (preserves all limbs).
@inline function _ldexp_mf(x::Float64x2, k::Int)
    a, b = x._limbs
    return Float64x2((ldexp(a, k), ldexp(b, k)))
end
@inline function _ldexp_mf(x::Float64x4, k::Int)
    a, b, c, d = x._limbs
    return Float64x4((ldexp(a, k), ldexp(b, k), ldexp(c, k), ldexp(d, k)))
end
@inline _ldexp_mf(x::AbstractFloat, k::Int) = ldexp(x, k)
@inline _ldexp_ext(z::Complex, k::Int) = Complex(_ldexp_mf(real(z), k), _ldexp_mf(imag(z), k))

# Lower `|z|²` threshold keeping all lower limbs strictly normal during `abs2(z)`.
@inline _ext_safe_lo(::Type{ComplexDF64}) = 1.0e-290
@inline _ext_safe_lo(::Type{ComplexQD}) = 1.0e-250
@inline _ext_safe_lo(::Type) = 1.0e-250

@noinline function _ext_div_safe(w::Complex, z::Complex)
    wm = max(abs(Float64(real(w))), abs(Float64(imag(w))))
    zm = max(abs(Float64(real(z))), abs(Float64(imag(z))))
    (zm == 0.0 || !isfinite(zm) || !isfinite(wm)) && return w / z
    wm == 0.0 && return zero(w)
    sh_w = -exponent(wm)
    sh_z = -exponent(zm)
    return _ldexp_ext(_ldexp_ext(w, sh_w) / _ldexp_ext(z, sh_z), sh_z - sh_w)
end

@inline function _ext_div(w::E, z::E) where {E <: Complex}
    lo = _ext_safe_lo(E)
    zr, zi = Float64(real(z)), Float64(imag(z))
    wr, wi = Float64(real(w)), Float64(imag(w))
    za = zr * zr + zi * zi
    wa = wr * wr + wi * wi
    if (lo < za < 1.0e290) && ((wr == 0.0 && wi == 0.0) || (lo < wa < 1.0e290))
        return w / z
    end
    return _ext_div_safe(w, z)
end

# ---------------------------------------------------------------------------
# Storage traits shared by `ExtLU` (here) and `ExtQR` (`extended_qr.jl`):
#   - `_PlainExtMat{E}` / `_PlainExtVec{E}`: plain `Matrix{E}` / `Vector{E}` (QD or DD)
#   - `_SplitDDMat` / `_SplitDDVec`: 4-limb SoA `Float64` arrays with `@simd ivdep` + `dd_submul_limbs`
# ---------------------------------------------------------------------------
struct _PlainExtMat{E}
    A::Matrix{E}
end
_PlainExtMat{E}(m::Integer, n::Integer) where {E} = _PlainExtMat{E}(zeros(E, m, n))

struct _PlainExtVec{E}
    v::Vector{E}
end
_PlainExtVec{E}(n::Integer) where {E} = _PlainExtVec{E}(zeros(E, n))

struct _SplitDDMat
    rh::Matrix{Float64}
    rl::Matrix{Float64}
    ih::Matrix{Float64}
    il::Matrix{Float64}
end
_SplitDDMat(m::Integer, n::Integer) = _SplitDDMat(zeros(m, n), zeros(m, n), zeros(m, n), zeros(m, n))

struct _SplitDDVec
    rh::Vector{Float64}
    rl::Vector{Float64}
    ih::Vector{Float64}
    il::Vector{Float64}
end
_SplitDDVec(n::Integer) = _SplitDDVec(zeros(n), zeros(n), zeros(n), zeros(n))

# Matrix primitives
@inline _ext_size(M::_PlainExtMat) = size(M.A)
@inline _ext_size(M::_SplitDDMat) = size(M.rh)
@inline _ext_get(M::_PlainExtMat, i::Int, j::Int) = @inbounds M.A[i, j]
@inline _ext_get(M::_SplitDDMat, i::Int, j::Int) =
    @inbounds dd_complex(M.rh[i, j], M.rl[i, j], M.ih[i, j], M.il[i, j])
@inline _ext_set!(M::_PlainExtMat, i::Int, j::Int, z) = (@inbounds M.A[i, j] = z; nothing)
@inline function _ext_set!(M::_SplitDDMat, i::Int, j::Int, z::ComplexDF64)
    @inbounds M.rh[i, j], M.rl[i, j], M.ih[i, j], M.il[i, j] = dd_limbs(z)
    return nothing
end
@inline _ext_lead_abs2(M::_PlainExtMat, i::Int, j::Int) = @inbounds _lead_abs2(M.A[i, j])
@inline _ext_lead_abs2(M::_SplitDDMat, i::Int, j::Int) = @inbounds M.rh[i, j]^2 + M.ih[i, j]^2
@inline function _ext_lead_max(M::_PlainExtMat, i::Int, j::Int)
    @inbounds z = M.A[i, j]
    return max(abs(Float64(real(z))), abs(Float64(imag(z))))
end
@inline _ext_lead_max(M::_SplitDDMat, i::Int, j::Int) =
    @inbounds max(abs(M.rh[i, j]), abs(M.ih[i, j]))

@inline _ext_load!(M::_PlainExtMat, A::AbstractMatrix) = (copyto!(M.A, A); nothing)
@inline function _ext_load!(M::_SplitDDMat, A::AbstractMatrix)
    m, n = size(M.rh)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds for j in 1:n, i in 1:m
        RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_limbs(ComplexDF64(A[i, j]))
    end
    return nothing
end
@inline function _ext_load_cperm!(M::_PlainExtMat, A::AbstractMatrix, cperm::Vector{Int})
    m, n = size(M.A)
    dst = M.A
    @inbounds for j in 1:n
        cj = cperm[j]
        for i in 1:m
            dst[i, j] = A[i, cj]
        end
    end
    return nothing
end
@inline function _ext_load_cperm!(M::_SplitDDMat, A::AbstractMatrix, cperm::Vector{Int})
    m, n = size(M.rh)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds for j in 1:n
        cj = cperm[j]
        for i in 1:m
            RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_limbs(ComplexDF64(A[i, cj]))
        end
    end
    return nothing
end

@inline function _ext_swap_rows!(M::_PlainExtMat, k::Int, kp::Int, n::Int)
    A = M.A
    return @inbounds for j in 1:n
        A[k, j], A[kp, j] = A[kp, j], A[k, j]
    end
end
@inline function _ext_swap_rows!(M::_SplitDDMat, k::Int, kp::Int, n::Int)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    return @inbounds for j in 1:n
        RH[k, j], RH[kp, j] = RH[kp, j], RH[k, j]
        RL[k, j], RL[kp, j] = RL[kp, j], RL[k, j]
        IH[k, j], IH[kp, j] = IH[kp, j], IH[k, j]
        IL[k, j], IL[kp, j] = IL[kp, j], IL[k, j]
    end
end

@inline function _ext_scale_col!(M::_PlainExtMat, k::Int, d, m::Int)
    A = M.A
    return @inbounds for i in (k + 1):m
        A[i, k] = ModelKit.op_mul(A[i, k], d)
    end
end
@inline function _ext_scale_col!(M::_SplitDDMat, k::Int, d::ComplexDF64, m::Int)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    return @inbounds @simd ivdep for i in (k + 1):m
        RH[i, k], RL[i, k], IH[i, k], IL[i, k] =
            dd_limbs(ModelKit.op_mul(dd_complex(RH[i, k], RL[i, k], IH[i, k], IL[i, k]), d))
    end
end

@inline function _ext_submul_col!(M::_PlainExtMat, k::Int, j::Int, n::Int)
    A = M.A
    @inbounds begin
        b = A[k, j]
        iszero(b) && return nothing
        for i in (k + 1):n
            A[i, j] = ModelKit.op_submul(A[i, k], b, A[i, j])
        end
    end
    return nothing
end
@inline function _ext_submul_col_nz!(M::_PlainExtMat, k::Int, j::Int, nz::Vector{Int}, nnz::Int)
    A = M.A
    @inbounds begin
        b = A[k, j]
        iszero(b) && return nothing
        for p in 1:nnz
            i = nz[p]
            A[i, j] = ModelKit.op_submul(A[i, k], b, A[i, j])
        end
    end
    return nothing
end
@inline function _ext_submul_col!(M::_SplitDDMat, k::Int, j::Int, n::Int)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds begin
        urh, url, uih, uil = RH[k, j], RL[k, j], IH[k, j], IL[k, j]
        (urh == 0.0 && uih == 0.0 && url == 0.0 && uil == 0.0) && return nothing
        @simd ivdep for i in (k + 1):n
            RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_submul_limbs(
                RH[i, j], RL[i, j], IH[i, j], IL[i, j],
                RH[i, k], RL[i, k], IH[i, k], IL[i, k], urh, url, uih, uil
            )
        end
    end
    return nothing
end
@inline function _ext_submul_col_nz!(M::_SplitDDMat, k::Int, j::Int, nz::Vector{Int}, nnz::Int)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds begin
        urh, url, uih, uil = RH[k, j], RL[k, j], IH[k, j], IL[k, j]
        (urh == 0.0 && uih == 0.0 && url == 0.0 && uil == 0.0) && return nothing
        for p in 1:nnz
            i = nz[p]
            RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_submul_limbs(
                RH[i, j], RL[i, j], IH[i, j], IL[i, j],
                RH[i, k], RL[i, k], IH[i, k], IL[i, k], urh, url, uih, uil
            )
        end
    end
    return nothing
end
@inline function _ext_collect_nz!(nz::Vector{Int}, M::_PlainExtMat, k::Int, n::Int)::Int
    A = M.A
    cnt = 0
    @inbounds for i in (k + 1):n
        if !iszero(A[i, k])
            cnt += 1
            nz[cnt] = i
        end
    end
    return cnt
end
@inline function _ext_collect_nz!(nz::Vector{Int}, M::_SplitDDMat, k::Int, n::Int)::Int
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    cnt = 0
    @inbounds for i in (k + 1):n
        if RH[i, k] != 0.0 || IH[i, k] != 0.0 || RL[i, k] != 0.0 || IL[i, k] != 0.0
            cnt += 1
            nz[cnt] = i
        end
    end
    return cnt
end

# Vector primitives
@inline _ext_vget(V::_PlainExtVec, i::Int) = @inbounds V.v[i]
@inline _ext_vget(V::_SplitDDVec, i::Int) =
    @inbounds dd_complex(V.rh[i], V.rl[i], V.ih[i], V.il[i])
@inline _ext_vset!(V::_PlainExtVec, i::Int, z) = (@inbounds V.v[i] = z; nothing)
@inline function _ext_vset!(V::_SplitDDVec, i::Int, z::ComplexDF64)
    @inbounds V.rh[i], V.rl[i], V.ih[i], V.il[i] = dd_limbs(z)
    return nothing
end
@inline function _ext_vload!(V::_PlainExtVec{E}, b::AbstractVector) where {E}
    v = V.v
    return @inbounds for i in 1:length(v)
        v[i] = E(b[i])
    end
end
@inline function _ext_vload!(V::_SplitDDVec, b::AbstractVector)
    rh, rl, ih, il = V.rh, V.rl, V.ih, V.il
    return @inbounds for i in 1:length(rh)
        rh[i], rl[i], ih[i], il[i] = dd_limbs(ComplexDF64(b[i]))
    end
end
@inline function _ext_vstore!(x::AbstractVector, V::_PlainExtVec, n::Int)
    v = V.v
    return @inbounds for i in 1:n
        x[i] = v[i]
    end
end
@inline function _ext_vstore!(x::AbstractVector, V::_SplitDDVec, n::Int)
    rh, rl, ih, il = V.rh, V.rl, V.ih, V.il
    return @inbounds for i in 1:n
        x[i] = dd_complex(rh[i], rl[i], ih[i], il[i])
    end
end
@inline function _ext_vstore_cperm!(x::AbstractVector, V::_PlainExtVec, cperm::Vector{Int}, n::Int)
    v = V.v
    return @inbounds for i in 1:n
        x[cperm[i]] = v[i]
    end
end
@inline function _ext_vstore_cperm!(x::AbstractVector, V::_SplitDDVec, cperm::Vector{Int}, n::Int)
    rh, rl, ih, il = V.rh, V.rl, V.ih, V.il
    return @inbounds for i in 1:n
        x[cperm[i]] = dd_complex(rh[i], rl[i], ih[i], il[i])
    end
end
@inline function _ext_vswap!(V::_PlainExtVec, i::Int, p::Int)
    v = V.v
    return @inbounds v[i], v[p] = v[p], v[i]
end
@inline function _ext_vswap!(V::_SplitDDVec, i::Int, p::Int)
    rh, rl, ih, il = V.rh, V.rl, V.ih, V.il
    return @inbounds begin
        rh[i], rh[p] = rh[p], rh[i]
        rl[i], rl[p] = rl[p], rl[i]
        ih[i], ih[p] = ih[p], ih[i]
        il[i], il[p] = il[p], il[i]
    end
end
@inline function _ext_vsubmul!(V::_PlainExtVec, M::_PlainExtMat, lo::Int, hi::Int, j::Int, y, sparse::Bool = false)
    iszero(y) && return nothing
    v, A = V.v, M.A
    if sparse
        @inbounds for i in lo:hi
            aij = A[i, j]
            iszero(aij) && continue
            v[i] = ModelKit.op_submul(aij, y, v[i])
        end
    else
        @inbounds for i in lo:hi
            v[i] = ModelKit.op_submul(A[i, j], y, v[i])
        end
    end
    return nothing
end
@inline function _ext_vsubmul!(V::_SplitDDVec, M::_SplitDDMat, lo::Int, hi::Int, j::Int, y::ComplexDF64, sparse::Bool = false)
    yrh, yrl, yih, yil = dd_limbs(y)
    (yrh == 0.0 && yih == 0.0 && yrl == 0.0 && yil == 0.0) && return nothing
    xrh, xrl, xih, xil = V.rh, V.rl, V.ih, V.il
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    if sparse
        @inbounds for i in lo:hi
            arh, aih = RH[i, j], IH[i, j]
            arl, ail = RL[i, j], IL[i, j]
            (arh == 0.0 && aih == 0.0 && arl == 0.0 && ail == 0.0) && continue
            xrh[i], xrl[i], xih[i], xil[i] = dd_submul_limbs(
                xrh[i], xrl[i], xih[i], xil[i],
                arh, arl, aih, ail, yrh, yrl, yih, yil
            )
        end
    else
        @inbounds @simd ivdep for i in lo:hi
            xrh[i], xrl[i], xih[i], xil[i] = dd_submul_limbs(
                xrh[i], xrl[i], xih[i], xil[i],
                RH[i, j], RL[i, j], IH[i, j], IL[i, j], yrh, yrl, yih, yil
            )
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Unified `ExtLU{E,M,V}` with compatibility aliases `ExtendedLU{E}` & `SplitDDLU`
# ---------------------------------------------------------------------------
struct ExtLU{E, M, V}
    mat::M
    ipiv::Vector{Int}
    nz_rows::Vector{Int}
    cperm::Vector{Int}
    col_nnz::Vector{Int}
    cnt::Vector{Int}
    work::V
    inv_diag::V
    inv_valid::BitVector
    use_cperm::Base.RefValue{Bool}
    sparse::Base.RefValue{Bool}
    nonsingular::Base.RefValue{Bool}
end

const ExtendedLU{E} = ExtLU{E, _PlainExtMat{E}, _PlainExtVec{E}}
const SplitDDLU = ExtLU{ComplexDF64, _SplitDDMat, _SplitDDVec}

ExtendedLU{E}(n::Integer) where {E} =
    ExtendedLU{E}(
    _PlainExtMat{E}(n, n), zeros(Int, n), Vector{Int}(undef, n),
    Vector{Int}(undef, n), Vector{Int}(undef, n), Vector{Int}(undef, n + 1),
    _PlainExtVec{E}(n), _PlainExtVec{E}(n), falses(n), Ref(false), Ref(false), Ref(false)
)
SplitDDLU(n::Integer) =
    SplitDDLU(
    _SplitDDMat(n, n), zeros(Int, n), Vector{Int}(undef, n),
    Vector{Int}(undef, n), Vector{Int}(undef, n), Vector{Int}(undef, n + 1),
    _SplitDDVec(n), _SplitDDVec(n), falses(n), Ref(false), Ref(false), Ref(false)
)

Base.size(F::ExtLU) = _ext_size(F.mat)
LinearAlgebra.issuccess(F::ExtLU) = F.nonsingular[]

@noinline function _pivot_column_ext_safe!(mat, ipiv::Vector{Int}, inv_valid::BitVector, k::Int, n::Int)
    @inbounds begin
        inv_valid[k] = false
        kp = k
        mmax = _ext_lead_max(mat, k, k)
        for i in (k + 1):n
            m = _ext_lead_max(mat, i, k)
            if m > mmax
                kp = i
                mmax = m
            end
        end
        ipiv[k] = kp
        (mmax == 0.0 || !isfinite(mmax)) && return false
        kp != k && _ext_swap_rows!(mat, k, kp, n)
        sh = -exponent(mmax)
        inv_s = inv(_ldexp_ext(_ext_get(mat, k, k), sh))
        for i in (k + 1):n
            _ext_set!(mat, i, k, ModelKit.op_mul(_ldexp_ext(_ext_get(mat, i, k), sh), inv_s))
        end
    end
    return true
end

@inline function _ext_pivot_col!(
        mat, ipiv::Vector{Int}, inv_diag, inv_valid::BitVector,
        k::Int, n::Int, lo::Float64
    )
    @inbounds begin
        kp, amax = k, _ext_lead_abs2(mat, k, k)
        for i in (k + 1):n
            a = _ext_lead_abs2(mat, i, k)
            a > amax && ((kp, amax) = (i, a))
        end
        if lo < amax < 1.0e290
            ipiv[k] = kp
            kp != k && _ext_swap_rows!(mat, k, kp, n)
            inv_d = inv(_ext_get(mat, k, k))
            _ext_vset!(inv_diag, k, inv_d)
            inv_valid[k] = true
            _ext_scale_col!(mat, k, inv_d, n)
            return true
        end
        return _pivot_column_ext_safe!(mat, ipiv, inv_valid, k, n)
    end
end

function _ext_maybe_col_order!(
        cperm::Vector{Int}, col_nnz::Vector{Int}, cnt::Vector{Int},
        M::AbstractMatrix, n::Int,
    )::Bool
    n >= 24 || return false
    half = n >> 1
    total = 0
    mn = n
    mx = 0
    s1 = 0
    s2 = 0
    @inbounds for j in 1:n
        c = 0
        for i in 1:n
            iszero(M[i, j]) || (c += 1)
        end
        col_nnz[j] = c
        total += c
        c < mn && (mn = c)
        c > mx && (mx = c)
        if j <= half
            s1 += c
        else
            s2 += c
        end
    end
    # Only reorder when sparse (<= 50%), non-uniform degrees, and denser columns sit in the first half.
    (2 * total <= n * n && mx > mn + 2 && s1 * (n - half) > s2 * half) || return false
    @inbounds begin
        for d in (mn + 1):(mx + 1)
            cnt[d] = 0
        end
        for j in 1:n
            cnt[col_nnz[j] + 1] += 1
        end
        acc = 1
        for d in (mn + 1):(mx + 1)
            c = cnt[d]
            cnt[d] = acc
            acc += c
        end
        for j in 1:n
            d = col_nnz[j] + 1
            pos = cnt[d]
            cperm[pos] = j
            cnt[d] = pos + 1
        end
    end
    return true
end

function factorize!(F::ExtLU{E}, M::AbstractMatrix) where {E}
    mat, ipiv, nz_rows, inv_diag, inv_valid = F.mat, F.ipiv, F.nz_rows, F.inv_diag, F.inv_valid
    n = _ext_size(mat)[1]
    size(M) == (n, n) || _la_dimension_error("expected a ", n, " × ", n, " matrix")
    use_cp = _ext_maybe_col_order!(F.cperm, F.col_nnz, F.cnt, M, n)
    F.use_cperm[] = use_cp
    if use_cp
        _ext_load_cperm!(mat, M, F.cperm)
    else
        _ext_load!(mat, M)
    end
    nonsingular = true
    lo = _ext_safe_lo(E)
    total_l_nz = 0
    @inbounds for k in 1:n
        ok = _ext_pivot_col!(mat, ipiv, inv_diag, inv_valid, k, n, lo)
        nonsingular &= ok
        ok || continue
        rem = n - k
        rem == 0 && continue
        if n >= 16
            nnz = _ext_collect_nz!(nz_rows, mat, k, n)
            total_l_nz += nnz
            nnz == 0 && continue
            if 2 * nnz <= rem
                for j in (k + 1):n
                    _ext_submul_col_nz!(mat, k, j, nz_rows, nnz)
                end
            else
                for j in (k + 1):n
                    _ext_submul_col!(mat, k, j, n)
                end
            end
        else
            for j in (k + 1):n
                _ext_submul_col!(mat, k, j, n)
            end
        end
    end
    F.sparse[] = n >= 16 && (4 * total_l_nz < n * (n - 1))
    F.nonsingular[] = nonsingular
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector, F::ExtLU{E}, b::AbstractVector) where {E}
    mat, ipiv, work, inv_diag, inv_valid = F.mat, F.ipiv, F.work, F.inv_diag, F.inv_valid
    n = _ext_size(mat)[1]
    length(x) == length(b) == n || _la_dimension_error("expected vectors of length ", n)
    lo = _ext_safe_lo(E)
    sp = F.sparse[]
    @inbounds begin
        _ext_vload!(work, b)
        for i in 1:n
            p = ipiv[i]
            p != i && _ext_vswap!(work, i, p)
        end
        for j in 1:n
            _ext_vsubmul!(work, mat, j + 1, n, j, _ext_vget(work, j), sp)
        end
        for j in n:-1:1
            wj = _ext_vget(work, j)
            y = if inv_valid[j]
                wr, wi = Float64(real(wj)), Float64(imag(wj))
                wa = wr * wr + wi * wi
                if (wr == 0.0 && wi == 0.0) || (lo < wa < 1.0e290)
                    ModelKit.op_mul(wj, _ext_vget(inv_diag, j))
                else
                    _ext_div_safe(wj, _ext_get(mat, j, j))
                end
            else
                _ext_div(wj, _ext_get(mat, j, j))
            end
            _ext_vset!(work, j, y)
            _ext_vsubmul!(work, mat, 1, j - 1, j, y, sp)
        end
        if F.use_cperm[]
            _ext_vstore_cperm!(x, work, F.cperm, n)
        else
            _ext_vstore!(x, work, n)
        end
    end
    return x
end

## Shared LU contract helpers: adjoint solve, explicit inverse, O(n²) 1-norm condest

function _ldiv_adjoint_split_in_place!(F::SplitLU)
    USE_LAPACK && F.use_lapack && return _ldiv_lapack_in_place!(F, 'C')
    R, I, ipiv, xr, xi, inv_re, inv_im = F.re, F.im, F.ipiv, F.xre, F.xim, F.inv_re, F.inv_im
    n = size(R, 1)
    @inbounds begin
        for j in 1:n
            sr, si = xr[j], xi[j]
            for k in 1:(j - 1)
                ur, ui = R[k, j], I[k, j]
                yr, yi = xr[k], xi[k]
                sr = muladd(-ur, yr, muladd(-ui, yi, sr))
                si = muladd(-ur, yi, muladd(ui, yr, si))
            end
            xr[j], xi[j] = _cdiv_cached(sr, si, inv_re[j], -inv_im[j], R[j, j], -I[j, j])
        end
        for j in n:-1:1
            sr, si = xr[j], xi[j]
            for k in (j + 1):n
                lr, li = R[k, j], I[k, j]
                zr, zi = xr[k], xi[k]
                sr = muladd(-lr, zr, muladd(-li, zi, sr))
                si = muladd(-lr, zi, muladd(li, zr, si))
            end
            xr[j], xi[j] = sr, si
        end
        for i in n:-1:1
            p = ipiv[i]
            if p != i
                xr[i], xr[p] = xr[p], xr[i]
                xi[i], xi[p] = xi[p], xi[i]
            end
        end
    end
    return F
end

@noinline function _ldiv_adjoint_lapack!(x::AbstractVector{<:Complex}, F::SplitLU, b::AbstractVector)
    rhs = F.lapack_rhs
    @inbounds for i in eachindex(rhs)
        rhs[i] = ComplexF64(b[i])
    end
    LinearAlgebra.LAPACK.getrs!('C', F.lapack_A, F.lapack_ipiv, rhs)
    @inbounds for i in eachindex(rhs)
        x[i] = rhs[i]
    end
    return x
end

function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::SplitLU, b::AbstractVector)
    n = size(F.re, 1)
    length(x) == length(b) == n || _la_dimension_error("expected vectors of length ", n)
    n == 0 && return x
    USE_LAPACK && F.use_lapack && return _ldiv_adjoint_lapack!(x, F, b)
    xr, xi = F.xre, F.xim
    @inbounds for i in 1:n
        xr[i] = real(b[i])
        xi[i] = imag(b[i])
    end
    _ldiv_adjoint_split_in_place!(F)
    @inbounds for i in 1:n
        x[i] = complex(xr[i], xi[i])
    end
    return x
end

"""
    inv_matrix!(C, F, e, Δ)

Compute the inverse of a matrix from its factorization `F` and store it in `C`. Here, `e` and `Δ` are vectors of length `n` used for intermediate results.
For a `SplitLU` with `n ≥ $(LAPACK_INV_MIN)` the LAPACK function `zgetri!` is used, if `USE_LAPACK` is enabled.
"""
function inv_matrix!(C::AbstractMatrix{T}, F, e::Vector{T}, Δ::Vector{T}) where {T}
    n = length(e)
    @inbounds for j in 1:n
        fill!(e, zero(T))
        e[j] = one(T)
        LinearAlgebra.ldiv!(Δ, F, e)
        for i in 1:n
            C[i, j] = Δ[i]
        end
    end
    return C
end

@noinline function _inv_matrix_lapack!(C::Matrix{ComplexF64}, F::SplitLU)
    n = size(C, 1)
    ipiv = F.lapack_ipiv
    if F.use_lapack
        copyto!(C, F.lapack_A)
    else
        R, I, sipiv = F.re, F.im, F.ipiv
        @inbounds for j in 1:n, i in 1:n
            C[i, j] = complex(R[i, j], I[i, j])
        end
        @inbounds for i in 1:n
            ipiv[i] = LinearAlgebra.BlasInt(sipiv[i])
        end
    end
    LinearAlgebra.LAPACK.getri!(C, ipiv)
    return C
end

function inv_matrix!(C::Matrix{ComplexF64}, F::SplitLU, e::Vector{ComplexF64}, Δ::Vector{ComplexF64})
    n = length(e)
    if USE_LAPACK && n >= LAPACK_INV_MIN && LinearAlgebra.issuccess(F)
        try
            return _inv_matrix_lapack!(C, F)
        catch err
            err isa LinearAlgebra.SingularException || rethrow()
        end
    end
    @inbounds for j in 1:n
        fill!(e, zero(ComplexF64))
        e[j] = one(ComplexF64)
        LinearAlgebra.ldiv!(Δ, F, e)
        for i in 1:n
            C[i, j] = Δ[i]
        end
    end
    return C
end

function condest_1norm(F, A::AbstractMatrix{<:Complex})
    m, n = size(A)
    return condest_1norm!(
        F, A, Vector{ComplexF64}(undef, n), Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, m)
    )
end

function _condest_1norm_with_anorm!(
        F, anorm::Float64, m::Int, n::Int,
        v::Vector{ComplexF64}, ξ::Vector{ComplexF64}, x::Vector{ComplexF64}
    )
    LinearAlgebra.issuccess(F) || return Inf
    n == 0 && return 1.0
    (anorm == 0.0 || !isfinite(anorm)) && return Inf

    fill!(x, ComplexF64(1 / m))
    LinearAlgebra.ldiv!(v, F, x)
    all(isfinite, v) || return Inf
    est = sum(abs, v)
    m == 1 && return anorm * est

    for _ in 1:5
        @inbounds for i in 1:n
            a = abs(v[i])
            ξ[i] = a > 0 ? v[i] / a : one(ComplexF64)
        end
        ldiv_adjoint!(x, F, ξ)
        all(isfinite, x) || return Inf
        jmax = 1
        xmax = abs(x[1])
        @inbounds for i in 2:m
            a = abs(x[i])
            if a > xmax
                xmax = a
                jmax = i
            end
        end
        fill!(x, zero(ComplexF64))
        x[jmax] = one(ComplexF64)
        LinearAlgebra.ldiv!(v, F, x)
        all(isfinite, v) || return Inf
        est_new = sum(abs, v)
        est_new ≤ est && break
        est = est_new
    end
    @inbounds for i in 1:m
        x[i] = ComplexF64((isodd(i) ? 1.0 : -1.0) * (1.0 + (i - 1) / (m - 1)))
    end
    LinearAlgebra.ldiv!(v, F, x)
    if all(isfinite, v)
        est = max(est, 2.0 * sum(abs, v) / (3.0 * m))
    end
    return anorm * est
end

function condest_1norm!(
        F, A::AbstractMatrix{<:Complex},
        v::Vector{ComplexF64}, ξ::Vector{ComplexF64}, x::Vector{ComplexF64}
    )
    LinearAlgebra.issuccess(F) || return Inf
    m, n = size(A)
    n == 0 && return 1.0
    anorm = 0.0
    @inbounds for j in 1:n
        col = 0.0
        for i in 1:m
            col += abs(A[i, j])
        end
        anorm = max(anorm, col)
    end
    return _condest_1norm_with_anorm!(F, anorm, m, n, v, ξ, x)
end
