# Extended-precision Householder QR (`SplitDDQR`, `ExtendedQR{E}`) unified over the
# `_SplitDDMat`/`_PlainExtMat{E}` storage traits from `extended_lu.jl`, plus the
# concrete 2-tag wrapper `LUOrQR{LU,QR}` (`SolverDDLA`, `SolverExtLA{E}`).

# QR-specific storage primitives
@inline _ext_qr_clamp(::Type{ComplexDF64}) = 900
@inline _ext_qr_clamp(::Type) = 850
@inline _ext_qr_mmax_bounds(::Type{ComplexDF64}) = (1.0e-130, 1.0e130)
@inline _ext_qr_mmax_bounds(::Type) = (1.0e-110, 1.0e110)

@inline function _ext_scale_row!(M::_PlainExtMat, i::Int, n::Int, sh::Int)
    A = M.A
    return @inbounds for j in 1:n
        z = A[i, j]
        iszero(z) && continue
        A[i, j] = _ldexp_ext(z, sh)
    end
end
@inline function _ext_scale_row!(M::_SplitDDMat, i::Int, n::Int, sh::Int)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    return @inbounds for j in 1:n
        rh, ih = RH[i, j], IH[i, j]
        rl, il = RL[i, j], IL[i, j]
        (rh == 0.0 && ih == 0.0 && rl == 0.0 && il == 0.0) && continue
        RH[i, j] = ldexp(rh, sh)
        RL[i, j] = ldexp(rl, sh)
        IH[i, j] = ldexp(ih, sh)
        IL[i, j] = ldexp(il, sh)
    end
end

@inline function _ext_qr_apply_col_diag!(M::_PlainExtMat, k::Int, j::Int, tk)
    A = M.A
    @inbounds begin
        akj = A[k, j]
        iszero(akj) && return nothing
        A[k, j] = akj - ModelKit.op_mul(tk, akj)
    end
    return nothing
end
@inline function _ext_qr_apply_col_diag!(M::_SplitDDMat, k::Int, j::Int, tk::ComplexDF64)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds begin
        rh, rl, ih, il = RH[k, j], RL[k, j], IH[k, j], IL[k, j]
        (rh == 0.0 && ih == 0.0 && rl == 0.0 && il == 0.0) && return nothing
        z = dd_complex(rh, rl, ih, il)
        RH[k, j], RL[k, j], IH[k, j], IL[k, j] = dd_limbs(z - ModelKit.op_mul(tk, z))
    end
    return nothing
end

@inline function _ext_qr_apply_col_nz!(M::_PlainExtMat, k::Int, j::Int, nz::Vector{Int}, nnz::Int, tk)
    A = M.A
    @inbounds begin
        acc = A[k, j]
        for p in 1:nnz
            i = nz[p]
            aij = A[i, j]
            iszero(aij) && continue
            acc = ModelKit.op_submul(-conj(A[i, k]), aij, acc)
        end
        iszero(acc) && return nothing
        w = ModelKit.op_mul(tk, acc)
        iszero(w) && return nothing
        A[k, j] -= w
        for p in 1:nnz
            i = nz[p]
            A[i, j] = ModelKit.op_submul(A[i, k], w, A[i, j])
        end
    end
    return nothing
end
@inline function _ext_qr_apply_col_nz!(M::_SplitDDMat, k::Int, j::Int, nz::Vector{Int}, nnz::Int, tk::ComplexDF64)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds begin
        srh, srl, sih, sil = RH[k, j], RL[k, j], IH[k, j], IL[k, j]
        for p in 1:nnz
            i = nz[p]
            arh, aih = RH[i, j], IH[i, j]
            arl, ail = RL[i, j], IL[i, j]
            (arh == 0.0 && aih == 0.0 && arl == 0.0 && ail == 0.0) && continue
            srh, srl, sih, sil = dd_submul_limbs(
                srh, srl, sih, sil,
                -RH[i, k], -RL[i, k], IH[i, k], IL[i, k],
                arh, arl, aih, ail,
            )
        end
        (srh == 0.0 && sih == 0.0 && srl == 0.0 && sil == 0.0) && return nothing
        w = ModelKit.op_mul(tk, dd_complex(srh, srl, sih, sil))
        wrh, wrl, wih, wil = dd_limbs(w)
        (wrh == 0.0 && wih == 0.0 && wrl == 0.0 && wil == 0.0) && return nothing
        RH[k, j], RL[k, j], IH[k, j], IL[k, j] =
            dd_limbs(dd_complex(RH[k, j], RL[k, j], IH[k, j], IL[k, j]) - w)
        for p in 1:nnz
            i = nz[p]
            RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_submul_limbs(
                RH[i, j], RL[i, j], IH[i, j], IL[i, j],
                RH[i, k], RL[i, k], IH[i, k], IL[i, k],
                wrh, wrl, wih, wil,
            )
        end
    end
    return nothing
end

@inline function _ext_qr_apply_col!(M::_PlainExtMat, k::Int, j::Int, m::Int, tk)
    A = M.A
    @inbounds begin
        acc = A[k, j]
        for i in (k + 1):m
            aij = A[i, j]
            iszero(aij) && continue
            acc = ModelKit.op_submul(-conj(A[i, k]), aij, acc)
        end
        iszero(acc) && return nothing
        w = ModelKit.op_mul(tk, acc)
        iszero(w) && return nothing
        A[k, j] -= w
        for i in (k + 1):m
            A[i, j] = ModelKit.op_submul(A[i, k], w, A[i, j])
        end
    end
    return nothing
end
@inline function _ext_qr_apply_col!(M::_SplitDDMat, k::Int, j::Int, m::Int, tk::ComplexDF64)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    @inbounds begin
        srh, srl, sih, sil = RH[k, j], RL[k, j], IH[k, j], IL[k, j]
        for i in (k + 1):m
            arh, aih = RH[i, j], IH[i, j]
            arl, ail = RL[i, j], IL[i, j]
            (arh == 0.0 && aih == 0.0 && arl == 0.0 && ail == 0.0) && continue
            srh, srl, sih, sil = dd_submul_limbs(
                srh, srl, sih, sil,
                -RH[i, k], -RL[i, k], IH[i, k], IL[i, k],
                arh, arl, aih, ail,
            )
        end
        (srh == 0.0 && sih == 0.0 && srl == 0.0 && sil == 0.0) && return nothing
        w = ModelKit.op_mul(tk, dd_complex(srh, srl, sih, sil))
        wrh, wrl, wih, wil = dd_limbs(w)
        (wrh == 0.0 && wih == 0.0 && wrl == 0.0 && wil == 0.0) && return nothing
        RH[k, j], RL[k, j], IH[k, j], IL[k, j] =
            dd_limbs(dd_complex(RH[k, j], RL[k, j], IH[k, j], IL[k, j]) - w)
        @simd ivdep for i in (k + 1):m
            RH[i, j], RL[i, j], IH[i, j], IL[i, j] = dd_submul_limbs(
                RH[i, j], RL[i, j], IH[i, j], IL[i, j],
                RH[i, k], RL[i, k], IH[i, k], IL[i, k],
                wrh, wrl, wih, wil,
            )
        end
    end
    return nothing
end

@inline function _ext_qr_apply_vec!(M::_PlainExtMat, V::_PlainExtVec, k::Int, m::Int, tk, sparse::Bool = false)
    A, bv = M.A, V.v
    @inbounds begin
        acc = bv[k]
        if sparse
            for i in (k + 1):m
                aik = A[i, k]
                iszero(aik) && continue
                bi = bv[i]
                iszero(bi) && continue
                acc = ModelKit.op_submul(-conj(aik), bi, acc)
            end
            iszero(acc) && return nothing
            w = ModelKit.op_mul(tk, acc)
            iszero(w) && return nothing
            bv[k] -= w
            for i in (k + 1):m
                aik = A[i, k]
                iszero(aik) && continue
                bv[i] = ModelKit.op_submul(aik, w, bv[i])
            end
        else
            for i in (k + 1):m
                acc = ModelKit.op_submul(-conj(A[i, k]), bv[i], acc)
            end
            w = ModelKit.op_mul(tk, acc)
            bv[k] -= w
            for i in (k + 1):m
                bv[i] = ModelKit.op_submul(A[i, k], w, bv[i])
            end
        end
    end
    return nothing
end
@inline function _ext_qr_apply_vec!(M::_SplitDDMat, V::_SplitDDVec, k::Int, m::Int, tk::ComplexDF64, sparse::Bool = false)
    RH, RL, IH, IL = M.rh, M.rl, M.ih, M.il
    brh, brl, bih, bil = V.rh, V.rl, V.ih, V.il
    @inbounds begin
        srh, srl, sih, sil = brh[k], brl[k], bih[k], bil[k]
        if sparse
            for i in (k + 1):m
                urh, uih = RH[i, k], IH[i, k]
                url, uil = RL[i, k], IL[i, k]
                (urh == 0.0 && uih == 0.0 && url == 0.0 && uil == 0.0) && continue
                vrh, vih = brh[i], bih[i]
                vrl, vil = brl[i], bil[i]
                (vrh == 0.0 && vih == 0.0 && vrl == 0.0 && vil == 0.0) && continue
                srh, srl, sih, sil = dd_submul_limbs(
                    srh, srl, sih, sil,
                    -urh, -url, uih, uil,
                    vrh, vrl, vih, vil,
                )
            end
            (srh == 0.0 && sih == 0.0 && srl == 0.0 && sil == 0.0) && return nothing
            w = ModelKit.op_mul(tk, dd_complex(srh, srl, sih, sil))
            wrh, wrl, wih, wil = dd_limbs(w)
            (wrh == 0.0 && wih == 0.0 && wrl == 0.0 && wil == 0.0) && return nothing
            brh[k], brl[k], bih[k], bil[k] =
                dd_limbs(dd_complex(brh[k], brl[k], bih[k], bil[k]) - w)
            for i in (k + 1):m
                urh, uih = RH[i, k], IH[i, k]
                url, uil = RL[i, k], IL[i, k]
                (urh == 0.0 && uih == 0.0 && url == 0.0 && uil == 0.0) && continue
                brh[i], brl[i], bih[i], bil[i] = dd_submul_limbs(
                    brh[i], brl[i], bih[i], bil[i],
                    urh, url, uih, uil,
                    wrh, wrl, wih, wil,
                )
            end
        else
            for i in (k + 1):m
                srh, srl, sih, sil = dd_submul_limbs(
                    srh, srl, sih, sil,
                    -RH[i, k], -RL[i, k], IH[i, k], IL[i, k],
                    brh[i], brl[i], bih[i], bil[i],
                )
            end
            w = ModelKit.op_mul(tk, dd_complex(srh, srl, sih, sil))
            wrh, wrl, wih, wil = dd_limbs(w)
            brh[k], brl[k], bih[k], bil[k] =
                dd_limbs(dd_complex(brh[k], brl[k], bih[k], bil[k]) - w)
            @simd ivdep for i in (k + 1):m
                brh[i], brl[i], bih[i], bil[i] = dd_submul_limbs(
                    brh[i], brl[i], bih[i], bil[i],
                    RH[i, k], RL[i, k], IH[i, k], IL[i, k],
                    wrh, wrl, wih, wil,
                )
            end
        end
    end
    return nothing
end

@inline _ext_vhypot(V::_PlainExtVec, i::Int) =
    @inbounds hypot(Float64(real(V.v[i])), Float64(imag(V.v[i])))
@inline _ext_vhypot(V::_SplitDDVec, i::Int) = @inbounds hypot(V.rh[i], V.ih[i])

# ---------------------------------------------------------------------------
# Unified `ExtQR{E,M,V}` with compatibility aliases `SplitDDQR` & `ExtendedQR{E}`
# ---------------------------------------------------------------------------
struct ExtQR{E, M, V}
    m::Int
    n::Int
    equilibrate::Bool
    mat::M
    τ::Vector{E}
    invd::Vector{E} # real reciprocal stored as real(invd[k])
    work::V
    row_shift::Vector{Int}
    nz_rows::Vector{Int}
    sparse::Base.RefValue{Bool}
    orth_res::Base.RefValue{Float64}
    nonsingular::Base.RefValue{Bool}
end

const SplitDDQR = ExtQR{ComplexDF64, _SplitDDMat, _SplitDDVec}
const ExtendedQR{E} = ExtQR{E, _PlainExtMat{E}, _PlainExtVec{E}}

function SplitDDQR(m::Integer, n::Integer; equilibrate::Bool = m == n)
    mi, ni = Int(m), Int(n)
    mi >= ni >= 0 || throw(ArgumentError("SplitDDQR requires m >= n >= 0, got ($mi, $ni)"))
    return SplitDDQR(
        mi, ni, equilibrate, _SplitDDMat(mi, ni),
        zeros(ComplexDF64, ni), zeros(ComplexDF64, ni), _SplitDDVec(mi),
        zeros(Int, mi), Vector{Int}(undef, mi), Ref(false), Ref(0.0), Ref(false)
    )
end

function ExtendedQR{E}(m::Integer, n::Integer; equilibrate::Bool = m == n) where {E}
    mi, ni = Int(m), Int(n)
    mi >= ni >= 0 || throw(ArgumentError("ExtendedQR requires m >= n >= 0, got ($mi, $ni)"))
    return ExtendedQR{E}(
        mi, ni, equilibrate, _PlainExtMat{E}(mi, ni),
        zeros(E, ni), zeros(E, ni), _PlainExtVec{E}(mi),
        zeros(Int, mi), Vector{Int}(undef, mi), Ref(false), Ref(0.0), Ref(false)
    )
end

Base.size(F::ExtQR) = (F.m, F.n)
LinearAlgebra.issuccess(F::ExtQR) = F.nonsingular[]
@inline orth_residual(F::ExtQR) = F.orth_res[]

function factorize!(F::ExtQR{E}, M::AbstractMatrix) where {E}
    m, n = F.m, F.n
    size(M) == (m, n) || _la_dimension_error("expected a ", m, " × ", n, " matrix, got ", size(M))
    n == 0 && (F.nonsingular[] = true; F.orth_res[] = 0.0; F.sparse[] = false; return F)
    mat, τ, invd, rsh, nz = F.mat, F.τ, F.invd, F.row_shift, F.nz_rows
    R_T = real(E)
    clim = _ext_qr_clamp(E)
    mlo, mhi = _ext_qr_mmax_bounds(E)
    _ext_load!(mat, M)

    @inbounds begin
        if F.equilibrate
            for i in 1:m
                rm = 0.0
                for j in 1:n
                    v = _ext_lead_max(mat, i, j)
                    rm = max(rm, v)
                end
                if isfinite(rm) && rm > 0.0
                    sh = clamp(-exponent(rm), -clim, clim)
                    rsh[i] = sh
                    _ext_scale_row!(mat, i, n, sh)
                else
                    rsh[i] = 0
                end
            end
        else
            fill!(rsh, 0)
        end

        nonsingular = true
        nz_total = 0
        for k in 1:n
            mmax = _ext_lead_max(mat, k, k)
            bad = !isfinite(mmax)
            nnz = 0
            if !bad
                for i in (k + 1):m
                    v = _ext_lead_max(mat, i, k)
                    if !isfinite(v)
                        bad = true; break
                    end
                    if v != 0.0 || !iszero(_ext_get(mat, i, k))
                        nnz += 1
                        nz[nnz] = i
                        v > mmax && (mmax = v)
                    end
                end
            end
            if bad || mmax == 0.0
                nonsingular = false
                τ[k] = zero(E); invd[k] = zero(E)
                continue
            end
            nz_total += nnz
            sh = (mlo < mmax < mhi) ? 0 : -exponent(mmax)
            z0 = _ext_get(mat, k, k)
            α_s = sh == 0 ? z0 : _ldexp_ext(z0, sh)
            ar_s, ai_s = reim(α_s)
            s = ar_s * ar_s + ai_s * ai_s
            for p in 1:nnz
                i = nz[p]
                z = _ext_get(mat, i, k)
                zs = sh == 0 ? z : _ldexp_ext(z, sh)
                s += real(zs) * real(zs) + imag(zs) * imag(zs)
            end
            ν_s = sqrt(s)
            β_s = Float64(ar_s) >= 0.0 ? -ν_s : ν_s
            if nnz > 0
                inv_v1 = inv(Complex(ar_s - β_s, ai_s))
                for p in 1:nnz
                    i = nz[p]
                    z = _ext_get(mat, i, k)
                    zs = sh == 0 ? z : _ldexp_ext(z, sh)
                    _ext_set!(mat, i, k, ModelKit.op_mul(zs, inv_v1))
                end
            end
            β = sh == 0 ? β_s : _ldexp_mf(β_s, -sh)
            inv_β_s = inv(β_s)
            inv_β = sh == 0 ? inv_β_s : _ldexp_mf(inv_β_s, sh)
            if !isfinite(Float64(β)) || !isfinite(Float64(inv_β))
                nonsingular = false
                τ[k] = zero(E); invd[k] = zero(E)
                continue
            end
            _ext_set!(mat, k, k, Complex(β, zero(R_T)))
            tk = Complex((β_s - ar_s) * inv_β_s, ai_s * inv_β_s)
            τ[k] = tk
            invd[k] = Complex(inv_β, zero(R_T))
            if nnz == 0
                if !iszero(tk)
                    for j in (k + 1):n
                        _ext_qr_apply_col_diag!(mat, k, j, tk)
                    end
                end
            elseif 4 * nnz <= 3 * (m - k)
                for j in (k + 1):n
                    _ext_qr_apply_col_nz!(mat, k, j, nz, nnz, tk)
                end
            else
                for j in (k + 1):n
                    _ext_qr_apply_col!(mat, k, j, m, tk)
                end
            end
        end
        sub_slots = m * n - ((n * (n + 1)) >> 1)
        F.sparse[] = sub_slots > 0 && 4 * nz_total <= 3 * sub_slots
        F.nonsingular[] = nonsingular
        F.orth_res[] = 0.0
    end
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector, F::ExtQR{E}, b::AbstractVector) where {E}
    m, n = F.m, F.n
    length(b) == m || _la_dimension_error("expected RHS of length ", m, ", got ", length(b))
    length(x) == n || _la_dimension_error("expected output of length ", n, ", got ", length(x))
    mat, τ, invd, work, rsh = F.mat, F.τ, F.invd, F.work, F.row_shift
    sp = F.sparse[]
    @inbounds begin
        for i in 1:m
            bi = E(b[i])
            sh = rsh[i]
            _ext_vset!(work, i, sh == 0 ? bi : _ldexp_ext(bi, sh))
        end
        for k in 1:n
            _ext_qr_apply_vec!(mat, work, k, m, τ[k], sp)
        end
        ores = 0.0
        for i in (n + 1):m
            v = _ext_vhypot(work, i)
            ores = max(ores, v)
        end
        F.orth_res[] = ores * _inv_scale(invd)
        for j in n:-1:1
            c = _ext_vget(work, j)
            id = real(invd[j])
            y = Complex(real(c) * id, imag(c) * id)
            _ext_vset!(work, j, y)
            _ext_vsubmul!(work, mat, 1, j - 1, j, y, sp)
        end
        _ext_vstore!(x, work, n)
    end
    return x
end

# ---------------------------------------------------------------------------
# Concrete 2-tag LU/QR wrapper (`LUOrQR{LU,QR}`) with compat aliases
# ---------------------------------------------------------------------------
struct LUOrQR{LU, QR}
    is_qr::Bool
    lu::Union{Nothing, LU}
    qr::Union{Nothing, QR}
end
LUOrQR{LU, QR}(F::LU) where {LU, QR} = LUOrQR{LU, QR}(false, F, nothing)
LUOrQR{LU, QR}(F::QR) where {LU, QR} = LUOrQR{LU, QR}(true, nothing, F)
LUOrQR{LU, QR}(F::LUOrQR{LU, QR}) where {LU, QR} = F

const SolverDDLA = LUOrQR{SplitDDLU, SplitDDQR}
const SolverExtLA{E} = LUOrQR{ExtendedLU{E}, ExtendedQR{E}}

SolverExtLA(F::ExtendedLU{E}) where {E} = SolverExtLA{E}(F)
SolverExtLA(F::ExtendedQR{E}) where {E} = SolverExtLA{E}(F)
SolverExtLA(F::SolverExtLA) = F

@noinline _luorqr_qr_size(F)::Tuple{Int, Int} = size(F)
@noinline _luorqr_qr_issuccess(F)::Bool = LinearAlgebra.issuccess(F)
@noinline _luorqr_qr_orth(F)::Float64 = orth_residual(F)
@noinline _luorqr_qr_factorize!(F, A::AbstractMatrix) = (factorize!(F, A); nothing)
@noinline _luorqr_qr_ldiv!(x::AbstractVector, F, b::AbstractVector) = (LinearAlgebra.ldiv!(x, F, b); nothing)

@inline Base.size(F::LUOrQR{LU, QR}) where {LU, QR} =
    F.is_qr ? Base.inferencebarrier(_luorqr_qr_size)(F.qr::QR)::Tuple{Int, Int} : size(F.lu::LU)
@inline LinearAlgebra.issuccess(F::LUOrQR{LU, QR}) where {LU, QR} =
    F.is_qr ? Base.inferencebarrier(_luorqr_qr_issuccess)(F.qr::QR)::Bool : LinearAlgebra.issuccess(F.lu::LU)
@inline orth_residual(F::LUOrQR{LU, QR}) where {LU, QR} =
    F.is_qr ? Base.inferencebarrier(_luorqr_qr_orth)(F.qr::QR)::Float64 : 0.0
@inline function factorize!(F::LUOrQR{LU, QR}, A::AbstractMatrix) where {LU, QR}
    if F.is_qr
        Base.inferencebarrier(_luorqr_qr_factorize!)(F.qr::QR, A)
    else
        factorize!(F.lu::LU, A)
    end
    return F
end
@inline function LinearAlgebra.ldiv!(x::AbstractVector, F::LUOrQR{LU, QR}, b::AbstractVector) where {LU, QR}
    if F.is_qr
        Base.inferencebarrier(_luorqr_qr_ldiv!)(x, F.qr::QR, b)
    else
        LinearAlgebra.ldiv!(x, F.lu::LU, b)
    end
    return x
end
