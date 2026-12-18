# W-wide cross-path SIMD Householder QR factorization (`BatchQR{W}`) and
# non-parametric 8-wide tagged wrappers (`BatchSolverLU`, `SlotSolverLU`).

using .ModelKit: op_muladd

@inline function _rmul_vec(a::ComplexVec{W}, d::NTuple{W,Float64}) where {W}
    ar, ai = a.r, a.i
    ComplexVec{W}(
        ntuple(w -> @inbounds(ar[w] * d[w]), Val(W)),
        ntuple(w -> @inbounds(ai[w] * d[w]), Val(W)),
    )
end

struct BatchQR{W}
    m::Int
    n::Int
    equilibrate::Bool
    M::Matrix{ComplexVec{W}}
    τ::Vector{ComplexVec{W}}
    invd::Matrix{Float64}
    iv1::Vector{ComplexVec{W}}
    bbuf::Vector{ComplexVec{W}}
    row_scale::Matrix{Float64}
    row_max::Matrix{Float64}
    rmax_all::Vector{Float64}
    norm2::Vector{Float64}
    orth_res::Vector{Float64}
    nonsingular::Vector{Bool}
end

function BatchQR{W}(m::Int, n::Int; equilibrate::Bool = true) where {W}
    m >= n >= 0 || throw(ArgumentError("BatchQR requires m >= n >= 0, got ($m, $n)"))
    z = zero(ComplexVec{W})
    BatchQR{W}(m, n, equilibrate, fill(z, m, n), fill(z, n), zeros(Float64, W, n),
        fill(z, 1), fill(z, m), ones(Float64, W, m), zeros(Float64, W, m),
        zeros(Float64, W), zeros(Float64, W), zeros(Float64, W), fill(false, W))
end

@inline function _batch_qr_apply_vec!(M::Matrix{ComplexVec{W}}, v::AbstractVector{ComplexVec{W}},
        k::Int, m::Int, tk::ComplexVec{W}) where {W}
    @inbounds begin
        s = v[k]
        for i = (k + 1):m
            s = op_muladd(conj(M[i, k]), v[i], s)
        end
        wv = _cmul_vec(tk, s)
        v[k] = v[k] - wv
        for i = (k + 1):m
            v[i] = _fnmadd(M[i, k], wv, v[i])
        end
    end
end

@noinline function _batch_qr_reflector_lane_safe!(
    raw, raw_tau, invd, raw_iv1, ok, k::Int, m::Int, w::Int, W::Int,
)
    wi = W + w
    @inbounds begin
        mmax = 0.0
        for i = k:m
            v = max(abs(raw[w, i, k]), abs(raw[wi, i, k]))
            if !isfinite(v)
                ok[w] = false
                raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
                raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
                return
            end
            v > mmax && (mmax = v)
        end
        if mmax == 0.0
            ok[w] = false
            raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
            raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
            return
        end
        sh = -exponent(mmax)
        s = 0.0
        for i = k:m
            rr = ldexp(raw[w, i, k], sh); ii = ldexp(raw[wi, i, k], sh)
            s = muladd(rr, rr, muladd(ii, ii, s))
        end
        β_s, iv1r, iv1i, tr, ti, inv_β_s =
            _householder_step_f64(ldexp(raw[w, k, k], sh), ldexp(raw[wi, k, k], sh), sqrt(s))
        for i = (k + 1):m
            rr = ldexp(raw[w, i, k], sh); ii = ldexp(raw[wi, i, k], sh)
            raw[w, i, k]  = muladd(rr, iv1r, -ii * iv1i)
            raw[wi, i, k] = muladd(rr, iv1i,  ii * iv1r)
        end
        β = ldexp(β_s, -sh); inv_β = ldexp(inv_β_s, sh)
        if !isfinite(β) || !isfinite(inv_β)
            ok[w] = false
            raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
            raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
            return
        end
        raw[w, k, k] = β; raw[wi, k, k] = 0.0
        raw_tau[w, k] = tr; raw_tau[wi, k] = ti; invd[w, k] = inv_β
        raw_iv1[w, 1] = 1.0; raw_iv1[wi, 1] = 0.0
    end
    nothing
end

function _factorize_batch_qr_inplace!(F::BatchQR{W}) where {W}
    m, n, M, τ, invd = F.m, F.n, F.M, F.τ, F.invd
    raw = reinterpret(reshape, Float64, M)
    raw_tau = reinterpret(reshape, Float64, τ)
    raw_iv1 = reinterpret(reshape, Float64, F.iv1)
    rs, rmax, norm2, ok = F.row_scale, F.row_max, F.norm2, F.nonsingular

    @inbounds begin
        fill!(ok, true); fill!(F.orth_res, 0.0)
        if F.equilibrate && m > 0 && n > 0
            fill!(rmax, 0.0)
            for j = 1:n, i = 1:m
                @simd ivdep for w = 1:W
                    v = max(abs(raw[w, i, j]), abs(raw[W + w, i, j]))
                    rmax[w, i] = ifelse(v > rmax[w, i], v, rmax[w, i])
                end
            end
            for w = 1:W
                wi = W + w
                for i = 1:m
                    v = rmax[w, i]
                    if isfinite(v) && v > 0.0
                        sh = clamp(-exponent(v), -950, 950)
                        rs[w, i] = ldexp(1.0, sh)
                        for j = 1:n
                            raw[w, i, j]  = ldexp(raw[w, i, j], sh)
                            raw[wi, i, j] = ldexp(raw[wi, i, j], sh)
                        end
                    else
                        rs[w, i] = 1.0
                    end
                end
            end
        else
            fill!(rs, 1.0)
        end

        for k = 1:n
            fill!(norm2, 0.0)
            for i = k:m
                @simd ivdep for w = 1:W
                    rr = raw[w, i, k]; ii = raw[W + w, i, k]
                    norm2[w] = muladd(rr, rr, muladd(ii, ii, norm2[w]))
                end
            end
            for w = 1:W
                s = norm2[w]
                if 1e-290 < s < 1e290
                    wi = W + w
                    β, iv1r, iv1i, tr, ti, inv_β =
                        _householder_step_f64(raw[w, k, k], raw[wi, k, k], sqrt(s))
                    raw_iv1[w, 1] = iv1r; raw_iv1[wi, 1] = iv1i
                    raw[w, k, k] = β; raw[wi, k, k] = 0.0
                    raw_tau[w, k] = tr; raw_tau[wi, k] = ti; invd[w, k] = inv_β
                else
                    _batch_qr_reflector_lane_safe!(raw, raw_tau, invd, raw_iv1, ok, k, m, w, W)
                end
            end
            iv1 = F.iv1[1]
            for i = (k + 1):m
                M[i, k] = _cmul_vec(M[i, k], iv1)
            end
            tk = τ[k]
            j = k + 1
            while j + 1 <= n
                s1 = M[k, j]; s2 = M[k, j + 1]
                for i = (k + 1):m
                    cu = conj(M[i, k])
                    s1 = op_muladd(cu, M[i, j],     s1)
                    s2 = op_muladd(cu, M[i, j + 1], s2)
                end
                w1 = _cmul_vec(tk, s1); w2 = _cmul_vec(tk, s2)
                M[k, j] = M[k, j] - w1; M[k, j + 1] = M[k, j + 1] - w2
                for i = (k + 1):m
                    u = M[i, k]
                    M[i, j]     = _fnmadd(u, w1, M[i, j])
                    M[i, j + 1] = _fnmadd(u, w2, M[i, j + 1])
                end
                j += 2
            end
            if j == n
                _batch_qr_apply_vec!(M, view(M, :, j), k, m, tk)
            end
        end
    end
    F
end

function batch_factorize!(F::BatchQR{W}, A::Matrix{ComplexVec{W}}) where {W}
    copyto!(F.M, A)
    _factorize_batch_qr_inplace!(F)
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchQR{W}, B::Vector{ComplexVec{W}}) where {W}
    m, n, M, τ, invd, bbuf, rs = F.m, F.n, F.M, F.τ, F.invd, F.bbuf, F.row_scale
    raw_B = reinterpret(reshape, Float64, B)
    raw_b = reinterpret(reshape, Float64, bbuf)
    @inbounds begin
        for i = 1:m
            @simd ivdep for w = 1:W
                sc = rs[w, i]
                raw_b[w, i]     = sc * raw_B[w, i]
                raw_b[W + w, i] = sc * raw_B[W + w, i]
            end
        end
        for k = 1:n
            _batch_qr_apply_vec!(M, bbuf, k, m, τ[k])
        end
        for w = 1:W
            ores = 0.0; wi = W + w
            for i = (n + 1):m
                v = hypot(raw_b[w, i], raw_b[wi, i])
                v > ores && (ores = v)
            end
            F.orth_res[w] = ores
        end
        for j = n:-1:1
            id = ntuple(w -> @inbounds(invd[w, j]), Val(W))
            yj = _rmul_vec(bbuf[j], id)
            X[j] = yj
            for i = 1:(j - 1)
                bbuf[i] = _fnmadd(M[i, j], yj, bbuf[i])
            end
        end
    end
    X
end

function extract_lane!(dest::SplitQR, src::BatchQR{W}, w::Int) where {W}
    m, n = src.m, src.n
    raw = reinterpret(reshape, Float64, src.M)
    raw_tau = reinterpret(reshape, Float64, src.τ)
    wi = W + w
    @inbounds for j = 1:n, i = 1:m
        dest.re[i, j] = raw[w, i, j]; dest.im[i, j] = raw[wi, i, j]
    end
    @inbounds for k = 1:n
        dest.τr[k] = raw_tau[w, k]; dest.τi[k] = raw_tau[wi, k]
        dest.invd[k] = src.invd[w, k]
    end
    @inbounds for i = 1:m
        dest.row_scale[i] = src.row_scale[w, i]
    end
    dest.orth_res[] = src.orth_res[w]
    dest.nonsingular[] = src.nonsingular[w]
    dest
end

# ---------------------------------------------------------------------------
# Tagged non-parametric 8-wide batch & slot wrappers
# ---------------------------------------------------------------------------
const BLU_SPLIT = UInt8(1)
const BLU_SCHUR = UInt8(2)
const BLU_QR    = UInt8(3)

struct BatchSolverLU
    tag::UInt8
    nonsingular::Vector{Bool}
    split::Union{Nothing,BatchSplitLU{8}}
    schur::Union{Nothing,BatchSchurLU{8}}
    qr::Union{Nothing,BatchQR{8}}
end
BatchSolverLU(F::BatchSplitLU{8}) = BatchSolverLU(BLU_SPLIT, F.nonsingular, F, nothing, nothing)
BatchSolverLU(F::BatchSchurLU{8}) = BatchSolverLU(BLU_SCHUR, F.nonsingular, nothing, F, nothing)
BatchSolverLU(F::BatchQR{8})      = BatchSolverLU(BLU_QR,    F.nonsingular, nothing, nothing, F)
BatchSolverLU(F::BatchSolverLU)   = F

struct SlotSolverLU
    tag::UInt8
    split::Union{Nothing,SplitLU}
    schur::Union{Nothing,SchurLU}
    qr::Union{Nothing,SplitQR}
end
SlotSolverLU(F::SplitLU)      = SlotSolverLU(BLU_SPLIT, F, nothing, nothing)
SlotSolverLU(F::SchurLU)      = SlotSolverLU(BLU_SCHUR, nothing, F, nothing)
SlotSolverLU(F::SplitQR)      = SlotSolverLU(BLU_QR,    nothing, nothing, F)
SlotSolverLU(F::SlotSolverLU) = F

const _BATCH_LU_VARIANTS = (
    (:BLU_SPLIT, :split, :(BatchSplitLU{8})),
    (:BLU_SCHUR, :schur, :(BatchSchurLU{8})),
    (:BLU_QR,    :qr,    :(BatchQR{8})),
)
const _SLOT_LU_VARIANTS = (
    (:BLU_SPLIT, :split, :SplitLU),
    (:BLU_SCHUR, :schur, :SchurLU),
    (:BLU_QR,    :qr,    :SplitQR),
)

@eval @inline function batch_factorize!(F::BatchSolverLU, A::Matrix{ComplexVec8})
    $(_tagged_branch_body(:F, :(batch_factorize!(_, A)), _BATCH_LU_VARIANTS))
    F
end
@eval @inline function batch_ldiv!(X::Vector{ComplexVec8}, F::BatchSolverLU, B::Vector{ComplexVec8})
    $(_tagged_branch_body(:F, :(batch_ldiv!(X, _, B)), _BATCH_LU_VARIANTS))
end
@eval @inline function LinearAlgebra.ldiv!(x::AbstractVector{ComplexF64}, F::SlotSolverLU, b::AbstractVector{ComplexF64})
    $(_tagged_branch_body(:F, :(LinearAlgebra.ldiv!(x, _, b)), _SLOT_LU_VARIANTS))
end
@inline function extract_lane!(dest::SlotSolverLU, src::BatchSolverLU, w::Int)
    t = src.tag
    if t == BLU_SPLIT
        extract_lane!(dest.split::SplitLU, src.split::BatchSplitLU{8}, w)
    elseif t == BLU_SCHUR
        extract_lane!(dest.schur::SchurLU, src.schur::BatchSchurLU{8}, w)
    else
        extract_lane!(dest.qr::SplitQR, src.qr::BatchQR{8}, w)
    end
    dest
end
