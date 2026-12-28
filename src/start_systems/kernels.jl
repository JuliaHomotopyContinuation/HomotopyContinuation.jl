module Kernels

Base.Experimental.@optlevel 2

import ...HCCore: blend_eval_and_jac!, blend_taylor!
using ..StartSystems:
    LinearProductStartSystem, MultiHomogeneousHomotopy, TotalDegreeHomotopy, _MHWork
import ..StartSystems:
    _lp_blend_eval_and_jac!, _lp_blend_taylor!,
    _td_blend_eval_and_jac!, _td_blend_taylor!, _td_pow, _td_pow_jet

@inline function _td_pow(z::T, d::Int) where {T}
    d == 0 && return one(T)
    d == 1 && return z
    d == 2 && return z * z
    d == 3 && return (z * z) * z
    d == 4 && (z2 = z * z; return z2 * z2)
    res = one(T)
    base = z
    e = d
    while e > 0
        if isodd(e)
            res = res * base
        end
        e >>= 1
        e > 0 && (base = base * base)
    end
    return res
end

# Exact coefficients ([s^0], [s^1], [s^2], [s^3]) of (z0 + z1*s + z2*s^2)^d (mod s^4).
# Zero divisions, zero allocations, works for ComplexF64, ComplexVec, ComplexDF64, ComplexQD.
@noinline function _td_pow_jet(z0::T, z1::T, z2::T, d::Int, ::Val{K}) where {T, K}
    zT = zero(T)
    if d == 0
        return (one(T), zT, zT, zT)
    elseif d == 1
        return (z0, K >= 2 ? z1 : zT, K >= 3 ? z2 : zT, zT)
    elseif d == 2
        j0 = z0 * z0
        K == 1 && return (j0, zT, zT, zT)
        j1 = 2 * (z0 * z1)
        if K == 2
            j2 = z1 * z1
            return (j0, j1, j2, zT)
        else
            j2 = z1 * z1 + 2 * (z0 * z2)
            j3 = 2 * (z1 * z2)
            return (j0, j1, j2, j3)
        end
    elseif d == 3
        z02 = z0 * z0
        j0 = z02 * z0
        K == 1 && return (j0, zT, zT, zT)
        j1 = 3 * (z02 * z1)
        if K == 2
            j2 = 3 * (z0 * (z1 * z1))
            return (j0, j1, j2, zT)
        else
            j2 = 3 * (z0 * (z1 * z1) + z02 * z2)
            j3 = (z1 * z1) * z1 + 6 * ((z0 * z1) * z2)
            return (j0, j1, j2, j3)
        end
    else
        # General d >= 4: compute z0^(d-3) once and step up to z0^d
        if K == 1
            return (_td_pow(z0, d), zT, zT, zT)
        elseif K == 2
            pm2 = _td_pow(z0, d - 2)
            pm1 = pm2 * z0
            p0 = pm1 * z0
            c2 = (d * (d - 1)) ÷ 2
            j1 = d * (pm1 * z1)
            j2 = c2 * (pm2 * (z1 * z1))
            return (p0, j1, j2, zT)
        else
            pm3 = _td_pow(z0, d - 3)
            pm2 = pm3 * z0
            pm1 = pm2 * z0
            p0 = pm1 * z0
            c2 = (d * (d - 1)) ÷ 2
            c3 = (d * (d - 1) * (d - 2)) ÷ 6
            z12 = z1 * z1
            j1 = d * (pm1 * z1)
            j2 = d * (pm1 * z2) + c2 * (pm2 * z12)
            j3 = (d * (d - 1)) * (pm2 * (z1 * z2)) + c3 * (pm3 * (z12 * z1))
            return (p0, j1, j2, j3)
        end
    end
end

# Core O(n) start-term blend for evaluation & Jacobian (affine or ℙ^n chart)
function _td_blend_eval_and_jac!(
        u::AbstractVector{T},
        U::Union{Nothing, AbstractMatrix{T}},
        H::TotalDegreeHomotopy,
        x::AbstractVector{T},
        c::T,
        omc::T,
    ) where {T}
    if T <: Complex && iszero(c)
        return nothing
    end
    degs = H.degrees
    γ = H.γ
    n = length(degs)
    spec = H.chart_spec
    omc_zero = T <: Complex && iszero(omc)
    if U !== nothing
        if omc_zero
            fill!(U, zero(T))
        elseif T === ComplexF64 && imag(omc) == 0.0
            s = real(omc)
            @inbounds for idx in eachindex(U)
                z = U[idx]
                U[idx] = ComplexF64(s * real(z), s * imag(z))
            end
        else
            @inbounds for idx in eachindex(U)
                U[idx] = omc * U[idx]
            end
        end
    end
    if spec === nothing
        @inbounds for i in 1:n
            di = degs[i]
            cγ = c * convert(T, γ[i])
            xi = x[i]
            p_dm1 = _td_pow(xi, di - 1)
            gi = p_dm1 * xi - one(T)
            u[i] = omc_zero ? (cγ * gi) : (omc * u[i] + cγ * gi)
            if U !== nothing
                U[i, i] = U[i, i] + cγ * (di * p_dm1)
            end
        end
    else
        p = spec.pivots[1]
        σ = spec.σ
        zp = x[p]
        @inbounds for i in 1:n
            di = degs[i]
            cγ = c * convert(T, γ[i])
            zp_dm1 = _td_pow(zp, di - 1)
            zp_d = zp_dm1 * zp
            if i == p
                σp_d = _td_pow(convert(T, σ[p]), di)
                u[i] = omc_zero ? (cγ * (σp_d - zp_d)) : (omc * u[i] + cγ * (σp_d - zp_d))
                if U !== nothing
                    U[i, p] = U[i, p] - cγ * (di * zp_dm1)
                end
            else
                σi = σ[i]
                zi_s = σi * x[i]
                zi_dm1 = _td_pow(zi_s, di - 1)
                zi_d = zi_dm1 * zi_s
                u[i] = omc_zero ? (cγ * (zi_d - zp_d)) : (omc * u[i] + cγ * (zi_d - zp_d))
                if U !== nothing
                    U[i, i] = U[i, i] + cγ * ((di * σi) * zi_dm1)
                    U[i, p] = U[i, p] - cγ * (di * zp_dm1)
                end
            end
        end
    end
    return nothing
end

function _td_blend_taylor!(
        u::AbstractVector{T},
        ::Val{K},
        H::TotalDegreeHomotopy,
        tf::AbstractMatrix{T},
        tx::AbstractMatrix{T},
        c0::T,
        omc0::T,
        c1::T,
    ) where {K, T}
    degs = H.degrees
    γ = H.γ
    n = length(degs)
    spec = H.chart_spec
    zT = zero(T)
    if spec === nothing
        @inbounds for i in 1:n
            di = degs[i]
            γi = convert(T, γ[i])
            x0 = tx[1, i]
            x1 = K >= 2 ? tx[2, i] : zT
            x2 = K >= 3 ? tx[3, i] : zT
            j0, j1, j2, j3 = _td_pow_jet(x0, x1, x2, di, Val(K))
            tg_km1, tg_k = if K == 1
                (γi * (j0 - one(T)), γi * j1)
            elseif K == 2
                (γi * j1, γi * j2)
            else
                (γi * j2, γi * j3)
            end
            u[i] = omc0 * tf[K + 1, i] + c0 * tg_k + c1 * (tg_km1 - tf[K, i])
        end
    else
        p = spec.pivots[1]
        σ = spec.σ
        zp0 = tx[1, p]
        zp1 = K >= 2 ? tx[2, p] : zT
        zp2 = K >= 3 ? tx[3, p] : zT
        @inbounds for i in 1:n
            di = degs[i]
            γi = convert(T, γ[i])
            p0, p1, p2, p3 = _td_pow_jet(zp0, zp1, zp2, di, Val(K))
            if i == p
                σp_d = _td_pow(convert(T, σ[p]), di)
                tg_km1, tg_k = if K == 1
                    (γi * (σp_d - p0), -γi * p1)
                elseif K == 2
                    (-γi * p1, -γi * p2)
                else
                    (-γi * p2, -γi * p3)
                end
            else
                σi = σ[i]
                z0 = σi * tx[1, i]
                z1 = K >= 2 ? σi * tx[2, i] : zT
                z2 = K >= 3 ? σi * tx[3, i] : zT
                a0, a1, a2, a3 = _td_pow_jet(z0, z1, z2, di, Val(K))
                tg_km1, tg_k = if K == 1
                    (γi * (a0 - p0), γi * (a1 - p1))
                elseif K == 2
                    (γi * (a1 - p1), γi * (a2 - p2))
                else
                    (γi * (a2 - p2), γi * (a3 - p3))
                end
            end
            u[i] = omc0 * tf[K + 1, i] + c0 * tg_k + c1 * (tg_km1 - tf[K, i])
        end
    end
    return nothing
end

@inline blend_eval_and_jac!(u, U, H::TotalDegreeHomotopy, x, c, omc, ::Any) =
    _td_blend_eval_and_jac!(u, U, H, x, c, omc)

@inline blend_taylor!(
    u, ::Val{K}, H::TotalDegreeHomotopy, tf, tx, c0, omc0, c1, ::Any, ::Bool
) where {K} =
    _td_blend_taylor!(u, Val(K), H, tf, tx.data, c0, omc0, c1)
@inline blend_taylor!(
    u, ::Val{K}, H::TotalDegreeHomotopy, tf, tx, c0, omc0, c1, ::Any;
    incremental::Bool = false
) where {K} =
    _td_blend_taylor!(u, Val(K), H, tf, tx.data, c0, omc0, c1)

# Zero-safe, zero-allocation prefix-suffix blend:
# u[i] = omc * u[i] + c * G_i(y), U[i, j] = omc * U[i, j] + c * ∂G_i/∂y_j
function _lp_blend_eval_and_jac!(
        u::AbstractVector{T},
        U::Union{Nothing, AbstractMatrix{T}},
        G::LinearProductStartSystem,
        y::AbstractVector{T},
        c::T,
        omc::T,
        vals::Vector{T},
        pref::Vector{T},
    ) where {T}
    if T <: Complex && iszero(c)
        return nothing
    end
    n = G.n
    groups = G.groups
    eq_ptr = G.eq_fac_ptr
    fac_grp = G.fac_grp
    fac_b = G.fac_b
    fac_a_ptr = G.fac_a_ptr
    fac_a = G.fac_a
    omc_zero = T <: Complex && iszero(omc)
    if U !== nothing
        if omc_zero
            fill!(U, zero(T))
        elseif T === ComplexF64 && imag(omc) == 0.0
            s = real(omc)
            @inbounds for idx in eachindex(U)
                z = U[idx]
                U[idx] = ComplexF64(s * real(z), s * imag(z))
            end
        else
            @inbounds for idx in eachindex(U)
                U[idx] = omc * U[idx]
            end
        end
    end
    @inbounds for i in 1:n
        f0 = eq_ptr[i]
        f1 = eq_ptr[i + 1] - 1
        nf = f1 - f0 + 1
        cγ = c * convert(T, G.γ[i])
        if nf == 0
            u[i] = omc_zero ? cγ : (omc * u[i] + cγ)
            continue
        end
        pref[1] = cγ
        for q in 1:nf
            f = f0 + q - 1
            grp = groups[fac_grp[f]]
            ap = fac_a_ptr[f]
            v = -convert(T, fac_b[f])
            for r in eachindex(grp)
                v = v + convert(T, fac_a[ap + r - 1]) * y[grp[r]]
            end
            vals[q] = v
            pref[q + 1] = pref[q] * v
        end
        u[i] = omc_zero ? pref[nf + 1] : (omc * u[i] + pref[nf + 1])
        if U !== nothing
            suff = one(T)
            for q in nf:-1:1
                dG_dv = pref[q] * suff
                f = f0 + q - 1
                grp = groups[fac_grp[f]]
                ap = fac_a_ptr[f]
                for r in eachindex(grp)
                    j = grp[r]
                    U[i, j] = U[i, j] + dG_dv * convert(T, fac_a[ap + r - 1])
                end
                suff = suff * vals[q]
            end
        end
    end
    return nothing
end

# Zero-allocation truncated polynomial product 3-jet blend for linear-product start system
function _lp_blend_taylor!(
        u::AbstractVector{T},
        ::Val{K},
        G::LinearProductStartSystem,
        tf::AbstractMatrix{T},
        ty::AbstractMatrix{T},
        c0::T,
        omc0::T,
        c1::T,
    ) where {K, T}
    n = G.n
    groups = G.groups
    eq_ptr = G.eq_fac_ptr
    fac_grp = G.fac_grp
    fac_b = G.fac_b
    fac_a_ptr = G.fac_a_ptr
    fac_a = G.fac_a
    zT = zero(T)
    @inbounds for i in 1:n
        f0 = eq_ptr[i]
        f1 = eq_ptr[i + 1] - 1
        p0 = convert(T, G.γ[i])
        p1 = zT
        p2 = zT
        p3 = zT
        for f in f0:f1
            grp = groups[fac_grp[f]]
            ap = fac_a_ptr[f]
            v0 = -convert(T, fac_b[f])
            v1 = zT
            v2 = zT
            for r in eachindex(grp)
                a = convert(T, fac_a[ap + r - 1])
                col = grp[r]
                v0 = v0 + a * ty[1, col]
                K >= 2 && (v1 = v1 + a * ty[2, col])
                K >= 3 && (v2 = v2 + a * ty[3, col])
            end
            if K == 1
                p0 = p0 * v0
            elseif K == 2
                np2 = p2 * v0 + p1 * v1
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2 = np0, np1, np2
            else
                np3 = p3 * v0 + p2 * v1 + p1 * v2
                np2 = p2 * v0 + p1 * v1 + p0 * v2
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2, p3 = np0, np1, np2, np3
            end
        end
        tg_km1, tg_k = if K == 1
            (p0, p1)
        elseif K == 2
            (p1, p2)
        else
            (p2, p3)
        end
        u[i] = omc0 * tf[K + 1, i] + c0 * tg_k + c1 * (tg_km1 - tf[K, i])
    end
    return nothing
end

@inline blend_eval_and_jac!(u, U, H::MultiHomogeneousHomotopy, x, c, omc, work::_MHWork) =
    _lp_blend_eval_and_jac!(u, U, H.G, x, c, omc, work.vals, work.pref)

@inline blend_taylor!(
    u, ::Val{K}, H::MultiHomogeneousHomotopy, tf, tx, c0, omc0, c1, ::Any, ::Bool
) where {K} =
    _lp_blend_taylor!(u, Val(K), H.G, tf, tx.data, c0, omc0, c1)
@inline blend_taylor!(
    u, ::Val{K}, H::MultiHomogeneousHomotopy, tf, tx, c0, omc0, c1, ::Any;
    incremental::Bool = false
) where {K} =
    _lp_blend_taylor!(u, Val(K), H.G, tf, tx.data, c0, omc0, c1)

end # module Kernels
