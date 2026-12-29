# Padé(2,1) only where x₂ᵢh² and x₃ᵢh³ exceed this fraction of max(|xᵢ|, |x₁ᵢh|, …)
const PADE_NEGLIGIBLE = 1.0e-12

@inline _cmax(z::ComplexF64) = max(abs(real(z)), abs(imag(z)))

# Select the larger component as the divisor without a data-dependent branch.
# Preserve the order of the two products in each component of the quotient.
@inline function _pade_div(z::ComplexF64, w::ComplexF64)
    x, y = reim(z)
    u, v = reim(w)
    swap = abs(v) > abs(u)
    a, b = ifelse(swap, y, x), ifelse(swap, x, y)
    c, d = ifelse(swap, v, u), ifelse(swap, u, v)
    r = d / c
    t = 1.0 / (c + d * r)
    ar, br = a * r, b * r
    # Julia's scaled division also handles exceptional values and
    # underflow in the smaller products.
    if (0x1p-500 < max(abs(a), abs(b)) < 0x1p500) &
            (0x1p-500 < abs(c) < 0x1p500) & (ar != 0) & (br != 0)
        q = (b - ar) * t
        return ComplexF64((a + br) * t, ifelse(swap, -q, q))
    end
    return z / w
end

@inline function _predict_vec!(
        x̂::Vector{E}, x̂_f64::Union{Nothing, Vector{ComplexF64}},
        X::Matrix{E}, K::Int, pade::Bool, h::Float64
    ) where {E}
    hR = convert(real(E), h)
    ah = abs(h)
    ah2 = ah * ah
    ah3 = ah2 * ah
    @inbounds for i in eachindex(x̂)
        if pade
            # Padé(2,1) unless x₂ᵢ or x₃ᵢ contributes nothing over the step, using
            # overflow/underflow-safe L∞ magnitudes (no hypot) and guarding near-zero δ.
            a0 = _cmax(ComplexF64(X[1, i]))
            a1 = _cmax(ComplexF64(X[2, i])) * ah
            a2 = _cmax(ComplexF64(X[3, i])) * ah2
            a3 = _cmax(ComplexF64(X[4, i])) * ah3
            amax = max(max(a0, a1), max(a2, a3))
            τ = PADE_NEGLIGIBLE * amax
            if isfinite(amax) && a3 > τ && a2 > τ
                if E === ComplexF64
                    δ = 1 - _pade_div(h * X[4, i], X[3, i])
                    dm = _cmax(δ)
                    if 1.0e-4 <= dm < Inf
                        v = X[1, i] + h * (X[2, i] + _pade_div(h * X[3, i], δ))
                        if isfinite(v)
                            x̂[i] = v
                            x̂_f64 === nothing || (x̂_f64[i] = v)
                            continue
                        end
                    end
                else
                    δ = one(E) - hR * (X[4, i] / X[3, i])
                    dm = _cmax(ComplexF64(δ))
                    if 1.0e-4 <= dm < Inf
                        v = X[1, i] + hR * (X[2, i] + hR * (X[3, i] / δ))
                        vf = ComplexF64(v)
                        if isfinite(vf)
                            x̂[i] = v
                            x̂_f64 === nothing || (x̂_f64[i] = vf)
                            continue
                        end
                    end
                end
            end
        end
        # x̂ = x + h x₁ + … + h^K x_K (Horner; FMA in Float64)
        v = X[K + 1, i]
        for k in K:-1:1
            v = E === ComplexF64 ? muladd(h, v, X[k, i]) : (X[k, i] + hR * v)
        end
        x̂[i] = v
        x̂_f64 === nothing || (x̂_f64[i] = ComplexF64(v))
    end
    return x̂_f64 === nothing ? x̂ : x̂_f64
end

# x̂ from the Taylor coefficients in T.tx (or B.tx on extended rungs) over the step h
@noinline _dd_predict!(T::Tracker, D::_DDBuffer)::Vector{ComplexF64} =
    predict_extended!(T, D, D.at_f64)

predict!(T::Tracker, h::Real) = predict!(T, Float64(h))
function predict!(T::Tracker, h::Float64)
    rung = T.rung[]
    if rung == DOUBLE_DOUBLE
        D = dd_buffer(T)
        D.at_f64 = h
        return (@cold _dd_predict!(T, D))::Vector{ComplexF64}
    end
    rung == QUAD_DOUBLE && return (@cold predict_extended!(T, qd_buffer(T), h))::Vector{ComplexF64}
    return _predict_vec!(
        T.x̂, nothing, T.tx.data, T.options.predictor_order,
        _pade_predictor(T.options), h
    )
end

predict_extended!(T::Tracker, B::Extended{E}, h::Float64) where {E} =
    _predict_vec!(
    B.x̂, T.x̂, B.tx.data, T.options.predictor_order,
    _pade_predictor(T.options), h
)

# Factor H_x at (x, t) and return the Newton update solving H_x Δx = H in T.Δx (and B.Δx
# on extended rungs), in the precision of the current rung. `r = 1 - t` or `StartTime(t)`.
@noinline _dd_newton_update_f64!(T::Tracker, D::_DDBuffer, x, st::TrackState, reuse_at::Bool)::Bool =
    extended_newton_update!(T, D, x, D.at_f64, st; reuse_at)
@noinline _dd_newton_update!(T::Tracker, x, r, st::TrackState, reuse_at::Bool)::Bool =
    extended_newton_update!(T, dd_buffer(T), x, r, st; reuse_at)
@noinline _qd_newton_update!(T::Tracker, x, r, st::TrackState, reuse_at::Bool)::Bool =
    extended_newton_update!(T, qd_buffer(T), x, r, st; reuse_at)

@noinline function _dd_res_newton_eval_f64!(
        T::Tracker, B::DDResidualBuf, x, reuse_at::Bool, have_dd_residual::Bool
    )
    H, S = T.homotopy, T.seg
    if !_reuse_dd_residual(H, reuse_at, have_dd_residual)
        B.x .= x
        homotopy_eval!(B.u, H, S, B.x, B.at_f64, B)
    end
    @inbounds for i in eachindex(T.u)
        T.u[i] = ComplexF64(B.u[i])
    end
    return nothing
end
@noinline function _dd_res_newton_eval!(
        T::Tracker, B::DDResidualBuf, x, r, reuse_at::Bool, have_dd_residual::Bool
    )
    H, S = T.homotopy, T.seg
    if !_reuse_dd_residual(H, reuse_at, have_dd_residual)
        B.x .= x
        homotopy_eval!(B.u, H, S, B.x, r, B)
    end
    @inbounds for i in eachindex(T.u)
        T.u[i] = ComplexF64(B.u[i])
    end
    return nothing
end

# Only the built-in parameter homotopy keeps its double-double residual in
# an independent buffer. A repeated time alone does not imply a repeated x.
@inline _reuse_dd_residual(H, reuse_at, valid) =
    valid && reuse_at && _is_param_homotopy(H)

function newton_update!(
        T::Tracker, x, r, st::TrackState; reuse_at::Bool = false,
        have_dd_residual::Bool = false, float_residual::Vector{ComplexF64} = T.u
    )
    rung = T.rung[]
    if rung == DOUBLE_DOUBLE
        if r isa Float64
            D = dd_buffer(T)
            D.at_f64 = r
            return @cold _dd_newton_update_f64!(T, D, x, st, reuse_at)::Bool
        end
        return @cold _dd_newton_update!(T, x, r, st, reuse_at)::Bool
    end
    rung == QUAD_DOUBLE && return @cold _qd_newton_update!(T, x, r, st, reuse_at)::Bool
    H, S = T.homotopy, T.seg
    _homotopy_eval_and_jac!(float_residual, T.U, H, S, x, r, nothing, reuse_at)
    if rung == F64_DD_RESIDUAL
        # the same Float64 point x, evaluated without residual rounding error
        B = dd_res_buffer(T)
        if r isa Float64
            B.at_f64 = r
            @cold _dd_res_newton_eval_f64!(T, B, x, reuse_at, have_dd_residual)
        else
            @cold _dd_res_newton_eval!(T, B, x, r, reuse_at, have_dd_residual)
        end
    end
    factorize!(T.LU, T.U)
    st.factorizations += 1
    LinearAlgebra.issuccess(T.LU) || return false
    LinearAlgebra.ldiv!(T.Δx, T.LU, T.u)
    st.solves += 1
    return all(isfinite, T.Δx)
end

# Custom homotopies can provide only the joint Float64 residual and Jacobian.
# Return false to request a full Newton step when the residual hook is absent.
@inline function _chord_residual!(u, H, S, x, at, B, reuse_at::Bool)
    if _has_reuse_homotopy_eval(H)
        homotopy_eval!(u, H, S, x, at, B; reuse_at)
    else
        applicable(homotopy_eval!, u, H, S, x, at, B) || return false
        homotopy_eval!(u, H, S, x, at, B)
    end
    return true
end

@noinline function _dd_res_chord_eval_f64!(
        T::Tracker, B::DDResidualBuf, x, reuse_at::Bool, have_dd_residual::Bool
    )::Bool
    H, S = T.homotopy, T.seg
    if !_reuse_dd_residual(H, reuse_at, have_dd_residual)
        B.x .= x
        _chord_residual!(B.u, H, S, B.x, B.at_f64, B, reuse_at) || return false
    end
    @inbounds for i in eachindex(T.u)
        T.u[i] = ComplexF64(B.u[i])
    end
    return true
end
@noinline function _dd_res_chord_eval!(
        T::Tracker, B::DDResidualBuf, x, r, reuse_at::Bool, have_dd_residual::Bool
    )::Bool
    H, S = T.homotopy, T.seg
    if !_reuse_dd_residual(H, reuse_at, have_dd_residual)
        B.x .= x
        _chord_residual!(B.u, H, S, B.x, r, B, reuse_at) || return false
    end
    @inbounds for i in eachindex(T.u)
        T.u[i] = ComplexF64(B.u[i])
    end
    return true
end

# Chord Newton update: evaluate residual only and solve against the already-factored `T.LU`.
function chord_newton_update!(
        T::Tracker, x, r, st::TrackState; reuse_at::Bool = true,
        have_dd_residual::Bool = false
    )
    rung = T.rung[]
    H, S = T.homotopy, T.seg
    if rung == F64_DD_RESIDUAL
        B = dd_res_buffer(T)
        ok = if r isa Float64
            B.at_f64 = r
            @cold _dd_res_chord_eval_f64!(T, B, x, reuse_at, have_dd_residual)::Bool
        else
            @cold _dd_res_chord_eval!(T, B, x, r, reuse_at, have_dd_residual)::Bool
        end
        ok || return false
    else
        _chord_residual!(T.u, H, S, x, r, nothing, reuse_at) || return false
    end
    LinearAlgebra.ldiv!(T.Δx, T.LU, T.u)
    st.solves += 1
    return all(isfinite, T.Δx)
end

function extended_chord_newton_update!(
        T::Tracker, B::Extended{E}, @nospecialize(x_in::AbstractVector), at,
        st::TrackState; reuse_at::Bool = true
    ) where {E}
    H, S = T.homotopy, T.seg
    xe = if x_in === B.x || x_in === B.x̂
        x_in::Vector{E}
    else
        B.x̂ .= x_in
        B.x̂
    end
    _chord_residual!(B.u, H, S, xe, at, B, reuse_at) || return false
    LinearAlgebra.ldiv!(B.Δx, B.LU, B.u)
    st.solves += 1
    @inbounds for i in eachindex(T.Δx)
        T.Δx[i] = ComplexF64(B.Δx[i])
    end
    return all(isfinite, T.Δx)
end

function extended_newton_update!(
        T::Tracker, B::Extended{E}, @nospecialize(x_in::AbstractVector), at,
        st::TrackState; reuse_at::Bool = false
    ) where {E}
    H, S = T.homotopy, T.seg
    xe = if x_in === B.x || x_in === B.x̂
        x_in::Vector{E}
    else
        B.x̂ .= x_in
        B.x̂
    end
    _homotopy_eval_and_jac!(B.u, B.U, H, S, xe, at, B, reuse_at)
    factorize!(B.LU, B.U)
    st.factorizations += 1
    LinearAlgebra.issuccess(B.LU) || return false
    LinearAlgebra.ldiv!(B.Δx, B.LU, B.u)
    st.solves += 1
    @inbounds for i in eachindex(T.Δx)
        T.Δx[i] = ComplexF64(B.Δx[i])
    end
    return all(isfinite, T.Δx)
end

# Taylor coefficients x₁, …, x_K of the path x(t + s) = x₀ + x₁s + … at (x, t), K =
# order (default predictor_order), reusing the factorization of H_x at (x, t):
#   x_k = -H_x⁻¹ [s^k] H(x₀ + x₁s + … + x_{k-1}s^{k-1}, t + s),
# one incremental Taylor pass and one solve per order, in the precision of the current
# rung. Stored in rows 2:K+1 of T.tx (and B.tx on extended rungs). `r = 1 - t`.
@noinline _dd_taylor_coefficients_f64!(
    T::Tracker, D::_DDBuffer, x, st::TrackState, order::Int, reuse_at::Bool
)::Bool =
    extended_taylor_coefficients!(T, D, x, D.at_f64, st; order, reuse_at)

@noinline _dd_taylor_coefficients!(
    T::Tracker, x, r, st::TrackState, order::Int, reuse_at::Bool
)::Bool =
    extended_taylor_coefficients!(T, dd_buffer(T), x, r, st; order, reuse_at)

@noinline _qd_taylor_coefficients!(
    T::Tracker, x, r, st::TrackState, order::Int,
    reuse_at::Bool
)::Bool =
    extended_taylor_coefficients!(T, qd_buffer(T), x, r, st; order, reuse_at)

function taylor_coefficients!(
        T::Tracker, x, r, st::TrackState;
        order::Int = T.options.predictor_order, reuse_at::Bool = false
    )
    rung = T.rung[]
    ok = if rung == DOUBLE_DOUBLE
        if r isa Float64
            D = dd_buffer(T)
            D.at_f64 = r
            @cold _dd_taylor_coefficients_f64!(T, D, x, st, order, reuse_at)::Bool
        else
            @cold _dd_taylor_coefficients!(T, x, r, st, order, reuse_at)::Bool
        end
    elseif rung == QUAD_DOUBLE
        @cold _qd_taylor_coefficients!(T, x, r, st, order, reuse_at)::Bool
    else
        _homotopy_prepare_taylor!(T.homotopy, T.seg, r, nothing, reuse_at)
        X = T.tx.data
        z0 = zero(ComplexF64)
        @inbounds for j in axes(X, 2)
            X[1, j] = x[j]
            X[2, j] = z0
            X[3, j] = z0
            X[4, j] = z0
        end
        float64_taylor_coefficients!(T, r, st, order)
    end
    ok || return false
    T.options.trust_region && order == 3 && (T.τ[] = pole_distance(T))
    return true
end

@inline function _copy_tx_rows!(dst::Matrix{T}, src::Matrix{T}, ::Val{K}) where {K, T}
    @inbounds for i in axes(src, 2)
        dst[1, i] = src[1, i]
        K >= 2 && (dst[2, i] = src[2, i])
        K >= 3 && (dst[3, i] = src[3, i])
    end
    return nothing
end

@inline function _f64_taylor_order!(T::Tracker, ::Val{K}, tx_k, at, st::TrackState) where {K}
    _tracking_taylor!(T.u, Val(K), T.homotopy, T.seg, tx_k, at)
    LinearAlgebra.ldiv!(T.ẋ, T.LU, T.u)
    st.solves += 1
    all(isfinite, T.ẋ) || return false
    X = T.tx.data
    @inbounds for i in eachindex(T.ẋ)
        X[K + 1, i] = -T.ẋ[i]
    end
    return true
end

@noinline function _f64_taylor_full!(T::Tracker, st::TrackState, ord::Int, at)::Bool
    _f64_taylor_order!(T, Val(1), T.tx, at, st) || return false
    ord == 1 && return true
    _f64_taylor_order!(T, Val(2), T.tx, at, st) || return false
    ord == 2 && return true
    return _f64_taylor_order!(T, Val(3), T.tx, at, st)
end

function float64_taylor_coefficients!(
        T::Tracker, at, st::TrackState,
        ord::Int = T.options.predictor_order
    )
    X = T.tx.data
    if homotopy_is_linear_t(T.homotopy)
        _copy_tx_rows!(T.tx1.data, X, Val(1))
        _f64_taylor_order!(T, Val(1), T.tx1, at, st) || return false
        ord == 1 && return true
        _copy_tx_rows!(T.tx2.data, X, Val(2))
        _f64_taylor_order!(T, Val(2), T.tx2, at, st) || return false
        ord == 2 && return true
        _copy_tx_rows!(T.tx3.data, X, Val(3))
        return _f64_taylor_order!(T, Val(3), T.tx3, at, st)
    end
    return @cold _f64_taylor_full!(T, st, ord, _has_reuse_homotopy_eval(T.homotopy) ? 0.0 : at)::Bool
end

@noinline function _ext_taylor_seed_other!(L::Extended, @nospecialize(x_in::AbstractVector))
    XL = L.tx.data
    @inbounds for i in axes(XL, 2)
        XL[1, i] = x_in[i]
        for r in 2:size(XL, 1)
            XL[r, i] = zero(eltype(XL))
        end
    end
    return nothing
end

@noinline function _ext_taylor_solve_other!(
        L::Extended, B::Extended{E}, XB::Matrix{E},
        X::Matrix{ComplexF64}, k::Int, st::TrackState
    ) where {E}
    XL = L.tx.data
    L.u .= B.u
    LinearAlgebra.ldiv!(L.Δx, L.LU, L.u)
    st.solves += 1
    all(isfinite, L.Δx) || return false
    @inbounds for i in eachindex(L.Δx)
        v = -L.Δx[i]
        XL[k + 1, i] = v
        XB[k + 1, i] = convert(E, v)
        X[k + 1, i] = ComplexF64(v)
    end
    return true
end

@inline function _ext_taylor_seed_bx!(
        XB::Matrix{E}, X::Matrix{ComplexF64},
        @nospecialize(x_in::AbstractVector)
    ) where {E}
    zE = zero(E)
    zF = zero(ComplexF64)
    nr = size(XB, 1)
    if x_in isa Vector{E}
        @inbounds for i in axes(XB, 2)
            xi = x_in[i]
            XB[1, i] = xi
            X[1, i] = ComplexF64(xi)
            for r in 2:nr
                XB[r, i] = zE
                X[r, i] = zF
            end
        end
    elseif x_in isa Vector{ComplexF64}
        @inbounds for i in axes(XB, 2)
            xi = x_in[i]
            XB[1, i] = convert(E, xi)
            X[1, i] = xi
            for r in 2:nr
                XB[r, i] = zE
                X[r, i] = zF
            end
        end
    else
        @inbounds for i in axes(XB, 2)
            xi = x_in[i]
            XB[1, i] = convert(E, xi)
            X[1, i] = ComplexF64(xi)
            for r in 2:nr
                XB[r, i] = zE
                X[r, i] = zF
            end
        end
    end
    return nothing
end

function extended_taylor_coefficients!(
        T::Tracker, B::Extended{E, LA},
        @nospecialize(x_in::AbstractVector), at, st::TrackState;
        order::Int = T.options.predictor_order, reuse_at::Bool = false
    ) where {E, LA}
    return _extended_taylor_coefficients_same!(T, B, x_in, at, st, order, reuse_at)
end

function extended_taylor_coefficients!(
        T::Tracker, B::Extended{E, LA},
        @nospecialize(x_in::AbstractVector), at, st::TrackState, L::Extended;
        order::Int = T.options.predictor_order, reuse_at::Bool = false
    ) where {E, LA}
    L === B && return _extended_taylor_coefficients_same!(T, B, x_in, at, st, order, reuse_at)
    return @cold _extended_taylor_coefficients_mixed!(T, B, x_in, at, st, L, order, reuse_at)::Bool
end

@inline function _ext_taylor_solve_same!(
        B::Extended{E}, XB::Matrix{E},
        X::Matrix{ComplexF64}, k::Int, st::TrackState
    ) where {E}
    LinearAlgebra.ldiv!(B.Δx, B.LU, B.u)
    st.solves += 1
    all(isfinite, B.Δx) || return false
    @inbounds for i in eachindex(B.Δx)
        v = -B.Δx[i]
        XB[k + 1, i] = v
        X[k + 1, i] = ComplexF64(v)
    end
    return true
end

@inline function _ext_taylor_order!(
        T::Tracker, B::Extended{E}, ::Val{K}, tx_k, at,
        st::TrackState, L
    ) where {E, K}
    homotopy_taylor!(B.u, Val(K), T.homotopy, T.seg, tx_k, at, B, K > 1)
    return L === nothing ?
        _ext_taylor_solve_same!(B, B.tx.data, T.tx.data, K, st) :
        _ext_taylor_solve_other!(L, B, B.tx.data, T.tx.data, K, st)
end

@noinline function _extended_taylor_curved_same!(
        T::Tracker, B::Extended{E, LA}, at_arg,
        st::TrackState, order::Int
    ) where {E, LA}
    at = at_arg === nothing ? B.at_f64 : at_arg
    _ext_taylor_order!(T, B, Val(1), B.tx, at, st, nothing) || return false
    order == 1 && return true
    _ext_taylor_order!(T, B, Val(2), B.tx, at, st, nothing) || return false
    order == 2 && return true
    return _ext_taylor_order!(T, B, Val(3), B.tx, at, st, nothing)
end

@inline function _ext_taylor_linear_orders!(
        T::Tracker, B::Extended{E}, at, st::TrackState,
        order::Int, L
    ) where {E}
    XB = B.tx.data
    _copy_tx_rows!(B.tx1.data, XB, Val(1))
    _ext_taylor_order!(T, B, Val(1), B.tx1, at, st, L) || return false
    order == 1 && return true
    _copy_tx_rows!(B.tx2.data, XB, Val(2))
    _ext_taylor_order!(T, B, Val(2), B.tx2, at, st, L) || return false
    order == 2 && return true
    _copy_tx_rows!(B.tx3.data, XB, Val(3))
    return _ext_taylor_order!(T, B, Val(3), B.tx3, at, st, L)
end

@noinline function _extended_taylor_coefficients_same!(
        T::Tracker, B::Extended{E, LA},
        @nospecialize(x_in::AbstractVector), at, st::TrackState,
        order::Int, reuse_at::Bool
    ) where {E, LA}
    _ext_taylor_seed_bx!(B.tx.data, T.tx.data, x_in)
    _homotopy_prepare_taylor!(T.homotopy, T.seg, at, B, reuse_at)
    homotopy_is_linear_t(T.homotopy) && return _ext_taylor_linear_orders!(T, B, at, st, order, nothing)
    if at isa Float64
        B.at_f64 = at
        return @cold _extended_taylor_curved_same!(T, B, nothing, st, order)::Bool
    end
    return @cold _extended_taylor_curved_same!(T, B, at, st, order)::Bool
end

@noinline function _extended_taylor_coefficients_mixed!(
        T::Tracker, B::Extended{E, LA},
        @nospecialize(x_in::AbstractVector), at, st::TrackState,
        @nospecialize(L::Extended), order::Int, reuse_at::Bool
    ) where {E, LA}
    _ext_taylor_seed_bx!(B.tx.data, T.tx.data, x_in)
    _ext_taylor_seed_other!(L, x_in)
    _homotopy_prepare_taylor!(T.homotopy, T.seg, at, B, reuse_at)
    homotopy_is_linear_t(T.homotopy) && return _ext_taylor_linear_orders!(T, B, at, st, order, L)
    _ext_taylor_order!(T, B, Val(1), B.tx, at, st, L) || return false
    order == 1 && return true
    _ext_taylor_order!(T, B, Val(2), B.tx, at, st, L) || return false
    order == 2 && return true
    return _ext_taylor_order!(T, B, Val(3), B.tx, at, st, L)
end

# τ = minᵢ |x₂ᵢ| / |x₃ᵢ| over coordinates whose x₂ᵢ is not negligible (v2's guard,
# with λᵢ = |x₁ᵢ|, or the weight wᵢ if x₁ᵢ = 0, as the scale of the coordinate's motion).
# The guard is |x₂ᵢ|/λ² > 1e-14 max(|x₁ᵢ|/λ, |x₂ᵢ|/λ², |x₃ᵢ|/λ³), squared and multiplied
# by λ⁴ (no high powers of λ to underflow). Squared magnitudes in the loop (abs, i.e.
# hypot, per entry is measurably slower); |x₂ᵢ| / |x₃ᵢ| only at the minimizing coordinate.
# `POLE_NEGLIGIBLE`, `NO_POLE`, `_pole_scale`, and `_pole_significant` are defined in
# `regular_step.jl`.
pole_distance(T::Tracker) = pole_distance(T.tx.data, T.w)
# Only the exploding-term exception needs a maximum over all coordinates.
@noinline function _max_relative_c2(X, w)
    max_rel_c2 = 0.0
    @inbounds for i in axes(X, 2)
        s² = max(abs2(X[1, i]), w[i] > 0 ? w[i]^2 : 0.0)
        s² > 0.0 || (s² = 1.0)
        r2 = abs2(X[3, i]) / s²
        isfinite(r2) && r2 > max_rel_c2 && (max_rel_c2 = r2)
    end
    return max_rel_c2
end

function pole_distance(X::AbstractMatrix, w::AbstractVector)
    τ², imin = Inf, 0
    max_rel_c2 = -1.0
    @inbounds for i in axes(X, 2)
        c², c³ = abs2(X[3, i]), abs2(X[4, i])
        q = c² / c³
        q < τ² || continue
        c¹ = abs2(X[2, i])
        s², λ² = _pole_scale(X[1, i], c¹, w[i])
        # Never skip a genuinely exploding high-order term (|x₂| > λ, e.g. cancelled DD Taylor
        # or tight pole τ ≪ 1), while ignoring pure Float64 LU roundoff noise when x₁ ≈ x₂ ≈ 0.
        if !_pole_significant(c¹, c², c³, λ²)
            isfinite(c²) && isfinite(c³) && c³ > 0 && c² > max(λ², 1.0e-16 * s²) || continue
            max_rel_c2 < 0 && (max_rel_c2 = _max_relative_c2(X, w))
            c² > 1.0e-20 * s² * max_rel_c2 || continue
        end
        τ², imin = q, i
    end
    imin == 0 && return NO_POLE
    return @inbounds abs(X[3, imin]) / abs(X[4, imin])
end

## Single points of the path, outside of `track`

# One Newton update of x at the target (t = 1, the whole line) with the corrector of the
# final refinement: Float64 Jacobian and LU, double-double residual. The update is in T.Δx;
# false if it is not finite.
function target_newton_update!(
        T::Tracker, x, st::TrackState = T.scratch_st;
        init_segment::Bool = true
    )
    if init_segment
        set_segment!(T.seg, T.homotopy, 1, 0)
        T.rung[] = _ENDGAME_RESIDUAL
    end
    return newton_update!(T, x, 0.0, st)
end

# x refined by one Newton update at (complex) remaining time c of the whole path, and dx/dc
# there, at `rung` (defaulting to at least F64_DD_RESIDUAL, preserving an active DD/QD rung);
# auto-upgrades to DOUBLE_DOUBLE if Float64 LU is singular/nonfinite and allowed.
# Uses order-1 Taylor only (no wasted k = 2, 3 passes or pole_distance) and evaluates real c
# on the exact whole line (1, 0) to avoid (c + 1) - c cancellation at tiny c.
@noinline function _refine_with_derivative_ext!(
        T::Tracker, B::Extended{E}, x::AbstractVector,
        at, use_buffer::Bool, st::TrackState, c_div, ::Val{dd_out}
    ) where {E, dd_out}
    use_buffer || (B.x .= x)
    extended_newton_update!(T, B, B.x, at, st) || return nothing
    B.x .-= B.Δx
    extended_newton_update!(T, B, B.x, at, st; reuse_at = true) || return nothing
    extended_taylor_coefficients!(T, B, B.x, at, st; order = 1, reuse_at = true) || return nothing
    x1 = ComplexF64.(B.x)
    cE = c_div === nothing ? nothing : convert(E, c_div)
    if dd_out
        x_dd = ComplexDF64.(B.x)
        dx_dd = if cE === nothing
            ComplexDF64[convert(ComplexDF64, -B.tx.data[2, i]) for i in eachindex(x1)]
        else
            inv_c = inv(cE)
            ComplexDF64[convert(ComplexDF64, -B.tx.data[2, i] * inv_c) for i in eachindex(x1)]
        end
        return (x1, x_dd, dx_dd)
    end
    dx1 = if cE === nothing
        ComplexF64[ComplexF64(-B.tx.data[2, i]) for i in eachindex(x1)]
    else
        inv_c = inv(cE)
        ComplexF64[ComplexF64(-B.tx.data[2, i] * inv_c) for i in eachindex(x1)]
    end
    return (x1, dx1)
end

@noinline function _scaled_derivative_dd_reuse!(
        T::Tracker, D::_DDBuffer, x::AbstractVector,
        use_buffer::Bool, st::TrackState
    )
    LinearAlgebra.issuccess(D.LU) || return nothing
    use_buffer || (D.x .= x)
    extended_taylor_coefficients!(T, D, D.x, 1.0, st; order = 1) || return nothing
    x1 = ComplexF64.(D.x)
    c_dx_dd = ComplexDF64[-D.tx.data[2, i] for i in eachindex(x1)]
    return (x1, copy(D.x), c_dx_dd)
end

@noinline function _scaled_derivative_qd_reuse!(
        T::Tracker, Q::Extended, x::AbstractVector,
        use_buffer::Bool, st::TrackState
    )
    LinearAlgebra.issuccess(Q.LU) || return nothing
    use_buffer || (Q.x .= x)
    extended_taylor_coefficients!(T, Q, Q.x, 1.0, st; order = 1) || return nothing
    x1 = ComplexF64.(Q.x)
    x_dd = ComplexDF64.(Q.x)
    c_dx_dd = ComplexDF64[convert(ComplexDF64, -Q.tx.data[2, i]) for i in eachindex(x1)]
    return (x1, x_dd, c_dx_dd)
end

function _refine_with_derivative_impl!(
        T::Tracker, x::AbstractVector, c::Number,
        rung::Int, use_buffer::Bool, ::Val{dd_out}, ::Val{scaled_out}
    ) where {dd_out, scaled_out}
    old_rung = T.rung[]
    st = T.scratch_st
    # Segment setup:
    # - When `scaled_out` (returning c*dx/dc) and c != 0 (real or complex): use chord (c, 0)
    #   at at = 1.0, where c(1) = c and dc/dt = -c with zero cancellation in F64/DD/QD, so
    #   -tx[2, :] = +c*dx/dc directly.
    # - When `!scaled_out` (returning dx/dc): real c or c == 0 uses whole line (1, 0) at
    #   at = Float64(real(c)); nonzero complex c uses chord (c, 0) at at = 1.0 and divides
    #   -tx[2, :] by c (avoiding the c + 1 cancellation at |c| ≪ 1).
    use_scaled_chord = !iszero(c) && (scaled_out || !(c isa Real))
    at = if use_scaled_chord
        set_segment!(T.seg, T.homotopy, c, 0)
        1.0
    else
        set_segment!(T.seg, T.homotopy, 1, 0)
        Float64(real(c))
    end
    c_div = (use_scaled_chord && !scaled_out) ? ComplexF64(c) : nothing
    T.rung[] = rung
    try
        if rung < DOUBLE_DOUBLE
            if newton_update!(T, x, at, st)
                x1 = x .- T.Δx
                if newton_update!(T, x1, at, st) && taylor_coefficients!(T, x1, at, st; order = 1)
                    dx1 = if scaled_out && iszero(c)
                        zeros(ComplexF64, length(x1))
                    elseif c_div === nothing
                        -T.tx.data[2, :]
                    else
                        inv_c = inv(c_div)
                        ComplexF64[-T.tx.data[2, i] * inv_c for i in eachindex(x1)]
                    end
                    return dd_out ? (x1, ComplexDF64.(x1), ComplexDF64.(dx1)) : (x1, dx1)
                end
            end
            MAX_LEVEL[T.options.max_precision] ≥ 1 || return nothing
            rung = DOUBLE_DOUBLE
            T.rung[] = DOUBLE_DOUBLE
            use_buffer = false
        end
        res = if rung == DOUBLE_DOUBLE
            @cold _refine_with_derivative_ext!(T, dd_buffer(T), x, at, use_buffer, st, c_div, Val(dd_out))
        else
            @cold _refine_with_derivative_ext!(T, qd_buffer(T), x, at, use_buffer, st, c_div, Val(dd_out))
        end
        if res !== nothing && scaled_out && iszero(c)
            return (res[1], res[2], zeros(ComplexDF64, length(res[1])))
        end
        return res
    finally
        T.rung[] = old_rung
        set_segment!(T.seg, T.homotopy, 1, 0)
    end
end

refine_with_derivative!(
    T::Tracker, x::AbstractVector, c::Number;
    rung::Int = max(_ENDGAME_RESIDUAL, T.rung[]), use_buffer::Bool = false
) =
    _refine_with_derivative_impl!(T, x, c, rung, use_buffer, Val(false), Val(false))

refine_with_derivative_dd!(
    T::Tracker, x::AbstractVector, c::Number;
    rung::Int = max(_ENDGAME_RESIDUAL, T.rung[]), use_buffer::Bool = false
) =
    _refine_with_derivative_impl!(T, x, c, rung, use_buffer, Val(true), Val(false))

# Return `(x1, x_dd, c_dx_dd)` where `c_dx_dd = c * dx/dc` in `ComplexDF64` with zero
# cancellation for both real and complex `c`. When `reuse_lu = true` immediately after a
# converged `track` chord ending at `c`, reuses the tracker's factored Jacobian at `(x, c)`
# with a single order-1 Taylor pass (0 extra LU factorizations), falling back to full
# Newton + Taylor if the cached LU is unavailable or nonfinite.
function scaled_derivative_dd!(
        T::Tracker, x::AbstractVector, c::Number;
        rung::Int = max(_ENDGAME_RESIDUAL, T.rung[]), use_buffer::Bool = false,
        reuse_lu::Bool = false
    )
    if reuse_lu && !iszero(c)
        old_rung = T.rung[]
        st = T.scratch_st
        set_segment!(T.seg, T.homotopy, c, 0)
        T.rung[] = rung
        try
            if rung < DOUBLE_DOUBLE
                if LinearAlgebra.issuccess(T.LU) && taylor_coefficients!(T, x, 1.0, st; order = 1)
                    x1 = Vector{ComplexF64}(x)
                    c_dx_dd = ComplexDF64[ComplexDF64(-T.tx.data[2, i]) for i in eachindex(x1)]
                    return (x1, ComplexDF64.(x1), c_dx_dd)
                end
            elseif rung == DOUBLE_DOUBLE
                res = @cold _scaled_derivative_dd_reuse!(T, dd_buffer(T), x, use_buffer, st)
                res === nothing || return res
            else
                res = @cold _scaled_derivative_qd_reuse!(T, qd_buffer(T), x, use_buffer, st)
                res === nothing || return res
            end
        finally
            T.rung[] = old_rung
            set_segment!(T.seg, T.homotopy, 1, 0)
        end
    end
    return _refine_with_derivative_impl!(T, x, c, rung, use_buffer, Val(true), Val(true))
end

# The Taylor coefficients of the path at the point x at remaining time r (rows 1:K+1 of
# the returned matrix are x, x₁, …, x_K), the trust region τ there, and, for a step `h`,
# the predicted point; with the corrector's current rung. For tests and diagnostics.
function path_series(T::Tracker, x, r; h = nothing)
    set_segment!(T.seg, T.homotopy, 1, 0)
    st = T.scratch_st
    rf = Float64(r)
    newton_update!(T, x, rf, st) && taylor_coefficients!(T, x, rf, st) ||
        return nothing
    return (; X = copy(T.tx.data), τ = T.τ[], x̂ = h === nothing ? nothing : copy(predict!(T, h)))
end

"""
    track(T::Tracker, x₀; from = 1.0, to = 0.0) -> TrackerResult

Track a solution of a symbolic homotopy from `t = 1` to `t = 0`. A parameter
homotopy moves from the start parameters to the target parameters. If the
start fails the numerical check, [`is_invalid_startvalue`](@ref) returns `true`.

With `from`/`to`, track between two values of the remaining time `c` (`c = 1 - t` on
the whole path, parameters `q + c (p - q)` on the line, `qᵢ exp(c Lᵢ)` on the geometric
path): `x₀` solves the system at `c = from` and the path
is followed along the straight chord from `from` to `to` in the complex `c`-plane (both
may be complex, e.g. arcs of a Cauchy loop). `TrackerResult.t` is then the fraction of the
chord covered (1 on success). `track(T, x₀)` is the whole line, as before.
"""
function track(
        T::Tracker, @nospecialize(x₀::AbstractVector);
        @nospecialize(from::Number = 1.0), @nospecialize(to::Number = 0.0)
    )
    _check_start(x₀, length(T.x̂))
    return T.current = _track_segment(T, x₀; from, to, check_start = true)
end

# Internal segments start at a previously tracked point or a generated start.
# The solve entry point checks supplied starts before dispatching to workers.
function _track_segment(
        T::Tracker, @nospecialize(x₀::AbstractVector);
        @nospecialize(from::Number = 1.0), @nospecialize(to::Number = 0.0),
        check_start::Bool = false
    )
    from == to && throw(ArgumentError("`from` and `to` must differ"))
    if from isa Real && to isa Real
        set_segment!(T.seg, T.homotopy, Float64(from), Float64(to))
    else
        set_segment!(T.seg, T.homotopy, ComplexF64(from), ComplexF64(to))
    end
    return track_line(T, x₀; check_start)::TrackerResult
end

# Lower bound of the relative condition number ‖J̃⁻¹‖ (J̃ = J·diag(w)) from the Newton
# update just computed: its weighted size `nrm` over the largest residual relative to the
# weighted 2-norm of its Jacobian row. Works on both Float64 rungs (T.U, T.u) and extended
# rungs (leading limbs of B.U, B.u, preserved because ldiv! writes B.Δx).
@noinline function _scaled_cond_lower_bound(
        U::AbstractMatrix, u::AbstractVector,
        w::Vector{Float64}, nrm::Float64
    )
    den = 0.0
    @inbounds for i in eachindex(u)
        ui = abs(ComplexF64(u[i]))
        ui == 0.0 && continue
        m = 0.0
        for j in eachindex(w)
            z = ComplexF64(U[i, j])
            a = max(abs(real(z)), abs(imag(z))) * w[j]
            m = max(m, a)
        end
        m == 0.0 && continue
        if !isfinite(m)
            isnan(m) && return NaN
            continue
        end
        invm = inv(m)
        s = 0.0
        for j in eachindex(w)
            z = ComplexF64(U[i, j])
            s += abs2(z * (w[j] * invm))
        end
        d = (ui * invm) / sqrt(s)
        den = max(den, d)
    end
    isnan(den) && return NaN
    return den > 0.0 ? nrm / den : 0.0
end

extended_cond_lower_bound(B::Extended, w::Vector{Float64}, nrm::Float64) =
    _scaled_cond_lower_bound(B.U, B.u, w, nrm)

function cond_lower_bound(T::Tracker, nrm)
    rung = T.rung[]
    rung == DOUBLE_DOUBLE && return @cold extended_cond_lower_bound(dd_buffer(T), T.w, Float64(nrm))::Float64
    rung == QUAD_DOUBLE && return @cold extended_cond_lower_bound(qd_buffer(T), T.w, Float64(nrm))::Float64
    U, u, w = T.U, T.u, T.w
    den2 = 0.0
    @inbounds for i in eachindex(u)
        s = 0.0
        for j in eachindex(w)
            s = muladd(abs2(U[i, j]), abs2(w[j]), s)
        end
        u2 = abs2(u[i])
        if (0x1p-996 <= s < 0x1p996) && (0x1p-996 <= u2 < 0x1p996 || iszero(u[i]))
            den2 = max(den2, u2 / s)
        elseif s != 0.0 || !iszero(u[i]) || !isfinite(s)
            return _scaled_cond_lower_bound(U, u, w, Float64(nrm))
        end
    end
    return den2 > 0.0 ? Float64(nrm) / sqrt(den2) : 0.0
end

# A rejected attempt that ends with ‖Δx‖_w ≤ stall_factor · newton_tol while Newton
# contracts no better than this has hit rounding noise, not a too long step
const NOISE_CONTRACTION = 0.1
# polish (see TrackerOptions polish_cond): at most this many more updates, stopped once an
# update shrinks by less than POLISH_CONTRACTION; above POLISH_DD_FACTOR · polish_cond the
# residual goes to double-double first
const POLISH_UPDATES = 3
const POLISH_CONTRACTION = 0.25
const POLISH_DD_FACTOR = 10

const CHORD_CORRECT_MIN_N = 8

# A reused factorization cannot supply a new determinant or probe signature.
@inline function _try_chord(opts, n, iters, prev, rules, st)
    return opts.mode === :main && n >= CHORD_CORRECT_MIN_N && iters > 0 &&
        prev <= 1.0e-3 && !(_check_probe(rules, st) && _has_probe(st)) &&
        !(_use_det(rules) && _det_unstable_for_chord(st))
end

@inline _accept_chord(opts, nrm, prev) =
    isfinite(nrm) && (nrm <= opts.newton_tol || nrm < min(0.25, opts.max_contraction) * prev)

# Use a single stopping test for scalar, packed and chord corrections. A
# boundary allowance may relax the error tolerance, never the determinant test.
@inline function _newton_decision(
        opts, rules, forcing, interior, k, nrm, prev,
        det_hard = false, det_early_ok = true
    )
    tol = opts.newton_tol
    isfinite(nrm) || return (:reject, NaN)
    if nrm <= tol
        det_hard && return (:reject, NaN)
        # Absolute convergence does not erase the measured contraction.
        Θ = k > 1 && 0.0 < prev < Inf ? nrm / prev : NaN
        return (:accept, Θ)
    end
    k > 1 || return (:continue, NaN)
    Θ = nrm / prev
    Θ < opts.max_contraction || return (:reject, Θ)
    if Θ / (1 - Θ) * nrm <= tol
        return (det_hard ? :reject : :accept, Θ)
    end
    if interior && (rules.early_newton || (forcing && k == 2)) &&
            _regular_converged(nrm, prev, Θ, tol)
        det_hard && return (:reject, Θ)
        det_early_ok && return (:accept, Θ)
    end
    return (:continue, Θ)
end

# The correction ratio measures convergence at a fixed parameter. When the
# absolute tolerance already suffices, it cannot justify a longer predictor
# step or a precision change if a subsequent check rejects the point.
@inline function _record_contraction!(st, nrm, Θ, opts)
    st.last_contraction = Θ
    return nrm <= opts.newton_tol ? NaN : Θ
end

# Newton from the predicted point T.x̂ (or B.x̂ on extended rungs) at remaining time r′:
# (converged, last update norm, contraction Θ, iteration count)
function correct!(T::Tracker, r′, st::TrackState, rules::RegularPathOptions = _REGULAR_OFF)
    rung = T.rung[]
    rung == DOUBLE_DOUBLE && return @cold correct_extended!(T, dd_buffer(T), r′, st, rules)::Tuple{Bool, Float64, Float64, Int}
    rung == QUAD_DOUBLE && return @cold correct_extended!(T, qd_buffer(T), r′, st, rules)::Tuple{Bool, Float64, Float64, Int}
    opts = T.options
    interior = rung == F64 && !st.start_clock && r′ isa Float64 && r′ > 0
    use_det = _use_det(rules)
    need_remember = _check_probe(rules, st) || rules.triggered_probe
    prev = Inf
    nrm = Θ = NaN
    for k in 1:opts.max_newton
        used_chord = false
        have_dd_residual = false
        if _try_chord(opts, size(T.U, 2), k - 1, prev, rules, st)
            if chord_newton_update!(T, T.x̂, r′, st; reuse_at = true)
                have_dd_residual = true
                nrm_c = weighted_norm(T.Δx, T.w)
                if _accept_chord(opts, nrm_c, prev)
                    used_chord = true
                    nrm = nrm_c
                end
            end
        end
        det_hard = false
        det_early_ok = true
        if !used_chord
            newton_update!(T, T.x̂, r′, st; reuse_at = k > 1, have_dd_residual) || return (false, nrm, Θ, k)
            nrm = weighted_norm(T.Δx, T.w)
            isfinite(nrm) || return (false, nrm, Θ, k)
            if use_det
                det_hard, det_early_ok = _det_newton_step!(st, _guard_factors!(st, T.LU, T.U), T.U, 1, k, rules)
            end
            need_remember && _remember_probe!(T, st)
        end
        T.x̂ .-= T.Δx
        decision, Θ = _newton_decision(
            opts, rules, T.boundary_forcing, interior,
            k, nrm, prev, det_hard, det_early_ok
        )
        decision === :reject && return (false, nrm, Θ, k)
        if decision === :accept
            return (LA.overdet_consistent_step(T.U, T.u, T.LU, T.w, nrm, opts.newton_tol), nrm, Θ, k)
        end
        prev = nrm
    end
    return (false, nrm, Θ, opts.max_newton)
end

# Contraction threshold for simplified Newton check on k = 1 in `correct_extended!`:
# catches stale-Jacobian curvature and premature acceptance outside tight root clusters
# (e.g. radius << newton_tol) with zero extra LU on well-converged steps.
const EXT_SIMP_CONTRACTION = 0.05

function correct_extended!(
        T::Tracker, B::Extended{E}, r′, st::TrackState,
        rules::RegularPathOptions = _REGULAR_OFF
    ) where {E}
    opts = T.options
    H = T.homotopy
    eval_floor = E === ComplexDF64 ? 1.0e-18 : 1.0e-44
    cond_eps = E === ComplexDF64 ? 1.0e-26 : 1.0e-54
    in_eg = opts.mode !== :main
    max_it = in_eg ? max(opts.max_newton, 4) : max(opts.max_newton, 5)
    use_det = _use_det(rules)
    need_remember = (st.accepted == 0 || _fixed_probe(st) !== nothing || rules.triggered_probe) && (_has_probe(st) || rules.triggered_probe)
    prev = Inf
    nrm = Θ = NaN
    for k in 1:max_it
        extended_newton_update!(T, B, B.x̂, r′, st; reuse_at = k > 1) || return (false, nrm, Θ, k)
        det_hard = false
        if use_det
            det_hard, _ = _det_newton_step!(st, B.LU, B.U, 1, k, rules)
        end
        need_remember && _remember_probe!(T, st)
        B.x̂ .-= B.Δx
        nrm = weighted_norm(T.Δx, T.w)
        isfinite(nrm) || return (false, nrm, Θ, k)
        noise_E = max(eval_floor, cond_eps * extended_cond_lower_bound(B, T.w, nrm))
        tol_ext = (in_eg && E === ComplexDF64) ? opts.newton_tol :
            min(opts.newton_tol, max(E === ComplexQD ? 1.0e-16 : 1.0e-14, 10.0 * noise_E))
        if k > 1
            Θ = nrm / prev
            # On strongly coupled rational/determinantal systems (e.g. dpp_n4, κ ~ 10^6),
            # a tiny predictor error aligned with v_max (it1 ~ 1e-10) can excite v_min at
            # k=2 (it2 ~ 1e-9, Θ ~ 8) before crushing quadratically at k=3,4 (1e-13 -> 1e-21).
            # Grant a single grace iteration at k=2 when already within 1e-5 (or 1e-4 with
            # Θ < 3); k≥3 still enforces strict contraction Θ < max_contraction.
            allow_grace = (
                k == 2 && k < max_it &&
                    (nrm ≤ 1.0e-5 || (max(nrm, prev) ≤ 1.0e-4 && Θ < 3.0))
            )
            (nrm > noise_E && !(Θ < opts.max_contraction) && !allow_grace) && return (false, nrm, Θ, k)
        end
        if nrm ≤ tol_ext
            if k == 1 && nrm > noise_E
                # Verify we actually contracted inside the local quadratic basin using one
                # cheap simplified Newton solve (no Jacobian/LU); never mutates B.x̂ when
                # already contracting so well-conditioned DD/QD trajectories stay unchanged.
                homotopy_eval!(B.u, H, T.seg, B.x̂, r′, B; reuse_at = true)
                LinearAlgebra.ldiv!(B.Δx, B.LU, B.u)
                st.solves += 1
                @inbounds for i in eachindex(T.Δx)
                    T.Δx[i] = ComplexF64(B.Δx[i])
                end
                if all(isfinite, T.Δx)
                    nrm_s = weighted_norm(T.Δx, T.w)
                    if nrm_s ≤ max(EXT_SIMP_CONTRACTION * nrm, noise_E)
                        if LA.overdet_consistent_step(B.U, B.u, B.LU, T.w, nrm_s, tol_ext)
                            @inbounds for i in eachindex(T.x̂)
                                T.x̂[i] = ComplexF64(B.x̂[i])
                            end
                            return (true, nrm_s, nrm_s ≤ noise_E ? NaN : nrm_s / nrm, k)
                        end
                        return (false, nrm_s, Θ, k)
                    end
                end
                prev = nrm
                continue
            end
            if k == 1 || nrm ≤ noise_E || Θ ≤ EXT_SIMP_CONTRACTION || k == max_it
                det_hard && return (false, nrm, Θ, k)
                if !LA.overdet_consistent_step(B.U, B.u, B.LU, T.w, nrm, tol_ext)
                    return (false, nrm, Θ, k)
                end
                @inbounds for i in eachindex(T.x̂)
                    T.x̂[i] = ComplexF64(B.x̂[i])
                end
                return (true, nrm, Θ, k)
            end
        elseif k > 1 && Θ / (1 - Θ) * nrm ≤ tol_ext &&
                (Θ ≤ EXT_SIMP_CONTRACTION || k == max_it)
            det_hard && return (false, nrm, Θ, k)
            if !LA.overdet_consistent_step(B.U, B.u, B.LU, T.w, nrm, tol_ext)
                return (false, nrm, Θ, k)
            end
            @inbounds for i in eachindex(T.x̂)
                T.x̂[i] = ComplexF64(B.x̂[i])
            end
            return (true, nrm, Θ, k)
        elseif k == max_it && (
                nrm ≤ opts.newton_tol ||
                    (k > 1 && Θ / (1 - Θ) * nrm ≤ opts.newton_tol)
            )
            det_hard && return (false, nrm, Θ, k)
            if !LA.overdet_consistent_step(B.U, B.u, B.LU, T.w, nrm, opts.newton_tol)
                return (false, nrm, Θ, k)
            end
            @inbounds for i in eachindex(T.x̂)
                T.x̂[i] = ComplexF64(B.x̂[i])
            end
            return (true, nrm, Θ, k)
        end
        prev = nrm
    end
    return (false, nrm, Θ, max_it)
end

# Polish of a converged point T.x̂ on an ill-conditioned Float64 path (see TrackerOptions
# polish_cond); `nrm` is the converged update. Never rejects.
function polish!(T::Tracker, r′, nrm, st::TrackState; reuse_at::Bool = true)
    opts = T.options
    (opts.polish_cond < Inf && (κ̂ = cond_lower_bound(T, nrm)) > opts.polish_cond) || return
    κ̂ > POLISH_DD_FACTOR * opts.polish_cond && opts.residual === :adaptive &&
        T.rung[] == F64 && (T.rung[] = F64_DD_RESIDUAL)
    last = nrm
    for k in 1:POLISH_UPDATES
        newton_update!(T, T.x̂, r′, st; reuse_at = k > 1 || reuse_at) || break
        pn = weighted_norm(T.Δx, T.w)
        pn > last && break
        T.x̂ .-= T.Δx
        (pn ≤ opts.polish_tol || pn ≥ POLISH_CONTRACTION * last) && break
        last = pn
    end
    return
end

# Native DD/QD polish when either `opts.polish_cond < Inf && κ̂ > opts.polish_cond && κ̂*nrm > 1e-3`
# OR the accepted well-conditioned step has stale-Jacobian curvature (`Θ > 0.05` above `noise_E`),
# keeping Taylor coefficients x₁, x₂, x₃ and τ accurate near tight rational/branch-point pinches.
# Never rejects.
function polish_extended!(
        T::Tracker, B::Extended{E}, r′, nrm::Float64, κ̂::Float64,
        Θ::Float64, st::TrackState
    ) where {E}
    opts = T.options
    in_eg = opts.mode !== :main
    cond_trigger = opts.polish_cond < Inf && κ̂ > opts.polish_cond && κ̂ * nrm > 1.0e-3
    eval_floor = E === ComplexDF64 ? 1.0e-18 : 1.0e-44
    cond_eps = E === ComplexDF64 ? 1.0e-26 : 1.0e-54
    noise_E = max(eval_floor, cond_eps * extended_cond_lower_bound(B, T.w, nrm))
    curv_trigger = !in_eg && nrm > max(1.0e-12, 10.0 * noise_E)
    (cond_trigger || curv_trigger) || return
    floor_E = E === ComplexDF64 ? 1.0e-30 : 1.0e-60
    cond_target = (in_eg && E === ComplexDF64) ? 1.0e-6 : (E === ComplexQD ? 1.0e-12 : 1.0e-10)
    ptol = cond_trigger ? min(opts.polish_tol, max(floor_E, cond_target / max(κ̂, 1.0))) :
        max(E === ComplexDF64 ? 1.0e-14 : 1.0e-24, 10.0 * noise_E)
    nrm ≤ ptol && return
    max_it = cond_trigger ? (E === ComplexQD ? 6 : POLISH_UPDATES) : 2
    last = nrm
    allow_chord = size(T.U, 2) >= CHORD_CORRECT_MIN_N
    for k in 1:max_it
        # Iteration 1 refreshes B.LU at the converged point (keeps Taylor LU fresh near singularities);
        # subsequent iterations reuse B.LU via chord Newton, falling back if contraction slows.
        used_chord = false
        pn = NaN
        if allow_chord && k > 1 && last <= 1.0e-4
            if extended_chord_newton_update!(T, B, B.x̂, r′, st; reuse_at = true)
                pn_c = weighted_norm(T.Δx, T.w)
                if isfinite(pn_c) && pn_c < 0.05 * last
                    used_chord = true
                    pn = pn_c
                end
            end
        end
        if !used_chord
            extended_newton_update!(T, B, B.x̂, r′, st; reuse_at = true) || break
            pn = weighted_norm(T.Δx, T.w)
        end
        pn > last && break
        B.x̂ .-= B.Δx
        @inbounds for i in eachindex(T.x̂)
            T.x̂[i] = ComplexF64(B.x̂[i])
        end
        (pn ≤ ptol || pn ≥ POLISH_CONTRACTION * last) && break
        last = pn
    end
    return
end
