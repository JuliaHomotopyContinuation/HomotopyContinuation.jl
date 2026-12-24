# Scale-safe Rational Denominator Collapse detector (never gated by `|x_j| ≤ 1e4 σ_j`).
#
# Uses cached `SystemGeometry` + task-private `DenomEvalState` (1st-order `TaylorTape` for
# `(D_k(x; p(c)), d/dc D_k(x(c); p(c)))`) anchored by both local 5% perturbation scale
# `D_{k,ref}^{pert}(x)` and deterministic two-point `σ`-scale `D_{k,ref}^{σ}`:
#
#   - On live homotopy samples (`dx_dc !== nothing && c > 0.0`):
#       |D_k(x)| < thresh * min(D_{k,ref}^{pert}(x), D_{k,ref}^{σ})
#       AND  v(D_k) = Re(c * Ḋ_k / D_k) > +0.15
#     (or immediate collapse |D_k(x)| < 1e-10 * D_{ref,k} / non-finite D_k).
#   - At static target points (`c == 0.0` or `dx_dc === nothing`):
#       |D_k(x; q)| < min(thresh, 1e-7) * min(D_{k,ref}^{pert}(x), D_{k,ref}^{σ})
#     (or non-finite D_k).
#
# Falls back to a compact local `‖F‖/‖J‖` blowup check only for opaque non-polynomial
# evaluators lacking AST denominators (`E.denom_state === nothing`).
@inline function _denom_ref_scale(ds, i::Int)
    p1, p2 = abs(ds.d_pert1[i]), abs(ds.d_pert2[i])
    aref_p = max(isfinite(p1) ? p1 : 0.0, isfinite(p2) ? p2 : 0.0)
    aref_b = ds.d_ref_sigma[i]
    return aref_b > 0.0 ? min(aref_p, aref_b) : aref_p
end

@inline function _scaled_jac_max(J::Matrix{ComplexF64}, x::Vector{ComplexF64}, σ::Vector{Float64})
    fj = 0.0
    @inbounds for j in axes(J, 2)
        sj = max(abs(x[j]), σ[j], floatmin())
        for i in axes(J, 1)
            a = abs(J[i, j]) * sj
            a > fj && (fj = a)
        end
    end
    return fj
end

function is_rational_denom_collapse(
        E::Endgame, x::AbstractVector;
        dx_dc::Union{Nothing, AbstractVector} = nothing,
        c::Float64 = 0.0,
        thresh::Float64 = 1.0e-4,
        val_min::Float64 = 0.15
    )
    ds = E.denom_state
    if ds !== nothing
        n = length(x)
        d = E.coord_scale
        phase = E.phase
        @inbounds for j in 1:n
            xj = ComplexF64(x[j])
            sj = max(abs(xj), E.σ[j], floatmin())
            dj = d === nothing ? 1.0 : d[j]
            ds.xv[j] = dj * xj
            ds.xref1[j] = dj * (xj + 0.05 * sj * phase[j])
            ds.xref2[j] = dj * (xj - 0.05 * sj * phase[j])
        end
        has_vel = dx_dc !== nothing && c > 0.0 && isfinite(c)
        np = length(ds.p_buf)
        if has_vel
            X = ds.tx2.data
            @inbounds for j in 1:n
                dj = d === nothing ? 1.0 : d[j]
                X[1, j] = ds.xv[j]
                X[2, j] = dj * ComplexF64(dx_dc[j])
            end
            p_arg = if np > 0
                homotopy_params_and_deriv!(ds.p_buf, ds.dp_buf, E.homotopy, c)
                P = ds.tp2.data
                @inbounds for i in 1:np
                    P[1, i] = ds.p_buf[i]
                    P[2, i] = ds.dp_buf[i]
                end
                ds.tp2
            else
                nothing
            end
            ModelKit.execute_taylor!(
                ds.dtay, Val(1), ds.taylor, ds.tx2, nothing, p_arg;
                incremental = false, assign_highest_order_only = false
            )
            p_pert = np > 0 ? ds.p_buf : nothing
            ModelKit.execute!(ds.d_pert1, ds.eval, ds.xref1, p_pert)
            ModelKit.execute!(ds.d_pert2, ds.eval, ds.xref2, p_pert)
            D = ds.dtay.data
            @inbounds for i in eachindex(ds.d_ref_sigma)
                dval = D[1, i]
                a0 = abs(dval)
                isfinite(a0) || continue
                aref = _denom_ref_scale(ds, i)
                aref > 0.0 || continue
                a0 < 1.0e-10 * aref && return true
                if a0 < thresh * aref
                    ddot = D[2, i]
                    if isfinite(ddot) && a0 > 0.0
                        v_k = real((c * ddot) / dval)
                        isfinite(v_k) && v_k > val_min && return true
                    end
                end
            end
            return false
        else
            _, q = target_system_and_params(E.homotopy)
            ModelKit.execute!(ds.d0, ds.eval, ds.xv, q)
            ModelKit.execute!(ds.d_pert1, ds.eval, ds.xref1, q)
            ModelKit.execute!(ds.d_pert2, ds.eval, ds.xref2, q)
            t_stat = min(thresh, 1.0e-7)
            @inbounds for i in eachindex(ds.d_ref_sigma)
                a0 = abs(ds.d0[i])
                isfinite(a0) || continue
                aref = _denom_ref_scale(ds, i)
                aref > 0.0 && a0 < t_stat * aref && return true
            end
            return false
        end
    end
    # Fallback for opaque non-polynomial evaluators with no explicit AST denominators
    E.poly_sys === nothing || return false
    return _opaque_pole_check(E, x)
end

function _opaque_pole_check(E::Endgame, x::AbstractVector)
    F_t, q_t = target_system_and_params(E.homotopy)
    T = E.tracker
    u, J = T.u, E.Jbuf
    xv = x isa Vector{ComplexF64} ? x : ComplexF64.(x)
    ModelKit.evaluate_and_jacobian!(u, J, F_t, xv, q_t)
    fu = maximum(abs, u; init = 0.0)
    fj = _scaled_jac_max(J, xv, E.σ)
    if isfinite(fu) && isfinite(fj) && fu ≤ 1.0e-3 && fj ≤ 1.0e10
        return false
    end
    y2 = E.y2buf
    phase = E.phase
    @inbounds for j in eachindex(xv)
        sj = max(abs(xv[j]), E.σ[j], floatmin())
        y2[j] = xv[j] + 1.0e-2 * sj * phase[j]
    end
    ModelKit.evaluate_and_jacobian!(E.ubuf, T.U, F_t, y2, q_t)
    (all(isfinite, E.ubuf) && all(isfinite, T.U)) || return false
    (!isfinite(fu) || !isfinite(fj)) && return true
    fu_ref = maximum(abs, E.ubuf; init = 0.0)
    fj_ref = _scaled_jac_max(T.U, y2, E.σ)
    return (
        fu > 1.0e3 * max(fu_ref, floatmin()) &&
            fj > max(1.0e6 * max(fj_ref, floatmin()), 1.0e4 * fu)
    ) ||
        (
        fu > 0.1 * max(fu_ref, floatmin()) &&
            fj > 1.0e8 * max(fj_ref, floatmin())
    )
end

# Compatibility alias for tests
_is_rational_pole_local(E::Endgame, x::AbstractVector) =
    is_rational_denom_collapse(E, x; thresh = 1.0e-7)
