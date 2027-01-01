@inline function _equilibrated_row_max_and_norm(
        U::AbstractMatrix, w::Vector{Float64},
        compute_anorm::Bool
    )
    m, n = size(U)
    rmax = zeros(Float64, m)
    # Column-major sweep with IEEE `max` so NaN entries propagate instead of being dropped.
    @inbounds for j in 1:n
        wj = w[j]
        for i in 1:m
            a = abs(ComplexF64(U[i, j])) * wj
            rmax[i] = max(rmax[i], a)
        end
    end
    @inbounds for i in 1:m
        rm = rmax[i]
        if !isfinite(rm) || (m == n && rm == 0.0)
            return (rmax, Inf)
        end
        rm == 0.0 && (rmax[i] = 1.0)
    end
    compute_anorm || return (rmax, 1.0)
    anorm = 0.0
    @inbounds for j in 1:n
        col = 0.0
        wj = w[j]
        for i in 1:m
            col += (abs(ComplexF64(U[i, j])) * wj) / rmax[i]
        end
        anorm = max(anorm, col)
    end
    return (anorm == 0.0 || !isfinite(anorm)) ? (rmax, Inf) : (rmax, anorm)
end

# Row- and column-equilibrated 1-norm condition estimate of J_eq = D_r⁻¹ U D_c
# (D_c = diag(w), D_r = diag(row_max(|U| w))), reusing an already-factored LU.
# Invariant under row and column scaling; returns Inf if singular or nonfinite.
function equilibrated_condest_f64(T::Tracker)
    F, U, w = T.LU, T.U, T.w
    LinearAlgebra.issuccess(F) || return Inf
    m, n = size(U)
    n == 0 && return 1.0
    rmax, anorm = _equilibrated_row_max_and_norm(U, w, m == n)
    isfinite(anorm) || return Inf
    # For rectangular m > n, pseudoinverses do not commute with left diagonal row scaling
    # (`(D_r⁻¹ U)⁺ ≠ U⁺ D_r`), so evaluate the exact 2-norm condition of `D_r⁻¹ U D_c`.
    if m > n
        J_eq = Matrix{ComplexF64}(undef, m, n)
        @inbounds for j in 1:n
            wj = w[j]
            for i in 1:m
                J_eq[i, j] = (U[i, j] * wj) / rmax[i]
            end
        end
        return LA.cond2(J_eq)
    end
    v = Vector{ComplexF64}(undef, n)
    ξ = Vector{ComplexF64}(undef, n)
    y = Vector{ComplexF64}(undef, m)
    @inbounds for i in 1:m
        y[i] = ComplexF64(rmax[i] / m)
    end
    LinearAlgebra.ldiv!(v, F, y)
    @inbounds for j in 1:n
        v[j] /= w[j]
    end
    all(isfinite, v) || return Inf
    est = sum(abs, v)
    m == 1 && return anorm * est
    for _ in 1:4
        @inbounds for j in 1:n
            a = abs(v[j])
            ξ[j] = (a > 0 ? v[j] / a : one(ComplexF64)) / w[j]
        end
        ldiv_adjoint!(y, F, ξ)
        all(isfinite, y) || return Inf
        imax = 1
        zmax = abs(y[1]) * rmax[1]
        @inbounds for i in 2:m
            zi = abs(y[i]) * rmax[i]
            zi > zmax && ((zmax, imax) = (zi, i))
        end
        fill!(y, zero(ComplexF64))
        y[imax] = ComplexF64(rmax[imax])
        LinearAlgebra.ldiv!(v, F, y)
        @inbounds for j in 1:n
            v[j] /= w[j]
        end
        all(isfinite, v) || return Inf
        est_new = sum(abs, v)
        est_new ≤ est && break
        est = est_new
    end
    return anorm * est
end

function _dd_condest_probes(
        F_solve, rmax::Union{Nothing, Vector{Float64}},
        w::Union{Nothing, Vector{Float64}}, m::Int, n::Int
    )
    y = Vector{ComplexDF64}(undef, m)
    z = Vector{ComplexDF64}(undef, n)
    est = 0.0
    for mode in 1:2
        @inbounds for i in 1:m
            ph = mode == 1 ? ComplexF64(1 / m) : cis(2π * i / 7) / m
            y[i] = ComplexDF64(rmax === nothing ? ph : rmax[i] * ph)
        end
        LinearAlgebra.ldiv!(z, F_solve, y)
        s = 0.0
        @inbounds for j in 1:n
            zj = w === nothing ? abs(ComplexF64(z[j])) : abs(ComplexF64(z[j])) / w[j]
            isfinite(zj) || return Inf
            s += zj
        end
        s > est && (est = s)
    end
    return est
end

function equilibrated_condest_dd(D::Extended{ComplexDF64}, w::Vector{Float64})
    F, U = D.LU, D.U
    LinearAlgebra.issuccess(F) || return Inf
    m, n = size(U)
    n == 0 && return 1.0
    rmax, anorm = _equilibrated_row_max_and_norm(U, w, true)
    isfinite(anorm) || return Inf
    if m > n
        # Rectangular DD pseudoinverse: factor the column+row equilibrated matrix directly
        # without re-equilibrating rows inside SplitDDQR.
        J_eq_dd = Matrix{ComplexDF64}(undef, m, n)
        @inbounds for j in 1:n
            wj = Float64x2(w[j])
            for i in 1:m
                J_eq_dd[i, j] = U[i, j] * (wj * inv(Float64x2(rmax[i])))
            end
        end
        qr_eq = SplitDDQR(m, n; equilibrate = false)
        factorize!(qr_eq, J_eq_dd)
        LinearAlgebra.issuccess(qr_eq) || return Inf
        return anorm * _dd_condest_probes(qr_eq, nothing, nothing, m, n)
    end
    return anorm * _dd_condest_probes(F, rmax, w, m, n)
end

# Rule A check (strictly cold stall path — zero hot-path overhead):
# true when the current rung's Jacobian/LU is singular or its equilibrated condition number
# exceeds the escalation threshold (leaving a 4-5 decade hysteresis gap above DEESC_*_COND).
@noinline function _rule_a_violated(T::Tracker)
    rung = T.rung[]
    if rung == DOUBLE_DOUBLE
        D = dd_buffer(T)
        return !LinearAlgebra.issuccess(D.LU) ||
            equilibrated_condest_dd(D, T.w) > COND_ESCALATE_QD
    elseif rung == QUAD_DOUBLE
        return false
    else
        return !LinearAlgebra.issuccess(T.LU) ||
            equilibrated_condest_f64(T) > COND_ESCALATE_DD
    end
end

@inline function _finish_deescalate!(
        T::Tracker, st::TrackState, ok::Bool,
        old_rung::Int, hi_tx::AbstractMatrix, old_τ::Float64
    )
    if ok
        st.last_deesc = st.accepted
        st.clean_steps = 0
        old_rung == QUAD_DOUBLE && (st.mixed_predictor = false)
        return true
    end
    T.rung[] = old_rung
    @inbounds for idx in eachindex(T.tx.data)
        T.tx.data[idx] = ComplexF64(hi_tx[idx])
    end
    T.τ[] = old_τ
    st.deesc_threshold = min(st.deesc_threshold * 2, DEESC_MAX)
    st.clean_steps = 0
    return false
end

# Attempt to step down one precision rung after sustained clean steps on DD or QD.
# Probes factorization + residual + equilibrated condition number + Taylor coefficients at
# the lower rung before committing; on failure, restores T.tx and T.τ[] losslessly from the
# higher rung's intact buffer and doubles st.deesc_threshold to prevent oscillation.
@noinline function _qd_try_deescalate!(T::Tracker, Q::Extended, at, st::TrackState, old_τ::Float64)
    opts = T.options
    D = dd_buffer(T)
    @inbounds for i in eachindex(D.x)
        D.x[i] = ComplexDF64(Q.x[i])
    end
    T.rung[] = DOUBLE_DOUBLE
    ok = extended_newton_update!(T, D, D.x, at, st)
    if ok
        a = weighted_norm(T.Δx, T.w)
        ok = a ≤ min(opts.newton_tol, DEESC_QD_TOL) &&
            equilibrated_condest_dd(D, T.w) < DEESC_QD_COND &&
            extended_taylor_coefficients!(T, D, D.x, at, st)
        if ok && opts.trust_region
            new_τ = pole_distance(T)
            ok = isfinite(new_τ) && new_τ ≥ 0.25 * old_τ
            ok && (T.τ[] = new_τ)
        end
    end
    return _finish_deescalate!(T, st, ok, QUAD_DOUBLE, Q.tx.data, old_τ)
end

function try_deescalate!(T::Tracker, at, st::TrackState)
    opts = T.options
    old_rung = T.rung[]
    old_τ = T.τ[]
    old_rung == QUAD_DOUBLE &&
        return @cold _qd_try_deescalate!(T, qd_buffer(T), at, st, old_τ)::Bool
    old_rung == DOUBLE_DOUBLE || return false
    D = dd_buffer(T)
    T.rung[] = opts.residual === :float64 ? F64 : F64_DD_RESIDUAL
    ok = newton_update!(T, st.x, at, st)
    if ok
        a = weighted_norm(T.Δx, T.w)
        ok = a ≤ opts.newton_tol && equilibrated_condest_f64(T) < DEESC_DD_COND &&
            taylor_coefficients!(T, st.x, at, st)
        if ok && opts.trust_region && (!isfinite(T.τ[]) || T.τ[] < 0.25 * old_τ)
            ok = false
        end
        ok && _det_reanchor!(st, T.LU, 1)
    end
    return _finish_deescalate!(T, st, ok, DOUBLE_DOUBLE, D.tx.data, old_τ)
end

# Newton refinement of the endpoint x at t = 1 (final_newton updates, double-double
# residual with residual = :adaptive; native DD/QD state when already escalated):
# (status, accuracy). An update above newton_tol is not applied (and ends the refinement)
# if Newton had already converged or if it grew by more than FINAL_DIVERGENCE: at a
# singular target Newton converges and then leaves (#502); near a singular zero updates
# are not monotone but recover (#574). When still strictly contracting above FINAL_TARGET
# after final_newton updates (e.g. tight regular clusters), refinement continues up to
# FINAL_TAIL_MAX iterations.
const FINAL_DIVERGENCE = 1.0e3
const FINAL_TAIL_MAX = 24
const FINAL_TARGET = 1.0e-13
const FINAL_TAIL_CONTRACTION = 0.8

@inline function _refine_endpoint_core!(
        T::Tracker, B::Union{Nothing, Extended}, x,
        st::TrackState, target::Float64, max_iters::Int,
        pre_lu = T.LU,
        has_pre_lu::Bool = false,
        init_accuracy::Float64 = NaN
    )
    if max_iters == 0
        return all(isfinite, x) ? (:success, weighted_norm(T.Δx, T.w)) : (:terminated_nonfinite, NaN)
    end
    opts = T.options
    accuracy = NaN
    prev_a = NaN
    have_pre_lu = B === nothing && has_pre_lu && isfinite(init_accuracy) && init_accuracy <= 1.0e-4
    active_lu = have_pre_lu ? pre_lu : T.LU
    allow_chord = have_pre_lu || size(T.U, 2) >= CHORD_CORRECT_MIN_N
    # Keep the Float64 residual from the same evaluation as the final
    # Jacobian. The DD residual goes to T.u. The Taylor scratch vector
    # is free after the last step and has the right size on square systems.
    float_residual = B === nothing && T.rung[] == F64_DD_RESIDUAL &&
        length(T.u) == length(T.ẋ) ? T.ẋ : T.u
    unchanged = false
    for k in 1:max_iters
        if k > opts.final_newton
            (
                accuracy > target && isfinite(prev_a) &&
                    accuracy < FINAL_TAIL_CONTRACTION * prev_a
            ) || break
        end
        used_chord = false
        ok_c = false
        a = NaN
        try_pre_chord = (k == 1 && have_pre_lu)
        if try_pre_chord || (allow_chord && k > 1 && isfinite(accuracy) && accuracy <= 1.0e-4)
            ok_c = B === nothing ? chord_newton_update!(
                    T, x, PathTime(0.0), st; reuse_at = k > 1,
                    have_dd_residual = unchanged, lu = active_lu
                ) :
                extended_chord_newton_update!(T, B, B.x, PathTime(0.0), st; reuse_at = true)
            if ok_c
                a_c = weighted_norm(T.Δx, T.w)
                ref_a = try_pre_chord ? init_accuracy : accuracy
                if isfinite(a_c) && (a_c < 0.05 * ref_a || a_c <= target)
                    used_chord = true
                    a = a_c
                end
            end
        end
        if !used_chord
            ok = B === nothing ? newton_update!(
                    T, x, PathTime(0.0), st; reuse_at = k > 1,
                    have_dd_residual = ok_c || unchanged, float_residual
                ) :
                extended_newton_update!(T, B, B.x, PathTime(0.0), st; reuse_at = k > 1)
            ok || break
            B === nothing && (active_lu = T.LU)
            a = weighted_norm(T.Δx, T.w)
        end
        # Reject an O(1) / singular explosion on k == 1 when x already converged to newton_tol
        isnan(accuracy) && a > max(1.0e-2, 1000.0 * opts.newton_tol) && break
        a > opts.newton_tol &&
            (accuracy ≤ opts.newton_tol || a > FINAL_DIVERGENCE * accuracy) && break
        if B === nothing
            # Track whether every Float64 coordinate (including the sign of zero)
            # stayed identical so a stationary endpoint exits cleanly without
            # redundant factorizations or DD residual re-evaluations.
            unchanged = true
            @inbounds for i in eachindex(x, T.Δx)
                xi = x[i]
                x[i] = xi - T.Δx[i]
                unchanged &= isequal(xi, x[i])
            end
        else
            B.x .-= B.Δx
        end
        prev_a = try_pre_chord ? init_accuracy : accuracy
        accuracy = a
        if B === nothing && (
                (unchanged && (!used_chord || a <= target)) ||
                    ((k >= 2 || try_pre_chord) && a <= 1.0e-14 && prev_a <= 1.0e-6)
            )
            break
        end
    end
    if B !== nothing
        @inbounds for i in eachindex(x)
            x[i] = ComplexF64(B.x[i])
        end
    end
    all(isfinite, x) || return (:terminated_nonfinite, accuracy)
    U_chk, u_chk, LU_chk = B === nothing ? (T.U, T.u, T.LU) : (B.U, B.u, B.LU)
    if isfinite(accuracy) && !LA.overdet_consistent_step(U_chk, u_chk, LU_chk, T.w, accuracy, opts.newton_tol; endpoint = true)
        return (:terminated_off_variety, accuracy)
    end
    return (:success, accuracy)
end

@noinline _refine_endpoint_ext!(
    T::Tracker, B::Extended, x, st::TrackState,
    target::Float64, max_iters::Int
) =
    _refine_endpoint_core!(T, B, x, st, target, max_iters)

function refine_endpoint!(
        T::Tracker, x, st::TrackState;
        pre_lu = T.LU,
        has_pre_lu::Bool = false,
        init_accuracy::Float64 = NaN
    )
    opts = T.options
    opts.residual === :adaptive && T.rung[] == F64 && (T.rung[] = F64_DD_RESIDUAL)
    rung = T.rung[]
    max_iters = opts.final_newton > 0 ? max(opts.final_newton, FINAL_TAIL_MAX) : 0
    rung == DOUBLE_DOUBLE && return _refine_endpoint_ext!(T, dd_buffer(T), x, st, 1.0e-28, max_iters)
    rung == QUAD_DOUBLE &&
        return @cold _refine_endpoint_ext!(T, qd_buffer(T), x, st, 1.0e-56, max_iters)::Tuple{Symbol, Float64}
    return _refine_endpoint_core!(T, nothing, x, st, FINAL_TARGET, max_iters, pre_lu, has_pre_lu, init_accuracy)
end

@inline function _polish_ext_point!(
        T::Tracker, B::Extended, dst::Vector, at, st::TrackState,
        max_it::Int, tol::Float64; reuse_at::Bool = false, sync_xhat::Bool = false
    )
    prev = Inf
    for _ in 1:max_it
        extended_newton_update!(T, B, dst, at, st; reuse_at) || return false
        nrm = weighted_norm(T.Δx, T.w)
        nrm > prev && break
        dst .-= B.Δx
        if sync_xhat
            @inbounds for i in eachindex(T.x̂)
                T.x̂[i] = ComplexF64(dst[i])
            end
        end
        (nrm ≤ tol || nrm ≥ 0.25 * prev) && break
        prev = nrm
    end
    return true
end

@inline function _init_ext_rung!(
        T::Tracker, B::Extended, rung::Int, x₀::AbstractVector,
        st::TrackState
    )
    T.rung[] = rung
    B.x .= x₀
    return extended_newton_update!(T, B, B.x, path_time(st), st) && taylor_coefficients!(T, B.x, path_time(st), st)
end

@noinline function _init_escalate_ext!(T::Tracker, B::Extended, st::TrackState)
    B.x .= st.x
    extended_newton_update!(T, B, B.x, path_time(st), st) || return false
    # If the Float64 start point is already inside Newton's basin, polish B.x to native
    # extended precision so initial Taylor coefficients are not contaminated by 1e-16·κ noise.
    if weighted_norm(T.Δx, T.w) ≤ T.options.newton_tol
        B.x .-= B.Δx
        if extended_newton_update!(T, B, B.x, path_time(st), st) &&
                weighted_norm(T.Δx, T.w) ≤ T.options.newton_tol
            B.x .-= B.Δx
        end
        @inbounds for i in eachindex(st.x)
            st.x[i] = ComplexF64(B.x[i])
        end
    end
    return taylor_coefficients!(T, B.x, path_time(st), st)
end

@noinline function _init_escalate!(T::Tracker, st::TrackState)
    all(isfinite, st.x) || return false
    max_level = MAX_LEVEL[T.options.max_precision]
    if precision_level(T) < 1 && max_level ≥ 1
        T.rung[] = DOUBLE_DOUBLE
        st.last_change = 0
        _init_escalate_ext!(T, dd_buffer(T), st) && return true
    end
    if precision_level(T) < 2 && max_level ≥ 2
        T.rung[] = QUAD_DOUBLE
        st.last_change = 0
        (@cold _init_escalate_ext!(T, qd_buffer(T), st)::Bool) && return true
    end
    return false
end

@noinline _init_ext_start_qd!(T::Tracker, x₀::AbstractVector, st::TrackState)::Bool =
    _init_ext_rung!(T, qd_buffer(T), QUAD_DOUBLE, x₀, st)

@noinline function _init_ext_start!(T::Tracker, x₀::AbstractVector{ComplexDF64}, st::TrackState)
    max_level = MAX_LEVEL[T.options.max_precision]
    max_level ≥ 1 && _init_ext_rung!(T, dd_buffer(T), DOUBLE_DOUBLE, x₀, st) && return true
    return max_level ≥ 2 && (@cold _init_ext_start_qd!(T, x₀, st)::Bool)
end

@noinline _init_ext_start!(T::Tracker, x₀::AbstractVector{ComplexQD}, st::TrackState) =
    @cold _init_ext_start_qd!(T, x₀, st)::Bool

@noinline _qd_tangent_j(Q::Extended, j::Int)::ComplexF64 = ComplexF64(Q.tx.data[2, j])

@inline function _tracker_tangent_j(T::Tracker, j::Int)::ComplexF64
    rung = T.rung[]
    rung == DOUBLE_DOUBLE && return ComplexF64(dd_buffer(T).tx.data[2, j])
    rung == QUAD_DOUBLE && return @cold _qd_tangent_j(qd_buffer(T), j)::ComplexF64
    return T.tx.data[2, j]
end

@inline function _is_diverging_coord(
        xj::ComplexF64, dxj::ComplexF64, r::Float64,
        σj::Float64, thresh::Float64
    )
    abs(xj) > thresh * σj || return false
    vj = real(-r * dxj / xj)
    return isfinite(vj) && vj < -0.15
end

@inline function _hit_diverging_blowup(
        T::Tracker, x::Vector{ComplexF64},
        r::Float64, σ::Vector{Float64}, thresh::Float64
    )
    @inbounds for j in eachindex(x)
        _is_diverging_coord(x[j], _tracker_tangent_j(T, j), r, σ[j], thresh) && return true
    end
    return false
end

# Out-of-line helpers for the rare QUAD_DOUBLE rung so `drive_line` stays concrete and
# avoids compiling ComplexQD kernels unless a path actually escalates to QUAD_DOUBLE.
@noinline function _qd_retry_mixed!(T::Tracker, Q::Extended, here, st::TrackState)
    Q.x̂ .= Q.x
    ok = _qd_refresh_taylor!(T, Q, here, st)
    ok && (Q.x .= Q.x̂)
    return ok
end
@noinline function _qd_mixed_taylor!(
        T::Tracker, Q::Extended, at, h::Float64, r′::Float64,
        st::TrackState
    )
    opts = T.options
    τ_prev = T.τ[]
    if extended_taylor_coefficients!(T, dd_buffer(T), Q.x̂, at, st, Q)
        τ = pole_distance(T)
        # Reject DD-cancelled Taylor predictors whose pole distance collapses sharply
        # relative to the previous valid QD τ (e.g. |x| ~ 1e7 on rational systems).
        tau_ok = !(isfinite(τ_prev) && τ_prev > 0.0 && τ < 0.25 * τ_prev)
        st.mixed_predictor = tau_ok && isfinite(τ) &&
            opts.β_τ * τ >= max(h / 2, opts.min_step, 4 * eps() * r′)
        if st.mixed_predictor
            T.τ[] = τ
        else
            st.mixed_skip = st.mixed_backoff
            st.mixed_backoff = min(st.mixed_backoff * 2, 16)
        end
    end
    return nothing
end
@noinline function _qd_full_taylor!(T::Tracker, Q::Extended, at, st::TrackState)
    return taylor_coefficients!(T, Q.x̂, at, st)
end
@noinline function _qd_refresh_taylor!(T::Tracker, Q::Extended, at, st::TrackState)
    # Polish Q.x̂ down to its local QD noise floor (up to 6 Newton steps) so Q.LU is
    # factored right at the converged root before computing Taylor coefficients X[2..4].
    _polish_ext_point!(T, Q, Q.x̂, at, st, 6, 1.0e-56; sync_xhat = true) || return false
    return taylor_coefficients!(T, Q.x̂, at, st)
end
@noinline function _qd_probe_refresh!(T::Tracker, D::Extended, at, st::TrackState)
    Q = qd_buffer(T)
    Q.x̂ .= D.x̂
    return _qd_refresh_taylor!(T, Q, at, st)
end
@noinline function _qd_accept_x!(x::Vector{ComplexF64}, Q::Extended)
    Q.x .= Q.x̂
    @inbounds for i in eachindex(x)
        x[i] = ComplexF64(Q.x[i])
    end
    return nothing
end
@noinline _qd_copy_x(Q::Extended) = copy(Q.x)
@noinline function _probe_tau_dd!(T::Tracker, x_src::Vector{ComplexF64}, at, st::TrackState)
    old_rung = T.rung[]
    τ_before = T.τ[]
    tx_saved = copy(T.tx.data)
    D = dd_buffer(T)
    D.x̂ .= x_src
    T.rung[] = DOUBLE_DOUBLE
    st_probe = TrackState(T.x̂, 0.0)
    ok_p = _polish_ext_point!(T, D, D.x̂, at, st_probe, 4, 1.0e-28)
    if ok_p && taylor_coefficients!(T, D.x̂, at, st_probe) && T.τ[] ≥ 4.0 * τ_before
        st.factorizations += st_probe.factorizations
        st.solves += st_probe.solves
        @inbounds for i in eachindex(x_src)
            x_src[i] = ComplexF64(D.x̂[i])
        end
        D.x .= D.x̂
        st.last_change = st.accepted
        st.clean_steps = 0
        st.tau_refresh_backoff = 8
        st.tau_refresh_skip = 0
        return true
    end
    T.rung[] = old_rung
    T.τ[] = τ_before
    copyto!(T.tx.data, tx_saved)
    st.tau_refresh_skip = st.tau_refresh_backoff
    st.tau_refresh_backoff = min(st.tau_refresh_backoff * 2, 64)
    return false
end
@noinline function _qd_escalate!(
        T::Tracker, Q::Extended, old_rung::Int, x::Vector{ComplexF64},
        here, st::TrackState
    )
    Q.x .= old_rung == DOUBLE_DOUBLE ? dd_buffer(T).x : x
    # Polish Q.x down to QD accuracy before computing Taylor coefficients so DD rounding
    # noise does not poison Q.tx or cause immediate step-size collapse on the first QD step.
    _polish_ext_point!(T, Q, Q.x, here, st, 4, 1.0e-56) || return false
    if extended_newton_update!(T, Q, Q.x, here, st) && taylor_coefficients!(T, Q.x, here, st)
        return true
    end
    return false
end
