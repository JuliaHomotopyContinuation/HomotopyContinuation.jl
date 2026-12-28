# =========================================================================
# Nonlinear remainder W probe (first-step and event-driven triggered)
# =========================================================================

const _PROBE_DIR = let v = Vector{ComplexF64}(undef, 128)
    @inbounds for k in 1:128
        v[k] = 0.125 * cis(2.4 * k)
    end
    v
end
@inline _probe_dir(i) = i <= 128 ? _PROBE_DIR[i] : 0.125 * cis(2.4 * i)
@inline _has_probe(st) = st.history !== nothing && !isempty(st.history.signature)

function _freeze_probe!(st, w)
    p = _regular_history!(st)
    p.fixed === nothing && (p.fixed = _FixedProbe(Float64[], ComplexF64[]))
    f = p.fixed::_FixedProbe
    copyto!(resize!(f.scale, length(w)), w)
    resize!(f.trial, length(w))
    return nothing
end

@inline function _fixed_probe(st)
    p = st.history
    return p === nothing || p.fixed === nothing || isempty(p.fixed.scale) ? nothing : p.fixed
end

@inline function _probe_scale(st, w)
    f = _fixed_probe(st)
    return f === nothing ? w : f.scale
end

function _commit_probe!(st, rules::RegularPathOptions = _REGULAR_OFF)
    p = st.history
    p === nothing && return
    f = _fixed_probe(st)
    if f !== nothing && (!rules.triggered_probe || p.probe_armed || p.probe_pending_arm)
        p.signature, f.trial = f.trial, p.signature
    end
    if rules.triggered_probe
        cool = length(st.x) <= 4 ? 2 : 1
        if p.probe_pending_arm
            p.probe_armed = true
            p.probe_cool = cool
            p.probe_pending_arm = false
            p.probe_keep_armed = false
        elseif p.probe_armed
            if p.probe_keep_armed
                p.probe_cool = cool
                p.probe_keep_armed = false
            else
                p.probe_cool -= 1
                if p.probe_cool <= 0
                    p.probe_armed = false
                end
            end
        end
    end
    return nothing
end

function _probe_test!(st, w, is_init, getz)
    f = _fixed_probe(st)
    w = _probe_scale(st, w)
    is_init || _has_probe(st) || return false
    p = _regular_history!(st)
    a = p.signature
    is_init && resize!(a, length(w))
    length(a) == length(w) || throw(DimensionMismatch("invalid branch probe"))
    cross = aa = bb = 0.0
    reversed = false
    reversed_strong = false
    @inbounds for i in eachindex(w)
        v = _probe_dir(i)
        b = getz(i) / w[i] - v
        if is_init
            a[i] = b
        else
            f === nothing || (f.trial[i] = b)
            dot = real(conj(a[i]) * b)
            u, z = abs2(a[i]), abs2(b)
            cross += dot
            aa += u
            bb += z
            if dot < 0 && min(u, z) > abs2(v)
                reversed = true
                # Require genuine curvature blow-up (|W_i| > 1, 8x larger than |v_i|) and
                # near-exact sign flip (>139°) on mid-path steps so benign O(1) cross-terms
                # on n=24..48+ systems do not cause false rejections.
                reversed_strong |= min(u, z) > 1.0 && dot * dot > 0.5625 * u * z
            end
        end
    end
    !is_init && isfinite(cross) && 1.0e-24 < aa < Inf && 1.0e-24 < bb < Inf || return false
    if st.accepted == 0
        return cross < 0 || reversed
    end
    return cross < -0.5 * sqrt(aa) * sqrt(bb) || reversed_strong
end

# Store a fresh trial signature without testing (used when arming W on a newly dangerous step).
function _probe_arm_store!(st, w, getz)
    f = _fixed_probe(st)
    if f === nothing
        _freeze_probe!(st, w)
        f = _fixed_probe(st)
    end
    ws = f.scale
    @inbounds for i in eachindex(ws)
        f.trial[i] = getz(i) / ws[i] - _probe_dir(i)
    end
    p = _regular_history!(st)
    resize!(p.signature, length(ws))
    p.probe_pending_arm = true
    return false
end

# Only the storage layout differs. Specialize the reader so each path uses
# the same test and an inlined, allocation-free access to its update.
@inline function _probe_test_batch!(
        st, w, is_init::Bool, u::AbstractMatrix{Float64},
        d::AbstractMatrix{Float64}, lane::Int, nw::Int, arm_only::Bool = false
    )
    getz(i) = @inbounds ComplexF64(u[lane, i] - d[lane, i], u[lane + nw, i] - d[lane + nw, i])
    return arm_only ? _probe_arm_store!(st, w, getz) : _probe_test!(st, w, is_init, getz)
end

@inline function _probe_test_scalar_lane!(
        st, w, u::Vector{ComplexF64},
        d::AbstractMatrix{Float64}, lane::Int, nw::Int, arm_only::Bool = false
    )
    getz(i) = @inbounds u[i] - ComplexF64(d[lane, i], d[lane + nw, i])
    return arm_only ? _probe_arm_store!(st, w, getz) : _probe_test!(st, w, false, getz)
end

@inline function _probe_action(rules, st, danger)
    _check_probe(rules, st) && _has_probe(st) && return :check
    return rules.triggered_probe && danger ? :arm : :skip
end

@inline function _probe_factor!(rules, st, danger, hit)
    hit && return 0.5
    if rules.triggered_probe && danger && st.accepted == 0 &&
            st.history !== nothing && !st.history.probe_armed
        st.history.probe_pending_arm = true
    end
    return 1.0
end

@noinline function _remember_probe!(T, st)
    p = _regular_history!(st)
    d = p.update
    resize!(d, length(T.w))
    copyto!(d, T.Δx)
    T.rung[] <= F64_DD_RESIDUAL && copyto!(T.ẋ, T.x̂)
    return nothing
end

@noinline function _scalar_probe!(T, st, is_init::Bool, arm_only::Bool = false)
    is_init || arm_only || _has_probe(st) || return false
    p_hist = _regular_history!(st)
    d = is_init ? T.Δx : p_hist.update
    length(d) == length(T.w) || return false
    F, p = _probe_inputs(T.homotopy, T.seg)
    if T.rung[] > F64_DD_RESIDUAL
        B = T.rung[] == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
        return _extended_probe!(T, st, is_init, F, B, d, arm_only)
    end
    arm_only && _fixed_probe(st) === nothing && _freeze_probe!(st, T.w)
    scale = _probe_scale(st, T.w)
    @inbounds for i in eachindex(T.w)
        y = is_init ? st.x[i] : T.ẋ[i]
        T.ẋ[i] = y + scale[i] * _probe_dir(i)
    end
    # Evaluate into a dedicated scratch buffer and preserve QR orth_res[] so
    # downstream `cond_lower_bound`, `polish!`, and `_overdet_consistent_step`
    # still see the true Newton residual `T.u`.
    u_probe = p_hist.u_probe
    length(u_probe) == length(T.u) || resize!(u_probe, length(T.u))
    ModelKit.evaluate!(u_probe, F, T.ẋ, p)
    if T.LU isa SolverLU && T.LU.tag == LU_QR
        Fqr = T.LU.qr::SplitQR
        saved_ores = Fqr.orth_res[]
        LinearAlgebra.ldiv!(T.ẋ, T.LU, u_probe)
        Fqr.orth_res[] = saved_ores
    else
        LinearAlgebra.ldiv!(T.ẋ, T.LU, u_probe)
    end
    st.solves += 1
    if arm_only
        return _probe_arm_store!(st, T.w, i -> T.ẋ[i] - d[i])
    end
    return _probe_test!(st, T.w, is_init, i -> T.ẋ[i] - d[i])
end

@noinline function _extended_probe!(T, st, is_init::Bool, F, B, d, arm_only::Bool = false)
    z = similar(B.x)
    u_ext = similar(B.u)
    arm_only && _fixed_probe(st) === nothing && _freeze_probe!(st, T.w)
    scale = _probe_scale(st, T.w)
    @inbounds for i in eachindex(T.w)
        y = is_init ? B.x[i] : B.x̂[i] + d[i]
        z[i] = y + scale[i] * _probe_dir(i)
    end
    ModelKit.evaluate!(u_ext, F, z, B.p)
    if B.LU.is_qr
        Fqr = B.LU.qr
        saved_ores = Fqr.orth_res[]
        LinearAlgebra.ldiv!(z, B.LU, u_ext)
        Fqr.orth_res[] = saved_ores
    else
        LinearAlgebra.ldiv!(z, B.LU, u_ext)
    end
    st.solves += 1
    if arm_only
        return _probe_arm_store!(st, T.w, i -> ComplexF64(z[i]) - d[i])
    end
    return _probe_test!(st, T.w, is_init, i -> ComplexF64(z[i]) - d[i])
end
