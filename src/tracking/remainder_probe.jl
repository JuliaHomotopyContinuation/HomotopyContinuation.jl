# =========================================================================
# Step-1 nonlinear remainder W probe: W(x) = J(x)^{-1} F(x + v) - v
# Detects branch exchanges on step 1 (accepted == 0) before determinant
# slope history exists, including even-multiplicity and time-factored folds.
# =========================================================================

const _PROBE_DIR = ComplexF64[0.125 * cis(2.4 * k) for k in 1:128]
@inline _probe_dir(i) = i <= 128 ? _PROBE_DIR[i] : 0.125 * cis(2.4 * i)
@inline _has_probe(st) = st.history !== nothing && !isempty(st.history.signature)

function _probe_test!(st, w, is_init::Bool, getz)
    is_init || _has_probe(st) || return false
    p = _regular_history!(st)
    a = p.signature
    is_init && resize!(a, length(w))
    length(a) == length(w) || throw(DimensionMismatch("invalid branch probe"))
    cross = aa = bb = 0.0
    reversed = false
    @inbounds for i in eachindex(w)
        v = _probe_dir(i)
        b = getz(i) / w[i] - v
        if is_init
            a[i] = b
        else
            dot = real(conj(a[i]) * b)
            u, z = abs2(a[i]), abs2(b)
            cross += dot
            aa += u
            bb += z
            reversed |= (dot < 0 && min(u, z) > abs2(v))
        end
    end
    !is_init && isfinite(cross) && 1e-24 < aa < Inf && 1e-24 < bb < Inf || return false
    cross < 0 || reversed
end

@inline function _probe_test_batch!(st, w, is_init::Bool, u::AbstractMatrix{Float64},
        d::AbstractMatrix{Float64}, lane::Int, nw::Int)
    getz(i) = @inbounds ComplexF64(u[lane, i] - d[lane, i], u[lane + nw, i] - d[lane + nw, i])
    _probe_test!(st, w, is_init, getz)
end

@noinline function _remember_probe!(T, st)
    p = _regular_history!(st)
    d = p.update
    resize!(d, length(T.w))
    copyto!(d, T.Δx)
    T.rung[] <= F64_DD_RESIDUAL && copyto!(T.ẋ, T.x̂)
    nothing
end

@noinline function _scalar_probe!(T, st, is_init::Bool)
    is_init || _has_probe(st) || return false
    p_hist = _regular_history!(st)
    d = is_init ? T.Δx : p_hist.update
    length(d) == length(T.w) || return false
    F, p = _probe_inputs(T.homotopy, T.seg)
    if T.rung[] > F64_DD_RESIDUAL
        B = T.rung[] == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
        return _extended_probe!(T, st, is_init, F, B, d)
    end
    scale = T.w
    @inbounds for i in eachindex(scale)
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
    _probe_test!(st, scale, is_init, i -> T.ẋ[i] - d[i])
end

@noinline function _extended_probe!(T, st, is_init::Bool, F, B, d)
    z = similar(B.x)
    u_ext = similar(B.u)
    scale = T.w
    @inbounds for i in eachindex(scale)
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
    _probe_test!(st, scale, is_init, i -> ComplexF64(z[i]) - d[i])
end
