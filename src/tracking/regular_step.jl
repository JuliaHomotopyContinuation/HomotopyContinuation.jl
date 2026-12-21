# Matrix-invariant regular full-segment tracker (square LU, rectangular QR, and
# SquaredSystem). Endgame sampling, custom solvers and underdetermined systems
# keep their usual predictor and corrector.
function _regular_active(H, opts, forcing, ca, cb)
    rules = _selected_regular(opts)
    # Safety-only and branch-preserving configurations remain active at every
    # β_τ ≤ 0.8 (including strict retries at 0.4/0.1 and reverse checks).
    supported_radius = if rules.preserve_branch_guard && (_use_det(rules) || _use_probe(rules))
        0.0 < opts.β_τ <= 0.8
    else
        opts.β_τ == 0.8 || (!rules.shared_predictor && 0.4 < opts.β_τ < 0.8)
    end
    rules != _REGULAR_OFF && !forcing && opts.mode === :main && ca == 1 && cb == 0 &&
        opts.trust_region && _pade_predictor(opts) && supported_radius &&
        opts.factorization === nothing && opts.polish_cond == Inf &&
        _is_param_homotopy(H) || return false
    h = unwrap_homotopy(H)
    F_raw = batch_eval_system(h.F)
    F_raw isa ModelKit.InterpretedSystem && batch_scaling(h.F) === nothing &&
        h.path in (:arc, :linear) && size(h, 1) >= size(h, 2) >= 1
end

# Minimize ||c - q*b||_w in the weighted Euclidean norm. Preserve the
# original cap for individual poles inside the forward cone, including
# small components that a norm ratio alone would miss.
# Concrete isbits 4-tuple return `(step, q, has_q, τ_fwd)` eliminates all
# Union-tuple boxing inside `@nospecializeinfer` batch and scalar drivers.
function _regular_step_fast(X, w, st, τ, rules = _REGULAR_DEFAULT)
    bb = cc = speed² = 0.0
    bc = zero(ComplexF64)
    forward² = Inf
    fwd_half² = Inf
    need_half = rules.forward_small_radius || rules.triggered_probe
    @inbounds for i in eachindex(w)
        wi = w[i]
        b, c = X[3, i] / wi, X[4, i] / wi
        # Only speeds above 1000 affect the step. At least one component
        # must then exceed 700 in magnitude. Keep the original division
        # for that case, including weights close to the Float64 limits.
        if rules.dimless_speed && _cmax(X[2, i]) > 700 * wi
            speed² = max(speed², abs2(X[2, i] / wi))
        end
        bb += abs2(b)
        cc += abs2(c)
        bc += conj(b) * c
        u, v = X[3, i], X[4, i]
        z = real(conj(u) * v)
        if z > 0
            u2, v2 = abs2(u), abs2(v)
            q2 = u2 / v2
            if rules.expand_radius && z * z > 0.64 * u2 * v2
                forward² = min(forward², q2)
            end
            if need_half && v2 > 0
                if q2 < fwd_half²
                    # Apply the pole_distance significance filter plus a scale-free coherent
                    # algebraic-pole check (x2^2 / (x1*x3) ∈ [0.5, 2], forward cone, |x3| > 1e-13*s)
                    # so sharp tiny-amplitude poles (e.g. shifted narrow turns) are never dropped
                    # at the c1 > 1e-28*s2 cliff while roundoff noise remains filtered out.
                    c1 = abs2(X[2, i])
                    s2 = max(abs2(X[1, i]), wi > 0 ? wi * wi : 0.0)
                    s2 > 0.0 || (s2 = 1.0)
                    λ2 = c1 > 1e-28 * s2 ? c1 : s2
                    if u2 > POLE_NEGLIGIBLE^2 * max(c1 * λ2, u2, v2 / λ2) ||
                            (rules.forward_small_radius && v2 > 1e-26 * s2 &&
                             u2 > 4.0 * c1 && v2 > 4.0 * u2 &&
                             real(conj(X[2, i]) * u) > 0.0 &&
                             0.25 * c1 * v2 <= u2 * u2 <= 4.0 * c1 * v2)
                        fwd_half² = q2
                    end
                end
            end
        end
    end
    τ_fwd = isfinite(fwd_half²) ? sqrt(fwd_half²) : Inf
    τ_eff = (rules.forward_small_radius && τ_fwd < τ) ? τ_fwd : τ
    base = min(st.Δt, st.β_eff * τ_eff)
    # Dimensionless speed guard: only intervene when the predicted weighted
    # linear displacement over the step is genuinely large (not merely because
    # τ and r are both small in a smooth narrow corridor).
    if rules.dimless_speed && speed² > 1e6
        spd = sqrt(speed²)
        disp = base * spd
        if disp > 1.0
            return min(base, max(0.3τ_eff, 1.0 / spd)), zero(ComplexF64), false, τ_fwd
        elseif disp > 0.5
            return base, zero(ComplexF64), false, τ_fwd
        end
    end
    (0 < bb < Inf && 0 < cc < Inf && isfinite(bc)) ||
        return base, zero(ComplexF64), false, τ_fwd
    use_q = rules.shared_predictor
    q = use_q ? bc / bb : zero(ComplexF64)
    if use_q && !isfinite(q)
        return base, zero(ComplexF64), false, τ_fwd
    end
    if rules.expand_radius
        δ = sqrt(bb / cc)
        if isfinite(δ) && δ > τ_eff > 1e-9
            radius = max(τ_eff, min(2τ_eff, 0.6δ, sqrt(forward²)))
            return min(st.Δt, st.β_eff * radius), q, use_q, τ_fwd
        end
    end
    base, q, use_q, τ_fwd
end

# Compatibility wrapper for unit tests inspecting `_regular_step`.
function _regular_step(X, w, st, τ, rules = _REGULAR_DEFAULT)
    step, q, has_q, _ = _regular_step_fast(X, w, st, τ, rules)
    step, (has_q ? q : nothing)
end

# Match the entire cubic jet, even when b and c are not collinear.
function _regular_predict!(x, X, h, q::ComplexF64, has_q::Bool)
    if !has_q || !(abs(h * q) < 0.96)
        return _predict_vec!(x, nothing, X, 3, true, h)
    end
    den = 1 - h * q
    @inbounds for i in eachindex(x)
        x[i] = X[1, i] + h * (X[2, i] + h * (X[3, i] + _pade_div(h * X[4, i], den)))
        isfinite(x[i]) || return _predict_vec!(x, nothing, X, 3, true, h)
    end
    x
end
_regular_predict!(x, X, h, q::Nothing) = _predict_vec!(x, nothing, X, 3, true, h)
_regular_predict!(x, X, h, q::ComplexF64) = _regular_predict!(x, X, h, q, true)

# The local residual budget applies only to interior points. This extends
# the existing boundary forcing rule to the last correction as well.
@inline _regular_converged(nrm, prev, θ, tol) =
    θ <= 1 / 32 && θ / (1 - θ) * nrm <= min(prev * 1e-3, sqrt(tol))

# =========================================================================
# Universal matrix-invariant complex determinant (zero-transcendental fast path)
# Represents det(J) = (pr + i*pi) * 2^e with a2 = pr^2 + pi^2 ∈ [2^-200, 2^200].
# Zero allocations, zero log/hypot/sqrt/div/atan on the hot path, supports EVERY LU type.
# =========================================================================

const _DET_LN2 = 0.6931471805599453

@inline function _det_scale_accum(pr::Float64, pi::Float64, e::Int, zr::Float64, zi::Float64)
    mr = max(abs(zr), abs(zi))
    if !(0x1p-100 <= mr <= 0x1p100)
        (0.0 < mr < Inf) || return (0.0, 0.0, typemin(Int))
        ez = Base.Math.exponent(mr)
        zr = ldexp(zr, -ez); zi = ldexp(zi, -ez)
        e += ez
    end
    nr = muladd(pr, zr, -pi * zi)
    ni = muladd(pr, zi, pi * zr)
    mn = max(abs(nr), abs(ni))
    if !(0x1p-100 <= mn <= 0x1p100)
        (0.0 < mn < Inf) || return (0.0, 0.0, typemin(Int))
        en = Base.Math.exponent(mn)
        nr = ldexp(nr, -en); ni = ldexp(ni, -en)
        e += en
    end
    (nr, ni, e)
end

@inline function _det_norm_raw(pr::Float64, pi::Float64, e::Int, odd::Bool)
    e == typemin(Int) && return (false, 0.0, 0.0, 0.0, 0)
    a2 = muladd(pr, pr, pi * pi)
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
        en = Base.Math.exponent(max(abs(pr), abs(pi)))
        pr = ldexp(pr, -en); pi = ldexp(pi, -en)
        a2 = muladd(pr, pr, pi * pi)
        e += en
    end
    if odd
        pr = -pr; pi = -pi
    end
    (true, pr, pi, a2, e)
end

@inline function _det_div_raw(ok_c::Bool, cr::Float64, ci::Float64, ca2::Float64, ec::Int,
        ok_l::Bool, lr::Float64, li::Float64, la2::Float64, el::Int, odd_l::Bool)
    (ok_c && ok_l && 0.0 < la2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
    inv_la2 = inv(la2)
    pr = muladd(cr, lr, ci * li) * inv_la2
    pi = muladd(ci, lr, -cr * li) * inv_la2
    a2 = ca2 * inv_la2
    e = ec - el
    if !(0x1p-200 <= a2 <= 0x1p200)
        return _det_norm_raw(pr, pi, e, odd_l)
    end
    if odd_l
        pr = -pr; pi = -pi
    end
    (true, pr, pi, a2, e)
end

# Static parity of a permutation vector (used only on rare Schur/Block/Tri fallback).
@noinline function _perm_odd(p::Vector{Int})
    n = length(p)
    odd = false
    @inbounds for i = 1:n-1
        pi = p[i]
        for j = i+1:n
            odd ⊻= (pi > p[j])
        end
    end
    odd
end

@noinline function _schur_static_odd(groups::Vector{NTuple{5,Int}}, globals::Vector{Int})
    K = length(groups)
    n = 3K
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    @inbounds for i = 1:K
        a0, b0, c0, h, k = groups[i]
        rp[2i - 1] = a0; rp[2i] = b0; rp[2K + i] = c0
        cp[2i - 1] = h;  cp[2i] = k;  cp[2K + i] = globals[i]
    end
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _block_schur_static_odd(F::Union{BlockSchurLU,BatchBlockSchurLU})
    n = F.n
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    loc_r = Int[]; schur_r = Int[]; loc_c = Int[]
    for blk in F.blocks
        l = length(blk.lcols)
        for k = 1:l
            push!(loc_r, blk.rows[k])
            push!(loc_c, blk.lcols[k])
        end
        for k = l+1:length(blk.rows)
            push!(schur_r, blk.rows[k])
        end
    end
    append!(schur_r, F.global_rows)
    copyto!(rp, 1, loc_r, 1, length(loc_r))
    copyto!(rp, length(loc_r) + 1, schur_r, 1, length(schur_r))
    copyto!(cp, 1, loc_c, 1, length(loc_c))
    copyto!(cp, length(loc_c) + 1, F.globals, 1, length(F.globals))
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

@noinline function _tri_schur_static_odd(spec::TriSchurSpec)
    n = spec.n
    k = spec.k
    rp = Vector{Int}(undef, n)
    cp = Vector{Int}(undef, n)
    copyto!(rp, 1, spec.tri_rows, 1, k)
    copyto!(rp, k + 1, spec.rem_rows, 1, spec.g)
    copyto!(cp, 1, spec.tri_cols, 1, k)
    copyto!(cp, k + 1, spec.rem_cols, 1, spec.g)
    _perm_odd(rp) ⊻ _perm_odd(cp)
end

# --- SplitLU ---
@noinline function _det_raw_scaled(F::SplitLU, w::Int = 1)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    if F.use_lapack
        A, ipiv = F.lapack_A, F.lapack_ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            z = A[k, k]
            pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
        end
    else
        R, I, ipiv = F.re, F.im, F.ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            pr, pi, e = _det_scale_accum(pr, pi, e, R[k, k], I[k, k])
        end
    end
    _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::SplitLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    pr, pi, odd = 1.0, 0.0, false
    if F.use_lapack
        A, ipiv = F.lapack_A, F.lapack_ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            z = A[k, k]
            zr, zi = real(z), imag(z)
            nr = muladd(pr, zr, -pi * zi)
            pi = muladd(pr, zi, pi * zr)
            pr = nr
        end
    else
        R, I, ipiv = F.re, F.im, F.ipiv
        @inbounds for k in eachindex(ipiv)
            odd ⊻= (ipiv[k] != k)
            zr, zi = R[k, k], I[k, k]
            nr = muladd(pr, zr, -pi * zi)
            pi = muladd(pr, zi, pi * zr)
            pr = nr
        end
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    _det_raw_scaled(F, w)
end

# --- BatchSplitLU ---
@noinline function _det_raw_scaled(F::BatchSplitLU{W}, w::Int) where {W}
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    _det_norm_raw(pr, pi, e, odd)
end

@inline function _det_raw(F::BatchSplitLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    pr, pi, odd = 1.0, 0.0, false
    @inbounds for k = 1:n
        odd ⊻= (ipiv[w, k] != k)
        a = M[k, k]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(pr, zr, -pi * zi)
        pi = muladd(pr, zi, pi * zr)
        pr = nr
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    _det_raw_scaled(F, w)
end

# --- SchurLU & BatchSchurLU ---
@noinline function _det_raw_local_scaled(F::SchurLU)
    K = length(F.groups)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i = 1:K
        a, b, c = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        pr, pi, e = _det_scale_accum(pr, pi, e, real(ip), imag(ip))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(iq), imag(iq))
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    (ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::SchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _schur_static_odd(F.groups, F.globals)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    K = length(F.groups)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for i = 1:K
        a, b, c = F.piv[1, i], F.piv[2, i], F.piv[3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.loc[1, i]; iq = F.loc[5, i]
        zr, zi = real(ip), imag(ip)
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        zr, zi = real(iq), imag(iq)
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

@noinline function _det_raw_local_scaled(F::BatchSchurLU{W}, w::Int) where {W}
    K = F.K
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for i = 1:K
        a, b, c = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.ip[i]; iq = F.iq[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, ip.r[w], ip.i[w])
        pr, pi, e = _det_scale_accum(pr, pi, e, iq.r[w], iq.i[w])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    (ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _schur_static_odd(F.groups, F.globals)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    K = F.K
    lr, li, odd = 1.0, 0.0, false
    @inbounds for i = 1:K
        a, b, c = F.piv[w, 1, i], F.piv[w, 2, i], F.piv[w, 3, i]
        odd ⊻= (a > b) ⊻ (a > c) ⊻ (b > c)
        ip = F.ip[i]; iq = F.iq[i]
        zr, zi = ip.r[w], ip.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        zr, zi = iq.r[w], iq.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F, w)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

# --- BlockSchurLU & BatchBlockSchurLU ---
@noinline function _det_raw_local_scaled(F::BlockSchurLU)
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k = 1:l
            odd ⊻= (piv[k] != k)
            pr, pi, e = _det_scale_accum(pr, pi, e, Lr[k, k], Li[k, k])
        end
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    (ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::BlockSchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _block_schur_static_odd(F)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        for k = 1:l
            odd ⊻= (piv[k] != k)
            zr, zi = Lr[k, k], Li[k, k]
            nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        end
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

@noinline function _det_raw_local_scaled(F::BatchBlockSchurLU{W}, w::Int) where {W}
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k = 1:l
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
        end
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    (ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchBlockSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _block_schur_static_odd(F)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    lr, li, odd = 1.0, 0.0, false
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k = 1:l
            odd ⊻= (piv[w, k] != k)
            a = L[k, k]
            zr, zi = a.r[w], a.i[w]
            nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
        end
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, odd)
    end
    ok_l, lr, li, la2, el, odd = _det_raw_local_scaled(F, w)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, odd)
end

# --- ConstRowSchurLU & BatchConstRowSchurLU ---
# det(J) = (±det(B)) * det(S) where B is constant along the homotopy, so
# det(S(t')) / det(S(t)) == det(J(t')) / det(J(t)) identically.
@inline function _det_raw(F::ConstRowSchurLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? (false, 0.0, 0.0, 0.0, 0) : _det_raw(dlu, 1)
    end
    _det_raw(F.lu, 1)
end

@inline function _det_raw(F::BatchConstRowSchurLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    if F.use_dense[]
        dlu = F.dense_lu
        return dlu === nothing ? (false, 0.0, 0.0, 0.0, 0) : _det_raw(dlu, w)
    end
    _det_raw(F.lu, w)
end

# --- TriSchurLU & BatchTriSchurLU ---
# P_r J P_c = [L C; B D], inv_d[i] = 1/L[i,i], S = D - B L^-1 C.
# det(P_r J P_c) = det(S) / prod(inv_d).
@noinline function _det_raw_local_scaled(F::TriSchurLU)
    inv_dr, inv_di = F.inv_dr, F.inv_di
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i = 1:F.spec.k
        pr, pi, e = _det_scale_accum(pr, pi, e, inv_dr[i], inv_di[i])
    end
    _det_norm_raw(pr, pi, e, false)
end

function _det_raw(F::TriSchurLU, w::Int = 1)
    if F.fallback[]
        ok, pr, pi, a2, e = _det_raw(F.dense, 1)
        if ok && _tri_schur_static_odd(F.spec)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, 1)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    inv_dr, inv_di = F.inv_dr, F.inv_di
    lr, li = 1.0, 0.0
    @inbounds for i = 1:F.spec.k
        zr, zi = inv_dr[i], inv_di[i]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, false)
    end
    ok_l, lr, li, la2, el = _det_raw_local_scaled(F)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, false)
end

@noinline function _det_raw_local_scaled(F::BatchTriSchurLU{W}, w::Int) where {W}
    inv_d = F.inv_d
    pr, pi, e = 1.0, 0.0, 0
    @inbounds for i = 1:F.spec.k
        a = inv_d[i]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    _det_norm_raw(pr, pi, e, false)
end

@inline function _det_raw(F::BatchTriSchurLU{W}, w::Int) where {W}
    if F.fallback[w]
        ok, pr, pi, a2, e = _det_raw(F.dense_lus[w], 1)
        if ok && _tri_schur_static_odd(F.spec)
            pr = -pr; pi = -pi
        end
        return (ok, pr, pi, a2, e)
    end
    ok_c, cr, ci, ca2, ec = _det_raw(F.lu, w)
    ok_c || return (false, 0.0, 0.0, 0.0, 0)
    inv_d = F.inv_d
    lr, li = 1.0, 0.0
    @inbounds for i = 1:F.spec.k
        a = inv_d[i]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(ok_c, cr, ci, ca2, ec, true, lr, li, la2, 0, false)
    end
    ok_l, lr, li, la2, el = _det_raw_local_scaled(F, w)
    _det_div_raw(ok_c, cr, ci, ca2, ec, ok_l, lr, li, la2, el, false)
end

# --- BandedLU & BatchBandedLU ---
@noinline function _det_raw_scaled(F::BandedLU, w::Int = 1)
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[k] != k)
        pr, pi, e = _det_scale_accum(pr, pi, e, Br[diag, k], Bi[diag, k])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    _det_div_raw(true, 1.0, 0.0, 1.0, 0, ok_l, lr, li, la2, el, odd)
end

function _det_raw(F::BandedLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    Br, Bi, ipiv, diag = F.Br, F.Bi, F.ipiv, F.diag
    lr, li, odd = 1.0, 0.0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[k] != k)
        zr, zi = Br[diag, k], Bi[diag, k]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(true, 1.0, 0.0, 1.0, 0, true, lr, li, la2, 0, odd)
    end
    _det_raw_scaled(F, w)
end

@noinline function _det_raw_scaled(F::BatchBandedLU{W}, w::Int) where {W}
    B, ipiv, diag = F.B, F.ipiv, F.diag
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        pr, pi, e = _det_scale_accum(pr, pi, e, a.r[w], a.i[w])
    end
    ok_l, lr, li, la2, el = _det_norm_raw(pr, pi, e, false)
    _det_div_raw(true, 1.0, 0.0, 1.0, 0, ok_l, lr, li, la2, el, odd)
end

@inline function _det_raw(F::BatchBandedLU{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    B, ipiv, diag = F.B, F.ipiv, F.diag
    lr, li, odd = 1.0, 0.0, false
    @inbounds for k = 1:F.n
        odd ⊻= (ipiv[w, k] != k)
        a = B[diag, k]
        zr, zi = a.r[w], a.i[w]
        nr = muladd(lr, zr, -li * zi); li = muladd(lr, zi, li * zr); lr = nr
    end
    la2 = muladd(lr, lr, li * li)
    if 0x1p-200 <= la2 <= 0x1p200
        return _det_div_raw(true, 1.0, 0.0, 1.0, 0, true, lr, li, la2, 0, odd)
    end
    _det_raw_scaled(F, w)
end

# --- Extended LU (DD / QD) ---
@noinline function _det_raw_scaled(F::ExtLU, w::Int = 1)
    ipiv = F.ipiv
    pr, pi, e, odd = 1.0, 0.0, 0, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(_ext_get(F.mat, k, k))
        pr, pi, e = _det_scale_accum(pr, pi, e, real(z), imag(z))
    end
    _det_norm_raw(pr, pi, e, odd)
end

function _det_raw(F::ExtLU, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    ipiv = F.ipiv
    pr, pi, odd = 1.0, 0.0, false
    @inbounds for k in eachindex(ipiv)
        odd ⊻= (ipiv[k] != k)
        z = ComplexF64(_ext_get(F.mat, k, k))
        zr, zi = real(z), imag(z)
        nr = muladd(pr, zr, -pi * zi); pi = muladd(pr, zi, pi * zr); pr = nr
    end
    a2 = muladd(pr, pr, pi * pi)
    if 0x1p-200 <= a2 <= 0x1p200
        if odd
            pr = -pr; pi = -pi
        end
        return (true, pr, pi, a2, 0)
    end
    _det_raw_scaled(F, w)
end

# --- Tagged wrappers ---
@inline function _det_raw(F::SolverLU, w::Int = 1)
    t = F.tag
    t == LU_SPLIT && return _det_raw(F.split::SplitLU, 1)
    t == LU_SCHUR && return _det_raw(F.schur::SchurLU, 1)
    t == LU_BLOCK_SCHUR && return _det_raw(F.block_schur::BlockSchurLU, 1)
    t == LU_BANDED && return _det_raw(F.banded::BandedLU, 1)
    t == LU_CONST_ROW && return _det_raw(F.const_row::ConstRowSchurLU, 1)
    t == LU_TRI_SCHUR && return _det_raw(F.tri_schur::TriSchurLU, 1)
    (false, 0.0, 0.0, 0.0, 0)
end

@inline function _det_raw(F::BatchSolverLU, w::Int)
    t = F.tag
    t == BLU_SPLIT && return _det_raw(F.split::BatchSplitLU{8}, w)
    t == BLU_SCHUR && return _det_raw(F.schur::BatchSchurLU{8}, w)
    t == BLU_BLOCK_SCHUR && return _det_raw(F.block_schur::BatchBlockSchurLU{8}, w)
    t == BLU_CONST_ROW && return _det_raw(F.const_row::BatchConstRowSchurLU{8}, w)
    t == BLU_TRI_SCHUR && return _det_raw(F.tri_schur::BatchTriSchurLU{8}, w)
    t == BLU_BANDED && return _det_raw(F.banded::BatchBandedLU{8}, w)
    (false, 0.0, 0.0, 0.0, 0)
end

@inline _det_raw(F::SolverDDLA, w::Int = 1) =
    !F.is_qr ? _det_raw(F.lu::SplitDDLU, 1) : (false, 0.0, 0.0, 0.0, 0)
@inline _det_raw(F::SolverExtLA, w::Int = 1) =
    !F.is_qr ? _det_raw(F.lu, 1) : (false, 0.0, 0.0, 0.0, 0)
_det_raw(F, w::Int = 1) = (false, 0.0, 0.0, 0.0, 0)

@noinline function _det_raw_ext(T, rung::Int)
    B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
    _det_raw(B.LU, 1)
end

# Log-polar compatibility wrapper (used by unit tests and diagnostics)
function _det_logpolar(F, w::Int = 1)
    ok, pr, pi, a2, e = _det_raw(F, w)
    ok || return (false, -Inf, zero(ComplexF64))
    a = sqrt(a2)
    (true, log(a) + e * _DET_LN2, ComplexF64(pr / a, pi / a))
end

@inline function _det_ratio2(a2_num::Float64, e_num::Int, a2_den::Float64, e_den::Int)
    de = e_num - e_den
    if de == 0
        return a2_num / a2_den
    elseif -400 <= de <= 400
        return ldexp(a2_num / a2_den, 2 * de)
    else
        return de > 0 ? Inf : 0.0
    end
end

# =========================================================================
# Anchored Plücker complex determinant for rectangular QR tracking (m > n)
# At an anchor t_a where equilibrated QR gives D_r(t_a) J(t_a) = Q_a R_a,
# define the fixed n × m projection P = Q_a^* D_r(t_a) and
#   Δ_P(x, t) = det(Q_a^* (D_r(t_a) J(x, t))) ∈ ℂ.
# By Cauchy–Binet, Δ_P is the Plücker pairing ⟨q₁∧⋯∧qₙ, (D_r J)₁∧⋯∧(D_r J)ₙ⟩:
# holomorphic in (x, t) between re-anchors, immune to power-of-2 row-equilibration
# jumps, flips by exact -1 across folds, vanishes to exact multiplicity m >= 1/2
# for both coupled and vanishing-row folds, and re-anchors seamlessly on accepted
# steps when im J(t) rotates in Gr(n, ℂ^m) or row scales drift.
# =========================================================================

@inline function _qr_proj!(st, m::Int, n::Int)::_QRDetProj
    p = _regular_history!(st)
    q = p.qr_proj
    if q === nothing || q.m != m || q.n != n
        q = _QRDetProj(m, n)
        p.qr_proj = q
    end
    q
end

@inline function _qr_diag_accum(p::Float64, e::Int, v::Float64)
    av = abs(v)
    if !(0x1p-100 <= av <= 0x1p100)
        (0.0 < av < Inf) || return (0.0, typemin(Int))
        ev = Base.Math.exponent(av)
        v = ldexp(v, -ev)
        e += ev
    end
    p *= v
    ap = abs(p)
    if !(0x1p-100 <= ap <= 0x1p100)
        (0.0 < ap < Inf) || return (0.0, typemin(Int))
        ep = Base.Math.exponent(ap)
        p = ldexp(p, -ep)
        e += ep
    end
    (p, e)
end

@inline function _qr_diag_finish(p::Float64, e::Int)
    e == typemin(Int) && return (false, 0.0, 0.0, 0.0, 0)
    a2 = p * p
    if !(0x1p-200 <= a2 <= 0x1p200)
        (0.0 < a2 < Inf) || return (false, 0.0, 0.0, 0.0, 0)
        ep = Base.Math.exponent(abs(p))
        p = ldexp(p, -ep)
        a2 = p * p
        e += ep
    end
    (true, p, 0.0, a2, e)
end

@inline function _qr_diag_det_raw(F::SplitQR, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    R = F.re
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, R[k, k])
    end
    _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::BatchQR{W}, w::Int) where {W}
    F.nonsingular[w] || return (false, 0.0, 0.0, 0.0, 0)
    M = F.M
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, M[k, k].r[w])
    end
    _qr_diag_finish(p, e)
end

@inline function _qr_diag_det_raw(F::ExtQR, w::Int = 1)
    F.nonsingular[] || return (false, 0.0, 0.0, 0.0, 0)
    mat = F.mat
    p, e = 1.0, 0
    @inbounds for k = 1:F.n
        p, e = _qr_diag_accum(p, e, Float64(real(_ext_get(mat, k, k))))
    end
    _qr_diag_finish(p, e)
end

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::SplitQR, w::Int = 1)
    rs_src = F.row_scale
    rse = proj.rs_exp
    esum = 0
    mdiff = 0
    @inbounds for i = 1:F.m
        sc = rs_src[i]
        ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::BatchQR{W}, w::Int) where {W}
    rs_src = F.row_scale
    rse = proj.rs_exp
    esum = 0
    mdiff = 0
    @inbounds for i = 1:F.m
        sc = rs_src[w, i]
        ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@inline function _qr_row_exp_diff(proj::_QRDetProj, F::ExtQR, w::Int = 1)
    rsh = F.row_shift
    rse = proj.rs_exp
    esum = 0
    mdiff = 0
    @inbounds for i = 1:F.m
        ei = rsh[i]
        esum += ei
        d = abs(rse[i] - ei)
        d > mdiff && (mdiff = d)
    end
    (esum, mdiff)
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::SplitQR, w::Int = 1)
    F.nonsingular[] || (proj.valid = false; return (false, 0.0, 0.0, 0.0, 0))
    m, n = F.m, F.n
    R, I, τr, τi, rs_src = F.re, F.im, F.τr, F.τi, F.row_scale
    Qr, Qi, br, bi = proj.Qr, proj.Qi, proj.br, proj.bi
    rs, rse = proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        sc = rs_src[i]
        rs[i] = sc
        ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
        rse[i] = ei
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            _qr_apply_vec!(R, I, br, bi, k, m, τr[k], -τi[k])
        end
        for i = 1:m
            Qr[j, i] = br[i]
            Qi[j, i] = -bi[i]
        end
    end
    proj.valid = true
    _qr_diag_det_raw(F, 1)
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::BatchQR{W}, w::Int) where {W}
    F.nonsingular[w] || (proj.valid = false; return (false, 0.0, 0.0, 0.0, 0))
    m, n = F.m, F.n
    raw = reinterpret(reshape, Float64, F.M)
    raw_tau = reinterpret(reshape, Float64, F.τ)
    rs_src = F.row_scale
    wi = W + w
    Qr, Qi, br, bi = proj.Qr, proj.Qi, proj.br, proj.bi
    rs, rse = proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        sc = rs_src[w, i]
        rs[i] = sc
        ei = (isfinite(sc) && sc > 0.0) ? Base.Math.exponent(sc) : 0
        rse[i] = ei
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            tk_r = raw_tau[w, k]
            tk_i = -raw_tau[wi, k]
            sr, si = br[k], bi[k]
            for i = (k + 1):m
                ur, ui = raw[w, i, k], raw[wi, i, k]
                vr, vi = br[i], bi[i]
                sr = muladd(ur, vr, muladd( ui, vi, sr))
                si = muladd(ur, vi, muladd(-ui, vr, si))
            end
            wr = muladd(tk_r, sr, -tk_i * si)
            wi_v = muladd(tk_r, si, tk_i * sr)
            br[k] -= wr
            bi[k] -= wi_v
            for i = (k + 1):m
                ur, ui = raw[w, i, k], raw[wi, i, k]
                br[i] = muladd(-ur, wr, muladd( ui, wi_v, br[i]))
                bi[i] = muladd(-ur, wi_v, muladd(-ui, wr, bi[i]))
            end
        end
        for i = 1:m
            Qr[j, i] = br[i]
            Qi[j, i] = -bi[i]
        end
    end
    proj.valid = true
    _qr_diag_det_raw(F, w)
end

@noinline function _qr_anchor_from_factor!(proj::_QRDetProj, F::ExtQR, w::Int = 1)
    F.nonsingular[] || (proj.valid = false; return (false, 0.0, 0.0, 0.0, 0))
    m, n = F.m, F.n
    mat, τ, rsh = F.mat, F.τ, F.row_shift
    Qr, Qi, br, bi = proj.Qr, proj.Qi, proj.br, proj.bi
    rs, rse = proj.rs, proj.rs_exp
    esum = 0
    @inbounds for i = 1:m
        ei = rsh[i]
        rse[i] = ei
        rs[i] = ldexp(1.0, ei)
        esum += ei
    end
    proj.rs_exp_sum = esum
    @inbounds for j = 1:n
        fill!(br, 0.0); fill!(bi, 0.0)
        br[j] = 1.0
        for k = j:-1:1
            tk = ComplexF64(τ[k])
            tk_r, tk_i = real(tk), -imag(tk)
            sr, si = br[k], bi[k]
            for i = (k + 1):m
                uk = ComplexF64(_ext_get(mat, i, k))
                ur, ui = real(uk), imag(uk)
                vr, vi = br[i], bi[i]
                sr = muladd(ur, vr, muladd( ui, vi, sr))
                si = muladd(ur, vi, muladd(-ui, vr, si))
            end
            wr = muladd(tk_r, sr, -tk_i * si)
            wi_v = muladd(tk_r, si, tk_i * sr)
            br[k] -= wr
            bi[k] -= wi_v
            for i = (k + 1):m
                uk = ComplexF64(_ext_get(mat, i, k))
                ur, ui = real(uk), imag(uk)
                br[i] = muladd(-ur, wr, muladd( ui, wi_v, br[i]))
                bi[i] = muladd(-ur, wi_v, muladd(-ui, wr, bi[i]))
            end
        end
        for i = 1:m
            Qr[j, i] = br[i]
            Qi[j, i] = -bi[i]
        end
    end
    proj.valid = true
    _qr_diag_det_raw(F, 1)
end

@inline function _qr_proj_det_finish!(proj::_QRDetProj)
    n = proj.n
    Mr, Mi, M = proj.Mr, proj.Mi, proj.M
    @inbounds for c = 1:n, j = 1:n
        M[j, c] = ComplexF64(Mr[j, c], Mi[j, c])
    end
    factorize!(proj.lu, M)
    _det_raw(proj.lu, 1)
end

@noinline function _qr_det_eval_mat!(proj::_QRDetProj, U::AbstractMatrix)
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    @inbounds for c = 1:n
        for i = 1:m
            z = ComplexF64(U[i, c])
            ur, ui = real(z), imag(z)
            (ur == 0.0 && ui == 0.0) && continue
            sc = rs[i]
            ur *= sc; ui *= sc
            @simd ivdep for j = 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd( qi, ur, Mi[j, c]))
            end
        end
    end
    _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_tape!(proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int)
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for i = 1:m
        sc = rs[i]
        for idx = Int(rp[i]):(Int(rp[i + 1]) - 1)
            k = Int(si[idx])
            ur = raw_t[w, k] * sc
            ui = raw_t[wi, k] * sc
            c = Int(ci[idx])
            @simd ivdep for j = 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd( qi, ur, Mi[j, c]))
            end
        end
    end
    nothing
end

@inline function _qr_det_eval_tape!(proj::_QRDetProj, raw_t,
        rp::Vector{Int32}, ci::Vector{Int32}, si::Vector{Int32}, w::Int, width::Int)
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    _qr_proj_mul_tape!(proj, raw_t, rp, ci, si, w, width)
    _qr_proj_det_finish!(proj)
end

@inline function _qr_proj_mul_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)
    m, n = proj.m, proj.n
    Qr, Qi, rs = proj.Qr, proj.Qi, proj.rs
    Mr, Mi = proj.Mr, proj.Mi
    fill!(Mr, 0.0); fill!(Mi, 0.0)
    wi = width + w
    @inbounds for c = 1:n
        for i = 1:m
            ur = raw_U[w, i, c]; ui = raw_U[wi, i, c]
            (ur == 0.0 && ui == 0.0) && continue
            sc = rs[i]
            ur *= sc; ui *= sc
            @simd ivdep for j = 1:n
                qr = Qr[j, i]; qi = Qi[j, i]
                Mr[j, c] = muladd(qr, ur, muladd(-qi, ui, Mr[j, c]))
                Mi[j, c] = muladd(qr, ui, muladd( qi, ur, Mi[j, c]))
            end
        end
    end
    nothing
end

@inline function _qr_det_eval_U8!(proj::_QRDetProj, raw_U, w::Int, width::Int)
    proj.valid || return (false, 0.0, 0.0, 0.0, 0)
    _qr_proj_mul_U8!(proj, raw_U, w, width)
    _qr_proj_det_finish!(proj)
end

@inline function _det_rescale_history!(p::_RegularHistory,
        nr::Float64, ni::Float64, na2::Float64, en::Int)
    ok_c, cr, ci, ca2, ec = _det_div_raw(true, nr, ni, na2, en,
        true, p.det_curr_r, p.det_curr_i, p.det_curr_a2, p.det_curr_e, false)
    if ok_c
        if p.det_has_past
            pr, pi, ep = _det_scale_accum(p.det_past_r, p.det_past_i, p.det_past_e + ec, cr, ci)
            ok_p, pr, pi, pa2, ep = _det_norm_raw(pr, pi, ep, false)
            if ok_p
                p.det_past_r = pr
                p.det_past_i = pi
                p.det_past_a2 = pa2
                p.det_past_e = ep
            else
                p.det_has_past = false
                p.det_has_slope = false
            end
        end
        if p.det_has_slope
            ppr, _, epp = _det_scale_accum(sqrt(p.det_ppast_a2), 0.0, p.det_ppast_e + ec, sqrt(ca2), 0.0)
            ok_pp, _, _, ppa2, epp = _det_norm_raw(ppr, 0.0, epp, false)
            if ok_pp
                p.det_ppast_a2 = ppa2
                p.det_ppast_e = epp
            else
                p.det_has_slope = false
            end
        end
    else
        p.det_has_past = false
        p.det_has_slope = false
    end
    p.det_curr_r = nr
    p.det_curr_i = ni
    p.det_curr_a2 = na2
    p.det_curr_e = en
    p.det_has_curr = true
    p.det_trial_ok = false
    p.det_iter_k = 0
    nothing
end

@noinline function _qr_maybe_reanchor!(st, F::Union{SplitQR,BatchQR,ExtQR}, w::Int = 1)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    proj = p.qr_proj
    if proj === nothing || !proj.valid
        proj = _qr_proj!(st, F.m, F.n)
        ok, nr, ni, na2, en = _qr_anchor_from_factor!(proj, F, w)
        ok && _det_rescale_history!(p, nr, ni, na2, en)
        return nothing
    end
    ok_v, _, _, va2, ev = _qr_diag_det_raw(F, w)
    ok_v || return nothing
    curr_esum, max_diff = _qr_row_exp_diff(proj, F, w)
    need_reanchor = max_diff > 16
    if !need_reanchor
        shift_d = (2.0 * F.n / F.m) * (proj.rs_exp_sum - curr_esum)
        s_int = round(Int, shift_d)
        s_frac = shift_d - s_int
        de2 = 2 * (p.det_curr_e - ev) - s_int
        r2_rel = if -400 <= de2 <= 400
            ldexp(p.det_curr_a2 / va2, de2) * exp2(-s_frac)
        else
            de2 > 0 ? Inf : 0.0
        end
        # When D_r(t) == D_r(t_a) (max_diff == 0), r2_rel equals cos^2 Θ exactly:
        # re-anchor past ~48° (cos^2 < 0.45). When a row crossed a power-of-2 boundary
        # (max_diff > 0), allow [0.22, 4.5] so harmless 2^{±1} equilibration flips do not
        # trigger unnecessary Householder Q_a^* reconstructions.
        need_reanchor = max_diff == 0 ? (r2_rel < 0.45) : !(0.22 <= r2_rel <= 4.5)
    end
    if need_reanchor
        ok, nr, ni, na2, en = _qr_anchor_from_factor!(proj, F, w)
        ok && _det_rescale_history!(p, nr, ni, na2, en)
    end
    nothing
end

@inline function _qr_maybe_reanchor!(st, F::SolverLU, w::Int = 1)
    F.tag == LU_QR && _qr_maybe_reanchor!(st, F.qr::SplitQR, 1)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::BatchSolverLU, w::Int)
    F.tag == BLU_QR && _qr_maybe_reanchor!(st, F.qr::BatchQR{8}, w)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverDDLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr::SplitDDQR, 1)
    nothing
end
@inline function _qr_maybe_reanchor!(st, F::SolverExtLA, w::Int = 1)
    F.is_qr && _qr_maybe_reanchor!(st, F.qr, 1)
    nothing
end
@inline _qr_maybe_reanchor!(st, F, w::Int = 1) = nothing

# Initialize accepted determinant history at t = 0.
@inline function _det_store_init!(st, ok::Bool, pr::Float64, pi::Float64, a2::Float64, e::Int)
    p = _regular_history!(st)
    p.det_has_curr = ok
    p.det_has_past = false
    p.det_has_slope = false
    p.det_curr_r = pr
    p.det_curr_i = pi
    p.det_curr_a2 = a2
    p.det_curr_e = e
    p.det_trial_ok = false
    p.det_iter_k = 0
    p.det_cap_active = false
    p.probe_keep_armed = false
    p.had_has_curr = false
    p.had_has_past = false
    p.had_has_ppast = false
    p.had_has_trial = false
    nothing
end

function _det_init!(st, F, w::Int)
    if F isa SolverLU && F.tag == LU_QR
        Fqr = F.qr::SplitQR
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SplitQR
        proj = _qr_proj!(st, F.m, F.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, F, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SolverDDLA && F.is_qr
        Fqr = F.qr::SplitDDQR
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa SolverExtLA && F.is_qr
        Fqr = F.qr
        proj = _qr_proj!(st, Fqr.m, Fqr.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, Fqr, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    elseif F isa ExtQR
        proj = _qr_proj!(st, F.m, F.n)
        ok, pr, pi, a2, e = _qr_anchor_from_factor!(proj, F, 1)
        return _det_store_init!(st, ok, pr, pi, a2, e)
    end
    ok, pr, pi, a2, e = _det_raw(F, w)
    _det_store_init!(st, ok, pr, pi, a2, e)
end

@noinline function _det_init_ext!(st, T, rung::Int)
    B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
    _det_init!(st, B.LU, 1)
end

@inline function _det_init_scalar!(st, T)
    if T.rung[] <= F64_DD_RESIDUAL
        _det_init!(st, T.LU, 1)
    else
        _det_init_ext!(st, T, T.rung[])
    end
end

# Re-anchor determinant history when switching LU representation (e.g. Float64
# structural Schur/BlockSchur/TriSchur/ConstRow LU <-> extended SplitDDLU/ExtendedLU)
# at the SAME accepted point x. Rescales det_curr, det_past, and det_ppast by the
# exact constant structural ratio C = det_new(x) / det_old(x) so all ratios, slopes,
# and phase differences remain strictly invariant across precision rung transitions.
# For QR factors, the shared Plücker anchor P carries identically across precision
# rungs and only re-anchors if degraded or uninitialized.
@noinline function _det_reanchor!(st, F, w::Int = 1)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    if (F isa SolverLU && F.tag == LU_QR) ||
            ((F isa SolverDDLA || F isa SolverExtLA) && F.is_qr) ||
            F isa Union{SplitQR,BatchQR,ExtQR}
        _qr_maybe_reanchor!(st, F, w)
        return nothing
    end
    ok, nr, ni, na2, en = _det_raw(F, w)
    if !ok
        p.det_has_curr = false
        p.det_has_past = false
        p.det_has_slope = false
        p.det_trial_ok = false
        p.det_iter_k = 0
        return nothing
    end
    _det_rescale_history!(p, nr, ni, na2, en)
end

# If a batch workspace and scalar tracker ever select different structural LU families
# (e.g. BLU_SPLIT -> LU_BLOCK_SCHUR when g > BATCH_MAX_BLOCK_SCHUR_G), flip the static
# permutation sign of det history with zero extra factorizations.
@inline function _det_sync_handoff_sign!(st, lu8::BatchSolverLU, lu::SolverLU)
    p = st.history
    (p === nothing || !p.det_has_curr) && return nothing
    bt, stg = lu8.tag, lu.tag
    (bt == BLU_SLOT ||
     (bt == BLU_SPLIT && stg == LU_SPLIT) ||
     (bt == BLU_QR && stg == LU_QR) ||
     (bt == BLU_SCHUR && stg == LU_SCHUR) ||
     (bt == BLU_BLOCK_SCHUR && stg == LU_BLOCK_SCHUR) ||
     (bt == BLU_CONST_ROW && stg == LU_CONST_ROW) ||
     (bt == BLU_TRI_SCHUR && stg == LU_TRI_SCHUR) ||
     (bt == BLU_BANDED && stg == LU_BANDED)) && return nothing
    _det_sync_handoff_slow!(p, lu8, lu)
end

@noinline function _det_sync_handoff_slow!(p::_RegularHistory, lu8::BatchSolverLU, lu::SolverLU)
    bt, stg = lu8.tag, lu.tag
    odd_b = bt == BLU_SCHUR ? _schur_static_odd((lu8.schur::BatchSchurLU{8}).groups, (lu8.schur::BatchSchurLU{8}).globals) :
            bt == BLU_BLOCK_SCHUR ? _block_schur_static_odd(lu8.block_schur::BatchBlockSchurLU{8}) :
            bt == BLU_TRI_SCHUR ? _tri_schur_static_odd((lu8.tri_schur::BatchTriSchurLU{8}).spec) : false
    odd_s = stg == LU_SCHUR ? _schur_static_odd((lu.schur::SchurLU).groups, (lu.schur::SchurLU).globals) :
            stg == LU_BLOCK_SCHUR ? _block_schur_static_odd(lu.block_schur::BlockSchurLU) :
            stg == LU_TRI_SCHUR ? _tri_schur_static_odd((lu.tri_schur::TriSchurLU).spec) : false
    if bt == BLU_CONST_ROW || stg == LU_CONST_ROW
        p.det_has_curr = false
        p.det_has_past = false
        p.det_has_slope = false
    elseif odd_b != odd_s
        p.det_curr_r = -p.det_curr_r
        p.det_curr_i = -p.det_curr_i
        if p.det_has_past
            p.det_past_r = -p.det_past_r
            p.det_past_i = -p.det_past_i
        end
    end
    nothing
end

@inline function _det_unstable_for_chord(st)
    p = st.history
    p === nothing && return false
    p.det_cap_active && return true
    p.det_trial_ok && p.det_has_curr || return false
    r2 = _det_ratio2(p.det_trial_a2, p.det_trial_e, p.det_curr_a2, p.det_curr_e)
    (r2 < 0.5 || r2 > 2.0) && return true
    dot = muladd(p.det_curr_r, p.det_trial_r, p.det_curr_i * p.det_trial_i)
    dot <= 0.0 || dot * dot < 0.25 * p.det_curr_a2 * p.det_trial_a2
end

@inline function _det_newton_update_state!(st, ok::Bool, pr::Float64, pi::Float64,
        a2::Float64, e::Int, k::Int, rules::RegularPathOptions)
    p = _regular_history!(st)
    # Until commit the trial determinant is the last Newton linearization.
    consecutive = k > 1 && p.det_iter_k == k - 1
    prev_r, prev_i = p.det_trial_r, p.det_trial_i
    prev_a2, prev_e = p.det_trial_a2, p.det_trial_e
    p.det_iter_k = k
    p.det_trial_r = pr
    p.det_trial_i = pi
    p.det_trial_a2 = a2
    p.det_trial_e = e
    p.det_trial_ok = ok
    consecutive && rules.newton_det_guard || return (false, true)
    ok || return (true, false)
    # Phase reversal (>90°): dot <= 0
    dot = muladd(prev_r, pr, prev_i * pi)
    !(dot > 0.0) && return (true, false)
    # >4x jump/collapse (r2 < 1/16 or r2 > 16); early stop requires within 2.5x (r2 ∈ [0.16, 6.25])
    if e == prev_e
        if a2 < 0.0625 * prev_a2 || a2 > 16.0 * prev_a2
            return (true, false)
        end
        return (false, 0.16 * prev_a2 <= a2 <= 6.25 * prev_a2)
    else
        r2 = _det_ratio2(a2, e, prev_a2, prev_e)
        if r2 < 0.0625 || r2 > 16.0
            return (true, false)
        end
        return (false, 0.16 <= r2 <= 6.25)
    end
end

# Record Newton iteration k determinant and check intra-Newton stability at fixed t'.
# Zero transcendental calls: 1 FMA + 2 multiplies in the common same-exponent path.
@inline function _det_newton_step!(st, F, w::Int, k::Int, rules::RegularPathOptions)
    ok, pr, pi, a2, e = _det_raw(F, w)
    _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
end

@inline function _det_newton_step!(st, F::SolverLU, U::AbstractMatrix, w::Int, k::Int,
        rules::RegularPathOptions)
    if F.tag == LU_QR
        p = st.history
        proj = p === nothing ? nothing : p.qr_proj
        ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
            _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
        return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
    end
    _det_newton_step!(st, F, w, k, rules)
end

@inline function _det_newton_step!(st, F::Union{SolverDDLA,SolverExtLA}, U::AbstractMatrix,
        w::Int, k::Int, rules::RegularPathOptions)
    if F.is_qr
        p = st.history
        proj = p === nothing ? nothing : p.qr_proj
        ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
            _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
        return _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
    end
    _det_newton_step!(st, F, w, k, rules)
end

@inline function _det_newton_step!(st, F::Union{SplitQR,ExtQR}, U::AbstractMatrix,
        w::Int, k::Int, rules::RegularPathOptions)
    p = st.history
    proj = p === nothing ? nothing : p.qr_proj
    ok, pr, pi, a2, e = (proj !== nothing && proj.valid) ?
        _qr_det_eval_mat!(proj, U) : (false, 0.0, 0.0, 0.0, 0)
    _det_newton_update_state!(st, ok, pr, pi, a2, e, k, rules)
end

@inline _det_newton_step!(st, F, ::AbstractMatrix, w::Int, k::Int, rules::RegularPathOptions) =
    _det_newton_step!(st, F, w, k, rules)

# Specialized concrete-LU batch helpers: dispatch `lu8.tag` ONCE per 8-lane batch
# outside `@nospecializeinfer _fire_newton!` / `_fire_init!`.
# Fast 8-wide SIMD determinant product for BatchSplitLU{8}, BatchSchurLU{8},
# BatchBlockSchurLU{8}, and BatchConstRowSchurLU{8}: computes all 8 lanes in one
# ComplexVec8 pass with branchless parity (zero closures, zero allocations), falling
# back to scalar `_det_raw` only for lanes outside safe Float64 range or LU fallback.
@inline function _simd_det_split8(F::BatchSplitLU{8})
    M, ipiv = F.M, F.ipiv
    n = size(M, 1)
    p = ModelKit.ComplexVec8(1.0)
    odd = UInt8(0)
    @inbounds for k = 1:n
        p = p * M[k, k]
        odd ⊻= (UInt8(ipiv[1, k] != k)) |
               (UInt8(ipiv[2, k] != k) << 1) |
               (UInt8(ipiv[3, k] != k) << 2) |
               (UInt8(ipiv[4, k] != k) << 3) |
               (UInt8(ipiv[5, k] != k) << 4) |
               (UInt8(ipiv[6, k] != k) << 5) |
               (UInt8(ipiv[7, k] != k) << 6) |
               (UInt8(ipiv[8, k] != k) << 7)
    end
    (p.r, p.i, odd)
end

@inline _piv3_odd_lane(piv::Array{Int,3}, w::Int, i::Int) = @inbounds begin
    a, b, c = piv[w, 1, i], piv[w, 2, i], piv[w, 3, i]
    UInt8((a > b) ⊻ (a > c) ⊻ (b > c))
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchSplitLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    pr8, pi8, odd8 = _simd_det_split8(F)
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        prw = pr8[w]; piw = pi8[w]
        a2 = muladd(prw, prw, piw * piw)
        if 0x1p-450 <= a2 <= 0x1p450
            neg = (odd8 & bit) != UInt8(0)
            pr = neg ? -prw : prw
            pi = neg ? -piw : piw
            hard, early = _det_newton_update_state!(slot.st, true, pr, pi, a2, 0, slot.iters + 1, rules)
        else
            ok, pr, pi, a2s, e = _det_raw_scaled(F, w)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
        end
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@inline function _batch_det_newton_schur_finish!(slots, batch_ids::Vector{Int}, F,
        cr8::NTuple{8,Float64}, ci8::NTuple{8,Float64}, lr8::NTuple{8,Float64}, li8::NTuple{8,Float64},
        odd8::UInt8, fb::Vector{Bool}, c_ok::Vector{Bool}, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        bit = UInt8(1) << (w - 1)
        cr = cr8[w]; ci = ci8[w]; lrw = lr8[w]; liw = li8[w]
        ca2 = muladd(cr, cr, ci * ci)
        la2 = muladd(lrw, lrw, liw * liw)
        if !fb[w] && c_ok[w] && 0x1p-480 <= ca2 <= 0x1p480 && 0x1p-480 <= la2 <= 0x1p480
            inv_la2 = inv(la2)
            a2 = ca2 * inv_la2
            if 0x1p-450 <= a2 <= 0x1p450
                pr = muladd(cr, lrw, ci * liw) * inv_la2
                pi = muladd(ci, lrw, -cr * liw) * inv_la2
                if (odd8 & bit) != UInt8(0)
                    pr = -pr; pi = -pi
                end
                hard, early = _det_newton_update_state!(slot.st, true, pr, pi, a2, 0, slot.iters + 1, rules)
            else
                ok, pr, pi, a2s, e = _det_raw(F, w)
                hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
            end
        else
            ok, pr, pi, a2s, e = _det_raw(F, w)
            hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2s, e, slot.iters + 1, rules)
        end
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    cr8, ci8, codd8 = _simd_det_split8(F.lu)
    K = F.K
    ip_v, iq_v, piv = F.ip, F.iq, F.piv
    lp = ModelKit.ComplexVec8(1.0)
    lodd = UInt8(0)
    @inbounds for i = 1:K
        lp = (lp * ip_v[i]) * iq_v[i]
        lodd ⊻= _piv3_odd_lane(piv, 1, i) |
                (_piv3_odd_lane(piv, 2, i) << 1) |
                (_piv3_odd_lane(piv, 3, i) << 2) |
                (_piv3_odd_lane(piv, 4, i) << 3) |
                (_piv3_odd_lane(piv, 5, i) << 4) |
                (_piv3_odd_lane(piv, 6, i) << 5) |
                (_piv3_odd_lane(piv, 7, i) << 6) |
                (_piv3_odd_lane(piv, 8, i) << 7)
    end
    _batch_det_newton_schur_finish!(slots, batch_ids, F, cr8, ci8, lp.r, lp.i,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchBlockSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    cr8, ci8, codd8 = _simd_det_split8(F.lu)
    lp = ModelKit.ComplexVec8(1.0)
    lodd = UInt8(0)
    @inbounds for blk in F.blocks
        l = length(blk.lcols)
        L, piv = blk.L, blk.piv
        for k = 1:l
            lp = lp * L[k, k]
            lodd ⊻= (UInt8(piv[1, k] != k)) |
                    (UInt8(piv[2, k] != k) << 1) |
                    (UInt8(piv[3, k] != k) << 2) |
                    (UInt8(piv[4, k] != k) << 3) |
                    (UInt8(piv[5, k] != k) << 4) |
                    (UInt8(piv[6, k] != k) << 5) |
                    (UInt8(piv[7, k] != k) << 6) |
                    (UInt8(piv[8, k] != k) << 7)
        end
    end
    _batch_det_newton_schur_finish!(slots, batch_ids, F, cr8, ci8, lp.r, lp.i,
        codd8 ⊻ lodd, F.fallback, F.lu.nonsingular, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F::BatchConstRowSchurLU{8},
        ok_vec::Vector{Bool}, m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    lu = F.use_dense[] ? F.dense_lu : F.lu
    lu === nothing && return (UInt8(0), UInt8(0xff))
    _batch_det_newton_typed!(slots, batch_ids, lu::BatchSplitLU{8}, ok_vec, m, rules)
end

@inline function _batch_det_newton_typed!(slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    hard_mask = UInt8(0)
    early_mask = UInt8(0)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        slot = slots[batch_ids[w]]
        ok, pr, pi, a2, e = _det_raw(F, w)
        hard, early = _det_newton_update_state!(slot.st, ok, pr, pi, a2, e, slot.iters + 1, rules)
        bit = UInt8(1) << (w - 1)
        hard && (hard_mask |= bit)
        early && (early_mask |= bit)
    end
    (hard_mask, early_mask)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, A, lu8::BatchSolverLU,
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        return _batch_det_newton_typed!(slots, batch_ids, lu8.split::BatchSplitLU{8}, ok_vec, m, rules)
    elseif t == BLU_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_BLOCK_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_CONST_ROW
        return _batch_det_newton_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_TRI_SCHUR
        return _batch_det_newton_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{8}, ok_vec, m, rules)
    elseif t == BLU_BANDED
        return _batch_det_newton_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{8}, ok_vec, m, rules)
    elseif t == BLU_QR
        return A === nothing ? (UInt8(0), UInt8(0xff)) :
            _batch_det_newton_qr!(slots, batch_ids, A, ok_vec, m, rules)
    elseif t == BLU_SLOT
        hard_mask = UInt8(0)
        early_mask = UInt8(0)
        @inbounds for w = 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            hard, early = _det_newton_step!(slot.st, slot.lu, 1, slot.iters + 1, rules)
            bit = UInt8(1) << (w - 1)
            hard && (hard_mask |= bit)
            early && (early_mask |= bit)
        end
        return (hard_mask, early_mask)
    end
    (UInt8(0), UInt8(0xff))
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, lu8::BatchSolverLU,
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8}
    _batch_det_newton!(slots, batch_ids, nothing, lu8, m, rules)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, ::Any, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8} where {W}
    _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@noinline function _batch_det_newton!(slots, batch_ids::Vector{Int}, lu8::BatchSplitLU{W},
        m::Int, rules::RegularPathOptions)::Tuple{UInt8,UInt8} where {W}
    _batch_det_newton_typed!(slots, batch_ids, lu8, lu8.nonsingular, m, rules)
end

@inline function _batch_det_init_typed!(slots, batch_ids::Vector{Int}, F, ok_vec::Vector{Bool}, m::Int)
    @inbounds for w = 1:m
        ok_vec[w] || continue
        ok, pr, pi, a2, e = _det_raw(F, w)
        _det_store_init!(slots[batch_ids[w]].st, ok, pr, pi, a2, e)
    end
    nothing
end

@noinline function _batch_det_init!(slots, batch_ids::Vector{Int}, lu8::BatchSolverLU, m::Int)
    t = lu8.tag
    ok_vec = lu8.nonsingular
    if t == BLU_SPLIT
        _batch_det_init_typed!(slots, batch_ids, lu8.split::BatchSplitLU{8}, ok_vec, m)
    elseif t == BLU_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.schur::BatchSchurLU{8}, ok_vec, m)
    elseif t == BLU_BLOCK_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.block_schur::BatchBlockSchurLU{8}, ok_vec, m)
    elseif t == BLU_CONST_ROW
        _batch_det_init_typed!(slots, batch_ids, lu8.const_row::BatchConstRowSchurLU{8}, ok_vec, m)
    elseif t == BLU_TRI_SCHUR
        _batch_det_init_typed!(slots, batch_ids, lu8.tri_schur::BatchTriSchurLU{8}, ok_vec, m)
    elseif t == BLU_BANDED
        _batch_det_init_typed!(slots, batch_ids, lu8.banded::BatchBandedLU{8}, ok_vec, m)
    elseif t == BLU_QR
        _batch_qr_anchor_all!(slots, batch_ids, lu8.qr::BatchQR{8}, ok_vec, m)
    elseif t == BLU_SLOT
        @inbounds for w = 1:m
            ok_vec[w] || continue
            slot = slots[batch_ids[w]]
            _det_init!(slot.st, slot.lu, 1)
        end
    end
    nothing
end

# =========================================================================
# Hadamard row-norm-squared recording & effective drop decomposition (n >= 5)
# Uses the exact identity:
#   Δ ln|det J| = Δ ln(|det J| / Π_i ||J_{i,:}||_2) + Σ_i δ_i,   δ_i = Δ ln||J_{i,:}||_2
# Retaining the Hadamard angle collapse plus vanishing-row outlier(s) above the
# median row drift removes smooth O(n) drift while keeping BOTH coupled folds and
# vanishing-gradient folds (A3, A4) intact at exact multiplicity m >= 1/2.
# Zero log/sqrt/allocations on the hot path; evaluated ONLY on converged steps.
# =========================================================================

@inline function _had_ensure_vec!(v::Vector{Float64}, n::Int)
    length(v) == n || resize!(v, n)
    v
end

@inline function _had_fill_from_matrix!(dst::Vector{Float64}, U::Matrix{ComplexF64},
        m_eq::Int, n_var::Int = m_eq)
    fill!(dst, 0.0)
    @inbounds for j = 1:n_var
        for i = 1:m_eq
            z = U[i, j]
            zr, zi = real(z), imag(z)
            dst[i] = muladd(zr, zr, muladd(zi, zi, dst[i]))
        end
    end
    @inbounds for i = 1:m_eq
        s = dst[i]
        (0x1p-900 < s < 0x1p900) || return false
    end
    true
end

@noinline function _had_fill_from_ext!(dst::Vector{Float64}, U::Matrix,
        m_eq::Int, n_var::Int = m_eq)
    fill!(dst, 0.0)
    @inbounds for j = 1:n_var
        for i = 1:m_eq
            z = ComplexF64(U[i, j])
            zr, zi = real(z), imag(z)
            dst[i] = muladd(zr, zr, muladd(zi, zi, dst[i]))
        end
    end
    @inbounds for i = 1:m_eq
        s = dst[i]
        (0x1p-900 < s < 0x1p900) || return false
    end
    true
end

@inline function _had_record_scalar!(st, T, is_init::Bool = false)
    m_eq, n_var = size(T.U)
    n_var >= 5 || return nothing
    p = _regular_history!(st)
    dst = _had_ensure_vec!(is_init ? p.had_curr : p.had_trial, m_eq)
    rung = T.rung[]
    ok = if rung <= F64_DD_RESIDUAL
        _had_fill_from_matrix!(dst, T.U, m_eq, n_var)
    else
        B = rung == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
        _had_fill_from_ext!(dst, B.U, m_eq, n_var)
    end
    if is_init
        p.had_has_curr = ok
        p.had_has_past = false
        p.had_has_ppast = false
        p.had_has_trial = false
    else
        p.had_has_trial = ok
    end
    nothing
end

# Cold Hadamard + vanishing-row outlier decomposition (called ONLY when raw det_slope
# or r2_lo triggers; zero allocations, 1–3 log calls instead of m_rows).
# Uses max(0.0, dL_raw - sum_δ) + outlier so an improving Hadamard angle (dL_had < 0)
# can never mask a genuine vanishing-row collapse (e.g. steiner_conics_real_g1 #2894).
# For rectangular m_rows > n_var, sum_δ is weighted by n_var / m_rows so uniform
# drift J -> α J cancels exactly (Δ ln|Δ_P| = n_var ln α = (n_var/m_rows) Σ δ_i).
@noinline function _had_effective_dL(dL_raw::Float64, r2_prev::Vector{Float64},
        r2_next::Vector{Float64}, buf::Vector{Float64}, n_var::Int = length(r2_prev))
    m_rows = length(r2_prev)
    (m_rows >= 5 && n_var >= 1 && length(r2_next) == m_rows) || return dL_raw
    length(buf) == m_rows || resize!(buf, m_rows)
    prod_q = 1.0
    e_q = 0
    q_min = Inf
    q_max = 0.0
    @inbounds for i = 1:m_rows
        a, b = r2_prev[i], r2_next[i]
        (0x1p-900 < a < 0x1p900 && 0x1p-900 < b < 0x1p900) || return dL_raw
        q = a / b
        buf[i] = q
        q < q_min && (q_min = q)
        q > q_max && (q_max = q)
        p2 = prod_q * q
        if 0x1p-450 <= p2 <= 0x1p450
            prod_q = p2
        else
            (0.0 < p2 < Inf) || return dL_raw
            ep = Base.Math.exponent(p2)
            prod_q = ldexp(p2, -ep)
            e_q += ep
        end
    end
    sum_δ = (0.5 * n_var / m_rows) * (log(prod_q) + e_q * _DET_LN2)
    dL_had = max(0.0, dL_raw - sum_δ)
    # Dimension-normalized per-variable mean collapse: preserves simultaneous all-row
    # collapses (e.g. fano #1577, x_i^2 - t = 0) at exact multiplicity m >= 1/2
    # while dividing smooth O(n_var) drift by n_var.
    dL_avg = max(0.0, dL_raw / n_var)
    # Fast skip when all row ratios lie in a tight band (guaranteed zero outlier)
    if q_max <= 1.35 * q_min
        return max(dL_had, dL_avg)
    end
    # Zero-alloc insertion sort on raw ratios q_i (ln is strictly monotonic)
    @inbounds for i = 2:m_rows
        v = buf[i]
        j = i - 1
        while j >= 1 && buf[j] > v
            buf[j + 1] = buf[j]
            j -= 1
        end
        buf[j + 1] = v
    end
    # Compare top 1-2 rows against the upper-quartile bulk (m_rows >= 8) or median (5..7)
    # so smooth O(sqrt(log m)) variation across high-n sparse rows does not false-trigger,
    # while 1-2 vanishing rows (A3, A4, steiner #2894) remain exact.
    q_ref = m_rows >= 8 ? buf[(3 * m_rows) >>> 2] : buf[(m_rows + 1) >>> 1]
    q1 = buf[m_rows]
    out1 = q1 > 1.35 * q_ref ? 0.5 * log(q1 / q_ref) : 0.0
    if out1 > 0.0
        q2 = buf[m_rows - 1]
        out2 = q2 > 1.35 * q_ref ? 0.5 * log(q2 / q_ref) : 0.0
        outlier = out1 + (out2 > 0.5 * out1 ? out2 : 0.0)
        return max(dL_had + outlier, dL_avg)
    end
    max(dL_had, dL_avg)
end

# Pre-step exact multiplicity- and dimension-invariant log|det J| cap (runs BEFORE
# proposing h, zero wasted LU, zero log calls on ~95% of steps).
# Caps only when step > 0.78 * a_est with cap = 0.72 * a_est and algebraic multiplicity floor m >= 1/2.
function _det_step_cap(st, step::Float64, rules::RegularPathOptions)
    p = st.history
    if p === nothing || !rules.det_slope || !p.det_has_past || !p.det_has_curr || !(p.last_h > 0.0)
        p !== nothing && (p.det_cap_active = false)
        return step
    end
    p.det_cap_active = false
    # Fast zero-log exit: |det J| did not shrink by >22% on the last accepted step
    r2_drop = _det_ratio2(p.det_past_a2, p.det_past_e, p.det_curr_a2, p.det_curr_e)
    r2_drop > 1.65 || return step
    g1 = p.last_h
    # Mantissas are only rescaled outside a wide safe range. Exponents alone
    # cannot order two determinants, especially after a change of LU backend.
    r2_prev = p.det_has_slope && p.det_g_prev > 0.0 ?
        _det_ratio2(p.det_ppast_a2, p.det_ppast_e, p.det_past_a2, p.det_past_e) : 0.0
    if r2_prev > 1.0
        # Exact zero-log algebraic pre-filters before computing any logarithms:
        # 2*dL1_raw > log1p(g1 / A)  <=>  r2_drop > 1 + g1 / A, and for g1 >= g0
        # accelerating collapse (dL1_raw*g0 > 1.25*dL0_raw*g1) requires r2_drop > r2_prev.
        A = step / 0.78
        r2_drop > 1.0 + g1 / A || return step
        g0 = p.det_g_prev
        if g1 >= g0
            r2_drop > r2_prev || return step
        end
        dL1_raw = 0.5 * log(p.det_past_a2 / p.det_curr_a2) + (p.det_past_e - p.det_curr_e) * _DET_LN2
        dL1_raw > 0.25 || return step
        dL0_raw = 0.5 * log(p.det_ppast_a2 / p.det_past_a2) + (p.det_ppast_e - p.det_past_e) * _DET_LN2
        if dL0_raw > 0.0 && dL1_raw * g0 > 1.25 * dL0_raw * g1
            log_ratio_A = log1p(g1 / A)
            log_ratio_0 = log1p(g0 / (A + g1))
            # Gate Hadamard decomposition behind the raw trigger (~4% of steps instead of ~25%)
            # so healthy high-n steps pay zero row-norm log/sort cost.
            if 2.0 * dL1_raw > log_ratio_A && 2.2 * dL0_raw > log_ratio_0 && dL0_raw * log_ratio_A < dL1_raw * log_ratio_0
                n_var = length(st.x)
                dL1 = (p.had_has_curr && p.had_has_past) ?
                    min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, n_var)) : dL1_raw
                (dL1 > 0.25 && 2.0 * dL1 > log_ratio_A) || return step
                dL0 = (p.had_has_past && p.had_has_ppast) ?
                    min(dL0_raw, _had_effective_dL(dL0_raw, p.had_ppast, p.had_past, p.had_buf, n_var)) : dL0_raw
                (dL0 > 0.0 && dL1 * g0 > 1.25 * dL0 * g1 && 2.2 * dL0 > log_ratio_0 &&
                    dL0 * log_ratio_A < dL1 * log_ratio_0) || return step
                hi = A
                a_min = dL1 > 25.0 ? g1 * exp(-50.0) : g1 / expm1(2.0 * dL1)
                lo = min(0.5 * hi, max(a_min, 1e-300))
                for _ = 1:8
                    mid = sqrt(lo * hi)
                    if dL0 * log1p(g1 / mid) < dL1 * log1p(g0 / (mid + g1))
                        hi = mid
                    else
                        lo = mid
                    end
                end
                cap = 0.72 * max(a_min, sqrt(lo * hi))
                # Only flag danger for mid-path W arming when the estimated singularity
                # is genuinely imminent (<0.45*step ahead with >40% effective collapse).
                p.det_cap_active = (cap < 0.45 * step && dL1 > 0.50)
                return min(step, cap)
            end
        end
    elseif r2_drop > 148.4 || (!p.det_has_slope && r2_drop > 4.0)
        # Sudden >12x effective collapse before two positive slopes exist, or >2x effective
        # drop on step 1 (prevents doubling Δt across a close near-start pinch before slope 2).
        dL1_raw = 0.5 * log(p.det_past_a2 / p.det_curr_a2) + (p.det_past_e - p.det_curr_e) * _DET_LN2
        dL1 = (p.had_has_curr && p.had_has_past) ?
            min(dL1_raw, _had_effective_dL(dL1_raw, p.had_past, p.had_curr, p.had_buf, length(st.x))) : dL1_raw
        if dL1 > 2.5
            cap = 0.5 * g1
            if cap < step
                p.det_cap_active = true
                return cap
            end
        elseif !p.det_has_slope && dL1 > 0.69
            cap = 0.75 * g1
            if cap < step
                return cap
            end
        end
    end
    step
end

# Cold on-demand excess-phase check: called ONLY on the <1% of steps where
# det(J) undergoes a near-180° reversal (`dot < 0 && dot^2 > 0.94 * prod_a2`).
# Zero `atan`/`cos` on 99%+ of steps; exactly cancels steady complex rotation (`A6`).
@noinline function _det_excess_flip_cut(p::_RegularHistory, h::Float64,
        dot::Float64, prod_a2::Float64, r2::Float64)
    im1 = muladd(p.det_curr_r, p.det_trial_i, -p.det_curr_i * p.det_trial_r)
    Δθ1 = atan(im1, dot)
    c_ex = dot / sqrt(prod_a2)
    if p.det_has_past && p.last_h > 0.0 && h > 0.0
        re0 = muladd(p.det_past_r, p.det_curr_r, p.det_past_i * p.det_curr_i)
        im0 = muladd(p.det_past_r, p.det_curr_i, -p.det_past_i * p.det_curr_r)
        Δθ0 = atan(im0, re0)
        c_ex = cos(Δθ1 - (Δθ0 / p.last_h) * h)
    end
    if c_ex < -0.5
        r1 = sqrt(clamp(r2, 1e-16, 1e16))
        t = 1.0 / (1.0 + r1)
        return (clamp(0.75 * t, 0.125, 0.5), true)
    end
    (1.0, c_ex < -0.25)
end

# Post-step determinant check and danger detection for event-driven W arming.
# Zero transcendental calls on 99%+ of steps.
function _det_trial_check(st, h::Float64, n::Int, τ_fwd::Float64, rules::RegularPathOptions)
    p = st.history
    p === nothing && return (1.0, false)
    p.probe_keep_armed = false
    p.probe_pending_arm = false
    p.det_trial_ok && p.det_has_curr || return (1.0, false)
    r2 = _det_ratio2(p.det_trial_a2, p.det_trial_e, p.det_curr_a2, p.det_curr_e)
    dot = muladd(p.det_curr_r, p.det_trial_r, p.det_curr_i * p.det_trial_i)
    prod_a2 = p.det_curr_a2 * p.det_trial_a2
    # Near-180° direct sign flip (>166°, cos < -0.97 -> dot^2 > 0.94 * prod_a2)
    exact_flip = dot < 0.0 && (dot * dot > 0.94 * prod_a2)
    # Dimension-aware |det J| collapse trigger with Hadamard + vanishing-row filtering:
    # det_cap_active handles genuine singular approaches in any dimension n (including n=38 A3);
    # for n >= 5, raw r2 < r2_lo is confirmed by Hadamard effective collapse dL_eff > 1.2 (>3.3x)
    # so smooth O(n) drift on high-dimensional systems (e.g. four_bar n=24) does not false-arm W.
    r2_lo = n <= 4 ? 0.42 : (n <= 12 ? 0.04 : 0.0025)
    drop_danger = if r2 < r2_lo
        if n >= 5 && p.had_has_curr && p.had_has_trial
            dL_raw = -0.5 * log(max(r2, 1e-300))
            dL_raw > 0.45 * n || min(dL_raw, _had_effective_dL(dL_raw, p.had_curr, p.had_trial, p.had_buf, n)) > 1.2
        else
            true
        end
    else
        false
    end
    danger = p.det_cap_active || drop_danger || (τ_fwd <= 1.28e-6 && r2 < (n <= 4 ? 0.50 : 0.16))
    # Catch blind 1-step jumps straight across a fold (even when W is armed, since a fixed
    # O(1)-scale probe W can step over a pinched r << 1 root cluster while local det(J) flips
    # by ~180°). Zero `atan` unless `exact_flip` fires; benign steady complex rotation (`A6`)
    # is cancelled via excess phase `c_ex` and does NOT arm W.
    if exact_flip
        fac, flip_danger = _det_excess_flip_cut(p, h, dot, prod_a2, r2)
        fac < 1.0 && return (fac, true)
        danger |= flip_danger
    end
    if danger && p.probe_armed
        p.probe_keep_armed = true
    end
    (1.0, danger)
end

function _det_commit!(st, h::Float64, rules::RegularPathOptions = _REGULAR_OFF)
    p = st.history
    p === nothing && return
    if p.det_trial_ok
        if p.det_has_curr && h > 0.0
            if p.det_has_past && p.last_h > 0.0
                # Defer log computation to `_det_step_cap` (zero log calls on ~95% of accepted steps!)
                p.det_ppast_a2 = p.det_past_a2
                p.det_ppast_e = p.det_past_e
                p.det_g_prev = p.last_h
                p.det_has_slope = true
            end
            p.det_past_r = p.det_curr_r
            p.det_past_i = p.det_curr_i
            p.det_past_a2 = p.det_curr_a2
            p.det_past_e = p.det_curr_e
            p.det_has_past = true
        end
        p.det_curr_r = p.det_trial_r
        p.det_curr_i = p.det_trial_i
        p.det_curr_a2 = p.det_trial_a2
        p.det_curr_e = p.det_trial_e
        p.det_has_curr = true
        p.last_h = h
        # Rotate Hadamard row-norm-squared history by pointer swap (zero copy, zero alloc)
        if p.had_has_trial
            p.had_ppast, p.had_past, p.had_curr, p.had_trial = p.had_past, p.had_curr, p.had_trial, p.had_ppast
            p.had_has_ppast = p.had_has_past
            p.had_has_past = p.had_has_curr
            p.had_has_curr = true
        else
            p.had_has_ppast = p.had_has_past
            p.had_has_past = p.had_has_curr
            p.had_has_curr = false
        end
    end
    p.had_has_trial = false
    p.det_trial_ok = false
    p.det_iter_k = 0
    nothing
end

# =========================================================================
# Small-radius, adaptive-residual, motion-excess, and retry helpers
# =========================================================================

@inline _small_radius(τ, tol) = τ <= 128tol
@inline _guarded_limit_fwd(step, τ, tol) = τ <= 256tol ? min(step, 0.35τ) : step

# Cancellation in the residual can hide the separation of two roots.
# A smaller step alone cannot recover the missing digits.
function _guarded_residual(τ, opts, X, w)
    EXTENDED_TRACKING && opts.residual === :adaptive && _small_radius(τ, opts.newton_tol) ||
        return false
    @inbounds for i in eachindex(w)
        τ * abs(X[2, i]) <= (128 * opts.newton_tol) * w[i] || return false
    end
    true
end

# The Newton loop already computed the weighted infinity norm. The squared
# correction is at most n * nrm². One coordinate can therefore prove the
# motion large enough to accept, with a factor of two for rounding. Near
# either threshold, keep the full test and its original summation order.
@inline function _regular_excess(x, dx, w, X, tol, nrm)
    bound = 2 * length(w) * nrm^2
    bound <= (64eps())^2 && return false
    @inbounds motion² = abs2((x[1] - X[1, 1]) / w[1])
    motion² > max((128tol)^2, 8^2 * bound) && return false
    _regular_excess(x, dx, w, X, tol)
end

function _regular_excess(x, dx, w, X, tol)
    correction² = movement² = 0.0
    @inbounds for i in eachindex(w)
        correction² += abs2(dx[i] / w[i])
        movement² += abs2((x[i] - X[1, i]) / w[i])
    end
    divisor = movement² <= (128tol)^2 ? 64^2 : 8^2
    correction² > (64eps())^2 && correction² > movement² / divisor
end

@inline function _regular_history!(st)
    st.history === nothing && (st.history = _RegularHistory())
    st.history::_RegularHistory
end

function _regular_retry!(st, factor, h)
    st.Δt = h * factor
    st.rejected += 1
    st.successes = 0
    st.clean_steps = 0
    nothing
end

# =========================================================================
# Nonlinear remainder W probe (first-step and event-driven triggered)
# =========================================================================

const _PROBE_DIR = ComplexF64[0.125 * cis(2.4 * k) for k in 1:128]
@inline _probe_dir(i) = i <= 128 ? _PROBE_DIR[i] : 0.125 * cis(2.4 * i)
@inline _has_probe(st) = st.history !== nothing && !isempty(st.history.signature)

function _freeze_probe!(st, w)
    p = _regular_history!(st)
    p.fixed === nothing && (p.fixed = _FixedProbe(Float64[], ComplexF64[]))
    f = p.fixed::_FixedProbe
    copyto!(resize!(f.scale, length(w)), w)
    resize!(f.trial, length(w))
    nothing
end

@inline function _fixed_probe(st)
    p = st.history
    p === nothing || p.fixed === nothing || isempty(p.fixed.scale) ? nothing : p.fixed
end

@inline function _probe_scale(st, w)
    f = _fixed_probe(st)
    f === nothing ? w : f.scale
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
    nothing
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
    !is_init && isfinite(cross) && 1e-24 < aa < Inf && 1e-24 < bb < Inf || return false
    if st.accepted == 0
        return cross < 0 || reversed
    end
    cross < -0.5 * sqrt(aa) * sqrt(bb) || reversed_strong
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
    false
end

# Zero-closure batch probe helpers (eliminates closure allocation inside @nospecializeinfer).
function _probe_test_batch!(st, w, is_init::Bool, u::AbstractMatrix{Float64},
        d::AbstractMatrix{Float64}, lane::Int, nw::Int, arm_only::Bool = false)
    if arm_only
        f = _fixed_probe(st)
        if f === nothing
            _freeze_probe!(st, w)
            f = _fixed_probe(st)
        end
        ws = f.scale
        li = lane + nw
        @inbounds for i in eachindex(ws)
            z = ComplexF64(u[lane, i] - d[lane, i], u[li, i] - d[li, i])
            f.trial[i] = z / ws[i] - _probe_dir(i)
        end
        p = _regular_history!(st)
        resize!(p.signature, length(ws))
        p.probe_pending_arm = true
        return false
    end
    f = _fixed_probe(st)
    ws = _probe_scale(st, w)
    is_init || _has_probe(st) || return false
    p = _regular_history!(st)
    a = p.signature
    is_init && resize!(a, length(ws))
    length(a) == length(ws) || throw(DimensionMismatch("invalid branch probe"))
    cross = aa = bb = 0.0
    reversed = false
    reversed_strong = false
    li = lane + nw
    @inbounds for i in eachindex(ws)
        v = _probe_dir(i)
        zval = ComplexF64(u[lane, i] - d[lane, i], u[li, i] - d[li, i])
        b = zval / ws[i] - v
        if is_init
            a[i] = b
        else
            f === nothing || (f.trial[i] = b)
            dot = real(conj(a[i]) * b)
            au, az = abs2(a[i]), abs2(b)
            cross += dot
            aa += au
            bb += az
            if dot < 0 && min(au, az) > abs2(v)
                reversed = true
                reversed_strong |= min(au, az) > 1.0 && dot * dot > 0.5625 * au * az
            end
        end
    end
    !is_init && isfinite(cross) && 1e-24 < aa < Inf && 1e-24 < bb < Inf || return false
    if st.accepted == 0
        return cross < 0 || reversed
    end
    cross < -0.5 * sqrt(aa) * sqrt(bb) || reversed_strong
end

# Zero-closure single-lane probe comparison (for sparse mid-path triggered probes).
function _probe_test_scalar_lane!(st, w, u::Vector{ComplexF64},
        d::AbstractMatrix{Float64}, lane::Int, nw::Int, arm_only::Bool = false)
    if arm_only
        f = _fixed_probe(st)
        if f === nothing
            _freeze_probe!(st, w)
            f = _fixed_probe(st)
        end
        ws = f.scale
        li = lane + nw
        @inbounds for i in eachindex(ws)
            ui = u[i]
            z = ComplexF64(real(ui) - d[lane, i], imag(ui) - d[li, i])
            f.trial[i] = z / ws[i] - _probe_dir(i)
        end
        p = _regular_history!(st)
        resize!(p.signature, length(ws))
        p.probe_pending_arm = true
        return false
    end
    f = _fixed_probe(st)
    ws = _probe_scale(st, w)
    _has_probe(st) || return false
    p = _regular_history!(st)
    a = p.signature
    length(a) == length(ws) || throw(DimensionMismatch("invalid branch probe"))
    cross = aa = bb = 0.0
    reversed = false
    reversed_strong = false
    li = lane + nw
    @inbounds for i in eachindex(ws)
        v = _probe_dir(i)
        ui = u[i]
        zval = ComplexF64(real(ui) - d[lane, i], imag(ui) - d[li, i])
        b = zval / ws[i] - v
        f === nothing || (f.trial[i] = b)
        dot = real(conj(a[i]) * b)
        au, az = abs2(a[i]), abs2(b)
        cross += dot
        aa += au
        bb += az
        if dot < 0 && min(au, az) > abs2(v)
            reversed = true
            reversed_strong |= min(au, az) > 1.0 && dot * dot > 0.5625 * au * az
        end
    end
    isfinite(cross) && 1e-24 < aa < Inf && 1e-24 < bb < Inf || return false
    if st.accepted == 0
        return cross < 0 || reversed
    end
    cross < -0.5 * sqrt(aa) * sqrt(bb) || reversed_strong
end

@noinline function _remember_probe!(T, st)
    p = _regular_history!(st)
    d = p.update
    resize!(d, length(T.w))
    copyto!(d, T.Δx)
    T.rung[] <= F64_DD_RESIDUAL && copyto!(T.ẋ, T.x̂)
    nothing
end

@noinline function _scalar_probe!(T, st, is_init::Bool, arm_only::Bool = false)
    is_init || arm_only || _has_probe(st) || return false
    d = is_init ? T.Δx : _regular_history!(st).update
    length(d) == length(T.w) || return false
    H = unwrap_homotopy(T.homotopy)
    if T.rung[] > F64_DD_RESIDUAL
        B = T.rung[] == DOUBLE_DOUBLE ? dd_buffer(T) : qd_buffer(T)
        return _extended_probe!(T, st, is_init, H.F, B, d, arm_only)
    end
    p = _is_solver_homotopy(T.homotopy) ? T.seg.param.pt : T.seg.pt
    arm_only && _fixed_probe(st) === nothing && _freeze_probe!(st, T.w)
    scale = _probe_scale(st, T.w)
    @inbounds for i in eachindex(T.w)
        y = is_init ? st.x[i] : T.ẋ[i]
        T.ẋ[i] = y + scale[i] * _probe_dir(i)
    end
    ModelKit.evaluate!(T.u, H.F, T.ẋ, p)
    LinearAlgebra.ldiv!(T.ẋ, T.LU, T.u)
    st.solves += 1
    if arm_only
        return _probe_arm_store!(st, T.w, i -> T.ẋ[i] - d[i])
    end
    _probe_test!(st, T.w, is_init, i -> T.ẋ[i] - d[i])
end

@noinline function _extended_probe!(T, st, is_init::Bool, F, B, d, arm_only::Bool = false)
    z = similar(B.x)
    arm_only && _fixed_probe(st) === nothing && _freeze_probe!(st, T.w)
    scale = _probe_scale(st, T.w)
    @inbounds for i in eachindex(T.w)
        y = is_init ? B.x[i] : B.x̂[i] + d[i]
        z[i] = y + scale[i] * _probe_dir(i)
    end
    ModelKit.evaluate!(B.u, F, z, B.p)
    LinearAlgebra.ldiv!(z, B.LU, B.u)
    st.solves += 1
    if arm_only
        return _probe_arm_store!(st, T.w, i -> ComplexF64(z[i]) - d[i])
    end
    _probe_test!(st, T.w, is_init, i -> ComplexF64(z[i]) - d[i])
end
