# Unified Positive-Dimensional Branch Probe (`WP-A4`):
# Replaces all four scattered positive-dimensional checks (`_is_positive_dim_tangent`,
# `_chart_boundary_is_positive_dim`, `_is_semiregular_positive_dim!`, and
# `_probe_embedded_positive_dim!`) with ONE scale-invariant algebraic engine:
#
#   1. Perturb along deterministic equilibrated kernel directions at two incommensurate
#      distances `(ε₁, ε₂) = (1e-2, 2.718281828e-2)` (fallback `(1e-3, 2.718281828e-3)`).
#   2. Project onto `F = 0` via SVD-form equilibrated Levenberg–Marquardt with DD residuals:
#        Δ_eq = ∑_k (σ_k / (σ_k² + μ)) (u_k* u_eq) v_k,
#        μ = clamp(1e-2 * ‖u_eq‖₂², 1e-24, 1e-6),
#      smoothly inverting O(ε²) emergent transverse singular values without squaring κ(J)
#      or hitting static SVD rank cliffs.
#   3. Macroscopic Tangent Step-Out: whenever any row gradient at `x_p` satisfies
#        ∑_j |∂_j F_i(x_p)| sc_j < 1e-8 * row_ref_i
#      (or `r₀ == 0` at small distance), advance 4 damped tangent continuation steps out to
#      `‖x_p - x*‖_σ ≈ 0.05..0.08` with LM projection at each step, rejecting ultra-high-order
#      approximate curves (e.g. Al-Rashed-Pfister Ex. 5.8 mult-36 with f₃ ~ x^10).
#   4. Local-Displacement Euler Ratio Acceptance: accept `x_p` iff
#        ‖u_dd(x_p)‖_{row_ref} < 1e-12,
#        r_local(x_p; x*) = max_i |F_i(x_p)|_DD / (∑_j |∂_j F_i(x_p)| |x_{p,j} - x*_j|
#                                                   + 1e-30 * row_ref_i) < 1e-8,
#        and d = n_free - rank_eq(J(x_p)) ≥ 1,
#      returning `(true, d, x_p)`.

struct _DDProbeExtEval
    ev_dd::ModelKit.Interpreter{Vector{ComplexDF64}}
    p_dd::Union{Nothing, Vector{ComplexDF64}}
    r_dd::Union{Nothing, Vector{Float64x2}}
    d_dd::Union{Nothing, Vector{Float64x2}}
    x_tmp::Vector{ComplexDF64}
end
function (f::_DDProbeExtEval)(u_out::Vector{ComplexDF64}, x_in::Vector{ComplexDF64})
    if f.r_dd === nothing
        ModelKit.execute!(u_out, f.ev_dd, x_in, f.p_dd)
        return u_out
    end
    d_dd, r_dd, x_tmp = f.d_dd::Vector{Float64x2}, f.r_dd::Vector{Float64x2}, f.x_tmp
    @inbounds for j in eachindex(x_in)
        x_tmp[j] = d_dd[j] * x_in[j]
    end
    ModelKit.execute!(u_out, f.ev_dd, x_tmp, f.p_dd)
    @inbounds for i in eachindex(u_out)
        u_out[i] = r_dd[i] * u_out[i]
    end
    return u_out
end

struct _DDProbeEval
    ext::_DDProbeExtEval
    x_dd::Vector{ComplexDF64}
    u_dd::Vector{ComplexDF64}
end
function (f::_DDProbeEval)(u_out::Vector{ComplexF64}, x::Vector{ComplexF64})
    x_dd, u_dd = f.x_dd, f.u_dd
    @inbounds for j in eachindex(x)
        x_dd[j] = ComplexDF64(x[j])
    end
    f.ext(u_dd, x_dd)
    @inbounds for i in eachindex(u_out)
        u_out[i] = ComplexF64(u_dd[i])
    end
    return u_out
end

struct _OpaqueProbeEval{F, Q}
    F_t::F
    q_t::Q
end
function (f::_OpaqueProbeEval)(u_out::Vector{ComplexF64}, x::Vector{ComplexF64})
    ModelKit.evaluate!(u_out, f.F_t, x, f.q_t)
    return u_out
end

# Build `(eval_dd!, eval_dd_ext!)` callables for any target evaluator `F_t`
# (`InterpretedSystem`, `Scaled` wrapper, or opaque fallback).
@native_nospecializeinfer @noinline function _make_dd_eval_pair(
        @nospecialize(F_t),
        @nospecialize(q_t::Union{Nothing, AbstractVector{ComplexF64}})
    )
    sc = batch_scaling(F_t)
    base_F = sc === nothing ? F_t : batch_eval_system(F_t)
    if !(base_F isa ModelKit.InterpretedSystem)
        return (_OpaqueProbeEval(F_t, q_t), nothing)
    end
    ev_dd = ModelKit.tapes(base_F.cache, Vector{ComplexDF64}).eval
    m, n = size(base_F)
    p_dd = q_t === nothing ? nothing : ComplexDF64.(q_t)
    r_dd = sc === nothing ? nothing : Float64x2.(sc[1])
    d_dd = sc === nothing ? nothing : Float64x2.(sc[2])
    x_tmp = sc === nothing ? ComplexDF64[] : Vector{ComplexDF64}(undef, n)
    eval_dd_ext! = _DDProbeExtEval(ev_dd, p_dd, r_dd, d_dd, x_tmp)
    eval_dd! = _DDProbeEval(eval_dd_ext!, Vector{ComplexDF64}(undef, n), Vector{ComplexDF64}(undef, m))
    (eval_dd!, eval_dd_ext!)
end
_make_dd_eval_fn(F_t, q_t) = _make_dd_eval_pair(F_t, q_t)[1]
_make_dd_eval_ext_fn(F_t, q_t) = _make_dd_eval_pair(F_t, q_t)[2]

# Equilibrate `J_eq` (M × n_free) and optional `u_eq` (M) at `x_cur` against `row_ref` and `σ`.
# Returns `(res_inf, u_norm2)` where `res_inf = max_i |u_eq[i]|`, `u_norm2 = ∑_i |u_eq[i]|²`.
function _probe_equilibrate!(
        J_eq::Matrix{ComplexF64}, u_eq::Union{Nothing, Vector{ComplexF64}},
        sc_cur::Vector{Float64}, J::Matrix{ComplexF64}, u::Vector{ComplexF64},
        x_cur::Vector{ComplexF64}, σ::AbstractVector{Float64},
        row_ref::AbstractVector{Float64}, R::Vector{Int}
    )
    M, n = size(J)
    n_free = length(R)
    @inbounds for j in 1:n
        sc_cur[j] = max(abs(x_cur[j]), σ[j], floatmin())
    end
    res_inf = 0.0
    u_norm2 = 0.0
    @inbounds for i in 1:M
        rm = row_ref[i]
        for j in 1:n
            a = abs(J[i, j]) * sc_cur[j]
            a > rm && (rm = a)
        end
        if rm > 0.0 && isfinite(rm)
            inv_rm = inv(rm)
            for k in 1:n_free
                j = R[k]
                J_eq[i, k] = J[i, j] * sc_cur[j] * inv_rm
            end
            if u_eq !== nothing
                ue = u[i] * inv_rm
                u_eq[i] = ue
                au = abs(ue)
                au > res_inf && (res_inf = au)
                u_norm2 += abs2(ue)
            end
        else
            for k in 1:n_free
                J_eq[i, k] = zero(ComplexF64)
            end
            if u_eq !== nothing
                au = abs(u[i])
                if au > 0.0
                    u_eq[i] = ComplexF64(Inf)
                    res_inf = Inf
                    u_norm2 = Inf
                else
                    u_eq[i] = zero(ComplexF64)
                end
            end
        end
    end
    return res_inf, u_norm2
end

# Equilibrated relative residual `max_i |u[i]| / max(row_ref[i], max_j |J[i,j]| * sc[j])`
function _probe_rel_residual(
        u::Vector{ComplexF64}, J::Matrix{ComplexF64},
        x_cur::Vector{ComplexF64}, σ::AbstractVector{Float64},
        row_ref::AbstractVector{Float64}
    )
    M, n = size(J)
    res = 0.0
    @inbounds for i in 1:M
        rm = row_ref[i]
        for j in 1:n
            a = abs(J[i, j]) * max(abs(x_cur[j]), σ[j], floatmin())
            a > rm && (rm = a)
        end
        au = abs(u[i])
        r = rm > 0.0 ? au / rm : (au > 0.0 ? Inf : 0.0)
        r > res && (res = r)
    end
    return res
end

# Local-displacement Euler ratio:
#   max_i |u_dd[i]| / (∑_j |∂_j F_i(x_p)| * |x_{p,j} - x*_j| + 1e-30 * row_ref_i)
# plus check whether any row still has tiny gradient `∑_j |∂_j F_i(x_p)| * sc0_j < 1e-8 * row_ref_i`
# and whether every row exceeding `1e-8` is purely Float64-level quantization noise on a
# transverse equation (`au ≤ 1e-14 * grad_sc && denom ≤ 1e-12 * grad_sc`).
function _probe_local_euler(
        u::Vector{ComplexF64}, J::Matrix{ComplexF64},
        x_p::Vector{ComplexF64}, x_star::AbstractVector{ComplexF64},
        sc0::Vector{Float64}, row_ref::AbstractVector{Float64}
    )
    M, n = size(J)
    r_local = 0.0
    has_tiny_grad = false
    only_f64_transverse = true
    @inbounds for i in 1:M
        denom = 0.0
        grad_sc = 0.0
        for j in 1:n
            aj = abs(J[i, j])
            denom += aj * abs(x_p[j] - x_star[j])
            grad_sc += aj * sc0[j]
        end
        rr = row_ref[i]
        if rr > 0.0 && grad_sc < 1.0e-8 * rr
            has_tiny_grad = true
        end
        au = abs(u[i])
        if au == 0.0 || (grad_sc > 0.0 && au ≤ 1.0e-25 * grad_sc)
            continue
        end
        d_eff = denom + 1.0e-30 * max(rr, floatmin())
        ri = au / d_eff
        ri > r_local && (r_local = ri)
        if ri ≥ 1.0e-8
            if !(
                    grad_sc > 0.0 && grad_sc ≥ 1.0e-6 * rr &&
                        au ≤ 1.0e-14 * grad_sc && denom ≤ 1.0e-12 * grad_sc
                )
                only_f64_transverse = false
            end
        end
    end
    return r_local, has_tiny_grad, only_f64_transverse
end

# Mixed-precision DD transverse verification: when `_probe_local_euler` fails ONLY on
# Float64-quantized transverse rows (`|u_i| ≤ 1e-14 * grad_sc`, `denom ≤ 1e-12 * grad_sc`),
# run up to 5 mixed-precision iterative refinement steps in `ComplexDF64` using the already
# computed equilibrated SVD `Fsvd_p`. A true positive-dimensional transverse equation (e.g.
# `hesse_cubic`) drops to `≤ 1e-25 * grad_sc` (~1e-32), whereas a 1-ULP perturbed curve (e.g.
# `copositivity_hidden_circle_ex41` where Arb certifies regular roots) stays stuck at ~1e-17.
@native_nospecializeinfer @noinline function _probe_dd_transverse_ok!(
        @nospecialize(eval_dd_ext!), x_p::Vector{ComplexF64},
        x_star::AbstractVector{ComplexF64}, J::Matrix{ComplexF64},
        σ::AbstractVector{Float64}, row_ref::AbstractVector{Float64},
        sc0::Vector{Float64}, sc_cur::Vector{Float64}, R::Vector{Int},
        @nospecialize(Fsvd_p), r_p::Int
    )
    M, n = size(J)
    n_free = length(R)
    k_max = min(r_p, length(Fsvd_p.S), n_free - 1)
    k_max ≥ 1 || return false
    smax = Fsvd_p.S[1]
    (isfinite(smax) && smax > 0.0) || return false

    inv_rm = Vector{Float64}(undef, M)
    @inbounds for i in 1:M
        rm = row_ref[i]
        for j in 1:n
            a = abs(J[i, j]) * sc_cur[j]
            a > rm && (rm = a)
        end
        inv_rm[i] = (rm > 0.0 && isfinite(rm)) ? inv(rm) : 0.0
    end

    x_dd = ComplexDF64[ComplexDF64(x_p[j]) for j in 1:n]
    u_dd = Vector{ComplexDF64}(undef, M)
    u_eq = Vector{ComplexF64}(undef, M)
    Δ_eq = Vector{ComplexF64}(undef, n_free)
    eval_dd_ext!(u_dd, x_dd)
    all(isfinite, u_dd) || return false

    for _ in 1:5
        res_dd = 0.0
        @inbounds for i in 1:M
            ue = ComplexF64(u_dd[i]) * inv_rm[i]
            u_eq[i] = ue
            au = abs(ue)
            au > res_dd && (res_dd = au)
        end
        res_dd < 1.0e-26 && break
        _svd_lm_step!(Δ_eq, Fsvd_p, u_eq, k_max, 1.0e-12 * smax, 0.0)
        all(isfinite, Δ_eq) || return false
        # Guard against large jumps: refinement of Float64 noise must stay ≤ 1e-11 * sc0
        step_sc = 0.0
        @inbounds for k in 1:n_free
            j = R[k]
            a = abs(sc_cur[j] * Δ_eq[k]) / sc0[j]
            a > step_sc && (step_sc = a)
        end
        step_sc ≤ 1.0e-11 || return false
        @inbounds for k in 1:n_free
            j = R[k]
            x_dd[j] -= ComplexDF64(sc_cur[j] * Δ_eq[k])
        end
        eval_dd_ext!(u_dd, x_dd)
        all(isfinite, u_dd) || return false
    end

    # Re-evaluate strict local-Euler ratio directly on DD residual `u_dd`
    r_local_dd = 0.0
    @inbounds for i in 1:M
        au = Float64(abs(u_dd[i]))
        denom = 0.0
        grad_sc = 0.0
        for j in 1:n
            aj = abs(J[i, j])
            denom += aj * Float64(abs(x_dd[j] - ComplexDF64(x_star[j])))
            grad_sc += aj * sc0[j]
        end
        rr = row_ref[i]
        if au == 0.0 || (grad_sc > 0.0 && au ≤ 1.0e-25 * grad_sc)
            continue
        end
        d_eff = denom + 1.0e-30 * max(rr, floatmin())
        ri = au / d_eff
        ri > r_local_dd && (r_local_dd = ri)
    end
    r_local_dd < 1.0e-8
end

# SVD-form equilibrated Levenberg–Marquardt projection onto F = 0 restricted to `R` (with DD
# residuals). Never squares κ(J_eq) and smoothly inverts O(ε²) emergent singular values.
@native_nospecializeinfer @noinline function _probe_lm_project!(
        x_cur::Vector{ComplexF64},
        @nospecialize(F_eval), @nospecialize(eval_dd_fn!),
        @nospecialize(q::Union{Nothing, AbstractVector{ComplexF64}}),
        @nospecialize(σ::AbstractVector{Float64}), @nospecialize(row_ref::AbstractVector{Float64}),
        sc0::Vector{Float64}, R::Vector{Int}, max_step_sc::Float64,
        u::Vector{ComplexF64}, J::Matrix{ComplexF64},
        J_eq::Matrix{ComplexF64}, u_eq::Vector{ComplexF64},
        sc_cur::Vector{Float64}, Δ_eq::Vector{ComplexF64},
        x_try::Vector{ComplexF64}; max_iters::Int = 28
    )
    M, n = size(J)
    n_free = length(R)
    svd_w = LA.get_svd_workspace(M, n_free)
    stagnant = 0
    for iter in 1:max_iters
        ModelKit.evaluate_and_jacobian!(u, J, F_eval, x_cur, q)
        if iter ≥ 2
            eval_dd_fn!(u, x_cur)
        end
        (all(isfinite, u) && all(isfinite, J)) || return false
        res_before, u_norm2 = _probe_equilibrate!(J_eq, u_eq, sc_cur, J, u, x_cur, σ, row_ref, R)
        isfinite(res_before) || return false
        if iter == 1 && res_before < 1.0e-8
            eval_dd_fn!(u, x_cur)
            all(isfinite, u) || return false
            res_before, u_norm2 = _probe_equilibrate!(J_eq, u_eq, sc_cur, J, u, x_cur, σ, row_ref, R)
        end
        res_before < 1.0e-26 && return true
        Fsvd = LA.svd!(svd_w, J_eq)
        smax = isempty(Fsvd.S) ? 0.0 : Fsvd.S[1]
        (isfinite(smax) && smax > 0.0) || return res_before < 1.0e-13

        # Cap at `n_free - 1` singular values so LM smoothly inverts all transverse
        # directions (including O(ε²) emergent SVs) without collapsing along the trailing
        # branch tangent back to an embedded pinch point x* (e.g. cyclic-4, rank-0 curves).
        k_max = min(length(Fsvd.S), n_free - 1)
        k_max ≥ 1 || return res_before < 1.0e-13
        μ = clamp(1.0e-2 * u_norm2, 1.0e-28, 1.0e-6)
        _svd_lm_step!(Δ_eq, Fsvd, u_eq, k_max, 1.0e-13 * smax, μ)
        all(isfinite, Δ_eq) || return false

        step_sc = 0.0
        @inbounds for k in 1:n_free
            j = R[k]
            a = abs(sc_cur[j] * Δ_eq[k]) / sc0[j]
            a > step_sc && (step_sc = a)
        end
        scale_step = step_sc > max_step_sc ? max_step_sc / step_sc : 1.0
        step_sc *= scale_step

        accepted = false
        res_new = res_before
        for α in (scale_step, 0.5 * scale_step, 0.25 * scale_step)
            copyto!(x_try, x_cur)
            @inbounds for k in 1:n_free
                j = R[k]
                x_try[j] -= α * sc_cur[j] * Δ_eq[k]
            end
            if iter ≥ 2 || res_before < 1.0e-8
                eval_dd_fn!(u, x_try)
            else
                ModelKit.evaluate!(u, F_eval, x_try, q)
            end
            all(isfinite, u) || continue
            res_after = _probe_rel_residual(u, J, x_try, σ, row_ref)
            if res_after < res_before || res_after < 1.0e-26
                copyto!(x_cur, x_try)
                accepted = true
                res_new = res_after
                if res_after < 1.0e-26 && step_sc * (α / scale_step) < 1.0e-14
                    return true
                end
                break
            end
        end
        accepted || return res_before < 1.0e-12
        # Abort LM early on isolated 0D roots when residual stagnates above 1e-8
        if res_new > 1.0e-8 && res_new > 0.85 * res_before
            stagnant += 1
            stagnant ≥ 4 && return false
        else
            stagnant = 0
        end
    end
    true
end

# Compute equilibrated rank on free variables `R` (with fine-gap refinement when `r_p ≤ r0`
# so emergent O(ε) singular values at an embedded pinch are recognized accurately).
function _probe_rank_and_nullspace(J_eq::Matrix{ComplexF64}, corank_tol::Float64, r0::Int)
    n_free = size(J_eq, 2)
    Fsvd = LA.svd(J_eq)
    smax = isempty(Fsvd.S) ? 0.0 : Fsvd.S[1]
    if !isfinite(smax) || smax ≤ 1.0e-6
        return (0, n_free, Fsvd)
    end
    sv = Fsvd.S
    r = count(s -> s > corank_tol * smax, sv)
    if r ≤ r0
        tol_fine = min(corank_tol, 1.0e-9)
        r_fine = count(s -> s > tol_fine * smax, sv)
        if r < r_fine < n_free && r_fine < length(sv) &&
                sv[r_fine + 1] ≤ 1.0e-13 * smax &&
                sv[r_fine + 1] ≤ 1.0e-7 * sv[r_fine]
            r = r_fine
        end
    end
    return (r, n_free - r, Fsvd)
end

function _probe_null_proj(V::AbstractMatrix{ComplexF64}, col0::Int, d::Int, dir::Vector{ComplexF64})
    n_free = size(V, 1)
    v = zeros(ComplexF64, n_free)
    @inbounds for k in 1:d
        col = col0 + k
        c = zero(ComplexF64)
        for i in 1:n_free
            c += conj(V[i, col]) * dir[i]
        end
        for i in 1:n_free
            v[i] += V[i, col] * c
        end
    end
    return v
end

function _probe_null_comb(V::AbstractMatrix{ComplexF64}, col0::Int, d::Int, w::Vector{ComplexF64})
    n_free = size(V, 1)
    v = zeros(ComplexF64, n_free)
    @inbounds for k in 1:d
        col = col0 + k
        wk = w[k]
        for i in 1:n_free
            v[i] += V[i, col] * wk
        end
    end
    return v
end

# Project `dir_raw` (length `n_free`) onto the trailing `d` right singular vectors of `Fsvd`,
# falling back to a deterministic generic unit vector in that nullspace if orthogonal.
function _probe_aligned_tangent(Fsvd, d::Int, dir_raw::Vector{ComplexF64}, n_free::Int)
    if d == n_free
        vn = LinearAlgebra.norm(dir_raw)
        if isfinite(vn) && vn > 0.0
            return dir_raw ./ vn
        end
        inv_sn = inv(sqrt(Float64(n_free)))
        return ComplexF64[cis(1.234567 * k + 0.713 * k * k) * inv_sn for k in 1:n_free]
    end
    col0 = n_free - d
    v = _probe_null_proj(Fsvd.V, col0, d, dir_raw)
    vn = LinearAlgebra.norm(v)
    if isfinite(vn) && vn > 1.0e-12
        return v ./ vn
    end
    w = ComplexF64[cis(1.234567 * k + 0.713 * k * k) for k in 1:d]
    v2 = _probe_null_comb(Fsvd.V, col0, d, w)
    v2n = LinearAlgebra.norm(v2)
    return (isfinite(v2n) && v2n > 0.0) ? (v2 ./ v2n) : nothing
end

@native_nospecializeinfer @noinline function _probe_verify_point!(
        x_p::Vector{ComplexF64},
        @nospecialize(x_star::AbstractVector{ComplexF64}),
        @nospecialize(F_eval), @nospecialize(eval_dd_fn!), @nospecialize(eval_dd_ext!),
        @nospecialize(q::Union{Nothing, AbstractVector{ComplexF64}}),
        @nospecialize(σ::AbstractVector{Float64}), @nospecialize(row_ref::AbstractVector{Float64}),
        sc0::Vector{Float64}, R::Vector{Int}, corank_tol::Float64, r0::Int,
        u::Vector{ComplexF64}, J::Matrix{ComplexF64},
        J_eq::Matrix{ComplexF64}, sc_cur::Vector{Float64}
    )
    ModelKit.evaluate_and_jacobian!(u, J, F_eval, x_p, q)
    eval_dd_fn!(u, x_p)
    (all(isfinite, u) && all(isfinite, J)) || return (false, 0, true, nothing)
    res_p = _probe_rel_residual(u, J, x_p, σ, row_ref)
    res_p < 1.0e-12 || return (false, 0, true, nothing)
    r_local, has_tiny_grad, only_f64_transverse =
        _probe_local_euler(u, J, x_p, x_star, sc0, row_ref)
    if r_local ≥ 1.0e-8 && !(only_f64_transverse && eval_dd_ext! !== nothing)
        return (false, 0, has_tiny_grad, nothing)
    end
    _probe_equilibrate!(J_eq, nothing, sc_cur, J, u, x_p, σ, row_ref, R)
    r_p, d_p, Fsvd_p = _probe_rank_and_nullspace(J_eq, corank_tol, r0)
    d_p ≥ 1 || return (false, 0, has_tiny_grad, nothing)
    if r_local ≥ 1.0e-8
        _probe_dd_transverse_ok!(
            eval_dd_ext!, x_p, x_star, J, σ, row_ref, sc0, sc_cur, R,
            Fsvd_p, r_p
        ) || return (false, 0, has_tiny_grad, nothing)
    end
    (true, d_p, has_tiny_grad, Fsvd_p)
end

@native_nospecializeinfer function probe_positive_dim_branch!(
        @nospecialize(F_eval), @nospecialize(eval_dd_fn!),
        @nospecialize(x_star::AbstractVector{ComplexF64}),
        @nospecialize(q::Union{Nothing, AbstractVector{ComplexF64}}),
        @nospecialize(σ::AbstractVector{Float64}),
        @nospecialize(row_ref::AbstractVector{Float64});
        @nospecialize(free_vars::Union{Nothing, Vector{Int}} = nothing),
        corank_tol::Float64 = 1.0e-6,
        @nospecialize(eval_dd_ext! = nothing)
    )
    _probe_positive_dim_branch_impl!(
        F_eval, eval_dd_fn!, x_star, q, σ, row_ref,
        free_vars, corank_tol, eval_dd_ext!
    )
end

@native_nospecializeinfer @noinline function _probe_positive_dim_branch_impl!(
        @nospecialize(F_eval),
        @nospecialize(eval_dd_fn!), @nospecialize(x_star::AbstractVector{ComplexF64}),
        @nospecialize(q), @nospecialize(σ::AbstractVector{Float64}),
        @nospecialize(row_ref::AbstractVector{Float64}), @nospecialize(free_vars),
        corank_tol::Float64, @nospecialize(eval_dd_ext!)
    )
    M, n = size(F_eval)
    R = free_vars === nothing ? collect(1:n) : free_vars
    n_free = length(R)
    n_free ≥ 1 || return (false, 0, ComplexF64[])
    # In full affine space (no fixed boundary coordinates), a 1-var system is positive-dim
    # only if identically zero; require n_free ≥ 2 unless free_vars was restricted.
    (free_vars !== nothing || n_free ≥ 2) || return (false, 0, ComplexF64[])

    x0 = Vector{ComplexF64}(x_star)
    all(isfinite, x0) || return (false, 0, ComplexF64[])
    u = Vector{ComplexF64}(undef, M)
    J = Matrix{ComplexF64}(undef, M, n)
    ModelKit.evaluate_and_jacobian!(u, J, F_eval, x0, q)
    (all(isfinite, u) && all(isfinite, J)) || return (false, 0, ComplexF64[])

    J_eq = Matrix{ComplexF64}(undef, M, n_free)
    u_eq = Vector{ComplexF64}(undef, M)
    sc0 = Vector{Float64}(undef, n)
    sc_cur = Vector{Float64}(undef, n)
    _probe_equilibrate!(J_eq, nothing, sc0, J, u, x0, σ, row_ref, R)
    Fsvd0 = LA.svd(J_eq)
    smax0 = isempty(Fsvd0.S) ? 0.0 : Fsvd0.S[1]
    isfinite(smax0) || return (false, 0, ComplexF64[])
    # In equilibrated coordinates (rows divided by max(row_ref_i, ‖∇F_i‖_sc)), smax0 ≤ 1e-2
    # means every row gradient vanished below 1% of its generic scale (near a rank-0 pinch
    # like perturbed `S_nr`), so treat r0 = 0 and probe generic unit directions.
    r0 = smax0 > 1.0e-2 ? count(s -> s > corank_tol * smax0, Fsvd0.S) : 0
    d0 = n_free - r0
    d0 ≥ 1 || return (false, 0, ComplexF64[])

    # Deterministic candidate kernel directions in ℂ^{n_free}
    probes = Vector{ComplexF64}[]
    if r0 == 0
        # Fast exact witness for high-order non-reduced coordinate lines/planes (e.g.
        # monomial/toric/binomial components where every partial vanishes identically along
        # x_Z = 0): snap tiny coords (< 1e-8 * σ) to zero and test two macroscopic complex
        # offsets |ε| ∈ {1.15, 1.73} (> 1 so no isolated (x - x*)^d zero of any degree d can
        # vanish). Proves dim >= 1 in 2 evaluations without building multi-stage LVZ.
        if n_free ≥ 2
            x_snap = copy(x0)
            has_zero_coord = false
            max_snap = 0.0
            @inbounds for j in 1:n
                aj = abs(x_snap[j])
                if aj < 5.0e-3 * σ[j]
                    x_snap[j] = zero(ComplexF64)
                    has_zero_coord = true
                    rel_j = aj / σ[j]
                    rel_j > max_snap && (max_snap = rel_j)
                end
            end
            if has_zero_coord
                eval_dd_fn!(u, x_snap)
                snap_ok = all(isfinite, u) && _probe_rel_residual(u, J, x_snap, σ, row_ref) < 1.0e-12
                # When snapping coordinates > 1e-8 * σ (high-multiplicity origin approaches like
                # `tmv_sparse_3var_2352`), verify midpoint `0.5*(x0 + x_snap)` also lies inside the
                # rank-0 vanishing basin so a distinct nearby isolated zero is never snapped.
                if snap_ok && max_snap ≥ 1.0e-8
                    x_mid = 0.5 .* (x0 .+ x_snap)
                    ModelKit.evaluate_and_jacobian!(u, J, F_eval, x_mid, q)
                    eval_dd_fn!(u, x_mid)
                    snap_ok = all(isfinite, u) && all(isfinite, J) &&
                        _probe_rel_residual(u, J, x_mid, σ, row_ref) < 1.0e-10
                    if snap_ok
                        _probe_equilibrate!(J_eq, nothing, sc_cur, J, u, x_mid, σ, row_ref, R)
                        snap_ok = LinearAlgebra.opnorm(J_eq, 1) ≤ 1.0e-1
                    end
                end
                if snap_ok
                    x_cand = Vector{ComplexF64}(undef, n)
                    coord_dim = 0
                    x_witness = ComplexF64[]
                    for k in 1:n_free
                        jk = R[k]
                        ok_line = true
                        for ε_c in (1.15 * cis(0.713), 1.73 * cis(1.917), 2.31 * cis(-1.13))
                            copyto!(x_cand, x_snap)
                            x_cand[jk] = x_snap[jk] + ε_c * sc0[jk]
                            ModelKit.evaluate_and_jacobian!(u, J, F_eval, x_cand, q)
                            eval_dd_fn!(u, x_cand)
                            if !(
                                    all(isfinite, u) && all(isfinite, J) &&
                                        _probe_rel_residual(u, J, x_cand, σ, row_ref) < 1.0e-12
                                )
                                ok_line = false
                                break
                            end
                        end
                        if ok_line
                            coord_dim += 1
                            isempty(x_witness) && (x_witness = copy(x_cand))
                        end
                    end
                    if coord_dim ≥ 1
                        return (true, coord_dim, x_witness)
                    end
                end
            end
        end
        if n_free == 1
            push!(probes, ComplexF64[1.0 + 0.0im])
            push!(probes, ComplexF64[0.0 + 1.0im])
        else
            inv_sn = inv(sqrt(Float64(n_free)))
            for (pa, pb) in ((1.234567, 0.713), (2.718281, -0.517), (-0.913, 1.414), (0.417, 2.093))
                push!(probes, ComplexF64[cis(pa * k + pb * k * k) * inv_sn for k in 1:n_free])
            end
        end
    elseif d0 == 1
        v = Vector{ComplexF64}(@view Fsvd0.V[:, n_free])
        vn = LinearAlgebra.norm(v)
        (isfinite(vn) && vn > 0.0) || return (false, 0, ComplexF64[])
        v ./= vn
        push!(probes, v)
        push!(probes, im .* v)
    else
        for (pa, pb) in ((1.234567, 0.713), (2.718281, -0.517), (-0.913, 1.414))
            w = ComplexF64[cis(pa * k + pb * k * k) for k in 1:d0]
            v = _probe_null_comb(Fsvd0.V, r0, d0, w)
            vn = LinearAlgebra.norm(v)
            (isfinite(vn) && vn > 0.0) && push!(probes, v ./ vn)
        end
        for k in 0:min(d0 - 1, 3)
            v = Vector{ComplexF64}(@view Fsvd0.V[:, n_free - k])
            vn = LinearAlgebra.norm(v)
            (isfinite(vn) && vn > 0.0) && push!(probes, v ./ vn)
        end
    end

    Δ_eq = Vector{ComplexF64}(undef, n_free)
    x_try = Vector{ComplexF64}(undef, n)
    x_p1 = Vector{ComplexF64}(undef, n)
    x_p2 = Vector{ComplexF64}(undef, n)
    dir_raw = Vector{ComplexF64}(undef, n_free)

    function _step_and_verify!(
            x_dst::Vector{ComplexF64}, x_base::Vector{ComplexF64},
            dir::Vector{ComplexF64}, ε::Float64, max_proj::Float64, d_lo::Float64, d_hi::Float64;
            min_sep::Float64 = 0.0
        )
        copyto!(x_dst, x_base)
        @inbounds for k in 1:n_free
            j = R[k]
            x_dst[j] = x_base[j] + ε * sc0[j] * dir[k]
        end
        _probe_lm_project!(
            x_dst, F_eval, eval_dd_fn!, q, σ, row_ref, sc0, R,
            max_proj, u, J, J_eq, u_eq, sc_cur, Δ_eq, x_try
        ) || return (false, 0.0, 0, false, nothing)
        dist = maximum(k -> abs(x_dst[R[k]] - x0[R[k]]) / sc0[R[k]], 1:n_free)
        (d_lo < dist < d_hi) || return (false, dist, 0, false, nothing)
        if min_sep > 0.0
            sep = maximum(k -> abs(x_dst[R[k]] - x_base[R[k]]) / sc0[R[k]], 1:n_free)
            sep > min_sep || return (false, dist, 0, false, nothing)
        end
        ok, d_v, tiny, Fsvd = _probe_verify_point!(
            x_dst, x0, F_eval, eval_dd_fn!,
            eval_dd_ext!, q, σ, row_ref, sc0, R, corank_tol, r0, u, J, J_eq, sc_cur
        )
        (ok, dist, d_v, tiny, Fsvd)
    end

    for (ε1, ε2) in ((1.0e-2, 2.718281828e-2), (1.0e-3, 2.718281828e-3))
        for v in probes
            ok1, _, d1, tiny1, Fsvd1 = _step_and_verify!(x_p1, x0, v, ε1, 2.0 * ε1, 0.1 * ε1, 50.0 * ε1)
            ok1 || continue

            @inbounds for k in 1:n_free
                j = R[k]
                dir_raw[k] = (x_p1[j] - x0[j]) / sc0[j]
            end
            v2 = _probe_aligned_tangent(Fsvd1, d1, dir_raw, n_free)
            v2 === nothing && continue
            Δε = ε2 - ε1
            ok2, dist2, d2, tiny2, Fsvd2 = _step_and_verify!(
                x_p2, x_p1, v2, Δε, 2.0 * ε2,
                0.1 * ε2, 50.0 * ε2; min_sep = 0.1 * Δε
            )
            ok2 || continue

            x_fin = copy(x_p2)
            d_fin = d2
            # Macroscopic Tangent Step-Out when any row gradient is still tiny or dist2 is small
            if tiny1 || tiny2 || dist2 < 0.025 || (r0 == 0 && dist2 < 0.04)
                x_prev = copy(x_p1)
                x_c = copy(x_p2)
                Fsvd_c, d_c = Fsvd2, d2
                stepout_ok = true
                for ε_step in (0.012, 0.015, 0.018, 0.022)
                    @inbounds for k in 1:n_free
                        j = R[k]
                        dir_raw[k] = (x_c[j] - x_prev[j]) / sc0[j]
                    end
                    vc = _probe_aligned_tangent(Fsvd_c, d_c, dir_raw, n_free)
                    vc === nothing && (stepout_ok = false; break)
                    copyto!(x_prev, x_c)
                    okc, _, dc, _, Fsvdc = _step_and_verify!(
                        x_c, x_prev, vc, ε_step, 3.0 * ε_step,
                        0.2 * ε_step, 2.0
                    )
                    okc || (stepout_ok = false; break)
                    d_c, Fsvd_c = dc, Fsvdc
                end
                stepout_ok || continue
                copyto!(x_fin, x_c)
                d_fin = d_c
            end
            return (true, d_fin, x_fin)
        end
    end
    (false, 0, ComplexF64[])
end

# Convenience wrapper for `Endgame` (uses precomputed `E.row_ref` and target system).
@native_nospecializeinfer @noinline function _probe_endgame_posdim(
        @nospecialize(E::Endgame),
        @nospecialize(y::AbstractVector{ComplexF64});
        corank_tol::Float64 = 1.0e-6
    )
    F_t, q_t = target_system_and_params(E.homotopy)
    eval_dd!, eval_dd_ext! = _make_dd_eval_pair(F_t, q_t)
    probe_positive_dim_branch!(
        F_t, eval_dd!, y, q_t, E.σ, E.row_ref;
        corank_tol, eval_dd_ext!
    )
end

# Compatibility wrapper for `check_regular` (`src/core/endgame/regularity.jl`).
function _is_positive_dim_tangent(
        E::Endgame, y::AbstractVector{ComplexF64},
        sc::AbstractVector{Float64}, J_eq::AbstractMatrix{ComplexF64},
        J_ref::AbstractMatrix{ComplexF64}, ref_ok::Bool
    )
    return _probe_endgame_posdim(E, y; corank_tol = 1.0e-6)[1]
end

# Convenience wrapper for `DeflationCache` (reuses `base.eval_dd`, `base.x_dd`, `base.u_dd`).
function _probe_deflation_posdim!(
        cache::DeflationCache, x_ref::Vector{ComplexF64},
        corank_tol::Float64
    )
    base = cache.stages[()]
    eval_dd!, eval_dd_ext! = _make_stage_dd_eval_fns(base)
    return probe_positive_dim_branch!(
        base.base_F, eval_dd!, x_ref, cache.q, cache.σ, base.row_ref;
        corank_tol, eval_dd_ext!
    )
end

# Run two consecutive DD Newton updates from `x_base + δ * sc * phase` (or `B.x + δ * sc * phase`
# when `x_base === nothing`), returning `(ok, n1, n2)` in `sc`-scaled ∞-norm.
@inline function _dd_newton_pair!(
        T::Tracker, B::Extended, x_base, δ::Float64,
        sc::Vector{Float64}, phase::Vector{ComplexF64}, reg_state::TrackState;
        reuse_at::Bool = true
    )
    n = length(B.x)
    @inbounds for i in 1:n
        pert = ComplexDF64(δ * sc[i] * phase[i])
        B.x[i] = x_base === nothing ? (B.x[i] + pert) : (ComplexDF64(x_base[i]) + pert)
    end
    extended_newton_update!(T, B, B.x, PathTime(0.0), reg_state; reuse_at) || return (false, 0.0, 0.0)
    n1 = 0.0
    @inbounds for i in 1:n
        a = Float64(abs(B.Δx[i])) / sc[i]
        a > n1 && (n1 = a)
        B.x[i] -= B.Δx[i]
    end
    (isfinite(n1) && n1 > 0.0) || return (false, n1, 0.0)
    extended_newton_update!(T, B, B.x, PathTime(0.0), reg_state; reuse_at = true) || return (false, n1, 0.0)
    n2 = 0.0
    @inbounds for i in 1:n
        a = Float64(abs(B.Δx[i])) / sc[i]
        a > n2 && (n2 = a)
    end
    return (isfinite(n2) && n2 > 0.0, n1, n2)
end

# Fast DD homogeneous-contraction gate before committing to 256/512-bit Arb (~4.8 ms/call):
# At any singular root (of ANY corank d ≥ 1 and ANY multiplicity μ ≥ 2), Newton's map is
# degree-1 homogeneous around x*, so Θ(δ) = ‖Δ₂‖/‖Δ₁‖ is scale-invariant across 10,000× δ.
function _dd_linear_singular_check!(E::Endgame, x_in::AbstractVector)
    H, T = E.homotopy, E.tracker
    n = length(x_in)
    smin = Inf
    smax = 0.0
    sc = E.scbuf
    @inbounds for i in 1:n
        ax = abs(ComplexF64(x_in[i]))
        ax > 1.0e4 * E.σ[i] && return false
        si = max(ax, PERTURBATION_FLOOR * T.s[i], floatmin())
        sc[i] = si
        si < smin && (smin = si)
        si > smax && (smax = si)
    end
    (smax > 0.0 && smin ≥ 1.0e-6 * smax) || return false
    B = dd_buffer(T)
    prev_rung = T.rung[]
    set_segment!(T.seg, H, 1, 0)
    T.rung[] = DOUBLE_DOUBLE
    phase = E.phase
    try
        ok1, n1_a, n2_a = _dd_newton_pair!(T, B, x_in, 1.0e-6, sc, phase, E.reg_state; reuse_at = false)
        ok1 || return false
        ok2, n1_b, n2_b = _dd_newton_pair!(T, B, x_in, 1.0e-10, sc, phase, E.reg_state; reuse_at = true)
        ok2 || return false
        Θ1, Θ2 = n2_a / n1_a, n2_b / n1_b
        # Degree-0 homogeneity of Θ(δ) across 10,000× scale shift + tight linear scaling of n1(δ)
        (Θ2 > 1.0e-3 && n1_b ≤ 5.0e-9 && 0.8 ≤ Θ2 / Θ1 ≤ 1.25 && 3.0e-5 ≤ n1_b / n1_a ≤ 3.0e-4) ||
            return false
        # Guard against tightly-clustered simple roots (Δ ≲ 1e-11):
        # 1. Finer perturbation δ₃ = 1e-14 (catches clusters with 1e-14 ≲ Δ ≲ 1e-10)
        ok3, n1_c, n2_c = _dd_newton_pair!(T, B, x_in, 1.0e-14, sc, phase, E.reg_state; reuse_at = true)
        ok3 && n1_c ≤ 5.0e-13 && n2_c < 0.25 * Θ2 * n1_c && return false
        # 2. Unperturbed DD Newton directly from x_in (catches ultra-tight DD clusters Δ ≲ 1e-14)
        @inbounds for i in 1:n
            B.x[i] = ComplexDF64(x_in[i])
        end
        prev_n = Inf
        for k in 1:4
            extended_newton_update!(T, B, B.x, PathTime(0.0), E.reg_state; reuse_at = true) || break
            nk = 0.0
            @inbounds for i in 1:n
                a = Float64(abs(B.Δx[i])) / sc[i]
                a > nk && (nk = a)
                B.x[i] -= B.Δx[i]
            end
            isfinite(nk) || break
            k > 1 && prev_n > 0.0 && nk ≤ 0.1 * prev_n && nk ≤ 1.0e-14 && return false
            if nk ≤ 1.0e-24
                okt, nt1, nt2 = _dd_newton_pair!(
                    T, B, nothing, 1.0e-22, sc, phase, E.reg_state;
                    reuse_at = true
                )
                okt && nt1 ≤ 5.0e-21 && nt2 ≤ 0.1 * nt1 && return false
                break
            end
            prev_n = nk
        end
    finally
        T.rung[] = prev_rung
    end
    return true
end
