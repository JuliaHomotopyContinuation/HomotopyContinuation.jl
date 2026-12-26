# Lightweight zero-compilation evaluator adapter allowing `probe_positive_dim_branch!`
# to probe any intermediate LVZ `DeflationStage` directly (reusing its AD/DD tapes).
struct _StageEvalAdapter
    st::DeflationStage
end
Base.size(a::_StageEvalAdapter) = (a.st.n_eqs, a.st.n_vars)
function ModelKit.evaluate!(u, a::_StageEvalAdapter, x, p = nothing)
    st = a.st
    xv = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
    pv = p isa Vector{ComplexF64} ? p : Vector{ComplexF64}(p)
    ModelKit.execute!(st.u, st.eval_f64, xv, pv)
    copyto!(u, st.u)
    return u
end
function ModelKit.evaluate_and_jacobian!(u, J, a::_StageEvalAdapter, x, p = nothing)
    st = a.st
    xv = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
    pv = p isa Vector{ComplexF64} ? p : Vector{ComplexF64}(p)
    _eval_stage_and_jac!(st, xv, pv)
    copyto!(u, st.u)
    copyto!(J, st.J)
    return nothing
end

# Geometric positive-dimensional branch probe on a polished Stage >= 1 LVZ system `st`.
# Strictly guards against vertical multiplier fibers in λ over an isolated `x*` by requiring
# the witness projection `z_fin[1:n0]` to move away from `z[1:n0]` by `> 1e-5` in `σ`-norm
# AND satisfy the original base equations `F(x_fin) = 0` in DD (`< 1e-10`).
function _probe_stage_posdim!(
        cache::DeflationCache, st::DeflationStage,
        z::Vector{ComplexF64}, p_all::Vector{ComplexF64},
        col_floor::Vector{Float64}, corank_tol::Float64
    )
    n0 = cache.n_orig
    M_st = st.n_eqs
    N_st = st.n_vars
    σ = cache.σ
    base = cache.stages[_EMPTY_DEFLATION_KEY]
    _eval_stage_and_jac!(st, z, p_all)
    _eval_stage_dd_residual!(st, z, p_all)
    res_st = _deflation_rel_residual(st, z, col_floor)
    res_st < 1.0e-10 || return (false, 0, ComplexF64[], res_st)
    x_z = Vector{ComplexF64}(z[1:n0])
    _eval_stage_and_jac!(base, x_z, cache.q)
    _eval_stage_dd_residual!(base, x_z, cache.q)
    res0 = _deflation_rel_residual(base, x_z, σ)
    res0 < 1.0e-10 || return (false, 0, ComplexF64[], res0)

    eval_dd_st!, eval_dd_ext_st! = _make_stage_dd_eval_fns(st, p_all)
    ok_pd, d_pd, z_fin = probe_positive_dim_branch!(
        _StageEvalAdapter(st), eval_dd_st!,
        z, p_all, col_floor, st.row_ref; corank_tol, eval_dd_ext! = eval_dd_ext_st!
    )
    ok_pd || return (false, 0, ComplexF64[], res0)
    x_fin = Vector{ComplexF64}(z_fin[1:n0])
    # Guard against vertical multiplier fibers in λ over an isolated high-multiplicity x*
    # (e.g. spring_2d m=11): require macroscopic x-movement (> 2e-3 in σ-norm), strict DD
    # base residual (< 1e-12), strict base local-Euler ratio (< 1e-8), and base rank drop.
    sigma_reldist(x_fin, x_z, σ) > 2.0e-3 || return (false, 0, ComplexF64[], res0)
    _eval_stage_and_jac!(base, x_fin, cache.q)
    _eval_stage_dd_residual!(base, x_fin, cache.q)
    _deflation_rel_residual(base, x_fin, σ) < 1.0e-12 || return (false, 0, ComplexF64[], res0)
    sc0_b = Float64[max(abs(x_z[j]), σ[j], floatmin()) for j in 1:n0]
    r_loc_b, _, only_f64_b = _probe_local_euler(base.u, base.J, x_fin, x_z, sc0_b, base.row_ref)
    if r_loc_b ≥ 1.0e-8 && !only_f64_b
        return (false, 0, ComplexF64[], res0)
    end
    J_eq_b = Matrix{ComplexF64}(undef, base.n_eqs, n0)
    sc_cur_b = Vector{Float64}(undef, n0)
    R_b = collect(1:n0)
    _probe_equilibrate!(J_eq_b, nothing, sc_cur_b, base.J, base.u, x_fin, σ, base.row_ref, R_b)
    r_b, d_b, Fsvd_b = _probe_rank_and_nullspace(J_eq_b, corank_tol, 0)
    d_b ≥ 1 || return (false, 0, ComplexF64[], res0)
    if r_loc_b ≥ 1.0e-8
        _, eval_dd_ext_b! = _make_stage_dd_eval_fns(base)
        _probe_dd_transverse_ok!(
            eval_dd_ext_b!, x_fin, x_z, base.J, σ, base.row_ref,
            sc0_b, sc_cur_b, R_b, Fsvd_b, r_b
        ) || return (false, 0, ComplexF64[], res0)
    end
    return (true, max(1, min(d_pd, d_b, n0 - 1)), x_fin, res0)
end

# Verify a Gauss-Newton-converged candidate `z_ref` against the original base system in DD
# and (unless already probed or skipped) check for embedded positive-dimensional branches.
function _finalize_deflated_root!(
        cache::DeflationCache, z_ref::Vector{ComplexF64},
        stage::Int, coranks::Vector{Int}, corank_tol::Float64;
        probed_x::Union{Nothing, Vector{ComplexF64}} = nothing,
        probe_posdim::Bool = true
    )
    n0 = cache.n_orig
    x_ref = Vector{ComplexF64}(z_ref[1:n0])
    base = cache.stages[_EMPTY_DEFLATION_KEY]
    _eval_stage_and_jac!(base, x_ref, cache.q)
    _eval_stage_dd_residual!(base, x_ref, cache.q)
    res0 = _deflation_rel_residual(base, x_ref, cache.σ)
    res0 < 1.0e-11 || return nothing
    if !probe_posdim || (probed_x !== nothing && sigma_reldist(x_ref, probed_x, cache.σ) < 1.0e-9)
        return DeflationResult(true, true, x_ref, stage, res0, coranks, 0)
    end
    ok_pd, d_pd, _ = _probe_deflation_posdim!(cache, x_ref, corank_tol)
    return DeflationResult(true, !ok_pd, x_ref, stage, res0, coranks, ok_pd ? d_pd : 0)
end

function _find_vanishing_rows(
        J::Matrix{ComplexF64}, row_ref::Vector{Float64},
        sc::Vector{Float64}, n0::Int, corank_tol::Float64;
        eqs = nothing, skip_ids = nothing
    )
    out = Int[]
    @inbounds for i in 1:length(row_ref)
        skip_ids !== nothing && (eqs[i].id in skip_ids) && continue
        rm = 0.0
        for j in 1:n0
            a = abs(J[i, j]) * sc[j]
            a > rm && (rm = a)
        end
        rm / max(row_ref[i], floatmin()) < corank_tol && push!(out, i)
    end
    return out
end

# Compatibility wrapper delegating to the unified LM + Local-Euler + Step-Out probe
# (`probe_positive_dim_branch!` in `tangent_probe.jl`).
_probe_embedded_positive_dim!(
    cache::DeflationCache, x_ref::Vector{ComplexF64},
    corank_tol::Float64
) = _probe_deflation_posdim!(cache, x_ref, corank_tol)[1]

# Damped Gauss–Newton / SVD-LM on overdetermined (M ≥ N) full-rank deflated stage with DD polish.
function _gauss_newton_stage!(
        st::DeflationStage, z::Vector{ComplexF64},
        p_all::Vector{ComplexF64}, x₀::Vector{ComplexF64}, σ::Vector{Float64},
        col_floor::Vector{Float64};
        max_iters::Int = 15, tol::Float64 = 1.0e-12, max_drift::Float64 = 0.2
    )
    M, N = st.n_eqs, st.n_vars
    n0 = st.n_orig
    x0_scale = max(1.0, maximum(j -> abs(x₀[j]) / σ[j], 1:n0))
    z_cur = copy(z)

    Je = Matrix{ComplexF64}(undef, M, N)
    ue = Vector{ComplexF64}(undef, M)
    sc = Vector{Float64}(undef, N)
    prev_nrm = Inf
    converged = false
    for iter in 1:max_iters
        _eval_stage_and_jac!(st, z_cur, p_all)
        if iter ≥ 3
            _eval_stage_dd_residual!(st, z_cur, p_all)
        end
        all(isfinite, st.u) && all(isfinite, st.J) || return (false, z_cur, Inf)

        # Row- and column-equilibrated QR least squares with SVD-form LM fallback
        _equilibrate_system!(Je, ue, sc, st, z_cur, col_floor)

        Δ_eq = try
            LA.least_squares_solve(LA.least_squares_factor(Je), ue)
        catch
            nothing
        end
        if Δ_eq === nothing || !all(isfinite, Δ_eq)
            Fsvd = LA.svd(Je)
            (isempty(Fsvd.S) || !isfinite(Fsvd.S[1]) || Fsvd.S[1] == 0.0) &&
                return (false, z_cur, Inf)
            μ = clamp(1.0e-2 * sum(abs2, ue), 1.0e-24, 1.0e-6)
            Δ_eq = _svd_lm_step!(Vector{ComplexF64}(undef, N), Fsvd, ue, length(Fsvd.S), 0.0, μ)
        end
        all(isfinite, Δ_eq) || return (false, z_cur, Inf)
        Δ = sc .* Δ_eq

        # Stay inside local basin around x₀
        z_next = z_cur .- Δ
        drift = maximum(j -> abs(z_next[j] - x₀[j]) / σ[j], 1:n0) / x0_scale
        if drift > max_drift
            z_next = z_cur .- 0.25 .* Δ
            drift = maximum(j -> abs(z_next[j] - x₀[j]) / σ[j], 1:n0) / x0_scale
            drift > max_drift && return (false, z_cur, Inf)
            Δ .*= 0.25
        end
        z_cur .= z_next

        step_rel = maximum(j -> abs(Δ[j]) / max(abs(z_cur[j]), col_floor[j]), 1:N)
        if step_rel < tol
            converged = true
            break
        end
        if iter ≥ 6 && step_rel > 0.9 * prev_nrm && step_rel > 1.0e-6
            break
        end
        prev_nrm = step_rel
    end

    # Final verification: check DD residual AND full column rank at converged z_cur
    _eval_stage_and_jac!(st, z_cur, p_all)
    _eval_stage_dd_residual!(st, z_cur, p_all)
    res = _deflation_rel_residual(st, z_cur, col_floor)
    sv_rel, smax, _, _ = _equilibrated_svd(st, z_cur, col_floor)
    full_rank = !isempty(sv_rel) && isfinite(smax) && smax > 1.0e-6 &&
        isfinite(sv_rel[end]) && sv_rel[end] > 1.0e-9
    ok = converged && full_rank && res < 1.0e-10
    return (ok, z_cur, res)
end

# Guarded scale-invariant vanishing-row pre-step (0 new variables):
# For any row with equilibrated gradient norm r_i < corank_tol, append its nonzero first
# partial derivatives ∂f_i/∂x_j (without dropping F₀) for up to 4 passes. Strictly gated on
# base DD residual < 1e-11 and embedded-singularity guard; returns `nothing` on failure so
# caller falls back cleanly to standard LVZ.
function _try_vanishing_row_deflation!(
        cache::DeflationCache, z_init::Vector{ComplexF64},
        x0::Vector{ComplexF64}, d0::Int, corank_tol::Float64
    )
    base = cache.stages[_EMPTY_DEFLATION_KEY]
    n0 = cache.n_orig
    M0 = base.n_eqs
    σ = cache.σ
    sc = Float64[max(abs(z_init[j]), σ[j]) for j in 1:n0]

    van = _find_vanishing_rows(base.J, base.row_ref, sc, n0, corank_tol)
    isempty(van) && return nothing

    vars = ModelKit.variables(base.sys)
    params = ModelKit.parameters(base.sys)
    cur_eqs = copy(
        isempty(ModelKit.definitions(base.sys)) ?
            ModelKit.expressions(base.sys) : ModelKit.inline_defs(base.sys)
    )
    cur_row_ref = copy(base.row_ref)
    seen_ids = Set{Int32}(e.id for e in cur_eqs)
    max_eqs = min(80, max(6 * M0, 48))

    pending = van
    diffed_ids = Set{Int32}()
    z_cur = copy(z_init)
    for pass in 1:5
        prev_len = length(cur_eqs)
        for i in pending
            cur_eqs[i].id in diffed_ids && continue
            push!(diffed_ids, cur_eqs[i].id)
            g = get!(cache.grad_cache, cur_eqs[i].id) do
                ModelKit.symbolic_gradient(cur_eqs[i], vars)
            end
            for j in 1:n0
                length(cur_eqs) ≥ max_eqs && break
                gj = g[j]
                iszero(gj) && continue
                gj.id in seen_ids && continue
                push!(cur_eqs, gj)
                push!(cur_row_ref, cur_row_ref[i] / σ[j])
                push!(seen_ids, gj.id)
            end
            length(cur_eqs) ≥ max_eqs && break
        end
        length(cur_eqs) == prev_len && return nothing

        vkey = Int32[e.id for e in cur_eqs]
        st_v = get!(cache.vanishing_stages, vkey) do
            sys_v = ModelKit.System(copy(cur_eqs), vars, params)
            _make_local_stage(_EMPTY_DEFLATION_KEY, sys_v, n0, UnitRange{Int}[1:length(cur_eqs)], copy(cur_row_ref))
        end
        _eval_stage_and_jac!(st_v, z_cur, cache.q)
        all(isfinite, st_v.J) || return nothing
        sv_v, smax_v, _, sc_v = _equilibrated_svd(st_v, z_cur, σ)
        rank_v = smax_v > 1.0e-6 ? count(>(corank_tol), sv_v) : 0
        d_v = n0 - rank_v
        if d_v == 0
            ok, z_ref, _ = _gauss_newton_stage!(st_v, z_cur, cache.q, x0, σ, σ)
            if ok
                res_fin = _finalize_deflated_root!(cache, z_ref, pass, Int[d0], corank_tol)
                res_fin !== nothing && return res_fin
            end
            # If Gauss-Newton tightened z_cur closer to the root (e.g. linear convergence on
            # (x - 10)^2 before the final vanishing pass), re-check vanishing rows at z_ref.
            if all(isfinite, z_ref)
                x0_scale = max(1.0, maximum(j -> abs(x0[j]) / σ[j], 1:n0))
                if maximum(j -> abs(z_ref[j] - x0[j]) / σ[j], 1:n0) / x0_scale ≤ 0.2
                    z_cur = Vector{ComplexF64}(z_ref[1:n0])
                    _eval_stage_and_jac!(st_v, z_cur, cache.q)
                    all(isfinite, st_v.J) || return nothing
                    sc_v = Float64[max(abs(z_cur[j]), σ[j]) for j in 1:n0]
                end
            end
        end
        length(cur_eqs) ≥ max_eqs && return nothing
        # Next pass differentiates any undiffed rows whose gradient now vanishes at z_cur
        pending = _find_vanishing_rows(
            st_v.J, cur_row_ref, sc_v, n0, corank_tol;
            eqs = cur_eqs, skip_ids = diffed_ids
        )
        isempty(pending) && return nothing
    end
    return nothing
end

# Zero-variable terminal bordered-minor D_det stage (1408.2721 §3.1 + ModelKit.symbolic_det):
# Appends the c = d·(M - r) bordering (r+1)×(r+1) minors of pre-equilibrated J_sym around an
# invertible r×r pivot block (I_piv, K_piv), with 0 new variables. Evaluated via TaylorTape
# `_exec_taylor_det!` (never passes symbolic_det to ModelKit.jacobian).
function _try_bordered_minor_deflation!(
        cache::DeflationCache, st::DeflationStage,
        z::Vector{ComplexF64}, p_all::Vector{ComplexF64}, x0::Vector{ComplexF64},
        col_floor::Vector{Float64}, d::Int, coranks::Vector{Int}, corank_tol::Float64
    )
    M, N = st.n_eqs, st.n_vars
    r = N - d
    c = d * (M - r)
    (r ≥ 1 && c ≥ 1 && c ≤ 6 && r + 1 ≤ 48 && c * (r + 1) ≤ 64) || return nothing

    Je = Matrix{ComplexF64}(undef, M, N)
    sc = Vector{Float64}(undef, N)
    rm = Vector{Float64}(undef, M)
    _equilibrate_system!(Je, nothing, sc, st, z, col_floor, rm)

    # Select well-conditioned r × r pivot block (I_piv, K_piv) via column-pivoted QR
    F_col = LA.dense_qr(Je, LinearAlgebra.ColumnNorm())
    p_col = F_col.p
    K_piv = p_col[1:r]
    K_rem = p_col[(r + 1):N]
    F_row = LA.dense_qr(Matrix(transpose(Je[:, K_piv])), LinearAlgebra.ColumnNorm())
    p_row = F_row.p
    I_piv = p_row[1:r]
    I_rem = p_row[(r + 1):M]
    # Verify pivot block is nonsingular
    sv_piv = LA.svdvals(Je[I_piv, K_piv])
    (!isempty(sv_piv) && sv_piv[1] > 0 && sv_piv[end] > corank_tol * sv_piv[1]) || return nothing

    old_vars = ModelKit.variables(st.sys)
    old_params = ModelKit.parameters(st.sys)
    old_eqs = isempty(ModelKit.definitions(st.sys)) ?
        ModelKit.expressions(st.sys) : ModelKit.inline_defs(st.sys)
    J_sym = ModelKit.jacobian(st.sys)

    aug_eqs = copy(old_eqs)
    for i_ex in I_rem, j_ex in K_rem
        rows_sub = vcat(I_piv, i_ex)
        cols_sub = vcat(K_piv, j_ex)
        M_sub = Matrix{ModelKit.Expression}(undef, r + 1, r + 1)
        for (bj, col_k) in enumerate(cols_sub), (bi, row_i) in enumerate(rows_sub)
            jij = J_sym[row_i, col_k]
            if iszero(jij)
                M_sub[bi, bj] = ModelKit.Expression(0)
            else
                M_sub[bi, bj] = ModelKit.Expression(sc[col_k] / rm[row_i]) * jij
            end
        end
        push!(aug_eqs, ModelKit.symbolic_det(M_sub))
    end

    sys_det = ModelKit.System(aug_eqs, old_vars, old_params)
    blocks_det = vcat(st.blocks, UnitRange{Int}[(M + 1):(M + c)])
    row_ref_det = vcat(st.row_ref, ones(Float64, c))
    st_det = _make_local_stage(_EMPTY_DEFLATION_KEY, sys_det, cache.n_orig, blocks_det, row_ref_det)

    ok, z_ref, _ = _gauss_newton_stage!(st_det, z, p_all, x0, cache.σ, col_floor)
    ok || return nothing
    return _finalize_deflated_root!(cache, z_ref, length(coranks) + 1, vcat(coranks, d), corank_tol)
end

# Val(4) Taylor ray probe along x(t) = z + λ₀·t:
# Returns d₀ = min{k ∈ 2:4 : ρ_k > corank_tol} (or `nothing` if all ≤ corank_tol).
function _directional_ray_order(
        st::DeflationStage, z::Vector{ComplexF64},
        λ₀::Vector{ComplexF64}, p_all::Vector{ComplexF64}, corank_tol::Float64
    )
    M, N = st.n_eqs, st.n_vars
    X = st.tx2.data
    @inbounds for j in 1:N
        X[1, j] = z[j]
        X[2, j] = λ₀[j]
    end
    u_tay = ModelKit.TaylorVector{5}(ComplexF64, M)
    ModelKit.execute_taylor!(
        u_tay, Val(4), st.taylor_f64, st.tx2, nothing, p_all;
        incremental = false, assign_highest_order_only = false
    )
    D = u_tay.data
    ρ = ntuple(3) do idx
        k = idx + 1
        ρk = 0.0
        @inbounds for i in 1:M
            a = abs(D[k + 1, i]) / max(st.row_ref[i], floatmin())
            isfinite(a) || return NaN
            a > ρk && (ρk = a)
        end
        ρk
    end
    any(isnan, ρ) && return nothing
    ρ_max = max(ρ[1], ρ[2], ρ[3])
    thresh = max(corank_tol, 0.02 * ρ_max)
    for idx in 1:3
        ρ[idx] > thresh && return idx + 1
    end
    return nothing
end

const DEFLATION_CORANK_TOL = 1.0e-4

# Exact normalized-derivative deflation for a univariate polynomial equation f(x; q) = 0.
# Every root of a non-identically-zero univariate polynomial in ℂ is mathematically isolated,
# and normalized Taylor derivatives c_k = (1/k!) d^k f / dx^k avoid k! overflow while
# deflating arbitrary multiplicity μ (e.g. μ = 18 in puiseux_fractional_w18) with 0 variable
# doublings.
function _deflate_univariate!(
        cache::DeflationCache, st::DeflationStage,
        x0::Vector{ComplexF64}, σ::Vector{Float64}; max_order::Int = 32
    )
    sc = max(abs(x0[1]), σ[1], 1.0e-12)
    # Check whether f(x; q) is identically zero at two generic perturbed points.
    x_probe = ComplexF64[x0[1] + 0.1 * sc * cis(0.7)]
    _eval_stage_and_jac!(st, x_probe, cache.q)
    nz1 = isfinite(st.u[1]) && abs(st.u[1]) > 0.0
    x_probe[1] = x0[1] - 0.13 * sc * cis(1.9)
    _eval_stage_and_jac!(st, x_probe, cache.q)
    nz2 = isfinite(st.u[1]) && abs(st.u[1]) > 0.0
    eqs = isempty(ModelKit.definitions(cache.base_sys)) ?
        ModelKit.expressions(cache.base_sys) : ModelKit.inline_defs(cache.base_sys)
    f_cur = eqs[1]
    if !nz1 && !nz2 && iszero(ModelKit.expand(f_cur))
        return DeflationResult(true, false, x0, 0, 0.0, Int[1], 1)
    end

    v = ModelKit.variables(cache.base_sys)[1]
    params = ModelKit.parameters(cache.base_sys)
    x_ref = ComplexF64[x0[1] + 0.1 * sc * cis(0.7)]
    u2 = Vector{ComplexF64}(undef, 2)
    x_cur = Vector{ComplexF64}(undef, 1)

    for k in 1:max_order
        df_expr = ModelKit.differentiate([f_cur], [v])[1]
        iszero(df_expr) && break
        f_next = ModelKit.Expression(1 // k) * df_expr
        pair_sys = ModelKit.System([f_cur, ModelKit.Expression(k) * f_next], [v], params)
        ev = ModelKit.interpreter(ComplexF64, pair_sys)
        ModelKit.execute!(u2, ev, x_ref, cache.q)
        der_ref = isfinite(u2[2]) ? abs(u2[2]) : 0.0
        x_cur[1] = x0[1]
        ModelKit.execute!(u2, ev, x_cur, cache.q)
        if isfinite(u2[1]) && isfinite(u2[2]) && abs(u2[2]) > max(1.0e-4 * der_ref, floatmin())
            # 1D Newton on c_{k-1}(x) = 0 (simple zero at exact multiplicity μ = k)
            converged = false
            max_shift = max(1.0e-2 * sc, 100.0 * abs(x0[1]))
            for _ in 1:12
                ModelKit.execute!(u2, ev, x_cur, cache.q)
                (isfinite(u2[1]) && isfinite(u2[2]) && abs(u2[2]) > floatmin()) || break
                step = u2[1] / u2[2]
                isfinite(step) || break
                x_cur[1] -= step
                abs(x_cur[1] - x0[1]) > max_shift && break
                if abs(step) ≤ 1.0e-13 * max(abs(x_cur[1]), sc)
                    converged = true
                    break
                end
            end
            if converged && abs(x_cur[1] - x0[1]) ≤ max_shift
                _eval_stage_and_jac!(st, x_cur, cache.q)
                _eval_stage_dd_residual!(st, x_cur, cache.q)
                res0 = _deflation_rel_residual(st, x_cur, σ)
                if res0 < 1.0e-11
                    return DeflationResult(true, true, copy(x_cur), k - 1, res0, fill(1, k - 1))
                end
            end
        end
        f_cur = f_next
    end
    # Non-identically-zero univariate polynomial: root is guaranteed isolated even if μ > max_order.
    return DeflationResult(false, true, x0, max_order, Inf, fill(1, max_order))
end

"""
    deflate_singular!(cache::DeflationCache, x₀; max_stages = 3, max_vars = 48) -> DeflationResult

Attempt iterated LVZ deflation from an approximate singular zero `x₀` of `F₀(x; q) = 0`.
Returns `DeflationResult` with `converged = true` and machine-precision `x` whenever the
endpoint converges (either to an isolated zero with `isolated = true` or to a polished
semiregular / embedded point on a positive-dimensional component with `isolated = false`).
"""
function deflate_singular!(
        cache::DeflationCache, x₀::AbstractVector;
        options::DeflationOptions = DeflationOptions(),
        max_stages::Int = options.max_stages, max_vars::Int = options.max_vars,
        corank_tol::Float64 = options.corank_tol
    )
    x0 = Vector{ComplexF64}(x₀)
    all(isfinite, x0) || return DeflationResult(false, nothing, x0, 0, Inf, Int[], nothing)
    n0 = cache.n_orig

    st = cache.stages[_EMPTY_DEFLATION_KEY]
    z = copy(x0)
    p_all = copy(cache.q)
    σ = cache.σ
    col_floor = copy(σ)
    coranks = Int[]

    # Stage 0 initial inspection & fast paths (unified posdim short-circuit, vanishing rows, D_det)
    _eval_stage_and_jac!(st, z, p_all)
    all(isfinite, st.J) || return DeflationResult(false, nothing, x0, 0, Inf, coranks, nothing)
    sv_rel, smax, _, _ = _equilibrated_svd(st, z, col_floor)
    isfinite(smax) || return DeflationResult(false, nothing, x0, 0, Inf, coranks, nothing)
    rank_num = smax > 1.0e-6 ? count(>(corank_tol), sv_rel) : 0
    d = n0 - rank_num

    if d == 0
        ok, z_ref, res_aug = _gauss_newton_stage!(st, z, p_all, x0, σ, col_floor)
        if ok
            res_fin = _finalize_deflated_root!(
                cache, z_ref, 0, coranks, corank_tol;
                probe_posdim = false
            )
            res_fin !== nothing && return res_fin
        end
        max_stages == 0 && return DeflationResult(false, nothing, x0, 0, res_aug, coranks, nothing)
        d = max(1, count(<(1.0e-2), sv_rel))
        rank_num = n0 - d
    end

    if n0 == 1 && st.n_eqs == 1
        return _deflate_univariate!(cache, st, x0, σ)
    end

    # Stage-0 rank-r polish & unified LM + Local-Euler + Step-Out positive-dim short-circuit
    probed_x::Union{Nothing, Vector{ComplexF64}} = nothing
    if 0 < d < n0
        res_before = _deflation_rel_residual(st, z, col_floor)
        pol_ok, x_hat, res_hat = _polish_rank_deficient!(
            st, z, p_all, x0, σ, col_floor, rank_num;
            max_iters = 8
        )
        if pol_ok && res_hat < 1.0e-11
            _eval_stage_and_jac!(st, x_hat, p_all)
            if all(isfinite, st.J)
                sv_h, smax_h, _, _ = _equilibrated_svd(st, x_hat, col_floor)
                r_h = smax_h > 0 ? count(>(corank_tol), sv_h) : 0
                d_h = n0 - r_h
                if d_h == 0
                    ok, z_ref, _ = _gauss_newton_stage!(st, x_hat, p_all, x0, σ, col_floor)
                    if ok
                        res_fin = _finalize_deflated_root!(
                            cache, z_ref, 0, coranks, corank_tol;
                            probe_posdim = false
                        )
                        res_fin !== nothing && return res_fin
                    end
                elseif d_h > 0
                    ok_pd, d_pd, x_pd = _probe_deflation_posdim!(cache, x_hat, corank_tol)
                    if ok_pd
                        return DeflationResult(
                            true, false, options.polish_positive_dim ? x_hat : x_pd,
                            0, res_hat, Int[d_pd], d_pd
                        )
                    end
                    probed_x = x_hat
                end
                if res_hat < res_before && d_h > 0
                    z = x_hat
                    d = d_h
                    rank_num = r_h
                    smax = smax_h
                    sv_rel = sv_h
                end
            end
        end
    end
    # Also short-circuit at Stage 0 for rank-0 / unpolished positive-dim pinches (e.g. non-reduced
    # curves where ∇F = 0, or embedded pinches whose initial x0 is already on V(F)).
    if d > 0 && (probed_x === nothing || sigma_reldist(z, probed_x, σ) ≥ 1.0e-6)
        ok_pd0, d_pd0, x_pd0 = _probe_deflation_posdim!(cache, z, corank_tol)
        if ok_pd0
            _eval_stage_and_jac!(st, z, cache.q)
            _eval_stage_dd_residual!(st, z, cache.q)
            res_z = _deflation_rel_residual(st, z, σ)
            x_ret = res_z < 1.0e-10 ? z : x_pd0
            res_ret = res_z < 1.0e-10 ? res_z : 0.0
            return DeflationResult(true, false, x_ret, 0, res_ret, Int[d_pd0], d_pd0)
        end
        if _deflation_rel_residual(st, z, σ) < 1.0e-11
            probed_x = copy(z)
        end
    end

    max_stages == 0 && return DeflationResult(false, nothing, x0, 0, Inf, coranks, nothing)

    # Guarded scale-invariant vanishing-row pre-step (0 new variables)
    _eval_stage_and_jac!(st, z, p_all)
    van_res = _try_vanishing_row_deflation!(cache, z, x0, d, corank_tol)
    van_res !== nothing && return van_res

    # Large-n0 (n0 > 24): bypass variable-doubling LVZ and attempt terminal bordered-minor D_det
    if n0 > 24
        det_res = _try_bordered_minor_deflation!(
            cache, st, z, p_all, x0, col_floor, d, coranks,
            corank_tol
        )
        return det_res === nothing ? DeflationResult(false, nothing, x0, 0, Inf, coranks, nothing) : det_res
    end

    (smax > 0 && isfinite(smax)) || return DeflationResult(false, nothing, x0, 0, Inf, coranks, nothing)

    for stage in 0:max_stages
        if stage ≥ 1
            _eval_stage_and_jac!(st, z, p_all)
            all(isfinite, st.J) || return DeflationResult(false, nothing, x0, stage, Inf, coranks, nothing)
            sv_rel, smax, _, _ = _equilibrated_svd(st, z, col_floor)
            (smax > 0 && isfinite(smax)) ||
                return DeflationResult(false, nothing, x0, stage, Inf, coranks, nothing)
            rank_num = count(>(corank_tol), sv_rel)
            d = st.n_vars - rank_num

            # At stage ≥ 1, attempt equilibrated GN/LM polish whenever σ_min/σ_max > 1e-9
            # before adding another LVZ stage.
            if d == 0 || (smax > 1.0e-6 && !isempty(sv_rel) && sv_rel[end] > 1.0e-9)
                ok, z_ref, res_aug = _gauss_newton_stage!(st, z, p_all, x0, σ, col_floor)
                if ok
                    res_fin = _finalize_deflated_root!(
                        cache, z_ref, stage, coranks, corank_tol;
                        probed_x
                    )
                    res_fin !== nothing && return res_fin
                end
                if d == 0
                    stage == max_stages &&
                        return DeflationResult(false, nothing, x0, stage, res_aug, coranks, nothing)
                    d = max(1, count(<(1.0e-2), sv_rel))
                    rank_num = st.n_vars - d
                end
            end
        end

        # Polish rank-deficient intermediate stage to sharpen nullspace, re-check full rank,
        # and probe for a reduced positive-dimensional branch in the deflated space (which
        # resolves non-reduced curves/surfaces at Stage 1/2 instead of escalating to max_stages).
        if stage ≥ 1 && 0 < rank_num < st.n_vars
            _, z, _ = _polish_rank_deficient!(
                st, z, p_all, x0, σ, col_floor, rank_num;
                max_iters = 8
            )
            _eval_stage_and_jac!(st, z, p_all)
            sv_rel, smax, _, _ = _equilibrated_svd(st, z, col_floor)
            rank_num = smax > 0 ? count(>(corank_tol), sv_rel) : 0
            d = st.n_vars - rank_num
            if d == 0 || (smax > 1.0e-6 && !isempty(sv_rel) && sv_rel[end] > 1.0e-9)
                ok, z_ref, res_aug = _gauss_newton_stage!(st, z, p_all, x0, σ, col_floor)
                if ok
                    res_fin = _finalize_deflated_root!(
                        cache, z_ref, stage, coranks, corank_tol;
                        probed_x
                    )
                    res_fin !== nothing && return res_fin
                end
                if d == 0
                    stage == max_stages &&
                        return DeflationResult(false, nothing, x0, stage, res_aug, coranks, nothing)
                    d = max(1, count(<(1.0e-2), sv_rel))
                    rank_num = st.n_vars - d
                end
            elseif 0 < rank_num < st.n_vars
                ok_pd_st, d_pd_st, x_pd_st, res0_st =
                    _probe_stage_posdim!(cache, st, z, p_all, col_floor, corank_tol)
                if ok_pd_st
                    x_ret = options.polish_positive_dim ? Vector{ComplexF64}(z[1:n0]) : x_pd_st
                    return DeflationResult(
                        true, false, x_ret, stage, res0_st,
                        copy(coranks), d_pd_st
                    )
                end
            end
        end

        stage == max_stages && break
        # Check variable budget (doubling N vars -> 2N); try terminal bordered-minor D_det if exceeded
        if 2 * st.n_vars > max_vars
            det_res = _try_bordered_minor_deflation!(
                cache, st, z, p_all, x0, col_floor, d,
                coranks, corank_tol
            )
            det_res !== nothing && return det_res
            break
        end

        # Generic deterministic Householder/QR nullspace basis (strictly scale-invariant)
        M_cur, N_cur = st.n_eqs, st.n_vars
        Je = Matrix{ComplexF64}(undef, M_cur, N_cur)
        sc = Vector{Float64}(undef, N_cur)
        _equilibrate_system!(Je, nothing, sc, st, z, col_floor)
        Fsvd = LA.svd(Je)
        basis = _generic_nullspace_basis(Fsvd, sc, d)
        basis === nothing && return DeflationResult(false, nothing, x0, stage + 1, Inf, coranks, nothing)
        v₀, h_all, _ = basis
        λ₀ = sc .* v₀

        z_next = vcat(z, λ₀)
        cf_next = vcat(col_floor, sc)
        p_next = vcat(p_all, h_all)

        # 2N-variable directional higher-order LVZ via Val(4) Taylor ray probe
        if M_cur ≤ 16 && N_cur ≤ 16
            d_ray = _directional_ray_order(st, z, λ₀, p_all, corank_tol)
            if d_ray !== nothing && d_ray ≥ 3
                ho_order = d_ray - 1 # 2 or 3
                ho_st = _get_or_build_stage!(cache, st, d, ho_order)
                _eval_stage_and_jac!(ho_st, z_next, p_next)
                if all(isfinite, ho_st.J)
                    sv_ho, smax_ho, _, _ = _equilibrated_svd(ho_st, z_next, cf_next)
                    if smax_ho > 0 && count(>(corank_tol), sv_ho) == ho_st.n_vars
                        ok_ho, z_ref, _ = _gauss_newton_stage!(ho_st, z_next, p_next, x0, σ, cf_next)
                        if ok_ho
                            res_fin = _finalize_deflated_root!(
                                cache, z_ref, stage + 1,
                                vcat(coranks, d), corank_tol
                            )
                            res_fin !== nothing && return res_fin
                        end
                    end
                end
            end
        end

        next_st = _get_or_build_stage!(cache, st, d, 1)
        push!(coranks, d)
        z = z_next
        col_floor = cf_next
        p_all = p_next
        st = next_st
    end
    # 3-valued exhaustion: never label undecided budget exhaustion as `isolated = false`
    return DeflationResult(false, nothing, x0, length(coranks), Inf, coranks, nothing)
end
