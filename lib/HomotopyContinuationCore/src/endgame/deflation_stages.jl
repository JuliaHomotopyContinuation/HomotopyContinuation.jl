# Iterated Leykin–Verschelde–Zhao (LVZ) deflation for singular zeros, with:
#   - deterministic generic Householder/QR nullspace bases (d ≥ 2),
#   - shift-monitored equilibrated rank-r Newton polish & Stage-0 semiregular positive-dim detection,
#   - embedded-singularity `isolated = true` guard via dynamic-rank truncated-SVD probes,
#   - guarded scale-invariant vanishing-row (r = 0) pre-step (0 new variables),
#   - 2N-variable directional higher-order LVZ via Val(4) Taylor ray probe, and
#   - zero-variable terminal bordered-minor D_det stage via `ModelKit.symbolic_det`.
#
# Augmented stages evaluate J_stage via exact 1st-order forward-mode AD (`TaylorTape`) on
# the evaluation tape — avoiding symbolic Jacobian differentiation and Horner factoring on
# higher-order deflated systems and large determinants.

export DeflationOptions

"""
    DeflationOptions(; options...)
    DeflationOptions(targets, profile = :default; options...)

Control deflation at singular endpoints with `solve(F; deflation = options)`.
The target `:regular` disables deflation. Both `:isolated` and `:all` enable
deflation. Use `:all` to retain points on positive-dimensional components.
The profiles `:fast`, `:default` and `:thorough` set limits for the number of
stages (`max_stages`) and variables (`max_vars`). Keyword arguments override
the profile.
"""
Base.@kwdef struct DeflationOptions
    enabled::Bool = true
    max_stages::Int = 3
    max_vars::Int = 48
    corank_tol::Float64 = 1.0e-6
    drop_positive_dim::Bool = false
    polish_positive_dim::Bool = true
end

with_options(o::DeflationOptions; kw...) =
    DeflationOptions(; (f => getfield(o, f) for f in fieldnames(DeflationOptions))..., kw...)

function DeflationOptions(targets::Symbol, profile::Symbol = :default; kw...)
    targets in (:regular, :isolated, :all) ||
        throw(ArgumentError("targets must be :regular, :isolated or :all, got :$targets"))
    prof = if profile === :fast
        (max_stages = 2, max_vars = 32)
    elseif profile === :default
        (max_stages = 3, max_vars = 48)
    elseif profile === :thorough
        (max_stages = 4, max_vars = 64)
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
    targ = if targets === :regular
        (enabled = false, drop_positive_dim = true, polish_positive_dim = false)
    elseif targets === :isolated
        (enabled = true, drop_positive_dim = true, polish_positive_dim = false)
    else
        (enabled = true, drop_positive_dim = false, polish_positive_dim = true)
    end
    return DeflationOptions(; merge(merge(prof, targ), values(kw))...)
end

struct DeflationResult
    converged::Bool
    isolated::Union{Nothing, Bool}
    x::Vector{ComplexF64}
    stages::Int
    residual::Float64
    coranks::Vector{Int}
    dim::Union{Nothing, Int}
end
function DeflationResult(
        converged::Bool, isolated::Union{Nothing, Bool},
        x::Vector{ComplexF64}, stages::Int, residual::Float64, coranks::Vector{Int}
    )
    d = isolated === true ? 0 :
        (isolated === false && converged ? (isempty(coranks) ? 1 : max(1, coranks[end])) : nothing)
    return DeflationResult(converged, isolated, x, stages, residual, coranks, d)
end

const DeflationKey = Vector{Tuple{Int, Int}}
const _EMPTY_DEFLATION_KEY = Tuple{Int, Int}[]

struct DeflationStage
    key::DeflationKey
    sys::ModelKit.System
    eval_f64::ModelKit.Interpreter{Vector{ComplexF64}}
    eval_dd::ModelKit.Interpreter{Vector{ComplexDF64}}
    taylor_f64::ModelKit.TaylorTape{ComplexF64}
    ad_ws::Union{Nothing, ModelKit.DirectionalADWorkspace{ComplexF64}}
    base_F::Union{Nothing, ModelKit.InterpretedSystem} # non-nothing only for stage 0
    n_orig::Int
    n_vars::Int
    n_eqs::Int
    blocks::Vector{UnitRange{Int}} # row blocks (orig, J*λ, ..., slices)
    row_ref::Vector{Float64}       # per-row intrinsic scale (invariant under row/col scaling)
    u::Vector{ComplexF64}
    J::Matrix{ComplexF64}
    jcol::Vector{ComplexF64}
    tx2::ModelKit.TaylorVector{2, ComplexF64}
    x_dd::Vector{ComplexDF64}
    p_dd::Vector{ComplexDF64}
    u_dd::Vector{ComplexDF64}
end

struct DeflationStageTemplate
    sys::ModelKit.System
    eval_f64::ModelKit.Interpreter{Vector{ComplexF64}}
    blocks::Vector{UnitRange{Int}}
end
const DeflationTemplateDict = SingleFlightCache{DeflationKey, DeflationStageTemplate}

mutable struct DeflationCache
    base_sys::ModelKit.System
    base_F::ModelKit.InterpretedSystem
    q::Vector{ComplexF64}
    σ::Vector{Float64}
    n_orig::Int
    stages::Dict{DeflationKey, DeflationStage}
    templates::DeflationTemplateDict
    vanishing_stages::Dict{Vector{Int32}, DeflationStage}
    grad_cache::Dict{Int32, Vector{ModelKit.Expression}}
end

function _compute_base_row_ref(
        F::ModelKit.InterpretedSystem, q::Vector{ComplexF64},
        σ::Vector{Float64}
    )
    m, n = size(F)
    return compute_row_ref!(
        zeros(Float64, m), F, q, σ,
        Vector{ComplexF64}(undef, m), Matrix{ComplexF64}(undef, m, n), Vector{ComplexF64}(undef, n)
    )
end

function DeflationCache(
        S::ModelKit.System, F::ModelKit.InterpretedSystem, q::AbstractVector;
        σ::AbstractVector{<:Real} = ones(Float64, size(F, 2)),
        templates::DeflationTemplateDict = DeflationTemplateDict()
    )
    m, n = size(F)
    qv = Vector{ComplexF64}(q)
    σv = Float64[s > 0 && isfinite(s) ? Float64(s) : 1.0 for s in σ]
    ev64 = F.eval_ComplexF64
    evdd = ModelKit.tapes(F.cache, Vector{ComplexDF64}).eval
    tt64 = ModelKit.taylor_tape(F.cache.f64)
    row_ref = _compute_base_row_ref(F, qv, σv)
    base_stage = DeflationStage(
        _EMPTY_DEFLATION_KEY, S, ev64, evdd, tt64, nothing, F, n, n, m, UnitRange{Int}[1:m],
        row_ref, zeros(ComplexF64, m), zeros(ComplexF64, m, n), zeros(ComplexF64, m),
        ModelKit.TaylorVector{2}(ComplexF64, n),
        zeros(ComplexDF64, n), ComplexDF64.(qv), zeros(ComplexDF64, m)
    )
    cache = DeflationCache(
        S, F, qv, σv, n, Dict{DeflationKey, DeflationStage}(), templates,
        Dict{Vector{Int32}, DeflationStage}(), Dict{Int32, Vector{ModelKit.Expression}}()
    )
    cache.stages[_EMPTY_DEFLATION_KEY] = base_stage
    return cache
end

function _make_local_stage(
        key::DeflationKey, sys::ModelKit.System, n_orig::Int,
        blocks::Vector{UnitRange{Int}}, row_ref::Vector{Float64}
    )
    ev64 = ModelKit.interpreter(ComplexF64, sys)
    evdd = ModelKit.interpreter(ComplexDF64, ev64)
    tt64 = ModelKit.TaylorTape{ComplexF64}(ev64.sequence)
    M = length(ModelKit.expressions(sys))
    N = length(ModelKit.variables(sys))
    np = length(ModelKit.parameters(sys))
    ad_ws = ModelKit.DirectionalADWorkspace{ComplexF64}(ev64.sequence; lanes = max(1, N))
    return DeflationStage(
        key, sys, ev64, evdd, tt64, ad_ws, nothing, n_orig, N, M, blocks, row_ref,
        zeros(ComplexF64, M), zeros(ComplexF64, M, N), zeros(ComplexF64, M),
        ModelKit.TaylorVector{2}(ComplexF64, N),
        zeros(ComplexDF64, N), zeros(ComplexDF64, np), zeros(ComplexDF64, M)
    )
end

# Evaluate u = F_stage(z; p) and exact Jacobian J = DF_stage(z; p).
# Stage 0 uses the prebuilt InterpretedSystem Jacobian; stages ≥ 1 use fused multi-lane
# forward JVP on `eval_f64` (zero symbolic Jacobian differentiation, single x-sweep).
function _eval_stage_and_jac!(
        st::DeflationStage, z::Vector{ComplexF64},
        p_all::Vector{ComplexF64}
    )
    if st.base_F !== nothing
        ModelKit.evaluate_and_jacobian!(st.u, st.J, st.base_F, z, p_all)
        return nothing
    end
    ModelKit.execute_jvp!(
        st.u, st.J, st.eval_f64, st.ad_ws::ModelKit.DirectionalADWorkspace{ComplexF64},
        z, LinearAlgebra.UniformScaling(one(ComplexF64)), nothing, p_all
    )
    return nothing
end

function _eval_stage_dd_residual!(
        st::DeflationStage, z::Vector{ComplexF64},
        p_all::Vector{ComplexF64}
    )
    @inbounds for i in 1:st.n_vars
        st.x_dd[i] = ComplexDF64(z[i])
    end
    @inbounds for i in eachindex(p_all)
        st.p_dd[i] = ComplexDF64(p_all[i])
    end
    ModelKit.execute!(st.u_dd, st.eval_dd, st.x_dd, st.p_dd)
    @inbounds for i in 1:st.n_eqs
        st.u[i] = ComplexF64(st.u_dd[i])
    end
    return nothing
end

# Compute Δ_eq = Σ_{k=1}^{k_max} (s_k / (s_k² + μ)) (U[:,k]' u_eq) V[:,k] for s_k > min_sv.
@inline function _svd_lm_step!(
        Δ_eq::Vector{ComplexF64}, Fsvd, u_eq::Vector{ComplexF64},
        k_max::Int, min_sv::Float64, μ::Float64
    )
    M = length(u_eq)
    N = length(Δ_eq)
    U, S, V = Fsvd.U, Fsvd.S, Fsvd.V
    fill!(Δ_eq, zero(ComplexF64))
    @inbounds for k in 1:k_max
        sk = S[k]
        sk > min_sv || break
        dot_ku = zero(ComplexF64)
        for i in 1:M
            dot_ku = muladd(conj(U[i, k]), u_eq[i], dot_ku)
        end
        coeff = (μ == 0.0 ? inv(sk) : sk / muladd(sk, sk, μ)) * dot_ku
        for j in 1:N
            Δ_eq[j] = muladd(coeff, V[j, k], Δ_eq[j])
        end
    end
    return Δ_eq
end

# Build `(eval_dd!, eval_dd_ext!)` closures reusing `st`'s preallocated DD buffers.
function _make_stage_dd_eval_fns(
        st::DeflationStage,
        p_all::Union{Nothing, Vector{ComplexF64}} = nothing
    )
    M_st, N_st = st.n_eqs, st.n_vars
    if p_all !== nothing
        @inbounds for j in eachindex(p_all)
            st.p_dd[j] = ComplexDF64(p_all[j])
        end
    end
    eval_dd! = (u_out::Vector{ComplexF64}, zv::Vector{ComplexF64}) -> begin
        @inbounds for j in 1:N_st
            st.x_dd[j] = ComplexDF64(zv[j])
        end
        ModelKit.execute!(st.u_dd, st.eval_dd, st.x_dd, st.p_dd)
        @inbounds for i in 1:M_st
            u_out[i] = ComplexF64(st.u_dd[i])
        end
        u_out
    end
    eval_dd_ext! = (u_dd::Vector{ComplexDF64}, z_dd::Vector{ComplexDF64}) -> begin
        ModelKit.execute!(u_dd, st.eval_dd, z_dd, st.p_dd)
        u_dd
    end
    return (eval_dd!, eval_dd_ext!)
end

# Build or fetch a 2N-variable LVZ stage of directional order `order` ∈ {1, 2, 3}.
# order = 1 appends J_prev * λ; order = p > 1 recursively appends (λ · ∇_z)^k F_prev for
# k = 1..p (holding λ fixed), reusing the same N multiplier variables λ and d linear slices.
function _get_or_build_stage!(
        cache::DeflationCache, prev::DeflationStage, d::Int,
        order::Int = 1
    )
    key = DeflationKey(undef, length(prev.key) + 1)
    copyto!(key, prev.key)
    key[end] = (d, order)
    haskey(cache.stages, key) && return cache.stages[key]

    tmpl = _singleflight_get!(cache.templates, key) do
        stage_idx = length(key)
        N = prev.n_vars
        old_vars = ModelKit.variables(prev.sys)
        old_params = ModelKit.parameters(prev.sys)
        old_eqs = isempty(ModelKit.definitions(prev.sys)) ?
            ModelKit.expressions(prev.sys) : ModelKit.inline_defs(prev.sys)
        taken = Set{Symbol}(Symbol(v) for v in old_vars)
        for p in old_params
            push!(taken, Symbol(p))
        end

        λ_vars = ModelKit.Variable[]
        for j in 1:N
            nm = Symbol(:__hc_dl_, stage_idx, :_, order, :_, j)
            while nm in taken
                nm = Symbol(nm, :_)
            end
            push!(taken, nm)
            push!(λ_vars, ModelKit.Variable(nm))
        end

        h_params = ModelKit.Variable[]
        for k in 1:d, j in 1:N
            hm = Symbol(:__hc_dh_, stage_idx, :_, order, :_, k, :_, j)
            while hm in taken
                hm = Symbol(hm, :_)
            end
            push!(taken, hm)
            push!(h_params, ModelKit.Variable(hm))
        end

        # Sparse symbolic directional blocks: g^(ord) = (λ · ∇_z)^ord F_prev (holding λ fixed)
        M_old = length(old_eqs)
        aug_eqs = Vector{ModelKit.Expression}(undef, (1 + order) * M_old + d)
        for i in 1:M_old
            aug_eqs[i] = old_eqs[i]
        end
        g_cur = old_eqs
        for ord in 1:order
            J_dir = ord == 1 ? ModelKit.jacobian(prev.sys) : ModelKit.differentiate(g_cur, old_vars)
            g_next = Vector{ModelKit.Expression}(undef, M_old)
            base_row = ord * M_old
            for i in 1:M_old
                terms = ModelKit.Expression[]
                for j in 1:N
                    jij = J_dir[i, j]
                    iszero(jij) && continue
                    push!(terms, jij * λ_vars[j])
                end
                g_next[i] = isempty(terms) ? ModelKit.Expression(0) : ModelKit.dag_sum(terms)
                aug_eqs[base_row + i] = g_next[i]
            end
            g_cur = g_next
        end
        # d orthonormal linear slice equations: h₁ᵀ λ = 1, h₂ᵀ λ = 0, …, h_dᵀ λ = 0
        slice_base = (1 + order) * M_old
        for k in 1:d
            base_idx = (k - 1) * N
            lin = ModelKit.dag_sum(h_params[base_idx + j] * λ_vars[j] for j in 1:N)
            aug_eqs[slice_base + k] = k == 1 ? lin - ModelKit.Expression(1) : lin
        end

        new_vars = vcat(old_vars, λ_vars)
        new_params = vcat(old_params, h_params)
        new_sys = ModelKit.System(aug_eqs, new_vars, new_params)
        ev64_tmpl = ModelKit.interpreter(ComplexF64, new_sys)
        new_blocks = copy(prev.blocks)
        for ord in 1:order
            push!(new_blocks, (ord * M_old + 1):((ord + 1) * M_old))
        end
        push!(new_blocks, (slice_base + 1):(slice_base + d))
        DeflationStageTemplate(new_sys, ev64_tmpl, new_blocks)
    end

    ev64 = ModelKit.interpreter(ComplexF64, tmpl.eval_f64)
    evdd = ModelKit.interpreter(ComplexDF64, tmpl.eval_f64)
    tt64 = ModelKit.TaylorTape{ComplexF64}(tmpl.eval_f64.sequence)
    M_new = length(ModelKit.expressions(tmpl.sys))
    N_new = length(ModelKit.variables(tmpl.sys))
    np_new = length(ModelKit.parameters(tmpl.sys))

    # Since λ has the same units as z, (λ · ∇_z)^k F_prev has the exact same row_ref as F_prev.
    row_ref = vcat(prev.row_ref, repeat(prev.row_ref, order), ones(Float64, d))
    ad_ws = ModelKit.DirectionalADWorkspace{ComplexF64}(ev64.sequence; lanes = max(1, N_new))
    st = DeflationStage(
        key, tmpl.sys, ev64, evdd, tt64, ad_ws, nothing, cache.n_orig, N_new, M_new,
        tmpl.blocks, row_ref, zeros(ComplexF64, M_new), zeros(ComplexF64, M_new, N_new),
        zeros(ComplexF64, M_new), ModelKit.TaylorVector{2}(ComplexF64, N_new),
        zeros(ComplexDF64, N_new), zeros(ComplexDF64, np_new), zeros(ComplexDF64, M_new)
    )
    cache.stages[key] = st
    return st
end

# Per-row and per-column equilibration of `(J, u)` using intrinsic row scales `st.row_ref`
# and column scales `sc[j] = max(|z[j]|, col_floor[j])`.
# Strictly invariant under independent row scaling `Fᵢ ↦ cᵢ Fᵢ` and column scaling
# `xⱼ ↦ xⱼ / dⱼ` WITHOUT magnifying vanishing singular rows (since `rm ≥ st.row_ref[i]`).
function _equilibrate_system!(
        Je::Matrix{ComplexF64}, ue::Union{Nothing, Vector{ComplexF64}},
        sc::Vector{Float64}, st::DeflationStage, z::Vector{ComplexF64},
        col_floor::Vector{Float64}, rm_out::Union{Nothing, Vector{Float64}} = nothing
    )
    J, u = st.J, st.u
    M, N = st.n_eqs, st.n_vars
    @inbounds for j in 1:N
        sc[j] = max(abs(z[j]), col_floor[j])
    end
    @inbounds for i in 1:M
        rm = st.row_ref[i]
        for j in 1:N
            a = abs(J[i, j]) * sc[j]
            a > rm && (rm = a)
        end
        rm > 0.0 || (rm = 1.0)
        rm_out === nothing || (rm_out[i] = rm)
        invm = inv(rm)
        if ue !== nothing
            ue[i] = u[i] * invm
        end
        for j in 1:N
            Je[i, j] = (J[i, j] * sc[j]) * invm
        end
    end
    return nothing
end

function _equilibrated_svd(
        st::DeflationStage, z::Vector{ComplexF64},
        col_floor::Vector{Float64}
    )
    M, N = st.n_eqs, st.n_vars
    Je = Matrix{ComplexF64}(undef, M, N)
    sc = Vector{Float64}(undef, N)
    _equilibrate_system!(Je, nothing, sc, st, z, col_floor)
    sv = LA.svdvals(Je)
    smax = isempty(sv) ? 0.0 : sv[1]
    sv_rel = smax > 0 ? sv ./ smax : sv
    return (sv_rel, smax, Je, sc)
end

# Construct a deterministic, column-scale-invariant orthonormal basis of the d-dimensional
# equilibrated nullspace `V_null = Fsvd.V[:, (N - d + 1):N]`:
#   v₀ = V_null * q₁  (generic combination across all d nullspace directions)
#   h_k = conj.(V_null * q_k) ./ sc  for k = 1..d, satisfying h_kᵀ (sc .* v₀) = δ_{k1}.
function _generic_nullspace_basis(
        Fsvd::LinearAlgebra.SVD, sc::Vector{Float64}, d::Int;
        phase_a::Float64 = 1.234567, phase_b::Float64 = 0.713
    )
    N = size(Fsvd.V, 1)
    (1 ≤ d ≤ N) || return nothing
    if d == 1
        v0 = Vector{ComplexF64}(Fsvd.V[:, N])
        vn = LinearAlgebra.norm(v0)
        vn > 0 || return nothing
        v0 ./= vn
        h_all = Vector{ComplexF64}(undef, N)
        @inbounds for j in 1:N
            h_all[j] = conj(v0[j]) / sc[j]
        end
        return (v0, h_all, reshape(v0, N, 1))
    end
    V_null = @view Fsvd.V[:, (N - d + 1):N]
    w = Vector{ComplexF64}(undef, d)
    inv_sd = inv(sqrt(Float64(d)))
    @inbounds for j in 1:d
        w[j] = cis(phase_a * j + phase_b * j * j) * inv_sd
    end
    A = zeros(ComplexF64, d, d)
    A[:, 1] .= w
    @inbounds for j in 2:d
        A[j, j] = one(ComplexF64)
    end
    Q = Matrix(LA.dense_qr(A).Q)
    B = V_null * Q # N × d orthonormal columns
    v0 = Vector{ComplexF64}(B[:, 1])
    vn = LinearAlgebra.norm(v0)
    vn > 0 || return nothing
    v0 ./= vn
    h_all = Vector{ComplexF64}(undef, d * N)
    @inbounds for k in 1:d
        base_idx = (k - 1) * N
        for j in 1:N
            h_all[base_idx + j] = conj(B[j, k]) / sc[j]
        end
    end
    @inbounds for j in 1:N
        h_all[j] = conj(v0[j]) / sc[j]
    end
    return (v0, h_all, B)
end

# Row- and column-scale-invariant relative residual of F(z; p) against row-wise first-order
# linearization scale, floored by `1e-6 * st.row_ref[i]` so vanishing singular rows
# (∇Fᵢ(x*) = 0) never divide by 0 while remaining invariant under row scaling cᵢ.
function _deflation_rel_residual(
        st::DeflationStage, z::AbstractVector,
        col_floor::Vector{Float64}
    )
    u, J = st.u, st.J
    M, N = st.n_eqs, st.n_vars
    rmax = 0.0
    @inbounds for i in 1:M
        t = 0.0
        for j in 1:N
            t += abs(J[i, j]) * max(abs(z[j]), col_floor[j])
        end
        r = abs(u[i]) / max(t, 1.0e-6 * st.row_ref[i], floatmin())
        r > rmax && (rmax = r)
    end
    return rmax
end

# Shift-monitored equilibrated rank-r truncated-SVD Newton polish (up to `max_iters` steps,
# switching to DD residual from iter 3 onward). Converges quadratically to machine precision
# on semiregular positive-dimensional components and tightens intermediate LVZ stages.
function _polish_rank_deficient!(
        st::DeflationStage, z::Vector{ComplexF64},
        p_all::Vector{ComplexF64}, x_anchor::Vector{ComplexF64}, σ::Vector{Float64},
        col_floor::Vector{Float64}, r_num::Int;
        max_iters::Int = 8, tol::Float64 = 1.0e-12, max_drift::Float64 = 0.05
    )
    (r_num ≥ 1 && r_num < st.n_vars) || return (false, copy(z), Inf)
    M, N = st.n_eqs, st.n_vars
    n0 = st.n_orig
    x0_scale = max(1.0, maximum(j -> abs(x_anchor[j]) / σ[j], 1:n0))
    z_cur = copy(z)
    Je = Matrix{ComplexF64}(undef, M, N)
    ue = Vector{ComplexF64}(undef, M)
    sc = Vector{Float64}(undef, N)
    Δ_eq = Vector{ComplexF64}(undef, N)
    svd_w = LA.get_svd_workspace(M, N)
    converged = false
    for iter in 1:max_iters
        _eval_stage_and_jac!(st, z_cur, p_all)
        if iter ≥ 3
            _eval_stage_dd_residual!(st, z_cur, p_all)
        end
        all(isfinite, st.u) && all(isfinite, st.J) || break
        res_before = _deflation_rel_residual(st, z_cur, col_floor)
        _equilibrate_system!(Je, ue, sc, st, z_cur, col_floor)
        Fsvd = LA.svd!(svd_w, Je)
        (length(Fsvd.S) ≥ r_num && Fsvd.S[r_num] > 0 && isfinite(Fsvd.S[r_num])) || break
        _svd_lm_step!(Δ_eq, Fsvd, ue, r_num, 0.0, 0.0)
        Δ = sc .* Δ_eq
        all(isfinite, Δ) || break
        step_rel = maximum(j -> abs(Δ[j]) / max(abs(z_cur[j]), col_floor[j]), 1:N)
        z_try = z_cur .- Δ
        drift = maximum(j -> abs(z_try[j] - x_anchor[j]) / σ[j], 1:n0) / x0_scale
        if drift > max_drift
            z_try = z_cur .- 0.25 .* Δ
            drift = maximum(j -> abs(z_try[j] - x_anchor[j]) / σ[j], 1:n0) / x0_scale
            drift > max_drift && break
            step_rel *= 0.25
        end
        _eval_stage_and_jac!(st, z_try, p_all)
        if iter ≥ 3
            _eval_stage_dd_residual!(st, z_try, p_all)
        end
        all(isfinite, st.u) || break
        res_after = _deflation_rel_residual(st, z_try, col_floor)
        if res_after < res_before || res_after < 1.0e-13
            z_cur = z_try
            if step_rel < tol && res_after < 1.0e-11
                converged = true
                break
            end
        else
            # One damped half-step before exiting
            z_half = 0.5 .* (z_cur .+ z_try)
            _eval_stage_and_jac!(st, z_half, p_all)
            if iter ≥ 3
                _eval_stage_dd_residual!(st, z_half, p_all)
            end
            res_half = all(isfinite, st.u) ? _deflation_rel_residual(st, z_half, col_floor) : Inf
            if res_half < res_before
                z_cur = z_half
            else
                break
            end
        end
    end
    _eval_stage_and_jac!(st, z_cur, p_all)
    _eval_stage_dd_residual!(st, z_cur, p_all)
    last_res = all(isfinite, st.u) ? _deflation_rel_residual(st, z_cur, col_floor) : Inf
    if last_res < 1.0e-11
        converged = true
    end
    return (converged, z_cur, last_res)
end
