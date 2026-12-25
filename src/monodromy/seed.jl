##########################################################################
## Exact Analytic Parameter Derivatives, 3-Tier `start_pair`,
## Scale-Matched Complex Node Sampling & Base Recentering
##########################################################################

# Worker-private parameter-as-variable DirectionalEvaluator cached on `F.cache.other`.
struct _ParamJacEval
    de::ModelKit.DirectionalEvaluator{ComplexF64}
end

function _param_jac_eval(F::ModelKit.InterpretedSystem)
    lock(F.system._cache_lock) do
        get!(F.cache.other, _ParamJacEval) do
            sys = F.system::ModelKit.System
            m, k = size(sys, 1), ModelKit.nparameters(sys)
            seq_p = ModelKit.solver_cache!(sys, :param_jac_seq) do
                ModelKit.with_arena() do
                    S_p = ModelKit.System(sys.expressions, sys.parameters, sys.variables; defs = sys.defs)
                    ModelKit.instruction_sequence(S_p; compact = false)
                end
            end::ModelKit.InstructionSequence
            interp = ModelKit.interpreter(
                Vector{ComplexF64},
                seq_p;
                variables = Symbol.(sys.parameters),
                parameters = Symbol.(sys.variables),
            )
            ws = ModelKit.DirectionalADWorkspace{ComplexF64}(
                seq_p; lanes = max(1, min(m, k)), uncompacted = true)
            _ParamJacEval(ModelKit.DirectionalEvaluator{ComplexF64}(
                interp, interp.tape, ws.jvp_mat, ws.is_x_slot, ws))
        end::_ParamJacEval
    end
end

# Exact analytic evaluation of `u = F(x; p)` and parameter Jacobian `Jp = ∂F/∂p(x; p)`
# via multi-lane `jvp!` (`k <= m`) or `vjp!` (`m < k`) on the uncompacted parameter-swapped
# SSA sequence (zero finite differences; handles `defs` and `I_0` equations).
function _eval_and_param_jac!(
    u::Vector{ComplexF64},
    Jp::Matrix{ComplexF64},
    F::ModelKit.InterpretedSystem,
    x::AbstractVector{ComplexF64},
    p::AbstractVector{ComplexF64},
)
    m = size(F, 1)
    k = ModelKit.nparameters(F)
    if k == 0
        ModelKit.evaluate!(u, F, x, p)
        return nothing
    end
    if F.system isa ModelKit.System
        de = _param_jac_eval(F).de
        if k <= m
            ModelKit.jvp!(u, Jp, de, p, LinearAlgebra.I, x)
        else
            Base.inferencebarrier(ModelKit.vjp!)(u, Jp, de, p, LinearAlgebra.I, x)
        end
        return nothing
    end
    # WASM `InstructionSequence`-only fallback: compute ∂F/∂p via Taylor order-1 pass per parameter
    I = ModelKit.taylor_tape(ModelKit.tapes(F.cache, Vector{ComplexF64}))
    tx = ModelKit.TaylorVector{1}(ComplexF64, length(x))
    @inbounds for i in eachindex(x); tx.data[1, i] = x[i]; end
    tp = ModelKit.TaylorVector{2}(ComplexF64, k)
    @inbounds for j = 1:k; tp.data[1, j] = p[j]; tp.data[2, j] = zero(ComplexF64); end
    col_u = Vector{ComplexF64}(undef, m)
    for col = 1:k
        @inbounds tp.data[2, col] = one(ComplexF64)
        ModelKit.execute_taylor!(col_u, Val(1), I, tx, nothing, tp)
        @inbounds for i = 1:m; Jp[i, col] = col_u[i]; end
        @inbounds tp.data[2, col] = zero(ComplexF64)
    end
    ModelKit.evaluate!(u, F, x, p)
    nothing
end

function _eval_and_joint_jac!(
    u::Vector{ComplexF64},
    Jx::Matrix{ComplexF64},
    Jp::Matrix{ComplexF64},
    F::ModelKit.InterpretedSystem,
    x::AbstractVector{ComplexF64},
    p::AbstractVector{ComplexF64},
)
    ModelKit.evaluate_and_jacobian!(u, Jx, F, x, p)
    _eval_and_param_jac!(u, Jp, F, x, p)
    nothing
end

# Identify parameter-free equations `I_0` vs parameter-dependent equations `I_p`
# by evaluating exact analytic `Jp` at two independent generic complex points.
function _partition_equations_by_params(F::ModelKit.InterpretedSystem, rng::Random.AbstractRNG)
    m, n = size(F)
    k = ModelKit.nparameters(F)
    u = zeros(ComplexF64, m)
    Jp1 = zeros(ComplexF64, m, k)
    Jp2 = zeros(ComplexF64, m, k)
    x1 = _sample_complex_unit(rng, n)
    p1 = _sample_complex_unit(rng, k)
    x2 = _sample_complex_unit(rng, n)
    p2 = _sample_complex_unit(rng, k)
    _eval_and_param_jac!(u, Jp1, F, x1, p1)
    _eval_and_param_jac!(u, Jp2, F, x2, p2)
    I_0 = Int[]
    I_p = Int[]
    @inbounds for i = 1:m
        nz = false
        for j = 1:k
            if Jp1[i, j] != 0 || Jp2[i, j] != 0
                nz = true
                break
            end
        end
        if nz
            push!(I_p, i)
        else
            push!(I_0, i)
        end
    end
    (I_0, I_p)
end

# Detect whether every polynomial equation `F_i(x; p)` is homogeneous of some degree
# `d_i >= 0` in `p` (with at least one `d_i >= 1`), so `F(x; γ p) = 0 <=> F(x; p) = 0`
# for all nonzero `γ ∈ C*`. Enables `(γ_1, γ_2)` phase-twisted `K_{3,2}` multi-edges.
function _is_homogeneous_in_parameters(F::ModelKit.InterpretedSystem, rng::Random.AbstractRNG)
    ana = ModelKit.analyze_system(F.system)
    ana.is_polynomial || return false
    m, n = size(F)
    k = ModelKit.nparameters(F)
    k > 0 || return false
    max_d = ana.linear_in_parameters ? 1 : 12
    γ1 = 1.7320508075688772 * cis(0.9137219)
    γ2 = 0.6180339887498949 * cis(-1.4712358)
    u0 = zeros(ComplexF64, m)
    u1 = zeros(ComplexF64, m)
    u2 = zeros(ComplexF64, m)
    degs = fill(-1, m)
    for trial = 1:2
        x = _sample_complex_unit(rng, n)
        p = _sample_complex_unit(rng, k)
        ModelKit.evaluate!(u0, F, x, p)
        ModelKit.evaluate!(u1, F, x, γ1 .* p)
        ModelKit.evaluate!(u2, F, x, γ2 .* p)
        for i = 1:m
            v0 = u0[i]
            (isfinite(v0) && abs(v0) > 1e-12) || return false
            best_d = -1
            for d = 0:max_d
                e1 = abs(u1[i] - (γ1^d) * v0) / max(1e-30, abs((γ1^d) * v0))
                e2 = abs(u2[i] - (γ2^d) * v0) / max(1e-30, abs((γ2^d) * v0))
                if e1 < 1e-11 && e2 < 1e-11
                    best_d = d
                    break
                end
            end
            best_d == -1 && return false
            if trial == 1
                degs[i] = best_d
            elseif degs[i] != best_d
                return false
            end
        end
    end
    # Small terms can fall below the tolerance at both samples. A phase
    # twist is safe only when every term in each equation scales together.
    any(>=(1), degs) && ModelKit._matches_parameter_degrees(F.system, degs)
end
_is_homogeneous_in_parameters(F, rng::Random.AbstractRNG) = false

# Smooth annular complex shell sampler: uniform phase in [0, 2π), bounded log-normal
# radius in [0.4, 2.4] so coordinates never collapse near zero or explode.
@inline function _rand_shell_scalar(rng::Random.AbstractRNG)
    r = exp(0.35 * clamp(randn(rng), -2.5, 2.5))
    θ = 2π * rand(rng)
    r * cis(θ)
end

function _sample_complex_unit(rng::Random.AbstractRNG, n::Int)
    ComplexF64[_rand_shell_scalar(rng) for _ = 1:n]
end

# A parameter below this level is zero up to rounding. Its value is not a scale.
_param_noise_level(p) = 1e-12 * maximum(z -> isfinite(z) ? abs(z) : 0.0, p; init = 0.0)

function _param_scales(p_ref::AbstractVector)
    k = length(p_ref)
    noise = _param_noise_level(p_ref)
    nz = Float64[abs(z) for z in p_ref if isfinite(z) && abs(z) > noise]
    isempty(nz) && return ones(Float64, k)
    sort!(nz)
    s_med = nz[(length(nz) + 1) ÷ 2]
    # When parameters are moderately scaled (within 3 decades), floor each coordinate at
    # 0.5 * s_med so a random cancellation in `start_pair` cannot starve that coordinate.
    floor_s = (nz[end] / nz[1] < 1e3) ? (0.5 * s_med) : 0.0
    Float64[
        (isfinite(p_ref[j]) && abs(p_ref[j]) > noise) ? max(abs(p_ref[j]), floor_s) : s_med
        for j = 1:k
    ]
end

const _STAGNANT_SCALES = (4.0, 16.0, 64.0, 0.25, 16.0)
# A small value of a parameter does not imply that the branch points are close to zero, too.
# For x^2 - 1 - a at a = 1e-3, all loops of radius 1e-3 miss the branch point a = -1. After
# `_WIDE_ROUNDS` rounds without progress, all parameters are therefore drawn at a common scale
# of at least 1. The search does not stop before it has used this scale in as many rounds.
const _WIDE_ROUNDS = 5
function _has_small_parameter(p_ref::AbstractVector)
    sc = _param_scales(p_ref)
    any(<=(0.1 * max(1.0, maximum(sc; init = 0.0))), sc)
end

# Default scale-matched complex parameter sampler `(rng, p_ref) -> q` with optional
# multi-scale radius multiplier `scale_mult` (used during stagnant exploration).
# Never touches the global RNG.
function _default_param_sampler(rng::Random.AbstractRNG, p_ref::AbstractVector;
        scale_mult::Float64 = 1.0, wide::Bool = false)
    sc = _param_scales(p_ref)
    if wide
        sc .= max.(sc, 1.0, maximum(sc; init = 0.0))
    end
    out = Vector{ComplexF64}(undef, length(sc))
    @inbounds for j in eachindex(sc)
        z = randn(rng, ComplexF64)
        az = abs(z)
        if az < 0.05
            z = 0.05 * cis(2π * rand(rng))
        end
        out[j] = (scale_mult * sc[j]) * z
    end
    out
end

# Phase-stratified complex shell nodes relative to `p_ref` for initial `K_4` / `K_{3,2}`
# vertices: guarantees non-degenerate angular spread around the origin in every coordinate
# while keeping all radii and phase jitters continuously generic.
function _sample_initial_nodes(sampler, rng::Random.AbstractRNG, p_ref::Vector{ComplexF64},
        count::Int)
    if sampler !== nothing
        return Vector{ComplexF64}[_call_param_sampler(sampler, rng, p_ref) for _ = 1:count]
    end
    sc = _param_scales(p_ref)
    k = length(p_ref)
    base_ang = Float64[abs(p_ref[j]) > 0.0 ? angle(p_ref[j]) : 2π * rand(rng) for j = 1:k]
    signs = Int[rand(rng, Bool) ? 1 : -1 for _ = 1:k]
    out = Vector{Vector{ComplexF64}}(undef, count)
    for m = 1:count
        q = Vector{ComplexF64}(undef, k)
        @inbounds for j = 1:k
            r = exp(0.35 * clamp(randn(rng), -2.5, 2.5))
            θ = if m == 1
                base_ang[j] + signs[j] * (2π / 3 + 0.35 * (2.0 * rand(rng) - 1.0))
            elseif m == 2
                base_ang[j] - signs[j] * (2π / 3 + 0.35 * (2.0 * rand(rng) - 1.0))
            else
                2π * rand(rng)
            end
            q[j] = sc[j] * r * cis(θ)
        end
        out[m] = q
    end
    out
end

function _call_param_sampler(sampler, rng::Random.AbstractRNG, p_ref::AbstractVector;
        scale_mult::Float64 = 1.0, wide::Bool = false)
    if sampler === nothing
        return _default_param_sampler(rng, p_ref; scale_mult, wide)
    elseif applicable(sampler, rng, p_ref)
        return Vector{ComplexF64}(sampler(rng, p_ref))
    elseif applicable(sampler, rng)
        return Vector{ComplexF64}(sampler(rng))
    elseif applicable(sampler)
        return Vector{ComplexF64}(sampler())
    else
        throw(ArgumentError(
            "parameter_sampler must accept `(rng, p_ref)` (or `(rng)` or `()`), got $(typeof(sampler))"))
    end
end

# Equilibrated truncated-SVD / Levenberg–Marquardt solver for arbitrary m × N matrices
# (handles underdetermined m < N, overdetermined m > N, and rank-deficient manifolds like
# Demazure essential matrix or SO(3) cleanly).
function _damped_svd_solve(A::AbstractMatrix{ComplexF64}, rhs::AbstractVector{ComplexF64};
        tol::Float64 = 1e-11, reg::Float64 = 0.0)
    m, N = size(A)
    m == 0 && return (zeros(ComplexF64, N), true, 1.0, 0)
    # Row-equilibrate A and rhs so multi-scale equations don't distort rank truncation
    Ae = Matrix{ComplexF64}(undef, m, N)
    be = Vector{ComplexF64}(undef, m)
    @inbounds for i = 1:m
        rm = 0.0
        for j = 1:N
            a = abs(A[i, j])
            a > rm && (rm = a)
        end
        if rm > 0.0 && isfinite(rm)
            s = inv(rm)
            for j = 1:N
                Ae[i, j] = A[i, j] * s
            end
            be[i] = rhs[i] * s
        else
            for j = 1:N
                Ae[i, j] = zero(ComplexF64)
            end
            be[i] = rhs[i]
        end
    end
    sv = _svd(Ae)
    S = sv.S
    (isempty(S) || !isfinite(S[1]) || S[1] == 0.0) &&
        return (zeros(ComplexF64, N), false, Inf, 0)
    thresh = tol * S[1]
    rk = count(>(thresh), S)
    utr = sv.U' * be
    @inbounds for i in eachindex(S)
        si = S[i]
        if reg > 0.0
            utr[i] *= si / (si * si + reg)
        elseif si > thresh
            utr[i] /= si
        else
            utr[i] = zero(ComplexF64)
        end
    end
    sol = sv.V * utr
    cond_est = rk > 0 ? (S[1] / S[rk]) : Inf
    (sol, all(isfinite, sol), cond_est, rk)
end

# Adaptive Levenberg–Marquardt / truncated-SVD Gauss–Newton step with backtracking line search.
function _damped_lm_step!(try_step, J::Matrix{ComplexF64}, u::Vector{ComplexF64},
        nrm::Float64, regs)
    for reg in regs
        Δ, ok, _, _ = _damped_svd_solve(J, u; tol = 1e-11, reg)
        ok || continue
        α = 1.0
        while α >= 1.0 / 32.0
            nrm_new = try_step(Δ, α)
            if isfinite(nrm_new) && nrm_new < (1.0 - 1e-4 * α) * nrm
                return (true, nrm_new)
            end
            α *= 0.5
        end
    end
    (false, nrm)
end

# Solve parameter-free subsystem `F_{I_0}(x) = 0` by adaptive Levenberg–Marquardt /
# truncated-SVD Gauss–Newton on `x ∈ C^n` (handles rank-deficient constraint manifolds
# with `|I_0| > n` such as 10 Demazure essential-matrix equations or 7/10 SO(3) equations).
function _solve_param_free!(
    F::ModelKit.InterpretedSystem,
    I_0::Vector{Int},
    x::Vector{ComplexF64},
    p_dummy::Union{Nothing,Vector{ComplexF64}};
    max_iters::Int = 50,
    tol_res::Float64 = 1e-13,
)
    m, n = size(F)
    m0 = length(I_0)
    m0 == 0 && return true
    u = zeros(ComplexF64, m)
    Jx = zeros(ComplexF64, m, n)
    u0 = zeros(ComplexF64, m0)
    J0 = zeros(ComplexF64, m0, n)
    x_try = similar(x)
    ModelKit.evaluate_and_jacobian!(u, Jx, F, x, p_dummy)
    @inbounds for (r, i) in enumerate(I_0)
        u0[r] = u[i]
    end
    nrm = LinearAlgebra.norm(u0)
    isfinite(nrm) || return false
    for _ = 1:max_iters
        nrm <= tol_res && return true
        @inbounds for j = 1:n, (r, i) in enumerate(I_0)
            J0[r, j] = Jx[i, j]
        end
        s2 = max(1.0, nrm^2)
        accepted, nrm = _damped_lm_step!(J0, u0, nrm, (0.0, 1e-6 * s2, 1e-3 * s2, 1e-1 * s2, 1.0)) do Δx, α
            @inbounds for j = 1:n
                x_try[j] = x[j] - α * Δx[j]
            end
            ModelKit.evaluate!(u, F, x_try, p_dummy)
            @inbounds for (r, i) in enumerate(I_0)
                u0[r] = u[i]
            end
            LinearAlgebra.norm(u0)
        end
        accepted || return nrm <= 1e-11
        copyto!(x, x_try)
        ModelKit.evaluate_and_jacobian!(u, Jx, F, x, p_dummy)
        @inbounds for (r, i) in enumerate(I_0)
            u0[r] = u[i]
        end
        nrm = LinearAlgebra.norm(u0)
        isfinite(nrm) || return false
    end
    nrm <= 1e-11
end

# Find a smooth point `x0 ∈ V(F)` of expected codimension `expected_rank = n - dim_comp`
# for a parameterless variety `F(x) = 0` (powers unseeded `monodromy_solve(F; dim | codim)`).
# For homogeneous varieties (`F(0) = 0`), appends a generic affine chart `aᵀ x - 1 = 0`
# during Newton projection so Euler's theorem `J(x) x = d F(x)` cannot collapse `x → 0`.
function _find_smooth_variety_point(
    F::ModelKit.InterpretedSystem,
    expected_rank::Int,
    rng::Random.AbstractRNG;
    fixed_p::Union{Nothing,Vector{ComplexF64}} = nothing,
    max_tries::Int = 60,
)
    m, n = size(F)
    is_hom = fixed_p === nothing && ModelKit.is_homogeneous(F.system)
    F_proj = F
    I_proj = collect(1:m)
    if is_hom
        sys = F.system
        a_chart = ComplexF64[_rand_shell_scalar(rng) for _ = 1:n]
        chart_eq = -one(ModelKit.Expression)
        for j = 1:n
            chart_eq += ModelKit.Expression(a_chart[j]) * sys.variables[j]
        end
        F_proj = ModelKit.InterpretedSystem(ModelKit.System(
            vcat(sys.expressions, ModelKit.Expression[chart_eq]),
            sys.variables, sys.parameters, nothing, sys.defs,
        ))
        I_proj = collect(1:(m + 1))
    end
    u = zeros(ComplexF64, m)
    Jx = zeros(ComplexF64, m, n)
    for _ = 1:max_tries
        x = _sample_complex_unit(rng, n)
        _solve_param_free!(F_proj, I_proj, x, fixed_p; max_iters = 60, tol_res = 1e-13) || continue
        # Reject trivial origin on homogeneous cones
        LinearAlgebra.norm(x) > 1e-4 || continue
        ModelKit.evaluate_and_jacobian!(u, Jx, F, x, fixed_p)
        LinearAlgebra.norm(u) <= 1e-11 || continue
        # Row-equilibrated SVD rank check
        Je = copy(Jx)
        for i = 1:m
            rn = LinearAlgebra.norm(@view Je[i, :])
            rn > 0.0 && (Je[i, :] ./= rn)
        end
        sv = _svdvals(Je)
        isempty(sv) && continue
        rk = count(s -> s > 1e-8 * sv[1], sv)
        if rk == expected_rank
            return x
        end
    end
    nothing
end

@noinline _polish_pair_arb_cert(cc::CertifyCache, x::Vector{ComplexF64},
        p0::Vector{ComplexF64})::SolutionCertificate =
    certify_endpoint!(cc, x, p0, 1; level = :full, max_precision = 256)

# Polish `x0` at fixed `p0` with DD-residual Newton, verify regularity (`cond(Jx) < cond_cap`),
# and optionally confirm via Krawczyk certification so degenerate/singular components are rejected.
function _polish_and_verify_pair(
    F::ModelKit.InterpretedSystem,
    x_cand::Vector{ComplexF64},
    p0::Vector{ComplexF64},
    cc::CertifyCache;
    cond_cap::Float64 = 1e11,
    strict_cert::Bool = true,
)
    all(isfinite, x_cand) && all(isfinite, p0) || return nothing
    n = length(x_cand)
    x = copy(x_cand)
    ok_ref = refine!(cc, x, p0)
    ok_ref || return nothing
    # Check final DD residual update
    dd_residual!(cc, x, p0)
    LinearAlgebra.ldiv!(cc.Δ, cc.LU, cc.u)
    all(isfinite, cc.Δ) || return nothing
    step_rel = 0.0
    @inbounds for i = 1:n
        r = abs(cc.Δ[i]) / max(1.0, abs(x[i]))
        r > step_rel && (step_rel = r)
    end
    step_rel <= 1e-10 || return nothing
    # Verify full-m residual consistency on overdetermined systems (reject off-variety minima)
    ModelKit.evaluate_and_jacobian!(cc.u, cc.U, F, x, p0)
    if size(cc.U, 1) > size(cc.U, 2)
        dd_residual!(cc, x, p0)
        for i in axes(cc.U, 1)
            sx = 0.0; sr = 0.0
            for j in axes(cc.U, 2)
                aij = abs(cc.U[i, j])
                sr += aij; sx += aij * abs(x[j])
            end
            sc = sx > 0.0 ? sx : (sr > 0.0 ? sr : 1.0)
            abs(cc.u[i]) <= 1e-8 * sc || return nothing
        end
    end
    # Check Jacobian conditioning directly via SVD (runs once per candidate start pair)
    sv = _svdvals(cc.U)
    (!isempty(sv) && isfinite(sv[1]) && sv[end] > 0.0 && sv[1] / sv[end] < cond_cap) ||
        return nothing
    if strict_cert
        cert = certify_endpoint!(cc, x, p0, 1; level = :mild, pre_refined = true)
        if !is_certified(cert)
            cert = Base.inferencebarrier(_polish_pair_arb_cert)(cc, x, p0)::SolutionCertificate
        end
        is_certified(cert) || return nothing
        copyto!(x, cert.solution)
    end
    (x, copy(p0))
end

# Tier-3 fallback offset system `F_off(x; p, c) = F(x; p) - c`: tracked via `ParameterHomotopy`
# from `[p0; c0]` (`c = 1`) to `[p0; 0]` (`c = 0`).
function _build_offset_system(F::ModelKit.InterpretedSystem)
    sys = F.system
    m = length(sys.expressions)
    c_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_off_, i)) for i = 1:m]
    eqs = ModelKit.Expression[sys.expressions[i] - c_vars[i] for i = 1:m]
    all_params = vcat(sys.parameters, c_vars)
    ModelKit.InterpretedSystem(ModelKit.System(eqs, sys.variables, all_params, nothing, sys.defs))
end

# Tier 1: linear in `p` (with optional parameter-free constraint manifold `V(F_{I_0})` solved first),
# affine-projecting onto a dense scale-matched prior so all `k` parameters stay generically nonzero.
# Supports overdetermined / rank-deficient `I_p` via SVD consistency check.
function _start_pair_tier1(
    F::ModelKit.InterpretedSystem,
    I_0::Vector{Int},
    I_p::Vector{Int},
    scale_p::Vector{Float64},
    rng::Random.AbstractRNG,
    cc::CertifyCache,
    max_tries::Int,
)
    m, n = size(F)
    k = ModelKit.nparameters(F)
    mp = length(I_p)
    mp == 0 && return nothing
    u = zeros(ComplexF64, m)
    Jp = zeros(ComplexF64, m, k)
    p_zero = zeros(ComplexF64, k)
    Ap = zeros(ComplexF64, mp, k)
    rp = zeros(ComplexF64, mp)
    for attempt = 1:max_tries
        x0 = _sample_complex_unit(rng, n)
        if !isempty(I_0)
            Base.inferencebarrier(_solve_param_free!)(F, I_0, x0, p_zero)::Bool || continue
        end
        _eval_and_param_jac!(u, Jp, F, x0, p_zero)
        # Column-scaled parameter matrix `Ap[:, j] = Jp[I_p, j] * scale_p[j]`
        @inbounds for j = 1:k
            sj = scale_p[j]
            for (r, i) in enumerate(I_p)
                Ap[r, j] = Jp[i, j] * sj
            end
        end
        p_rand = ComplexF64[scale_p[j] * _rand_shell_scalar(rng) for j = 1:k]
        ModelKit.evaluate!(u, F, x0, p_rand)
        @inbounds for (r, i) in enumerate(I_p)
            rp[r] = u[i]
        end
        all(isfinite, rp) || continue
        Δps, ok, _, rk = _damped_svd_solve(Ap, rp; tol = 1e-11)
        (ok && rk > 0) || continue
        # Check linear consistency `Ap * Δps ≈ rp` (handles mp > k or dependent rows in I_p!)
        res_lin = LinearAlgebra.norm(Ap * Δps .- rp)
        res_lin <= 1e-9 * max(1.0, LinearAlgebra.norm(rp)) || continue
        p0 = ComplexF64[p_rand[j] - scale_p[j] * Δps[j] for j = 1:k]
        cond_cap = attempt <= 10 ? 1e10 : 1e13
        res = _polish_and_verify_pair(F, x0, p0, cc; cond_cap, strict_cert = attempt <= 20)
        res === nothing || return res
    end
    nothing
end

# Tier 2: adaptive Levenberg–Marquardt / truncated-SVD Gauss–Newton jointly on `(x, p) ∈ C^(n + k)`
# using exact analytic `[J_x F  J_p F]` (handles both square and overdetermined / rank-deficient
# incidence manifolds such as 15×9 essential matrix or 16×12 SO(3) pose).
function _start_pair_tier2(
    F::ModelKit.InterpretedSystem,
    I_0::Vector{Int},
    scale_p::Vector{Float64},
    rng::Random.AbstractRNG,
    cc::CertifyCache,
    max_tries::Int,
)
    m, n = size(F)
    k = ModelKit.nparameters(F)
    u = zeros(ComplexF64, m)
    Jx = zeros(ComplexF64, m, n)
    Jp = zeros(ComplexF64, m, k)
    Jjoint = zeros(ComplexF64, m, n + k)
    x_try = zeros(ComplexF64, n)
    p_try = zeros(ComplexF64, k)
    p_zero = zeros(ComplexF64, k)
    for attempt = 1:max_tries
        x = _sample_complex_unit(rng, n)
        if !isempty(I_0)
            _solve_param_free!(F, I_0, x, p_zero) || continue
        end
        p = ComplexF64[scale_p[j] * _rand_shell_scalar(rng) for j = 1:k]
        ModelKit.evaluate!(u, F, x, p)
        nrm = LinearAlgebra.norm(u)
        isfinite(nrm) || continue
        converged = false
        for _ = 1:55
            if nrm <= 1e-12
                converged = true
                break
            end
            _eval_and_joint_jac!(u, Jx, Jp, F, x, p)
            @inbounds for j = 1:n, i = 1:m
                Jjoint[i, j] = Jx[i, j]
            end
            @inbounds for j = 1:k
                sj = scale_p[j]
                for i = 1:m
                    Jjoint[i, n + j] = Jp[i, j] * sj
                end
            end
            s2 = max(1.0, nrm^2)
            accepted, nrm = _damped_lm_step!(Jjoint, u, nrm, (0.0, 1e-6 * s2, 1e-3 * s2, 1e-1 * s2)) do Δz, α
                @inbounds for j = 1:n
                    x_try[j] = x[j] - α * Δz[j]
                end
                @inbounds for j = 1:k
                    p_try[j] = p[j] - α * scale_p[j] * Δz[n + j]
                end
                ModelKit.evaluate!(u, F, x_try, p_try)
                LinearAlgebra.norm(u)
            end
            accepted || break
            copyto!(x, x_try)
            copyto!(p, p_try)
        end
        (converged || nrm <= 1e-10) || continue
        # Reject collapsed/exploded parameter vectors
        p_ok = true
        @inbounds for j = 1:k
            ap = abs(p[j]) / scale_p[j]
            if !isfinite(ap) || ap > 1e6
                p_ok = false
                break
            end
        end
        p_ok || continue
        cond_cap = attempt <= 15 ? 1e10 : 1e13
        res = _polish_and_verify_pair(F, x, p, cc; cond_cap, strict_cert = attempt <= 30)
        res === nothing || return res
    end
    nothing
end

# Tier 3: global fallback tracking offset homotopy `F(x; p0) - c F(x_init; p0) = 0`
# (for m > n, uses 4-path `square_up(F; mode = :matroid)` offset homotopy + full-m verification
# since an un-squared offset is algebraically inconsistent at c = 0).
function _start_pair_tier3(
    F::ModelKit.InterpretedSystem,
    scale_p::Vector{Float64},
    rng::Random.AbstractRNG,
    cc::CertifyCache,
    max_tries::Int,
)
    m, n = size(F)
    k = ModelKit.nparameters(F)
    opts = TrackerOptions(:default; max_steps = 4_000, max_dd_steps = 600, max_qd_steps = 80)
    is_over = m > n
    F_track = if is_over
        S_sq = square_up(F; mode = :matroid, seed = rand(rng, UInt64))
        size(S_sq, 1) == n || return nothing
        S_sq.squared
    else
        F
    end
    m_tr = size(F_track, 1)
    F_off = _build_offset_system(F_track)
    c0 = zeros(ComplexF64, m_tr)
    p_start = zeros(ComplexF64, k + m_tr)
    p_target = zeros(ComplexF64, k + m_tr)
    H = ParameterHomotopy(F_off, p_start, p_target)
    T = Tracker(H; options = opts)
    ntries = min(max_tries, is_over ? 8 : 12)
    inner = is_over ? 4 : 1
    for _ = 1:ntries
        p0 = is_over ? ComplexF64[scale_p[j] * _rand_shell_scalar(rng) for j = 1:k] : ComplexF64[]
        for _ = 1:inner
            x_init = _sample_complex_unit(rng, n)
            is_over || (p0 = ComplexF64[scale_p[j] * _rand_shell_scalar(rng) for j = 1:k])
            ModelKit.evaluate!(c0, F_track, x_init, p0)
            all(isfinite, c0) || continue
            @inbounds for j = 1:k
                p_start[j] = p0[j]
                p_target[j] = p0[j]
            end
            @inbounds for i = 1:m_tr
                p_start[k + i] = c0[i]
                p_target[k + i] = zero(ComplexF64)
            end
            retarget_homotopy!(H, p_start, p_target)
            set_scale!(T, [x_init])
            r = _track_segment(T, x_init)
            is_success(r) || continue
            res = _polish_and_verify_pair(F, r.x, p0, cc; cond_cap = 1e13, strict_cert = is_over)
            res === nothing || return res
        end
    end
    nothing
end

"""
    start_pair(F; prior_parameters = nothing, rng = Random.Xoshiro(), max_tries = 100)
        -> Union{Tuple{Vector{ComplexF64},Vector{ComplexF64}},Nothing}

Find a regular generic start pair `(x₀, p₀)` satisfying `F(x₀; p₀) = 0` for a square
parameterized system (`nparameters(F) > 0`) using a 3-tier strategy:

1. **Tier 1 (linear in `p`)**: solves any parameter-free equations `F_{I₀}(x₀) = 0` first,
   then projects a dense scale-matched complex prior `p_rand` onto the affine solution
   subspace `p₀ = p_rand - A(x₀)⁺ F(x₀; p_rand)` (keeping all `k` parameters generically
   nonzero) and polishes `x₀` in double-double precision.
2. **Tier 2 (nonlinear in `p` or `k < m_p`)**: damped underdetermined QR-Newton jointly on
   `(x, p) ∈ ℂ^(n+k)` using exact analytic `[J_x F  J_p F]` from `ModelKit` (zero finite
   differences).
3. **Tier 3 (fallback)**: tracks 1 path of the offset homotopy `F(x; p₀) - c F(x_init; p₀) = 0`.
"""
function start_pair(
    F::ModelKit.System;
    prior_parameters::Union{Nothing,AbstractVector} = nothing,
    rng::Random.AbstractRNG = Random.Xoshiro(),
    max_tries::Int = 100,
)
    start_pair(ModelKit.InterpretedSystem(F); prior_parameters, rng, max_tries)
end

function start_pair(
    F::ModelKit.InterpretedSystem;
    prior_parameters::Union{Nothing,AbstractVector} = nothing,
    rng::Random.AbstractRNG = Random.Xoshiro(),
    max_tries::Int = 100,
)
    m, n = size(F)
    m >= n || throw(ArgumentError(
        "start_pair requires a square or overdetermined system (m >= n), got $m × $n"))
    k = ModelKit.nparameters(F)
    k > 0 || throw(ArgumentError(
        "start_pair requires a parameterized system (nparameters(F) > 0); parameterless family synthesis is deferred"))
    max_tries >= 1 || throw(ArgumentError("max_tries must be positive, got $max_tries"))
    if prior_parameters !== nothing && length(prior_parameters) != k
        throw(DimensionMismatch(
            "expected $k prior parameters, got $(length(prior_parameters))"))
    end
    F_int = F isa ModelKit.InterpretedSystem ? F : ModelKit._interpreted(F)
    scale_p = prior_parameters === nothing ? ones(Float64, k) : _param_scales(prior_parameters)
    cc = certify_cache(F_int)
    ana = ModelKit.analyze_system(F_int.system)
    I_0, I_p = _partition_equations_by_params(F_int, rng)
    if ana.linear_in_parameters && !isempty(I_p)
        res = _start_pair_tier1(F_int, I_0, I_p, scale_p, rng, cc, max_tries)
        res === nothing || return res
    end
    res2 = Base.inferencebarrier(_start_pair_tier2)(F_int, I_0, scale_p, rng, cc, max_tries)
    res2 === nothing || return res2
    Base.inferencebarrier(_start_pair_tier3)(F_int, scale_p, rng, cc, max_tries)
end

# Check whether a user-supplied base parameter `p0` should be recentered to a generic
# complex base parameter `p_base` during seeded monodromy (real, zero-coordinate, or
# ill-conditioned at the start points).
function _needs_base_recentering(
    F_int::Union{Nothing,ModelKit.InterpretedSystem},
    starts::Vector{Vector{ComplexF64}},
    p0::Vector{ComplexF64},
    cc::Union{Nothing,CertifyCache};
    conjugation::Bool = false,
)
    # 1. Nearly real parameter vector (all imaginary parts tiny)
    all_real = true
    any_zero = false
    noise = _param_noise_level(p0)
    @inbounds for z in p0
        if abs(imag(z)) > 1e-12 * max(1.0, abs(real(z)))
            all_real = false
        end
        if abs(z) <= noise
            any_zero = true
        end
    end
    any_zero && return true
    # Keep an exactly real node for conjugation only if its seeds pass the
    # same regularity checks as a complex base. Never round a near-real base.
    all_real && !(conjugation && all(isreal, p0)) && return true
    # 2. Ill-conditioned or uncertifiable at :mild on any start point (check up to 4 starts)
    if F_int !== nothing && cc !== nothing && !isempty(starts)
        ncheck = min(length(starts), 4)
        for i = 1:ncheck
            x = starts[i]
            cert = certify_endpoint!(cc, x, p0, i; level = :mild, pre_refined = true)
            is_certified(cert) || return true
            ModelKit.evaluate_and_jacobian!(cc.u, cc.U, F_int, x, p0)
            sv = _svdvals(cc.U)
            if isempty(sv) || sv[end] == 0.0 || sv[1] / sv[end] > 1e8
                return true
            end
        end
    end
    false
end
