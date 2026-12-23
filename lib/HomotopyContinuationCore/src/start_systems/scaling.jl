# WP-SS1: Support Extraction, Pre-Solve Reductions, Exact Power-of-2 Torus Preconditioning,
# Shared Linear-Combination Segment State, and Boundary `HomotopySliceSystem`.

##############################################################################
# 1. Exact Overflow-Safe Power-of-2 Scaling (`ldexp`) across F64 / DD / QD
##############################################################################

@inline function _ldexp_exact(x::Union{Float64, Float64x2, Float64x4}, sh::Int)
    sh == 0 && return x
    while sh > 900
        x = ldexp(x, 900)
        sh -= 900
    end
    while sh < -900
        x = ldexp(x, -900)
        sh += 900
    end
    return ldexp(x, sh)
end

@inline _ldexp_complex(z::Complex{R}, sh::Int) where {R} =
    sh == 0 ? z : Complex{R}(_ldexp_exact(real(z), sh), _ldexp_exact(imag(z), sh))

function _ldexp_vec(x::AbstractVector{Complex{R}}, e_var::AbstractVector{<:Integer}) where {R}
    out = Vector{Complex{R}}(undef, length(x))
    @inbounds for j in eachindex(x)
        out[j] = _ldexp_complex(x[j], Int(e_var[j]))
    end
    return out
end

function _ldexp_vec!(x::AbstractVector{Complex{R}}, e_var::AbstractVector{<:Integer}) where {R}
    @inbounds for j in eachindex(x)
        x[j] = _ldexp_complex(x[j], Int(e_var[j]))
    end
    return x
end

##############################################################################
# 2. System Unwrapping, Parameter Specialization & Polynomial Support Extraction
##############################################################################

const _StartSystemInput = Union{
    ModelKit.System,
    ModelKit.InterpretedSystem,
    SquaredSystem,
}

@inline _unwrap_modelkit_system(F::ModelKit.System) = F
@inline _unwrap_modelkit_system(F::ModelKit.InterpretedSystem) = F.system
@inline _unwrap_modelkit_system(F::SquaredSystem) = F.original.system

function _unwrap_interpreted_system(F::_StartSystemInput)
    F isa ModelKit.InterpretedSystem && return F
    F isa SquaredSystem && return F.original
    return ModelKit.InterpretedSystem(F)
end

function _specialize_parameters(sys::ModelKit.System, p_val::Union{Nothing, AbstractVector})
    params = ModelKit.parameters(sys)
    isempty(params) && return sys
    p_val === nothing && throw(
        ArgumentError(
            "System has $(length(params)) parameter(s); pass `target_parameters` to solve or count roots."
        )
    )
    length(p_val) == length(params) || throw(
        DimensionMismatch(
            "Expected $(length(params)) target_parameters, got $(length(p_val))."
        )
    )
    sub_dict = Dict{ModelKit.Symbolic, Any}(params[k] => ComplexF64(p_val[k]) for k in eachindex(params))
    new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[
        lhs => ModelKit.subs(rhs, sub_dict) for (lhs, rhs) in ModelKit.definitions(sys)
    ]
    new_eqs = ModelKit.Expression[ModelKit.subs(eq, sub_dict) for eq in ModelKit.expressions(sys)]
    return ModelKit.System(
        new_eqs, ModelKit.variables(sys), ModelKit.Variable[],
        ModelKit.variable_groups(sys), new_defs
    )
end

function _check_polynomial_and_dims(sys::ModelKit.System)
    m, n = size(sys)
    n >= 1 || throw(ArgumentError("System must have at least 1 variable, got $m × $n."))
    m >= n || _throw_underdetermined(m, n)
    ana = ModelKit.analyze_system(sys)
    ana.is_polynomial || throw(
        ArgumentError(
            "Black-box start systems require polynomial equations; for non-polynomial or " *
                "transcendental systems use ParameterHomotopy or monodromy_solve."
        )
    )
    return ana
end

"""
    extract_polynomial_support(F, target_parameters = nothing; max_terms = typemax(Int))
        -> Union{Nothing, Tuple{Vector{Matrix{Int32}}, Vector{Vector{ComplexF64}}}}

Extract monomial exponent matrices (`n × m_i`, `Int32`) and filtered nonzero `ComplexF64`
coefficients for every equation of polynomial system `F`, inlining `defs` and specializing
`target_parameters` if present. Returns `nothing` if the total expanded term count would
exceed `max_terms` (when `max_terms < typemax(Int)`).
"""
function _estimate_expanded_terms(sys::ModelKit.System, cap::Int)
    eqs = isempty(ModelKit.definitions(sys)) ? ModelKit.expressions(sys) : ModelKit.inline_defs(sys)
    memo = Dict{Int32, Int}()
    function est(id::Int32)::Int
        haskey(memo, id) && return memo[id]
        nd = ModelKit._node(id)
        val = if nd.kind === ModelKit.NK_VAR || nd.kind === ModelKit.NK_NUM || nd.kind === ModelKit.NK_CONST
            1
        elseif nd.kind === ModelKit.NK_ADD
            s = ModelKit.lit_iszero(nd.num) ? 0 : 1
            for (tid, _) in nd.add_terms
                s += est(tid)
                s > cap && (s = cap + 1; break)
            end
            max(1, s)
        elseif nd.kind === ModelKit.NK_MUL
            p = 1
            for (bid, bexp) in nd.mul_factors
                eb = est(bid)
                e = Int(bexp)
                t = if e <= 0 || eb <= 1
                    1
                elseif e == 1
                    eb
                else
                    b = Int128(1)
                    k = min(e, eb - 1)
                    for r in 1:k
                        b = div(b * (eb + e - r), r)
                        if b > cap
                            b = Int128(cap + 1)
                            break
                        end
                    end
                    Int(b)
                end
                p = min(cap + 1, Int(min(Int128(cap + 1), Int128(p) * Int128(t))))
                p > cap && break
            end
            p
        else
            cap + 1
        end
        memo[id] = val
        return val
    end
    tot = 0
    for e in eqs
        tot += est(e.id)
        tot > cap && return cap + 1
    end
    return tot
end

function extract_polynomial_support(
        F::_StartSystemInput,
        p_val::Union{Nothing, AbstractVector} = nothing;
        max_terms::Int = typemax(Int),
    )
    sys = _specialize_parameters(_unwrap_modelkit_system(F), p_val)
    _check_polynomial_and_dims(sys)
    if max_terms < typemax(Int)
        # O(|DAG|) monomial-explosion guard (prevents OOM/hang on compact high-power circuits
        # like `algpath_waring_rank5_n15` with `(10-term sum)^15` = 1.3M terms or large dets).
        est_cap = min(typemax(Int) ÷ 4, max_terms * 4)
        _estimate_expanded_terms(sys, est_cap) > est_cap && return nothing
    end
    eqs = isempty(ModelKit.definitions(sys)) ? ModelKit.expressions(sys) : ModelKit.inline_defs(sys)
    vars = ModelKit.variables(sys)
    n = length(vars)
    m = length(eqs)
    supports = Vector{Matrix{Int32}}(undef, m)
    coeffs = Vector{Vector{ComplexF64}}(undef, m)
    total_terms = 0
    for i in 1:m
        M, c_raw = try
            ModelKit.exponents_coefficients(eqs[i], vars; unpack_coeffs = true)
        catch err
            if err isa ModelKit.PolynomialError
                throw(
                    ArgumentError(
                        "Black-box start systems require polynomial equations ($(err.msg)); " *
                            "use ParameterHomotopy or monodromy_solve for non-polynomial systems."
                    )
                )
            end
            rethrow()
        end
        keep = Int[]
        sizehint!(keep, length(c_raw))
        for k in eachindex(c_raw)
            ck = ComplexF64(c_raw[k])
            isfinite(c_raw[k]) || throw(ArgumentError("a coefficient of equation $i is not finite"))
            isfinite(ck) && iszero(ck) == iszero(c_raw[k]) || throw(
                ArgumentError(
                    "a coefficient of equation $i overflows or underflows when converted to " *
                        "ComplexF64. Rescale the equation or the variables."
                )
            )
            iszero(ck) || push!(keep, k)
        end
        mi = length(keep)
        total_terms += mi
        if max_terms < typemax(Int) && total_terms > max_terms
            return nothing
        end
        if mi == 0
            supports[i] = zeros(Int32, n, 0)
            coeffs[i] = ComplexF64[]
        else
            Ai = Matrix{Int32}(undef, n, mi)
            ci = Vector{ComplexF64}(undef, mi)
            @inbounds for (col, k) in enumerate(keep)
                ci[col] = ComplexF64(c_raw[k])
                for j in 1:n
                    Ai[j, col] = Int32(M[j, k])
                end
            end
            supports[i] = Ai
            coeffs[i] = ci
        end
    end
    return supports, coeffs
end

# Check square/overdetermined polynomial system for degree-0 equations:
# - identically zero (0 = 0): throws ArgumentError (underdetermined / positive-dimensional)
# - nonzero constant (c = 0): returns :inconsistent (0 solutions)
# - otherwise: returns :ok
function _check_degree_zero(supports::Vector{Matrix{Int32}}, coeffs::Vector{Vector{ComplexF64}})
    m = length(supports)
    n = m > 0 ? size(supports[1], 1) : 0
    nonzero_eqs = 0
    for i in 1:m
        A = supports[i]
        mi = size(A, 2)
        if mi == 0
            continue
        elseif mi == 1 && all(iszero, view(A, :, 1))
            # Nonzero constant equation c == 0 (zeros were already filtered out)
            return :inconsistent
        else
            nonzero_eqs += 1
        end
    end
    nonzero_eqs < n && throw(
        ArgumentError(
            "System has only $nonzero_eqs non-identically-zero equations in $n variables (underdetermined / positive-dimensional)."
        )
    )
    return :ok
end

# Fast degree-0 check when only `SystemAnalysis` is available (unexpanded large-DAG path)
function _check_degree_zero_analysis(sys::ModelKit.System, ana::ModelKit.SystemAnalysis)
    m, n = size(sys)
    degs = ana.total_degrees
    vars = ModelKit.variables(sys)
    F_eval = nothing
    x0 = nothing
    nonzero_eqs = 0
    for i in 1:m
        if degs[i] == 0
            if F_eval === nothing
                F_eval = ModelKit.InterpretedSystem(sys)
                x0 = zeros(ComplexF64, n)
            end
            u = zeros(ComplexF64, m)
            ModelKit.evaluate!(u, F_eval, x0, nothing)
            if !iszero(u[i])
                return :inconsistent
            end
        else
            nonzero_eqs += 1
        end
    end
    nonzero_eqs < n && throw(
        ArgumentError(
            "System has only $nonzero_eqs non-identically-zero equations in $n variables (underdetermined / positive-dimensional)."
        )
    )
    return :ok
end

function _empty_solve_result(
        targets::SolveTargets.T, certify::CertifyMode.T,
        endgame::Union{Nothing, EndgameOptions}; expected::Union{Nothing, Int} = 0
    )
    seconds = Dict(:first => 0.0, :retrack => 0.0, :verify => 0.0, :certify => 0.0, :endgame => 0.0)
    cert = certify === CertifyMode.None ? nothing : CertificationResult(Certificate[], Int[], Tuple{Int, Int}[])
    return SolveResult(
        PathRecord[], Vector{Int}[], Int[], expected, Int[], seconds, cert,
        endgame, SingularCluster[], :none, _to_symbol(targets)
    )
end

##############################################################################
# 3. Within-Equation log₂-Covariance SPD Ridge Torus Scaling (Exact Powers of 2)
##############################################################################

"""
    TorusScaling

Exact power-of-2 variable and equation torus scaling:
`x_j = 2^(e_var[j]) * y_j`, `f̃_i(y) = 2^(r_eq[i]) * f_i(2^e_var ⊙ y)`.
Zero mantissa rounding across `Float64`, `ComplexDF64`, `ComplexQD`, and `Arb`.
"""
struct TorusScaling
    e_var::Vector{Int}
    r_eq::Vector{Int}
    d_scale::Vector{Float64}
    c_scale::Vector{Float64}
    is_identity::Bool
end

function identity_torus_scaling(n::Int)
    return TorusScaling(zeros(Int, n), zeros(Int, n), ones(Float64, n), ones(Float64, n), true)
end

"""
    compute_torus_scaling(supports, coeffs; λ = 1e-3, max_exp = 450)
        -> (TorusScaling, Vector{Vector{ComplexF64}})

Solve the regularized within-equation `log₂`-covariance SPD ridge problem for variable
exponents `v` (`λ = 1e-3`), round to exact integer binary powers `e_j = clamp(round(v_j), ±max_exp)`
and `r_i = clamp(round(-mean_k(log2|c_{i,k}| + ⟨a_{i,k}, e⟩)), ±max_exp)`, and scale
coefficients bit-exactly via two-step `ldexp`.
"""
function compute_torus_scaling(
        supports::Vector{Matrix{Int32}},
        coeffs::Vector{Vector{ComplexF64}};
        λ::Float64 = 1.0e-3,
        max_exp::Int = 450,
    )
    n = length(supports)
    H = Matrix{Float64}(LinearAlgebra.I * λ, n, n)
    g = zeros(Float64, n)
    a_bar = zeros(Float64, n)
    da = zeros(Float64, n)

    for i in 1:n
        A = supports[i]
        c = coeffs[i]
        mi = length(c)
        mi <= 1 && continue
        inv_m = 1.0 / mi
        fill!(a_bar, 0.0)
        b_bar = 0.0
        @inbounds for k in 1:mi
            bk = log2(abs(c[k]))
            b_bar += bk
            for j in 1:n
                a_bar[j] += Float64(A[j, k])
            end
        end
        b_bar *= inv_m
        a_bar .*= inv_m

        @inbounds for k in 1:mi
            db = log2(abs(c[k])) - b_bar
            for j in 1:n
                da[j] = Float64(A[j, k]) - a_bar[j]
            end
            for col in 1:n
                dac = da[col] * inv_m
                g[col] -= db * dac
                for row in 1:n
                    H[row, col] += da[row] * dac
                end
            end
        end
    end

    v = try
        _dense_cholesky!(H) \ g
    catch
        _dense_solve(H, g)
    end
    e_var = Int[isfinite(v[j]) ? clamp(round(Int, v[j]), -max_exp, max_exp) : 0 for j in 1:n]
    d_scale = Float64[exp2(ej) for ej in e_var]

    r_eq = Vector{Int}(undef, n)
    c_scale = Vector{Float64}(undef, n)
    scaled_coeffs = Vector{Vector{ComplexF64}}(undef, n)
    for i in 1:n
        A = supports[i]
        c = coeffs[i]
        mi = length(c)
        if mi == 0
            r_eq[i] = 0
            c_scale[i] = 1.0
            scaled_coeffs[i] = ComplexF64[]
            continue
        end
        mean_log2 = 0.0
        @inbounds for k in 1:mi
            dot_ae = 0
            for j in 1:n
                dot_ae += Int(A[j, k]) * e_var[j]
            end
            mean_log2 += log2(abs(c[k])) + dot_ae
        end
        mean_log2 /= mi
        ri = isfinite(mean_log2) ? clamp(round(Int, -mean_log2), -max_exp, max_exp) : 0
        r_eq[i] = ri
        c_scale[i] = exp2(ri)
        sc = Vector{ComplexF64}(undef, mi)
        @inbounds for k in 1:mi
            dot_ae = 0
            for j in 1:n
                dot_ae += Int(A[j, k]) * e_var[j]
            end
            sc[k] = _ldexp_complex(c[k], ri + dot_ae)
        end
        scaled_coeffs[i] = sc
    end

    is_id = all(iszero, e_var) && all(iszero, r_eq)
    return TorusScaling(e_var, r_eq, d_scale, c_scale, is_id), scaled_coeffs
end

"""
    compute_dag_scaling(sys::ModelKit.System; max_exp = 200) -> TorusScaling

Fallback exact power-of-2 row balancing for large unexpanded polynomial DAGs where monomial
support extraction was skipped (`supports === nothing`). Evaluates `sys` at deterministic
unit-torus probes so each equation row has magnitude `O(1)` relative to `γ_i (x_i^{d_i} - 1)`
without changing variable coordinates (`e_var == 0`).
"""
function compute_dag_scaling(sys::ModelKit.System; max_exp::Int = 200)
    m, n = size(sys)
    F_eval = ModelKit.InterpretedSystem(sys)
    n_probes = 4
    rng = Random.Xoshiro(0x51a1e00d9b7c3f21)
    x_probe = Vector{ComplexF64}(undef, n)
    u_probe = Vector{ComplexF64}(undef, m)
    mags = Matrix{Float64}(undef, m, n_probes)
    for k in 1:n_probes
        @inbounds for j in 1:n
            x_probe[j] = cis(2π * rand(rng))
        end
        ModelKit.evaluate!(u_probe, F_eval, x_probe, nothing)
        @inbounds for i in 1:m
            mags[i, k] = abs(u_probe[i])
        end
    end
    r_eq = Vector{Int}(undef, m)
    c_scale = Vector{Float64}(undef, m)
    buf = Vector{Float64}(undef, n_probes)
    @inbounds for i in 1:m
        cnt = 0
        for k in 1:n_probes
            v = mags[i, k]
            if isfinite(v) && v > 0.0
                cnt += 1
                buf[cnt] = log2(v)
            end
        end
        if cnt == 0
            r_eq[i] = 0
            c_scale[i] = 1.0
        else
            # Partial sort / median of up to 4 finite log2 magnitudes
            for a in 2:cnt
                key = buf[a]
                b = a - 1
                while b >= 1 && buf[b] > key
                    buf[b + 1] = buf[b]
                    b -= 1
                end
                buf[b + 1] = key
            end
            med = isodd(cnt) ? buf[(cnt + 1) >> 1] : 0.5 * (buf[cnt >> 1] + buf[(cnt >> 1) + 1])
            ri = isfinite(med) ? clamp(round(Int, -med), -max_exp, max_exp) : 0
            r_eq[i] = ri
            c_scale[i] = exp2(ri)
        end
    end
    e_var = zeros(Int, n)
    d_scale = ones(Float64, n)
    return TorusScaling(e_var, r_eq, d_scale, c_scale, all(iszero, r_eq))
end

function _dag_scaling_needs_poly_rebuild(
        supports::Vector{Matrix{Int32}},
        coeffs::Union{Nothing, Vector{Vector{ComplexF64}}},
        sc::TorusScaling,
    )
    for r in sc.r_eq
        abs(r) > 250 && return true
    end
    for e in sc.e_var
        abs(e) > 200 && return true
    end
    # Check if evaluating unscaled eq_i(2^e .* y) at |y| ~ 1 could overflow/underflow Float64
    for i in eachindex(supports)
        A = supports[i]
        mi = size(A, 2)
        @inbounds for k in 1:mi
            shift = 0
            for j in axes(A, 1)
                shift += Int(A[j, k]) * sc.e_var[j]
            end
            abs(shift) > 350 && return true
            if coeffs !== nothing
                ck = abs(coeffs[i][k])
                if ck > 0.0
                    lg = log2(ck) + shift
                    (lg > 500.0 || lg < -500.0) && return true
                end
            end
        end
    end
    return false
end

function build_scaled_system(
        sys_spec::ModelKit.System,
        sc::TorusScaling;
        supports::Union{Nothing, Vector{Matrix{Int32}}} = nothing,
        scaled_coeffs::Union{Nothing, Vector{Vector{ComplexF64}}} = nothing,
        raw_coeffs::Union{Nothing, Vector{Vector{ComplexF64}}} = nothing,
        prefer_horner::Bool = false,
    )
    sc.is_identity && return sys_spec
    vars = ModelKit.variables(sys_spec)
    n = length(vars)
    # Preserve the exact user DAG via exact power-of-2 substitutions `vars[j] => 2^e_j * vars[j]`
    # and `eq_i => 2^r_i * eq_i`! Expanding factored expressions like `(0.2 + sigmaB)*(...)` into
    # Float64 monomials breaks exact algebraic cancellations by ~1e-16 and creates phantom roots at
    # `~1/eps`. Only reconstruct from `ldexp`-scaled monomials when explicitly requested or when
    # intermediate unscaled powers would risk Float64 overflow/underflow.
    if supports !== nothing && scaled_coeffs !== nothing &&
            (prefer_horner || _dag_scaling_needs_poly_rebuild(supports, raw_coeffs, sc))
        eqs_sc = Vector{ModelKit.Expression}(undef, n)
        for i in 1:n
            p_i = ModelKit.poly_from_exponents_coefficients(supports[i], scaled_coeffs[i], vars)
            eqs_sc[i] = ModelKit.horner(p_i, vars)
        end
        return ModelKit.System(eqs_sc, vars, ModelKit.Variable[], ModelKit.variable_groups(sys_spec))
    end
    # DAG-preserving power-of-2 substitution (bit-exact in F64/DD/QD/Arb; preserves factored
    # expressions and `defs`!)
    sub_dict = Dict{ModelKit.Symbolic, Any}(
        vars[j] => (
            sc.e_var[j] == 0 ? ModelKit.Expression(vars[j]) :
                ModelKit.Expression(sc.d_scale[j]) * vars[j]
        )
            for j in 1:n
    )
    new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[
        lhs => ModelKit.subs(rhs, sub_dict) for (lhs, rhs) in ModelKit.definitions(sys_spec)
    ]
    orig_eqs = ModelKit.expressions(sys_spec)
    new_eqs = Vector{ModelKit.Expression}(undef, length(orig_eqs))
    for i in eachindex(orig_eqs)
        ei = ModelKit.subs(orig_eqs[i], sub_dict)
        new_eqs[i] = sc.r_eq[i] == 0 ? ei : ModelKit.Expression(sc.c_scale[i]) * ei
    end
    return ModelKit.System(new_eqs, vars, ModelKit.Variable[], ModelKit.variable_groups(sys_spec), new_defs)
end

function _unscale_records_and_clusters(R::SolveResult, e_var::Vector{Int})
    return _map_records_and_clusters(
        R,
        r -> (
            _ldexp_vec(r.x, e_var),
            let xe = r.x_ext
                xe === nothing ? nothing : _ldexp_vec(xe, e_var)
            end,
        ),
        a -> PathResult(
            a.status, _ldexp_vec(a.x, e_var), a.t, a.accuracy,
            a.accepted_steps, a.rejected_steps, a.factorizations, a.solves,
            a.x_ext === nothing ? nothing : _ldexp_vec(a.x_ext, e_var),
            a.reason, a.cost_units, a.chk_t,
            a.chk_x === nothing ? nothing : _ldexp_vec(a.chk_x, e_var)
        ),
        (eg, _, _) -> EndgameResult(
            eg.kind, _ldexp_vec(eg.x, e_var),
            eg.winding, eg.accuracy, eg.cond, eg.radius, eg.steps, eg.confirmation,
            eg.x_ext === nothing ? nothing : _ldexp_vec(eg.x_ext, e_var)
        ),
        pt -> _ldexp_vec(pt, e_var)
    )
end

# Bit-exact unscaling of a SolveResult tracked on F̃(y) back to original coordinates x_j = ldexp(y_j, e_j),
# followed by Krawczyk certification directly on the unscaled system `F_cert` at `q_cert`.
function _unscale_solve_result(
        R::SolveResult,
        sc::TorusScaling,
        F_cert::ModelKit.InterpretedSystem,
        q_cert::Union{Nothing, Vector{ComplexF64}};
        certify::CertifyMode.T,
        workers::Int,
        rtol::Float64,
    )
    sc.is_identity && return R
    unscaled_records, unscaled_clusters = _unscale_records_and_clusters(R, sc.e_var)
    conflicts = [copy(c) for c in R.conflicts]
    unsure = copy(R.unsure)
    seconds = copy(R.seconds)
    cert_out = _certify_records!(
        unscaled_records, conflicts, unsure, F_cert, q_cert,
        R.endgame, certify, rtol, seconds; workers
    )
    return with_fields(
        R; records = unscaled_records, conflicts, unsure, seconds,
        certification = cert_out, clusters = unscaled_clusters
    )
end

# Lift an ab-initio SolveResult solved on `torn.system` back to the full `n`-variable space
# and certify rigorously on the full system `(F_full, q_full)`.
function _lift_ab_initio_torn_result(
        R_core::SolveResult,
        torn::ModelKit.TornSystem,
        F_sys_q::ModelKit.InterpretedSystem,
        F_orig::ModelKit.InterpretedSystem,
        q_orig::Union{Nothing, Vector{ComplexF64}};
        certify::CertifyMode.T,
        workers::Int,
        rtol::Float64,
    )
    core_idx = torn.core_var_indices
    n_full = length(torn.original.variables)
    n_core = length(core_idx)
    plan = _torn_plan(F_sys_q, torn)
    F_lift = plan.F_lift
    ev_dd = ModelKit.tapes(F_lift.cache, Vector{ComplexDF64}).eval
    q_empty = ComplexF64[]
    q_dd = ComplexDF64[]
    x_dd_buf = zeros(ComplexDF64, n_core)
    out_dd_buf = zeros(ComplexDF64, n_full)

    lifted_records, lifted_clusters = _lift_torn_records_and_clusters(
        R_core, F_lift, ev_dd, core_idx, n_full, q_empty, q_dd, q_dd, x_dd_buf, out_dd_buf
    )
    conflicts = [copy(c) for c in R_core.conflicts]
    unsure = copy(R_core.unsure)
    seconds = copy(R_core.seconds)
    ok_idx = Int[i for i in eachindex(lifted_records) if is_success(lifted_records[i])]

    lifted_cert = if certify === CertifyMode.None
        nothing
    elseif isempty(ok_idx)
        CertificationResult(Certificate[], Int[], Tuple{Int, Int}[])
    elseif q_orig === nothing && R_core.certification !== nothing &&
            size(F_orig, 1) == size(F_orig, 2)
        t0 = time()
        c = _lift_certificates(
            R_core.certification, F_orig, F_lift, torn, q_empty, _to_symbol(certify),
            ev_dd, q_dd, x_dd_buf, out_dd_buf
        )
        for (k, cert_k) in enumerate(c.certificates)
            if cert_k.certified && k <= length(ok_idx)
                rec = lifted_records[ok_idx[k]]
                copyto!(rec.x, cert_k.solution)
                rec.endgame !== nothing && copyto!(rec.endgame.x, cert_k.solution)
            end
        end
        _reconcile_cert_conflicts!(
            conflicts, unsure, c, ok_idx, lifted_records,
            R_core.endgame, certify, rtol
        )
        seconds[:certify] = get(seconds, :certify, 0.0) + (time() - t0)
        c
    else
        _certify_records!(
            lifted_records, conflicts, unsure, F_orig, q_orig,
            R_core.endgame, certify, rtol, seconds; workers, tighten_undecided = false
        )
    end

    _fill_residuals!(lifted_records, F_orig, q_orig)
    return with_fields(
        R_core; records = lifted_records, conflicts, unsure, seconds,
        certification = lifted_cert, clusters = lifted_clusters
    )
end

##############################################################################
# 4. Shared `AbstractLinearBlendHomotopy` Protocol (`H = (1 - c) F + c G`)
##############################################################################

abstract type AbstractLinearBlendHomotopy <: AbstractSolverHomotopy end

Base.size(H::AbstractLinearBlendHomotopy) = size(H.F)
can_reverse(::AbstractLinearBlendHomotopy) = false
supports_complex_detours(::AbstractLinearBlendHomotopy) = true
homotopy_is_linear_t(::AbstractLinearBlendHomotopy) = true
homotopy_param_dim(::AbstractLinearBlendHomotopy) = 0
homotopy_lu(H::AbstractLinearBlendHomotopy, n::Integer) =
    H.jac_subset_F ? solver_lu(H.F, n) : SolverLU(SplitLU(Int(n)))
homotopy_lu(H::AbstractLinearBlendHomotopy, m::Integer, n::Integer) =
    H.jac_subset_F ? solver_lu(H.F, m, n) :
    (Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : SolverLU(SplitLU(Int(n))))
allow_batch_schur(H::AbstractLinearBlendHomotopy) = H.jac_subset_F
target_system_and_params(H::AbstractLinearBlendHomotopy) = (H.F, nothing)
slice_system_and_params(H::AbstractLinearBlendHomotopy, r_e::Real) =
    r_e == 0 ? (H.F, nothing) : (HomotopySliceSystem(H, Float64(r_e)), nothing)
make_segment(::AbstractLinearBlendHomotopy) = make_chord_segment()
homotopy_prepare_taylor!(H::AbstractLinearBlendHomotopy, S::ChordSegment, at, ::Nothing) =
    (set_remaining!(S, H, at); nothing)
homotopy_prepare_taylor!(::AbstractLinearBlendHomotopy, ::ChordSegment, at, ::Extended) = nothing

_is_chart_homotopy(::AbstractLinearBlendHomotopy) = false
function chart_source_system(H::AbstractLinearBlendHomotopy)
    _is_chart_homotopy(H) && return nothing
    csys = certifiable(H.F)
    return csys isa ModelKit.InterpretedSystem &&
        ModelKit.analyze_system(csys.system).is_polynomial ? csys.system : nothing
end

# Align chart equation clearing powers `degs[i][cg]` to exact target multidegrees `target_deg(i, cg)`
# (shared by TotalDegreeHomotopy and MultiHomogeneousHomotopy).
function _align_chart_degrees(
        S_orig::ModelKit.System,
        S_chart::ModelKit.System,
        spec::ChartSpec,
        degs::Vector{Vector{Int}},
        n::Int,
        n_groups::Int,
        target_deg::F,
    ) where {F}
    length(degs) == n || return nothing
    zvars = ModelKit.variables(S_chart)
    eqs_c = copy(ModelKit.expressions(S_chart))
    orig_eqs = nothing
    for i in 1:n
        di = degs[i]
        need_expand = any(cg -> di[cg] > target_deg(i, cg), 1:n_groups)
        need_mul = any(cg -> di[cg] < target_deg(i, cg), 1:n_groups)
        (need_expand || need_mul) || continue
        cur_expr = eqs_c[i]
        cur_d = di
        if need_expand
            if orig_eqs === nothing
                orig_eqs = isempty(ModelKit.definitions(S_orig)) ?
                    ModelKit.expressions(S_orig) : ModelKit.inline_defs(S_orig)
            end
            (sum(di) <= 12 && ModelKit.dag_node_count(orig_eqs[i]) <= 512) || return nothing
            ex_exp = ModelKit.expand(orig_eqs[i])
            S_row = ModelKit.System(
                ModelKit.Expression[ex_exp], ModelKit.variables(S_orig),
                ModelKit.parameters(S_orig)
            )
            res_row = _build_chart_system_with_degs(S_row, spec)
            res_row === nothing && return nothing
            row_sys, row_degs = res_row
            row_d = row_degs[1]
            any(cg -> row_d[cg] > target_deg(i, cg), 1:n_groups) && return nothing
            cur_d = row_d
            cur_expr = ModelKit.expressions(row_sys)[1]
            row_zvars = ModelKit.variables(row_sys)
            if row_zvars != zvars
                cur_expr = ModelKit.subs(cur_expr, row_zvars => zvars)
            end
        end
        for cg in 1:n_groups
            diff = target_deg(i, cg) - cur_d[cg]
            if diff > 0
                zp = ModelKit.Expression(zvars[spec.pivots[cg]])
                cur_expr = diff == 1 ? cur_expr * zp : cur_expr * zp^diff
            end
        end
        eqs_c[i] = cur_expr
    end
    return ModelKit.System(eqs_c, zvars, ModelKit.parameters(S_chart))
end

# Unified F64 / DD / QD / 8-wide SIMD evaluation & Taylor dispatch for all linear-blend
# homotopies. Concrete subtypes only implement `_blend_eval_and_jac!`, `_blend_taylor!`,
# `_blend_ext_aux`, `_blend_batch_buf`, and `init_batch_homotopy!`.
function homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::AbstractLinearBlendHomotopy, S::ChordSegment, x::AbstractVector, at, ::Nothing = nothing
    )
    set_remaining!(S, H, at)
    c, omc = S.c, S.omc
    if iszero(c)
        ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
        return nothing
    end
    iszero(omc) || ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
    _blend_eval_and_jac!(u, U, H, x, c, omc, nothing)
    return nothing
end

function homotopy_eval!(
        u::Vector{ComplexF64}, H::AbstractLinearBlendHomotopy, S::ChordSegment,
        x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
    )
    reuse_at || set_remaining!(S, H, at)
    c, omc = S.c, S.omc
    if iszero(c)
        ModelKit.evaluate!(u, H.F, x, nothing)
        return nothing
    end
    iszero(omc) || ModelKit.evaluate!(u, H.F, x, nothing)
    _blend_eval_and_jac!(u, nothing, H, x, c, omc, nothing)
    return nothing
end

function homotopy_eval!(
        u::Vector{ComplexDF64}, H::AbstractLinearBlendHomotopy, S::ChordSegment,
        x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
    )
    cE, omcE, _ = chord_parameters(ComplexDF64, S, at)
    if iszero(cE)
        ModelKit.evaluate!(u, H.F, x, nothing)
        return nothing
    end
    iszero(omcE) || ModelKit.evaluate!(u, H.F, x, nothing)
    _blend_eval_and_jac!(u, nothing, H, x, cE, omcE, _blend_ext_aux(ComplexDF64, H, B))
    return nothing
end

function homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::AbstractLinearBlendHomotopy,
        S::ChordSegment, x::Vector{E}, at, B::Extended{E}
    ) where {E}
    cE, omcE, _ = chord_parameters(E, S, at)
    if iszero(cE)
        ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
        return nothing
    end
    iszero(omcE) || ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
    _blend_eval_and_jac!(u, U, H, x, cE, omcE, _blend_ext_aux(E, H, B))
    return nothing
end

function homotopy_eval!(
        u::Vector{E}, H::AbstractLinearBlendHomotopy, S::ChordSegment,
        x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
    ) where {E}
    cE, omcE, _ = chord_parameters(E, S, at)
    if iszero(cE)
        ModelKit.evaluate!(u, H.F, x, nothing)
        return nothing
    end
    iszero(omcE) || ModelKit.evaluate!(u, H.F, x, nothing)
    _blend_eval_and_jac!(u, nothing, H, x, cE, omcE, _blend_ext_aux(E, H, B))
    return nothing
end

function homotopy_taylor!(
        u::Vector{ComplexF64}, ::Val{K}, H::AbstractLinearBlendHomotopy,
        S::ChordSegment, tx, at, ::Nothing; incremental::Bool = false
    ) where {K}
    ModelKit.taylor!(H.tf_f64, Val(K), H.F, tx, nothing; incremental, assign_highest_order_only = false)
    _blend_taylor!(u, Val(K), H, H.tf_f64.data, tx, S.c, S.omc, S.dc, nothing; incremental)
    return nothing
end

function homotopy_taylor!(
        u::Vector{E}, ::Val{K}, H::AbstractLinearBlendHomotopy,
        S::ChordSegment, tx, at, B::Extended{E}; incremental::Bool = false
    ) where {K, E}
    c0, omc0, c1 = chord_parameters(E, S, at)
    aux = _blend_ext_aux(E, H, B)
    tf = _blend_tf(H, aux)
    ModelKit.taylor!(tf, Val(K), H.F, tx, nothing; incremental, assign_highest_order_only = false)
    _blend_taylor!(u, Val(K), H, tf.data, tx, c0, omc0, c1, aux; incremental)
    return nothing
end

function can_batch_track(H::AbstractLinearBlendHomotopy, options::TrackerOptions)
    _is_chart_homotopy(H) && return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    return n >= 1 && m == n && (n <= BATCH_MAX_DENSE_N || (H.jac_subset_F && schur_layout(F_int) !== nothing))
end

batch_eval_target(H::AbstractLinearBlendHomotopy) = batch_eval_system(H.F)
batch_scaling(H::AbstractLinearBlendHomotopy) = batch_scaling(H.F)

@inline function set_batch_chord!(
        ::BatchWorkspace, H::AbstractLinearBlendHomotopy,
        ca::Float64, cb::Float64, ::Bool
    )
    B = _blend_batch_buf(H)
    B.dc8 = ComplexVec8(ComplexF64(cb - ca))
    return nothing
end

@inline function pack_batch_homotopy!(
        W::BatchWorkspace, H::AbstractLinearBlendHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, ::Bool
    )
    B = _blend_batch_buf(H)
    r_buf = W.r_buf
    d = ca - cb
    om_cb = 1.0 - cb
    cr = ntuple(w -> @inbounds(is_chord ? (cb + r_buf[w] * d) : r_buf[w]), Val(BATCH_W))
    omr = ntuple(w -> @inbounds(is_chord ? (om_cb - r_buf[w] * d) : (1.0 - r_buf[w])), Val(BATCH_W))
    zi = ntuple(_ -> 0.0, Val(BATCH_W))
    B.c8 = ComplexVec8(cr, zi)
    B.omc8 = ComplexVec8(omr, zi)
    return nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace, H::AbstractLinearBlendHomotopy)
    B = _blend_batch_buf(H)
    ModelKit.evaluate_and_jacobian!(W.u8, W.U8, W.F_int, W.x8, nothing)
    _blend_eval_and_jac!(W.u8, W.U8, H, W.x8, B.c8, B.omc8, B)
    return nothing
end

@inline function batch_taylor!(
        W::BatchWorkspace, H::AbstractLinearBlendHomotopy, ::Val{K}, tx;
        incremental::Bool = false
    ) where {K}
    B = _blend_batch_buf(H)
    ModelKit.taylor!(B.tf8, Val(K), W.F_int, tx, nothing; incremental, assign_highest_order_only = false)
    _blend_taylor!(W.u8, Val(K), H, B.tf8.data, tx, B.c8, B.omc8, B.dc8, B; incremental)
    return nothing
end

##############################################################################
# 5. Boundary Fiber `HomotopySliceSystem` (`c = r_e`) for `DuplicateCache`
##############################################################################

"""
    HomotopySliceSystem(H, r_e)

Fixed-time fiber `x ↦ H(x, r_e)` of any non-parametric `AbstractSolverHomotopy`, used by
[`slice_system_and_params`](@ref) so boundary duplicate detection refines endpoints in
double-double precision on the exact `c = r_e` homotopy fiber rather than `c = 0`.
"""
struct HomotopySliceSystem{H <: AbstractSolverHomotopy, Seg, Aux}
    H::H
    r_e::Float64
    seg::Seg
    dd_buf::DDResidualBuf{Aux}
end

function HomotopySliceSystem(H::AbstractSolverHomotopy, r_e::Real)
    H = solver_homotopy(H)
    m, n = size(H)
    seg = make_segment(H)
    set_segment!(seg, H, 1.0, 0.0)
    set_remaining!(seg, H, Float64(r_e))
    ddb = DDResidualBuf(H, m, n)
    return HomotopySliceSystem(H, Float64(r_e), seg, ddb)
end

Base.size(S::HomotopySliceSystem) = size(S.H)
Base.size(S::HomotopySliceSystem, d::Integer) = size(S.H)[d]
ModelKit.parameters(::HomotopySliceSystem) = ModelKit.Variable[]
ModelKit.nparameters(::HomotopySliceSystem) = 0
solver_lu(S::HomotopySliceSystem, n::Integer) = homotopy_lu(S.H, n)
solver_lu(S::HomotopySliceSystem, m::Integer, n::Integer) = homotopy_lu(S.H, m, n)
certifiable(::HomotopySliceSystem) = nothing
worker_system(S::HomotopySliceSystem) = HomotopySliceSystem(worker_homotopy(S.H), S.r_e)

function ModelKit.evaluate_and_jacobian!(
        u, U, S::HomotopySliceSystem,
        x::AbstractVector{ComplexF64}, p = nothing
    )
    homotopy_eval_and_jac!(u, U, S.H, S.seg, x, S.r_e, nothing)
    return nothing
end

function ModelKit.evaluate!(
        u, S::HomotopySliceSystem,
        x::AbstractVector{ComplexF64}, p = nothing
    )
    homotopy_eval!(u, S.H, S.seg, x, S.r_e, nothing)
    return u
end

function ModelKit.evaluate!(
        u, S::HomotopySliceSystem,
        x::AbstractVector{ComplexDF64}, p = nothing
    )
    homotopy_eval!(u, S.H, S.seg, x, S.r_e, S.dd_buf)
    return u
end

# Post-filter coordinate-hyperplane endpoints {x_j = 0} when `only_torus = true`:
# On the algebraic torus (ℂ*)^n, {x_j = 0} lies on the boundary at infinity (∂(ℂ*)^n).
Base.@nospecializeinfer @noinline function _coord_zero_residual_ok(
        F_cert::ModelKit.InterpretedSystem,
        q_cert::Union{Nothing, Vector{ComplexF64}},
        x_pt::AbstractVector{E},
        j::Int,
    ) where {E}
    m, n = size(F_cert)
    q_e = q_cert === nothing ? nothing : (E === ComplexF64 ? q_cert : E.(q_cert))
    u_x = Vector{E}(undef, m)
    J_x = Matrix{E}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u_x, J_x, F_cert, x_pt, q_e)
    x_zero = copy(x_pt)
    x_zero[j] = zero(E)
    u_z = Vector{E}(undef, m)
    ModelKit.evaluate!(u_z, F_cert, x_zero, q_e)
    ε_base = E === ComplexF64 ? 1.0e-10 : 1.0e-24
    @inbounds for i in 1:m
        uz_i = Float64(abs(u_z[i]))
        isfinite(uz_i) || return false
        ux_i = Float64(abs(u_x[i]))
        row_scale = ux_i
        for k in 1:n
            row_scale += Float64(abs(J_x[i, k])) * Float64(abs(x_pt[k]))
        end
        uz_i <= 100.0 * ux_i + ε_base * row_scale || return false
    end
    true
end

Base.@nospecializeinfer @noinline function _endpoint_on_coord_hyperplane(
        r::PathRecord,
        cert::Union{Nothing, Certificate},
        d_scale::Union{Nothing, Vector{Float64}} = nothing,
        F_cert::Union{Nothing, ModelKit.InterpretedSystem} = nothing,
        q_cert::Union{Nothing, Vector{ComplexF64}} = nothing,
    )
    if cert !== nothing && is_certified(cert)
        if cert.arb_enclosure !== nothing
            n_c = size(cert.arb_enclosure, 1)
            for j in 1:n_c
                Arblib.contains_zero(cert.arb_enclosure[j, 1]) && return true
            end
            return false
        end
        for (j, b) in enumerate(cert.enclosure)
            if !_box_excludes_zero(b)
                if F_cert === nothing || _coord_zero_residual_ok(F_cert, q_cert, cert.solution, j)
                    return true
                end
            end
        end
        return false
    end
    x_ext = r.x_ext
    x_pt = x_ext !== nothing ? x_ext : r.x
    for j in eachindex(x_pt)
        sj = (d_scale !== nothing && j <= length(d_scale) && d_scale[j] > 0.0) ?
            d_scale[j] : max(1.0, Float64(LinearAlgebra.norm(x_pt, Inf)))
        if Float64(abs(x_pt[j])) <= 1.0e-12 * sj
            if F_cert === nothing || _coord_zero_residual_ok(F_cert, q_cert, x_pt, j)
                return true
            end
        end
    end
    false
end

Base.@nospecializeinfer @noinline function _filter_torus_boundary!(
        R::SolveResult;
        d_scale::Union{Nothing, Vector{Float64}} = nothing,
        F_cert::Union{Nothing, ModelKit.InterpretedSystem} = nothing,
        q_cert::Union{Nothing, Vector{ComplexF64}} = nothing,
    )::SolveResult
    ok_before = Int[r.start for r in R.records if is_success(r)]
    cert_map = Dict{Int, Certificate}()
    if R.certification !== nothing
        for (k, idx) in enumerate(ok_before)
            k <= length(R.certification.certificates) && (cert_map[idx] = R.certification.certificates[k])
        end
    end
    dropped = Set{Int}()
    for r in R.records
        if is_success(r)
            if _endpoint_on_coord_hyperplane(r, get(cert_map, r.start, nothing), d_scale, F_cert, q_cert)
                r.status = :at_infinity
                r.kind = :at_infinity
                r.cluster = 0
                push!(dropped, r.start)
            end
        elseif r.kind === :singular
            if _endpoint_on_coord_hyperplane(r, nothing, d_scale, F_cert, q_cert)
                r.status = :at_infinity
                r.kind = :at_infinity
                r.cluster = 0
                push!(dropped, r.start)
            end
        end
    end
    isempty(dropped) && return R
    new_conflicts, new_unsure, new_cert, new_clusters = _prune_dropped_records!(
        R.records, R.conflicts, R.unsure, R.certification, R.clusters, dropped, cert_map
    )
    with_fields(
        R; conflicts = new_conflicts, unsure = new_unsure,
        certification = new_cert, clusters = new_clusters
    )
end
