# Valuation-guided multi-projective and weighted-projective charts (ℙ^n, ℙ(w), (ℙ^1)^n
# partial inversion, subset projective, and multi-scale products ∏ ℙ^{|S_g|}) plus rigorous
# Krawczyk certified-at-infinity. Polynomial systems only (checked via `ModelKit.analyze_system`).

struct ChartSpec
    groups::Vector{Vector{Int}} # disjoint sorted variable groups; union ⊆ 1:n
    pivots::Vector{Int}         # pivots[g] ∈ groups[g]
    group_of::Vector{Int}       # length n: 0 = affine, g = group index
    σ::Vector{Float64}          # exact power-of-2 coordinate scales
    weights::Vector{Int}        # length n: 0 for affine, integer w_j ≥ 1 for j ∈ groups[g]
end

function ChartSpec(
        groups::Vector{Vector{Int}}, pivots::Vector{Int}, σ_in::AbstractVector{<:Real},
        weights_in::Union{Nothing, AbstractVector{Int}} = nothing
    )
    n = length(σ_in)
    # Canonicalize: sort each group, sort groups by first element
    ng = length(groups)
    keyed = Vector{Tuple{Int, Int}}(undef, ng)
    sorted_groups = Vector{Vector{Int}}(undef, ng)
    @inbounds for i in 1:ng
        sg = sort(groups[i])
        sorted_groups[i] = sg
        keyed[i] = (first(sg), i)
    end
    sort!(keyed)
    gs = Vector{Vector{Int}}(undef, ng)
    ps = Vector{Int}(undef, ng)
    @inbounds for i in 1:ng
        j = keyed[i][2]
        gs[i] = sorted_groups[j]
        ps[i] = pivots[j]
    end
    group_of = zeros(Int, n)
    weights = zeros(Int, n)
    for (g, grp) in enumerate(gs)
        for j in grp
            group_of[j] = g
            weights[j] = weights_in === nothing ? 1 : weights_in[j]
        end
    end
    # Exact power-of-2 scales: within √2 of σ_in, exact in Float64/DD/QD/Arb!
    σ = [s > 0 && isfinite(s) ? exp2(round(Int, log2(Float64(s)))) : 1.0 for s in σ_in]
    return ChartSpec(gs, ps, group_of, σ, weights)
end

const ChartKey = Tuple{Vector{Vector{Int}}, Vector{Int}, Vector{Int}, Vector{Float64}}
chart_key(spec::ChartSpec)::ChartKey = (spec.groups, spec.pivots, spec.weights, spec.σ)
is_weighted(spec::ChartSpec) = any(>(1), spec.weights)

# Partition diverging coordinates by valuation rate into ≤ max_groups valuation clusters.
# Valuations v[j] ≈ d(log |x_j|) / d(log r) < 0 indicate divergence as r → 0.
const CHART_MAX_GROUPS = 4
const CHART_VALUATION_MIN = -0.15
const CHART_VALUATION_REL_TOL = 0.25
const CHART_WEIGHT_SPREAD = 1.35
const CHART_WEIGHT_MAX = 6

# Propose coprime integer weights w_j ∈ 1:CHART_WEIGHT_MAX for a single diverging group
# `div_idx` when valuation spread exceeds CHART_WEIGHT_SPREAD AND coordinate magnitudes
# `u[j] = |x[j]|/σ[j]` already reflect the multi-rate hierarchy (preventing transient slope
# noise from proposing spurious high-degree weighted charts).
function _propose_group_weights(
        div_idx::Vector{Int}, v::Vector{Float64},
        u::Vector{Float64}, n::Int
    )
    length(div_idx) ≥ 2 || return nothing
    v_abs = Vector{Float64}(undef, length(div_idx))
    vmin = Inf
    vmax = 0.0
    umin = Inf
    umax = 0.0
    @inbounds for (k, j) in enumerate(div_idx)
        vj = v[j]
        (isfinite(vj) && vj < CHART_VALUATION_MIN) || return nothing
        va = -vj
        v_abs[k] = va
        va < vmin && (vmin = va)
        va > vmax && (vmax = va)
        uj = u[j]
        uj < umin && (umin = uj)
        uj > umax && (umax = uj)
    end
    (vmax / vmin > CHART_WEIGHT_SPREAD && umax > 5.0 * umin) || return nothing

    qs = Vector{Rational{Int}}(undef, length(div_idx))
    L = 1
    @inbounds for k in eachindex(v_abs)
        rk = v_abs[k] / vmin
        (isfinite(rk) && rk ≤ CHART_WEIGHT_MAX + 1.0) || return nothing
        q = rationalize(Int, rk; tol = 0.06)
        (numerator(q) ≥ 1 && 1 ≤ denominator(q) ≤ 3) || return nothing
        qs[k] = q
        L = lcm(L, denominator(q))
    end
    L ≥ 1 || return nothing
    ws_grp = Int[numerator(q) * div(L, denominator(q)) for q in qs]
    g_gcd = reduce(gcd, ws_grp)
    g_gcd ≥ 1 || return nothing
    ws_grp .÷= g_gcd
    w_cap = n ≥ 6 ? 3 : CHART_WEIGHT_MAX
    (maximum(ws_grp) ≤ w_cap && any(>(1), ws_grp)) || return nothing

    # Birational pivot preview: verify all non-pivot chart coords z_j = u_j * u_p^(-w_j/w_p)
    # sit within a healthy O(1) band [1e-3, 1e3] rather than creating extreme scale distortion.
    min_w = minimum(ws_grp)
    piv_k = 1
    best_u = -1.0
    @inbounds for (k, j) in enumerate(div_idx)
        if ws_grp[k] == min_w && u[j] > best_u
            best_u = u[j]
            piv_k = k
        end
    end
    up = u[div_idx[piv_k]]
    wp = ws_grp[piv_k]
    (up > 0.0 && isfinite(up)) || return nothing
    @inbounds for (k, j) in enumerate(div_idx)
        k == piv_k && continue
        zj_mag = u[j] * up^(-ws_grp[k] / wp)
        (1.0e-3 ≤ zj_mag ≤ 1.0e3) || return nothing
    end

    weights = zeros(Int, n)
    @inbounds for (k, j) in enumerate(div_idx)
        weights[j] = ws_grp[k]
    end
    return weights
end

function choose_chart_spec(
        x::AbstractVector{ComplexF64}, σ::Vector{Float64};
        v::Union{Nothing, Vector{Float64}} = nothing,
        min_scaled::Float64 = 1.0e3,
        allow_weighted::Bool = true
    )
    n = length(x)
    u = [abs(x[j]) / σ[j] for j in 1:n]
    umax = maximum(u; init = 0.0)
    umax > min_scaled || return nothing

    # Select diverging coordinates
    div_idx = Int[]
    if v !== nothing
        for j in 1:n
            if isfinite(v[j]) && v[j] < CHART_VALUATION_MIN && u[j] > 10.0
                push!(div_idx, j)
            end
        end
    end
    if isempty(div_idx)
        thresh = max(100.0, 1.0e-3 * umax)
        for j in 1:n
            u[j] > thresh && push!(div_idx, j)
        end
    end
    isempty(div_idx) && return nothing

    # Single-group (weighted-)projective ℙ(w) × ℂ^{|Sᶜ|}: minimal clearing degree,
    # zero multi-group spurious basepoints.
    sort!(div_idx)
    weights = (allow_weighted && v !== nothing) ? _propose_group_weights(div_idx, v, u, n) : nothing
    if weights !== nothing
        # Birational pivot selection: minimal integer weight w_p (preferring 1), tie-break by largest u[j].
        min_w = minimum(j -> weights[j], div_idx)
        pivot = div_idx[1]
        best_u = -1.0
        for j in div_idx
            if weights[j] == min_w && u[j] > best_u
                best_u = u[j]
                pivot = j
            end
        end
        return ChartSpec([div_idx], [pivot], σ, weights)
    end
    pivot = div_idx[argmax([u[j] for j in div_idx])]
    return ChartSpec([div_idx], [pivot], σ)
end

@inline _principal_root(q::ComplexF64, w::Int) = w == 1 ? q : q^(1.0 / w)
@inline _principal_root(q::ComplexDF64, w::Int) =
    w == 1 ? q : ModelKit.op_exp(ModelKit.op_log(q) / w)
@inline _int_pow(z, w::Int) = w == 1 ? z : z^w

function affine_to_chart(x::AbstractVector{E}, spec::ChartSpec) where {E}
    n = length(x)
    z = Vector{E}(undef, n)
    @inbounds for g in eachindex(spec.pivots)
        p = spec.pivots[g]
        z[p] = _principal_root(convert(E, spec.σ[p]) / x[p], spec.weights[p])
    end
    @inbounds for j in 1:n
        g = spec.group_of[j]
        if g == 0
            z[j] = x[j] / convert(E, spec.σ[j])
        elseif j != spec.pivots[g]
            z[j] = (x[j] / convert(E, spec.σ[j])) * _int_pow(z[spec.pivots[g]], spec.weights[j])
        end
    end
    return z
end

function chart_to_affine(z::AbstractVector{E}, spec::ChartSpec) where {E}
    n = length(z)
    x = Vector{E}(undef, n)
    @inbounds for j in 1:n
        g = spec.group_of[j]
        σj = convert(E, spec.σ[j])
        if g == 0
            x[j] = z[j] * σj
        elseif j == spec.pivots[g]
            x[j] = σj / _int_pow(z[j], spec.weights[j])
        else
            x[j] = (z[j] / _int_pow(z[spec.pivots[g]], spec.weights[j])) * σj
        end
    end
    return x
end

# O(|DAG|) bottom-up multi-projective homogenizer (zero polynomial expansion,
# preserves factored structure and `defs`; outputs exact n × n System in z):
#   j == pivots[g]  => x_j = σ_j / z_j           (deg = e_g, cleared = σ_j)
#   j ∈ groups[g]   => x_j = σ_j * z_j / z_{p_g} (deg = e_g, cleared = σ_j * z_j)
#   j affine        => x_j = σ_j * z_j           (deg = 0,   cleared = σ_j * z_j)
function _build_chart_system_with_degs(S::ModelKit.System, spec::ChartSpec)
    eqs = isempty(ModelKit.definitions(S)) ? ModelKit.expressions(S) : ModelKit.inline_defs(S)
    vars = ModelKit.variables(S)
    params = ModelKit.parameters(S)
    n = length(vars)
    G = length(spec.groups)
    param_names = Set{Symbol}(Symbol(p) for p in params)
    zvars = ModelKit.Variable[]
    for j in 1:n
        nm = Symbol(:__hc_z_, j)
        while nm in param_names
            nm = Symbol(nm, :_)
        end
        push!(zvars, ModelKit.Variable(nm))
    end
    var_id_idx = Dict{Int32, Int}(v.expr_id => j for (j, v) in enumerate(vars))
    is_pivot = falses(n)
    for p in spec.pivots
        is_pivot[p] = true
    end
    zpivs = [ModelKit.Expression(zvars[p]) for p in spec.pivots]
    zero_deg = zeros(Int, G)
    memo = Dict{Int32, Tuple{ModelKit.Expression, Vector{Int}}}()

    function clear_id(id::Int32)
        haskey(memo, id) && return memo[id]
        nd = ModelKit.dag_node(id)
        res = if nd.kind === ModelKit.NK_VAR
            j = get(var_id_idx, id, 0)
            if j > 0
                g = spec.group_of[j]
                if g == 0
                    (ModelKit.Expression(spec.σ[j]) * zvars[j], copy(zero_deg))
                else
                    d = copy(zero_deg)
                    d[g] = spec.weights[j]
                    c = is_pivot[j] ? ModelKit.Expression(spec.σ[j]) :
                        ModelKit.Expression(spec.σ[j]) * zvars[j]
                    (c, d)
                end
            else
                (ModelKit.expr_from_id(id), copy(zero_deg))
            end
        elseif nd.kind === ModelKit.NK_NUM || nd.kind === ModelKit.NK_CONST
            (ModelKit.expr_from_id(id), copy(zero_deg))
        elseif nd.kind === ModelKit.NK_ADD
            parts = Tuple{ModelKit.Expression, Vector{Int}}[]
            if !ModelKit.lit_iszero(nd.num)
                push!(parts, (ModelKit.Expression(nd.num), copy(zero_deg)))
            end
            for (tid, tc) in nd.add_terms
                cr = clear_id(tid)
                cr === nothing && return nothing
                push!(parts, (ModelKit.Expression(tc) * cr[1], cr[2]))
            end
            isempty(parts) && return (zero(ModelKit.Expression), copy(zero_deg))
            dmax = [maximum(c[2][g] for c in parts) for g in 1:G]
            terms = ModelKit.Expression[]
            for (ce, cd) in parts
                t = ce
                for g in 1:G
                    diff = dmax[g] - cd[g]
                    if diff > 0
                        t = diff == 1 ? t * zpivs[g] : t * zpivs[g]^diff
                    end
                end
                push!(terms, t)
            end
            (ModelKit.dag_sum(terms), dmax)
        elseif nd.kind === ModelKit.NK_MUL
            dsum = copy(zero_deg)
            facs = ModelKit.Expression[]
            ModelKit.lit_isone(nd.num) || push!(facs, ModelKit.Expression(nd.num))
            for (bid, bexp) in nd.mul_factors
                cr = clear_id(bid)
                cr === nothing && return nothing
                cb, db = cr
                if bexp > 0
                    for g in 1:G
                        dsum[g] += db[g] * Int(bexp)
                    end
                    push!(facs, bexp == 1 ? cb : cb^bexp)
                else
                    all(iszero, db) || return nothing
                    push!(facs, cb^bexp)
                end
            end
            (ModelKit.dag_prod(facs), dsum)
        else
            return nothing
        end
        memo[id] = res
        return res
    end

    m = length(eqs)
    new_eqs = Vector{ModelKit.Expression}(undef, m)
    degs = Vector{Vector{Int}}(undef, m)
    for i in 1:m
        r = clear_id(eqs[i].id)
        r === nothing && return nothing
        new_eqs[i] = r[1]
        degs[i] = r[2]
    end
    return ModelKit.System(new_eqs, zvars, params), degs
end

function build_chart_system(S::ModelKit.System, spec::ChartSpec)
    res = _build_chart_system_with_degs(S, spec)
    return res === nothing ? nothing : res[1]
end

# Cached symbolic boundary restriction at z_{P₀} = 0, p = q:
# `mode === :exact_zero`: all n equations vanish identically when z_{P₀} = 0 (n_R == 0)
# `mode === :square`: exactly n_R equations are nonzero, certified directly in `cert_cache`
# `mode === :dependent`: > n_R equations nonzero, verified via exact linear combinations
# `mode === :none`: cannot certify boundary algebraically
struct BoundaryProofCache
    P₀::Vector{Int}
    R::Vector{Int}
    mode::Symbol
    active_rows::Vector{Int}
    sys::Union{Nothing, ModelKit.System}
    F::Union{Nothing, ModelKit.InterpretedSystem}
    cert_cache::Union{Nothing, CertifyCache}
    exprs_q::Vector{ModelKit.Expression} # all n equations with z_{P₀}=0, p=q
end

# Per-key single-flight cache shared across concurrent worker tasks (`ChartTemplateDict`,
# `DeflationTemplateDict`). Prevents multi-worker cache stampedes: only one task builds a
# missing template for a given key while waiters block on its `Base.Event`, and builders for
# distinct keys still execute in parallel outside `cache.lock`.
struct SingleFlightCache{K, V}
    lock::ReentrantLock
    data::Dict{K, V}
    inflight::Dict{K, Base.Event}
    capacity::Int
end
function SingleFlightCache{K, V}(capacity::Int = typemax(Int)) where {K, V}
    capacity > 0 || throw(ArgumentError("cache capacity must be positive"))
    return SingleFlightCache{K, V}(ReentrantLock(), Dict{K, V}(), Dict{K, Base.Event}(), capacity)
end

function _singleflight_get!(builder::F, cache::SingleFlightCache{K, V}, key::K)::V where {F, K, V}
    while true
        wait_ev = nothing
        owner_ev = nothing
        lock(cache.lock)
        try
            if haskey(cache.data, key)
                return cache.data[key]
            elseif haskey(cache.inflight, key)
                wait_ev = cache.inflight[key]
            else
                owner_ev = Base.Event()
                cache.inflight[key] = owner_ev
            end
        finally
            unlock(cache.lock)
        end
        if wait_ev !== nothing
            wait(wait_ev)
            continue
        end
        try
            val = builder()::V
            lock(cache.lock)
            try
                # Eviction releases only this reference. Active workers keep their templates.
                if length(cache.data) >= cache.capacity
                    delete!(cache.data, first(keys(cache.data)))
                end
                cache.data[key] = val
            finally
                unlock(cache.lock)
            end
            return val
        finally
            lock(cache.lock)
            try
                delete!(cache.inflight, key)
            finally
                unlock(cache.lock)
            end
            notify(owner_ev)
        end
    end
    return
end

struct ChartTemplate
    spec::ChartSpec
    sys::ModelKit.System
    degs::Vector{Vector{Int}}
    F_template::ModelKit.InterpretedSystem
    real_sys::Bool
    cert_lock::ReentrantLock
    parent_sys::ModelKit.System
    parent_templates::Any
end

mutable struct ChartBundle{T <: Tracker}
    spec::ChartSpec
    sys::ModelKit.System
    F::ModelKit.InterpretedSystem
    H::_TrackerHomotopy
    tracker::T
    cert_cache::Union{Nothing, CertifyCache}
    real_system::Bool
    boundary_cache::Dict{Vector{Int}, BoundaryProofCache}
    template::Union{Nothing, ChartTemplate}
end

function ChartBundle(
        spec::ChartSpec, sys::ModelKit.System, F::ModelKit.InterpretedSystem,
        H::AbstractHomotopy, tracker::Tracker, cert_cache::Union{Nothing, CertifyCache},
        real_system::Bool, boundary_cache::Dict{Vector{Int}, BoundaryProofCache},
        template::Union{Nothing, ChartTemplate}
    )
    Hs = solver_homotopy(H)
    return ChartBundle{typeof(tracker)}(
        spec, sys, F, Hs, tracker, cert_cache, real_system,
        boundary_cache, template
    )
end

function chart_source_system(H::ParameterHomotopy)
    sc = batch_scaling(H.F)
    base_csys = sc === nothing ? certifiable(H.F) : certifiable(batch_eval_system(H.F))
    return base_csys isa ModelKit.InterpretedSystem && base_csys.system isa ModelKit.System &&
        ModelKit.analyze_system(base_csys.system).is_polynomial ? base_csys.system : nothing
end

chart_homotopy(H::ParameterHomotopy, ::ChartSpec, F_chart::ModelKit.InterpretedSystem) =
    ParameterHomotopy(F_chart, H.p, H.q; path = H.path, bend = H.bend[])
chart_homotopy(
    H::AbstractHomotopy, spec::ChartSpec, F_chart::ModelKit.InterpretedSystem,
    ::Vector{Vector{Int}}
) = chart_homotopy(H, spec, F_chart)
@static if !WASM_BUILD
    function chart_homotopy(
            H::OpaqueHomotopy, spec::ChartSpec,
            F_chart::ModelKit.InterpretedSystem, degs::Vector{Vector{Int}}
        )
        Hc = chart_homotopy(H.inner, spec, F_chart, degs)
        Hc === nothing ? nothing : solver_homotopy(Hc)
    end
end

@inline homotopy_chart_spec(
    ::AbstractHomotopy, x::AbstractVector{ComplexF64},
    σ::Vector{Float64}; v::Union{Nothing, Vector{Float64}} = nothing,
    min_scaled::Float64 = 1.0e3, allow_weighted::Bool = true
) =
    choose_chart_spec(x, σ; v, min_scaled, allow_weighted)

const ChartTemplateDict = SingleFlightCache{ChartKey, Union{Nothing, ChartTemplate}}

function _fork_interpreted(F::ModelKit.InterpretedSystem)
    cache = ModelKit.TapeCache(
        ModelKit.interpreter(ComplexF64, F.eval_ComplexF64),
        ModelKit.interpreter(ComplexF64, F.jac_ComplexF64)
    )
    return ModelKit.InterpretedSystem(F.system, cache)
end

const CHART_CONFIRM_BUDGET = 300
const _CHART_TEMPLATE_LIMIT = 16

# A chart program depends on the system, the full chart key (including
# weights and scales) and the expression DAG used by the Horner lowering.
# New interned nodes can change operation order when we rebuild a Jacobian.
# Discard old templates when the parent arena grows. Do not retain local nodes.
function _solve_chart_templates(H::AbstractHomotopy)
    raw = unwrap_homotopy(H)
    raw isa ParameterHomotopy{ModelKit.InterpretedSystem} || return ChartTemplateDict()
    S = raw.F.system
    S isa ModelKit.System || return ChartTemplateDict()
    arena = ModelKit.current_arena()
    arena === ModelKit.ARENA || return ChartTemplateDict()
    generation = lock(arena.lock) do
        arena.nnodes
    end
    return lock(S._cache_lock) do
        cached = get(S.solver_cache, :chart_templates, nothing)
        if cached === nothing || cached[1][] != generation
            cached = (Ref(generation), ChartTemplateDict(_CHART_TEMPLATE_LIMIT))
            S.solver_cache[:chart_templates] = cached
        end
        cached[2]::ChartTemplateDict
    end
end

@inline function _chart_arena_gen()::Int
    arena = ModelKit.current_arena()
    arena === ModelKit.ARENA || return -1
    return lock(arena.lock) do
        arena.nnodes
    end
end

@inline function _record_chart_arena_growth!(S::ModelKit.System, templates, g0::Int)
    (g0 < 0 || templates === nothing) && return nothing
    g1 = _chart_arena_gen()
    g1 == g0 && return nothing
    lock(S._cache_lock) do
        cached = get(S.solver_cache, :chart_templates, nothing)
        if cached !== nothing && cached[2] === templates && cached[1][] == g0
            cached[1][] = g1
        end
    end
    return nothing
end

function make_chart_bundle(
        S::ModelKit.System, H_orig::AbstractHomotopy,
        spec::ChartSpec, base_opts::TrackerOptions; max_steps::Int = CHART_CONFIRM_BUDGET,
        templates::Union{Nothing, ChartTemplateDict} = nothing,
        real_sys::Union{Nothing, Bool} = nothing
    )
    tmpl = nothing
    if templates !== nothing
        tmpl = _singleflight_get!(templates, chart_key(spec)) do
            g0 = _chart_arena_gen()
            res = _build_chart_system_with_degs(S, spec)
            res === nothing && return nothing
            cs, degs = res
            F_c = quick_evaluator(cs)
            make_lu(F_c, size(F_c, 1), size(F_c, 2))
            _record_chart_arena_growth!(S, templates, g0)
            ChartTemplate(
                spec, cs, degs, F_c, is_real_system(F_c, nothing), ReentrantLock(),
                S, templates
            )
        end
        tmpl === nothing && return nothing
        Fw, csys, degs = _fork_interpreted(tmpl.F_template), tmpl.sys, tmpl.degs
    else
        res = _build_chart_system_with_degs(S, spec)
        res === nothing && return nothing
        csys, degs = res
        Fw = quick_evaluator(csys)
    end
    Hc = chart_homotopy(H_orig, spec, Fw, degs)
    Hc === nothing && return nothing
    Hc = solver_homotopy(Hc)
    F_use, q_c = target_system_and_params(Hc)
    Fc_bundle = F_use isa ModelKit.InterpretedSystem ? F_use : Fw
    same_F = Fc_bundle === Fw
    sys_bundle = same_F ? csys : Fc_bundle.system
    tmpl_bundle = same_F ? tmpl : nothing
    rs = real_sys === nothing ?
        (
            tmpl_bundle !== nothing ? (tmpl_bundle.real_sys && (isnothing(q_c) || all(isreal, q_c))) :
            is_real_system(Fc_bundle, q_c)
        ) : real_sys
    opts = with_options(base_opts; mode = :chart, max_steps, β_τ = min(base_opts.β_τ, 0.4))
    Tc = Tracker(Hc; options = opts)
    fill!(Tc.s, 1.0)
    return ChartBundle(
        spec, sys_bundle, Fc_bundle, Hc, Tc, nothing, rs,
        Dict{Vector{Int}, BoundaryProofCache}(), tmpl_bundle
    )
end

@inline _chart_target_params(bundle::ChartBundle) = last(target_system_and_params(bundle.H))

function _ensure_chart_cert_sys!(bundle::ChartBundle)
    P = bundle.F.certification_system
    P !== nothing && return P
    tmpl = bundle.template
    if tmpl !== nothing
        Pt = lock(tmpl.cert_lock) do
            g0 = _chart_arena_gen()
            P_res = certification_system(tmpl.F_template)
            _record_chart_arena_growth!(tmpl.parent_sys, tmpl.parent_templates, g0)
            P_res
        end
        P = Pt === tmpl.F_template ? bundle.F : _fork_interpreted(Pt)
        bundle.F.certification_system = P
        return P
    end
    return certification_system(bundle.F)
end

@inline function _chart_cert_cache!(bundle::ChartBundle)
    cc = bundle.cert_cache
    if cc === nothing
        P = _ensure_chart_cert_sys!(bundle)
        if bundle.real_system
            _, q_c = target_system_and_params(bundle.H)
            bundle.real_system = is_real_system(P, q_c)
        end
        cc = certify_cache(bundle.F)
        bundle.cert_cache = cc
    end
    return cc
end
