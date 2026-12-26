# WP-SS5: Smart `:auto` Start-System Selector, `paths_to_track`, Ab-Initio `solve(F; ...)`,
# and Nonparametric/Parametric Reusable `Solver` Helpers.

export paths_to_track, AbstractStartSystemAlgorithm, TotalDegree, MultiHomogeneous,
    AutoStartSystem

##############################################################################
# 0. Extensible Start-System Strategy & Multi-Stage Bundle Hooks
##############################################################################

"""Abstract supertype for ab-initio start-system selection strategies."""
abstract type AbstractStartSystemAlgorithm end
"""Total-degree start system (`xᵢ^dᵢ - 1 = 0`)."""
struct TotalDegree <: AbstractStartSystemAlgorithm end
"""Multi-homogeneous linear-product start system."""
struct MultiHomogeneous <: AbstractStartSystemAlgorithm end
"""Automatic Core start-system selector (total-degree or multi-homogeneous)."""
struct AutoStartSystem <: AbstractStartSystemAlgorithm end

abstract type AbstractStartSystemBundle end

"""
    resolve_start_algorithm(alg::AbstractStartSystemAlgorithm) -> AbstractStartSystemAlgorithm
    resolve_start_algorithm(s::Symbol) -> AbstractStartSystemAlgorithm

Normalize a start-system algorithm specification (`AbstractStartSystemAlgorithm`
or Core `Symbol` `:total_degree`, `:multihomogeneous`, `:auto`) to a concrete
`AbstractStartSystemAlgorithm`.
"""
resolve_start_algorithm(alg::AbstractStartSystemAlgorithm) = alg
function resolve_start_algorithm(s::Symbol)::AbstractStartSystemAlgorithm
    s === :total_degree && return TotalDegree()
    s === :multihomogeneous && return MultiHomogeneous()
    s === :auto && return AutoStartSystem()
    s === :polyhedral && throw(
        ArgumentError(
            "start_system = :polyhedral requires PolyhedralHomotopy; pass `Polyhedral()` directly"
        )
    )
    throw(
        ArgumentError(
            "start_system must be :auto, :total_degree, :multihomogeneous, or :polyhedral, got :$s"
        )
    )
end

_needs_unlimited_support(::AbstractStartSystemAlgorithm) = false
_is_cheap_path_count(::AbstractStartSystemAlgorithm) = false
_is_cheap_path_count(::TotalDegree) = true
_is_cheap_path_count(::MultiHomogeneous) = true
_is_cheap_path_count(::AutoStartSystem) = true
_is_degree_bound_alg(::AbstractStartSystemAlgorithm) = false
_is_degree_bound_alg(::TotalDegree) = true

function _solve_bundle end
function _build_bundle_solver_pools end
_bundle_start_system_name(::AbstractStartSystemBundle) = :none

##############################################################################
# 1. Exact Polytope Short-Circuit Predicates for `:auto` Selection
##############################################################################

# Check whether every equation support `A_i` contains `0` and all `n` scaled standard-basis
# vertices `d_i e_1, ..., d_i e_n` (so Newton polytope P_i = d_i Δ_n => MV == ∏ d_i).
function _is_full_simplex_system(supports::Vector{Matrix{Int32}}, degs::Vector{Int})
    n = length(supports)
    for i in 1:n
        di = degs[i]
        di == 0 && return false
        A = supports[i]
        mc = size(A, 2)
        mc >= n + 1 || return false
        has_zero = false
        found_axis = falses(n)
        n_axes = 0
        @inbounds for col in 1:mc
            nz_j = 0
            nz_cnt = 0
            val_j = Int32(0)
            for j in 1:n
                v = A[j, col]
                if v != 0
                    nz_cnt += 1
                    nz_j = j
                    val_j = v
                    nz_cnt > 1 && break
                end
            end
            if nz_cnt == 0
                has_zero = true
            elseif nz_cnt == 1 && Int(val_j) == di && !found_axis[nz_j]
                found_axis[nz_j] = true
                n_axes += 1
            end
        end
        (has_zero && n_axes == n) || return false
    end
    return true
end

# Check whether every equation support `A_i` contains all vertices of the product of
# group simplices `∏_{g=1}^k D[i,g] Δ_{m_g}` (so MV_aff == B(P) is exact without 2-stage
# polyhedral overhead). Bounded to ≤ 512 vertices per equation to stay O(1).
function _is_product_of_simplices_system(
        supports::Vector{Matrix{Int32}},
        groups::Vector{Vector{Int}},
        D::Matrix{Int},
    )
    n, k = size(D)
    k >= 2 || return false
    for i in 1:n
        # Count vertices of ∏_{g : D[i,g] > 0} (D[i,g] Δ_{m_g}): ∏ (m_g + 1)
        n_verts = 1
        active_gs = Int[]
        for g in 1:k
            D[i, g] > 0 || continue
            push!(active_gs, g)
            n_verts *= (length(groups[g]) + 1)
            n_verts > 512 && return false
        end
        A = supports[i]
        size(A, 2) >= n_verts || return false
        col_set = Set{Vector{Int32}}()
        sizehint!(col_set, size(A, 2))
        for col in 1:size(A, 2)
            push!(col_set, Vector{Int32}(@view A[:, col]))
        end
        # Enumerate all vertex choices: choice 0 = origin in block g, choice r = D[i,g] * e_{Z_g[r]}
        dims = Tuple(length(groups[g]) + 1 for g in active_gs)
        v_buf = zeros(Int32, n)
        for tup in CartesianIndices(dims)
            fill!(v_buf, Int32(0))
            for (idx, g) in enumerate(active_gs)
                ch = tup[idx] - 1
                if ch > 0
                    v_buf[groups[g][ch]] = Int32(D[i, g])
                end
            end
            v_buf in col_set || return false
        end
    end
    return true
end

# Pure-Core `:auto` short-circuits (steps 1..5b). Returns `(chosen_strategy, groups_mh)`
# where `chosen_strategy === nothing` when no Core short-circuit applies.
Base.@nospecializeinfer @noinline function _auto_core_short_circuit(
        sys::ModelKit.System,
        n::Int,
        supports::Union{Nothing, Vector{Matrix{Int32}}},
        coeffs::Union{Nothing, Vector{Vector{ComplexF64}}},
        degs::Vector{Int},
        explicit_groups::Union{Nothing, Vector{Vector{Int}}},
        has_explicit_kw::Bool,
    )
    # 1. Explicit `variable_groups` kwarg -> honor multi-homogeneous structure directly.
    if has_explicit_kw && explicit_groups !== nothing
        D_mh = supports !== nothing ? group_degree_matrix(supports, explicit_groups) :
            dag_group_degree_matrix(sys, explicit_groups)
        return (;
                status = :ok, chosen = MultiHomogeneous(), supports, coeffs, degs,
                groups = explicit_groups, D_mh, is_large_dag = supports === nothing,
            ), explicit_groups
    end

    # 2. Univariate systems (n == 1) -> 1-stage :total_degree
    if n == 1
        return (;
                status = :ok, chosen = TotalDegree(), supports, coeffs, degs,
                groups = [Int[1]], D_mh = reshape(degs, 1, 1), is_large_dag = supports === nothing,
            ), [Int[1]]
    end

    D_TD = _checked_bezout_product(degs)

    # 3. Unexpanded huge-DAG system (> 50,000 expanded terms)
    if supports === nothing
        groups_mh, D_mH = explicit_groups !== nothing ?
            (explicit_groups, mbezout_dp(dag_group_degree_matrix(sys, explicit_groups), Int[length(g) for g in explicit_groups])) :
            find_optimal_partition(sys)
        if D_mH < D_TD
            D_mat = dag_group_degree_matrix(sys, groups_mh)
            return (;
                    status = :ok, chosen = MultiHomogeneous(), supports = nothing, coeffs = nothing,
                    degs, groups = groups_mh, D_mh = D_mat, is_large_dag = true,
                ), groups_mh
        else
            return (;
                    status = :ok, chosen = TotalDegree(), supports = nothing, coeffs = nothing,
                    degs, groups = [collect(1:n)], D_mh = reshape(degs, n, 1), is_large_dag = true,
                ), groups_mh
        end
    end

    # 4. Full degree-d_i simplex on every equation => MV == D_TD -> 1-stage :total_degree
    if _is_full_simplex_system(supports, degs)
        return (;
                status = :ok, chosen = TotalDegree(), supports, coeffs, degs,
                groups = [collect(1:n)], D_mh = reshape(degs, n, 1), is_large_dag = false,
            ), [collect(1:n)]
    end

    # 5. Full product of group simplices with D_mH < D_TD => MV_aff == D_mH -> 1-stage :multihomogeneous
    groups_mh, D_mH = if explicit_groups !== nothing
        Dm = group_degree_matrix(supports, explicit_groups)
        (explicit_groups, mbezout_dp(Dm, Int[length(g) for g in explicit_groups]))
    else
        find_optimal_partition(supports)
    end
    if D_mH < D_TD
        D_mat = group_degree_matrix(supports, groups_mh)
        if _is_product_of_simplices_system(supports, groups_mh, D_mat)
            return (;
                    status = :ok, chosen = MultiHomogeneous(), supports, coeffs, degs,
                    groups = groups_mh, D_mh = D_mat, is_large_dag = false,
                ), groups_mh
        end
    end

    # 5b. High-dimensional compact m-homogeneous guard (n >= 25 and D_mH <= 5_000):
    # select 1-stage :multihomogeneous directly without subdivision overhead/overflow.
    if n >= 25 && D_mH <= 5_000 && D_mH <= D_TD
        D_mat = group_degree_matrix(supports, groups_mh)
        return (;
                status = :ok, chosen = MultiHomogeneous(), supports, coeffs, degs,
                groups = groups_mh, D_mh = D_mat, is_large_dag = false,
            ), groups_mh
    end

    return nothing, groups_mh
end

@noinline function _mh_strategy_dag(
        sys::ModelKit.System,
        explicit_groups::Union{Nothing, Vector{Vector{Int}}}
    )
    groups = explicit_groups !== nothing ? explicit_groups : first(find_optimal_partition(sys))
    D_mh = dag_group_degree_matrix(sys, groups)
    return (groups, D_mh)
end

function _choose_start_strategy(
        ::TotalDegree, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool
    )
    return (;
        status = :ok, chosen = TotalDegree(), supports, coeffs, degs,
        groups = [collect(1:n)], D_mh = reshape(degs, n, 1), is_large_dag = supports === nothing,
    )
end

function _choose_start_strategy(
        ::MultiHomogeneous, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool
    )
    if supports !== nothing
        groups = explicit_groups !== nothing ? explicit_groups : first(find_optimal_partition(supports))
        D_mh = group_degree_matrix(supports, groups)
    else
        groups, D_mh = Base.inferencebarrier(_mh_strategy_dag)(sys, explicit_groups)::Tuple{Vector{Vector{Int}}, Matrix{Int}}
    end
    return (;
        status = :ok, chosen = MultiHomogeneous(), supports, coeffs, degs,
        groups, D_mh, is_large_dag = supports === nothing,
    )
end

function _choose_start_strategy(
        ::AutoStartSystem, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool
    )
    res, groups_mh = _auto_core_short_circuit(
        sys, n, supports, coeffs, degs,
        explicit_groups, has_explicit_kw
    )
    res === nothing || return res
    D_TD = _checked_bezout_product(degs)
    D_mat = group_degree_matrix(supports, groups_mh)
    D_mH = mbezout_dp(D_mat, Int[length(g) for g in groups_mh])
    if D_mH < D_TD
        return (;
            status = :ok, chosen = MultiHomogeneous(), supports, coeffs, degs,
            groups = groups_mh, D_mh = D_mat, is_large_dag = false,
        )
    end
    return (;
        status = :ok, chosen = TotalDegree(), supports, coeffs, degs,
        groups = [collect(1:n)], D_mh = reshape(degs, n, 1), is_large_dag = false,
    )
end

# Analyze a square polynomial system `sys` and decide the start system strategy.
# Returns `(; status, chosen, supports, coeffs, degs, groups, D_mh, is_large_dag)`.
Base.@nospecializeinfer @noinline function _analyze_start_strategy(
        sys::ModelKit.System,
        alg::AbstractStartSystemAlgorithm = AutoStartSystem();
        only_torus::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
    )
    ana = _check_polynomial_and_dims(sys)
    m, n = size(sys)
    m == n || throw(ArgumentError("Expected square system for start-system selection, got $m × $n."))
    explicit_groups = _resolve_variable_groups(sys, variable_groups)
    has_explicit_kw = variable_groups !== nothing

    # Extract supports unless unexpanded huge DAG
    need_unlimited = _needs_unlimited_support(alg)
    supports = nothing
    coeffs = nothing
    if need_unlimited
        supports, coeffs = extract_polynomial_support(sys)
    else
        sc = extract_polynomial_support(sys; max_terms = 50_000)
        if sc !== nothing
            supports, coeffs = sc
        end
    end

    if supports !== nothing && coeffs !== nothing
        if _check_degree_zero(supports, coeffs) === :inconsistent
            return (;
                status = :inconsistent, chosen = TotalDegree(), supports, coeffs,
                degs = Int[], groups = Vector{Int}[], D_mh = zeros(Int, 0, 0), is_large_dag = false,
            )
        end
        degs = _exact_total_degrees(sys; supports)
    else
        if Base.inferencebarrier(_check_degree_zero_analysis)(sys, ana) === :inconsistent
            return (;
                status = :inconsistent, chosen = TotalDegree(), supports = nothing, coeffs = nothing,
                degs = Int[], groups = Vector{Int}[], D_mh = zeros(Int, 0, 0), is_large_dag = true,
            )
        end
        degs = copy(ana.total_degrees)
    end

    Base.inferencebarrier(_choose_start_strategy)(
        alg, sys, n, supports, coeffs, degs,
        explicit_groups, has_explicit_kw
    )
end

##############################################################################
# 2. Public `paths_to_track`
##############################################################################

_count_strategy_paths(
    ::TotalDegree, ::AbstractStartSystemAlgorithm, st;
    only_torus::Bool, workers::Int
) = _checked_bezout_product(st.degs)

_count_strategy_paths(
    ::MultiHomogeneous, ::AbstractStartSystemAlgorithm, st;
    only_torus::Bool, workers::Int
) =
    multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])

function _count_strategy_paths(st, alg::AbstractStartSystemAlgorithm; only_torus::Bool, workers::Int)
    st.status === :inconsistent && return 0
    return _count_strategy_paths(st.chosen, alg, st; only_torus, workers)
end

# Fast path-count helper for an already-square (or overdetermined -> squared) system without tearing
function _paths_count_untorn(
        sys::ModelKit.System,
        alg::AbstractStartSystemAlgorithm = AutoStartSystem();
        only_torus::Bool = false,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        workers::Int = 1,
    )
    m, n = size(sys)
    if m > n
        S_sq = square_up(sys; mode = :matroid)
        size(S_sq.squared, 1) == n || return typemax(Int)
        sys = S_sq.squared.system
    end
    st = _analyze_start_strategy(sys, alg; only_torus, variable_groups)
    return _count_strategy_paths(st, alg; only_torus, workers)
end

function _torn_has_zero_equation(sys::ModelKit.System)
    eqs = isempty(ModelKit.definitions(sys)) ? ModelKit.expressions(sys) : ModelKit.inline_defs(sys)
    any(iszero, eqs) && return true
    try
        sc = extract_polynomial_support(sys; max_terms = 50_000)
        sc !== nothing && any(isempty, sc[2]) && return true
    catch
    end
    return false
end

# O(terms) linear-block projection invariance check (zero MixedSubdivisions calls!):
# Accepts multi-variable linear tearing `x_p = e.rhs` immediately when every eliminated variable
# `x_p` appears with degree <= 1 in all remaining core equations and never co-occurs in a monomial
# with any variable in its transitive RHS `R_p` or any other eliminated variable (holds for all
# linear subspace slices such as `eigenvector_variety_14x14_d7_20v`!).
function _is_linear_block_invariant_tearing(sys_q::ModelKit.System, torn::ModelKit.TornSystem)
    sc = try
        extract_polynomial_support(sys_q; max_terms = 50_000)
    catch
        return false
    end
    sc === nothing && return false
    supports = first(sc)
    vars = ModelKit.variables(sys_q)
    var_to_idx = Dict{ModelKit.Variable, Int}(v => j for (j, v) in enumerate(vars))
    elim_idx = Int[e.orig_var_index for e in torn.eliminations]
    elim_set = Set{Int}(elim_idx)
    rhs_map = Dict{Int, Set{Int}}()
    for e in torn.eliminations
        s = Set{Int}()
        for v in ModelKit.variables(e.rhs)
            j = get(var_to_idx, v, 0)
            j > 0 && push!(s, j)
        end
        rhs_map[e.orig_var_index] = s
    end
    changed = true
    while changed
        changed = false
        for p in elim_idx
            sp = rhs_map[p]
            for q in collect(sp)
                if haskey(rhs_map, q)
                    for r in rhs_map[q]
                        if !(r in sp)
                            push!(sp, r)
                            changed = true
                        end
                    end
                end
            end
        end
    end
    for eq_i in torn.core_eq_indices
        A = supports[eq_i]
        mi = size(A, 2)
        for p in elim_idx
            rp = rhs_map[p]
            @inbounds for k in 1:mi
                ep = A[p, k]
                ep == 0 && continue
                ep > 1 && return false
                for q in rp
                    A[q, k] > 0 && return false
                end
                for q in elim_set
                    q != p && A[q, k] > 0 && return false
                end
            end
        end
    end
    return true
end

Base.@nospecializeinfer @noinline function _validate_ab_initio_tearing(
        sys_q::ModelKit.System,
        torn::ModelKit.TornSystem,
        alg::AbstractStartSystemAlgorithm,
        only_torus::Bool,
        @nospecialize(variable_groups),
        workers::Int,
    )
    # Reject tearing if elimination produced an identically-zero equation (e.g. duplicate slices)
    _torn_has_zero_equation(torn.system) && return nothing
    # Fast O(1) accept: every eliminated equation is affine (deg ≤ 1) and depends on ≤ 1 variable
    ana_orig = ModelKit.analyze_system(sys_q)
    if all(
            e -> length(ModelKit.variables(e.rhs)) <= 1 &&
                0 <= ana_orig.total_degrees[e.equation_index] <= 1, torn.eliminations
        )
        return torn
    end
    # Fast O(terms) accept: linear-block projection invariance (zero mixed-volume calls!)
    if _is_linear_block_invariant_tearing(sys_q, torn)
        return torn
    end
    # For multi-variable coupled eliminations: only check path count when no expensive
    # high-dim mixed volume is needed (`n <= 8` or cheap start system).
    if _is_cheap_path_count(alg) || size(sys_q, 2) <= 8
        p_orig = _paths_count_untorn(sys_q, alg; only_torus, variable_groups, workers)
        p_torn = _paths_count_untorn(torn.system, alg; only_torus, variable_groups = nothing, workers)
        return p_torn <= p_orig ? torn : nothing
    end
    nothing
end

# Accept Tier-1 tearing in ab-initio solving only when it preserves validity and does not
# inflate path count, WITHOUT calling `MixedSubdivisions.mixed_volume` for `n > 8`.
Base.@nospecializeinfer @noinline function _maybe_tear_ab_initio(
        sys_q::ModelKit.System,
        alg::AbstractStartSystemAlgorithm;
        mode::Symbol,
        only_torus::Bool,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector}),
        workers::Int = 1,
    )
    (
        mode === :none || variable_groups !== nothing ||
            ModelKit.variable_groups(sys_q) !== nothing || only_torus
    ) && return nothing
    torn = _maybe_tear_system(sys_q; mode)
    torn === nothing && return nothing
    Base.inferencebarrier(_validate_ab_initio_tearing)(
        sys_q, torn, alg, only_torus,
        variable_groups, workers
    )::Union{Nothing, ModelKit.TornSystem}
end

# Fix one scale per homogeneous block. Keep all coordinates so each returned
# point and its certificate refer to the same chart, even when a coordinate is zero.
function _chart_groups(sys, variable_groups)
    groups = _resolve_variable_groups(sys, variable_groups)
    isnothing(groups) && (groups = [collect(eachindex(sys.variables))])
    ModelKit.is_polynomial(sys) || return nothing
    rows = ModelKit.inline_defs(sys)
    return all(g -> all(f -> ModelKit.is_homogeneous(f, sys.variables[g]), rows), groups) ?
        groups : nothing
end

Base.@nospecializeinfer @noinline function _projective_patch_system(
        @nospecialize(F),
        sys::ModelKit.System, @nospecialize(variable_groups), @nospecialize(seed), projective
    )
    m, n = size(sys)
    groups = _chart_groups(sys, variable_groups)
    if isnothing(groups)
        projective === true && throw(ArgumentError("expected homogeneous polynomial equations"))
        return (F, 0, nothing)
    end
    projective === :auto && n <= length(groups) && return (F, 0, nothing)
    m + length(groups) >= n || _throw_underdetermined(m + length(groups), n)
    # A real patch commutes with complex conjugation. A nonreal representative
    # on this chart proves that the projective point is nonreal.
    chart = Slices.homogeneous_chart(
        sys, [sys.variables[g] for g in groups], something(seed, 0);
        coefficient_type = Float64
    )
    patched = ModelKit.System(
        [chart.rows; chart.patches], chart.vars, sys.parameters;
        variable_groups = sys.variable_groups
    )
    (patched, length(chart.patches), groups)
end

Base.@nospecializeinfer function _projective_patch_info(
        @nospecialize(F),
        @nospecialize(variable_groups), @nospecialize(seed), projective = :auto
    )
    projective === false && return (F, 0, nothing)
    projective === true || projective === :auto ||
        throw(ArgumentError("projective must be true, false or :auto"))
    sys = _unwrap_modelkit_system(F)
    m, n = size(sys)
    projective === :auto && n <= 1 && return (F, 0, nothing)
    Base.inferencebarrier(_projective_patch_system)(F, sys, variable_groups, seed, projective)
end

Base.@nospecializeinfer function _projective_input_with_fixed(
        @nospecialize(F),
        @nospecialize(variable_groups), @nospecialize(seed), projective = :auto
    )
    patched, n_fixed, _ = _projective_patch_info(F, variable_groups, seed, projective)
    (patched, n_fixed)
end

_projective_input(F, variable_groups, seed, projective = :auto) =
    first(_projective_input_with_fixed(F, variable_groups, seed, projective))

# Evaluate each patch on the original start, then rescale its own block.
# Parameter changes must preserve the same normalization on both fibers.
function _chart_scaling(sys, patched, variable_groups = nothing)
    groups = _resolve_variable_groups(sys, variable_groups)
    isnothing(groups) && (groups = [collect(eachindex(sys.variables))])
    forms = System([f + 1 for f in expressions(patched)[(length(sys) + 1):end]], sys.variables)
    return (; groups, forms)
end
function _normalize_start(chart, x)
    y = Vector{ComplexF64}(_check_start(x, nvariables(chart.forms)))
    for (g, a) in zip(chart.groups, chart.forms(y))
        isfinite(a) && !iszero(a) || throw(ArgumentError("start outside the projective chart"))
        y[g] ./= a
    end
    return y
end
_chart_starts(chart, starts) = map(x -> _normalize_start(chart, x), starts)
_chart_starts(sys, patched, starts) = _chart_starts(_chart_scaling(sys, patched), starts)

"""
    paths_to_track(F; start_system = :auto, only_torus = false, variable_groups = nothing,
        target_parameters = nothing, tearing = :safe, threading = true) -> Int

Count the paths for `solve(F; start_system, ...)` after variable elimination and squaring.
If `F` has parameters and `target_parameters` is omitted, count paths for generic
complex parameter values. Supply `target_parameters` for the count at a specific
target, where coefficients can vanish.
"""
function paths_to_track(
        F::_StartSystemInput,
        alg::AbstractStartSystemAlgorithm;
        projective = :auto,
        only_non_zero::Bool = false,
        only_torus::Bool = only_non_zero,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        tearing::Symbol = :safe,
        threading::Bool = true, workers::Int = _default_workers(threading),
        seed::Union{Nothing, Integer} = nothing,
    )
    tearing in (:safe, :aggressive, :none, :auto) ||
        throw(ArgumentError("tearing must be :safe, :aggressive, :none, or :auto, got :$tearing"))
    tear_mode = tearing === :auto ? :safe : tearing
    F, n_fixed = _projective_input_with_fixed(F, variable_groups, seed, projective)
    sys = _unwrap_modelkit_system(F)
    if isnothing(target_parameters) && nparameters(sys) > 0
        target_parameters = _generic_base_parameters(nparameters(sys), seed)
    end
    sys = _specialize_parameters(sys, target_parameters)
    _check_polynomial_and_dims(sys)
    torn = _maybe_tear_ab_initio(
        sys, alg; mode = tear_mode, only_torus,
        variable_groups, workers
    )
    if torn !== nothing
        sys = torn.system
        n_fixed = 0
    end
    m, n = size(sys)
    if m > n
        S_sq = square_up(sys; mode = n_fixed > 0 ? :degree : :matroid, fixed = n_fixed, seed)
        size(S_sq.squared, 1) == n || throw(
            ArgumentError(
                "System is rank-deficient (generic rank $(size(S_sq.squared, 1)) < $n variables)."
            )
        )
        sys = S_sq.squared.system
    end
    st = _analyze_start_strategy(sys, alg; only_torus, variable_groups)
    return _count_strategy_paths(st, alg; only_torus, workers)
end

##############################################################################
# 3. Core Ab-Initio Square Solve & Top-Level `solve(F; start_system = :auto, ...)`
##############################################################################

function _recertify_on_original(
        R::Result,
        F_cert::ModelKit.InterpretedSystem,
        q_cert::Union{Nothing, Vector{ComplexF64}};
        certify::Symbol,
        workers::Int,
        rtol::Float64,
    )
    certify === :none && return R
    conflicts = [copy(c) for c in R.conflicts]
    unsure = copy(R.unsure)
    seconds = copy(R.seconds)
    cert_out = _certify_records!(
        R.records, conflicts, unsure, F_cert, q_cert,
        R.endgame, certify, rtol, seconds; workers
    )
    return with_fields(R; conflicts, unsure, seconds, certification = cert_out)
end

function _build_single_stage_start(
        chosen::AbstractStartSystemAlgorithm, sys_work::ModelKit.System,
        st, sc::TorusScaling, scaled_coeffs, rng::Random.AbstractRNG
    )
    n = ModelKit.nvariables(sys_work)
    sys_sc = build_scaled_system(sys_work, sc; supports = st.supports, scaled_coeffs, raw_coeffs = st.coeffs)
    F_sc = ModelKit.InterpretedSystem(sys_sc)
    H, starts = if chosen isa MultiHomogeneous
        G = LinearProductStartSystem(st.groups, st.D_mh; rng)
        (MultiHomogeneousHomotopy(F_sc, G), MultiHomogeneousStartSolutionsIterator(G))
    else
        γ = ComplexF64[cis(2π * rand(rng)) for _ in 1:n]
        (TotalDegreeHomotopy(F_sc, st.degs, γ), TotalDegreeStartSolutionsIterator(st.degs))
    end
    return (mode = :single_stage, H = H, starts = starts, bundle = nothing, shifted_torus = false)
end

_build_start_for_chosen(
    chosen::Union{TotalDegree, MultiHomogeneous},
    ::AbstractStartSystemAlgorithm, sys_work::ModelKit.System, st, sc::TorusScaling, scaled_coeffs;
    only_torus::Bool, balance::Bool, rng::Random.AbstractRNG, workers::Int
) =
    _build_single_stage_start(chosen, sys_work, st, sc, scaled_coeffs, rng)

Base.@nospecializeinfer @noinline function _build_ab_initio_start(
        sys_work::ModelKit.System,
        @nospecialize(st), sc::TorusScaling, @nospecialize(scaled_coeffs),
        alg::AbstractStartSystemAlgorithm;
        only_torus::Bool, balance::Bool,
        rng::Random.AbstractRNG, workers::Int
    )
    _build_start_for_chosen(
        st.chosen, alg, sys_work, st, sc, scaled_coeffs;
        only_torus, balance, rng, workers
    )
end

Base.@nospecializeinfer @noinline _filter_torus_boundary_dispatch!(
    R::Result,
    d_scale::Union{Nothing, Vector{Float64}}, F_cert::ModelKit.InterpretedSystem,
    q_cert::Union{Nothing, Vector{ComplexF64}}
) =
    _filter_torus_boundary!(R; d_scale, F_cert, q_cert)

Base.@nospecializeinfer @noinline _lift_ab_initio_torn_dispatch(
    R::Result,
    torn::ModelKit.TornSystem, F_sys_q::ModelKit.InterpretedSystem,
    F_orig::ModelKit.InterpretedSystem, q_cert::Union{Nothing, Vector{ComplexF64}},
    certify::Symbol, workers::Int, rtol::Float64
) =
    _lift_ab_initio_torn_result(R, torn, F_sys_q, F_orig, q_cert; certify, workers, rtol)

@noinline _unscale_solve_result_dispatch(
    R_sc::Result, sc::TorusScaling,
    F_cert_core::ModelKit.InterpretedSystem, q_cert::Union{Nothing, Vector{ComplexF64}},
    certify::Symbol, workers::Int, rtol::Float64
)::Result =
    _unscale_solve_result(R_sc, sc, F_cert_core, q_cert; certify, workers, rtol)

@noinline _recertify_on_original_dispatch(
    R_sc::Result,
    F_cert_core::ModelKit.InterpretedSystem, q_cert::Union{Nothing, Vector{ComplexF64}},
    certify::Symbol, workers::Int, rtol::Float64
)::Result =
    _recertify_on_original(R_sc, F_cert_core, q_cert; certify, workers, rtol)

Base.@nospecializeinfer @noinline function _postprocess_ab_initio_result(
        R_sc::Result,
        sc::TorusScaling,
        F_cert_core::ModelKit.InterpretedSystem,
        @nospecialize(q_cert::Union{Nothing, Vector{ComplexF64}});
        only_torus::Bool,
        recertify::Bool = false,
        @nospecialize(F_excess::Union{Nothing, ModelKit.InterpretedSystem} = nothing),
        @nospecialize(torn::Union{Nothing, ModelKit.TornSystem} = nothing),
        @nospecialize(F_sys_q::Union{Nothing, ModelKit.InterpretedSystem} = nothing),
        @nospecialize(F_orig::Union{Nothing, ModelKit.InterpretedSystem} = nothing),
        certify::Symbol,
        workers::Int,
        rtol::Float64,
    )
    R = if !sc.is_identity
        Base.inferencebarrier(_unscale_solve_result_dispatch)(R_sc, sc, F_cert_core, q_cert, certify, workers, rtol)::Result
    elseif recertify || q_cert !== nothing
        Base.inferencebarrier(_recertify_on_original_dispatch)(R_sc, F_cert_core, q_cert, certify, workers, rtol)::Result
    else
        R_sc
    end
    only_torus && (
        R = Base.inferencebarrier(_filter_torus_boundary_dispatch!)(
            R, sc.d_scale, F_cert_core, q_cert
        )::Result
    )
    if F_excess !== nothing
        conflicts, unsure, cert_f, sclusters = Base.inferencebarrier(_filter_excess_solutions!)(
            R.records, R.conflicts, R.unsure, R.certification, R.clusters, F_excess, q_cert
        )::Tuple{Vector{Vector{Int}}, Vector{Int}, Union{Nothing, CertificationResult}, Vector{SingularCluster}}
        R = with_fields(R; conflicts, unsure, certification = cert_f, clusters = sclusters)
    end
    if torn !== nothing
        R = Base.inferencebarrier(_lift_ab_initio_torn_dispatch)(
            R, torn,
            F_sys_q::ModelKit.InterpretedSystem, F_orig::ModelKit.InterpretedSystem,
            q_cert, certify, workers, rtol
        )::Result
    end
    torn === nothing && _fill_residuals!(R.records, F_cert_core, q_cert)
    R
end

Base.@nospecializeinfer function _solve_ab_initio_square(
        sys_sq::ModelKit.System,
        F_cert_orig::ModelKit.InterpretedSystem,
        @nospecialize(q_cert_orig::Union{Nothing, Vector{ComplexF64}});
        alg::AbstractStartSystemAlgorithm,
        only_torus::Bool,
        balance::Bool,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector}),
        scaling::Symbol,
        @nospecialize(seed::Union{Nothing, Integer}),
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::Symbol,
        certify::Symbol,
        @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        deflation::DeflationOptions,
        detours::DetourOptions,
        @nospecialize(expected::Union{Nothing, Int}),
        rtol::Float64,
        workers::Int,
        @nospecialize(batches = nothing),
    )
    _solve_ab_initio_square_impl(
        sys_sq, F_cert_orig, q_cert_orig, alg, only_torus,
        balance, variable_groups, scaling, seed, targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, expected, rtol, workers, batches
    )
end

Base.@nospecializeinfer @noinline function _solve_ab_initio_square_impl(
        sys_sq::ModelKit.System,
        F_cert_orig::ModelKit.InterpretedSystem,
        @nospecialize(q_cert_orig),
        alg::AbstractStartSystemAlgorithm,
        only_torus::Bool,
        balance::Bool,
        @nospecialize(variable_groups),
        scaling::Symbol,
        @nospecialize(seed),
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::Symbol,
        certify::Symbol,
        @nospecialize(endgame),
        deflation::DeflationOptions,
        detours::DetourOptions,
        @nospecialize(expected),
        rtol::Float64,
        workers::Int,
        @nospecialize(batches),
    )
    with_single_blas_thread() do
        n = ModelKit.nvariables(sys_sq)
        st = _analyze_start_strategy(sys_sq, alg; only_torus, variable_groups)
        st.status === :inconsistent && return _empty_solve_result(targets, certify, endgame; expected = 0)

        sc, scaled_coeffs = if scaling === :auto && st.supports !== nothing
            compute_torus_scaling(st.supports, st.coeffs)
        elseif scaling === :auto
            (compute_dag_scaling(sys_sq), st.coeffs)
        else
            (identity_torus_scaling(n), st.coeffs)
        end
        rng = seed === nothing ? Random.Xoshiro(0x574e445253544152) : Random.Xoshiro(UInt64(hash(seed)))

        # When unscaling or original-parameter recertification is required after `_solve_core`,
        # skip redundant final certification on F̃ when endgame === nothing, while keeping endgame
        # certification active when endgame !== nothing (needed for fast regular classification).
        need_recert = !sc.is_identity || q_cert_orig !== nothing
        inner_cert = (need_recert && endgame === nothing) ? :none : certify

        spec = _build_ab_initio_start(
            sys_sq, st, sc, scaled_coeffs, alg;
            only_torus, balance, rng, workers
        )
        spec.mode === :zero_mv && return _empty_solve_result(targets, certify, endgame; expected = 0)
        R_sc = if spec.bundle !== nothing
            _solve_bundle(
                spec.bundle;
                targets, profile, options, retrack, verify, certify = inner_cert,
                endgame, deflation, detours, expected, rtol, workers, batches
            )
        else
            _solve_core(
                spec.H, spec.starts; targets, profile, options, retrack, verify,
                certify = inner_cert, endgame, deflation, detours, expected, rtol, workers, batches
            )
        end
        R = _postprocess_ab_initio_result(
            R_sc, sc, F_cert_orig, q_cert_orig;
            only_torus, recertify = spec.shifted_torus, certify, workers, rtol
        )
        with_fields(R; start_system = _start_system_name(spec))
    end
end

_start_system_name(spec) = spec.bundle !== nothing ? _bundle_start_system_name(spec.bundle) :
    spec.H isa MultiHomogeneousHomotopy ? :multihomogeneous :
    spec.H isa TotalDegreeHomotopy ? :total_degree : :none

const _SOLVE_AB_INITIO_KWS = (
    :start_system, :only_torus, :balance, :variable_groups, :scaling, :target_parameters,
    :seed, :targets, :profile, :options, :retrack, :verify, :certify, :endgame, :deflation,
    :detours, :expected, :rtol, :workers, :tearing, :checkpoints, :batch_size,
    :checkpoint_revision, :fixed_rows,
)

Base.@nospecializeinfer @noinline _stream_solve_dict(
    @nospecialize(F), alg::AbstractStartSystemAlgorithm,
    @nospecialize(stop_early_cb), @nospecialize(bitmask), fixed_rows::Int, d::Dict{Symbol, Any}
) =
    _stream_solve(F, alg, stop_early_cb; bitmask, fixed_rows, pairs(d)...)

Base.@nospecializeinfer function solve(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm; @nospecialize(progress = :auto),
        @nospecialize(show_progress = nothing), iterator_only::Bool = false,
        @nospecialize(bitmask = nothing), @nospecialize(stop_early_cb = nothing),
        catch_interrupt::Bool = false, @nospecialize(target_subspace = nothing),
        @nospecialize(projective = :auto), @nospecialize(intrinsic = :auto), kw...
    )
    _solve_ab_initio_entry(
        F, alg, _solve_options_dict(kw), Progress.option(progress, show_progress),
        iterator_only, bitmask, stop_early_cb, catch_interrupt, target_subspace,
        projective, intrinsic
    )
end

# Without a seed draw a new one, so that a second attempt makes other random choices. The
# result stores it. Checkpoints need the same choices in every run.
_solve_seed(@nospecialize(seed), @nospecialize(checkpoints) = nothing) = !isnothing(seed) ? seed :
    isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt32) : UInt32(0)
_with_run_info(R, seed, groups) = _with_projective_groups(_with_seed(R, seed), groups)

# Several targets: `target_parameters` is a list of parameter vectors, or any
# collection when `transform_parameters` turns its elements into parameters.
function _many_targets(d::Dict{Symbol, Any})
    tp = get(d, :target_parameters, nothing)
    isnothing(tp) && return false
    haskey(d, :transform_parameters) && return true
    return !(tp isa AbstractVector && all(x -> x isa Number, tp))
end

# Options of the first step only. The parameter homotopy of the second step has no start system.
const _FIRST_STEP_ONLY_KWS = (
    :start_system, :only_torus, :balance, :scaling, :fixed_rows,
    :variable_groups,
)
const _SECOND_STEP_ONLY_KWS = (:transform_parameters, :transform_result, :flatten)

# Solve for many parameters in two steps, as recommended for HomotopyContinuation v2:
# solve once for random complex parameters from scratch, then track the solutions
# from these parameters to each target with a parameter homotopy.
Base.@nospecializeinfer @noinline function _solve_many_ab_initio(
        @nospecialize(F),
        alg::AbstractStartSystemAlgorithm,
        d::Dict{Symbol, Any}, @nospecialize(progress), iterator_only::Bool,
        @nospecialize(stop_early_cb), catch_interrupt::Bool, @nospecialize(projective)
    )
    F isa Union{ModelKit.System, ModelKit.InterpretedSystem} || throw(
        ArgumentError(
            "solving for many parameters needs a System or an InterpretedSystem"
        )
    )
    d = copy(d)
    targets = pop!(d, :target_parameters)
    seed = d[:seed]
    rng = Random.Xoshiro(seed)
    p0 = randn(rng, ComplexF64, ModelKit.nparameters(F))
    first_kws = Dict{Symbol, Any}(k => v for (k, v) in d if !(k in _SECOND_STEP_ONLY_KWS))
    second_kws = Dict{Symbol, Any}(k => v for (k, v) in d if !(k in _FIRST_STEP_ONLY_KWS))
    Progress.with(iterator_only ? false : progress, :solve, F, seed; mode = :solve) do
        R0 = solve(F, alg; target_parameters = p0, projective, pairs(first_kws)...)
        solve(
            F, solutions(R0); start_parameters = p0, target_parameters = targets, projective,
            iterator_only, stop_early_cb, catch_interrupt, pairs(second_kws)...
        )
    end
end

Base.@nospecializeinfer @noinline function _solve_ab_initio_entry(
        @nospecialize(F_in::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm,
        d::Dict{Symbol, Any}, @nospecialize(progress), iterator_only::Bool,
        @nospecialize(bitmask), @nospecialize(stop_early_cb), catch_interrupt::Bool,
        @nospecialize(target_subspace), @nospecialize(projective), @nospecialize(intrinsic)
    )
    intrinsic === :auto || intrinsic isa Bool || throw(ArgumentError("invalid intrinsic option"))
    seed = d[:seed] = _solve_seed(get(d, :seed, nothing), get(d, :checkpoints, nothing))
    if _many_targets(d)
        isnothing(target_subspace) ||
            throw(ArgumentError("use either target_parameters or target_subspace"))
        return _solve_many_ab_initio(
            F_in, alg, d, progress, iterator_only, stop_early_cb,
            catch_interrupt, projective
        )
    end
    intrinsic === :auto || !isnothing(target_subspace) ||
        throw(ArgumentError("intrinsic requires a target subspace"))
    F = F_in
    if !isnothing(target_subspace)
        F = Base.inferencebarrier(Slices.sliced_system)(_unwrap_modelkit_system(F), target_subspace)
    end
    F, n_fixed, proj_groups = _projective_patch_info(
        F, get(d, :variable_groups, nothing),
        seed, projective
    )
    size(F, 1) < size(F, 2) && _throw_underdetermined(size(F)...)
    targets = get(d, :targets, :isolated)
    expected = get(d, :expected, nothing)
    if _stream_requested(iterator_only, bitmask, stop_early_cb, catch_interrupt)
        R = _with_interrupt_recovery(catch_interrupt, targets, expected) do
            Base.inferencebarrier(_stream_solve_dict)(F, alg, stop_early_cb, bitmask, n_fixed, d)
        end
        return _with_run_info(R, seed, proj_groups)
    end
    R = Progress.with(progress, :solve, F, seed; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, targets, expected) do
            _check_known_kwargs(_solve_ab_initio, d, _SOLVE_AB_INITIO_KWS)
            _solve_ab_initio_impl(
                F,
                alg,
                Bool(get(d, :only_torus, false)),
                Bool(get(d, :balance, false)),
                get(d, :variable_groups, nothing),
                get(d, :scaling, :auto)::Symbol,
                get(d, :target_parameters, nothing),
                seed,
                get(d, :targets, :isolated)::Symbol,
                get(d, :profile, :default)::Symbol,
                get(d, :options, nothing),
                get(d, :retrack, nothing),
                get(d, :verify, :retracked)::Symbol,
                get(d, :certify, nothing),
                get(d, :endgame, :auto),
                get(d, :deflation, nothing),
                get(d, :detours, :default),
                expected,
                Float64(get(d, :rtol, 1.0e-6)),
                Int(get(_default_workers, d, :workers)),
                get(d, :tearing, :safe)::Symbol,
                get(d, :checkpoints, nothing),
                Int(get(d, :batch_size, 64)),
                Int(get(d, :checkpoint_revision, 1)),
                Int(get(d, :fixed_rows, n_fixed))
            )
        end
    end
    _with_run_info(R, seed, proj_groups)
end

Base.@nospecializeinfer function _solve_ab_initio(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm = AutoStartSystem();
        only_torus::Bool = false,
        balance::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
        scaling::Symbol = :auto,
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(seed::Union{Nothing, Integer} = nothing),
        targets::Symbol = :isolated,
        profile::Symbol = :default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::Symbol = :retracked,
        @nospecialize(certify::Union{Nothing, Symbol} = nothing),
        @nospecialize(endgame::Union{Nothing, EndgameOptions, Symbol} = :auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{Symbol, DetourOptions} = :default),
        @nospecialize(expected::Union{Nothing, Int} = nothing),
        rtol::Float64 = 1.0e-6,
        workers::Int = 1,
        tearing::Symbol = :safe,
        @nospecialize(checkpoints = nothing),
        batch_size::Int = 64,
        checkpoint_revision::Int = 1,
        fixed_rows::Int = 0,
    )
    _solve_ab_initio_impl(
        F, alg, only_torus, balance, variable_groups, scaling,
        target_parameters, seed, targets, profile, options, retrack, verify, certify,
        endgame, deflation, detours, expected, rtol, workers, tearing, checkpoints,
        batch_size, checkpoint_revision, fixed_rows
    )
end

Base.@nospecializeinfer @noinline function _solve_ab_initio_torn(
        torn::ModelKit.TornSystem, sys_q::ModelKit.System,
        F_orig_interp::ModelKit.InterpretedSystem, q_orig::Union{Nothing, Vector{ComplexF64}},
        alg::AbstractStartSystemAlgorithm, balance::Bool, scaling::Symbol, @nospecialize(seed),
        targets::Symbol, profile::Symbol, @nospecialize(opts_eff), @nospecialize(retrack_eff),
        verify::Symbol, cert_eff::Symbol, @nospecialize(eg_eff), def_eff::DeflationOptions,
        det_eff::DetourOptions, @nospecialize(expected), rtol::Float64, workers::Int,
        @nospecialize(checkpoints), batch_size::Int, checkpoint_revision::Int,
    )
    F_sys_q = q_orig === nothing ? F_orig_interp : ModelKit.InterpretedSystem(sys_q)
    R_core = _solve_ab_initio_impl(
        torn.system, alg, false, balance, nothing,
        scaling, nothing, seed, targets, profile, opts_eff, retrack_eff, verify,
        cert_eff, eg_eff, def_eff, det_eff, expected, rtol, workers, :none,
        checkpoints, batch_size, checkpoint_revision, 0
    )
    _lift_ab_initio_torn_result(
        R_core, torn, F_sys_q, F_orig_interp, q_orig;
        certify = cert_eff, workers, rtol
    )
end

Base.@nospecializeinfer @noinline function _solve_ab_initio_overdet(
        sys_q::ModelKit.System, F_orig_interp::ModelKit.InterpretedSystem,
        q_orig::Union{Nothing, Vector{ComplexF64}}, alg::AbstractStartSystemAlgorithm, only_torus::Bool,
        balance::Bool, @nospecialize(variable_groups), scaling::Symbol, @nospecialize(seed),
        targets::Symbol, profile::Symbol, @nospecialize(opts_eff), @nospecialize(retrack_eff),
        verify::Symbol, cert_eff::Symbol, @nospecialize(eg_eff), def_eff::DeflationOptions,
        det_eff::DetourOptions, @nospecialize(expected), rtol::Float64, workers::Int,
        @nospecialize(batches), fixed_rows::Int,
    )
    m, n = size(sys_q)
    S_sq = square_up(sys_q; mode = fixed_rows > 0 ? :degree : :matroid, fixed = fixed_rows, seed)
    size(S_sq.squared, 1) == n || throw(
        ArgumentError(
            "Overdetermined system ($m × $n) is rank-deficient (generic rank $(size(S_sq.squared, 1)) < $n)."
        )
    )
    R_sq = _solve_ab_initio_square_impl(
        S_sq.squared.system, S_sq.squared, nothing,
        alg, only_torus, balance, variable_groups, scaling, seed, targets,
        profile, opts_eff, retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff,
        expected, rtol, workers, batches
    )
    conflicts, unsure, cert_f, clusters = _filter_excess_solutions!(
        R_sq.records, R_sq.conflicts, R_sq.unsure, R_sq.certification, R_sq.clusters,
        F_orig_interp, q_orig
    )
    with_fields(R_sq; conflicts, unsure, certification = cert_f, clusters)
end

Base.@nospecializeinfer @noinline function _solve_ab_initio_impl(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm,
        only_torus::Bool,
        balance::Bool,
        @nospecialize(variable_groups),
        scaling::Symbol,
        @nospecialize(target_parameters),
        @nospecialize(seed),
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options),
        @nospecialize(retrack),
        verify::Symbol,
        @nospecialize(certify),
        @nospecialize(endgame),
        @nospecialize(deflation),
        @nospecialize(detours),
        @nospecialize(expected),
        rtol::Float64,
        workers::Int,
        tearing::Symbol,
        @nospecialize(checkpoints),
        batch_size::Int,
        checkpoint_revision::Int,
        fixed_rows::Int,
    )
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    batches = isnothing(checkpoints) ? nothing :
        (store = Checkpoints.store(checkpoints), size = batch_size, revision = checkpoint_revision)
    workers > 0 || throw(ArgumentError("workers must be positive"))
    verify in (:none, :retracked, :all) ||
        throw(ArgumentError("verify must be :none, :retracked or :all"))
    scaling in (:auto, :none) ||
        throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    tearing in (:safe, :aggressive, :none, :auto) ||
        throw(ArgumentError("tearing must be :safe, :aggressive, :none or :auto"))
    tear_mode = tearing === :auto ? :safe : tearing

    sys_orig = _unwrap_modelkit_system(F)
    F_orig_interp = _unwrap_interpreted_system(F)
    q_orig = target_parameters === nothing ? nothing : Vector{ComplexF64}(target_parameters)
    sys_q = q_orig === nothing ? sys_orig :
        Base.inferencebarrier(_specialize_parameters)(sys_orig, q_orig)::ModelKit.System
    _check_polynomial_and_dims(sys_q)
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        sys_q, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )

    # Tier-1 safe tearing upfront (preserves explicit variable_groups, only_torus, and never inflates path count)
    torn = _maybe_tear_ab_initio(
        sys_q, alg; mode = tear_mode, only_torus,
        variable_groups, workers
    )
    if torn !== nothing
        return Base.inferencebarrier(_solve_ab_initio_torn)(
            torn, sys_q, F_orig_interp, q_orig,
            alg, balance, scaling, seed, targets, profile, opts_eff, retrack_eff, verify,
            cert_eff, eg_eff, def_eff, det_eff, expected, rtol, workers, checkpoints, batch_size,
            checkpoint_revision
        )::Result
    end

    # Overdetermined (m > n): matroid-circuit squaring upfront + post-solve excess filtering
    m, n = size(sys_q)
    if m > n
        return Base.inferencebarrier(_solve_ab_initio_overdet)(
            sys_q, F_orig_interp, q_orig,
            alg, only_torus, balance, variable_groups, scaling, seed, targets, profile,
            opts_eff, retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, expected, rtol,
            workers, batches, fixed_rows
        )::Result
    end

    _solve_ab_initio_square_impl(
        sys_q, F_orig_interp, q_orig, alg, only_torus,
        balance, variable_groups, scaling, seed, targets, profile, opts_eff, retrack_eff,
        verify, cert_eff, eg_eff, def_eff, det_eff, expected, rtol, workers, batches
    )
end

##############################################################################
# 4. Deterministic Generic Base Parameters & Nonparametric Solver Plan
##############################################################################

function _generic_base_parameters(np::Int, seed::Union{Nothing, Integer} = nothing)
    rng = seed === nothing ? Random.Xoshiro(0x504152414d424153) : Random.Xoshiro(UInt64(hash(seed)))
    return ComplexF64[cis(2π * rand(rng)) * exp(0.2 * (2 * rand(rng) - 1)) for _ in 1:np]
end

struct _AbInitioSolverPlan{St, B <: Union{Nothing, AbstractStartSystemBundle}, P2}
    mode::Symbol                     # :single_stage, :polyhedral, :inconsistent, :zero_mv
    F_orig::ModelKit.InterpretedSystem
    F_sys_q::ModelKit.InterpretedSystem
    torn::Union{Nothing, ModelKit.TornSystem}
    S_sq::Union{Nothing, SquaredSystem}
    sc::TorusScaling
    only_torus::Bool
    F_cert_core::ModelKit.InterpretedSystem
    starts::St
    # Two-stage bundle & Stage-2 pool (when bundle !== nothing)
    bundle::B
    pool_stage2::P2
end
