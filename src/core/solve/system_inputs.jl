# Core system-input unwrapping, parameter specialization, variable-group resolution,
# projective chart patching, seed/result helpers, and original-system recertification.

##############################################################################
# 1. System Unwrapping & Parameter Specialization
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
            "the system has $(Printing.count_string(length(params), "parameter")). Specify the values with `target_parameters = p`, " *
                "or use `monodromy_solve` to solve for random parameters"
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

function _empty_solve_result(
        targets::Symbol, certify::Symbol,
        endgame::Union{Nothing, EndgameOptions}; expected::Union{Nothing, Int} = 0
    )
    seconds = Dict(:first => 0.0, :retrack => 0.0, :verify => 0.0, :certify => 0.0, :endgame => 0.0)
    cert = certify === :none ? nothing : CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
    return Result(
        PathResult[], Vector{Int}[], Int[], expected, Int[], seconds, cert,
        endgame, SingularCluster[], :none, targets
    )
end

##############################################################################
# 2. Variable-Group Normalization & Projective Chart Patching
##############################################################################

function _resolve_variable_groups(
        sys::ModelKit.System,
        variable_groups::Union{Nothing, AbstractVector}
    )
    vars = ModelKit.variables(sys)
    n = length(vars)
    vg = variable_groups === nothing ? ModelKit.variable_groups(sys) : variable_groups
    vg === nothing && return nothing
    var_to_idx = Dict{ModelKit.Variable, Int}(v => j for (j, v) in enumerate(vars))
    groups = Vector{Vector{Int}}(undef, length(vg))
    seen = falses(n)
    total = 0
    g = 0
    for grp in vg
        g += 1
        isempty(grp) && throw(ArgumentError("variable_groups[$g] cannot be empty."))
        idx_g = Vector{Int}(undef, length(grp))
        r = 0
        for item in grp
            r += 1
            j = if item isa Integer
                Int(item)
            elseif item isa ModelKit.Variable
                get(var_to_idx, item, 0)
            else
                throw(ArgumentError("variable_groups entries must be Variables or Int indices, got $(typeof(item))."))
            end
            (1 <= j <= n) || throw(ArgumentError("Variable $item in variable_groups is not a system variable."))
            seen[j] && throw(ArgumentError("Variable index $j appears in multiple variable_groups."))
            seen[j] = true
            idx_g[r] = j
            total += 1
        end
        sort!(idx_g)
        groups[g] = idx_g
    end
    total == n || throw(ArgumentError("variable_groups must partition all $n variables (covered $total)."))
    sort!(groups; by = first)
    return groups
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
    chart = _homogeneous_chart(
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

##############################################################################
# 3. Seed, Generic Base Parameters & Original-System Recertification
##############################################################################

# Without a seed draw a new one, so that a second attempt makes other random choices. The
# result stores it. Checkpoints need the same choices in every run.
_solve_seed(@nospecialize(seed), @nospecialize(checkpoints) = nothing) = !isnothing(seed) ? seed :
    isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt32) : UInt32(0)
_with_run_info(R, seed, groups) = _with_projective_groups(_with_seed(R, seed), groups)

function _generic_base_parameters(np::Int, seed::Union{Nothing, Integer} = nothing)
    rng = seed === nothing ? Random.Xoshiro(0x504152414d424153) : Random.Xoshiro(UInt64(hash(seed)))
    return ComplexF64[cis(2π * rand(rng)) * exp(0.2 * (2 * rand(rng) - 1)) for _ in 1:np]
end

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
