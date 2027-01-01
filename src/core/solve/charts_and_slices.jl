# Core projective-chart, affine slice-system, and shared-evaluator primitives.

function _extract_modelkit_system(F)
    F isa ModelKit.System && return F
    F isa ModelKit.InterpretedSystem && return F.system
    F isa SquaredSystem && return F.original.system
    throw(ArgumentError("expected a ModelKit.System or InterpretedSystem, got $(typeof(F))"))
end

# Use a stream independent of the slices. A slice parallel to the chart
# has all its points at infinity.
_chart_rng(seed) = Random.Xoshiro(seed ⊻ 0x9b05688c2b3e6c1f)

function _homogeneous_chart(sys, groups, seed; coefficient_type = ComplexF64)
    vars = variables(sys)
    blocks = isnothing(groups) ? [vars] : [collect(Variable, g) for g in groups]
    flat = reduce(vcat, blocks; init = Variable[])
    length(flat) == length(vars) && Set(flat) == Set(vars) && all(!isempty, blocks) ||
        throw(ArgumentError("groups must partition the variables"))
    rows = ModelKit.inline_defs(sys)
    all(g -> all(f -> ModelKit.is_homogeneous(f, g), rows), blocks) ||
        throw(ArgumentError("expected multihomogeneous equations"))
    rng = _chart_rng(seed)
    linear(g) = sum(randn(rng, coefficient_type) * x for x in g)
    patches = [linear(g) - 1 for g in blocks]
    return (; vars, blocks, rows, patches, linear, rng)
end

# Homogeneous equations define a variety in projective space. Geometric and slice
# algorithms use a random affine chart: the last equation is cᵀx = 1. `_chart` returns
# the system without this equation and the vector c.
_chart(sys::ModelKit.System) = sys._chart[]
_is_charted(sys::ModelKit.System) = !isnothing(_chart(sys))
function _original_system(sys::ModelKit.System)
    chart = _chart(sys)
    isnothing(chart) && return sys
    length(chart.system) + 1 == length(sys) || throw(
        ArgumentError(
            "the equations of the projective witness changed. Create a new witness set."
        )
    )
    return chart.system
end
function _charted_system(sys::ModelKit.System, c::Vector{ComplexF64})
    # The caller can still add equations to sys after the chart has been fixed.
    original = copy(sys)
    vars = variables(original)
    S = System([ModelKit.inline_defs(original); sum(c[i] * vars[i] for i in eachindex(vars)) - 1], vars)
    S._chart[] = (; system = original, coefficients = c)
    return S
end
# A system with other equations `rows` on the same chart as `sys`.
_replace_equations(sys::ModelKit.System, rows) = _is_charted(sys) ?
    _charted_system(System(rows, variables(sys)), _chart(sys).coefficients) : System(rows, variables(sys))
# The rows of a system without the equation of the chart.
_equation_rows(sys::ModelKit.System) = ModelKit.inline_defs(_original_system(sys))

@noinline function _random_charted_system(sys::ModelKit.System, seed)::ModelKit.System
    return _charted_system(
        sys, LinearAlgebra.normalize(randn(_chart_rng(seed), ComplexF64, nvariables(sys)))
    )
end

# The system for the geometric and slice-monodromy algorithms: on a chart if the variety is projective.
ModelKit.@native_nospecializeinfer @noinline function _projective_system(
        @nospecialize(F), @nospecialize(projective), @nospecialize(seed),
        @nospecialize(target_parameters = nothing)
    )::ModelKit.System
    projective === :auto || projective isa Bool ||
        throw(ArgumentError("projective must be true, false or :auto"))
    sys = _specialize_parameters(_slice_system(F), target_parameters)
    (projective === false || _is_charted(sys)) && return sys
    projective === :auto && (isempty(sys.expressions) || nvariables(sys) <= 1) && return sys
    homogeneous = ModelKit.is_polynomial(sys) && is_homogeneous(sys)
    projective === :auto && !homogeneous && return sys
    groups = ModelKit.variable_groups(sys)
    isnothing(groups) || length(groups) == 1 || throw(
        ArgumentError(
            "the variety lies in a product of " *
                "projective spaces. Use projective_nid(F; groups) or projective_witness_sets, or " *
                "`projective = false` for the affine cone"
        )
    )
    homogeneous || throw(ArgumentError("expected homogeneous polynomial equations"))
    return ModelKit.@cold(_random_charted_system(sys, seed))::ModelKit.System
end
# A slice with constant terms cuts the affine cone.
function _projective_slice_system(F, L::LinearSubspace, projective, seed, target_parameters)
    is_linear(L) || (projective === true ? _affine_slice_error() : (projective = false))
    return _projective_system(F, projective, seed, target_parameters)
end
_affine_slice_error() = throw(
    ArgumentError(
        "the variety is projective. Use a linear subspace " *
            "without constant terms"
    )
)
# The equation of the chart is one more equation. It is never mixed with the others.
function _chart_options(sys::ModelKit.System, max_codim, fixed_rows)
    max_codim = something(max_codim, typemax(Int))
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    _is_charted(sys) || return Int(max_codim), fixed_rows
    return max_codim == typemax(Int) ? typemax(Int) : Int(max_codim) + 1, max(fixed_rows, 1)
end
# The representative of a projective point on the chart, or `nothing` if it is not on the chart.
function _on_chart(sys::ModelKit.System, x::AbstractVector)
    _is_charted(sys) || return x
    c = _chart(sys).coefficients
    length(x) == length(c) || throw(DimensionMismatch("invalid point dimension"))
    all(iszero, x) && throw(ArgumentError("the zero vector is not a point in projective space"))
    a = sum(c[i] * x[i] for i in eachindex(c))
    return abs(a) <= eps() * LinearAlgebra.norm(c) * LinearAlgebra.norm(x) ? nothing : x ./ a
end
function _check_on_chart(sys::ModelKit.System, x::AbstractVector)
    y = _on_chart(sys, x)
    return isnothing(y) ? throw(ArgumentError("a point is not on the affine chart. Use another seed")) : y
end

_slice_rows(L, vars) = Expression[
    sum(L.A[i, j] * vars[j] for j in eachindex(vars)) -
        L.b[i] for i in 1:codim(L)
]

function _sliced_system(F, L)
    vars = variables(F)
    length(vars) == ambient_dim(L) || throw(DimensionMismatch("invalid ambient dimension"))
    return System(
        [ModelKit.inline_defs(F); _slice_rows(L, vars)], vars, F.parameters;
        variable_groups = F.variable_groups
    )
end

# Pack / unpack `(A, b)` as a parameter vector `[vec(A); b]` of length `c * (n + 1)`
function _subspace_to_params(L::LinearSubspace)
    return vcat(vec(ComplexF64.(L.A)), ComplexF64.(L.b))
end

function _params_to_subspace(p::Vector{ComplexF64}, c::Int, n::Int)
    A = reshape(copy(view(p, 1:(c * n))), c, n)
    b = copy(view(p, (c * n + 1):(c * (n + 1))))
    return LinearSubspace(A, b)
end

# The evaluators of a system are built once. Each call returns a copy with its own buffers.
_evaluator(F::ModelKit.System) = _shared_evaluator(() -> quick_evaluator(F), F, :evaluator)
function _shared_evaluator(build, F::ModelKit.System, key::Symbol)
    base = ModelKit.solver_cache!(F, key) do
        G = build()
        certification_system(G)
        G
    end
    return worker_system(base::ModelKit.InterpretedSystem)
end

# Build the UN-SQUARED `(m + c) × n` parameterized slice system:
#   `F_slice(x; vec(A), b) = [F(x; fixed_p); A * x - b] = 0`
# Zero Bertini squaring (`R_sq` deleted in WP-OD5) — exact variety with zero excess roots.
function _build_slice_system(
        F_in::Union{ModelKit.System, ModelKit.InterpretedSystem},
        c::Int,
        ::Random.AbstractRNG = Random.Xoshiro();
        fixed_p::Union{Nothing, AbstractVector} = nothing,
    )
    F_base = F_in isa ModelKit.System ? F_in : F_in.system
    m, n = size(F_base)
    (1 <= c <= n) || throw(ArgumentError("codimension $c out of range 1:$n"))
    m + c >= n || throw(
        ArgumentError(
            "system has $m equations in $n variables, fewer than n - codim = $(n - c)"
        )
    )
    k_orig = ModelKit.nparameters(F_base)
    p_fixed = if k_orig > 0
        fixed_p === nothing && throw(
            ArgumentError(
                "system has $k_orig parameters; fix parameters before LinearSubspace slicing"
            )
        )
        fp = Vector{ComplexF64}(fixed_p)
        length(fp) == k_orig || throw(
            DimensionMismatch(
                "expected $k_orig fixed parameters, got $(length(fp))"
            )
        )
        fp
    else
        nothing
    end
    isnothing(p_fixed) || return _build_extrinsic_target_system(F_base, c, p_fixed)
    return _shared_evaluator(() -> _build_extrinsic_target_system(F_base, c, nothing), F_base, Symbol(:slice_, c))
end

# The evaluator of `support` together with the equations of the slice, and its parameters.
# All slices of the same dimension share it.
_slice_equations(support::System, L::LinearSubspace) = codim(L) == 0 ? (_evaluator(support), nothing) :
    (_build_slice_system(support, codim(L)), _subspace_to_params(L))
