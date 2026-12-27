module Slices

import LinearAlgebra
import Random

using ..ModelKit: ModelKit, System, InterpretedSystem, Expression, Variable,
    ComplexDF64, variables, nvariables, expressions, exponents_coefficients,
    is_homogeneous, certification_system, worker_system, quick_evaluator

using ..LA: LA, SolverDDLA, SplitDDLU, SplitDDQR, factorize!, with_single_blas_thread

using ..HomotopyContinuation: SquaredSystem, LinearSubspace,
    ExtrinsicDescription, IntrinsicDescription, ParameterHomotopy,
    ambient_dim, codim, is_linear, solve, is_success,
    specialize_parameters, slice_system, build_extrinsic_target_system,
    make_projective_frame

# Internal submodule: no `export`s (Documenter walks submodules).
# Shared slice-system, homogeneous chart, row-scaling, DD polish, and parallel-trace helpers
# used across Core, CertifiedPathTracking, Monodromy, and NumericalAlgebraicGeometry.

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
    (; vars, blocks, rows, patches, linear, rng)
end

# Homogeneous equations define a variety in projective space. Geometric and slice
# algorithms use a random affine chart: the last equation is cᵀx = 1. `_chart` returns
# the system without this equation and the vector c.
_chart(sys::ModelKit.System) = sys._chart[]
_is_charted(sys::ModelKit.System) = !isnothing(_chart(sys))
function _original_system(sys::ModelKit.System)
    chart = _chart(sys)
    isnothing(chart) && return sys
    length(chart.system) + 1 == length(sys) || throw(ArgumentError(
        "the equations of the projective witness changed. Create a new witness set."))
    chart.system
end
function _charted_system(sys::ModelKit.System, c::Vector{ComplexF64})
    # The caller can still add equations to sys after the chart has been fixed.
    original = copy(sys)
    vars = variables(original)
    S = System([ModelKit.inline_defs(original); sum(c[i] * vars[i] for i in eachindex(vars)) - 1], vars)
    S._chart[] = (; system = original, coefficients = c)
    S
end
# A system with other equations `rows` on the same chart as `sys`.
_replace_equations(sys::ModelKit.System, rows) = _is_charted(sys) ?
    _charted_system(System(rows, variables(sys)), _chart(sys).coefficients) : System(rows, variables(sys))
# The rows of a system without the equation of the chart.
_equation_rows(sys::ModelKit.System) = ModelKit.inline_defs(_original_system(sys))

# The system for the geometric and slice-monodromy algorithms: on a chart if the variety is projective.
function _projective_system(F, projective, seed, target_parameters = nothing)
    projective === :auto || projective isa Bool ||
        throw(ArgumentError("projective must be true, false or :auto"))
    sys = specialize_parameters(slice_system(F), target_parameters)
    (projective === false || _is_charted(sys)) && return sys
    projective === :auto && (isempty(sys.expressions) || nvariables(sys) <= 1) && return sys
    homogeneous = ModelKit.is_polynomial(sys) && is_homogeneous(sys)
    projective === :auto && !homogeneous && return sys
    groups = ModelKit.variable_groups(sys)
    isnothing(groups) || length(groups) == 1 || throw(ArgumentError("the variety lies in a product of " *
        "projective spaces. Use projective_nid(F; groups) or projective_witness_sets, or " *
        "`projective = false` for the affine cone"))
    homogeneous || throw(ArgumentError("expected homogeneous polynomial equations"))
    _charted_system(sys, LinearAlgebra.normalize(randn(_chart_rng(seed), ComplexF64, nvariables(sys))))
end
# A slice with constant terms cuts the affine cone.
function _projective_slice_system(F, L::LinearSubspace, projective, seed, target_parameters)
    is_linear(L) || (projective === true ? _affine_slice_error() : (projective = false))
    _projective_system(F, projective, seed, target_parameters)
end
_affine_slice_error() = throw(ArgumentError("the variety is projective. Use a linear subspace " *
    "without constant terms"))
# The equation of the chart is one more equation. It is never mixed with the others.
function _chart_options(sys::ModelKit.System, max_codim, fixed_rows)
    max_codim = something(max_codim, typemax(Int))
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    _is_charted(sys) || return Int(max_codim), fixed_rows
    max_codim == typemax(Int) ? typemax(Int) : Int(max_codim) + 1, max(fixed_rows, 1)
end
# The representative of a projective point on the chart, or `nothing` if it is not on the chart.
function _on_chart(sys::ModelKit.System, x::AbstractVector)
    _is_charted(sys) || return x
    c = _chart(sys).coefficients
    length(x) == length(c) || throw(DimensionMismatch("invalid point dimension"))
    all(iszero, x) && throw(ArgumentError("the zero vector is not a point in projective space"))
    a = sum(c[i] * x[i] for i in eachindex(c))
    abs(a) <= eps() * LinearAlgebra.norm(c) * LinearAlgebra.norm(x) ? nothing : x ./ a
end
function _check_on_chart(sys::ModelKit.System, x::AbstractVector)
    y = _on_chart(sys, x)
    isnothing(y) ? throw(ArgumentError("a point is not on the affine chart. Use another seed")) : y
end

_slice_rows(L, vars) = Expression[sum(L.A[i, j] * vars[j] for j in eachindex(vars)) -
    L.b[i] for i in 1:codim(L)]

function _sliced_system(F, L)
    vars = variables(F)
    length(vars) == ambient_dim(L) || throw(DimensionMismatch("invalid ambient dimension"))
    System([ModelKit.inline_defs(F); _slice_rows(L, vars)], vars, F.parameters;
        variable_groups = F.variable_groups)
end

# Pack / unpack `(A, b)` as a parameter vector `[vec(A); b]` of length `c * (n + 1)`
function _subspace_to_params(L::LinearSubspace)
    vcat(vec(ComplexF64.(L.A)), ComplexF64.(L.b))
end

function _params_to_subspace(p::Vector{ComplexF64}, c::Int, n::Int)
    A = reshape(copy(view(p, 1:(c * n))), c, n)
    b = copy(view(p, (c * n + 1):(c * (n + 1))))
    LinearSubspace(A, b)
end

# The evaluators of a system are built once. Each call returns a copy with its own buffers.
_evaluator(F::ModelKit.System) = _shared_evaluator(() -> quick_evaluator(F), F, :evaluator)
function _shared_evaluator(build, F::ModelKit.System, key::Symbol)
    base = ModelKit.solver_cache!(F, key) do
        G = build()
        certification_system(G)
        G
    end
    worker_system(base::ModelKit.InterpretedSystem)
end

# Build the UN-SQUARED `(m + c) × n` parameterized slice system:
#   `F_slice(x; vec(A), b) = [F(x; fixed_p); A * x - b] = 0`
# Zero Bertini squaring (`R_sq` deleted in WP-OD5) — exact variety with zero excess roots.
function _build_slice_system(
    F_in::Union{ModelKit.System,ModelKit.InterpretedSystem},
    c::Int,
    ::Random.AbstractRNG = Random.Xoshiro();
    fixed_p::Union{Nothing,AbstractVector} = nothing,
)
    F_base = F_in isa ModelKit.System ? F_in : F_in.system
    m, n = size(F_base)
    (1 <= c <= n) || throw(ArgumentError("codimension $c out of range 1:$n"))
    m + c >= n || throw(ArgumentError(
        "system has $m equations in $n variables, fewer than n - codim = $(n - c)"))
    k_orig = ModelKit.nparameters(F_base)
    p_fixed = if k_orig > 0
        fixed_p === nothing && throw(ArgumentError(
            "system has $k_orig parameters; fix parameters before LinearSubspace slicing"))
        fp = Vector{ComplexF64}(fixed_p)
        length(fp) == k_orig || throw(DimensionMismatch(
            "expected $k_orig fixed parameters, got $(length(fp))"))
        fp
    else
        nothing
    end
    isnothing(p_fixed) || return build_extrinsic_target_system(F_base, c, p_fixed)
    _shared_evaluator(() -> build_extrinsic_target_system(F_base, c, nothing), F_base, Symbol(:slice_, c))
end

# Sample an orthonormal `LinearSubspace` of codimension `c` in `ℂⁿ` whose offset vector `b`
# has scale `b_scale` (so slices sweep through varieties far from the origin).
function _sample_scaled_subspace(
    n::Int,
    c::Int,
    b_scale::Float64,
    rng::Random.AbstractRNG,
)
    A_raw = randn(rng, ComplexF64, c, n)
    Fqr = LA.dense_qr(Matrix(A_raw'))
    Q_full = Fqr.Q * Matrix{ComplexF64}(LinearAlgebra.I, n, n)
    Q1 = Q_full[:, 1:c]
    Y = Q_full[:, (c + 1):n]
    A_orth = Matrix{ComplexF64}(Q1')
    b_orth = b_scale .* randn(rng, ComplexF64, c)
    u0 = Q1 * b_orth
    LinearSubspace{ComplexF64}(
        ExtrinsicDescription{ComplexF64}(A_orth, b_orth),
        IntrinsicDescription{ComplexF64}(Y, u0),
        make_projective_frame(Y, u0),
    )
end

# Refine a batch of approximate zeros of `F_sys(x; p_dd) = 0` in `ComplexDF64` (~32 decimal
# digits) using `SplitDDLU` (m == n) or `SplitDDQR` (m > n), parallelized across `workers` threads.
function _refine_dd_batch(
    F_sys::ModelKit.InterpretedSystem,
    xs::Vector{Vector{ComplexF64}},
    p_dd::Vector{ComplexDF64},
    workers::Int,
)
    D = length(xs)
    m, n = size(F_sys)
    out = Vector{Vector{ComplexDF64}}(undef, D)
    D == 0 && return out
    nw = max(1, min(workers, Threads.nthreads(:default), D))

    function refine_range!(F_w, lo::Int, hi::Int)
        la = m > n ? SolverDDLA(SplitDDQR(m, n)) : SolverDDLA(SplitDDLU(n))
        u_dd = Vector{ComplexDF64}(undef, m)
        U_dd = Matrix{ComplexDF64}(undef, m, n)
        Δ_dd = Vector{ComplexDF64}(undef, n)
        for k = lo:hi
            x_dd = ComplexDF64.(xs[k])
            for _ = 1:4
                ModelKit.evaluate_and_jacobian!(u_dd, U_dd, F_w, x_dd, p_dd)
                factorize!(la, U_dd)
                LinearAlgebra.issuccess(la) || break
                LinearAlgebra.ldiv!(Δ_dd, la, u_dd)
                max_rel = 0.0
                ok = true
                @inbounds for i = 1:n
                    d = Δ_dd[i]
                    if !isfinite(d)
                        ok = false
                        break
                    end
                    x_dd[i] -= d
                    s = max(1.0, Float64(abs(x_dd[i])))
                    r = Float64(abs(d)) / s
                    r > max_rel && (max_rel = r)
                end
                ok || break
                max_rel <= 1e-30 && break
            end
            out[k] = x_dd
        end
        nothing
    end

    if nw == 1
        refine_range!(F_sys, 1, D)
    else
        # Pre-instantiate worker-private evaluators on main thread for zero contention
        F_ws = [worker_system(F_sys) for _ = 1:nw]
        chunk = cld(D, nw)
        with_single_blas_thread() do
            @sync for w = 1:nw
                lo = (w - 1) * chunk + 1
                hi = min(D, w * chunk)
                lo > hi && continue
                Fw = F_ws[w]
                Threads.@spawn :default refine_range!(Fw, lo, hi)
            end
        end
    end
    out
end

# Use one complex line of parallel slices b + t*d. Symmetric samples at
# t = ±1 cancel identically on any odd branch through the base point.
# Choose a common phase away from ±1 and compare slopes at t = 1 and t = ρ.
function _trace_parameters(p0, b_indices, rng, step_scale)
    step = step_scale * max(1.0, LinearAlgebra.norm(view(p0, b_indices)))
    ρ = cispi(0.35 + 0.3 * rand(rng))
    base = ComplexDF64.(p0)
    p1, p2 = copy(base), copy(base)
    for i in b_indices
        d = ComplexDF64(step * cis(2π * rand(rng)))
        p1[i] += d
        p2[i] += ComplexDF64(ρ) * d
    end
    base, p1, p2, ρ
end

# Multiply the slope difference by ρ to avoid division. |ρ| = 1.
@inline _trace_defect(x0, x1, x2, ρ) = (x2 - x0) - ρ * (x1 - x0)

function _trace_translate(F, xs, p0, p, workers, profile; options = nothing, retrack = nothing)
    H = ParameterHomotopy(F, p0, ComplexF64.(p))
    # A trace check can run on a graph worker. It must not open another panel.
    opts = (; targets = :regular, certify = :none, verify = :none, endgame = nothing,
        workers, tearing = :none, normalize = Inf, progress = nothing)
    R = solve(H, xs; profile, options, retrack, opts...)
    if profile === :fast && !all(is_success, R.records)
        R = solve(H, xs; profile = :default, opts...)
    end
    R.records
end

# Return the trace defect relative to the displacement, or Inf on tracking failure.
function _parallel_trace_error(
    F_slice::ModelKit.InterpretedSystem,
    xs::Vector{Vector{ComplexF64}},
    p0::Vector{ComplexF64},
    b_indices::AbstractVector{Int},
    rng::Random.AbstractRNG;
    workers::Int = 1,
    step_scale::Float64 = 0.2,
    polish::Bool = false,
    trace_point = identity,
)
    isempty(xs) && return Inf
    base, p1, p2, ρ = _trace_parameters(p0, b_indices, rng, step_scale)
    profile = polish ? :fast : :default
    r1 = _trace_translate(F_slice, xs, p0, p1, workers, profile)
    all(is_success, r1) || return Inf
    r2 = _trace_translate(F_slice, xs, p0, p2, workers, profile)
    all(is_success, r2) || return Inf
    xs1 = [r.x for r in r1]
    xs2 = [r.x for r in r2]
    if polish
        return _relative_trace_error(
            trace_point.(_refine_dd_batch(F_slice, xs, base, workers)),
            trace_point.(_refine_dd_batch(F_slice, xs1, p1, workers)),
            trace_point.(_refine_dd_batch(F_slice, xs2, p2, workers)),
            ComplexDF64(ρ), 1e-12)
    end
    _relative_trace_error(trace_point.(xs), trace_point.(xs1), trace_point.(xs2), ρ, 1e-3)
end

function _relative_trace_error(xs, xs1, xs2, ρ, scale_floor)
    defect = zeros(typeof(ρ), length(first(xs)))
    max_disp = 0.0
    max_x = 1.0
    for k in eachindex(xs)
        x0, x1, x2 = xs[k], xs1[k], xs2[k]
        for i in eachindex(x0)
            defect[i] += _trace_defect(x0[i], x1[i], x2[i], ρ)
            max_disp = max(max_disp, Float64(abs(x1[i] - x0[i])), Float64(abs(x2[i] - x0[i])))
            max_x = max(max_x, Float64(abs(x0[i])))
        end
    end
    maximum(z -> Float64(abs(z)), defect) / max(max_disp, scale_floor * max_x)
end

# The evaluator of `support` together with the equations of the slice, and its parameters.
# All slices of the same dimension share it.
_slice_equations(support::System, L::LinearSubspace) = codim(L) == 0 ? (_evaluator(support), nothing) :
    (_build_slice_system(support, codim(L)), _subspace_to_params(L))

# An evaluator, its parameters and the absolute values of the coefficients of each row.
struct _RowScaleSpec
    sys::System
    interp::InterpretedSystem
    p::Union{Nothing,Vector{ComplexF64}}
    terms::Union{Nothing,Vector{Tuple{Matrix{Int},Vector{Float64}}}}
end

_row_scale_spec(sys::System) = _RowScaleSpec(sys, _evaluator(sys), nothing, _row_terms(sys))

# The rows of `support` followed by those of the slice `L`.
function _row_scale_spec(support::System, L::LinearSubspace)
    F, p = _slice_equations(support, L)
    terms = _row_terms(support)
    if !isnothing(terms)
        n = ambient_dim(L)
        E = [Matrix{Int}(LinearAlgebra.I, n, n) zeros(Int, n)]
        terms = [terms; [(E, [abs.(ComplexF64.(L.A[i, :])); abs(ComplexF64(L.b[i]))]) for i in 1:codim(L)]]
    end
    _RowScaleSpec(F.system, F, p, terms)
end

_row_terms(sys::System) = something(ModelKit.solver_cache!(sys, :row_terms) do
    ModelKit.is_polynomial(sys) && ModelKit.estimate_expanded_terms(sys, 20_000) <= 20_000 || return Some(nothing)
    vars = variables(sys)
    try
        Some(Tuple{Matrix{Int},Vector{Float64}}[
            let (E, C) = exponents_coefficients(f, vars)
                (E, Float64[abs(ComplexF64(c)) for c in C])
            end for f in expressions(sys)
        ])
    catch err
        err isa ModelKit.PolynomialError || rethrow()
        Some(nothing)
    end
end)

function _row_scales_at(spec::_RowScaleSpec, x::AbstractVector)
    m, n = size(spec.sys)
    scales = Vector{Float64}(undef, m)
    if spec.terms !== nothing
        ax = Float64[max(1.0, Float64(abs(x[i]))) for i in 1:n]
        @inbounds for r in 1:m
            E, C = spec.terms[r]
            s = 0.0
            for j in eachindex(C)
                t = C[j]
                for i in 1:n
                    e = E[i, j]
                    e == 0 || (t *= ax[i]^e)
                end
                s += t
            end
            scales[r] = s
        end
        return scales
    end
    # Fallback for huge DAGs: scale by Jacobian row norm * max(1, ‖x‖_∞).
    u = Vector{ComplexF64}(undef, m)
    U = Matrix{ComplexF64}(undef, m, n)
    xf = ComplexF64[ComplexF64(z) for z in x]
    ModelKit.evaluate_and_jacobian!(u, U, spec.interp, xf, spec.p)
    xnorm = max(1.0, LinearAlgebra.norm(xf, Inf))
    @inbounds for r in 1:m
        rn = 0.0
        for c in 1:n
            rn += abs2(U[r, c])
        end
        scales[r] = max(1.0, sqrt(rn) * xnorm, abs(u[r]))
    end
    scales
end

function _dd_scaled_residual(spec::_RowScaleSpec, x_dd::Vector{ComplexDF64},
        u_dd::Vector{ComplexDF64} = Vector{ComplexDF64}(undef, size(spec.sys, 1)))
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) || return Inf
    ModelKit.evaluate!(u_dd, spec.interp, x_dd, spec.p)
    scales = _row_scales_at(spec, x_dd)
    worst = 0.0
    @inbounds for i in eachindex(u_dd)
        v = Float64(abs(u_dd[i]))
        iszero(v) && continue
        s = scales[i]
        isfinite(v) && isfinite(s) && s > 0.0 || return Inf
        r = v / s
        r > worst && (worst = r)
    end
    worst
end

# Clean unexported module API (no `_` prefixes across module boundaries)
const extract_modelkit_system = _extract_modelkit_system
const homogeneous_chart = _homogeneous_chart
const chart = _chart
const is_charted = _is_charted
const original_system = _original_system
const charted_system = _charted_system
const replace_equations = _replace_equations
const equation_rows = _equation_rows
const projective_system = _projective_system
const projective_slice_system = _projective_slice_system
const affine_slice_error = _affine_slice_error
const chart_options = _chart_options
const on_chart = _on_chart
const check_on_chart = _check_on_chart
const slice_rows = _slice_rows
const sliced_system = _sliced_system
const subspace_to_params = _subspace_to_params
const params_to_subspace = _params_to_subspace
const evaluator = _evaluator
const shared_evaluator = _shared_evaluator
const build_slice_system = _build_slice_system
const sample_scaled_subspace = _sample_scaled_subspace
const refine_dd_batch = _refine_dd_batch
const trace_parameters = _trace_parameters
const trace_defect = _trace_defect
const trace_translate = _trace_translate
const parallel_trace_error = _parallel_trace_error
const relative_trace_error = _relative_trace_error
const slice_equations = _slice_equations
const RowScaleSpec = _RowScaleSpec
const row_scale_spec = _row_scale_spec
const row_terms = _row_terms
const row_scales_at = _row_scales_at
const dd_scaled_residual = _dd_scaled_residual

end # module Slices
