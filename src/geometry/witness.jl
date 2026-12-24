export WitnessSet, NumericalIrreducibleDecomposition, witness_set, witness_superset,
    numerical_irreducible_decomposition, nid, witness_sets, witness_supersets, components, ncomponents,
    move_slice, sample, membership, decompose, reduced_support

const _Point = Vector{ComplexF64}

# As in v2, homogeneous equations define a variety in projective space. All computations use a
# random affine chart: the last equation is cᵀx = 1. `_chart` returns the system without this
# equation and the vector c.
_chart(sys::System) = sys._chart[]
_is_charted(sys::System) = !isnothing(_chart(sys))
_original_system(sys::System) = _is_charted(sys) ? _chart(sys).system : sys
function _charted_system(sys::System, c::Vector{ComplexF64})
    vars = variables(sys)
    S = System([ModelKit.inline_defs(sys); sum(c[i] * vars[i] for i in eachindex(vars)) - 1], vars)
    S._chart[] = (; system = sys, coefficients = c)
    S
end
# A system with other equations `rows` on the same chart as `sys`.
_replace_equations(sys::System, rows) = _is_charted(sys) ?
    _charted_system(System(rows, variables(sys)), _chart(sys).coefficients) : System(rows, variables(sys))
# The rows of a system without the equation of the chart.
_equation_rows(sys::System) = ModelKit.inline_defs(_original_system(sys))

# The system for the geometric algorithms: on a chart if the variety is projective.
function _projective_system(F, projective, seed, target_parameters = nothing)
    projective === :auto || projective isa Bool ||
        throw(ArgumentError("projective must be true, false or :auto"))
    sys = _specialize_parameters(_slice_system(F), target_parameters)
    (projective === false || _is_charted(sys)) && return sys
    if projective === :auto
        length(sys) > 0 && nvariables(sys) > 1 && ModelKit.is_polynomial(sys) && is_homogeneous(sys) ||
            return sys
    end
    groups = ModelKit.variable_groups(sys)
    isnothing(groups) || length(groups) == 1 || throw(ArgumentError("the variety lies in a product of " *
        "projective spaces. Use projective_nid(F; groups) or projective_witness_sets, or " *
        "`projective = false` for the affine cone"))
    ModelKit.is_polynomial(sys) && is_homogeneous(sys) ||
        throw(ArgumentError("expected homogeneous polynomial equations"))
    # The random slices use the same seed. A separate stream keeps the chart independent of
    # them: a slice parallel to the chart has all its points at infinity.
    rng = Random.Xoshiro(seed ⊻ 0x9b05688c2b3e6c1f)
    _charted_system(sys, LinearAlgebra.normalize(randn(rng, ComplexF64, nvariables(sys))))
end
# The equation of the chart is one more equation. It is never mixed with the others.
function _chart_options(sys::System, max_codim, fixed_rows)
    max_codim = something(max_codim, typemax(Int))
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    _is_charted(sys) || return Int(max_codim), fixed_rows
    max_codim == typemax(Int) ? typemax(Int) : Int(max_codim) + 1, max(fixed_rows, 1)
end

# The representative of a projective point on the chart, or `nothing` if it is not on the chart.
function _on_chart(sys::System, x::AbstractVector)
    _is_charted(sys) || return x
    c = _chart(sys).coefficients
    length(x) == length(c) || throw(DimensionMismatch("invalid point dimension"))
    all(iszero, x) && throw(ArgumentError("the zero vector is not a point in projective space"))
    a = sum(c[i] * x[i] for i in eachindex(c))
    abs(a) <= eps() * LinearAlgebra.norm(c) * LinearAlgebra.norm(x) ? nothing : x ./ a
end
function _check_on_chart(sys::System, x::AbstractVector)
    y = _on_chart(sys, x)
    isnothing(y) ? throw(ArgumentError("a point is not on the affine chart. Use another seed")) : y
end
_on_chart(W, x::AbstractVector) = _on_chart(W.system, x)

_require_affine(W, name) = _is_charted(W.system) && throw(ArgumentError(
    "$name needs an affine variety. Use `projective = false` for the affine cone"))

"""
    WitnessSet

Numerical witnesses on one affine slice. The equations in `system` are
the original ones. `support` is the system used for transport. A trace
pass is numerical evidence. `coverage` records how the set was obtained.
When only a square subsystem was certified, `certification(W)` is
`nothing` and `W.square` holds that system and its certification result.

`W.residual` identifies a lower dimensional set in a mixed intersection.
The next intersection with a hypersurface uses the parent equations.
Pass `residual = false` to `intersect` to cut this set independently.

If the equations are homogeneous, `W.projective` is `true`, and `W` describes a variety in
projective space: `dim(W)` is the projective dimension, and `linear_subspace(W)` is a linear
subspace without constant terms. Each point of `solutions(W)` is one representative. They lie on
a random affine chart `cᵀx = 1`. The field `system` contains this equation as the last row, and
`system(W)` returns the equations without it.
"""
struct WitnessSet
    system::System
    support::System
    slice::LinearSubspace
    points::Vector{_Point}
    certification::Union{Nothing,CertificationResult}
    coverage::Symbol
    trace_status::Symbol
    square::Union{Nothing,@NamedTuple{system::System, certification::CertificationResult}}
    projective::Bool
    records::Union{Nothing,Vector{PathResult}}
    # A lower dimensional part of a mixed intersection. A further hypersurface
    # cut must keep the larger components of the parent system in the equations.
    residual::Bool
    function WitnessSet(system, support, slice, points, certification, coverage, trace_status,
            square, records = nothing, residual = false)
        isnothing(records) || length(records) == length(points) ||
            throw(DimensionMismatch("expected one result per witness point"))
        new(system, support, slice, points, certification, coverage, trace_status, square,
            _is_charted(system), records, residual)
    end
end
WitnessSet(sys, support, L, points, C::CertificationResult, coverage, trace_status) =
    WitnessSet(sys, support, L, points, C, coverage, trace_status, nothing)

_residual_witness(W::WitnessSet) = WitnessSet(W.system, W.support, W.slice, W.points,
    W.certification, W.coverage, W.trace_status, W.square, W.records, true)

_witness_certificates(W) = isnothing(W.square) ? W.certification : W.square.certification
_witness_equations(W) = isnothing(W.square) ? _sliced_system(W.support, W.slice) : W.square.system

dim(W::WitnessSet) = codim(W.slice)
codim(W::WitnessSet) = dim(W.slice) - W.projective
ambient_dim(W::WitnessSet) = ambient_dim(W.slice)
ModelKit.degree(W::WitnessSet) = length(W.points)
"""
    solutions(W::WitnessSet)

Get the solutions stored in `W`.
"""
solutions(W::WitnessSet) = W.points

"""
    results(W::WitnessSet)

Get the results stored in `W`, in the order of [`solutions`](@ref). These are the
accepted results of the slice solve or the move to a new slice. A direct univariate
solve has no tracking steps. Return `nothing` if the points do not have a complete
set of results, for example when the input consists of coordinates alone.
"""
results(W::WitnessSet) = W.records
certification(W::WitnessSet) = W.certification
function Base.show(io::IO, W::WitnessSet)
    print(io, W.projective ? "Projective" : "Affine", " witness set of dimension ",
        dim(W), " and degree ", degree(W))
    W.residual && print(io, " (residual part of a mixed intersection)")
    W.coverage === :partial && print(io, " (possibly incomplete)")
end

"""Witness sets, numerical components and the path evidence for each stage."""
struct NumericalIrreducibleDecomposition
    system::System
    sets::Vector{WitnessSet}
    components::Vector{WitnessSet}
    reports::Vector{NamedTuple}
    seed::UInt64
end
"""
    NumericalIrreducibleDecomposition(Ws::AbstractVector{WitnessSet}, seed = nothing)

Collect the witness sets of the irreducible components of one variety, for example the output
of [`decompose`](@ref).
"""
function NumericalIrreducibleDecomposition(Ws::AbstractVector{WitnessSet},
        seed::Union{Integer,Nothing} = nothing)
    isempty(Ws) && throw(ArgumentError("expected at least one witness set"))
    sets = sort(collect(WitnessSet, Ws); by = dim, rev = true)
    NumericalIrreducibleDecomposition(first(sets).system, sets, copy(sets), NamedTuple[],
        UInt64(something(seed, 0)))
end
NumericalIrreducibleDecomposition(D::NumericalIrreducibleDecomposition) = D
"""
    witness_sets(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    witness_sets(D::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Return a dictionary from the dimension to the witness sets of the irreducible components of
that dimension. `dim` or `dims` specify the dimensions that should be considered. With
`only_irreducible = false` include the groups of points without a passed trace test.
See [`witness_supersets`](@ref) for the witness sets before the decomposition.
"""
witness_sets(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true) =
    _components_by_dimension(D, dim, dims; only_irreducible)
witness_sets(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = witness_sets(D; dim = d, kwargs...)
"""
    witness_supersets(D::NumericalIrreducibleDecomposition)

Return the vector of witness sets before the decomposition into irreducible components, at
most one for each dimension and system of equations.
"""
witness_supersets(D::NumericalIrreducibleDecomposition) = D.sets

function _components_by_dimension(D, d, dims; only_irreducible = false)
    isnothing(d) || isnothing(dims) || throw(ArgumentError("use either dim or dims"))
    groups = Dict{Int,Vector{WitnessSet}}()
    for W in components(D)
        only_irreducible && is_irreducible(W) !== true && continue
        k = dim(W)
        !isnothing(d) && k != d && continue
        !isnothing(dims) && !(k in dims) && continue
        push!(get!(Vector{WitnessSet}, groups, k), W)
    end
    groups
end
"""
    degrees(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    degrees(D::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Return a dictionary from the dimension to the degrees of the components of that dimension.
Use `only_irreducible = false` to include groups whose irreducibility is undecided.
"""
function ModelKit.degrees(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    Dict(k => degree.(ws) for (k, ws) in _components_by_dimension(D, dim, dims; only_irreducible))
end
ModelKit.degrees(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = ModelKit.degrees(D; dim = d, kwargs...)
"""
    ncomponents(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    ncomponents(D::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Return the number of components of `D`. `dim` or `dims` specify the dimensions that should be
considered. With `only_irreducible = true` count only components with a passed trace test.
`n_components` is the same function.
"""
ncomponents(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true) =
    sum(length, values(_components_by_dimension(D, dim, dims; only_irreducible)); init = 0)

ncomponents(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = ncomponents(D; dim = d, kwargs...)
"""
    components(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = false)
    components(D::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = false)

Return the components of `D` as a vector of witness sets. `dim` or `dims` specify the
dimensions that should be considered. With `only_irreducible = true` return only components
with a passed trace test.

You can also use `D` as a collection of its components: `for W in D`, `length(D)`,
`isempty(D)` and `collect(D)`. If `D` is not decomposed, for example the result of
[`regenerate`](@ref), these functions use the witness sets before the decomposition.
"""
function components(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = false)
    isnothing(dim) && isnothing(dims) && !only_irreducible && return D.components
    isnothing(dim) || isnothing(dims) || throw(ArgumentError("use either dim or dims"))
    filter(D.components) do W
        k = codim(W.slice)
        (isnothing(dim) || k == dim) && (isnothing(dims) || k in dims) &&
            (!only_irreducible || is_irreducible(W) === true)
    end
end
components(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = components(D; dim = d, kwargs...)

# After a restriction, zero surviving components is a valid result. The
# pre-decomposition sets can still contain rejected points.
_use_supersets(D::NumericalIrreducibleDecomposition) =
    isempty(D.components) && !any(r -> r.stage === :restriction, D.reports)
_parts(D::NumericalIrreducibleDecomposition) =
    _use_supersets(D) ? filter(W -> !isempty(W.points), D.sets) : D.components
Base.length(D::NumericalIrreducibleDecomposition) = length(_parts(D))
Base.isempty(D::NumericalIrreducibleDecomposition) = isempty(_parts(D))
Base.eltype(::Type{NumericalIrreducibleDecomposition}) = WitnessSet
Base.getindex(D::NumericalIrreducibleDecomposition, i) = _parts(D)[i]
Base.firstindex(::NumericalIrreducibleDecomposition) = 1
Base.lastindex(D::NumericalIrreducibleDecomposition) = length(D)
function Base.iterate(D::NumericalIrreducibleDecomposition, (parts, i) = (_parts(D), 1))
    i > length(parts) ? nothing : (parts[i], (parts, i + 1))
end

"""
    dim(D::NumericalIrreducibleDecomposition)

Return the largest dimension of a component of `D`, or `-1` if there is no component.
"""
dim(D::NumericalIrreducibleDecomposition) = maximum(dim, _parts(D); init = -1)
"""
    degree(D::NumericalIrreducibleDecomposition)

Return the degree of the variety: the sum of the degrees of the components of dimension
`dim(D)`. The multiplicities do not count. Use [`degrees`](@ref) for all components.
"""
ModelKit.degree(D::NumericalIrreducibleDecomposition) =
    sum(degree, Iterators.filter(W -> dim(W) == dim(D), _parts(D)); init = 0)
function Base.show(io::IO, D::NumericalIrreducibleDecomposition)
    n = length(D.components)
    if _use_supersets(D)
        print(io, "Numerical decomposition with ", length(D.sets), " witness ",
            _plural("set", length(D.sets)), " (not decomposed)")
    else
        accepted = ncomponents(D)
        print(io, "Numerical irreducible decomposition with ", _count_string(accepted, "component"))
        n == accepted || print(io, " and ", _count_string(n - accepted, "undecided group"))
    end
end

function _geometry_system(F, parameters = nothing)
    sys = _specialize_parameters(F isa Union{Symbolic,AbstractVector} ? _slice_system(F) :
        _extract_modelkit_system(F), parameters)
    nvariables(sys) > 0 || throw(ArgumentError("expected at least one variable"))
    ModelKit.is_polynomial(sys) || throw(ArgumentError("expected polynomial equations"))
    sys
end

# Replacing powers of explicit factors preserves their union of zero sets.
# Keep the original ideal for multiplicity and local calculations.
function _remove_powers(f)
    node = ModelKit._node(f.id)
    node.kind === ModelKit.NK_MUL || return f
    prod(ModelKit._expr_from_id(i) for (i, _) in node.mul_factors)
end

"""
    reduced_support(F)

Remove repeated explicit factors and zero equations. This is a set-theoretic
simplification. An expanded polynomial can still have multiple factors.
"""
function reduced_support(F)
    sys = _geometry_system(F)
    rows = Expression[]
    for f in ModelKit.inline_defs(sys)
        iszero(f) && continue
        g = _remove_powers(f)
        iszero(g) || push!(rows, g)
    end
    # Exact coordinate equations can remove rows whose gradient vanishes
    # on the whole slice (for example x² + y² together with x and y).
    # Iterate to a fixpoint and strip newly exposed powers after each substitution.
    seen_fixed = Set{Int32}()
    while true
        new_fixed = Expression[g for g in rows if
            ModelKit._node(g.id).kind === ModelKit.NK_VAR && !(g.id in seen_fixed)]
        isempty(new_fixed) && break
        for g in new_fixed
            push!(seen_fixed, g.id)
        end
        substitutions = Dict(g => 0 for g in new_fixed)
        for i in eachindex(rows)
            if !(rows[i].id in seen_fixed)
                s = subs(rows[i], substitutions)
                rows[i] = iszero(s) ? s : _remove_powers(s)
            end
        end
        filter!(!iszero, rows)
    end
    # A row divisible by another equation contributes no additional cut.
    # Dropping such products also avoids singular redundant rows in slice moves.
    ids = Set(f.id for f in rows)
    filter!(rows) do f
        node = ModelKit._node(f.id)
        node.kind !== ModelKit.NK_MUL || !any(t -> first(t) in ids, node.mul_factors)
    end
    System(unique(rows), variables(sys))
end

# A slice with constant terms cuts the affine cone.
function _projective_slice_system(F, L::LinearSubspace, projective, seed, target_parameters)
    is_linear(L) || (projective === true ? _affine_slice_error() : (projective = false))
    _projective_system(F, projective, seed, target_parameters)
end
_affine_slice_error() = throw(ArgumentError("the variety is projective. Use a linear subspace " *
    "without constant terms"))

_slice_rows(L, vars) = Expression[sum(L.A[i,j]*vars[j] for j in eachindex(vars)) -
    L.b[i] for i in 1:codim(L)]

function _sliced_system(F, L)
    vars = variables(F)
    length(vars) == ambient_dim(L) || throw(DimensionMismatch("invalid ambient dimension"))
    System([ModelKit.inline_defs(F); _slice_rows(L, vars)], vars, F.parameters;
        variable_groups = F.variable_groups)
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
    ModelKit.is_polynomial(sys) && _estimate_expanded_terms(sys, 20_000) <= 20_000 || return Some(nothing)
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

# Residual check with the scale of each row for many points.
struct _OnSystemChecker
    spec::_RowScaleSpec
    u::Vector{ComplexF64}
end
_OnSystemChecker(spec::_RowScaleSpec) = _OnSystemChecker(spec, Vector{ComplexF64}(undef, size(spec.sys, 1)))
_OnSystemChecker(F::System) = _OnSystemChecker(_row_scale_spec(F))
_OnSystemChecker(support::System, L::LinearSubspace) = _OnSystemChecker(_row_scale_spec(support, L))
_worker_on_system_checker(chk::_OnSystemChecker) = _OnSystemChecker(_RowScaleSpec(chk.spec.sys,
    worker_system(chk.spec.interp), chk.spec.p, chk.spec.terms))

function _on_system(chk::_OnSystemChecker, x; tol = 1e-8)
    all(isfinite, x) || return false
    ModelKit.evaluate!(chk.u, chk.spec.interp, x, chk.spec.p)
    all(iszero, chk.u) && return true
    scales = _row_scales_at(chk.spec, x)
    all(i -> iszero(chk.u[i]) || (isfinite(scales[i]) && abs(chk.u[i]) <= tol * scales[i]), eachindex(chk.u))
end

# Use a scale for each row so that a small coefficient alone cannot pass a test.
function _on_system(F, x; tol = 1e-8, terms = nothing)
    all(isfinite, x) || return false
    vals = F(x)
    for (k, (f, v)) in enumerate(zip(expressions(F), vals))
        iszero(v) && continue
        E, C = isnothing(terms) ? exponents_coefficients(f, variables(F)) : terms[k]
        scale = sum(abs(ComplexF64(C[j])) * prod(max(1.0, abs(x[i]))^E[i,j]
            for i in eachindex(x)) for j in eachindex(C))
        isfinite(scale) && abs(v) <= tol * scale || return false
    end
    true
end

function _in_rational_domain(evaluator, c)
    is_certified(c) || return false
    X = isnothing(c.arb_enclosure) ?
        _cball_to_acb!(AcbRefVector(length(c.enclosure); prec = 192), c.enclosure, Arblib.Mag()) :
        c.arb_enclosure
    all(isfinite, evaluator(X))
end

# The caller has already checked these points against this exact slice.
# Keep the original boxes and reindex them without building another evaluator.
function _witness_subset(original, support, L, points, C, ids, coverage, trace_status = :untested;
        square = nothing, cert_ids = ids, records = nothing)
    cs = [_reindex_certificate(C.certificates[j], k) for (k, j) in enumerate(cert_ids)]
    proof = CertificationResult(cs, collect(1:length(cs)), Tuple{Int,Int}[])
    P = _Point[copy(points[j]) for j in ids]
    selected = isnothing(records) ? nothing : records[ids]
    _witness_with_proof(original, support, L, P, proof, coverage, trace_status, square, selected)
end

function _witness_with_proof(original, support, L, P, C, coverage, trace_status, square, records = nothing)
    if isnothing(square)
        return WitnessSet(original, support, L, P, C, coverage, trace_status, nothing, records)
    end
    WitnessSet(original, support, L, P, nothing, coverage, trace_status,
        (; system = square, certification = C), records)
end

# Preserve every slice equation. Use a fixed projection for distinctness
# checks when the tracking stage did not supply a square system.
function _witness_square(support, L, certify_overdetermined)
    square, projection = _witness_projection(support, L, certify_overdetermined)
    isnothing(projection) || _prepare_witness_square!(square, projection)
    square
end

function _witness_projection(support, L, certify_overdetermined)
    (certify_overdetermined || length(support) <= dim(L)) && return (nothing, nothing)
    R = _squaring_matrix(support, dim(L), Random.Xoshiro(0))
    rows = _combine_square_rows(expressions(support), R)
    square = _sliced_system(System(rows, variables(support)), L)
    # Folding floating coefficients while forming the square can change the
    # exact polynomial. Only compose if the stored equations agree exactly.
    ModelKit.is_polynomial(support) || return (square, nothing)
    exact = ModelKit.exact_system(square)
    Q = ModelKit.exactify_lit.(R)
    projected = _combine_square_rows(expressions(ModelKit.exact_system(support)), Q)
    projected == exact.expressions[1:dim(L)] || return (square, nothing)
    square, (; support, L, R, Q, exact)
end

function _prepare_witness_square!(square, projection)
    (; support, L, Q, exact) = projection
    ModelKit.solver_cache!(square, :evaluator) do
        P = ModelKit._affine_evaluator(exact, support,
            ModelKit.exactify_lit.(L.A), ModelKit.exactify_lit.(L.b), Q)
        G = _with_exact_program(square, P)
        certification_system(G)
        G
    end
end

# Certify on the square system if there is one, and on all equations otherwise.
function _certify_witnesses(spec::_RowScaleSpec, square, points; workers, projection = nothing)
    isnothing(square) && return certify(spec.interp, points, spec.p; workers)
    if !isnothing(projection)
        C = _projected_certificates(spec.interp, spec.p, projection.R, points, workers)
        isnothing(C) || return C
        # Use the original square program for the entire set if any endpoint
        # needs refinement, higher precision or a stronger distinctness test.
        _prepare_witness_square!(square, projection)
    end
    C = certify(_evaluator(square), points; workers)
    # A different evaluation order can widen intervals. Retry the stored
    # equations before rejecting a point or reporting an undecided pair.
    ncertified(C) == length(points) && distinctness_proven(C) && return C
    certify(_quick_evaluator(square), points; workers)
end

function _checked_set(original, support, L, points; coverage = :supplied, trace_status = :untested,
        workers::Int = 1, square = nothing, records = nothing)
    length(variables(support)) == ambient_dim(L) || throw(DimensionMismatch("invalid ambient dimension"))
    length(support) >= dim(L) || throw(ArgumentError("insufficient equations for this slice"))
    P = _Point[_Point(x) for x in points]
    checker = _OnSystemChecker(support, L)
    all(x -> length(x) == ambient_dim(L) && _on_system(checker, x), P) ||
        throw(ArgumentError("invalid point on witness slice"))
    # A later decomposition must check the public points again. Use the
    # current support and slice only if they give the stored square exactly.
    projection = if !isnothing(square)
        _, candidate = _witness_projection(support, L, false)
        !isnothing(candidate) && candidate.exact == ModelKit.exact_system(square) ?
            candidate : nothing
    end
    C = _certify_witnesses(checker.spec, square, P; workers, projection)
    ndistinct_certified(C) == length(P) && distinctness_proven(C) ||
        throw(ArgumentError("could not establish distinct regular witnesses"))
    if !ModelKit.is_polynomial(original)
        evaluator = InterpretedSystem(ModelKit.exact_system(original))
        all(c -> _in_rational_domain(evaluator, c), certificates(C)) ||
            throw(ArgumentError("witness box can contain a pole"))
    end
    _witness_with_proof(original, support, L, P, C, coverage, trace_status, square, records)
end

# A reduced row must divide the corresponding polynomial exactly. A small
# residual is not a test for a removable factor. For a cut, only remove
# factors of the new equation, which already vanish on a retained component.
function _factor_slice(W, ids, workers; h = nothing)
    W.coverage === :numerical && !W.residual && !isempty(ids) || return nothing
    F = W.support
    isempty(F.defs) && ModelKit.is_polynomial(F) || return nothing
    rows, vars = expressions(F), variables(F)
    nodes = [ModelKit._node(f.id) for f in rows]
    factors = unique([i for n in nodes if n.kind === ModelKit.NK_MUL for (i, _) in n.mul_factors])
    isempty(factors) && return nothing
    if !isnothing(h)
        n = ModelKit._node(h.id)
        n.kind === ModelKit.NK_MUL || return nothing
        intersect!(factors, first.(n.mul_factors))
        isempty(factors) && return nothing
    end
    # A square projection alone need not solve every equation. Only use
    # the projection made from these rows, and prove the full equations
    # below by certifying a divisor of every row.
    if !isnothing(W.square)
        A = _squaring_matrix(F, dim(W.slice), Random.Xoshiro(0))
        projected = _combine_square_rows(expressions(ModelKit.exact_system(F)), _to_exact_complex_rat.(A))
        Q = _sliced_system(System(projected, vars), W.slice)
        ModelKit.exact_system(W.square.system) == ModelKit.exact_system(Q) || return nothing
    end
    original = certificates(_witness_certificates(W))[ids]
    all(is_certified, original) || return nothing
    G = System(ModelKit._expr_from_id.(factors), vars)
    I = ModelKit.interpreter(Vector{CDisk}, ModelKit.exact_system(G))
    values = zeros(CDisk, length(factors))
    nonzero = Set(factors)
    for c in original
        ModelKit.execute!(values, I, c.enclosure, nothing)
        for (i, v) in zip(factors, values)
            _box_excludes_zero(v) || delete!(nonzero, i)
        end
    end
    isempty(nonzero) && return nothing
    function remove(f)
        node = ModelKit._node(f.id)
        node.kind === ModelKit.NK_MUL || return f
        keep = [ModelKit._expr_from_id(i)^e for (i,e) in node.mul_factors if i ∉ nonzero]
        isempty(keep) ? Expression(1) : prod(keep)
    end
    R = System(unique(remove.(rows)), vars)
    length(R) == dim(W.slice) && _checked_bezout_product(degrees(R)) == length(ids) ||
        return nothing
    # All labels must persist on the new square slice. A reduced zero
    # must be inside the original uniqueness box, in the same order.
    E, p = _slice_equations(R, W.slice)
    C = certify(E, W.points[ids], p; workers, show_progress = false)
    ndistinct_certified(C) == length(ids) && distinctness_proven(C) || return nothing
    for (j, (a, c)) in enumerate(zip(original, certificates(C)))
        isnothing(a.arb_uniqueness) || return nothing
        inside(c.enclosure, a.uniqueness) && continue
        tight = _refine_certificate_arb!(certify_cache(E), c, p, j, 192, false)
        is_certified(tight) && inside(tight.enclosure, a.uniqueness) &&
            _certificate_relation(tight, c) === :same || return nothing
    end
    R, (isnothing(h) ? nothing : remove(h))
end

# The equations of `W` without the factors that vanish at none of the witness points.
# The variety of `W` stays a component, but other components on these factors disappear.
function _component_system(W::WitnessSet; tol = 1e-8)
    (isempty(W.points) || !ModelKit.is_polynomial(W.system)) && return W.system
    vars = variables(W.system)
    rows = Expression[Expression(f) for f in ModelKit.inline_defs(W.system)]
    short = map(rows) do f
        node = ModelKit._node(f.id)
        node.kind === ModelKit.NK_MUL || return f
        all(((_, e),) -> e > 0, node.mul_factors) || return f
        factors = [ModelKit._expr_from_id(i)^e for (i, e) in node.mul_factors]
        keep = filter(factors) do g
            G = System([g], vars)
            any(x -> _on_system(G, x; tol), W.points)
        end
        isempty(keep) || length(keep) == length(factors) ? f : prod(keep)
    end
    short == rows ? W.system :
        _replace_equations(W.system, unique(W.projective ? short[1:(end - 1)] : short))
end
function _component_witness(W::WitnessSet; workers::Int = 1)
    sys = _component_system(W)
    sys === W.system && return W
    support = reduced_support(sys)
    # An overdetermined system is certified on a square subsystem.
    square = _witness_square(support, W.slice, false)
    _checked_set(sys, support, W.slice, W.points; W.coverage, W.trace_status, workers, square)
end

# Check the given points against the system and the slice.
function witness_set(F, L::LinearSubspace, points::AbstractVector;
    target_parameters = nothing, threading::Bool = true, workers::Int = _default_workers(threading),
    projective::Union{Bool,Symbol} = :auto, seed::Integer = 0)
    sys = _geometry_system(_projective_slice_system(F, L, projective, seed, target_parameters))
    records = points isa AbstractVector{PathResult} ? collect(points) : nothing
    if !isnothing(records)
        all(is_nonsingular, records) || throw(ArgumentError("expected nonsingular path results"))
        points = solution.(records)
    end
    _checked_set(sys, reduced_support(sys), L, [_check_on_chart(sys, x) for x in points]; workers, records)
end
WitnessSet(F, L::LinearSubspace, points::AbstractVector; kwargs...) = witness_set(F, L, points; kwargs...)

Base.@nospecializeinfer @noinline function _geometry_stage(@nospecialize(f),
    @nospecialize(store), name::Symbol, @nospecialize(inputs), @nospecialize(validate);
    revision::Int = 1)
    isnothing(store) && return f()
    c = checkpoint!(_ -> f(), store, name, inputs;
        validate = (result, _) -> validate(result), revision)
    _progress(:checkpoint; stage = name, c.source)
    checkpoint_value(c)
end

# Keep the highest-degree rows and mix the remaining rows into them.
# Preserve any `fixed` trailing rows (e.g. projective patches/cuts) untouched.
# The coefficients of `k` generic combinations of the rows of `support`. The first rows are
# those of the highest degrees. The last `fixed` rows are kept as they are.
function _squaring_matrix(support, k, rng; fixed::Int = 0)
    m = length(support)
    k <= m || throw(ArgumentError("not enough equations for codimension $k"))
    use_fixed = 0 < fixed <= k && fixed < m && m > k
    n_flex, k_flex = use_fixed ? (m - fixed, k - fixed) : (m, k)
    order = sortperm(degrees(support)[1:n_flex]; rev = true)
    R = zeros(ComplexF64, k, m)
    for i in 1:k_flex
        R[i, order[i]] = 1
        for j in (k_flex + 1):n_flex
            R[i, order[j]] = randn(rng, ComplexF64)
        end
    end
    for i in 1:(k - k_flex)
        R[k_flex + i, n_flex + i] = 1
    end
    R
end

function _square_rows(support, k, rng; fixed::Int = 0)
    _combine_square_rows(expressions(support), _squaring_matrix(support, k, rng; fixed))
end
function _combine_square_rows(f, R)
    Expression[sum(isone(R[i, j]) ? f[j] : R[i, j] * f[j] for j in eachindex(f) if !iszero(R[i, j]);
        init = Expression(0)) for i in axes(R, 1)]
end

function _dedup_certified_indices(C::CertificationResult, positions = eachindex(C.classes))
    keep = Int[]
    unresolved = Int[]
    duplicates = Int[]
    used = Set{Int}()
    for (j, index) in enumerate(positions)
        cls = C.classes[index]
        if cls == 0 || any(pair -> index in pair, C.undecided)
            push!(unresolved, j)
        elseif cls in used
            push!(duplicates, j)
        else
            push!(used, cls)
            push!(keep, j)
        end
    end
    keep, unresolved, duplicates
end

# An `:at_infinity` path whose affine confirmation ran out of `confirm_budget`
# is genuinely unconfirmed whenever it could still be a large finite regular
# zero (winding == 1) or its endgame divergence estimate did not converge.
# Converged higher-winding poles at infinity (winding > 1, accurate cycle at
# tiny radius) naturally hit `:max_steps` if chased to t = 0 in affine coordinates.
function _is_unconfirmed_infinity(r)
    r.kind === :at_infinity || return false
    eg = r.endgame
    isnothing(eg) && return false
    eg.confirmation === :unconfirmed_infinity && return true
    eg.confirmation === :max_steps || return false
    eg.winding <= 1 || !isfinite(eg.accuracy) || eg.accuracy >= 1e-2 ||
        !isfinite(eg.radius) || eg.radius > 1e-3
end

Base.@nospecializeinfer function _direct_slice(sys::System, support::System, L::LinearSubspace,
    @nospecialize(rng); start_system::Symbol, seed::Integer, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Integer, batch_size::Int,
    profile::Symbol = :default, tracking::System = support, scaling::Symbol = :auto,
    @nospecialize(endgame = :auto), certify_overdetermined::Bool = false, fixed_rows::Int = 0)
    _direct_slice_impl(sys, support, L, rng, start_system, UInt64(seed), workers, checkpoints,
        checkpoint_revision, Int(max_paths), batch_size, profile, tracking, scaling, endgame,
        certify_overdetermined, fixed_rows)
end

# Direct 1D IDFT + companion-matrix eigensolve + Aberth–Ehrlich polish fast path for
# slicing a single degree-d polynomial hypersurface by a 1D line `x(s) = u0 + s * v`.
# Rigorously certifies all `d` roots on `[f(x); L.A x - L.b]`; falls back to homotopy
# tracking on any degree drop, singularity, multiplicity, or certification failure.
function _try_hypersurface_line_slice(sys::System, support::System, L::LinearSubspace,
        start_system::Symbol, workers::Int, max_paths::Int)
    (length(support) == 1 && dim(L) == 1) || return nothing
    (ModelKit.is_polynomial(sys) && ModelKit.is_polynomial(support)) || return nothing
    vars = variables(support)
    deg = degree(first(expressions(support)), vars)
    (1 <= deg <= 256 && deg <= max_paths) || return nothing

    n = length(vars)
    M = deg + 1
    u0 = ComplexF64.(L.u0)
    v = ComplexF64[ComplexF64(L.Y[i, 1]) for i = 1:n]
    f_int = _evaluator(support)
    x_buf = Vector{ComplexF64}(undef, n)
    y_buf = Vector{ComplexF64}(undef, 1)

    # Evaluate p(s) = f(u0 + s * v) at M roots of unity s_j = exp(2πi j / M).
    vals = Vector{ComplexF64}(undef, M)
    ω = Vector{ComplexF64}(undef, M)
    invM = 1.0 / M
    @inbounds for j = 0:(M - 1)
        θ = 2.0 * j * invM
        sj, cj = sincospi(θ)
        s = ComplexF64(cj, sj)
        ω[j + 1] = ComplexF64(cj, -sj)
        for i = 1:n
            x_buf[i] = u0[i] + s * v[i]
        end
        ModelKit.evaluate!(y_buf, f_int, x_buf, nothing)
        yv = y_buf[1]
        isfinite(yv) || return nothing
        vals[j + 1] = yv
    end

    # Exact IDFT coefficient recovery: c[k+1] = (1/M) ∑_{j=0}^{M-1} vals[j+1] * ω[(j*k) % M + 1].
    c = Vector{ComplexF64}(undef, M)
    max_c = 0.0
    @inbounds for k = 0:deg
        acc = zero(ComplexF64)
        idx = 0
        for j = 0:(M - 1)
            acc += vals[j + 1] * ω[idx + 1]
            idx += k
            idx >= M && (idx -= M)
        end
        ck = acc * invM
        isfinite(ck) || return nothing
        c[k + 1] = ck
        ac = abs(ck)
        ac > max_c && (max_c = ac)
    end
    c_lead = c[M]
    (max_c > 0.0 && abs(c_lead) > 1e-12 * max_c) || return nothing

    # Verify reconstructed univariate polynomial at 1 independent off-circle probe.
    s_chk = ComplexF64(0.37, 0.71)
    @inbounds for i = 1:n
        x_buf[i] = u0[i] + s_chk * v[i]
    end
    ModelKit.evaluate!(y_buf, f_int, x_buf, nothing)
    p_chk = c[M]
    @inbounds for k = deg:-1:1
        p_chk = p_chk * s_chk + c[k]
    end
    (isfinite(y_buf[1]) && abs(p_chk - y_buf[1]) <= 1e-8 * max(1.0, abs(y_buf[1]))) || return nothing

    # Solve monic polynomial via geometrically scaled companion eigensolve + Aberth–Ehrlich polish.
    roots = if deg == 1
        ComplexF64[-c[1] / c[2]]
    else
        a0 = abs(c[1]) / abs(c_lead)
        ρ = a0 > 0.0 ? clamp(a0^(1.0 / deg), 1e-6, 1e6) : 1.0
        C_mat = zeros(ComplexF64, deg, deg)
        @inbounds for i = 1:(deg - 1)
            C_mat[i + 1, i] = one(ComplexF64)
        end
        inv_lead_ρd = inv(c_lead * ρ^deg)
        ρk = 1.0
        @inbounds for k = 1:deg
            C_mat[k, deg] = -(c[k] * ρk) * inv_lead_ρd
            ρk *= ρ
        end
        λ = try
            LinearAlgebra.eigvals!(C_mat)
        catch
            return nothing
        end
        rs = ComplexF64[ρ * z for z in λ]
        # Up to 8 Aberth–Ehrlich sweeps for machine-precision separation on simple roots.
        for _ = 1:8
            max_rel = 0.0
            @inbounds for i = 1:deg
                zi = rs[i]
                pv = c[M]
                dp = zero(ComplexF64)
                for k = deg:-1:1
                    dp = dp * zi + pv
                    pv = pv * zi + c[k]
                end
                abs(pv) == 0.0 && continue
                abs(dp) > 0.0 || return nothing
                newton = pv / dp
                s_rep = zero(ComplexF64)
                for j = 1:deg
                    j == i && continue
                    diff = zi - rs[j]
                    abs(diff) > 0.0 || return nothing
                    s_rep += inv(diff)
                end
                denom = one(ComplexF64) - newton * s_rep
                abs(denom) > 0.0 || return nothing
                step = newton / denom
                rs[i] = zi - step
                rel = abs(step) / max(1.0, abs(zi))
                rel > max_rel && (max_rel = rel)
            end
            max_rel <= 1e-14 && break
        end
        rs
    end

    all(isfinite, roots) || return nothing
    @inbounds for i = 1:(deg - 1), j = (i + 1):deg
        sep = abs(roots[i] - roots[j])
        sep > 1e-7 * max(1.0, abs(roots[i]), abs(roots[j])) || return nothing
    end

    P = _Point[u0 .+ r .* v for r in roots]
    full = _sliced_system(support, L)
    chk = _OnSystemChecker(support, L)
    all(p -> _on_system(chk, p), P) || return nothing

    certs = _certify_witnesses(chk.spec, nothing, P; workers)
    (ndistinct_certified(certs) == deg && distinctness_proven(certs)) || return nothing

    P_cert = _Point[copy(cert.solution) for cert in certificates(certs)]
    records = PathResult[
        PathResult(i, :success, copy(P_cert[i]), 0, TrackerResult[], :skipped, :regular, 1, 0, nothing)
        for i = 1:deg
    ]
    R = Result(records, Vector{Int}[], Int[], deg, Int[], Dict{Symbol,Float64}(),
        certs, nothing, SingularCluster[], :none, :all)
    coverage = start_system === :total_degree ? :degree_bound : :numerical
    keep = collect(1:deg)
    W = _witness_subset(sys, support, L, P_cert, certs, keep, coverage;
        records)
    report = (; stage = :slice, dimension = codim(L), square = full, slice = L,
        paths = deg, statuses = fill(:regular, deg), result = R, coverage)
    W, report
end

Base.@nospecializeinfer @noinline function _direct_slice_impl(sys::System, support::System,
    L::LinearSubspace, @nospecialize(rng), start_system::Symbol, seed::UInt64, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
    profile::Symbol, tracking::System, scaling::Symbol, @nospecialize(endgame),
    certify_overdetermined::Bool, fixed_rows::Int)
    d, k = codim(L), dim(L)
    if tracking === support && length(support) == 1 && k == 1 &&
            isnothing(checkpoints) && endgame === :auto && profile === :default
        fast = _try_hypersurface_line_slice(sys, support, L, start_system, workers, max_paths)
        isnothing(fast) || return fast
    end
    vars = variables(support)
    eff_fixed = tracking === support ? fixed_rows : 0
    target = _square_rows(tracking, k, rng; fixed = eff_fixed)
    square = System([target; _slice_rows(L, vars)], vars)
    count = paths_to_track(square; start_system, projective = false, tearing = :none, workers)
    count <= max_paths || throw(ArgumentError("slice needs $count paths, limit is $max_paths"))
    _progress(:paths; stage = :square_slice, dimension = d, total = count)
    spec = nothing
    if !isnothing(checkpoints)
        spec = (_checkpoint_hash(square), start_system, seed, count)
        endgame === :auto || (spec = (spec, endgame))
        profile === :default || (spec = (spec, profile, scaling, endgame))
    end
    R = _geometry_stage(checkpoints, :generic_slice, spec,
        r -> length(r.records) == count && Base.count(is_nonsingular, r.records) == length(certificates(r.certification));
        revision = checkpoint_revision) do
        solve(square; start_system, seed, workers, profile, scaling, endgame, projective = false,
            targets = :all, certify = :full, tearing = :none,
            checkpoints, batch_size, checkpoint_revision)
    end
    full = _sliced_system(support, L)
    original = _evaluator(full)
    chk_full = _OnSystemChecker(support, L)
    statuses = [r.kind === :none ? r.status : r.kind for r in R.records]
    for (i, r) in enumerate(R.records)
        _is_unconfirmed_infinity(r) && (statuses[i] = :unconfirmed_infinity)
    end
    for c in R.clusters
        c.consistent || (statuses[c.members] .= :inconsistent_cycle)
    end
    P = _Point[]
    ids = Int[]
    positions = Int[]
    undecided_idx = Int[]
    pos = 0
    for (i, r) in enumerate(R.records)
        is_nonsingular(r) || continue
        pos += 1
        cert = certificates(R.certification)[pos]
        if !is_certified(cert) || i in R.unsure || r.reverse in (:failed, :mismatch)
            statuses[i] = :unresolved
            continue
        end
        check = excess_solution_check(original, r.x; cert)
        if check === :excess
            statuses[i] = :excess
        elseif !_on_system(chk_full, r.x)
            statuses[i] = :unresolved
        else
            push!(P, r.x)
            push!(ids, i)
            push!(positions, pos)
            if check === :undecided
                statuses[i] = :rechecked
                push!(undecided_idx, length(P))
            else
                statuses[i] = :regular
            end
        end
    end
    # The square solve already established regularity and distinctness.
    # Its certificate is never a common-zero proof for the extra rows.
    # Confirm undecided overdetermined roots via DD QR polish + second squaring invariance.
    projected = length(support) > k && !certify_overdetermined
    overdet_confirmation = nothing
    if projected && !isempty(undecided_idx)
        od_conf = _confirm_overdetermined_roots(support, L, P[undecided_idx];
            seed = UInt64(seed), workers, fixed_rows = eff_fixed)
        overdet_confirmation = (; indices = ids[undecided_idx], od_conf.verdicts,
            od_conf.residuals, od_conf.steps)
        excess_p = Set{Int}()
        for (ku, p_idx) in enumerate(undecided_idx)
            if od_conf.verdicts[ku] === :excess_dd
                statuses[ids[p_idx]] = :excess
                push!(excess_p, p_idx)
            end
        end
        if !isempty(excess_p)
            keep_p = [j for j in eachindex(P) if !(j in excess_p)]
            P = P[keep_p]
            ids = ids[keep_p]
            positions = positions[keep_p]
        end
    end
    certs = projected ? R.certification : certify(original, P; workers)
    keep, unresolved_idx, dup_idx = _dedup_certified_indices(certs,
        projected ? positions : eachindex(ids))
    for j in unresolved_idx; statuses[ids[j]] = :unresolved; end
    for j in dup_idx; statuses[ids[j]] = :duplicate; end
    uncertain = !all(_resolved_path, statuses)
    coverage = uncertain ? :partial : tracking === support && k == length(support) && length(keep) == count &&
        start_system === :total_degree ? :degree_bound : :numerical
    W = _witness_subset(sys, support, L, P, certs, keep, coverage;
        square = projected ? square : nothing, cert_ids = projected ? positions[keep] : keep,
        records = view(R.records, ids))
    report = isnothing(overdet_confirmation) ?
        (; stage = :slice, dimension = d, square, slice = L, paths = count,
            statuses, result = R, coverage) :
        (; stage = :slice, dimension = d, square, slice = L, paths = count,
            statuses, result = R, coverage, overdet_confirmation)
    W, report
end

# Require proof that a replacement contains every accepted root on the
# same slice. A higher count by itself does not establish this.
function _retains_witnesses(W, replacement; workers = 1)
    degree(replacement) >= degree(W) || return false
    isempty(W.points) && return true
    C = certify(_witness_equations(W), [W.points; replacement.points]; workers)
    distinctness_proven(C) && all(!iszero, C.classes) &&
        issubset(C.classes[1:degree(W)], C.classes[degree(W)+1:end])
end

# If every row has a common explicit factor h, the zero set is the union
# of V(h) and the zero set of the cofactors. V(h) contributes only in
# codimension one. Use the smaller system to retry deeper slices, keeping
# the unmodified system for validation and subsequent transport.
function _cofactor_system(support)
    nodes = [ModelKit._node(f.id) for f in expressions(support)]
    all(n -> n.kind === ModelKit.NK_MUL, nodes) || return nothing
    common = reduce(intersect, (first.(n.mul_factors) for n in nodes))
    isempty(common) && return nothing
    rows = Expression[]
    for node in nodes
        factors = [ModelKit._expr_from_id(i)^e for (i,e) in node.mul_factors if i ∉ common]
        isempty(factors) && return nothing
        push!(rows, prod(factors))
    end
    System(rows, variables(support))
end

function _slice_retry_plan(statuses, has_cofactors::Bool, endgame_options)
    # The same slice can contain both uncertain regular endpoints and
    # incomplete cycles. Apply both corrections in a single replay.
    uncertain = (:unresolved in statuses) || (:unconfirmed_infinity in statuses)
    cycles = :inconsistent_cycle in statuses
    scaling = uncertain ? :none : :auto
    endgame = cycles && endgame_options === :auto ?
        EndgameOptions(:all, :thorough; method = :cauchy) : endgame_options
    action = has_cofactors ? :cofactor_solve :
        cycles && uncertain ? :unscaled_cauchy : cycles ? :cauchy_endgame :
        uncertain ? :unscaled_solve : :thorough_solve
    action, scaling, endgame
end

Base.@nospecializeinfer @noinline function _slice_with_retry_impl(sys::System, support::System,
    L::LinearSubspace, seed::UInt64, retry::Bool, start_system::Symbol, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
    certify_overdetermined::Bool, @nospecialize(endgame_options), fixed_rows::Int)
    W, first = _direct_slice_impl(sys, support, L, Random.Xoshiro(seed), start_system, seed,
        workers, checkpoints, checkpoint_revision, max_paths, batch_size, :default, support,
        :auto, endgame_options, certify_overdetermined, fixed_rows)
    # Singular solutions can belong to a higher-dimensional component.
    # An expected nonregular endgame alone must not trigger a costly replay.
    unresolved(r) = count(s -> s in (:failed, :unresolved, :duplicate, :inconsistent_cycle,
        :unconfirmed_infinity), r.statuses)
    retry && unresolved(first) > 0 || return W, first
    cofactors = dim(L) > 1 && :failed in first.statuses ? _cofactor_system(support) : nothing
    action, scaling, endgame = _slice_retry_plan(first.statuses, !isnothing(cofactors), endgame_options)
    _progress(:retry; action)
    retry_seed = xor(seed, 0x9ca5e4173d3cc99b)
    V, second = _direct_slice_impl(sys, support, L, Random.Xoshiro(seed), start_system, retry_seed,
        workers, checkpoints, checkpoint_revision, max_paths, batch_size, :thorough,
        something(cofactors, support), scaling, endgame, certify_overdetermined, fixed_rows)
    accepted = unresolved(second) < unresolved(first) &&
        _retains_witnesses(W, V; workers) &&
        _retains_clusters(W, first, second)
    best_W = accepted ? V : W
    best_r = accepted ? second : first
    # If an overdetermined slice still has unresolved paths on the same squaring
    # matrix, try a fresh squaring matrix on the SAME slice L (so witnesses stay comparable).
    if length(support) > dim(L) && unresolved(best_r) > 0 && isnothing(cofactors)
        sq_seed = xor(seed, 0x4f1bbcdcbfa54001)
        _progress(:retry; action = :fresh_squaring)
        V3, third = _direct_slice_impl(sys, support, L, Random.Xoshiro(sq_seed), start_system, sq_seed,
            workers, checkpoints, checkpoint_revision, max_paths, batch_size, :thorough,
            support, :none, endgame, certify_overdetermined, fixed_rows)
        accepted3 = unresolved(third) < unresolved(best_r) &&
            _retains_witnesses(best_W, V3; workers) &&
            _retains_clusters(best_W, best_r, third)
        if accepted3
            best_W, best_r = V3, third
        end
        attempts = (; first, second, third, retry_seed, squaring_seed = sq_seed,
            action = accepted3 && !accepted ? :fresh_squaring : action,
            scaling, endgame, accepted = accepted || accepted3, third_accepted = accepted3)
        report = merge(best_r, (; retry = attempts))
        return best_W, report
    end
    attempts = (; first, second, retry_seed, action, scaling, endgame, accepted)
    report = merge(best_r, (; retry = attempts))
    best_W, report
end

Base.@nospecializeinfer function _slice_with_retry(sys::System, support::System, L::LinearSubspace,
    seed::Integer, retry::Bool; start_system::Symbol = :total_degree, workers::Int = 1,
    @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
    max_paths::Integer = typemax(Int), batch_size::Int = 64,
    certify_overdetermined::Bool = false, @nospecialize(endgame_options = :auto),
    fixed_rows::Int = 0)
    _slice_with_retry_impl(sys, support, L, UInt64(seed), retry, start_system, workers, checkpoints,
        checkpoint_revision, Int(max_paths), batch_size, certify_overdetermined,
        endgame_options, fixed_rows)
end

_normalize_dimensions(@nospecialize(dimensions)) =
    isnothing(dimensions) ? nothing : Int[Int(d) for d in dimensions]

"""
    witness_superset(F; seed=0, start_system=:total_degree, ...)

Slice each dimension independently. Retain all path outcomes in `reports`.
The regular candidates still need a decomposition. A failed or singular path
can leave a dimension unresolved, even if its list of regular points is empty.

With `slice = L` only the linear subspace `L` is used, and the dimension is `codim(L)`.
For homogeneous equations the dimensions are projective, see [`nid`](@ref).
The equations can be rational. Points at which a denominator can vanish are removed.
"""
Base.@nospecializeinfer function witness_superset(@nospecialize(F);
    @nospecialize(progress = nothing), @nospecialize(target_parameters = nothing),
    seed::Integer = 0, start_system::Symbol = :total_degree,
    threading::Bool = true, workers::Int = _default_workers(threading),
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
    @nospecialize(dimensions = nothing), batch_size::Int = 64, retry::Bool = true,
    certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
    @nospecialize(endgame_options = :auto), fixed_rows::Int = 0,
    slice::Union{Nothing,LinearSubspace} = nothing, @nospecialize(show_progress = nothing),
    @nospecialize(projective::Union{Bool,Symbol} = :auto), kwargs...)
    _no_more_keywords(:witness_set, witness_superset, kwargs)
    progress = _progress_option(progress, show_progress)
    F = isnothing(slice) ? _projective_system(F, projective, seed, target_parameters) :
        _projective_slice_system(F, slice, projective, seed, target_parameters)
    max_codim, fixed_rows = _chart_options(F, max_codim, fixed_rows)
    _witness_superset_entry(F, progress, nothing, UInt64(seed), start_system, workers,
        checkpoints, checkpoint_revision, Int(max_paths), _normalize_dimensions(dimensions),
        batch_size, retry, certify_overdetermined, Int(max_codim), endgame_options, fixed_rows, slice)
end

Base.@nospecializeinfer @noinline function _witness_superset_entry(@nospecialize(F),
    @nospecialize(progress), @nospecialize(target_parameters), seed::UInt64,
    start_system::Symbol, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
    max_paths::Int, @nospecialize(dimensions::Union{Nothing,Vector{Int}}), batch_size::Int,
    retry::Bool, certify_overdetermined::Bool, max_codim::Int,
    @nospecialize(endgame_options), fixed_rows::Int, slice::Union{Nothing,LinearSubspace})
    original = _specialize_parameters(_extract_modelkit_system(F), target_parameters)
    sys = _numerator_system(original)
    rational = sys !== original
    # The exclusion of poles needs boxes for all equations.
    cert_od = certify_overdetermined || rational
    with_single_blas_thread() do
        _with_progress(progress, :slices, F, seed) do
            D = if isnothing(slice)
                _witness_superset_impl(sys, nothing, seed, start_system, workers, checkpoints,
                    checkpoint_revision, max_paths, dimensions, batch_size, retry,
                    cert_od, max_codim, endgame_options, fixed_rows)
            else
                isnothing(dimensions) || throw(ArgumentError("specify dimensions or slice"))
                _witness_superset_on_slice(sys, slice, seed, start_system, workers, checkpoints,
                    checkpoint_revision, max_paths, batch_size, retry, cert_od,
                    endgame_options, fixed_rows)
            end
            rational ? _restrict_rational_domain(D, original) : D
        end
    end
end

Base.@nospecializeinfer function _witness_superset(@nospecialize(F);
    @nospecialize(target_parameters = nothing), seed::Integer = 0,
    start_system::Symbol = :total_degree, workers::Int = 1,
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
    @nospecialize(dimensions = nothing), batch_size::Int = 64, retry::Bool = true,
    certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
    @nospecialize(endgame_options = :auto), fixed_rows::Int = 0)
    _witness_superset_impl(F, target_parameters, UInt64(seed), start_system, workers, checkpoints,
        checkpoint_revision, Int(max_paths), _normalize_dimensions(dimensions), batch_size,
        retry, certify_overdetermined, Int(max_codim), endgame_options, fixed_rows)
end

Base.@nospecializeinfer @noinline function _witness_superset_impl(@nospecialize(F),
    @nospecialize(target_parameters), seed::UInt64, start_system::Symbol, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int,
    @nospecialize(dimensions::Union{Nothing,Vector{Int}}), batch_size::Int, retry::Bool,
    certify_overdetermined::Bool, max_codim::Int, @nospecialize(endgame_options),
    fixed_rows::Int)
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    sys = _geometry_system(F, target_parameters)
    support = reduced_support(sys)
    eff_fixed = (fixed_rows == 1 || length(support) == length(sys)) ? fixed_rows : 0
    m, n = size(support)
    sets = WitnessSet[]
    reports = NamedTuple[]
    rng = Random.Xoshiro(seed)
    if any(f -> iszero(degree(f, variables(support))), expressions(support))
        push!(reports, (; stage = :inconsistent_constant, dimension = -1))
    elseif m == 0
        L = rand_subspace(n; dim = 0, rng)
        if isnothing(dimensions) || n in dimensions
            push!(sets, _checked_set(sys, support, L, [L.u0]; coverage = :degree_bound))
        end
    else
        step = 0
        levels = 1:min(m, n, max_codim)
        total = count(k -> isnothing(dimensions) || n-k in dimensions, levels)
        for k in levels
            L = rand_subspace(n; dim = k, rng)
            local_seed = rand(rng, UInt64)
            isnothing(dimensions) || n-k in dimensions || continue
            step += 1
            _progress(:layer; stage = :slice, step, total, dimension = n-k)
            _slice_layer!(sets, reports, sys, support, L, local_seed, retry,
                start_system, workers, checkpoints, checkpoint_revision, max_paths, batch_size,
                certify_overdetermined, endgame_options, eff_fixed)
        end
    end
    NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, seed)
end

# Solve on one slice and append the witness sets and the report.
function _slice_layer!(sets, reports, sys, support, L, seed::UInt64, retry::Bool, start_system,
        workers, @nospecialize(checkpoints), checkpoint_revision, max_paths, batch_size,
        certify_overdetermined, @nospecialize(endgame_options), fixed_rows)
    W, report = _slice_with_retry_impl(sys, support, L, seed, retry,
        start_system, workers, checkpoints, checkpoint_revision, max_paths, batch_size,
        certify_overdetermined, endgame_options, fixed_rows)
    layer, report = if retry && (!isempty(report.result.clusters) ||
            (!isempty(sets) && !isempty(report.result.unsure)))
        _progress(:singular; dimension = codim(L), count = length(report.result.clusters))
        _resolve_slice_impl(W, report, sets, seed, workers, checkpoints, checkpoint_revision)
    else
        (isempty(W.points) ? WitnessSet[] : [W]), report
    end
    _progress(:witnesses; dimension = codim(L), count = sum(degree, layer; init = 0),
        report.coverage, remaining = nothing)
    push!(reports, report)
    append!(sets, layer)
end

function _witness_superset_on_slice(F, L::LinearSubspace, seed::UInt64, start_system, workers,
        @nospecialize(checkpoints), checkpoint_revision, max_paths, batch_size, retry,
        certify_overdetermined, @nospecialize(endgame_options), fixed_rows)
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    sys = _geometry_system(F)
    support = reduced_support(sys)
    nvariables(sys) == ambient_dim(L) || throw(DimensionMismatch("invalid ambient dimension"))
    length(support) >= dim(L) || throw(ArgumentError("insufficient equations for this slice"))
    sets, reports = WitnessSet[], NamedTuple[]
    if dim(L) == 0
        # The slice is a point.
        _on_system(support, L.u0) &&
            push!(sets, _checked_set(sys, support, L, [L.u0]; workers))
    else
        fixed = (fixed_rows == 1 || length(support) == length(sys)) ? fixed_rows : 0
        _progress(:layer; stage = :slice, step = 1, total = 1, dimension = codim(L))
        _slice_layer!(sets, reports, sys, support, L, seed, retry, start_system, workers,
            checkpoints, checkpoint_revision, max_paths, batch_size, certify_overdetermined,
            endgame_options, fixed)
    end
    NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, seed)
end

# Share the optimized Jacobian program. Each call needs its own writable tape.
function _geometry_jacobian(F::System, x::Vector{ComplexF64})
    program = ModelKit.solver_cache!(F, :geometry_jacobian) do
        ModelKit.jacobian_interpreter(ComplexF64, F)
    end
    U = Matrix{ComplexF64}(undef, size(F))
    ModelKit.execute!(nothing, U, ModelKit.interpreter(ComplexF64, program), x, nothing)
    U
end

# The corank of the Jacobian matrix at a random point. All components have at least this dimension.
function _generic_corank(F::System, seed)
    n = nvariables(F)
    U = _geometry_jacobian(F, randn(Random.Xoshiro(seed), ComplexF64, n))
    foreach(row -> iszero(row) || LinearAlgebra.normalize!(row), eachrow(U))
    n - LinearAlgebra.rank(U; rtol = 1e-10)
end

"""
    witness_set(F; dim, codim, seed = 0, options...)

Compute a [`WitnessSet`](@ref) of dimension `dim` on a random slice. The equations can be
polynomial or rational. Without `dim` and `codim` the dimension is the corank of the Jacobian
matrix of `F` at a random point. Every component of `F = 0` has at least this dimension.

If the equations are homogeneous, the witness set describes a variety in projective space, and
`dim`, `codim` are projective. Use `projective = false` for the affine cone.

    witness_set(F, L::LinearSubspace; options...)

Use the slice `L`. The dimension is `codim(L)`. If `L` is not generic, points can be missing.
For homogeneous equations the variety is projective if `L` has no constant terms (`is_linear(L)`).

    witness_set(W::WitnessSet, L::LinearSubspace; options...)

Move `W` to the slice `L`. A special affine slice can have fewer finite
intersections than a generic slice. If some paths go to infinity and all
other paths give distinct regular points, return those points with
`coverage == :partial`. The degree of this set counts only the retained points.
Use [`move_slice`](@ref) to require one regular point for every start.

    witness_set(F, L::LinearSubspace, points)

Check given points on the slice `L`. They must be regular solutions of `F = 0`.
Pass coordinates or a vector of nonsingular [`PathResult`](@ref)s. For projective points
the stored results can use a different representative from the one on the chart.

The options are those of [`witness_superset`](@ref).

# Example
```julia-repl
julia> @var x y;

julia> F = System([x^2 + y^2 - 5], [x, y]);

julia> dim(witness_set(F)), degree(witness_set(F))
(1, 2)

julia> W = witness_set(F, LinearSubspace([1 1], [-1]));

julia> sort(real.(solutions(W))) ≈ [[-2, 1], [1, -2]]
true
```
"""
function witness_set(F; dim::Union{Nothing,Integer} = nothing,
        codim::Union{Nothing,Integer} = nothing, target_parameters = nothing,
        seed::Integer = 0, projective::Union{Bool,Symbol} = :auto, kwargs...)
    isnothing(dim) || isnothing(codim) || throw(ArgumentError("specify dim or codim"))
    sys = _projective_system(F, projective, seed, target_parameters)
    original, k = _original_system(sys), Int(_is_charted(sys))
    d = (!isnothing(dim) ? Int(dim) :
        !isnothing(codim) ? nvariables(sys) - k - Int(codim) : _generic_corank(original, seed) - k)
    d >= 0 || throw(ArgumentError("the variety is empty: the dimension is negative"))
    _only_witness_set(witness_superset(sys; dimensions = (d,), seed, projective = false, kwargs...), d)
end
witness_set(F, L::LinearSubspace; kwargs...) =
    _only_witness_set(witness_superset(_slice_system(F); slice = L, kwargs...), codim(L))
function witness_set(W::WitnessSet, L::LinearSubspace; compile = nothing, kwargs...)
    isnothing(compile) || _legacy_compile(compile, :witness_set)
    _move_slice(W, L, false; kwargs...)
end

function _only_witness_set(D::NumericalIrreducibleDecomposition, d::Int)
    isempty(D.sets) && throw(ArgumentError("no regular witnesses found at dimension $d" *
        (_is_charted(D.system) ? ". The equations are homogeneous and the dimension is projective. " *
            "Use `projective = false` for the affine cone" : "")))
    length(D.sets) == 1 || throw(ArgumentError(
        "dimension $d has multiple tracking systems. Use witness_superset with the same arguments"))
    only(D.sets)
end

export n_components, system, linear_subspace, is_irreducible, trace_test, sample_points

"""Alias for `ncomponents`."""
const n_components = ncomponents
seed(D::NumericalIrreducibleDecomposition) = D.seed
"""
    system(W)

Return the system of a witness set, a pseudo-witness set or a decomposition. For a projective
variety these are the homogeneous equations without the affine chart.
"""
system(W::Union{WitnessSet,NumericalIrreducibleDecomposition}) = _original_system(W.system)
"""
    linear_subspace(W)

Return the linear subspace of the witness set `W`. For a pseudo-witness set this is the
image slice.
"""
function linear_subspace(W::WitnessSet)
    L = W.slice
    # On the chart cᵀx = 1 the equations Ax = b and (A - bcᵀ)x = 0 are the same.
    !W.projective || is_linear(L) ? L :
        LinearSubspace(L.A - L.b * transpose(_chart(W.system).coefficients))
end

"""Return true for a numerical trace pass or a single isolated point, and :undecided otherwise."""
function is_irreducible(W::WitnessSet)
    W.trace_status in (:heuristic_complete, :trace_union) && return true
    W.trace_status === :not_applicable && degree(W) == 1 && return true
    :undecided
end

# Keep one BLAS guard across repeated solves. Preserve the existing BLAS
# scope for progress callbacks and checkpoint operations.
function _with_slice_blas(f, checkpoints = nothing)
    isnothing(_observer()) && isnothing(checkpoints) || return f()
    with_single_blas_thread(f)
end

# The slice family through the slice of `W`, its square system, parameters and points.
function _slice_data(W::WitnessSet, rng)
    c, n = codim(W.slice), ambient_dim(W.slice)
    family = _LinearSlices(n, c, W.slice)
    (; family, F = _build_slice_system(W.support, c, rng), p0 = _subspace_to_params(W.slice),
        points = W.points)
end

"""
    trace_test(W, points = all points of W; seed = 0, threading = true, polish = false)

Measure the numerical trace error on two parallel translations of the slice. For a
pseudo-witness set the image slice is translated and the image points are summed.
"""
function trace_test(W, points = nothing; seed = 0,
        threading::Bool = true, workers::Int = _default_workers(threading), polish = false,
        show_progress::Bool = false) # short enough for no display
    dim(W) == 0 && throw(ArgumentError("expected a positive-dimensional witness"))
    rng = Random.Xoshiro(seed)
    S = _slice_data(W, rng)
    _with_slice_blas() do
        _parallel_trace_error(S.F, something(points, S.points), S.p0, _slice_trace_indices(S.family), rng;
            workers, polish, trace_point = x -> _slice_trace_point(S.family, x))
    end
end

"""
    sample_points(W, N; seed = 0, threading = true)

Return `N` points on the variety of the witness set `W`. For a pseudo-witness set these
are points on the image. The slice is moved to random parallel slices.
"""
function sample_points(W, N::Integer; seed::Integer = 0,
        threading::Bool = true, workers::Int = _default_workers(threading),
        show_progress::Bool = false) # short enough for no display
    N >= 0 || throw(ArgumentError("N must be nonnegative"))
    degree(W) > 0 || throw(ArgumentError("the witness set has no points"))
    rng = Random.Xoshiro(UInt64(seed))
    W isa WitnessSet && N <= degree(W) && return first(W.points, N)
    S = _slice_data(W, rng)
    out = [_slice_trace_point(S.family, x) for x in first(S.points, N)]
    length(out) == N && return out
    dim(W) == 0 && throw(ArgumentError("the variety has only $(length(out)) points"))
    _with_slice_blas() do
        scale = max(1.0, maximum(LinearAlgebra.norm, out))
        for _ in 1:(10 * cld(N, degree(W)) + 10)
            p = copy(S.p0)
            for i in _slice_trace_indices(S.family)
                p[i] += scale * randn(rng, ComplexF64)
            end
            for r in _trace_translate(S.F, S.points, S.p0, p, workers, :default)
                is_nonsingular(r) && push!(out, _slice_trace_point(S.family, r.x))
                length(out) == N && return out
            end
        end
        throw(ArgumentError("failed to sample $N points: only $(length(out)) tracks succeeded"))
    end
end
