export WitnessSet, NumericalIrreducibleDecomposition, witness_set, witness_superset,
    numerical_irreducible_decomposition, nid, witness_sets, witness_supersets, components, ncomponents,
    move_slice, sample, membership, decompose, reduced_support

const _Point = Vector{ComplexF64}

_require_affine(W, name) = HCCore.is_charted(W.system) && throw(
    ArgumentError(
        "$name needs an affine variety. Use `projective = false` for the affine cone"
    )
)

"""
    WitnessSet

Store solutions of the polynomial system `F(x) = L(x) = 0` into a witness set. Here, `L` is an (affine)
linear subspace. The system, the linear subspace and the solutions are returned by [`system`](@ref),
[`linear_subspace`](@ref) and [`solutions`](@ref).

If `F` is a *homogeneous* polynomial system, then `W` describes a variety in projective space and `W.projective` is `true`.
In this case, `dim(W)` is the projective dimension, and the solutions are points on a random affine chart.

## Fields

* `support`: The system that is used for path tracking.
* `coverage`: How the witness set was obtained. It is `:partial`, if some of the points could be missing.
* `square`: If only a square subsystem of `F(x) = L(x) = 0` was certified, this contains the square system and its
  certificates, and `certification(W)` is `nothing`.
* `residual`: This is `true`, if `W` comes from an intersection that also has components of larger dimension. See [`intersect`](@ref Base.intersect(::WitnessSet, ::ModelKit.Symbolic)).
"""
struct WitnessSet
    system::System
    support::System
    slice::LinearSubspace
    points::Vector{_Point}
    certification::Union{Nothing, CertificationResult}
    coverage::Symbol
    trace_status::Symbol
    square::Union{Nothing, @NamedTuple{system::System, certification::CertificationResult}}
    projective::Bool
    records::Union{Nothing, Vector{PathResult}}
    # A lower dimensional part of a mixed intersection. A further hypersurface
    # cut must keep the larger components of the parent system in the equations.
    residual::Bool
    function WitnessSet(
            system, support, slice, points, certification, coverage, trace_status,
            square, records = nothing, residual = false
        )
        isnothing(records) || length(records) == length(points) ||
            throw(DimensionMismatch("expected one result per witness point"))
        return new(
            system, support, slice, points, certification, coverage, trace_status, square,
            HCCore.is_charted(system), records, residual
        )
    end
end
WitnessSet(sys, support, L, points, C::CertificationResult, coverage, trace_status) =
    WitnessSet(sys, support, L, points, C, coverage, trace_status, nothing)

HCCore.on_chart(W::WitnessSet, x::AbstractVector) = HCCore.on_chart(W.system, x)

_residual_witness(W::WitnessSet) = WitnessSet(
    W.system, W.support, W.slice, W.points,
    W.certification, W.coverage, W.trace_status, W.square, W.records, true
)

_witness_certificates(W) = isnothing(W.square) ? W.certification : W.square.certification
_witness_equations(W) = isnothing(W.square) ? HCCore.sliced_system(W.support, W.slice) : W.square.system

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

Get the results stored in `W`, in the same order as [`solutions`](@ref). Returns `nothing`, if there are no results stored in `W`. This is
for example the case, if `W` was constructed from a list of points.
"""
results(W::WitnessSet) = W.records
certification(W::WitnessSet) = W.certification
function Base.show(io::IO, W::WitnessSet)
    print(
        io, W.projective ? "Projective" : "Affine", " witness set of dimension ",
        dim(W), " and degree ", degree(W)
    )
    W.residual && print(io, " (residual part of a mixed intersection)")
    return W.coverage === :partial && print(io, " (possibly incomplete)")
end

"""
    NumericalIrreducibleDecomposition

A data structure for the witness sets of the irreducible components of a variety. It is returned by [`nid`](@ref).
The witness supersets before the decomposition and information about the paths are also stored.
"""
struct NumericalIrreducibleDecomposition
    system::System
    sets::Vector{WitnessSet}
    components::Vector{WitnessSet}
    reports::Vector{NamedTuple}
    seed::UInt64
end
"""
    NumericalIrreducibleDecomposition(Ws::AbstractVector{WitnessSet}, seed = nothing)

Store the witness sets in a common data structure. `Ws` is for example the output of [`decompose`](@ref).
"""
function NumericalIrreducibleDecomposition(
        Ws::AbstractVector{WitnessSet},
        seed::Union{Integer, Nothing} = nothing
    )
    isempty(Ws) && throw(ArgumentError("expected at least one witness set"))
    sets = sort(collect(WitnessSet, Ws); by = dim, rev = true)
    return NumericalIrreducibleDecomposition(
        first(sets).system, sets, copy(sets), NamedTuple[],
        UInt64(something(seed, 0))
    )
end
NumericalIrreducibleDecomposition(D::NumericalIrreducibleDecomposition) = D
"""
    witness_sets(N::NumericalIrreducibleDecomposition;
                dims = nothing,
                only_irreducible = true)
    witness_sets(N::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Returns the witness sets in `N` as a dictionary, where the keys are the dimensions.
`dims` (or `dim`) specifies the dimensions that should be considered. If `only_irreducible = false`, also those witness sets are returned for
which it was not computed that they are irreducible.
See [`witness_supersets`](@ref) for the witness sets before the decomposition.
"""
witness_sets(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true) =
    _components_by_dimension(D, dim, dims; only_irreducible)
witness_sets(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = witness_sets(D; dim = d, kwargs...)
"""
    witness_supersets(N::NumericalIrreducibleDecomposition)

Returns a vector with the witness supersets, that is, the witness sets before the decomposition into irreducible components.
There is at most one for each dimension and system of equations.
"""
witness_supersets(D::NumericalIrreducibleDecomposition) = D.sets

function _component_filter(d, dims, only_irreducible)
    isnothing(d) || isnothing(dims) || throw(ArgumentError("use either dim or dims"))
    return function (W)
        return (isnothing(d) || dim(W) == d) && (isnothing(dims) || dim(W) in dims) &&
            (!only_irreducible || is_irreducible(W) === true)
    end
end
function _components_by_dimension(D, d, dims; only_irreducible = false)
    groups = Dict{Int, Vector{WitnessSet}}()
    keep = _component_filter(d, dims, only_irreducible)
    for W in D.components
        keep(W) || continue
        push!(get!(Vector{WitnessSet}, groups, dim(W)), W)
    end
    return groups
end
"""
    degrees(N::NumericalIrreducibleDecomposition;
            dims = nothing,
            only_irreducible = true)
    degrees(N::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Returns the degrees of the components in `N` as a dictionary, where the keys are the dimensions.
`dims` (or `dim`) specifies the dimensions that should be considered. If `only_irreducible = false`, also the degrees of those components are
returned for which it was not computed that they are irreducible.
"""
function ModelKit.degrees(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    return Dict(k => degree.(ws) for (k, ws) in _components_by_dimension(D, dim, dims; only_irreducible))
end
ModelKit.degrees(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = ModelKit.degrees(D; dim = d, kwargs...)
"""
    ncomponents(N::NumericalIrreducibleDecomposition;
                dims = nothing,
                only_irreducible = true)
    ncomponents(N::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = true)

Returns the total number of components in `N`.
`dims` (or `dim`) specifies the dimensions that should be considered. If `only_irreducible = false`, also those components are counted for
which it was not computed that they are irreducible.
"""
ncomponents(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true) =
    count(_component_filter(dim, dims, only_irreducible), D.components)

ncomponents(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = ncomponents(D; dim = d, kwargs...)
"""
    components(N::NumericalIrreducibleDecomposition;
                dims = nothing,
                only_irreducible = false)
    components(N::NumericalIrreducibleDecomposition, dim::Int; only_irreducible = false)

Returns the components of `N` as a vector of witness sets.
`dims` (or `dim`) specifies the dimensions that should be considered. If `only_irreducible = true`, only those components are returned for
which it was computed that they are irreducible.

It is also possible to use `N` as a collection of its components. For example, one can use `for W in N`, `length(N)`, `isempty(N)` and `collect(N)`.
If `N` is not decomposed, as for the output of [`regenerate`](@ref), these functions use the witness supersets.
"""
function components(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = false)
    isnothing(dim) && isnothing(dims) && !only_irreducible && return D.components
    return filter(_component_filter(dim, dims, only_irreducible), D.components)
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
    return i > length(parts) ? nothing : (parts[i], (parts, i + 1))
end

"""
    dim(N::NumericalIrreducibleDecomposition)

The dimension of the variety described by `N`. This is the largest dimension of a component, or `-1` if there is no component.
"""
dim(D::NumericalIrreducibleDecomposition) = maximum(dim, _parts(D); init = -1)
"""
    degree(N::NumericalIrreducibleDecomposition)

Returns the degree of the variety described by `N`. This equals the sum of the degrees of the components of dimension `dim(N)`, where
multiplicities are not counted. See [`degrees`](@ref) for the degrees of all components.
"""
function ModelKit.degree(D::NumericalIrreducibleDecomposition)
    top, total = -1, 0
    for W in _parts(D)
        d = dim(W)
        if d > top
            top, total = d, degree(W)
        elseif d == top
            total += degree(W)
        end
    end
    return total
end
function Base.show(io::IO, D::NumericalIrreducibleDecomposition)
    n = length(D.components)
    return if _use_supersets(D)
        print(
            io, "Numerical decomposition with ", length(D.sets), " witness ",
            Printing.plural("set", length(D.sets)), " (not decomposed)"
        )
    else
        accepted = ncomponents(D)
        print(io, "Numerical irreducible decomposition with ", Printing.count_string(accepted, "component"))
        n == accepted || print(io, " and ", Printing.count_string(n - accepted, "undecided group"))
    end
end

function _geometry_system(F, parameters = nothing)
    sys = specialize_parameters(
        F isa Union{Symbolic, AbstractVector} ? slice_system(F) :
            HCCore.extract_modelkit_system(F), parameters
    )
    nvariables(sys) > 0 || throw(ArgumentError("expected at least one variable"))
    ModelKit.is_polynomial(sys) || throw(ArgumentError("expected polynomial equations"))
    return sys
end

# Replacing powers of explicit factors preserves their union of zero sets.
# Keep the original ideal for multiplicity and local calculations.
function _remove_powers(f)
    node = ModelKit.dag_node(f.id)
    node.kind === ModelKit.NK_MUL || return f
    return prod(ModelKit.expr_from_id(i) for (i, _) in node.mul_factors)
end

"""
    reduced_support(F)

Returns a system with the same zero set as `F`, but without zero equations and without repeated factors.
Note that only explicit factors are considered. An expanded polynomial can still have multiple factors.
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
        new_fixed = Expression[
            g for g in rows if
                ModelKit.dag_node(g.id).kind === ModelKit.NK_VAR && !(g.id in seen_fixed)
        ]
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
        node = ModelKit.dag_node(f.id)
        node.kind !== ModelKit.NK_MUL || !any(t -> first(t) in ids, node.mul_factors)
    end
    return System(unique(rows), variables(sys))
end

# Residual check with the scale of each row for many points.
struct _OnSystemChecker
    spec::Certification.RowScaleSpec
    u::Vector{ComplexF64}
end
_OnSystemChecker(spec::Certification.RowScaleSpec) = _OnSystemChecker(spec, Vector{ComplexF64}(undef, size(spec.sys, 1)))
_OnSystemChecker(F::System) = _OnSystemChecker(Certification.row_scale_spec(F))
_OnSystemChecker(support::System, L::LinearSubspace) = _OnSystemChecker(Certification.row_scale_spec(support, L))
_worker_on_system_checker(chk::_OnSystemChecker) = _OnSystemChecker(
    Certification.RowScaleSpec(
        chk.spec.sys,
        worker_system(chk.spec.interp), chk.spec.p, chk.spec.terms
    )
)

function _on_system(chk::_OnSystemChecker, x; tol = 1.0e-8)
    all(isfinite, x) || return false
    ModelKit.evaluate!(chk.u, chk.spec.interp, x, chk.spec.p)
    all(iszero, chk.u) && return true
    scales = Certification.row_scales_at(chk.spec, x)
    return all(i -> iszero(chk.u[i]) || (isfinite(scales[i]) && abs(chk.u[i]) <= tol * scales[i]), eachindex(chk.u))
end

# Use a scale for each row so that a small coefficient alone cannot pass a test.
function _on_system(F, x; tol = 1.0e-8, terms = nothing)
    all(isfinite, x) || return false
    vals = F(x)
    for (k, (f, v)) in enumerate(zip(expressions(F), vals))
        iszero(v) && continue
        E, C = isnothing(terms) ? exponents_coefficients(f, variables(F)) : terms[k]
        scale = sum(
            abs(ComplexF64(C[j])) * prod(
                max(1.0, abs(x[i]))^E[i, j]
                    for i in eachindex(x)
            ) for j in eachindex(C)
        )
        isfinite(scale) && abs(v) <= tol * scale || return false
    end
    return true
end

function _in_rational_domain(evaluator, c)
    is_certified(c) || return false
    X = isnothing(c.arb_enclosure) ?
        cball_to_acb!(AcbRefVector(length(c.enclosure); prec = 192), c.enclosure, Arblib.Mag()) :
        c.arb_enclosure
    return all(isfinite, evaluator(X))
end

# The caller has already checked these points against this exact slice.
# Keep the original boxes and reindex them without building another evaluator.
function _witness_subset(
        original, support, L, points, C, ids, coverage, trace_status = :untested;
        square = nothing, cert_ids = ids, records = nothing
    )
    cs = [reindex_certificate(C.certificates[j], k) for (k, j) in enumerate(cert_ids)]
    proof = CertificationResult(cs, collect(1:length(cs)), Tuple{Int, Int}[])
    P = _Point[copy(points[j]) for j in ids]
    selected = isnothing(records) ? nothing : records[ids]
    return _witness_with_proof(original, support, L, P, proof, coverage, trace_status, square, selected)
end

function _witness_with_proof(original, support, L, P, C, coverage, trace_status, square, records = nothing)
    if isnothing(square)
        return WitnessSet(original, support, L, P, C, coverage, trace_status, nothing, records)
    end
    return WitnessSet(
        original, support, L, P, nothing, coverage, trace_status,
        (; system = square, certification = C), records
    )
end

# Preserve every slice equation. Use a fixed projection for distinctness
# checks when the tracking stage did not supply a square system.
function _witness_square(support, L, certify_overdetermined)
    square, projection = _witness_projection(support, L, certify_overdetermined)
    isnothing(projection) || _prepare_witness_square!(square, projection)
    return square
end

function _witness_projection(support, L, certify_overdetermined)
    (certify_overdetermined || length(support) <= dim(L)) && return (nothing, nothing)
    R = _squaring_matrix(support, dim(L), Random.Xoshiro(0))
    rows = _combine_square_rows(expressions(support), R)
    square = HCCore.sliced_system(System(rows, variables(support)), L)
    # Folding floating coefficients while forming the square can change the
    # exact polynomial. Only compose if the stored equations agree exactly.
    ModelKit.is_polynomial(support) || return (square, nothing)
    exact = ModelKit.exact_system(square)
    Q = ModelKit.exactify_lit.(R)
    projected = _combine_square_rows(expressions(ModelKit.exact_system(support)), Q)
    projected == exact.expressions[1:dim(L)] || return (square, nothing)
    return square, (; support, L, R, Q, exact)
end

function _prepare_witness_square!(square, projection)
    (; support, L, Q, exact) = projection
    return ModelKit.solver_cache!(square, :evaluator) do
        P = ModelKit.affine_evaluator(
            exact, support,
            ModelKit.exactify_lit.(L.A), ModelKit.exactify_lit.(L.b), Q
        )
        G = with_exact_program(square, P)
        certification_system(G)
        G
    end
end

# Certify on the square system if there is one, and on all equations otherwise.
function _certify_witnesses(spec::Certification.RowScaleSpec, square, points; workers, projection = nothing)
    isnothing(square) && return certify(spec.interp, points, spec.p; workers)
    if !isnothing(projection)
        C = projected_certificates(spec.interp, spec.p, projection.R, points, workers)
        isnothing(C) || return C
        # Use the original square program for the entire set if any endpoint
        # needs refinement, higher precision or a stronger distinctness test.
        _prepare_witness_square!(square, projection)
    end
    C = certify(HCCore.evaluator(square), points; workers)
    # A different evaluation order can widen intervals. Retry the stored
    # equations before rejecting a point or reporting an undecided pair.
    ncertified(C) == length(points) && distinctness_proven(C) && return C
    return certify(quick_evaluator(square), points; workers)
end

function _checked_set(
        original, support, L, points; coverage = :supplied, trace_status = :untested,
        workers::Int = 1, square = nothing, records = nothing
    )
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
    return _witness_with_proof(original, support, L, P, C, coverage, trace_status, square, records)
end

# The equations of `W` without the factors that vanish at none of the witness points.
# The variety of `W` stays a component, but other components on these factors disappear.
function _component_system(W::WitnessSet)
    (isempty(W.points) || !ModelKit.is_polynomial(W.system)) && return W.system
    vars = variables(W.system)
    rows = Expression[Expression(f) for f in ModelKit.inline_defs(W.system)]
    short = map(rows) do f
        node = ModelKit.dag_node(f.id)
        node.kind === ModelKit.NK_MUL || return f
        all(((_, e),) -> e > 0, node.mul_factors) || return f
        factors = [ModelKit.expr_from_id(i)^e for (i, e) in node.mul_factors]
        keep = filter(factors) do g
            G = System([g], vars)
            any(x -> _on_system(G, x), W.points)
        end
        isempty(keep) || length(keep) == length(factors) ? f : prod(keep)
    end
    return short == rows ? W.system :
        HCCore.replace_equations(W.system, unique(W.projective ? short[1:(end - 1)] : short))
end
function _component_witness(W::WitnessSet; workers::Int = 1)
    sys = _component_system(W)
    sys === W.system && return W
    support = reduced_support(sys)
    # An overdetermined system is certified on a square subsystem.
    square = _witness_square(support, W.slice, false)
    return _checked_set(sys, support, W.slice, W.points; W.coverage, W.trace_status, workers, square)
end

# Check the given points against the system and the slice.
function witness_set(
        F, L::LinearSubspace, points::AbstractVector;
        target_parameters = nothing, threading::Bool = true, workers::Int = default_workers(threading),
        projective::Union{Bool, Symbol} = :auto, seed::Integer = 0
    )
    sys = _geometry_system(HCCore.projective_slice_system(F, L, projective, seed, target_parameters))
    records = points isa AbstractVector{PathResult} ? collect(points) : nothing
    if !isnothing(records)
        all(is_nonsingular, records) || throw(ArgumentError("expected nonsingular path results"))
        points = solution.(records)
    end
    return _checked_set(sys, reduced_support(sys), L, [HCCore.check_on_chart(sys, x) for x in points]; workers, records)
end
function WitnessSet(F, L::LinearSubspace, points::AbstractVector; is_irreducible = nothing, kwargs...)
    isnothing(is_irreducible) || throw(
        ArgumentError(
            "WitnessSet cannot accept an is_irreducible flag. Use decompose(W) to test the components."
        )
    )
    return witness_set(F, L, points; kwargs...)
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
    return R
end

function _square_rows(support, k, rng; fixed::Int = 0)
    return _combine_square_rows(expressions(support), _squaring_matrix(support, k, rng; fixed))
end
function _combine_square_rows(f, R)
    return Expression[
        sum(
            isone(R[i, j]) ? f[j] : R[i, j] * f[j] for j in eachindex(f) if !iszero(R[i, j]);
            init = Expression(0)
        ) for i in axes(R, 1)
    ]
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
    return keep, unresolved, duplicates
end

Base.@nospecializeinfer function _direct_slice(
        sys::System, support::System, L::LinearSubspace,
        @nospecialize(rng); start_system::Symbol, seed::Integer, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Integer, batch_size::Int,
        profile::Symbol = :default, tracking::System = support, scaling::Symbol = :auto,
        @nospecialize(endgame = :auto), certify_overdetermined::Bool = false, fixed_rows::Int = 0
    )
    _direct_slice_impl(
        sys, support, L, rng, start_system, UInt64(seed), workers, checkpoints,
        checkpoint_revision, Int(max_paths), batch_size, profile, tracking, scaling, endgame,
        certify_overdetermined, fixed_rows
    )
end

# Direct 1D IDFT + companion-matrix eigensolve + Aberth–Ehrlich polish fast path for
# slicing a single degree-d polynomial hypersurface by a 1D line `x(s) = u0 + s * v`.
# Rigorously certifies all `d` roots on `[f(x); L.A x - L.b]`; falls back to homotopy
# tracking on any degree drop, singularity, multiplicity, or certification failure.
function _try_hypersurface_line_slice(
        sys::System, support::System, L::LinearSubspace,
        start_system::Symbol, workers::Int, max_paths::Int
    )
    (length(support) == 1 && dim(L) == 1) || return nothing
    (ModelKit.is_polynomial(sys) && ModelKit.is_polynomial(support)) || return nothing
    vars = variables(support)
    deg = degree(first(expressions(support)), vars)
    (1 <= deg <= 256 && deg <= max_paths) || return nothing

    n = length(vars)
    M = deg + 1
    u0 = ComplexF64.(L.u0)
    v = ComplexF64[ComplexF64(L.Y[i, 1]) for i in 1:n]
    f_int = HCCore.evaluator(support)
    x_buf = Vector{ComplexF64}(undef, n)
    y_buf = Vector{ComplexF64}(undef, 1)

    # Evaluate p(s) = f(u0 + s * v) at M roots of unity s_j = exp(2πi j / M).
    vals = Vector{ComplexF64}(undef, M)
    ω = Vector{ComplexF64}(undef, M)
    invM = 1.0 / M
    @inbounds for j in 0:(M - 1)
        θ = 2.0 * j * invM
        sj, cj = sincospi(θ)
        s = ComplexF64(cj, sj)
        ω[j + 1] = ComplexF64(cj, -sj)
        for i in 1:n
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
    @inbounds for k in 0:deg
        acc = zero(ComplexF64)
        idx = 0
        for j in 0:(M - 1)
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
    (max_c > 0.0 && abs(c_lead) > 1.0e-12 * max_c) || return nothing

    # Verify reconstructed univariate polynomial at 1 independent off-circle probe.
    s_chk = ComplexF64(0.37, 0.71)
    @inbounds for i in 1:n
        x_buf[i] = u0[i] + s_chk * v[i]
    end
    ModelKit.evaluate!(y_buf, f_int, x_buf, nothing)
    p_chk = c[M]
    @inbounds for k in deg:-1:1
        p_chk = p_chk * s_chk + c[k]
    end
    (isfinite(y_buf[1]) && abs(p_chk - y_buf[1]) <= 1.0e-8 * max(1.0, abs(y_buf[1]))) || return nothing

    # Solve monic polynomial via geometrically scaled companion eigensolve + Aberth–Ehrlich polish.
    roots = if deg == 1
        ComplexF64[-c[1] / c[2]]
    else
        a0 = abs(c[1]) / abs(c_lead)
        ρ = a0 > 0.0 ? clamp(a0^(1.0 / deg), 1.0e-6, 1.0e6) : 1.0
        C_mat = zeros(ComplexF64, deg, deg)
        @inbounds for i in 1:(deg - 1)
            C_mat[i + 1, i] = one(ComplexF64)
        end
        inv_lead_ρd = inv(c_lead * ρ^deg)
        ρk = 1.0
        @inbounds for k in 1:deg
            C_mat[k, deg] = -(c[k] * ρk) * inv_lead_ρd
            ρk *= ρ
        end
        # `eigvals!` with our sort: its own compiles every algorithm of `Base.sort!`.
        λ = try
            sort!(LinearAlgebra.LAPACK.geevx!('B', 'N', 'N', 'N', C_mat)[2]; by = reim)
        catch
            return nothing
        end
        rs = ComplexF64[ρ * z for z in λ]
        # Up to 8 Aberth–Ehrlich sweeps for machine-precision separation on simple roots.
        for _ in 1:8
            max_rel = 0.0
            @inbounds for i in 1:deg
                zi = rs[i]
                pv = c[M]
                dp = zero(ComplexF64)
                for k in deg:-1:1
                    dp = dp * zi + pv
                    pv = pv * zi + c[k]
                end
                abs(pv) == 0.0 && continue
                abs(dp) > 0.0 || return nothing
                newton = pv / dp
                s_rep = zero(ComplexF64)
                for j in 1:deg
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
            max_rel <= 1.0e-14 && break
        end
        rs
    end

    all(isfinite, roots) || return nothing
    @inbounds for i in 1:(deg - 1), j in (i + 1):deg
        sep = abs(roots[i] - roots[j])
        sep > 1.0e-7 * max(1.0, abs(roots[i]), abs(roots[j])) || return nothing
    end

    P = _Point[u0 .+ r .* v for r in roots]
    full = HCCore.sliced_system(support, L)
    chk = _OnSystemChecker(support, L)
    all(p -> _on_system(chk, p), P) || return nothing

    certs = _certify_witnesses(chk.spec, nothing, P; workers)
    (ndistinct_certified(certs) == deg && distinctness_proven(certs)) || return nothing

    P_cert = _Point[copy(cert.solution) for cert in certificates(certs)]
    records = PathResult[
        PathResult(i, :success, copy(P_cert[i]), 0, TrackerResult[], :skipped, :regular, 1, 0, nothing)
            for i in 1:deg
    ]
    R = Result(
        records, Vector{Int}[], Int[], deg, Int[], Dict{Symbol, Float64}(),
        certs, nothing, SingularCluster[], :none, :all
    )
    coverage = start_system === :total_degree ? :degree_bound : :numerical
    keep = collect(1:deg)
    W = _witness_subset(
        sys, support, L, P_cert, certs, keep, coverage;
        records
    )
    report = (;
        stage = :slice, dimension = codim(L), square = full, slice = L,
        paths = deg, statuses = fill(:regular, deg), result = R, coverage,
    )
    return W, report
end

@noinline _confirm_overdet_dispatch(
    support::System, L::LinearSubspace, pts::Vector{_Point},
    seed::UInt64, workers::Int, fixed_rows::Int
) = _confirm_overdetermined_roots(support, L, pts; seed, workers, fixed_rows)

Base.@nospecializeinfer @noinline function _direct_slice_impl(
        sys::System, support::System,
        L::LinearSubspace, @nospecialize(rng), start_system::Symbol, seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
        profile::Symbol, tracking::System, scaling::Symbol, @nospecialize(endgame),
        certify_overdetermined::Bool, fixed_rows::Int
    )
    k = dim(L)
    if tracking === support && length(support) == 1 && k == 1 &&
            isnothing(checkpoints) && endgame === :auto && profile === :default
        fast = _try_hypersurface_line_slice(sys, support, L, start_system, workers, max_paths)
        isnothing(fast) || return fast
    end
    return Base.inferencebarrier(_direct_slice_general_impl)(
        sys, support, L, rng, start_system, seed, workers, checkpoints, checkpoint_revision,
        max_paths, batch_size, profile, tracking, scaling, endgame, certify_overdetermined,
        fixed_rows
    )
end

Base.@nospecializeinfer @noinline function _direct_slice_general_impl(
        sys::System, support::System,
        L::LinearSubspace, @nospecialize(rng), start_system::Symbol, seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
        profile::Symbol, tracking::System, scaling::Symbol, @nospecialize(endgame),
        certify_overdetermined::Bool, fixed_rows::Int
    )
    d, k = codim(L), dim(L)
    vars = variables(support)
    eff_fixed = tracking === support ? fixed_rows : 0
    target = _square_rows(tracking, k, rng; fixed = eff_fixed)
    square = System([target; HCCore.slice_rows(L, vars)], vars)
    count = paths_to_track(square; start_system, projective = false, tearing = :none, workers)
    count <= max_paths || throw(ArgumentError("slice needs $count paths, limit is $max_paths"))
    Progress.emit(:paths; stage = :square_slice, dimension = d, total = count)
    spec = nothing
    if !isnothing(checkpoints)
        spec = (Checkpoints.content_hash(square), start_system, seed, count)
        endgame === :auto || (spec = (spec, endgame))
        profile === :default || (spec = (spec, profile, scaling, endgame))
    end
    R = Checkpoints.geometry_stage(
        checkpoints, :generic_slice, spec,
        r -> length(r.records) == count && Base.count(is_nonsingular, r.records) == length(certificates(r.certification));
        revision = checkpoint_revision
    ) do
        solve(
            square; start_system, seed, workers, profile, scaling, endgame, projective = false,
            targets = :all, certify = :full, tearing = :none,
            checkpoints, batch_size, checkpoint_revision
        )
    end::Result
    full = HCCore.sliced_system(support, L)
    original = HCCore.evaluator(full)
    chk_full = _OnSystemChecker(support, L)
    statuses = [r.kind === :none ? r.status : r.kind for r in R.records]
    for (i, r) in enumerate(R.records)
        is_unconfirmed_infinity(r) && (statuses[i] = :unconfirmed_infinity)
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
        od_conf = Base.inferencebarrier(_confirm_overdet_dispatch)(
            support, L, P[undecided_idx], UInt64(seed), workers, eff_fixed
        )
        overdet_confirmation = (;
            indices = ids[undecided_idx], od_conf.verdicts,
            od_conf.residuals, od_conf.steps,
        )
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
    keep, unresolved_idx, dup_idx = _dedup_certified_indices(
        certs,
        projected ? positions : eachindex(ids)
    )
    for j in unresolved_idx
        statuses[ids[j]] = :unresolved
    end
    for j in dup_idx
        statuses[ids[j]] = :duplicate
    end
    uncertain = !all(_resolved_path, statuses)
    coverage = uncertain ? :partial : tracking === support && k == length(support) && length(keep) == count &&
        start_system === :total_degree ? :degree_bound : :numerical
    W = _witness_subset(
        sys, support, L, P, certs, keep, coverage;
        square = projected ? square : nothing, cert_ids = projected ? positions[keep] : keep,
        records = view(R.records, ids)
    )
    report = isnothing(overdet_confirmation) ?
        (;
            stage = :slice, dimension = d, square, slice = L, paths = count,
            statuses, result = R, coverage,
        ) :
        (;
            stage = :slice, dimension = d, square, slice = L, paths = count,
            statuses, result = R, coverage, overdet_confirmation,
        )
    W, report
end

# Require proof that a replacement contains every accepted root on the
# same slice. A higher count by itself does not establish this.
function _retains_witnesses(W, replacement; workers = 1)
    degree(replacement) >= degree(W) || return false
    isempty(W.points) && return true
    C = certify(_witness_equations(W), [W.points; replacement.points]; workers)
    return distinctness_proven(C) && all(!iszero, C.classes) &&
        issubset(C.classes[1:degree(W)], C.classes[(degree(W) + 1):end])
end

# If every row has a common explicit factor h, the zero set is the union
# of V(h) and the zero set of the cofactors. V(h) contributes only in
# codimension one. Use the smaller system to retry deeper slices, keeping
# the unmodified system for validation and subsequent transport.
function _cofactor_system(support)
    nodes = [ModelKit.dag_node(f.id) for f in expressions(support)]
    all(n -> n.kind === ModelKit.NK_MUL, nodes) || return nothing
    common = reduce(intersect, (first.(n.mul_factors) for n in nodes))
    isempty(common) && return nothing
    rows = Expression[]
    for node in nodes
        factors = [ModelKit.expr_from_id(i)^e for (i, e) in node.mul_factors if i ∉ common]
        isempty(factors) && return nothing
        push!(rows, prod(factors))
    end
    return System(rows, variables(support))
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
    return action, scaling, endgame
end

@inline _slice_unresolved_count(r) = count(
    s -> s in (
        :failed, :unresolved, :duplicate, :inconsistent_cycle,
        :unconfirmed_infinity,
    ), r.statuses
)

Base.@nospecializeinfer @noinline function _slice_retry_active_impl(
        W, first, sys::System, support::System,
        L::LinearSubspace, seed::UInt64, start_system::Symbol, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
        certify_overdetermined::Bool, @nospecialize(endgame_options), fixed_rows::Int
    )
    cofactors = dim(L) > 1 && :failed in first.statuses ? _cofactor_system(support) : nothing
    action, scaling, endgame = _slice_retry_plan(first.statuses, !isnothing(cofactors), endgame_options)
    Progress.emit(:retry; action)
    retry_seed = xor(seed, 0x9ca5e4173d3cc99b)
    V, second = _direct_slice_impl(
        sys, support, L, Random.Xoshiro(seed), start_system, retry_seed,
        workers, checkpoints, checkpoint_revision, max_paths, batch_size, :thorough,
        something(cofactors, support), scaling, endgame, certify_overdetermined, fixed_rows
    )
    accepted = _slice_unresolved_count(second) < _slice_unresolved_count(first) &&
        _retains_witnesses(W, V; workers) &&
        _retains_clusters(W, first, second)
    best_W = accepted ? V : W
    best_r = accepted ? second : first
    if length(support) > dim(L) && _slice_unresolved_count(best_r) > 0 && isnothing(cofactors)
        sq_seed = xor(seed, 0x4f1bbcdcbfa54001)
        Progress.emit(:retry; action = :fresh_squaring)
        V3, third = _direct_slice_impl(
            sys, support, L, Random.Xoshiro(sq_seed), start_system, sq_seed,
            workers, checkpoints, checkpoint_revision, max_paths, batch_size, :thorough,
            support, :none, endgame, certify_overdetermined, fixed_rows
        )
        accepted3 = _slice_unresolved_count(third) < _slice_unresolved_count(best_r) &&
            _retains_witnesses(best_W, V3; workers) &&
            _retains_clusters(best_W, best_r, third)
        if accepted3
            best_W, best_r = V3, third
        end
        attempts = (;
            first, second, third, retry_seed, squaring_seed = sq_seed,
            action = accepted3 && !accepted ? :fresh_squaring : action,
            scaling, endgame, accepted = accepted || accepted3, third_accepted = accepted3,
        )
        report = merge(best_r, (; retry = attempts))
        return best_W, report
    end
    attempts = (; first, second, retry_seed, action, scaling, endgame, accepted)
    report = merge(best_r, (; retry = attempts))
    return best_W, report
end

Base.@nospecializeinfer @noinline function _slice_with_retry_impl(
        sys::System, support::System,
        L::LinearSubspace, seed::UInt64, retry::Bool, start_system::Symbol, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int, batch_size::Int,
        certify_overdetermined::Bool, @nospecialize(endgame_options), fixed_rows::Int
    )
    W, first = _direct_slice_impl(
        sys, support, L, Random.Xoshiro(seed), start_system, seed,
        workers, checkpoints, checkpoint_revision, max_paths, batch_size, :default, support,
        :auto, endgame_options, certify_overdetermined, fixed_rows
    )
    retry && _slice_unresolved_count(first) > 0 || return W, first
    return Base.inferencebarrier(_slice_retry_active_impl)(
        W, first, sys, support, L, seed, start_system, workers, checkpoints,
        checkpoint_revision, max_paths, batch_size, certify_overdetermined,
        endgame_options, fixed_rows
    )
end

Base.@nospecializeinfer function _slice_with_retry(
        sys::System, support::System, L::LinearSubspace,
        seed::Integer, retry::Bool; start_system::Symbol = :total_degree, workers::Int = 1,
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        max_paths::Integer = typemax(Int), batch_size::Int = 64,
        certify_overdetermined::Bool = false, @nospecialize(endgame_options = :auto),
        fixed_rows::Int = 0
    )
    _slice_with_retry_impl(
        sys, support, L, UInt64(seed), retry, start_system, workers, checkpoints,
        checkpoint_revision, Int(max_paths), batch_size, certify_overdetermined,
        endgame_options, fixed_rows
    )
end

_normalize_dimensions(@nospecialize(dimensions)) =
    isnothing(dimensions) ? nothing : Int[Int(d) for d in dimensions]

"""
    witness_superset(F; options...)

Computes witness supersets for the variety defined by ``F=0``. For every dimension, the variety is intersected with a random (affine) linear subspace.
Returns a [`NumericalIrreducibleDecomposition`](@ref) that is not decomposed. It can be decomposed with [`decompose`](@ref).

If some of the paths fail or have a singular endpoint, points can be missing. This is also possible, if no points are returned for
a dimension. The field `reports` contains the results of all paths.

If `F` is a *homogeneous* polynomial system, all dimensions are projective, see [`nid`](@ref).
If `F` is a system of rational functions, points for which a denominator could be zero are removed.

### Options

* `slice`: an (affine) linear subspace. If it is given, only this linear subspace is used, and the dimension is `codim(slice)`.
* `dimensions`: the dimensions that should be considered. By default, all dimensions are considered.
* `max_codim`: the maximal codimension until which witness supersets should be computed.
* `start_system = :total_degree`: the start system that is used for solving the systems.
* `seed = 0`: choose the random seed.
"""
Base.@nospecializeinfer function witness_superset(
        @nospecialize(F);
        @nospecialize(progress = nothing), @nospecialize(target_parameters = nothing),
        seed::Integer = 0, start_system::Symbol = :total_degree,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        @nospecialize(dimensions = nothing), batch_size::Int = 64, retry::Bool = true,
        certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
        @nospecialize(endgame_options = :auto), fixed_rows::Int = 0,
        slice::Union{Nothing, LinearSubspace} = nothing, @nospecialize(show_progress = nothing),
        @nospecialize(projective::Union{Bool, Symbol} = :auto), kwargs...
    )
    no_more_keywords(:witness_set, witness_superset, kwargs)
    progress = Progress.option(progress, show_progress)
    F = isnothing(slice) ? HCCore.projective_system(F, projective, seed, target_parameters) :
        HCCore.projective_slice_system(F, slice, projective, seed, target_parameters)
    max_codim, fixed_rows = HCCore.chart_options(F, max_codim, fixed_rows)
    _witness_superset_entry(
        F, progress, UInt64(seed), start_system, workers,
        checkpoints, checkpoint_revision, Int(max_paths), _normalize_dimensions(dimensions),
        batch_size, retry, certify_overdetermined, Int(max_codim), endgame_options, fixed_rows, slice
    )
end

Base.@nospecializeinfer @noinline function _witness_superset_entry(
        original::System,
        @nospecialize(progress), seed::UInt64,
        start_system::Symbol, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        max_paths::Int, @nospecialize(dimensions::Union{Nothing, Vector{Int}}), batch_size::Int,
        retry::Bool, certify_overdetermined::Bool, max_codim::Int,
        @nospecialize(endgame_options), fixed_rows::Int, slice::Union{Nothing, LinearSubspace}
    )::NumericalIrreducibleDecomposition
    sys = _numerator_system(original)
    rational = sys !== original
    # The exclusion of poles needs boxes for all equations.
    cert_od = certify_overdetermined || rational
    return with_single_blas_thread() do
        Progress.with(progress, :slices, original, seed) do
            D = if isnothing(slice)
                _witness_superset_impl(
                    sys, nothing, seed, start_system, workers, checkpoints,
                    checkpoint_revision, max_paths, dimensions, batch_size, retry,
                    cert_od, max_codim, endgame_options, fixed_rows
                )
            else
                isnothing(dimensions) || throw(ArgumentError("specify dimensions or slice"))
                Base.inferencebarrier(_witness_superset_on_slice)(
                    sys, slice, seed, start_system, workers, checkpoints,
                    checkpoint_revision, max_paths, batch_size, retry, cert_od,
                    endgame_options, fixed_rows
                )::NumericalIrreducibleDecomposition
            end
            rational ? Base.inferencebarrier(_restrict_rational_domain)(D, original)::NumericalIrreducibleDecomposition : D
        end
    end::NumericalIrreducibleDecomposition
end

Base.@nospecializeinfer function _witness_superset(
        @nospecialize(F);
        @nospecialize(target_parameters = nothing), seed::Integer = 0,
        start_system::Symbol = :total_degree, workers::Int = 1,
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        @nospecialize(dimensions = nothing), batch_size::Int = 64, retry::Bool = true,
        certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
        @nospecialize(endgame_options = :auto), fixed_rows::Int = 0
    )
    _witness_superset_impl(
        F, target_parameters, UInt64(seed), start_system, workers, checkpoints,
        checkpoint_revision, Int(max_paths), _normalize_dimensions(dimensions), batch_size,
        retry, certify_overdetermined, Int(max_codim), endgame_options, fixed_rows
    )
end

Base.@nospecializeinfer @noinline function _witness_superset_impl(
        @nospecialize(F),
        @nospecialize(target_parameters), seed::UInt64, start_system::Symbol, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int,
        @nospecialize(dimensions::Union{Nothing, Vector{Int}}), batch_size::Int, retry::Bool,
        certify_overdetermined::Bool, max_codim::Int, @nospecialize(endgame_options),
        fixed_rows::Int
    )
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
        total = count(k -> isnothing(dimensions) || n - k in dimensions, levels)
        for k in levels
            L = rand_subspace(n; dim = k, rng)
            local_seed = rand(rng, UInt64)
            isnothing(dimensions) || n - k in dimensions || continue
            step += 1
            Progress.emit(:layer; stage = :slice, step, total, dimension = n - k)
            _slice_layer!(
                sets, reports, sys, support, L, local_seed, retry,
                start_system, workers, checkpoints, checkpoint_revision, max_paths, batch_size,
                certify_overdetermined, endgame_options, eff_fixed
            )
        end
    end
    NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, seed)
end

# Solve on one slice and append the witness sets and the report.
function _slice_layer!(
        sets, reports, sys, support, L, seed::UInt64, retry::Bool, start_system,
        workers, @nospecialize(checkpoints), checkpoint_revision, max_paths, batch_size,
        certify_overdetermined, @nospecialize(endgame_options), fixed_rows
    )
    W, report = _slice_with_retry_impl(
        sys, support, L, seed, retry,
        start_system, workers, checkpoints, checkpoint_revision, max_paths, batch_size,
        certify_overdetermined, endgame_options, fixed_rows
    )
    layer, report = if retry && (
            !isempty(report.result.clusters) ||
                (!isempty(sets) && !isempty(report.result.unsure))
        )
        Progress.emit(:singular; dimension = codim(L), count = length(report.result.clusters))
        Base.inferencebarrier(_resolve_slice_impl)(
            W, report, sets, seed, workers, checkpoints, checkpoint_revision
        )
    else
        (isempty(W.points) ? WitnessSet[] : [W]), report
    end
    Progress.emit(
        :witnesses; dimension = codim(L), count = sum(degree, layer; init = 0),
        report.coverage, remaining = nothing
    )
    push!(reports, report)
    return append!(sets, layer)
end

function _witness_superset_on_slice(
        F, L::LinearSubspace, seed::UInt64, start_system, workers,
        @nospecialize(checkpoints), checkpoint_revision, max_paths, batch_size, retry,
        certify_overdetermined, @nospecialize(endgame_options), fixed_rows
    )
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
        Progress.emit(:layer; stage = :slice, step = 1, total = 1, dimension = codim(L))
        _slice_layer!(
            sets, reports, sys, support, L, seed, retry, start_system, workers,
            checkpoints, checkpoint_revision, max_paths, batch_size, certify_overdetermined,
            endgame_options, fixed
        )
    end
    return NumericalIrreducibleDecomposition(sys, sets, WitnessSet[], reports, seed)
end

# Share the optimized Jacobian program. Each call needs its own writable tape.
function _geometry_jacobian(F::System, x::Vector{ComplexF64})
    program = ModelKit.solver_cache!(F, :geometry_jacobian) do
        ModelKit.jacobian_interpreter(ComplexF64, F)
    end
    U = Matrix{ComplexF64}(undef, size(F))
    ModelKit.execute!(nothing, U, ModelKit.interpreter(ComplexF64, program), x, nothing)
    return U
end

# The corank of the Jacobian matrix at a random point. All components have at least this dimension.
function _generic_corank(F::System, seed)
    n = nvariables(F)
    U = _geometry_jacobian(F, randn(Random.Xoshiro(seed), ComplexF64, n))
    foreach(row -> iszero(row) || LinearAlgebra.normalize!(row), eachrow(U))
    return n - LinearAlgebra.rank(U; rtol = 1.0e-10)
end

"""
    witness_set(F; dim = nothing, codim = nothing, options...)

Compute a [`WitnessSet`](@ref) for `F` in the given dimension (resp. codimension)
by sampling a random (affine) linear subspace. If neither `dim` nor `codim` is given, the dimension
is the corank of the Jacobian matrix of `F` at a random point.

    witness_set(F, L; options...)

Compute [`WitnessSet`](@ref) for `F` and the (affine) linear subspace `L`. Note that points can be missing, if `L` is
not generic.

    witness_set(W::WitnessSet, L; options...)

Compute a new [`WitnessSet`](@ref) with the (affine) linear subspace `L` by moving
the linear subspace stored in `W` to `L`. If some of the points move to infinity, the new witness set contains the
remaining points and has `coverage == :partial`. See also [`move_slice`](@ref).

    witness_set(F, L, points; options...)

Construct a [`WitnessSet`](@ref) from given `points`. This can be a vector of solutions or a vector of
[`PathResult`](@ref)s. The points must be non-singular solutions of `F` on `L`.

If `F` is a *homogeneous* polynomial system, the witness set describes a variety in projective space, and `dim` and `codim` are projective.
With `projective = false` a witness set for the affine cone is computed.
The `options` are the same as for [`witness_superset`](@ref).

### Example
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
function witness_set(
        F; dim::Union{Nothing, Integer} = nothing,
        codim::Union{Nothing, Integer} = nothing, target_parameters = nothing,
        seed::Integer = 0, projective::Union{Bool, Symbol} = :auto, kwargs...
    )
    isnothing(dim) || isnothing(codim) || throw(ArgumentError("specify dim or codim"))
    sys = HCCore.projective_system(F, projective, seed, target_parameters)
    original, k = HCCore.original_system(sys), Int(HCCore.is_charted(sys))
    d = (
        !isnothing(dim) ? Int(dim) :
            !isnothing(codim) ? nvariables(sys) - k - Int(codim) : _generic_corank(original, seed) - k
    )
    d >= 0 || throw(ArgumentError("the variety is empty: the dimension is negative"))
    return _only_witness_set(witness_superset(sys; dimensions = (d,), seed, projective = false, kwargs...), d)
end
witness_set(F, L::LinearSubspace; kwargs...) =
    _only_witness_set(witness_superset(F; slice = L, kwargs...), codim(L))
function witness_set(W::WitnessSet, L::LinearSubspace; compile = nothing, kwargs...)
    isnothing(compile) || legacy_compile(compile, :witness_set)
    return _move_slice(W, L, false; kwargs...)
end

function _only_witness_set(D::NumericalIrreducibleDecomposition, d::Int)
    isempty(D.sets) && throw(
        ArgumentError(
            "no regular witnesses found at dimension $d" *
                (
                HCCore.is_charted(D.system) ? ". The equations are homogeneous and the dimension is projective. " *
                    "Use `projective = false` for the affine cone" : ""
            )
        )
    )
    length(D.sets) == 1 || throw(
        ArgumentError(
            "dimension $d has multiple tracking systems. Use witness_superset with the same arguments"
        )
    )
    return only(D.sets)
end

export n_components, system, linear_subspace, is_irreducible, trace_test, sample_points

"""Calls [`ncomponents`](@ref)."""
const n_components = ncomponents
seed(D::NumericalIrreducibleDecomposition) = D.seed
"""
    system(W)

Get the system stored in `W`. Here, `W` can be a witness set, a pseudo-witness set or a numerical irreducible decomposition.
For a projective variety the system consists of the homogeneous equations without the equation for the affine chart.

The system should not be changed. Use `copy(system(W))` to get a system whose equations can be edited.
"""
system(W::Union{WitnessSet, NumericalIrreducibleDecomposition}) = HCCore.original_system(W.system)
"""
    linear_subspace(W)

Get the (affine) linear subspace stored in `W`. For a pseudo-witness set this is the linear subspace that intersects the image.
"""
function linear_subspace(W::WitnessSet)
    L = W.slice
    # On the chart cᵀx = 1 the equations Ax = b and (A - bcᵀ)x = 0 are the same.
    return !W.projective || is_linear(L) ? L :
        LinearSubspace(L.A - L.b * transpose(HCCore.chart(W.system).coefficients))
end

"""
    is_irreducible(W::WitnessSet)

Return `true`, if it was computed that `W` is irreducible, and `:undecided` otherwise. This is decided with a
[`trace_test`](@ref) in [`decompose`](@ref).

### Example
```julia
julia> @var x[1:2]
julia> f = System([sum(x.^2) - 1])
julia> W = witness_set(f; dim = 1);
julia> is_irreducible(W)
:undecided

julia> W_irred = only(components(decompose(W)));
julia> is_irreducible(W_irred)
true
```
"""
function is_irreducible(W::WitnessSet)
    W.trace_status in (:heuristic_complete, :trace_union) && return true
    W.trace_status === :not_applicable && degree(W) == 1 && return true
    return :undecided
end

# Keep one BLAS guard across repeated solves. Preserve the existing BLAS
# scope for progress callbacks and checkpoint operations.
function _with_slice_blas(f, checkpoints = nothing)
    isnothing(Progress.observer()) && isnothing(checkpoints) || return f()
    return with_single_blas_thread(f)
end

# The slice family through the slice of `W`, its square system, parameters and points.
function _slice_data(W::WitnessSet, rng)
    c, n = codim(W.slice), ambient_dim(W.slice)
    family = LinearSlices(n, c, W.slice)
    return (;
        family, F = HCCore.build_slice_system(W.support, c, rng), p0 = HCCore.subspace_to_params(W.slice),
        points = W.points,
    )
end

"""
    trace_test(W; options...)
    trace_test(W, points; options...)

Performs a trace test [^LRS18] to verify whether the given witness set `W` is complete.
Returns the trace of the witness set which should theoretically be 0 if `W` is complete.
Due to floating point arithmetic this is not the case, thus it has to be manually checked
that the trace is sufficiently small.
Returns `Inf` if the trace test failed due to path tracking failures.
It is also possible to only test a subset `points` of the witness points.

For a pseudo-witness set the trace of the image points is computed.

```julia
julia> @var x y;
julia> F = System([x^2 + y^2 - 5], [x, y]);
julia> W = witness_set(F);
julia> trace_test(W)
9.981960497718987e-16
```

[^LRS18]: Leykin, Anton, Jose Israel Rodriguez, and Frank Sottile. "Trace test." Arnold Mathematical Journal 4.1 (2018): 113-125.
"""
function trace_test(
        W, points = nothing; seed = 0,
        threading::Bool = true, workers::Int = default_workers(threading), polish = false,
        show_progress::Bool = false
    ) # short enough for no display
    dim(W) == 0 && throw(ArgumentError("expected a positive-dimensional witness"))
    rng = Random.Xoshiro(seed)
    S = _slice_data(W, rng)
    return _with_slice_blas() do
        Monodromy.parallel_trace_error(
            S.F, something(points, S.points), S.p0, slice_trace_indices(S.family), rng;
            workers, polish, trace_point = x -> slice_trace_point(S.family, x)
        )
    end
end

"""
    sample_points(W, N; seed = 0, threading = true)

Returns `N` points on the variety described by the witness set `W`. For a pseudo-witness set the points lie on the image.
If more points are needed than `W` contains, they are computed by moving the linear subspace of `W` to random parallel subspaces.
"""
function sample_points(
        W, N::Integer; seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        show_progress::Bool = false
    ) # short enough for no display
    N >= 0 || throw(ArgumentError("N must be nonnegative"))
    degree(W) > 0 || throw(ArgumentError("the witness set has no points"))
    rng = Random.Xoshiro(UInt64(seed))
    W isa WitnessSet && N <= degree(W) && return first(W.points, N)
    S = _slice_data(W, rng)
    out = [slice_trace_point(S.family, x) for x in first(S.points, N)]
    length(out) == N && return out
    dim(W) == 0 && throw(ArgumentError("the variety has only $(length(out)) points"))
    return _with_slice_blas() do
        scale = max(1.0, maximum(LinearAlgebra.norm, out))
        for _ in 1:(10 * cld(N, degree(W)) + 10)
            p = copy(S.p0)
            for i in slice_trace_indices(S.family)
                p[i] += scale * randn(rng, ComplexF64)
            end
            for r in Monodromy.trace_translate(S.F, S.points, S.p0, p, workers, :default)
                is_nonsingular(r) && push!(out, slice_trace_point(S.family, r.x))
                length(out) == N && return out
            end
        end
        throw(ArgumentError("failed to sample $N points: only $(length(out)) tracks succeeded"))
    end
end
