export nid, numerical_irreducible_decomposition, NumericalIrreducibleDecomposition,
    witness_sets, witness_set, WitnessSet, regeneration, EndgameOptions

# A chart is part of the coordinate convention, not a component of the
# variety. Keep the unpatched system and the equations used for proofs.
struct WitnessSet
    native::HomotopyContinuation.WitnessSet
    system::System
    projective::Bool
    records::Vector{HomotopyContinuation.PathRecord}
end
WitnessSet(W, F, proj) = WitnessSet(W, F, proj, HomotopyContinuation.PathRecord[])
struct NumericalIrreducibleDecomposition
    native::NumericalDecomposition
    system::System
    projective::Bool
    seed::Union{Nothing, Int64, UInt64}
    NumericalIrreducibleDecomposition(native, system, projective, seed) =
        new(native, system, projective, HomotopyContinuation.HomotopyContinuationCore._normalize_seed(seed))
end
seed(D::NumericalIrreducibleDecomposition) = D.seed
system(W::Union{WitnessSet, NumericalIrreducibleDecomposition}) = W.system
HomotopyContinuation.degrees(D::NumericalIrreducibleDecomposition; only_irreducible = true, kwargs...) =
    degrees(D.native; only_irreducible, kwargs...)
HomotopyContinuation.ncomponents(D::NumericalIrreducibleDecomposition, args...; only_irreducible = true, kwargs...) =
    ncomponents(D.native, args...; only_irreducible, kwargs...)
HomotopyContinuation.dim(W::WitnessSet) = dim(W.native)
HomotopyContinuation.codim(W::WitnessSet) = codim(W.native) - Int(W.projective)
HomotopyContinuation.ambient_dim(W::WitnessSet) = ambient_dim(W.native)
HomotopyContinuation.degree(W::WitnessSet) = degree(W.native)
HomotopyContinuation.solutions(W::WitnessSet) = solutions(W.native)
HomotopyContinuation.certification(W::WitnessSet) = certification(W.native)
HomotopyContinuation.results(W::WitnessSet) = W.records
is_irreducible(W::WitnessSet) = is_irreducible(W.native)
Base.show(io::IO, W::WitnessSet) = show(io, W.native)
Base.show(io::IO, D::NumericalIrreducibleDecomposition) = show(io, D.native)
Base.show(io::IO, m::MIME"text/plain", W::WitnessSet) = show(io, m, W.native)
Base.show(io::IO, m::MIME"text/plain", D::NumericalIrreducibleDecomposition) = show(io, m, D.native)

function _geometry(F, projective, seed)
    sys = HomotopyContinuation._slice_system(F)
    hom = projective === :auto ? ModelKit.is_polynomial(sys) && is_homogeneous(sys) : projective
    hom || return sys, sys, false
    groups = ModelKit.variable_groups(sys)
    !isnothing(groups) && length(groups) > 1 &&
        throw(ArgumentError("use projective_witness_sets for a product of projective spaces"))
    chart = HomotopyContinuation._homogeneous_chart(sys, nothing, seed)
    return sys, System([chart.rows; chart.patches], chart.vars, sys.parameters), true
end
function _limit(max_codim, projective)
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    return max_codim == typemax(Int) ? max_codim : max_codim + Int(projective)
end
function EndgameOptions(; max_endgame_steps = nothing, kwargs...)
    isnothing(max_endgame_steps) && return HomotopyContinuation.EndgameOptions(; kwargs...)
    max_endgame_steps >= 0 || throw(ArgumentError("negative endgame budget"))
    # Trackers have a positive per-segment step cap. A zero total budget
    # stops the calculation before any tracker enters the endgame.
    cap = max(1, max_endgame_steps)
    return HomotopyContinuation.EndgameOptions(;
        finish_budget = cap, segment_budget = cap,
        confirm_budget = cap, max_total_cost = max_endgame_steps, kwargs...
    )
end
function numerical_irreducible_decomposition(
        F; projective = :auto, seed = 0,
        max_codim = typemax(Int), sorted = true, monodromy_options = nothing,
        show_monodromy_progress = false, warning = true, kwargs...
    )
    rngseed = isnothing(seed) ? rand(UInt64) : seed
    original, sys, proj = _geometry(F, projective, rngseed)
    method = something(get(kwargs, :method, nothing), HomotopyContinuation.NumericalAlgebraicGeometry._default_nid_method(; kwargs...))
    n_patch = proj ? (length(sys) - length(original)) : 0
    rows_sys = inline_defs(sys)
    regenerative = method in (:regeneration, :u_regeneration)
    if sorted === :randomized
        # Regeneration forms random combinations. `:slices` always does.
        if !regenerative
            body_end = length(rows_sys) - n_patch
            perm = Random.randperm(Random.Xoshiro(rngseed), body_end)
            sys = System(vcat(rows_sys[perm], rows_sys[(body_end + 1):end]), variables(sys), parameters(sys))
        end
    elseif sorted === false
        if n_patch > 0 && method in (:regeneration, :u_regeneration)
            body_end = length(rows_sys) - n_patch
            sys = System(
                vcat(rows_sys[(body_end + 1):end], rows_sys[1:body_end]),
                variables(sys), parameters(sys)
            )
        end
    elseif sorted !== true
        throw(ArgumentError("expected true, false or :randomized for sorted"))
    end
    opts_pairs = Pair{Symbol, Any}[]
    if !isnothing(monodromy_options)
        hasproperty(monodromy_options, :trace_tol) &&
            push!(opts_pairs, :trace_tol => monodromy_options.trace_tol)
        hasproperty(monodromy_options, :max_loops_no_progress) &&
            push!(opts_pairs, :max_loops_no_progress => monodromy_options.max_loops_no_progress)
    end
    if regenerative && sorted === false
        push!(opts_pairs, :order => :input)
    elseif regenerative && sorted === :randomized
        push!(opts_pairs, :order => :randomized)
        n_patch > 0 && push!(opts_pairs, :fixed_rows => n_patch)
    elseif method === :slices && n_patch > 0
        push!(opts_pairs, :fixed_rows => n_patch)
    end
    D = HomotopyContinuation.nid(
        sys; seed = rngseed, max_codim = _limit(max_codim, proj), warning,
        (; opts_pairs...)..., kwargs...
    )
    return NumericalIrreducibleDecomposition(D, original, proj, seed)
end
const nid = numerical_irreducible_decomposition
function witness_sets(D::NumericalIrreducibleDecomposition; dim = nothing, dims = nothing, only_irreducible = true)
    groups = HomotopyContinuation._components_by_dimension(D.native, dim, dims; only_irreducible)
    return Dict(k => [WitnessSet(W, D.system, D.projective) for W in group] for (k, group) in groups)
end
witness_sets(D::NumericalIrreducibleDecomposition, d::Int; kwargs...) = witness_sets(D; dim = d, kwargs...)
witness_sets(D::NumericalDecomposition; kwargs...) = HomotopyContinuation.witness_sets(D; kwargs...)

function regeneration(F; max_codim = typemax(Int), projective = :auto, seed = 0, kwargs...)
    original, sys, proj = _geometry(F, projective, seed)
    if proj
        # Place projective chart rows first so `sorted = false` and `max_codim` keep the chart.
        rows_sys = inline_defs(sys)
        n_patch = length(sys) - length(original)
        body_end = length(rows_sys) - n_patch
        sys = System(
            vcat(rows_sys[(body_end + 1):end], rows_sys[1:body_end]),
            variables(sys), parameters(sys)
        )
    end
    sets = HomotopyContinuation.regeneration(sys; seed, max_codim = _limit(max_codim, proj), kwargs...)
    return [WitnessSet(W, original, proj) for W in sets]
end
function HomotopyContinuation.decompose(W::WitnessSet; kwargs...)
    D = decompose(W.native; kwargs...)::NumericalDecomposition
    return [WitnessSet(V, W.system, W.projective) for V in components(D)]
end
HomotopyContinuation.decompose(sets::AbstractVector{WitnessSet}; kwargs...) =
    reduce(vcat, (decompose(W; kwargs...) for W in sets); init = WitnessSet[])

function witness_set(F, L::LinearSubspace, points::AbstractVector; kwargs...)
    sys = HomotopyContinuation._slice_system(F)
    return WitnessSet(HomotopyContinuation.witness_set(sys, L, points; kwargs...), sys, false)
end
WitnessSet(F, L::LinearSubspace, points::AbstractVector) = witness_set(F, L, points)

function witness_set(
        F; dim = nothing, codim = nothing, projective = :auto,
        seed = 0, threading = nothing, workers = nothing, show_progress = false, kwargs...
    )
    isnothing(dim) || isnothing(codim) || throw(ArgumentError("specify dim or codim"))
    original, sys, proj = _geometry(F, projective, seed)
    d = !isnothing(dim) ? dim :
        isnothing(codim) ? HomotopyContinuation.NumericalAlgebraicGeometry._generic_corank(
            HomotopyContinuation.HomotopyContinuationCore._specialize_parameters(original, get(kwargs, :target_parameters, nothing)), seed
        ) - Int(proj) :
        nvariables(sys) - Int(proj) - codim
    d >= 0 || throw(ArgumentError("specify a nonnegative dimension"))
    D = witness_superset(
        sys; seed, dimensions = (d,), workers = HomotopyContinuation._worker_count(workers, threading),
        progress = show_progress, kwargs...
    )
    return _with_records(D, original, proj, d)
end
function witness_set(
        F, L::LinearSubspace; projective = :auto, seed = 0, threading = nothing,
        workers = nothing, show_progress = false, kwargs...
    )
    # An affine slice belongs to the affine cone.
    original, sys, proj = _geometry(F, is_linear(L) ? projective : false, seed)
    D = witness_superset(
        sys; seed, slice = L, workers = HomotopyContinuation._worker_count(workers, threading),
        progress = show_progress, kwargs...
    )
    return _with_records(D, original, proj, HomotopyContinuation.codim(L))
end
function _with_records(D, original, proj, d)
    W = HomotopyContinuation.NumericalAlgebraicGeometry._only_witness_set(D, d)
    # Only expose records retained by the slice calculation.
    records = HomotopyContinuation.PathRecord[]
    for report in D.reports
        report.stage === :slice || continue
        append!(records, (r for r in report.result.records if r.x in W.points))
    end
    return WitnessSet(W, original, proj, records)
end

function _patch(W)
    vars = variables(W.system)
    patch = only(f for f in inline_defs(W.native.system) if !is_homogeneous(f, vars)) + 1
    return ComplexF64.(System([differentiate(patch, x) for x in vars], vars)(zeros(length(vars))))
end
function linear_subspace(W::WitnessSet)
    L = W.native.slice
    return !W.projective || is_linear(L) ? L : LinearSubspace(L.A - L.b * transpose(_patch(W)))
end
function witness_set(
        W::WitnessSet, L::LinearSubspace;
        threading = nothing, workers = nothing, show_progress = false, kwargs...
    )
    W.projective && !is_linear(L) && error("a projective slice must be linear")
    V = move_slice(W.native, L; workers = HomotopyContinuation._worker_count(workers, threading), kwargs...)
    return WitnessSet(V, W.system, W.projective)
end
function HomotopyContinuation.membership(x::AbstractVector{<:Number}, W::WitnessSet; kwargs...)
    y = _on_chart(W, x)
    return isnothing(y) ? missing : membership(y, W.native; kwargs...)
end
function HomotopyContinuation.membership(
        xs::AbstractVector{<:AbstractVector}, W::WitnessSet;
        show_progress = false, kwargs...
    )
    return HomotopyContinuation.HomotopyContinuationCore._with_progress(
        show_progress, :membership, W.system, nothing;
        mode = :membership
    ) do
        n = length(xs)
        map(enumerate(xs)) do (i, x)
            r = membership(x, W; kwargs...)
            n > 1 && HomotopyContinuation.HomotopyContinuationCore._progress_batch(:membership, i, n)
            r
        end
    end
end

# Use the decomposition as a collection of its components, as in the main interface.
_wrap(D::NumericalIrreducibleDecomposition, W) = WitnessSet(W, D.system, D.projective)
HomotopyContinuation.components(D::NumericalIrreducibleDecomposition, args...; kwargs...) =
    [_wrap(D, W) for W in components(D.native, args...; kwargs...)]
HomotopyContinuation.dim(D::NumericalIrreducibleDecomposition) = dim(D.native)
HomotopyContinuation.degree(D::NumericalIrreducibleDecomposition) = degree(D.native)
Base.length(D::NumericalIrreducibleDecomposition) = length(D.native)
Base.isempty(D::NumericalIrreducibleDecomposition) = isempty(D.native)
Base.eltype(::Type{NumericalIrreducibleDecomposition}) = WitnessSet
function Base.iterate(D::NumericalIrreducibleDecomposition, state...)
    r = iterate(D.native, state...)
    return isnothing(r) ? nothing : (_wrap(D, first(r)), last(r))
end

# A representative on the chart, or `nothing` if the point is at infinity.
function _on_chart(W::WitnessSet, x)
    W.projective || return x
    a = transpose(_patch(W)) * x
    return iszero(a) ? nothing : x ./ a
end
function HomotopyContinuation.membership(x::AbstractVector{<:Number}, D::NumericalIrreducibleDecomposition; kwargs...)
    isempty(D) && return WitnessSet[]
    y = _on_chart(first(D), x)
    isnothing(y) && throw(ArgumentError("the point is not on the projective chart"))
    return [_wrap(D, W) for W in membership(y, D.native; kwargs...)]
end
HomotopyContinuation.membership(xs::AbstractVector{<:AbstractVector}, D::NumericalIrreducibleDecomposition; kwargs...) =
    [membership(x, D; kwargs...) for x in xs]
function Base.in(x::AbstractVector{<:Number}, W::WitnessSet)
    y = _on_chart(W, x)
    isnothing(y) && throw(ArgumentError("the point is not on the projective chart"))
    return y in W.native
end
function Base.in(x::AbstractVector{<:Number}, D::NumericalIrreducibleDecomposition)
    isempty(D) && return false
    y = _on_chart(first(D), x)
    isnothing(y) && throw(ArgumentError("the point is not on the projective chart"))
    return y in D.native
end
function HomotopyContinuation.tangent_space(W::WitnessSet, x::AbstractVector; kwargs...)
    W.projective && throw(ArgumentError("use an affine witness set"))
    return tangent_space(W.native, x; kwargs...)
end

trace_test(W::WitnessSet, args...; kwargs...) = trace_test(W.native, args...; kwargs...)

function _cut(W::WitnessSet, h; show_progress = false, kwargs...)
    vars = variables(W.system)
    @assert issubset(variables(h), vars) "different ambient spaces"
    W.projective && !is_homogeneous(h, vars) &&
        throw(ArgumentError("expected a homogeneous equation"))
    D = intersect_hypersurface(W.native, h; kwargs...)
    F = System([inline_defs(W.system); h], vars)
    return [WitnessSet(V, F, W.projective) for V in D.sets]
end
function Base.intersect(W::WitnessSet, h::Symbolic; kwargs...)
    parts = _cut(W, h; kwargs...)
    return length(parts) == 1 ? only(parts) : parts
end
Base.intersect(h::Symbolic, W::WitnessSet; kwargs...) = intersect(W, h; kwargs...)
function Base.intersect(X::WitnessSet, Y::WitnessSet; show_progress = false, kwargs...)
    @assert variables(X.system) == variables(Y.system) && X.projective == Y.projective "different ambient spaces"
    if length(Y.system) == 1 && Y.native.trace_status === :untested
        return _cut(X, only(inline_defs(Y.system)); show_progress, kwargs...)
    end
    X.projective && throw(ArgumentError("use a common chart before intersecting components"))
    result = HomotopyContinuation.NumericalAlgebraicGeometry._intersect_witness_sets_report(
        X.native, Y.native; show_progress, kwargs...
    )
    isempty(result.unresolved) || error("inconclusive intersection membership")
    HomotopyContinuation.NumericalAlgebraicGeometry._warn_hidden(result)
    return [WitnessSet(W, W.system, false) for W in result.components]
end
