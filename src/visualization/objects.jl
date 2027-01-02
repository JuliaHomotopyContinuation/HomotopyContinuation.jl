##########################################################################
## From geometric objects to layers
##########################################################################

_identity_map(vars) = System(Expression.(vars), vars)

function _check_ambient(m)
    m in (2, 3) || throw(ArgumentError("only pictures in ℝ² or ℝ³ are possible, got ℝ^$m"))
    return m
end

function _realpoints(points, radius)
    return _Point[
        real.(p) for p in points if _isreal(p) && maximum(z -> abs(real(z)), p) <= radius
    ]
end

function _not_real()
    @warn "skipping a component that is not real. Its real points are singular points " *
        "of lower dimension."
    return Layer[]
end

# The isolated points share one legend entry.
function _layers(D::NumericalIrreducibleDecomposition, options, rng)
    sets = witness_sets(D)
    points, layers = _Point[], Layer[]
    labels = Tuple{_Point, String, String}[]
    for d in sort!(collect(keys(sets))), W in sets[d]
        new = _layers(W, options, rng)
        if d == 0
            foreach(l -> (append!(points, l.points); append!(labels, l.labels)), new)
        else
            append!(layers, new)
        end
    end
    isempty(points) || push!(layers, Layer("isolated points"; points, labels))
    return layers
end

function _layers(W::WitnessSet, options, rng)
    require_affine(W, "visualize")
    vars = variables(W.system)
    _check_ambient(length(vars))
    d = dim(W)
    if d == 0
        labels = Tuple{_Point, String, String}[]
        for (i, p) in enumerate(W.points)
            shown = _realpoints([p], options.radius)
            isempty(shown) && continue
            μ = local_algebra(W, i).multiplicity
            isnothing(μ) || μ == 1 || push!(labels, (only(shown), "×$μ", "multiplicity $μ"))
        end
        return [Layer("points (degree $(degree(W)))"; points = _realpoints(W.points, options.radius), labels)]
    end
    mult = local_algebra(W).multiplicity
    label = "degree $(degree(W))" * (isnothing(mult) ? "" : ", multiplicity $mult")
    F = reduced_support(component_system(W))
    h = _identity_map(variables(F))
    member = x -> membership(W, x) === :member
    # a component is real if it contains the conjugates of its points
    member(conj.(first(W.points))) || return _not_real()
    thick = options.thicken && !isnothing(mult) && mult > 1
    if d == length(vars) - 1 && d <= 2
        layers = _hypersurface(label, F, h, member, options, rng; identity = true)
        thick || return layers
        shell = _shell(options.radius, mult)
        return [
            Layer(l.label; l.points, l.lines, l.directions, l.vertices, l.normals, l.triangles, l.labels, l.dashed, shell)
                for l in layers
        ]
    elseif d == 1
        lines, directions, _ = _real_curve(F, h, member, options.radius, rng)
        thick || return [Layer(label; lines, directions)]
        vertices, normals, triangles = _tube(W.system, F, lines, directions, mult, options.radius)
        return [Layer(label; lines, directions, vertices, normals, triangles)]
    end
    @warn "skipping a component of dimension $d in ℝ^$(length(vars))"
    return Layer[]
end

function _image_expressions(π::LinearProjection, vars)
    iszero(imag(π.matrix)) || throw(ArgumentError("expected a real projection"))
    A = real(π.matrix)
    return [sum(A[i, j] * vars[j] for j in eachindex(vars) if !iszero(A[i, j])) for i in axes(A, 1)]
end
function _image_expressions(π::PolynomialMap, vars)
    return [ModelKit.subs(e, variables(π.system) => vars) for e in expressions(π.system)]
end
_image_expressions(π, vars) =
    throw(ArgumentError("visualize supports linear and polynomial maps, not $(nameof(typeof(π)))"))

function _layers(P::PseudoWitnessSet, options, rng)
    vars = variables(P.support)
    exprs = _image_expressions(P.map, vars)
    _check_ambient(length(exprs))
    if P.image_dim == 0
        return [Layer("image points"; points = _realpoints(P.images, options.radius))]
    elseif P.image_dim > 2 || P.image_dim >= length(exprs)
        @warn "skipping an image of dimension $(P.image_dim) in ℝ^$(length(exprs))"
        return Layer[]
    end
    equations = expressions(P.support)
    if P.fiber_dim > 0
        A, b = extrinsic(P.fiber_slice)
        equations = [equations; A * vars - b]
    end
    F = System(equations, vars)
    h = System(exprs, vars)
    member = x -> pseudo_membership(P, _evaluate(h, x)).in_closure === true
    name = "image of degree $(length(P.images))"
    pseudo_membership(P, conj.(first(P.images))).in_closure === true || return _not_real()
    if P.image_dim == length(exprs) - 1
        return _hypersurface(name, F, h, member, options, rng; identity = false)
    end
    lines, directions, isrealpre = _real_curve(F, h, member, options.radius, rng)
    part(mask, suffix, dashed) =
        Layer(name * suffix; lines = lines[mask], directions = directions[mask], dashed)
    all(isrealpre) && return [part(isrealpre, "", false)]
    return [part(isrealpre, ", real preimage", false), part(.!isrealpre, ", non-real preimage", true)]
end

function _layers(R::Result, options, rng)
    layers = Layer[]
    for (name, singular) in (("real solutions", false), ("singular real solutions", true))
        sols = solutions(R; only_real = true, only_singular = singular, only_nonsingular = !singular)
        isempty(sols) && continue
        _check_ambient(length(first(sols)))
        push!(layers, Layer(name; points = _realpoints(sols, options.radius)))
    end
    return layers
end

function _layers(L::LinearSubspace, options, rng)
    A, b = extrinsic(L)
    iszero(imag(A)) && iszero(imag(b)) || throw(ArgumentError("expected a real linear space"))
    A, b = real(A), real(b)
    n = _check_ambient(size(A, 2))
    p = LinearAlgebra.pinv(A) * b
    B = LinearAlgebra.nullspace(A)
    k = size(B, 2)
    radius = options.radius
    s = 2 * sqrt(n) * radius
    if k == 0
        return [Layer("point"; points = _realpoints([p], options.radius))]
    elseif k == 1
        v = B[:, 1]
        line = [p + τ * v for τ in range(-s, s; length = 801)]
        lines, directions = _clip(line, fill(v, length(line)), radius)
        return [Layer("line"; lines, directions)]
    elseif k == 2
        u, v = B[:, 1], B[:, 2]
        vertices = [p + radius * (σ * u + τ * v) for (σ, τ) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        normal = LinearAlgebra.normalize(LinearAlgebra.cross(u, v))
        return [Layer("plane"; vertices, normals = fill(normal, 4), triangles = [[0, 1, 2], [0, 2, 3]])]
    end
    throw(ArgumentError("cannot draw a linear space of dimension $k"))
end

_axes(W::WitnessSet) = string.(variables(W.system))
_axes(D::NumericalIrreducibleDecomposition) = string.(variables(D.system))
_axes(P::PseudoWitnessSet) =
    P.map isa LinearProjection && !isnothing(P.map.coordinate_indices) ?
    string.(variables(P.support))[P.map.coordinate_indices] :
    ["y$i" for i in 1:length(_image_expressions(P.map, variables(P.support)))]
_axes(R::Result) = (s = solutions(R; only_nonsingular = false); isempty(s) ? nothing : ["x$i" for i in eachindex(first(s))])
_axes(L::LinearSubspace) = ["x$i" for i in 1:size(extrinsic(L).A, 2)]
_numbered(m) = ["x$i" for i in 1:m]
_axes(points::AbstractVector{<:AbstractVector}) =
    isempty(points) ? nothing : _numbered(length(first(points)))
_axes(R::MonodromyResult) = _axes(solutions(R))
_axes(C::CertificationResult) =
    _axes([solution_approximation(c) for c in certificates(C)])
_axes(R::RealPointsPerComponent) = _axes(R.points)
_axes(C::EDCriticalPoints) = _numbered(length(C.center))
_axes(P::ProjectedDecomposition) = isempty(P.components) ? nothing : _axes(first(P.components))

_equations(F::System) = F
_equations(f::Expression) = System([f])
_equations(fs::AbstractVector{<:Expression}) = System(collect(Expression, fs))
_equations(r::Union{Implicitization, ImplicitEquationsResult}) = _equations(r.equations)
_equations(o) = throw(ArgumentError("expected equations, not $(nameof(typeof(o)))"))

# Equations are decomposed into witness sets first
_geometric(object, seed) = object
_geometric(r::Union{Implicitization, ImplicitEquationsResult}, seed) =
    _geometric(_equations(r), seed)
function _geometric(F::System, seed)
    n = _check_ambient(nvariables(F))
    # only points, curves and surfaces can be plotted
    return nid(
        F; method = :slices, dimensions = [d for d in (0, 1, 2) if d < n],
        projective = false, show_progress = false, seed
    )
end
_geometric(f::Expression, seed) = _geometric(System([f]), seed)
_geometric(fs::AbstractVector{<:Expression}, seed) =
    _geometric(System(collect(Expression, fs)), seed)
