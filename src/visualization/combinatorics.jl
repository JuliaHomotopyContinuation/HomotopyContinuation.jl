##########################################################################
## Newton polytopes and mixed cells, drawn in the space of exponents
##########################################################################

# The indices of the points on the convex hull of points in the plane, in order
function _hull2(points)
    order = sort(eachindex(points); by = i -> (points[i][1], points[i][2]))
    length(order) <= 2 && return order
    turn(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1])
    function chain(indices)
        hull = Int[]
        for i in indices
            while length(hull) > 1 && turn(points[hull[end - 1]], points[hull[end]], points[i]) <= 1.0e-9
                pop!(hull)
            end
            push!(hull, i)
        end
        return hull[1:(end - 1)]
    end
    return [chain(order); chain(reverse(order))]
end

# The facets of the convex hull of points in space, each as its indices in cyclic
# order. Points that span a plane give one facet.
function _facets(points)
    facets = Vector{Int}[]
    seen = Set{Vector{Int}}()
    n = length(points)
    for i in 1:n, j in (i + 1):n, k in (j + 1):n
        normal = LinearAlgebra.cross(points[j] - points[i], points[k] - points[i])
        len = LinearAlgebra.norm(normal)
        len > 1.0e-8 || continue
        normal /= len
        heights = [LinearAlgebra.dot(normal, p - points[i]) for p in points]
        (all(<=(1.0e-8), heights) || all(>=(-1.0e-8), heights)) || continue
        on = findall(h -> abs(h) <= 1.0e-8, heights)
        on in seen && continue
        push!(seen, on)
        # the hull of the facet in the two coordinates along which it is largest
        drop = argmax(abs.(normal))
        keep = setdiff(1:3, drop)
        push!(facets, on[_hull2([points[l][keep] for l in on])])
    end
    return facets
end

# A layer with the edges, and in space the faces, of the convex hull
function _hull_layer(label, points; dashed = false, vertices = true, opacity = 1.0)
    points = unique(points)
    closed(face) = _Point[points[i] for i in [face; first(face)]]
    m = length(first(points))
    faces = m == 2 ? [_hull2(points)] : _facets(points)
    # collinear points have no facet
    isempty(faces) && (faces = [sort(eachindex(points); by = i -> points[i])])
    lines = [closed(f) for f in faces]
    mesh_vertices, normals, triangles = _Point[], _Point[], Vector{Int}[]
    if m == 3 && opacity > 0
        for face in faces
            length(face) >= 3 || continue
            a = points[face[1]]
            normal = LinearAlgebra.normalize(LinearAlgebra.cross(points[face[2]] - a, points[face[3]] - a))
            base = length(mesh_vertices)
            append!(mesh_vertices, points[face])
            append!(normals, fill(normal, length(face)))
            append!(triangles, [[base, base + k - 1, base + k] for k in 2:(length(face) - 1)])
        end
    end
    corners = unique(points[i] for f in faces for i in f)
    return Layer(
        label; points = vertices ? corners : _Point[], lines,
        directions = [fill(Float64[], length(l)) for l in lines],
        vertices = mesh_vertices, normals, triangles, dashed, opacity
    )
end

function _layers(P::NewtonPolytopeResult, options, rng)
    _check_ambient(P.ambient_dim)
    return [_hull_layer("Newton polytope (degree $(P.degree))", [Float64.(v) for v in P.vertices]; opacity = 0.25)]
end

# The supports of the equations, each as a vector of points
function _supports(F::System)
    support, _ = ModelKit.support_coefficients(F)
    return support, [[Float64.(A[:, j]) for j in axes(A, 2)] for A in support]
end

function _newton_layers(F::System)
    _check_ambient(nvariables(F))
    _, supports = _supports(F)
    return [
        _hull_layer("Newton polytope of equation $i", A; opacity = 0.25)
            for (i, A) in enumerate(supports)
    ]
end

# The mixed cell with the edges (a₁,b₁), …, (aₙ,bₙ) is the sum of the edges. The
# cells do not overlap inside the Minkowski sum of the Newton polytopes.
function _mixed_cell_layers(F::System, rng)
    n = _check_ambient(nvariables(F))
    length(expressions(F)) == n ||
        throw(ArgumentError("mixed cells need as many equations as variables"))
    support, supports = _supports(F)
    found = subdivision_cells(support, rng)
    isnothing(found) && throw(ArgumentError("could not compute mixed cells"))
    cells, _ = found
    sums(sets) = reduce((S, A) -> unique([s + a for s in S for a in A]), sets)
    total = sums(supports)
    # only the corners are needed for the outline
    outline = _hull_layer("Minkowski sum", total; dashed = true, vertices = false, opacity = 0.0)
    layers = [outline]
    volume = 0
    for (k, cell) in enumerate(cells)
        edges = [[supports[i][a], supports[i][b]] for (i, (a, b)) in enumerate(cell.indices)]
        E = reduce(hcat, e[2] - e[1] for e in edges)
        v = round(Int, abs(LinearAlgebra.det(E)))
        volume += v
        corners = sums(edges)
        layer = _hull_layer("cell $k (volume $v)", corners; vertices = false, opacity = 0.5)
        center = sum(corners) / length(corners)
        labels = [(center, string(v), "mixed cell of volume $v")]
        push!(
            layers, Layer(
                layer.label; layer.lines, layer.directions, layer.vertices, layer.normals,
                layer.triangles, labels, opacity = layer.opacity, fill = true
            )
        )
    end
    return layers, volume
end

function _exponent_picture(
        f, mixed_cells; radius = nothing, seed::Integer = 0, title::AbstractString = "",
        ticks::Bool = false, grid::Bool = false, axes::Bool = true, style...
    )
    isnothing(radius) || radius > 0 || throw(ArgumentError("radius must be positive"))
    S = _exponent_scene((f,), radius, mixed_cells, title, Random.Xoshiro(seed))
    return _restyle(S; ticks, grid, axes, style...)
end

"""
    visualize_newton_polytopes(F; radius = nothing, options...)

Draws the Newton polytopes of the equations `F` in two or three variables. Returns a [`Scene`](@ref
HomotopyContinuation.Visualization.Scene). The `options` are the ones of [`visualize`](@ref) that change how the picture looks.
"""
visualize_newton_polytopes(F; options...) = _exponent_picture(F, false; options...)

"""
    visualize_mixed_cells(F; radius = nothing, seed = 0, options...)

Draws the mixed cells of a fine mixed subdivision of the Newton polytopes of `F`, which has as many equations as
variables, in their Minkowski sum. Returns a [`Scene`](@ref HomotopyContinuation.Visualization.Scene). The `options` are
the ones of [`visualize`](@ref) that change how the picture looks.
"""
visualize_mixed_cells(F; options...) = _exponent_picture(F, true; options...)
