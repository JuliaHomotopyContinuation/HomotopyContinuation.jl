##########################################################################
## Tropical hypersurfaces
##
## For the terms with exponents a and weights w the tropical hypersurface is the
## set of points x at which max (a ⋅ x + w) is attained twice. For each pair of
## terms the set where both attain the maximum is a segment or a polygon, which
## is cut out of the box by the inequalities of the other terms.
##########################################################################

# The part of the polygon, or of the segment, on which g ≥ 0, for an affine g
function _cut_off(polygon, g, closed)
    n = length(polygon)
    n == 0 && return polygon
    out = empty(polygon)
    values = g.(polygon)
    for i in 1:n
        p, v = polygon[i], values[i]
        v >= -1.0e-9 && push!(out, p)
        (closed || i < n) || continue
        j = mod1(i + 1, n)
        w = values[j]
        if (v > 1.0e-9 && w < -1.0e-9) || (v < -1.0e-9 && w > 1.0e-9)
            push!(out, p + v / (v - w) * (polygon[j] - p))
        end
    end
    return out
end

# The box [-r, r]ⁿ intersected with the hyperplane d ⋅ x = c
function _hyperplane_in_box(d, c, r)
    n = length(d)
    k = argmax(abs.(d))
    others = setdiff(1:n, k)
    corner(values) = begin
        x = zeros(n)
        x[others] = values
        x[k] = (c - LinearAlgebra.dot(d[others], values)) / d[k]
        _Point(x)
    end
    cell = n == 2 ? [corner([-r]), corner([r])] :
        [corner([-r, -r]), corner([r, -r]), corner([r, r]), corner([-r, r])]
    for side in (-1, 1)
        cell = _cut_off(cell, x -> r - side * x[k], n == 3)
    end
    return cell
end

function _size(cell)
    length(cell) < 2 && return 0.0
    length(first(cell)) == 2 && return LinearAlgebra.norm(cell[end] - cell[1])
    return sum(
        LinearAlgebra.norm(LinearAlgebra.cross(cell[k] - cell[1], cell[k + 1] - cell[1]))
            for k in 2:(length(cell) - 1); init = 0.0
    )
end

# The cells with their multiplicities
function _tropical_cells(A, w, r)
    n = length(first(A))
    cells, multiplicities = Vector{_Point}[], Int[]
    keys_ = Dict{Any, Int}()
    for i in eachindex(A), j in (i + 1):length(A)
        d = A[i] - A[j]
        all(iszero, d) && continue
        cell = _hyperplane_in_box(d, w[j] - w[i], r)
        for k in eachindex(A)
            (k == i || k == j) && continue
            g = x -> LinearAlgebra.dot(A[i] - A[k], x) + w[i] - w[k]
            cell = _cut_off(cell, g, n == 3)
        end
        _size(cell) > 1.0e-7 || continue
        # the lattice length of the dual edge, which the longest pair attains
        μ = gcd(round.(Int, d))
        key = sort!(unique([round.(x; digits = 6) .+ 0.0 for x in cell]))
        if haskey(keys_, key)
            multiplicities[keys_[key]] = max(multiplicities[keys_[key]], μ)
        else
            push!(cells, cell)
            push!(multiplicities, μ)
            keys_[key] = length(cells)
        end
    end
    return cells, multiplicities
end

# The radius of a box which contains all vertices of the cells
function _tropical_radius(A, w)
    big = 1.0e4
    cells, _ = _tropical_cells(A, w, big)
    inner = (maximum(abs, x) for c in cells for x in c if maximum(abs, x) < big / 2)
    return max(3.0, 1.4 * maximum(inner; init = 0.0) + 1)
end

function _tropical_layers(A, w, r; label = "tropical curve")
    n = length(first(A))
    cells, multiplicities = _tropical_cells(A, w, r)
    lines = n == 2 ? cells : [[c; c[1:1]] for c in cells]
    vertices, normals, triangles = _Point[], _Point[], Vector{Int}[]
    labels = Tuple{_Point, String, String}[]
    for (cell, μ) in zip(cells, multiplicities)
        μ > 1 && push!(labels, (sum(cell) / length(cell), string(μ), "multiplicity $μ"))
        n == 3 || continue
        normal = LinearAlgebra.normalize(LinearAlgebra.cross(cell[2] - cell[1], cell[3] - cell[1]))
        base = length(vertices)
        append!(vertices, cell)
        append!(normals, fill(normal, length(cell)))
        append!(triangles, [[base, base + k - 1, base + k] for k in 2:(length(cell) - 1)])
    end
    directions = [fill(Float64[], length(l)) for l in lines]
    return [Layer(label; lines, directions, vertices, normals, triangles, labels, opacity = 0.5)]
end

# The exponents and weights of the terms of one polynomial
function _terms(F::System, weights::Symbol)
    weights in (:constant, :coefficients) ||
        throw(ArgumentError("weights must be :constant or :coefficients"))
    length(expressions(F)) == 1 ||
        throw(ArgumentError("tropical pictures are drawn for one polynomial"))
    isempty(parameters(F)) || throw(ArgumentError("the polynomial must not have parameters"))
    exponents, coefficients = exponents_coefficients(only(expressions(F)), variables(F))
    A = [Float64.(exponents[:, j]) for j in axes(exponents, 2)]
    w = weights === :constant ? zeros(length(A)) : log.(abs.(ComplexF64.(coefficients)))
    return A, w
end

"""
    visualize_tropical(f; weights = :constant, radius = nothing, options...)

Draws the tropical curve or surface of a polynomial `f` in two or three variables. Returns a [`Scene`](@ref
HomotopyContinuation.Visualization.Scene). It is the set of points `u` at which the maximum of `a ⋅ u + w(a)` over the
exponents `a` of `f` is attained at least twice. Numbers larger than one are multiplicities.

With `weights = :constant` all `w(a)` are zero, so that only the exponents matter. With `weights = :coefficients` the
weight is `log|c|`, where `c` is the coefficient of the term. Instead of `f` also a [`NewtonPolytopeResult`](@ref) can be
passed, which only has constant weights. The remaining `options` are the ones of [`visualize`](@ref) that change how
the picture looks.

### Example
```julia
@var x y
save_html("tropical.html", visualize_tropical(1 + x^3 + y^3 - 6x * y; weights = :coefficients))
```
"""
function visualize_tropical(f; weights::Symbol = :constant, radius = nothing, options...)
    F = _equations(f)
    _check_ambient(nvariables(F))
    A, w = _terms(F, weights)
    return _tropical_scene(A, w, string.(variables(F)), radius; options...)
end

function visualize_tropical(
        P::NewtonPolytopeResult; weights::Symbol = :constant, radius = nothing, options...
    )
    weights === :constant ||
        throw(ArgumentError("a Newton polytope only has constant weights"))
    n = _check_ambient(P.ambient_dim)
    A = [Float64.(v) for v in P.vertices]
    return _tropical_scene(A, zeros(length(A)), ["u$i" for i in 1:n], radius; options...)
end

function _tropical_scene(A, w, names, radius; options...)
    isnothing(radius) || radius > 0 || throw(ArgumentError("radius must be positive"))
    r = isnothing(radius) ? _tropical_radius(A, w) : Float64(radius)
    label = length(names) == 2 ? "tropical curve" : "tropical surface"
    return _finish(names, _tropical_layers(A, w, r; label), r; options...)
end
