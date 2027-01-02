##########################################################################
## Local algebras
##
## In one to three variables the monomials that form a basis of the local algebra
## are drawn as squares or cubes: the leading monomials of the dual space. The
## hollow squares are the generators of the ideal of leading monomials. In more
## variables only the graph of the Hilbert function is drawn.
##########################################################################

# An axis-parallel box with side lengths `sides` around `c`, as a triangle mesh.
function _box!(vertices, normals, triangles, c, sides)
    m = length(c)
    corner(signs) = [c[i] + signs[i] * sides[i] / 2 for i in 1:m]
    function quad(points, normal)
        k = length(vertices)
        append!(vertices, points)
        append!(normals, fill(normal, 4))
        return push!(triangles, [k, k + 1, k + 2], [k, k + 2, k + 3])
    end
    square = ((-1, -1), (1, -1), (1, 1), (-1, 1))
    m == 2 && return quad([corner(s) for s in square], [0.0, 0.0, 1.0])
    for axis in 1:3, side in (-1, 1)
        u, v = mod1(axis + 1, 3), mod1(axis + 2, 3)
        face = map(square) do (a, b)
            signs = zeros(Int, 3)
            signs[axis], signs[u], signs[v] = side, a, b
            corner(signs)
        end
        quad(collect(face), Float64[i == axis ? side : 0 for i in 1:3])
    end
    return
end

# The graph of the Hilbert function d ↦ h(d). The axes have an empty label.
function _hilbert_graph(A::LocalAlgebra)
    h = A.hilbert[1:something(findlast(!iszero, A.hilbert), 1)]
    # one further degree shows that the function has dropped to zero
    isnothing(A.multiplicity) || (h = [h; 0])
    last_, top = max(length(h) - 1, 1), maximum(h)
    radius = 3.0
    at(d, v) = [-2.5 + 5 * d / last_, -2.3 + 4.6 * v / top]
    axes = [[at(0, top * 1.1), at(0, 0), at(last_ * 1.05, 0)]]
    labels = Tuple{_Point, String, String}[]
    for d in 0:(length(h) - 1)
        push!(labels, (at(d, 0) - [0, 0.3], string(d), "degree"))
    end
    for v in unique([0; h])
        push!(labels, (at(0, v) - [0.3, 0], string(v), "value"))
    end
    push!(labels, (at(last_, 0) + [0.35, 0.3], "d", "degree"))
    push!(labels, (at(0, top) + [0.35, 0.4], "h(d)", "Hilbert function"))
    points = [at(d - 1, v) for (d, v) in enumerate(h)]
    graph = Layer(
        "Hilbert function"; points, lines = [points],
        directions = [fill(Float64[], length(points))]
    )
    return [Layer(""; lines = axes, directions = [fill(Float64[], 3)], labels), graph], radius
end

function _staircase(A::LocalAlgebra)
    n = length(A.variables)
    n > 3 && return _hilbert_graph(A)
    B = echelon_dual(A.dual)
    standard = Dict{Vector{Int}, String}()
    for row in eachrow(B)
        k = findlast(!iszero, row)
        isnothing(k) && continue
        standard[collect(A.indices[k])] = functional_string(
            row, A.indices, A.variables; maxterms = 6
        )
    end
    unit(i) = [Int(j == i) for j in 1:n]
    # minimal monomials outside of the staircase, known only if the dimension is stable
    generators = isnothing(A.multiplicity) ? Vector{Int}[] : unique(
            a + unit(i) for a in keys(standard) for i in 1:n
            if !haskey(standard, a + unit(i)) &&
            all(j -> a[j] + unit(i)[j] == 0 || haskey(standard, a + unit(i) - unit(j)), 1:n)
        )

    m = max(n, 2)
    all_ = [collect(keys(standard)); generators]
    extent = [maximum(a -> get(a, i, 0), all_) for i in 1:m]
    position(a) = Float64[get(a, i, 0) - extent[i] / 2 for i in 1:m]
    radius = (maximum(extent) + 1.6) / 2
    function monomial(a)
        s = join(
            A.variables[i] * (a[i] > 1 ? superscript(a[i]) : "")
                for i in 1:n if a[i] > 0
        )
        return isempty(s) ? "1" : s
    end
    vertices, normals, triangles = _Point[], _Point[], Vector{Int}[]
    labels = Tuple{_Point, String, String}[]
    for a in sort!(collect(keys(standard)))
        # smaller cubes, so that those behind can be seen
        _box!(vertices, normals, triangles, position(a), fill(m == 2 ? 0.86 : 0.5, m))
        push!(labels, (position(a), monomial(a), "dual: " * standard[a]))
    end
    ideal = Vector{_Point}[]
    for a in generators
        c = position(a)
        if m == 2
            push!(ideal, [c + 0.43 * [σ, τ] for (σ, τ) in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))])
        else   # the edges of a cube
            for axis in 1:3, σ in (-1, 1), τ in (-1, 1)
                d = zeros(3)
                d[mod1(axis + 1, 3)], d[mod1(axis + 2, 3)] = 0.25σ, 0.25τ
                e = [Float64(i == axis) for i in 1:3]
                push!(ideal, [c + d - 0.25e, c + d + 0.25e])
            end
        end
        push!(labels, (c, monomial(a), "in the ideal of leading monomials"))
    end
    layers = [Layer("basis of the local algebra"; vertices, normals, triangles, labels)]
    isempty(ideal) || push!(
        layers, Layer(
            "generators of the leading ideal"; lines = ideal,
            directions = [fill(Float64[], length(l)) for l in ideal],
        )
    )
    return layers, radius
end

function _staircase_scene(A::LocalAlgebra, title)
    layers, radius = _staircase(A)
    status = isnothing(A.multiplicity) ? "multiplicity unknown (:$(A.status))" : "multiplicity $(A.multiplicity)"
    h = A.hilbert[1:something(findlast(!iszero, A.hilbert), 0)]
    default = "Local algebra, $status. Hilbert function $(join(h, ", "))"
    n = length(A.variables)
    axes = n == 3 ? ["x", "y", "z"] : ["x", "y"]
    return Scene(axes, layers, radius, :none, false, false, isempty(title) ? default : title, true)
end
