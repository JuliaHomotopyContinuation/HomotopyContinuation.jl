##########################################################################
## Regions of the plane: a function with discrete values on a grid
##
## The value is computed on a coarse grid. A cell is refined if its corners have
## different values, or if a refined neighbor shows that a region enters it. In
## this way regions which are thinner than a coarse cell are followed. In the
## refined cells the boundaries are located by bisection.
##########################################################################

const _REFINE = 4        # subcells per axis of a refined cell
const _BISECTIONS = 5

# Return for each value of `f` the triangles of its region, and the segments of the
# boundaries. `f` is defined on [-r, r]², and `n` is the number of coarse cells.
function _regions(f, r, n)
    # the grid is shifted a bit, so that it is not special
    offset = r * 1.3e-3
    h = 2r / (n * _REFINE)
    node(i, j) = _Point([-r + offset + i * h, -r + offset + j * h])
    cache = Dict{Tuple{Int, Int}, Int}()
    value(i, j) = get!(() -> f(node(i, j)), cache, (i, j))

    mesh = Dict{Int, Tuple{Vector{_Point}, Vector{Vector{Int}}}}()
    segments = Vector{_Point}[]
    function polygon!(v, points)
        vertices, triangles = get!(() -> (_Point[], Vector{Int}[]), mesh, v)
        base = length(vertices)
        append!(vertices, points)
        append!(triangles, [[base, base + k - 1, base + k] for k in 2:(length(points) - 1)])
        return
    end
    rectangle!(v, i, j, k, l) = polygon!(v, [node(i, j), node(k, j), node(k, l), node(i, l)])

    # the point of the edge from a to b at which the value at a changes
    function cut(a, va, b)
        for _ in 1:_BISECTIONS
            mid = (a + b) / 2
            f(mid) == va ? (a = mid) : (b = mid)
        end
        return (a + b) / 2
    end
    function triangle!(c, v)
        allequal(v) && return polygon!(v[1], c)
        next(k) = mod1(k + 1, 3)
        if allunique(v)
            # three regions meet: split at the center of the cuts
            m = [cut(c[k], v[k], c[next(k)]) for k in 1:3]
            center = sum(m) / 3
            for k in 1:3
                polygon!(v[k], [c[k], m[k], center, m[mod1(k - 1, 3)]])
                push!(segments, [m[k], center])
            end
            return
        end
        o = findfirst(k -> count(==(v[k]), v) == 1, 1:3)
        p, q = next(o), next(next(o))
        m1, m2 = cut(c[o], v[o], c[p]), cut(c[o], v[o], c[q])
        polygon!(v[o], [c[o], m1, m2])
        polygon!(v[p], [m1, c[p], c[q], m2])
        push!(segments, [m1, m2])
        return
    end

    cells = CartesianIndices((0:(n - 1), 0:(n - 1)))
    corners(I) = (a = _REFINE .* Tuple(I); ((0, 0), (1, 0), (1, 1), (0, 1)) .|> d -> a .+ _REFINE .* d)
    queue = [I for I in cells if !allequal(value(c...) for c in corners(I))]
    refined = Set(queue)
    while !isempty(queue)
        I = pop!(queue)
        i₀, j₀ = _REFINE .* Tuple(I)
        for j in j₀:(j₀ + _REFINE - 1)
            # uniform subcells of a row are joined to one rectangle
            start, current = i₀, nothing
            for i in i₀:(i₀ + _REFINE - 1)
                ids = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                v = [value(a...) for a in ids]
                uniform = allequal(v) ? v[1] : nothing
                if uniform != current
                    isnothing(current) || rectangle!(current, start, j, i, j + 1)
                    start, current = i, uniform
                end
                if isnothing(uniform)
                    c = [node(a...) for a in ids]
                    triangle!(c[[1, 2, 3]], v[[1, 2, 3]])
                    triangle!(c[[1, 3, 4]], v[[1, 3, 4]])
                end
            end
            isnothing(current) || rectangle!(current, start, j, i₀ + _REFINE, j + 1)
        end
        for (step, edge) in (
                ((-1, 0), [(i₀, j₀ + k) for k in 0:_REFINE]),
                ((1, 0), [(i₀ + _REFINE, j₀ + k) for k in 0:_REFINE]),
                ((0, -1), [(i₀ + k, j₀) for k in 0:_REFINE]),
                ((0, 1), [(i₀ + k, j₀ + _REFINE) for k in 0:_REFINE]),
            )
            J = I + CartesianIndex(step)
            (J in cells && !(J in refined)) || continue
            allequal(value(a...) for a in edge) && continue
            push!(refined, J)
            push!(queue, J)
        end
    end
    for I in cells
        I in refined && continue
        a, b = corners(I)[1], corners(I)[3]
        rectangle!(value(a...), a..., b...)
    end
    return mesh, segments
end

function _region_layer(label, (vertices, triangles))
    normals = fill(_Point([0, 0, 1]), length(vertices))
    return Layer(label; vertices, normals, triangles, opacity = 0.75)
end

_segment_layer(label, segments; kwargs...) = Layer(
    label; lines = segments, directions = [fill(Float64[], length(l)) for l in segments], kwargs...
)

# Track the solutions at the generic parameters q₀ to other parameters
function _fibers(F::System, rng)
    q₀ = randn(rng, ComplexF64, length(parameters(F)))
    generic = solve(F; target_parameters = q₀, seed = rand(rng, UInt32), _SOLVE...)
    starts = solutions(generic)
    tracker = Tracker(ParameterHomotopy(F, q₀, q₀))
    function fiber(q)
        target_parameters!(tracker, ComplexF64.(q))
        ends = (track(tracker, x, 1.0, 0.0) for x in starts)
        return [solution(r) for r in ends if is_success(r)]
    end
    return fiber, length(starts)
end

"""
    visualize_real_count(F::System; radius = 3.0, resolution = 80, seed = 0, options...)

For a system `F` with two parameters, colors the square `[-radius, radius]²` of real parameters by the number of real
solutions. Returns a [`Scene`](@ref HomotopyContinuation.Visualization.Scene). The boundaries between the colors are part of
the discriminant.

The solutions are computed once at generic complex parameters and then tracked to each point of a grid with
`resolution` cells per axis. Regions which are smaller than a cell can be missed. The remaining `options` are the ones of
[`visualize`](@ref) that change how the picture looks.

### Example
```julia
@var x a b
save_html("cubic.html", visualize_real_count(System([x^3 + a * x + b], [x], [a, b])))
```
"""
function visualize_real_count(
        F::System; radius::Real = 3.0, resolution::Integer = 80, seed::Integer = 0, options...
    )
    length(parameters(F)) == 2 || throw(ArgumentError("the system must have two parameters"))
    radius > 0 || throw(ArgumentError("radius must be positive"))
    fiber, _ = _fibers(F, Random.Xoshiro(seed))
    count_real(q) = count(z -> _isreal(z, 1.0e-8), fiber(q))
    mesh, segments = _regions(count_real, Float64(radius), resolution)
    layers = [
        _region_layer(k == 1 ? "1 real solution" : "$k real solutions", mesh[k])
            for k in sort!(collect(keys(mesh)))
    ]
    isempty(segments) || push!(layers, _segment_layer("discriminant", segments))
    return _finish(string.(parameters(F)), layers, Float64(radius); options...)
end

# Whether (u, v) is in the amoeba of f. Over the circle |x| = eᵘ the k-th smallest
# |y| is continuous, so it fills an interval of log |y|.
function _amoeba_test(f::Expression, vars, rng)
    F = System([f], vars[2:2], vars[1:1])
    fiber, d = _fibers(F, rng)
    d > 0 || throw(ArgumentError("the polynomial must involve both variables"))
    # for real coefficients the upper half of the circle is enough
    real_coefficients = isreal(last(exponents_coefficients(f, vars)))
    angles = range(0.0, real_coefficients ? π : 2π; length = real_coefficients ? 91 : 181) .+ 1.0e-3
    cache = Dict{Float64, Vector{Tuple{Float64, Float64}}}()
    function intervals(u)
        moduli = Vector{Float64}[]
        for θ in angles
            ys = fiber([exp(u) * cis(θ)])
            length(ys) == d && push!(moduli, sort!([log(abs(y[1])) for y in ys]))
        end
        lo = [minimum(m -> m[k], moduli; init = Inf) for k in 1:d]
        hi = [maximum(m -> m[k], moduli; init = -Inf) for k in 1:d]
        # Where two moduli are equal the intervals touch. The sampled angles miss
        # this point, so intervals are joined which are closer than one step.
        for k in 1:(d - 1)
            step = maximum(
                i -> maximum(abs(moduli[i + 1][j] - moduli[i][j]) for j in (k, k + 1)),
                1:(length(moduli) - 1); init = 0.0
            )
            gap = minimum(m -> m[k + 1] - m[k], moduli; init = Inf)
            gap <= step && (hi[k] = max(hi[k], lo[k + 1]))
        end
        return collect(zip(lo, hi))
    end
    return p -> any(I -> I[1] <= p[2] <= I[2], get!(() -> intervals(p[1]), cache, p[1]))
end

"""
    visualize_amoeba(f; tropical = false, radius = 4.0, resolution = 80, seed = 0, options...)

Draws the amoeba of a polynomial `f` in two variables, that is, the image of its zero set under
`(x, y) ↦ (log|x|, log|y|)`. Returns a [`Scene`](@ref HomotopyContinuation.Visualization.Scene).

With `tropical = true` the tropical curve with the weights `log|c|` of the coefficients `c` is drawn on top, see
[`visualize_tropical`](@ref). The amoeba is computed on a grid with `resolution` cells per axis, so that parts which are thinner
than a cell can be missed. The remaining `options` are the ones of [`visualize`](@ref) that change how the picture looks.

### Example
```julia
@var x y
save_html("amoeba.html", visualize_amoeba(1 + x^3 + y^3 - 6x * y; tropical = true))
```
"""
function visualize_amoeba(
        f; tropical::Bool = false, radius::Real = 4.0, resolution::Integer = 80,
        seed::Integer = 0, options...
    )
    F = _equations(f)
    length(expressions(F)) == 1 && nvariables(F) == 2 ||
        throw(ArgumentError("amoebas are drawn for one polynomial in two variables"))
    isempty(parameters(F)) || throw(ArgumentError("the polynomial must not have parameters"))
    radius > 0 || throw(ArgumentError("radius must be positive"))
    vars = variables(F)
    inside = _amoeba_test(only(expressions(F)), vars, Random.Xoshiro(seed))
    mesh, segments = _regions(p -> Int(inside(p)), Float64(radius), resolution)
    layers = Layer[]
    haskey(mesh, 1) && push!(layers, _region_layer("amoeba", mesh[1]))
    isempty(segments) || push!(layers, _segment_layer("boundary", segments))
    if tropical
        A, w = _terms(F, :coefficients)
        append!(layers, _tropical_layers(A, w, Float64(radius)))
    end
    names = ["log|$v|" for v in vars]
    return _finish(names, layers, Float64(radius); options...)
end
