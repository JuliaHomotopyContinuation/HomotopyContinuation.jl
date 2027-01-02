##########################################################################
## Plane curves and surfaces: one real equation g in m = 2 or 3 unknowns
##
## The set is h({F = 0}) ⊆ ℝᵐ, h the identity for a witness set and the
## projection for a pseudo witness set. g is never written down. On the line
## {yᵢ = pᵢ + sᵢ y₁ : i = 2, …, m} the witness points are tracked by a parameter
## homotopy in p. Their first coordinates r₁, …, r_d are the roots of g on that
## line, so g(y) = c ∏ (y₁ - rᵢ) with the same constant c on all parallel lines.
## The product is kept as its sign and the sum of the logarithms, so that it cannot
## overflow. These values on a grid are meshed by marching simplices. Features smaller
## than a grid cell are missed.
##########################################################################

# the grid lines are sheared, so that they are not special for the variety
const _SHEAR = (0.2871, 0.1933)

# Sign and log |g/c| at every node: the first index counts along the lines.
function _line_values(F::System, h::System, member, y₁, ps, rng)
    vars = variables(F)
    y = expressions(h)
    m = length(y)
    p = [ModelKit.unique_variable(Symbol(:p, i), vars, Variable[]) for i in 1:(m - 1)]
    G = _square(F, rng, length(vars) - m + 1)
    S = System([G; [y[i + 1] - _SHEAR[i] * y[1] - p[i] for i in 1:(m - 1)]], vars, p)
    q₀, starts = _starts(S, h, member, m - 1, rng)
    isempty(starts) && return nothing

    tracker = Tracker(ParameterHomotopy(S, q₀, q₀))
    lines = CartesianIndices(length.(ps))
    negative = falses(length(y₁), size(lines)...)
    logs = zeros(size(negative))
    failures = 0
    roots = zeros(ComplexF64, length(starts))
    for J in lines
        target = ComplexF64[ps[i][J[i]] for i in 1:(m - 1)]
        target_parameters!(tracker, target)
        for (i, x) in enumerate(starts)
            r = track(tracker, x, 1.0, 0.0)
            z = if is_success(r)
                solution(r)
            else
                # the endgame handles a line through a singular point
                R = solve(S, [x]; start_parameters = q₀, target_parameters = target, _SOLVE...)
                isempty(results(R)) ? (failures += 1; nothing) : solution(first(results(R)))
            end
            roots[i] = isnothing(z) ? NaN : _evaluate(h, z)[1]
        end
        for (i, t) in enumerate(y₁)
            # complex roots come in conjugate pairs, so the angles add up to 0 or π
            angles = sum(angle(t - r) for r in roots if isfinite(r); init = 0.0)
            negative[i, J] = cos(angles) < 0
            logs[i, J] = sum(log(abs(t - r)) for r in roots if isfinite(r); init = 0.0)
        end
    end
    failures > 0 && @warn "$failures paths failed, the picture may have holes"
    return negative, logs
end

# Whether the points of a plane curve, given with its unit tangents, have a real
# preimage. Each point is found on the line that crosses the curve there.
function _real_preimages(F::System, h::System, member, points, tangents, rng)
    vars = variables(F)
    y = expressions(h)
    p, s = [ModelKit.unique_variable(name, vars, Variable[]) for name in (:p, :s)]
    S = System([_square(F, rng, length(vars) - 1); y[2] - s * y[1] - p], vars, [p, s])
    q₀, starts = _starts(S, h, member, 2, rng)
    tracker = Tracker(ParameterHomotopy(S, q₀, q₀))
    return map(points, tangents) do v, t
        # the slope of the normal, bounded as the line cannot be vertical
        slope = isempty(t) || abs(t[2]) > 10 * abs(t[1]) ? 0.1234 : clamp(-t[1] / t[2], -10.0, 10.0)
        target_parameters!(tracker, ComplexF64[v[2] - slope * v[1], slope])
        best, isreal_ = Inf, true
        for x in starts
            r = track(tracker, x, 1.0, 0.0)
            is_success(r) || continue
            z = solution(r)
            d = LinearAlgebra.norm(_evaluate(h, z) - v)
            d < best && ((best, isreal_) = (d, _isreal(z, 1.0e-7)))
        end
        isreal_
    end
end

# The fraction of the edge from a to b at which g vanishes, if g is linear on it.
function _zero_fraction(logs, a, b)
    θ = 1 / (1 + exp(logs[b] - logs[a]))
    return isnan(θ) ? 0.5 : θ
end

# Marching simplices: segments (m = 2) or triangles (m = 3) on the zero set of
# g, given by its sign and log |g| at the nodes of a grid.
function _march(negative::AbstractArray{Bool, m}, logs, position) where {m}
    vertices = _Point[]
    facets = Vector{Int}[]
    known = Dict{Tuple{Int, Int}, Int}()
    index = LinearIndices(negative)
    function crossing(a, b)
        a, b = index[a] < index[b] ? (a, b) : (b, a)
        return get!(known, (index[a], index[b])) do
            θ = _zero_fraction(logs, a, b)
            push!(vertices, position(a) + θ * (position(b) - position(a)))
            length(vertices)
        end
    end
    facet(ids) = allunique(ids) && push!(facets, collect(ids))

    e = ntuple(i -> CartesianIndex(ntuple(j -> Int(i == j), m)), m)
    # the simplices of a cube along its diagonal, the same in every cube
    orders = m == 2 ? [(1, 2), (2, 1)] :
        [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
    for I in CartesianIndices(size(negative) .- 1), order in orders
        simplex = accumulate((v, i) -> v + e[i], order; init = I)
        simplex = (I, simplex...)
        inside = [v for v in simplex if negative[v]]
        outside = [v for v in simplex if !negative[v]]
        if length(inside) == 1
            facet([crossing(inside[1], o) for o in outside])
        elseif length(outside) == 1
            facet([crossing(outside[1], v) for v in inside])
        elseif length(inside) == 2
            a, b = crossing(inside[1], outside[1]), crossing(inside[1], outside[2])
            c, d = crossing(inside[2], outside[2]), crossing(inside[2], outside[1])
            facet((a, b, c))
            facet((a, c, d))
        end
    end
    # the grid edge on which each vertex lies
    edges = Vector{Tuple{Int, Int}}(undef, length(vertices))
    for (edge, v) in known
        edges[v] = edge
    end
    return vertices, facets, edges
end

# Join segments to polylines, given by their vertex indices.
function _polylines(n, segments)
    next = [Int[] for _ in 1:n]
    for (a, b) in segments
        push!(next[a], b)
        push!(next[b], a)
    end
    lines = Vector{Int}[]
    function walk(a)
        line = [a]
        while !isempty(next[a])
            b = pop!(next[a])
            deleteat!(next[b], findfirst(==(a), next[b]))
            push!(line, b)
            a = b
        end
        return push!(lines, line)
    end
    # open lines first, then the closed ones
    foreach(a -> length(next[a]) == 1 && walk(a), 1:n)
    foreach(a -> isempty(next[a]) || walk(a), 1:n)
    return lines
end

# Cut the mesh at the faces of the box [-radius, radius]³.
function _clip_mesh(vertices, normals, triangles, radius)
    points, directions, kept = copy(vertices), copy(normals), Vector{Int}[]
    cut = Dict{Tuple{Int, Int, Int}, Int}()
    for t in triangles
        polygon = collect(t)
        for axis in 1:3, side in (-1, 1)
            outside(i) = side * points[i][axis] - radius
            next = Int[]
            for (n, i) in enumerate(polygon)
                j = polygon[mod1(n + 1, length(polygon))]
                outside(i) <= 0 && push!(next, i)
                if (outside(i) <= 0) != (outside(j) <= 0)
                    a, b = minmax(i, j)
                    new = get!(cut, (a, b, side * axis)) do
                        θ = outside(a) / (outside(a) - outside(b))
                        push!(points, points[a] + θ * (points[b] - points[a]))
                        push!(directions, LinearAlgebra.normalize(directions[a] + θ * (directions[b] - directions[a])))
                        length(points)
                    end
                    push!(next, new)
                end
            end
            polygon = next
            isempty(polygon) && break
        end
        for n in 2:(length(polygon) - 1)
            push!(kept, [polygon[1], polygon[n], polygon[n + 1]])
        end
    end
    used = sort!(unique!(reduce(vcat, kept; init = Int[])))
    number = Dict(i => n - 1 for (n, i) in enumerate(used))   # indices from 0
    return points[used], directions[used], [[number[i] for i in t] for t in kept]
end

# Unit normals of a surface, from differences of the values at the grid nodes.
function _normals(negative, logs, edges)
    I₁ = CartesianIndices(negative)
    # the gradient of g divided by exp(ref)
    function gradient(I, ref)
        value(J) = (negative[J] ? -1 : 1) * exp(logs[J] - ref)
        d = map(1:3) do k
            e = CartesianIndex(ntuple(j -> Int(j == k), 3))
            lo, hi = max(I - e, first(I₁)), min(I + e, last(I₁))
            (value(hi) - value(lo)) / (hi[k] - lo[k])
        end
        # the first grid direction is the sheared line
        return [d[1] - _SHEAR[1] * d[2] - _SHEAR[2] * d[3], d[2], d[3]]
    end
    return map(1:length(edges)) do i
        a, b = I₁[edges[i][1]], I₁[edges[i][2]]
        θ = _zero_fraction(logs, a, b)
        ref = max(logs[a], logs[b])
        n = (1 - θ) * gradient(a, ref) + θ * gradient(b, ref)
        iszero(n) ? [0.0, 0.0, 1.0] : LinearAlgebra.normalize(n)
    end
end

# The plane curve or surface h({F = 0}) in the box of radius `options.radius`, as
# a list of layers. With `identity`, h is the identity.
function _hypersurface(label, F, h, member, options, rng; identity)
    m = length(expressions(h))
    r = options.radius
    n = something(options.resolution, m == 2 ? 240 : 48)
    step = 2r / n
    axis(half) = collect(range(-half, half + 0.0137step; step))
    y₁ = axis(r + 0.011step)
    ps = ntuple(i -> axis(r * (1 + _SHEAR[i]) + step), m - 1)
    values = _line_values(F, h, member, y₁, ps, rng)
    isnothing(values) && return Layer[]
    negative, logs = values
    function position(I)
        t = y₁[I[1]]
        return [t; [ps[i][I[i + 1]] + _SHEAR[i] * t for i in 1:(m - 1)]]
    end
    vertices, facets, edges = _march(negative, logs, position)
    if m == 3
        vertices, normals, triangles = _clip_mesh(vertices, _normals(negative, logs, edges), facets, r)
        return [Layer(label; vertices, normals, triangles)]
    end

    lines, directions, isrealpre = Vector{_Point}[], Vector{_Point}[], Bool[]
    for ids in _polylines(length(vertices), facets)
        line = vertices[ids]
        dirs = map(eachindex(line)) do k
            identity && return _direction(F, h, ComplexF64.(line[k]))
            d = line[min(k + 1, end)] - line[max(k - 1, 1)]
            iszero(d) ? Float64[] : LinearAlgebra.normalize(d)
        end
        # split where the preimage changes between real and non-real
        flags = identity ? trues(length(line)) :
            _real_preimages(F, h, member, line, dirs, rng)
        first_ = 1
        for k in 2:length(line)
            (k == length(line) || flags[k] != flags[first_]) || continue
            parts, ds = _clip(line[first_:k], dirs[first_:k], r)
            append!(lines, parts)
            append!(directions, ds)
            append!(isrealpre, fill(flags[first_], length(parts)))
            first_ = k
        end
    end
    part(mask, suffix, dashed) =
        Layer(label * suffix; lines = lines[mask], directions = directions[mask], dashed)
    all(isrealpre) && return [part(isrealpre, "", false)]
    return [part(isrealpre, ", real preimage", false), part(.!isrealpre, ", non-real preimage", true)]
end
