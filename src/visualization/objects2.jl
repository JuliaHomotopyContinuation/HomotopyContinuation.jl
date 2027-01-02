##########################################################################
## Points, critical points, local branches and derived objects
##########################################################################

function _point_layer(name, points, options)
    isempty(points) && return Layer[]
    _check_ambient(length(first(points)))
    shown = _realpoints(points, options.radius)
    return isempty(shown) ? Layer[] : [Layer(name; points = shown)]
end

_layers(points::AbstractVector{<:AbstractVector}, options, rng) =
    _point_layer("points", points, options)
_layers(R::MonodromyResult, options, rng) =
    _point_layer("real solutions", solutions(R), options)
_layers(C::CertificationResult, options, rng) = _point_layer(
    "certified real solutions",
    [solution_approximation(c) for c in certificates(C) if is_real(c)], options
)
_layers(R::RealPointsPerComponent, options, rng) =
    _point_layer("real sample points", R.points, options)

# The critical points of the distance to the center, each on a segment that is
# normal to the variety
function _layers(C::EDCriticalPoints, options, rng)
    layers = _point_layer("critical points of the distance", C.real_points, options)
    center = _point_layer("center", [C.center], options)
    isempty(layers) && return center
    c = real.(C.center)
    lines = [_Point[c, p] for p in only(layers).points]
    isempty(center) && return layers
    normals = Layer("normals"; lines, directions = [[Float64[], Float64[]] for _ in lines], dashed = true)
    return [layers; center; normals]
end

function _layers(P::ProjectedDecomposition, options, rng)
    layers = Layer[]
    for W in P.components
        append!(layers, _layers(W, options, rng))
    end
    return layers
end

# The loop of the projection parameter s around the point is drawn in the
# horizontal plane, and a coordinate of the fiber over it as the height. Each
# closed curve is one local branch.
function _branch_layers(B::LocalBranches, radius)
    # the loop again, with more points than were needed to certify it
    center = sum(B.projection .* B.point)
    path = [center + B.radius * cispi(2t) for t in range(0, 1; length = 97)]
    steps = length(path) - 1
    trackers = Tracker(ParameterHomotopy(B.family, [path[1]], [path[2]]))
    strands = Vector{Vector{ComplexF64}}[]
    for x in B.points
        strand = [ComplexF64.(x)]
        for k in 1:steps
            start_parameters!(trackers, [path[k]])
            target_parameters!(trackers, [path[k + 1]])
            for (y, _) in Iterators.drop(iterator(trackers, last(strand), 1.0, 0.0), 1)
                push!(strand, y)
            end
        end
        push!(strands, strand)
    end
    n = length(B.point)
    spread(i) = maximum(abs(real(y[i] - B.point[i])) for s in strands for y in s)
    coordinate = argmax([spread(i) for i in 1:n])
    height = spread(coordinate)
    # the parameter of a point of a strand, from the equation of the projection
    level(y) = sum(B.projection .* y) - center
    s = 0.7 * radius
    position(y) = _Point(
        [
            s * real(level(y)) / B.radius, s * imag(level(y)) / B.radius,
            s * real(y[coordinate] - B.point[coordinate]) / (height > 0 ? height : 1),
        ]
    )
    layers = Layer[]
    for (k, cycle) in enumerate(B.cycles)
        lines = [position.(strands[j]) for j in cycle]
        push!(
            layers, Layer(
                "branch $k (winding number $(length(cycle)))"; lines,
                directions = [fill(Float64[], length(l)) for l in lines]
            )
        )
    end
    circle = [_Point([s * cospi(2t), s * sinpi(2t), 0.0]) for t in range(0, 1; length = 121)]
    push!(layers, Layer(""; lines = [circle], directions = [fill(Float64[], 121)], dashed = true))
    return layers, string(variables(B.family)[coordinate])
end
