export UniquePoints, search_in_radius, add!, unique_points, multiplicities

# Use hypot to avoid overflow on large coordinates. Promote integers before
# subtraction so the distance also works for unsigned input.
function _point_distance(x, y)
    d = 0.0
    for (a, b) in zip(x, y)
        d = hypot(d, abs(float(a) - float(b)))
    end
    d
end

"""
    UniquePoints(example, id; distance = ...)

Create an empty set for numerical point searches. The example determines
the dimension and coordinate type. The identifier determines the type of
the labels. The default distance is Euclidean. A custom distance takes two
coordinate vectors. A match depends on insertion order. Use root
certificates when you need proof of equality.
"""
struct UniquePoints{T,I,D}
    points::Vector{Vector{T}}
    ids::Vector{I}
    origin::Vector{T}
    distance::D
end

function UniquePoints(x::AbstractVector{T}, id::I; distance = _point_distance) where {T<:Number,I}
    isnothing(id) && throw(ArgumentError("nothing is reserved for an unsuccessful search"))
    UniquePoints(Vector{T}[], I[], zeros(T, length(x)), distance)
end

Base.length(P::UniquePoints) = length(P.ids)
function Base.empty!(P::UniquePoints)
    empty!(P.points)
    empty!(P.ids)
    P
end

function _check_point(P, x)
    length(x) == length(P.origin) || throw(DimensionMismatch("invalid point dimension"))
    all(isfinite, x) || throw(ArgumentError("coordinates must be finite"))
end

"""Return the first label within the specified radius, or nothing if there is no match."""
function search_in_radius(P::UniquePoints, x::AbstractVector, radius::Real)
    _check_point(P, x)
    isfinite(radius) && radius >= 0 || throw(ArgumentError("invalid radius"))
    for i in eachindex(P.ids)
        P.distance(x, P.points[i]) <= radius && return P.ids[i]
    end
    nothing
end

"""
    add!(P, x, id; atol = 1e-14, rtol = 1e-8)

Return the representative label and a Boolean that indicates insertion.
Use the larger of the absolute tolerance and the relative tolerance times
the distance from the origin. Store a copy of each new point.
"""
function add!(P::UniquePoints, x::AbstractVector, id; atol::Real = 1e-14, rtol::Real = 1e-8)
    _check_point(P, x)
    isfinite(atol) && isfinite(rtol) && min(atol, rtol) >= 0 ||
        throw(ArgumentError("invalid point tolerance"))
    add!(P, x, id, iszero(rtol) ? atol : max(atol, rtol * P.distance(x, P.origin)))
end

function add!(P::UniquePoints{T,I}, x::AbstractVector, id::I, radius::Real) where {T,I}
    found = search_in_radius(P, x, radius)
    isnothing(found) || return (found, false)
    point = Vector{T}(x)
    _check_point(P, point)
    push!(P.points, point)
    push!(P.ids, id)
    (id, true)
end

function _point_groups(points; distance = _point_distance, kwargs...)
    isempty(points) && return Vector{Int}[]
    T = mapreduce(eltype, promote_type, points)
    P = UniquePoints(Vector{T}(first(points)), 1; distance)
    groups = Vector{Int}[]
    for i in eachindex(points)
        k, inserted = add!(P, points[i], length(groups) + 1; kwargs...)
        inserted && push!(groups, Int[])
        push!(groups[k], i)
    end
    groups
end

"""Return the first representative of each numerical group in input order."""
unique_points(points::AbstractVector; kwargs...) =
    points[first.(_point_groups(points; kwargs...))]

"""Return groups of repeated point indices. These counts describe the input sample."""
multiplicities(points::AbstractVector; kwargs...) =
    filter(g -> length(g) > 1, _point_groups(points; kwargs...))
