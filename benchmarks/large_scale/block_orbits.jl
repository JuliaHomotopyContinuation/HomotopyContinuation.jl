# Distance adapter for standalone UniquePoints benchmarks. Monodromy uses
# block_permutation_classes directly and maintains its own per-node index.
struct BlockOrbitDistance
    width::Int
    indices::IdDict{Vector{Vector{ComplexF64}}, HomotopyContinuation.MonodromyHomotopy._BlockClassIndex}
end
function BlockOrbitDistance(blocks)
    c = block_permutation_classes(blocks)
    return BlockOrbitDistance(c.width, IdDict{Vector{Vector{ComplexF64}}, HomotopyContinuation.MonodromyHomotopy._BlockClassIndex}())
end

function _within_blocks(x, y, w, r)
    n = length(x) ÷ w
    return HomotopyContinuation.MonodromyHomotopy._within_blocks(x, y, w, r, zeros(Int, n), falses(n))
end

# Minimum infinity norm over permutations. HomotopyContinuation uses the distance to the
# origin to set the relative tolerance, which needs no matching.
function (d::BlockOrbitDistance)(x, y)
    w = d.width
    length(x) == length(y) && length(x) % w == 0 || throw(DimensionMismatch())
    all(iszero, y) && return norm(x, Inf)
    starts = 0:w:(length(x) - 1)
    radii = sort!([maximum(k -> abs(x[i + k] - y[j + k]), 1:w) for i in starts for j in starts])
    lo, hi = 1, length(radii)
    while lo < hi
        mid = (lo + hi) ÷ 2
        if _within_blocks(x, y, w, radii[mid])
            hi = mid
        else
            lo = mid + 1
        end
    end
    return radii[lo]
end

function HomotopyContinuation.search_in_radius(
        P::UniquePoints{ComplexF64, I, BlockOrbitDistance},
        x::AbstractVector, radius::Real
    ) where {I}
    HomotopyContinuation.HomotopyContinuationCore._check_point(P, x)
    isfinite(radius) && radius >= 0 || throw(ArgumentError("invalid radius"))
    d = P.distance
    c = HomotopyContinuation.MonodromyHomotopy._BlockClasses(d.width, length(x) ÷ d.width, Float64(radius), 0.0)
    idx = get!(d.indices, P.points) do
        HomotopyContinuation.MonodromyHomotopy._class_index(c)
    end
    i = HomotopyContinuation.MonodromyHomotopy._class_match(P.points, x, nothing, c, nothing, idx)
    return isnothing(i) ? nothing : P.ids[i]
end
