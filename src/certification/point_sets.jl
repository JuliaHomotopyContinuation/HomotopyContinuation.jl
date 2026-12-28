# Helpers for sets of points, shared by the duplicate detector, the certification's
# distinctness check, the endgame and `solve`.

# relative distance of a to b, relative to b's largest coordinate (at least 1)
reldist(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))

# Coordinate-scale-invariant relative distance of `a` to `b` in the units of `σ`:
# maxᵢ (|aᵢ - bᵢ| / σᵢ) / max(1, maxᵢ |bᵢ| / σᵢ). Reduces to `reldist(a, b)` when σᵢ = 1.
function sigma_reldist(a::AbstractVector, b::AbstractVector, σ::AbstractVector)
    num = 0.0
    den = 1.0
    @inbounds for i in eachindex(a)
        s = σ[i]
        s > 0.0 || (s = 1.0)
        d = abs(a[i] - b[i]) / s
        d > num && (num = d)
        m = abs(b[i]) / s
        m > den && (den = m)
    end
    return num / den
end
sigma_reldist(a::AbstractVector, b::AbstractVector, ::Nothing) = reldist(a, b)

# Scale-invariant relative difference of `a` and `b` in the units of `σ` (no unit floor).
function sigma_reldiff(a::AbstractVector, b::AbstractVector, σ::AbstractVector)
    num = 0.0
    den = 1.0e-300
    @inbounds for i in eachindex(a)
        s = σ[i]
        s > 0.0 || (s = 1.0)
        d = abs(a[i] - b[i]) / s
        d > num && (num = d)
        m = abs(a[i]) / s
        m > den && (den = m)
    end
    return num / den
end

# Weyl sequences mod(WEYL_A i, 1), mod(WEYL_B i, 1): deterministic, equidistributed
# generic numbers (golden ratio and √2 - 1)
const WEYL_A = 0.6180339887498949
const WEYL_B = 0.4142135623730951

# a deterministic generic projection ℓ(x) = Σᵢ aᵢ Re xᵢ + bᵢ Im xᵢ
projection_coefficients(n) =
    ([1 + mod(WEYL_A * i, 1) for i in 1:n], [1 + mod(WEYL_B * i + 0.5, 1) for i in 1:n])

# union-find with path halving; the root of a class is its smallest index
function uf_find(parent, i)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end
uf_union!(parent, i, j) = (a = uf_find(parent, i); b = uf_find(parent, j); a != b && (parent[max(a, b)] = min(a, b)); nothing)

# Calls f(i, j) for every pair whose intervals [lo, hi] overlap; sweep over the sorted
# lower ends, O(n log n + number of overlapping pairs).
function overlapping_pairs(f, idx::AbstractVector{Int}, lo::Vector{Float64}, hi::Vector{Float64})
    ni = length(idx)
    keyed = Vector{Tuple{Float64, Int}}(undef, ni)
    @inbounds for i in 1:ni
        keyed[i] = (lo[idx[i]], i)
    end
    sort!(keyed)
    order = Vector{Int}(undef, ni)
    @inbounds for i in 1:ni
        order[i] = idx[keyed[i][2]]
    end
    active = Int[]
    for k in order
        filter!(j -> hi[j] ≥ lo[k], active)
        for j in active
            f(j, k)
        end
        push!(active, k)
    end
    return
end
