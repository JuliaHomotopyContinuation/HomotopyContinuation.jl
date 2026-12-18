const _HASH_INV_CELL = 1000.0 # cell width Δ = 1e-3 in bounded Weyl projection

@inline function _pack_cell(k1::Int, k2::Int)
    (UInt64(reinterpret(UInt32, Int32(k1))) << 32) | UInt64(reinterpret(UInt32, Int32(k2)))
end

# Four deterministic, equidistributed Weyl sequences for 2D spatial hashing
function _dual_weyl_coeffs(n::Int)
    a1 = Float64[1.0 + mod(WEYL_A * i, 1.0) for i = 1:n]
    b1 = Float64[1.0 + mod(WEYL_B * i + 0.5, 1.0) for i = 1:n]
    # Independent irrational multipliers (1/√3, 1/√5) for second orthogonal-like projection
    a2 = Float64[1.0 + mod(0.5773502691896257 * i + 0.25, 1.0) for i = 1:n]
    b2 = Float64[1.0 + mod(0.4472135954999579 * i + 0.75, 1.0) for i = 1:n]
    (a1, b1, a2, b2)
end


# FiberPool has the same index fields in its checkpoint format. These
# operations also work on the smaller index used for root certificates.
mutable struct _RootIndex
    n::Int
    a1::Vector{Float64}
    b1::Vector{Float64}
    a2::Vector{Float64}
    b2::Vector{Float64}
    scale::Vector{Float64}
    scale_init::Bool
    bucket_head::Dict{UInt64,Int}
    bucket_next::Vector{Int}
    wide_ids::Vector{Int}
end

_RootIndex(n) = _RootIndex(n, _dual_weyl_coeffs(n)..., ones(n), false,
    Dict{UInt64,Int}(), Int[], Int[])

function _ensure_scale!(pool, x::AbstractVector{ComplexF64})
    pool.scale_init && return nothing
    @inbounds for i = 1:pool.n
        ax = abs(x[i])
        pool.scale[i] = (isfinite(ax) && ax > 1e-12) ? ax : 1.0
    end
    pool.scale_init = true
    nothing
end

# Bounded scale-invariant 2D Weyl projection via φ_i(z) = (z/σ_i) / (1 + |z/σ_i|).
@inline function _hash_coords(pool, x::AbstractVector{ComplexF64})
    n = pool.n
    a1, b1, a2, b2, sc = pool.a1, pool.b1, pool.a2, pool.b2, pool.scale
    h1 = 0.0
    h2 = 0.0
    @inbounds for i = 1:n
        inv_s = 1.0 / sc[i]
        xr = real(x[i]) * inv_s
        xi = imag(x[i]) * inv_s
        # z / scale can overflow for finite, widely separated coordinates.
        mag = hypot(xr, xi)
        if !isfinite(mag)
            m = max(abs(real(x[i])), abs(imag(x[i])))
            xr, xi = real(x[i]) / m, imag(x[i]) / m
            inv_d = inv(sc[i] / m + hypot(xr, xi))
        else
            inv_d = inv(1.0 + mag)
        end
        pr = xr * inv_d
        pi_ = xi * inv_d
        h1 = muladd(a1[i], pr, muladd(b1[i], pi_, h1))
        h2 = muladd(a2[i], pr, muladd(b2[i], pi_, h2))
    end
    inv_n = 1.0 / max(1, n)
    (h1 * inv_n, h2 * inv_n)
end

# Conservative upper bound on the projected cell radius of a CDisk enclosure box `enc`.
function _box_proj_radius(pool, enc::Vector{CDisk})
    n = pool.n
    sc = pool.scale
    rmax = 0.0
    @inbounds for i = 1:n
        ri = enc[i].r
        isfinite(ri) || return Inf
        # A lower bound on scale + |z| avoids overflow in the denominator.
        scaled_r = ri / max(sc[i], abs(real(enc[i].m)), abs(imag(enc[i].m)))
        rmax += 8.0 * scaled_r
    end
    rmax / max(1, n) + 32 * (n + 1) * eps()
end

# Gather candidate existing point indices overlapping the spatial hash neighborhood of `x`.
function _gather_candidates!(cand::Vector{Int}, pool, x::Vector{ComplexF64},
        scan_all::Bool)
    empty!(cand)
    isempty(pool.bucket_next) && return cand
    if scan_all
        resize!(cand, length(pool.bucket_next))
        @inbounds for i in eachindex(pool.bucket_next)
            cand[i] = i
        end
        return cand
    end
    h1, h2 = _hash_coords(pool, x)
    k1 = floor(Int, h1 * _HASH_INV_CELL)
    k2 = floor(Int, h2 * _HASH_INV_CELL)
    bhead = pool.bucket_head
    bnext = pool.bucket_next
    @inbounds for da = -1:1, db = -1:1
        pid = get(bhead, _pack_cell(k1 + da, k2 + db), 0)
        while pid != 0
            push!(cand, pid)
            pid = bnext[pid]
        end
    end
    if !isempty(pool.wide_ids)
        for pid in pool.wide_ids
            pid in cand || push!(cand, pid)
        end
    end
    cand
end

function _link_root!(pool, x, is_wide)
    pid = length(pool.bucket_next) + 1
    # Link into 2D spatial hash
    h1, h2 = _hash_coords(pool, x)
    key = _pack_cell(floor(Int, h1 * _HASH_INV_CELL), floor(Int, h2 * _HASH_INV_CELL))
    prev = get(pool.bucket_head, key, 0)
    push!(pool.bucket_next, prev)
    pool.bucket_head[key] = pid
    is_wide && push!(pool.wide_ids, pid)
    nothing
end

# Hash proximity only selects candidates. Equality requires containment in
# a uniqueness box. An unresolved interval overlap cannot establish equality.
function _certificate_relation(c, other)
    disjoint(c.enclosure, other.enclosure) && return :distinct
    if !isnothing(c.arb_enclosure) && !isnothing(other.arb_enclosure)
        _arb_disjoint(c.arb_enclosure, other.arb_enclosure) && return :distinct
        if (!isnothing(other.arb_uniqueness) && _arb_inside(c.arb_enclosure, other.arb_uniqueness)) ||
           (!isnothing(c.arb_uniqueness) && _arb_inside(other.arb_enclosure, c.arb_uniqueness))
            return :same
        end
    elseif inside(c.enclosure, other.uniqueness) || inside(other.enclosure, c.uniqueness)
        return :same
    end
    :undecided
end

# Return the remaining comparison budget. A negative result requests the
# sweep, which also preserves the original order of all undecided pairs.
function _compare_cell!(classes, certs, links, k, prev, budget)
    while prev != 0
        budget -= 1
        budget >= 0 || return -1
        relation = _certificate_relation(certs[prev], certs[k])
        relation === :undecided && return -1
        relation === :same && uf_union!(classes, prev, k)
        prev = links[prev]
    end
    budget
end

# The batch is complete before we check neighboring cells. Two boxes that
# each fit inside a cell can overlap only if they have the same key.
const _BATCH_CELL_INV = 4096.0
function _indexed_classes(certs::AbstractVector{Certificate})
    N = length(certs)
    first_id = findfirst(is_certified, certs)
    isnothing(first_id) && return zeros(Int, N), Tuple{Int,Int}[]
    n = length(certs[first_id].enclosure)
    index = _RootIndex(n)
    _ensure_scale!(index, certs[first_id].solution)
    # Equal coordinate magnitudes (e.g. all sign vectors) give many identical
    # sums of Weyl coefficients. Vary each scale by a fixed factor in [0.5, 1).
    for i in eachindex(index.scale)
        index.scale[i] *= 0.5 * index.a1[i]
    end
    sizehint!(index.bucket_head, N)
    resize!(index.bucket_next, N)
    classes = zeros(Int, N)
    center = Vector{ComplexF64}(undef, n)
    crossing = NTuple{3,Int}[]
    budget = 4N  # Limit work on crowded cells before switching to the sweep.
    for k in first_id:N
        c = certs[k]
        is_certified(c) || continue
        classes[k] = k
        # The radius uses the midpoint of the proof box, even when the
        # supplied numerical solution differs. Center a cell on the origin.
        for i in eachindex(center)
            center[i] = c.enclosure[i].m
        end
        radius = _box_proj_radius(index, c.enclosure) * _BATCH_CELL_INV
        radius < 0.5 || return nothing
        a, b = _hash_coords(index, center)
        u, v = a * _BATCH_CELL_INV + 0.5, b * _BATCH_CELL_INV + 0.5
        isfinite(u) && isfinite(v) || return nothing
        i, j = floor(Int, u), floor(Int, v)
        if max(abs(u - i - 0.5), abs(v - j - 0.5)) + radius >= 0.5
            push!(crossing, (k, i, j))
        end

        key = _pack_cell(i, j)
        prev = get(index.bucket_head, key, 0)
        index.bucket_next[k] = prev
        index.bucket_head[key] = k
        budget = _compare_cell!(classes, certs, index.bucket_next, k, prev, budget)
        budget >= 0 || return nothing
    end
    # Each radius is less than half a cell. Any overlapping pair in
    # different cells must include a crossing box in an adjacent cell.
    for (k, i, j) in crossing, di in -1:1, dj in -1:1
        di == dj == 0 && continue
        prev = get(index.bucket_head, _pack_cell(i + di, j + dj), 0)
        budget = _compare_cell!(classes, certs, index.bucket_next, k, prev, budget)
        budget >= 0 || return nothing
    end
    for k in eachindex(classes)
        iszero(classes[k]) || (classes[k] = uf_find(classes, k))
    end
    classes, Tuple{Int,Int}[]
end
