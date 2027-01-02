# One box index for certificates, monodromy fibers, endpoint estimates and point sets.
# An item is a box: center and radius per real axis. The tree compares only boxes, so every
# search and update is compiled once. The coordinates stay with their owner: a rebuild reads
# them one axis at a time through `_kd_load_axis!`, the only method that depends on the store.

const _KD_LEAF = 32

struct _KDNode
    left::Int32       # < 0: -(leaf slot), > 0: left child
    right::Int32      # leaf: number of items, else right child
    axis::Int32
    subsize::Int32
    thresh::Float64   # center <= thresh is left
    max_over::Float64 # largest box protrusion across thresh
end

mutable struct PackedKDTree
    const rdim::Int
    root::Int32
    n_items::Int
    const nodes::Vector{_KDNode}
    const rebuild_at::Vector{Int32}
    leaf_pts::Matrix{Int32}
    leaf_box::Array{Float64, 3} # item, (center, radius on two axes), leaf
    const leaf_axes::Vector{NTuple{2, Int32}}
    const free_nodes::Vector{Int32}
    const free_leaves::Vector{Int32}
    const wide_ids::Vector{Int} # non-finite boxes and surplus items with identical centers
    # The current box, set by `_kd_set_box!`, for a query and for an insertion.
    const center::Vector{Float64}
    const radius::Vector{Float64}
    finite::Bool
    const stack::Vector{Int32}
    const path::Vector{Int32}
    const ids::Vector{Int32}
    const swap::Vector{Int32}
    const vals::Vector{Float64}
    const rads::Vector{Float64}
    const sample::Vector{Float64}
end

const _RootIndex = PackedKDTree

function PackedKDTree(n::Int; is_complex::Bool = true)
    rdim = is_complex ? 2n : n
    return PackedKDTree(
        rdim, Int32(0), 0, _KDNode[], Int32[],
        Matrix{Int32}(undef, _KD_LEAF, 4), Array{Float64}(undef, _KD_LEAF, 4, 4), NTuple{2, Int32}[],
        Int32[], Int32[], Int[], zeros(rdim), zeros(rdim), false,
        Int32[], Int32[], Int32[], Int32[], Float64[], Float64[], Float64[],
    )
end

function Base.empty!(T::PackedKDTree)
    T.root = Int32(0)
    T.n_items = 0
    foreach(empty!, (T.nodes, T.rebuild_at, T.free_nodes, T.free_leaves))
    empty!(T.leaf_axes)
    empty!(T.wide_ids)
    return T
end

@inline function _kd_vec_coord(x::AbstractVector{<:Complex}, ax::Int32)::Float64
    a = Int(ax)
    z = @inbounds x[(a + 1) >> 1]
    return isodd(a) ? Float64(real(z)) : Float64(imag(z))
end
@inline _kd_vec_coord(x::AbstractVector{<:Real}, ax::Int32)::Float64 =
    Float64(@inbounds x[Int(ax)])

@inline function _kd_enc_coord(enc::Vector{CDisk}, ax::Int32)::Float64
    a = Int(ax)
    z = @inbounds enc[(a + 1) >> 1].m
    return isodd(a) ? real(z) : imag(z)
end
@inline _kd_enc_rad(enc::Vector{CDisk}, ax::Int32)::Float64 =
    @inbounds enc[(Int(ax) + 1) >> 1].r

# Backing store: Matrix{T} (point slab in UniquePoints)
@inline function _kd_store_coord(M::Matrix{T}, id::Int, ax::Int32)::Float64 where {T <: Complex}
    a = Int(ax)
    z = @inbounds M[(a + 1) >> 1, id]
    return isodd(a) ? Float64(real(z)) : Float64(imag(z))
end
@inline function _kd_store_coord(M::Matrix{T}, id::Int, ax::Int32)::Float64 where {T <: Real}
    return Float64(@inbounds M[Int(ax), id])
end
@inline _kd_store_rad(::Matrix, ::Int, ::Int32)::Float64 = 0.0

# Backing store: AbstractVector{SolutionCertificate} (DistinctCertifiedSolutions & distinct_classes)
@inline _kd_store_coord(cs::AbstractVector{SolutionCertificate}, id::Int, ax::Int32)::Float64 =
    _kd_enc_coord(@inbounds(cs[id]).enclosure, ax)
@inline _kd_store_rad(cs::AbstractVector{SolutionCertificate}, id::Int, ax::Int32)::Float64 =
    _kd_enc_rad(@inbounds(cs[id]).enclosure, ax)

# Snapshot wrapper for on-disk stores (e.g. `_RootStore`): loads each needed SolutionCertificate ONCE
# per split/rebuild instead of re-reading from disk on every candidate axis.
struct _CertBatchView
    certs::Vector{SolutionCertificate}
    id_to_pos::Dict{Int32, Int}
end
@inline _kd_store_coord(v::_CertBatchView, id::Int, ax::Int32)::Float64 =
    _kd_enc_coord(@inbounds(v.certs[v.id_to_pos[Int32(id)]]).enclosure, ax)
@inline _kd_store_rad(v::_CertBatchView, id::Int, ax::Int32)::Float64 =
    _kd_enc_rad(@inbounds(v.certs[v.id_to_pos[Int32(id)]]).enclosure, ax)

# In-memory stores need no snapshot copy.
_kd_snapshot(store, ::Vector{Int32}, ::Int, ::Int) = store

@inline function _kd_is_finite_enc(enc::Vector{CDisk})::Bool
    @inbounds for b in enc
        (isfinite(real(b.m)) && isfinite(imag(b.m)) && isfinite(b.r) && b.r >= 0.0) || return false
    end
    return true
end


@noinline function _kd_load_axis!(
        vals::Vector{Float64}, rads::Vector{Float64}, store, ids::Vector{Int32},
        lo::Int, hi::Int, step::Int, ax::Int32
    )
    k = 0
    @inbounds for i in lo:step:hi
        k += 1
        id = Int(ids[i])
        # Both reads come before the writes, so that the compiler can share them.
        v, r = _kd_store_coord(store, id, ax), _kd_store_rad(store, id, ax)
        vals[k], rads[k] = v, r
    end
    return nothing
end

function _kd_set_box!(T::PackedKDTree, enc::Vector{CDisk})
    ok = length(enc) * 2 == T.rdim
    ok && @inbounds for i in eachindex(enc)
        b = enc[i]
        T.center[2i - 1] = real(b.m)
        T.center[2i] = imag(b.m)
        T.radius[2i - 1] = T.radius[2i] = b.r
        ok &= isfinite(b.m) && isfinite(b.r) && b.r >= 0.0
    end
    T.finite = ok
    return T
end

function _kd_alloc_leaf!(T::PackedKDTree)::Int32
    isempty(T.free_leaves) || return pop!(T.free_leaves)
    push!(T.leaf_axes, (Int32(1), Int32(1)))
    n = length(T.leaf_axes)
    cap = size(T.leaf_pts, 2)
    if n > cap
        pts = Matrix{Int32}(undef, _KD_LEAF, 2cap)
        box = Array{Float64}(undef, _KD_LEAF, 4, 2cap)
        copyto!(pts, T.leaf_pts)
        copyto!(box, T.leaf_box)
        T.leaf_pts = pts
        T.leaf_box = box
    end
    return Int32(n)
end

function _kd_alloc_node!(T::PackedKDTree)::Int32
    isempty(T.free_nodes) || return pop!(T.free_nodes)
    push!(T.nodes, _KDNode(0, 0, 0, 0, 0.0, 0.0))
    push!(T.rebuild_at, Int32(0))
    return Int32(length(T.nodes))
end

# The two axes with the largest spread of ids[lo:hi]: first on eight axes and at most 64
# items, then on everything if those are flat.
@native_nospecializeinfer function _kd_pick_axes(
        T::PackedKDTree, @nospecialize(store), ids::Vector{Int32}, lo::Int, hi::Int, salt::Int
    )::Tuple{Int32, Int32, Float64}
    rdim = T.rdim
    ax1 = Int32(1); ax2 = Int32(min(2, rdim)); sp1 = sp2 = -1.0
    n_axes = min(8, rdim)
    step = max(1, (hi - lo + 1) >> 6)
    while true
        sp1 = sp2 = -1.0
        stride = rdim ÷ n_axes
        for s in 0:(n_axes - 1)
            ax = Int32(mod1(salt + s * stride, rdim))
            _kd_load_axis!(T.vals, T.rads, store, ids, lo, hi, step, ax)
            a = b = @inbounds T.vals[1]
            @inbounds for k in 2:length(lo:step:hi)
                v = T.vals[k]
                a = min(a, v)
                b = max(b, v)
            end
            sp = b - a
            if sp > sp1
                ax2, sp2 = ax1, sp1
                ax1, sp1 = ax, sp
            elseif sp > sp2
                ax2, sp2 = ax, sp
            end
        end
        n_axes == rdim && (sp1 > 0.0 || step == 1) && break
        sp1 > 0.0 && sp2 > 0.0 && break
        n_axes = rdim
        step = 1
    end
    ax1 == ax2 && (ax2 = Int32(mod1(ax1 + 1, rdim)))
    return ax1, ax2, sp1
end

@native_nospecializeinfer function _kd_write_leaf!(
        T::PackedKDTree, @nospecialize(store), ids::Vector{Int32}, lo::Int, hi::Int, u::Int32,
        ax1::Int32, ax2::Int32
    )
    leaf = _kd_alloc_leaf!(T)
    T.leaf_axes[leaf] = (ax1, ax2)
    n = hi - lo + 1
    for (col, ax) in ((1, ax1), (3, ax2))
        _kd_load_axis!(T.vals, T.rads, store, ids, lo, hi, 1, ax)
        @inbounds for i in 1:n
            T.leaf_box[i, col, leaf] = T.vals[i]
            T.leaf_box[i, col + 1, leaf] = T.rads[i]
        end
    end
    @inbounds for i in 1:n
        T.leaf_pts[i, leaf] = ids[lo + i - 1]
    end
    T.nodes[u] = _KDNode(-leaf, Int32(n), Int32(0), Int32(n), 0.0, 0.0)
    T.rebuild_at[u] = Int32(0)
    return nothing
end

# A threshold in the strict gap closest to the median of sorted values that are not all equal.
function _kd_threshold(s::Vector{Float64})
    n = length(s)
    mid = n >> 1
    @inbounds for off in 0:(n - 1), k in (mid - off, mid + off)
        1 <= k < n && s[k] < s[k + 1] || continue
        t = 0.5 * s[k] + 0.5 * s[k + 1]
        return t < s[k + 1] ? t : s[k]
    end
    return NaN
end

# Build the subtree of ids[lo:hi] at node u.
@native_nospecializeinfer function _kd_build!(
        T::PackedKDTree, @nospecialize(store), ids::Vector{Int32}, lo::Int, hi::Int, u::Int32, depth::Int
    )
    n = hi - lo + 1
    ax1, ax2, spread = _kd_pick_axes(T, store, ids, lo, hi, depth + lo)
    n <= _KD_LEAF && return _kd_write_leaf!(T, store, ids, lo, hi, u, ax1, ax2)
    if spread <= 0.0 || depth > 48
        for i in (lo + _KD_LEAF):hi
            push!(T.wide_ids, Int(ids[i]))
        end
        return _kd_write_leaf!(T, store, ids, lo, lo + _KD_LEAF - 1, u, ax1, ax2)
    end
    vals, rads, sample = T.vals, T.rads, T.sample
    _kd_load_axis!(vals, rads, store, ids, lo, hi, 1, ax1)
    n_sample = min(n, 65)
    resize!(sample, n_sample)
    @inbounds for i in 1:n_sample
        sample[i] = vals[1 + div((i - 1) * (n - 1), n_sample - 1)]
    end
    sort!(sample)
    thresh = _kd_threshold(sample)
    if isnan(thresh)
        resize!(sample, 2)
        sample[1], sample[2] = extrema(view(vals, 1:n))
        thresh = _kd_threshold(sample)
    end
    right = empty!(T.swap)
    over = 0.0
    m = lo - 1
    @inbounds for i in 1:n
        id = ids[lo + i - 1]
        d = vals[i] - thresh
        over = max(over, rads[i] - abs(d))
        if d <= 0.0
            m += 1
            ids[m] = id
        else
            push!(right, id)
        end
    end
    copyto!(ids, m + 1, right, 1, length(right))
    left_u = _kd_alloc_node!(T)
    right_u = _kd_alloc_node!(T)
    _kd_build!(T, store, ids, lo, m, left_u, depth + 1)
    _kd_build!(T, store, ids, m + 1, hi, right_u, depth + 1)
    size = T.nodes[left_u].subsize + T.nodes[right_u].subsize
    T.nodes[u] = _KDNode(left_u, right_u, ax1, size, thresh, over)
    # A lopsided split is final until the subtree has grown by half.
    lopsided = 4 * max(m - lo + 1, hi - m) > 3n
    T.rebuild_at[u] = lopsided ? size + max(Int32(32), size >> 1) : Int32(0)
    return nothing
end

# Rebuild the subtree of u with one more item, and return how many items moved to `wide_ids`.
@native_nospecializeinfer @noinline function _kd_rebuild!(
        T::PackedKDTree, @nospecialize(store), u::Int32, id::Int32
    )::Int32
    ids = empty!(T.ids)
    push!(ids, id)
    stack = empty!(T.stack)
    push!(stack, u)
    @inbounds while !isempty(stack)
        v = pop!(stack)
        nd = T.nodes[v]
        if nd.left < 0
            for i in 1:nd.right
                push!(ids, T.leaf_pts[i, -nd.left])
            end
            push!(T.free_leaves, -nd.left)
        else
            push!(stack, nd.left, nd.right)
        end
        v == u || push!(T.free_nodes, v)
    end
    n = length(ids)
    length(T.vals) < n && (resize!(T.vals, n); resize!(T.rads, n))
    _kd_build!(T, _kd_snapshot(store, ids, 1, n), ids, 1, n, u, 0)
    return Int32(n) - T.nodes[u].subsize
end

# Insert the current box under `id`, whose coordinates `store` must already hold.
@native_nospecializeinfer function _kd_insert!(T::PackedKDTree, @nospecialize(store), id::Int)
    T.n_items += 1
    if !T.finite || T.rdim == 0
        push!(T.wide_ids, id)
        return nothing
    end
    p = Int32(id)
    if T.root == 0
        T.root = _kd_alloc_node!(T)
        leaf = _kd_alloc_leaf!(T)
        T.leaf_axes[leaf] = (Int32(1), Int32(min(2, T.rdim)))
        T.nodes[T.root] = _KDNode(-leaf, 0, 0, 0, 0.0, 0.0)
        T.rebuild_at[T.root] = Int32(0)
    end
    nodes = T.nodes
    path = empty!(T.path)
    u = T.root
    target = Int32(0)
    @inbounds while nodes[u].left > 0
        nd = nodes[u]
        d = T.center[nd.axis] - nd.thresh
        size = nd.subsize + Int32(1)
        nodes[u] = _KDNode(nd.left, nd.right, nd.axis, size, nd.thresh, max(nd.max_over, T.radius[nd.axis] - abs(d)))
        push!(path, u)
        child = d <= 0.0 ? nd.left : nd.right
        if target == 0 && size >= 64 && size >= T.rebuild_at[u] && 4 * (nodes[child].subsize + 1) > 3 * size
            target = u
        end
        u = child
    end
    @inbounds if target == 0
        nd = nodes[u]
        if nd.right < _KD_LEAF
            leaf = -nd.left
            n = nd.right + Int32(1)
            ax1, ax2 = T.leaf_axes[leaf]
            T.leaf_pts[n, leaf] = p
            T.leaf_box[n, 1, leaf] = T.center[ax1]
            T.leaf_box[n, 2, leaf] = T.radius[ax1]
            T.leaf_box[n, 3, leaf] = T.center[ax2]
            T.leaf_box[n, 4, leaf] = T.radius[ax2]
            nodes[u] = _KDNode(nd.left, n, Int32(0), n, 0.0, 0.0)
            return nothing
        end
        target = u
    end
    moved = _kd_rebuild!(T, store, target, p)
    moved == 0 && return nothing
    @inbounds for v in path
        v == target && break
        nd = nodes[v]
        nodes[v] = _KDNode(nd.left, nd.right, nd.axis, nd.subsize - moved, nd.thresh, nd.max_over)
    end
    return nothing
end

function _kd_collect_all!(cand::Vector{Int}, T::PackedKDTree)
    empty!(cand)
    if T.root != 0
        stack = empty!(T.stack)
        push!(stack, T.root)
        @inbounds while !isempty(stack)
            nd = T.nodes[pop!(stack)]
            if nd.left < 0
                for i in 1:nd.right
                    push!(cand, Int(T.leaf_pts[i, -nd.left]))
                end
            else
                push!(stack, nd.left, nd.right)
            end
        end
    end
    return append!(cand, T.wide_ids)
end

# All items whose box can meet the current box.
function _kd_candidates!(cand::Vector{Int}, T::PackedKDTree)
    empty!(cand)
    T.finite || return _kd_collect_all!(cand, T)
    c, r = T.center, T.radius
    if T.root != 0
        stack = empty!(T.stack)
        push!(stack, T.root)
        @inbounds while !isempty(stack)
            nd = T.nodes[pop!(stack)]
            while nd.left > 0
                q = c[nd.axis]
                d = q - nd.thresh
                near, far = d <= 0.0 ? (nd.left, nd.right) : (nd.right, nd.left)
                m = (r[nd.axis] + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
                abs(d) <= m && push!(stack, far)
                nd = T.nodes[near]
            end
            leaf = -nd.left
            ax1, ax2 = T.leaf_axes[leaf]
            c1, r1, c2, r2 = c[ax1], r[ax1], c[ax2], r[ax2]
            box = T.leaf_box
            for i in 1:nd.right
                abs(c1 - box[i, 1, leaf]) <= (r1 + box[i, 2, leaf]) * (1.0 + 1.0e-12) + 1.0e-300 || continue
                abs(c2 - box[i, 3, leaf]) <= (r2 + box[i, 4, leaf]) * (1.0 + 1.0e-12) + 1.0e-300 || continue
                push!(cand, Int(T.leaf_pts[i, leaf]))
            end
        end
    end
    append!(cand, T.wide_ids)
    return cand
end

# Spatial proximity only selects candidates. Equality requires containment in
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
    return :undecided
end

# SplitMix64 weights in [1, 2). The differences of linear Weyl sequences collide on
# lattices such as `{±1}^n`.
const _PROJ_SALT_A1 = 0x243f6a8885a308d3
const _PROJ_SALT_B1 = 0x13198a2e03707344
const _PROJ_SALT_A2 = 0xa4093822299f31d0
const _PROJ_SALT_B2 = 0x082efa98ec4e6c89

@inline function _batch_proj_weight(i::Int, salt::UInt64)::Float64
    z = UInt64(i) * 0x9e3779b97f4a7c15 + salt
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return reinterpret(Float64, 0x3ff0000000000000 | (z >> 12))
end

# Interval enclosures of one projection of the boxes: the sum over the coordinates of
# `a Re + b Im`, rounded outwards.
struct _Projection
    center::Vector{Float64}
    magnitude::Vector{Float64}
    radius::Vector{Float64}
end
_Projection(n::Int) = _Projection(zeros(n), zeros(n), zeros(n))

function _project_axes!(P::_Projection, re, im, r_re, r_im, a::Float64, b::Float64)
    center, magnitude, radius = P.center, P.magnitude, P.radius
    @inbounds @simd ivdep for k in eachindex(center, magnitude, radius, re, im, r_re, r_im)
        x, y = a * re[k], b * im[k]
        center[k] += x + y
        magnitude[k] += abs(x) + abs(y)
        radius[k] = muladd(a, r_re[k], muladd(b, r_im[k], radius[k]))
    end
    return nothing
end

function _projection_bounds(P::_Projection, n::Int)
    γ = (4n + 8) * BALL_U
    lo, hi = similar(P.center), similar(P.center)
    @inbounds for k in eachindex(lo)
        r = up(fma(γ, P.magnitude[k], P.radius[k]) * up(1.0 + γ) + up((4n + 8) * nextfloat(0.0)))
        lo[k] = prevfloat(P.center[k] - r)
        hi[k] = nextfloat(P.center[k] + r)
    end
    return lo, hi
end

# The median size of each complex coordinate on at most 64 boxes. Any positive value is sound.
@native_nospecializeinfer function projection_scales(@nospecialize(store), ids::Vector{Int32}, rdim::Int)
    step = cld(length(ids), 64)
    n_sample = length(1:step:length(ids))
    scales = ones(rdim >> 1)
    magnitude, im, radius = (Vector{Float64}(undef, n_sample) for _ in 1:3)
    for i in eachindex(scales)
        _kd_load_axis!(magnitude, radius, store, ids, 1, length(ids), step, Int32(2i - 1))
        _kd_load_axis!(im, radius, store, ids, 1, length(ids), step, Int32(2i))
        @inbounds for k in 1:n_sample
            v = abs(magnitude[k]) + abs(im[k])
            magnitude[k] = isfinite(v) ? v : 0.0
        end
        sort!(magnitude)
        median = magnitude[(n_sample + 1) >> 1]
        scale = median > 0.0 ? median : magnitude[end]
        scale > 0.0 && isfinite(inv(scale)) && (scales[i] = scale)
    end
    return scales
end

"""
    overlapping_boxes(store, ids, scales) -> Vector{Tuple{Int, Int}}

Pairs `(i, j)` with `i < j` of `ids` that contain every pair of intersecting boxes of
`store`. The boxes have two real axes for each entry of `scales`, the real and imaginary part of a
coordinate. `scales` holds the typical size of each coordinate.
"""
@native_nospecializeinfer function overlapping_boxes(@nospecialize(store), ids::Vector{Int32}, scales::Vector{Float64})
    pairs = Tuple{Int, Int}[]
    m, n = length(ids), length(scales)
    m <= 1 && return pairs
    re, im, r_re, r_im = (Vector{Float64}(undef, m) for _ in 1:4)
    P1, P2 = _Projection(m), _Projection(m)
    for i in 1:n
        _kd_load_axis!(re, r_re, store, ids, 1, m, 1, Int32(2i - 1))
        _kd_load_axis!(im, r_im, store, ids, 1, m, 1, Int32(2i))
        s = inv(scales[i])
        _project_axes!(P1, re, im, r_re, r_im, s * _batch_proj_weight(i, _PROJ_SALT_A1), s * _batch_proj_weight(i, _PROJ_SALT_B1))
        _project_axes!(P2, re, im, r_re, r_im, s * _batch_proj_weight(i, _PROJ_SALT_A2), s * _batch_proj_weight(i, _PROJ_SALT_B2))
    end
    lo1, hi1 = _projection_bounds(P1, n)
    lo2, hi2 = _projection_bounds(P2, n)
    bounded(k) = isfinite(lo1[k]) && isfinite(hi1[k]) && isfinite(lo2[k]) && isfinite(hi2[k])
    finite = Int[k for k in 1:m if bounded(k)]
    m - length(finite) > max(64, m >> 4) && return _tree_overlapping_boxes(store, ids, 2n)
    order = finite[sortperm(lo1[finite])]
    active = Int[]
    checks = n_pairs = 0
    @inbounds for k in order
        id, l1, l2, h2 = Int(ids[k]), lo1[k], lo2[k], hi2[k]
        n_pairs + length(active) > length(pairs) && resize!(pairs, 2 * (n_pairs + length(active)))
        kept = 0
        for j in active
            hi1[j] >= l1 || continue
            kept += 1
            active[kept] = j
            pairs[n_pairs + 1] = minmax(Int(ids[j]), id)
            n_pairs += (hi2[j] >= l2) & (h2 >= lo2[j])
        end
        resize!(active, kept)
        push!(active, k)
        checks += kept
        # One projection separates too few boxes, for example on a hyperplane.
        checks > max(65_536, 64 * m) && return _tree_overlapping_boxes(store, ids, 2n)
    end
    resize!(pairs, n_pairs)
    for k in 1:m
        bounded(k) && continue
        for j in 1:m
            (bounded(j) || j < k) && push!(pairs, minmax(Int(ids[j]), Int(ids[k])))
        end
    end
    return pairs
end

@native_nospecializeinfer @noinline function _tree_overlapping_boxes(@nospecialize(store), ids::Vector{Int32}, rdim::Int)
    pairs = Tuple{Int, Int}[]
    index = PackedKDTree(rdim >> 1)
    c, r = zeros(1), zeros(1)
    cand = Int[]
    for (k, id) in enumerate(ids)
        index.finite = true
        for ax in 1:rdim
            _kd_load_axis!(c, r, store, ids, k, k, 1, Int32(ax))
            index.center[ax], index.radius[ax] = c[1], r[1]
            index.finite &= isfinite(c[1]) && isfinite(r[1]) && r[1] >= 0.0
        end
        for j in _kd_candidates!(cand, index)
            push!(pairs, minmax(j, Int(id)))
        end
        _kd_insert!(index, store, Int(id))
    end
    return pairs
end

"""
    distinct_classes(certs) -> (classes, undecided)

Compute which certificates correspond to the same true solution. This is the case if the enclosure of one certificate is contained in the region of uniqueness of the
other. Here, `undecided` are the pairs of certificates that overlap, but for which neither equality nor distinctness could be proven.
"""
function distinct_classes(certs::Vector{SolutionCertificate})
    classes = zeros(Int, length(certs))
    undecided = Tuple{Int, Int}[]
    ids = Int32[k for k in eachindex(certs) if is_certified(certs[k])]
    isempty(ids) && return classes, undecided
    for k in ids
        classes[k] = k
    end
    scales = projection_scales(certs, ids, 2 * length(certs[ids[1]].enclosure))
    for (i, j) in overlapping_boxes(certs, ids, scales)
        # A pair inside one class can neither join classes nor stay undecided.
        uf_find(classes, i) == uf_find(classes, j) && continue
        relation = @inbounds _certificate_relation(certs[i], certs[j])
        if relation === :same
            uf_union!(classes, i, j)
        elseif relation === :undecided
            push!(undecided, (i, j))
        end
    end
    for k in ids
        classes[k] = uf_find(classes, k)
    end
    filter!(p -> classes[p[1]] != classes[p[2]], undecided)
    return classes, sort!(undecided)
end
distinct_classes(certs::AbstractVector{SolutionCertificate}) = distinct_classes(collect(SolutionCertificate, certs))
