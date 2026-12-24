export UniquePoints, search_in_radius, add!, unique_points, multiplicities

# Overflow/underflow-safe Euclidean distance with normal-range fast path.
@noinline function _point_distance_safe(x, y)
    d = 0.0
    @inbounds for (a, b) in zip(x, y)
        d = hypot(d, abs(float(a) - float(b)))
    end
    d
end

function _point_distance(x, y)
    s = 0.0
    @inbounds for (a, b) in zip(x, y)
        d = float(a) - float(b)
        s += abs2(d)
    end
    1e-290 < s < 1e290 && return sqrt(s)
    if s == 0.0
        @inbounds for (a, b) in zip(x, y)
            float(a) == float(b) || return _point_distance_safe(x, y)
        end
        return 0.0
    end
    _point_distance_safe(x, y)
end

@noinline function _col_distance_euclid_safe(x::AbstractVector, data::Matrix{T}, k::Int) where {T}
    d = 0.0
    n = size(data, 1)
    @inbounds for j = 1:n
        d = hypot(d, abs(float(x[j]) - float(data[j, k])))
    end
    d
end

@inline function _col_distance_euclid(x::AbstractVector, data::Matrix{T}, k::Int) where {T}
    s = 0.0
    n = size(data, 1)
    @inbounds for j = 1:n
        d = float(x[j]) - float(data[j, k])
        s += abs2(d)
    end
    1e-290 < s < 1e290 && return sqrt(s)
    if s == 0.0
        @inbounds for j = 1:n
            float(x[j]) == float(data[j, k]) || return _col_distance_euclid_safe(x, data, k)
        end
        return 0.0
    end
    _col_distance_euclid_safe(x, data, k)
end

@inline function _euclid_within_slab(x::AbstractVector, data::Matrix{T}, k::Int, r::Float64)::Bool where {T}
    if 1e-145 < r < 1e145
        r2 = r * r
        r2_exit = nextfloat(r2)
        s = 0.0
        n = size(data, 1)
        @inbounds for j = 1:n
            d = float(x[j]) - float(data[j, k])
            s += abs2(d)
            s > r2_exit && return false
        end
        return s <= r2 || sqrt(s) <= r
    elseif r == 0.0
        n = size(data, 1)
        @inbounds for j = 1:n
            float(x[j]) == float(data[j, k]) || return false
        end
        return true
    end
    _col_distance_euclid_safe(x, data, k) <= r
end

@inline _col_distance(x::AbstractVector, data::Matrix{T}, k::Int, ::typeof(_point_distance)) where {T} =
    _col_distance_euclid(x, data, k)
@inline _col_distance(x::AbstractVector, data::Matrix{T}, k::Int, dist::D) where {T,D} =
    Float64(dist(x, @view(data[:, k])))

@noinline function _pair_distance_euclid_safe(data::Matrix{T}, k1::Int, k2::Int) where {T}
    d = 0.0
    n = size(data, 1)
    @inbounds for j = 1:n
        d = hypot(d, abs(float(data[j, k1]) - float(data[j, k2])))
    end
    d
end

@inline function _pair_distance_euclid(data::Matrix{T}, k1::Int, k2::Int) where {T}
    s = 0.0
    n = size(data, 1)
    @inbounds for j = 1:n
        d = float(data[j, k1]) - float(data[j, k2])
        s += abs2(d)
    end
    1e-290 < s < 1e290 && return sqrt(s)
    if s == 0.0
        @inbounds for j = 1:n
            float(data[j, k1]) == float(data[j, k2]) || return _pair_distance_euclid_safe(data, k1, k2)
        end
        return 0.0
    end
    _pair_distance_euclid_safe(data, k1, k2)
end

@inline _pair_distance(data::Matrix{T}, k1::Int, k2::Int, ::typeof(_point_distance)) where {T} =
    _pair_distance_euclid(data, k1, k2)
@inline _pair_distance(data::Matrix{T}, k1::Int, k2::Int, dist::D) where {T,D} =
    Float64(dist(@view(data[:, k1]), @view(data[:, k2])))

const _VT_LEAF_CAP = 16
const _KDCoordScalar = Union{Base.BitInteger,Base.IEEEFloat}
_kd_eligible(::Type{T}) where {T} = T <: Union{_KDCoordScalar,Complex{<:_KDCoordScalar}}

@inline function _kd_query_coord(x::AbstractVector, ax::Int32, ::Val{true})::Float64
    a = Int(ax)
    z = @inbounds x[(a + 1) >> 1]
    isodd(a) ? Float64(real(z)) : Float64(imag(z))
end
@inline _kd_query_coord(x::AbstractVector, ax::Int32, ::Val{false})::Float64 =
    Float64(real(@inbounds x[Int(ax)]))

"""
    UniquePoints(example, id; distance = ..., triangle_inequality = nothing, group_action = nothing)

Create an empty set for numerical point searches.
- For the default Euclidean distance on standard numeric types, searches are backed by
  the unified cache-friendly `PackedKDTree` (`O(log N)` queries, 2-coordinate leaf
  filtering, gap-aware splits, and `α = 3/4` scapegoat rebalancing).
- For custom metrics with `triangle_inequality = true` (or arbitrary-precision types),
  searches are backed by an optimized slab-allocated metric `VoronoiTree` with cached
  leaf pivot-distance triangle-inequality filtering.
- Pass `triangle_inequality = false` for custom distances that do not satisfy the
  triangle inequality (uses linear scan).
- By default, a custom distance is tested on a few points. If the triangle inequality fails
  for one of them, the search uses the linear scan. The test cannot prove the inequality.
  Pass `triangle_inequality = false` if you are not sure.
- With `group_action = g` or `group_actions = (g₁, g₂, …)`, points in the same orbit are
  equal. Each function maps a point to one point or to several points. The orbits belong to
  the group that the functions generate. A `SymmetryGroup` is also possible, but its
  functions must not depend on parameters.

The example determines the dimension and coordinate type. The identifier determines the
type of the labels. Use root certificates when you need proof of equality.
"""
mutable struct UniquePoints{T,I,D}
    const dim::Int
    n_pts::Int
    data::Matrix{T}
    const ids::Vector{I}
    const origin::Vector{T}
    const distance::D
    const use_tree::Bool
    const group::Union{Nothing,SymmetryGroup}
    # Unified PackedKDTree for default Euclidean metric (`nothing` for custom metrics / linear scan)
    const kd::Union{Nothing,PackedKDTree}
    # Slab-allocated metric VoronoiTree fields (populated ONLY for custom metrics with triangle_inequality)
    root::Int32
    n_nodes::Int32
    const left::Vector{Int32}
    const right::Vector{Int32}
    const pivot::Vector{Int32}
    const radius::Vector{Float64}
    const subsize::Vector{Int32}
    const rebuild_at::Vector{Int32}
    const leaf_slot::Vector{Int32}
    leaf_pts::Matrix{Int32}
    leaf_pdist::Matrix{Float64}
    const leaf_len::Vector{Int32}
    n_leaves::Int32
    const free_nodes::Vector{Int32}
    const free_leaves::Vector{Int32}
    # Preallocated VoronoiTree traversal & rebuild scratch
    const search_stack::Vector{Int32}
    const search_dists::Vector{Float64}
    const path_nodes::Vector{Int32}
    const path_dists::Vector{Float64}
    const rebuild_buf::Vector{Int32}
    const tmp_l::Vector{Int32}
    const tmp_r::Vector{Int32}
    const tmp_dl::Vector{Float64}
    const tmp_dr::Vector{Float64}
end

# Look for a violation of d(a, c) <= d(a, b) + d(b, c). Without this inequality the tree search
# would skip points that are close to the query. Random points alone are not sufficient: for
# squared distances the inequality fails if b lies between a and c.
function _seems_triangle_inequality(distance, x::AbstractVector{T}) where {T}
    distance === _point_distance && return true
    S = T <: Complex ? ComplexF64 : Float64
    rng = Random.Xoshiro(0x747269)
    draw() = randn(rng, S, length(x))
    holds(a, b, c) = distance(a, c) <= (distance(a, b) + distance(b, c)) * (1 + 1e-10)
    for scale in (1.0, 1e-3, 1e3), _ in 1:4
        a, b, v = scale .* draw(), scale .* draw(), scale .* draw()
        y = S.(x) .+ v
        holds(a, b, v) && holds(a, 2 .* a, 4 .* a) && holds(S.(x), y, y .+ v) || return false
    end
    true
end

function UniquePoints(x::AbstractVector{T}, id::I; distance = _point_distance,
        triangle_inequality::Union{Nothing,Bool} = nothing,
        group_action = nothing, group_actions = group_action) where {T<:Number,I}
    isnothing(id) && throw(ArgumentError("nothing is reserved for an unsuccessful search"))
    isnothing(triangle_inequality) &&
        (triangle_inequality = _seems_triangle_inequality(distance, x))
    group = _normalize_symmetry(group_actions)
    isnothing(group) || !any(group.is_param_dependent) ||
        throw(ArgumentError("the group action must not depend on parameters"))
    dim = length(x)
    cap_pts = 16
    use_kd = triangle_inequality && (distance === _point_distance) && _kd_eligible(T)
    use_vt = triangle_inequality && !use_kd
    kd = use_kd ? PackedKDTree(dim; is_complex = (T <: Complex), has_radii = false, cap_items = 64) : nothing
    lp = use_vt ? Matrix{Int32}(undef, _VT_LEAF_CAP, 4) : Matrix{Int32}(undef, 0, 0)
    lpd = use_vt ? Matrix{Float64}(undef, _VT_LEAF_CAP, 4) : Matrix{Float64}(undef, 0, 0)
    UniquePoints{T,I,typeof(distance)}(
        dim, 0,
        Matrix{T}(undef, dim, cap_pts),
        I[], zeros(T, dim), distance, triangle_inequality, group,
        kd,
        Int32(0), Int32(0),
        Int32[], Int32[], Int32[], Float64[], Int32[], Int32[], Int32[],
        lp, lpd, Int32[], Int32(0),
        Int32[], Int32[],
        Int32[], Float64[], Int32[], Float64[], Int32[], Int32[], Int32[],
        Float64[], Float64[],
    )
end

Base.length(P::UniquePoints) = P.n_pts
Base.broadcastable(P::UniquePoints) = Ref(P)
Base.show(io::IO, P::UniquePoints) =
    print(io, "UniquePoints with ", length(P), " ", _plural("point", length(P)))

function Base.empty!(P::UniquePoints)
    P.n_pts = 0
    empty!(P.ids)
    P.kd !== nothing && empty!(P.kd)
    P.root = Int32(0)
    P.n_nodes = Int32(0)
    empty!(P.left); empty!(P.right); empty!(P.pivot)
    empty!(P.radius); empty!(P.subsize); empty!(P.rebuild_at); empty!(P.leaf_slot)
    empty!(P.leaf_len); P.n_leaves = Int32(0)
    empty!(P.free_nodes); empty!(P.free_leaves)
    P
end

@inline function _check_point(P::UniquePoints, x)
    length(x) == P.dim || throw(DimensionMismatch("invalid point dimension"))
    all(isfinite, x) || throw(ArgumentError("coordinates must be finite"))
end

@inline function _vt_store_point!(P::UniquePoints{T,I}, x::AbstractVector, id::I)::Int32 where {T,I}
    idx = P.n_pts + 1
    cap = size(P.data, 2)
    if idx > cap
        new_cap = max(cap * 2, 16)
        new_data = Matrix{T}(undef, P.dim, new_cap)
        if P.dim > 0 && P.n_pts > 0
            @inbounds copyto!(new_data, 1, P.data, 1, P.dim * P.n_pts)
        end
        P.data = new_data
    end
    data = P.data
    @inbounds for j = 1:P.dim
        v = convert(T, x[j])
        isfinite(v) || throw(ArgumentError("coordinates must be finite"))
        data[j, idx] = v
    end
    push!(P.ids, id)
    P.n_pts = idx
    Int32(idx)
end

##########################################################################
## Default Euclidean Path: Unified `PackedKDTree`
##########################################################################

@inline function _kd_scan_leaf_point(P::UniquePoints{T,I}, kd::PackedKDTree, ls::Int32,
        len::Int, x::AbstractVector, r::Float64, r_filt::Float64) where {T,I}
    is_c = Val(T <: Complex)
    @inbounds begin
        ax1 = kd.leaf_ax1[ls]; ax2 = kd.leaf_ax2[ls]
        c1 = _kd_query_coord(x, ax1, is_c)
        c2 = _kd_query_coord(x, ax2, is_c)
        lc1 = kd.leaf_c1; lc2 = kd.leaf_c2; lpts = kd.leaf_pts
        data = P.data; ids = P.ids
        for i = 1:len
            if abs(c1 - lc1[i, ls]) <= r_filt && abs(c2 - lc2[i, ls]) <= r_filt
                pk = Int(lpts[i, ls])
                _euclid_within_slab(x, data, pk, r) && return ids[pk]
            end
        end
    end
    nothing
end

@noinline function _kd_drain_point_search(P::UniquePoints{T,I}, kd::PackedKDTree,
        x::AbstractVector, r::Float64, r_filt::Float64) where {T,I}
    is_c = Val(T <: Complex)
    nodes = kd.nodes
    st = kd.stack
    @inbounds while !isempty(st)
        u = pop!(st)
        while true
            nd = nodes[u]
            if nd.left < Int32(0)
                hit = _kd_scan_leaf_point(P, kd, -nd.left, Int(nd.right), x, r, r_filt)
                hit === nothing || return hit
                break
            else
                q = _kd_query_coord(x, nd.axis, is_c)
                δ = q - nd.thresh
                m = r == 0.0 ? 0.0 : (r * (1.0 + 1e-12) + 4.0 * eps(max(abs(q), abs(nd.thresh))) + 1e-300)
                if δ <= 0.0
                    -δ <= m && push!(st, nd.right)
                    u = nd.left
                else
                    δ <= m && push!(st, nd.left)
                    u = nd.right
                end
            end
        end
    end
    nothing
end

function _kd_search_point(P::UniquePoints{T,I}, kd::PackedKDTree,
        x::AbstractVector, r::Float64) where {T,I}
    r_filt = r == 0.0 ? 0.0 : r * (1.0 + 1e-12) + 1e-300
    if kd.root != Int32(0)
        is_c = Val(T <: Complex)
        nodes = kd.nodes
        st = kd.stack; empty!(st)
        u = kd.root
        @inbounds while true
            nd = nodes[u]
            if nd.left < Int32(0)
                hit = _kd_scan_leaf_point(P, kd, -nd.left, Int(nd.right), x, r, r_filt)
                hit === nothing || return hit
                break
            else
                q = _kd_query_coord(x, nd.axis, is_c)
                δ = q - nd.thresh
                m = r == 0.0 ? 0.0 : (r * (1.0 + 1e-12) + 4.0 * eps(max(abs(q), abs(nd.thresh))) + 1e-300)
                if δ <= 0.0
                    -δ <= m && push!(st, nd.right)
                    u = nd.left
                else
                    δ <= m && push!(st, nd.left)
                    u = nd.right
                end
            end
        end
        if !isempty(st)
            hit2 = _kd_drain_point_search(P, kd, x, r, r_filt)
            hit2 === nothing || return hit2
        end
    end
    if !isempty(kd.wide_ids)
        data = P.data; ids = P.ids
        @inbounds for pk in kd.wide_ids
            _euclid_within_slab(x, data, pk, r) && return ids[pk]
        end
    end
    nothing
end

# Fused single-descent search-and-insert for Euclidean `UniquePoints` backed by `PackedKDTree`.
function _kd_add_point!(P::UniquePoints{T,I}, kd::PackedKDTree,
        x::AbstractVector, id::I, r::Float64) where {T,I}
    if kd.n_items == 0
        idx = _vt_store_point!(P, x, id)
        _kd_insert_id!(kd, P.data, Int(idx))
        return (id, true)
    end
    if kd.root == Int32(0)
        data = P.data; ids = P.ids
        @inbounds for pk in kd.wide_ids
            _euclid_within_slab(x, data, pk, r) && return (ids[pk], false)
        end
        idx = _vt_store_point!(P, x, id)
        _kd_insert_id!(kd, P.data, Int(idx))
        return (id, true)
    end

    r_filt = r == 0.0 ? 0.0 : r * (1.0 + 1e-12) + 1e-300
    is_c = Val(T <: Complex)
    nodes = kd.nodes
    st = kd.stack; pu = kd.path_u; pl = kd.path_left
    empty!(st); empty!(pu); empty!(pl)
    u = kd.root
    @inbounds while true
        nd = nodes[u]
        nd.left < Int32(0) && break
        q = _kd_query_coord(x, nd.axis, is_c)
        δ = q - nd.thresh
        m = r == 0.0 ? 0.0 : (r * (1.0 + 1e-12) + 4.0 * eps(max(abs(q), abs(nd.thresh))) + 1e-300)
        go_l = δ <= 0.0
        push!(pu, u); push!(pl, go_l)
        if go_l
            -δ <= m && push!(st, nd.right)
            u = nd.left
        else
            δ <= m && push!(st, nd.left)
            u = nd.right
        end
    end

    nd_leaf = @inbounds nodes[u]
    ls = -nd_leaf.left
    len = Int(nd_leaf.right)
    hit = _kd_scan_leaf_point(P, kd, ls, len, x, r, r_filt)
    hit === nothing || return (hit, false)
    if !isempty(st)
        hit2 = _kd_drain_point_search(P, kd, x, r, r_filt)
        hit2 === nothing || return (hit2, false)
    end
    if !isempty(kd.wide_ids)
        data = P.data; ids = P.ids
        @inbounds for pk in kd.wide_ids
            _euclid_within_slab(x, data, pk, r) && return (ids[pk], false)
        end
    end

    new_idx = _vt_store_point!(P, x, id)
    # If storing `x` into narrower floating-point storage rounded coordinates, route using stored values.
    if !(T === Float64 || T === ComplexF64 || eltype(x) === T)
        _kd_insert_id!(kd, P.data, Int(new_idx))
        return (id, true)
    end
    kd.n_items += 1
    scapegoat = Int32(0)
    @inbounds for i in eachindex(pu)
        anc = pu[i]
        nd = nodes[anc]
        nsz = nd.subsize + Int32(1)
        nodes[anc] = _KDNode(nd.left, nd.right, nd.axis, nsz, nd.thresh, nd.max_over)
        if scapegoat == Int32(0) && nsz >= Int32(64) && nsz >= kd.rebuild_at[anc]
            child_sz = (pl[i] ? nodes[nd.left].subsize : nodes[nd.right].subsize) + Int32(1)
            if child_sz * Int32(4) > nsz * Int32(3)
                scapegoat = anc
            end
        end
    end
    if len < _KD_LEAF
        nl = len + 1
        @inbounds begin
            ax1 = kd.leaf_ax1[ls]; ax2 = kd.leaf_ax2[ls]
            kd.leaf_pts[nl, ls] = new_idx
            kd.leaf_c1[nl, ls] = _kd_store_coord(P.data, Int(new_idx), ax1)
            kd.leaf_c2[nl, ls] = _kd_store_coord(P.data, Int(new_idx), ax2)
            nodes[u] = _KDNode(-ls, Int32(nl), Int32(0), Int32(nl), 0.0, 0.0)
        end
    else
        if !_kd_split_leaf!(kd, P.data, u, new_idx)
            _kd_adjust_path_subsize!(kd, pu, Int32(0), Int32(1))
        end
    end
    if scapegoat != Int32(0)
        moved = _kd_rebuild_subtree!(kd, P.data, scapegoat)
        _kd_adjust_path_subsize!(kd, pu, scapegoat, moved)
    end
    (id, true)
end

##########################################################################
## Custom Metric Fallback: Optimized Slab-Allocated `VoronoiTree`
## (Used ONLY when a custom non-Euclidean metric with `triangle_inequality = true`
## or an arbitrary-precision coordinate type is supplied to `UniquePoints`.)
##########################################################################

@inline function _vt_alloc_leaf_slot!(P::UniquePoints)::Int32
    if !isempty(P.free_leaves)
        s = pop!(P.free_leaves)
        @inbounds P.leaf_len[s] = Int32(0)
        return s
    end
    s = P.n_leaves + Int32(1)
    cap = size(P.leaf_pts, 2)
    if s > cap
        new_cap = max(cap * 2, 8)
        n_copy = _VT_LEAF_CAP * Int(P.n_leaves)
        new_lp = Matrix{Int32}(undef, _VT_LEAF_CAP, new_cap)
        new_pd = Matrix{Float64}(undef, _VT_LEAF_CAP, new_cap)
        if n_copy > 0
            @inbounds copyto!(new_lp, 1, P.leaf_pts, 1, n_copy)
            @inbounds copyto!(new_pd, 1, P.leaf_pdist, 1, n_copy)
        end
        P.leaf_pts = new_lp
        P.leaf_pdist = new_pd
    end
    push!(P.leaf_len, Int32(0))
    P.n_leaves = s
    s
end

@inline function _vt_alloc_node!(P::UniquePoints, piv::Int32, rad::Float64,
        sz::Int32, lslot::Int32)::Int32
    if !isempty(P.free_nodes)
        u = pop!(P.free_nodes)
        @inbounds begin
            P.left[u] = Int32(0)
            P.right[u] = Int32(0)
            P.pivot[u] = piv
            P.radius[u] = rad
            P.subsize[u] = sz
            P.rebuild_at[u] = Int32(max(2 * _VT_LEAF_CAP, Int(sz) + max(Int(sz) >> 2, _VT_LEAF_CAP)))
            P.leaf_slot[u] = lslot
        end
        return u
    end
    u = P.n_nodes + Int32(1)
    push!(P.left, Int32(0))
    push!(P.right, Int32(0))
    push!(P.pivot, piv)
    push!(P.radius, rad)
    push!(P.subsize, sz)
    push!(P.rebuild_at, Int32(max(2 * _VT_LEAF_CAP, Int(sz) + max(Int(sz) >> 2, _VT_LEAF_CAP))))
    push!(P.leaf_slot, lslot)
    P.n_nodes = u
    u
end

# 2-pass farthest-point pivot selection over `pts[lo:hi]`.
# Always returns distinct pivots `p_l != p_r` whenever `lo < hi` (even on degenerate metrics).
@inline function _vt_pick_pivots(P::UniquePoints, pts::Vector{Int32}, lo::Int, hi::Int)
    data, dist = P.data, P.distance
    @inbounds begin
        p0 = Int(pts[lo])
        p_l = p0
        best = -1.0
        for i = (lo + 1):hi
            pk = Int(pts[i])
            d = _pair_distance(data, p0, pk, dist)
            if d > best
                best = d
                p_l = pk
            end
        end
        p_r = p_l
        best = -1.0
        for i = lo:hi
            pk = Int(pts[i])
            pk == p_l && continue
            d = _pair_distance(data, p_l, pk, dist)
            if d > best
                best = d
                p_r = pk
            end
        end
        if p_r == p_l && lo < hi
            p_r = Int(pts[lo]) == p_l ? Int(pts[lo + 1]) : Int(pts[lo])
        end
    end
    Int32(p_l), Int32(p_r)
end

# Split full leaf `u` (which has `_VT_LEAF_CAP` points) + `new_idx` into two child leaves.
@noinline function _vt_split_leaf!(P::UniquePoints, u::Int32, new_idx::Int32)
    slot = Int(P.leaf_slot[u])
    lp = P.leaf_pts
    n_old = Int(P.leaf_len[slot])
    buf = P.rebuild_buf
    resize!(buf, n_old + 1)
    @inbounds for i = 1:n_old
        buf[i] = lp[i, slot]
    end
    @inbounds buf[n_old + 1] = new_idx

    p_l, p_r = _vt_pick_pivots(P, buf, 1, n_old + 1)
    data, dist = P.data, P.distance
    tl, tr = P.tmp_l, P.tmp_r
    tdl, tdr = P.tmp_dl, P.tmp_dr
    empty!(tl); empty!(tr); empty!(tdl); empty!(tdr)
    rad_l = 0.0
    rad_r = 0.0
    @inbounds for i = 1:(n_old + 1)
        pk = buf[i]
        if pk == p_l
            push!(tl, pk); push!(tdl, 0.0)
        elseif pk == p_r
            push!(tr, pk); push!(tdr, 0.0)
        else
            dl = _pair_distance(data, Int(pk), Int(p_l), dist)
            dr = _pair_distance(data, Int(pk), Int(p_r), dist)
            # Break exact ties evenly (preserves Voronoi bisector invariant `d(p, own) <= d(p, other)`
            # while preventing O(N) chains on discrete/equidistant metrics).
            if dl < dr || (dl == dr && length(tl) <= length(tr))
                push!(tl, pk); push!(tdl, dl)
                dl > rad_l && (rad_l = dl)
            else
                push!(tr, pk); push!(tdr, dr)
                dr > rad_r && (rad_r = dr)
            end
        end
    end

    # Reuse `slot` for left child; allocate new leaf slot for right child.
    slot_l = Int32(slot)
    slot_r = _vt_alloc_leaf_slot!(P)
    lp = P.leaf_pts
    lpd = P.leaf_pdist
    nl, nr = length(tl), length(tr)
    @inbounds begin
        P.leaf_len[slot_l] = Int32(nl)
        for i = 1:nl
            lp[i, slot_l] = tl[i]
            lpd[i, slot_l] = tdl[i]
        end
        P.leaf_len[slot_r] = Int32(nr)
        for i = 1:nr
            lp[i, slot_r] = tr[i]
            lpd[i, slot_r] = tdr[i]
        end
    end
    c_l = _vt_alloc_node!(P, p_l, rad_l, Int32(nl), slot_l)
    c_r = _vt_alloc_node!(P, p_r, rad_r, Int32(nr), slot_r)
    @inbounds begin
        P.left[u] = c_l
        P.right[u] = c_r
        P.leaf_slot[u] = Int32(0)
        P.rebuild_at[u] = Int32(2 * _VT_LEAF_CAP)
    end
    nothing
end

# Collect all point indices in subtree `u`, freeing descendant nodes (not `u` itself) and all leaf slots.
function _vt_collect_and_free!(P::UniquePoints, u::Int32)
    buf = P.rebuild_buf
    st = P.search_stack
    empty!(buf)
    empty!(st)
    push!(st, u)
    lp = P.leaf_pts
    @inbounds while !isempty(st)
        v = pop!(st)
        ls = P.leaf_slot[v]
        if ls != Int32(0)
            len = Int(P.leaf_len[ls])
            for i = 1:len
                push!(buf, lp[i, ls])
            end
            push!(P.free_leaves, ls)
        else
            push!(st, P.left[v])
            push!(st, P.right[v])
        end
        v != u && push!(P.free_nodes, v)
    end
    buf
end

# Recursively build a balanced Voronoi subtree over `pts[lo:hi]` into `target_node`
# (if `target_node != 0`, reuses `target_node` and preserves its existing `pivot[target_node]`
# so the parent's Voronoi bisector invariant remains exact!).
function _vt_build_subtree!(P::UniquePoints, pts::Vector{Int32}, lo::Int, hi::Int,
        target_node::Int32, fixed_piv::Int32)::Int32
    cnt = hi - lo + 1
    data, dist = P.data, P.distance
    if cnt <= _VT_LEAF_CAP
        lslot = _vt_alloc_leaf_slot!(P)
        lp = P.leaf_pts
        lpd = P.leaf_pdist
        piv = fixed_piv != Int32(0) ? fixed_piv : @inbounds(pts[lo])
        rad = 0.0
        @inbounds begin
            P.leaf_len[lslot] = Int32(cnt)
            for k = 1:cnt
                pk = pts[lo + k - 1]
                lp[k, lslot] = pk
                if pk == piv
                    lpd[k, lslot] = 0.0
                else
                    d = _pair_distance(data, Int(pk), Int(piv), dist)
                    lpd[k, lslot] = d
                    d > rad && (rad = d)
                end
            end
        end
        if target_node != Int32(0)
            @inbounds begin
                P.left[target_node] = Int32(0)
                P.right[target_node] = Int32(0)
                P.pivot[target_node] = piv
                P.radius[target_node] = rad
                P.subsize[target_node] = Int32(cnt)
                P.leaf_slot[target_node] = lslot
            end
            return target_node
        end
        return _vt_alloc_node!(P, piv, rad, Int32(cnt), lslot)
    end

    p_l, p_r = _vt_pick_pivots(P, pts, lo, hi)
    tl, tr = P.tmp_l, P.tmp_r
    empty!(tl); empty!(tr)
    @inbounds for i = lo:hi
        pk = pts[i]
        if pk == p_l
            push!(tl, pk)
        elseif pk == p_r
            push!(tr, pk)
        else
            dl = _pair_distance(data, Int(pk), Int(p_l), dist)
            dr = _pair_distance(data, Int(pk), Int(p_r), dist)
            if dl < dr || (dl == dr && length(tl) <= length(tr))
                push!(tl, pk)
            else
                push!(tr, pk)
            end
        end
    end
    nl = length(tl)
    nr = length(tr)
    if nl == 0 || nr == 0
        # Defensive guard against non-finite/degenerate custom metrics returning NaN
        half = cnt >> 1
        nl = half
        nr = cnt - half
    else
        @inbounds begin
            for i = 1:nl; pts[lo + i - 1] = tl[i]; end
            for i = 1:nr; pts[lo + nl + i - 1] = tr[i]; end
        end
    end
    mid = lo + nl - 1

    piv = fixed_piv != Int32(0) ? fixed_piv : p_l
    rad = 0.0
    @inbounds for i = lo:hi
        pk = pts[i]
        pk == piv && continue
        d = _pair_distance(data, Int(pk), Int(piv), dist)
        d > rad && (rad = d)
    end

    u = if target_node != Int32(0)
        @inbounds begin
            P.pivot[target_node] = piv
            P.radius[target_node] = rad
            P.subsize[target_node] = Int32(cnt)
            P.rebuild_at[target_node] = Int32(cnt + max(cnt >> 2, _VT_LEAF_CAP))
            P.leaf_slot[target_node] = Int32(0)
        end
        target_node
    else
        _vt_alloc_node!(P, piv, rad, Int32(cnt), Int32(0))
    end
    c_l = _vt_build_subtree!(P, pts, lo, mid, Int32(0), p_l)
    c_r = _vt_build_subtree!(P, pts, mid + 1, hi, Int32(0), p_r)
    @inbounds begin
        P.left[u] = c_l
        P.right[u] = c_r
    end
    u
end

@noinline function _vt_rebuild_subtree!(P::UniquePoints, u::Int32)
    piv_keep = @inbounds P.pivot[u]
    pts = _vt_collect_and_free!(P, u)
    _vt_build_subtree!(P, pts, 1, length(pts), u, piv_keep)
    nothing
end

@inline function _vt_can_prune(d_far::Float64, d_near::Float64, rad_far::Float64, r::Float64)::Bool
    (isfinite(d_far) && isfinite(d_near) && isfinite(rad_far)) || return false
    r_safe = r + 1e-12 * max(r, max(d_near, max(d_far, rad_far))) + 1e-300
    (d_far - rad_far > r_safe) || (0.5 * (d_far - d_near) > r_safe)
end

# Triangle-inequality-filtered leaf scan: skips evaluating `dist(x, pk)` whenever
# `|d(x, piv) - d(pk, piv)| > r_slack`.
@inline function _vt_scan_leaf(P::UniquePoints{T,I}, ls::Int32, d_piv::Float64,
        x::AbstractVector, r::Float64) where {T,I}
    lp = P.leaf_pts
    lpd = P.leaf_pdist
    data, dist, ids = P.data, P.distance, P.ids
    len = @inbounds Int(P.leaf_len[ls])
    dp_fin = isfinite(d_piv)
    @inbounds for i = 1:len
        dp = lpd[i, ls]
        if dp_fin && isfinite(dp)
            r_slack = r + 1e-12 * max(r, max(d_piv, dp)) + 1e-300
            abs(d_piv - dp) > r_slack && continue
        end
        pk = Int(lp[i, ls])
        _col_distance(x, data, pk, dist) <= r && return ids[pk]
    end
    nothing
end

# Drain remaining unpruned subtrees on `(P.search_stack, P.search_dists)` looking for a match within `r`.
@noinline function _vt_drain_search(P::UniquePoints{T,I}, x::AbstractVector, r::Float64) where {T,I}
    st = P.search_stack
    sd = P.search_dists
    data, dist, ids = P.data, P.distance, P.ids
    left, right, pivot, radius, leaf_slot = P.left, P.right, P.pivot, P.radius, P.leaf_slot
    @inbounds while !isempty(st)
        u = pop!(st)
        du = pop!(sd)
        ls = leaf_slot[u]
        if ls != Int32(0)
            hit = _vt_scan_leaf(P, ls, du, x, r)
            hit === nothing || return hit
            continue
        end
        pu = pivot[u]
        lc = left[u]; rc = right[u]
        pl = pivot[lc]; pr = pivot[rc]
        dl = pl == pu ? du : _col_distance(x, data, Int(pl), dist)
        dl <= r && return ids[pl]
        dr = pr == pu ? du : _col_distance(x, data, Int(pr), dist)
        dr <= r && return ids[pr]
        if dl <= dr
            if !_vt_can_prune(dr, dl, radius[rc], r)
                push!(st, rc); push!(sd, dr)
            end
            r_l = r + 1e-12 * max(r, max(dl, radius[lc])) + 1e-300
            if !(isfinite(dl) && isfinite(radius[lc]) && dl - radius[lc] > r_l)
                push!(st, lc); push!(sd, dl)
            end
        else
            if !_vt_can_prune(dl, dr, radius[lc], r)
                push!(st, lc); push!(sd, dl)
            end
            r_r = r + 1e-12 * max(r, max(dr, radius[rc])) + 1e-300
            if !(isfinite(dr) && isfinite(radius[rc]) && dr - radius[rc] > r_r)
                push!(st, rc); push!(sd, dr)
            end
        end
    end
    nothing
end

##########################################################################
## Public API (`search_in_radius`, `add!`, `unique_points`, `multiplicities`)
##########################################################################

# Search for the other points in the orbit of `x`. A real set contains no complex points.
function _search_orbit(P::UniquePoints{T,I}, x::AbstractVector, radius::Real) where {T,I}
    group = P.group::SymmetryGroup
    orbit = AbstractVector[x]
    k = 1
    while k <= length(orbit)
        for g in group.generators
            raw = g(orbit[k])
            for y in (raw isa AbstractVector{<:Number} ? (raw,) : raw)
                _check_point(P, y)
                tol = max(1e-14, 1e-10 * Float64(P.distance(y, P.origin)))
                any(z -> P.distance(y, z) <= tol, orbit) && continue
                if !(T <: Real) || all(isreal, y)
                    id = _search_point(P, y, radius)
                    isnothing(id) || return id
                end
                length(orbit) < group.max_orbit || throw(ArgumentError(
                    "the orbit of a point has more than $(group.max_orbit) points"))
                push!(orbit, y)
            end
        end
        k += 1
    end
    nothing
end

"""
Return a label within the specified radius, or nothing if there is no match.
With a group action, also search for the other points in the orbit.
"""
function search_in_radius(P::UniquePoints, x::AbstractVector, radius::Real)
    id = _search_point(P, x, radius)
    isnothing(id) && !isnothing(P.group) && P.n_pts > 0 ? _search_orbit(P, x, radius) : id
end

function _search_point(P::UniquePoints{T,I,D}, x::AbstractVector, radius::Real) where {T,I,D}
    _check_point(P, x)
    r = Float64(radius)
    isfinite(r) && r >= 0.0 || throw(ArgumentError("invalid radius"))
    P.n_pts == 0 && return nothing
    if D === typeof(_point_distance) && P.kd !== nothing
        return _kd_search_point(P, P.kd, x, r)
    end
    data, dist, ids = P.data, P.distance, P.ids
    if !P.use_tree
        @inbounds for k = 1:P.n_pts
            _col_distance(x, data, k, dist) <= r && return ids[k]
        end
        return nothing
    end
    u = P.root
    pu = @inbounds P.pivot[u]
    du = _col_distance(x, data, Int(pu), dist)
    du <= r && return @inbounds ids[pu]
    ru = @inbounds P.radius[u]
    r_root = r + 1e-12 * max(r, max(du, ru)) + 1e-300
    (isfinite(du) && isfinite(ru) && du - ru > r_root) && return nothing

    st = P.search_stack; sd = P.search_dists
    empty!(st); empty!(sd)
    left, right, pivot, rads, leaf_slot = P.left, P.right, P.pivot, P.radius, P.leaf_slot
    @inbounds while true
        ls = leaf_slot[u]
        if ls != Int32(0)
            hit = _vt_scan_leaf(P, ls, du, x, r)
            hit === nothing || return hit
            break
        end
        lc = left[u]; rc = right[u]
        pl = pivot[lc]; pr = pivot[rc]
        dl = pl == pu ? du : _col_distance(x, data, Int(pl), dist)
        dl <= r && return ids[pl]
        dr = pr == pu ? du : _col_distance(x, data, Int(pr), dist)
        dr <= r && return ids[pr]
        if dl <= dr
            if !_vt_can_prune(dr, dl, rads[rc], r)
                push!(st, rc); push!(sd, dr)
            end
            r_l = r + 1e-12 * max(r, max(dl, rads[lc])) + 1e-300
            if isfinite(dl) && isfinite(rads[lc]) && dl - rads[lc] > r_l
                break
            end
            u = lc; pu = pl; du = dl
        else
            if !_vt_can_prune(dl, dr, rads[lc], r)
                push!(st, lc); push!(sd, dl)
            end
            r_r = r + 1e-12 * max(r, max(dr, rads[rc])) + 1e-300
            if isfinite(dr) && isfinite(rads[rc]) && dr - rads[rc] > r_r
                break
            end
            u = rc; pu = pr; du = dr
        end
    end
    isempty(st) ? nothing : _vt_drain_search(P, x, r)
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
    rad = iszero(rtol) ? Float64(atol) : max(Float64(atol), Float64(rtol) * Float64(P.distance(x, P.origin)))
    add!(P, x, id, rad)
end

function add!(P::UniquePoints{T,I}, x::AbstractVector, id::I, radius::Real) where {T,I}
    if !isnothing(P.group)
        known = search_in_radius(P, x, radius)
        isnothing(known) || return (known, false)
    end
    _add_point!(P, x, id, radius)
end

# Fused search-and-insert (`find_or_insert!`): single root-to-leaf descent.
function _add_point!(P::UniquePoints{T,I,D}, x::AbstractVector, id::I, radius::Real) where {T,I,D}
    _check_point(P, x)
    r = Float64(radius)
    isfinite(r) && r >= 0.0 || throw(ArgumentError("invalid radius"))
    if D === typeof(_point_distance) && P.kd !== nothing
        return _kd_add_point!(P, P.kd, x, id, r)
    end
    if !P.use_tree
        data, dist, ids = P.data, P.distance, P.ids
        @inbounds for k = 1:P.n_pts
            _col_distance(x, data, k, dist) <= r && return (ids[k], false)
        end
        _vt_store_point!(P, x, id)
        return (id, true)
    end
    if P.n_pts == 0
        idx = _vt_store_point!(P, x, id)
        lslot = _vt_alloc_leaf_slot!(P)
        @inbounds begin
            P.leaf_pts[1, lslot] = idx
            P.leaf_pdist[1, lslot] = 0.0
            P.leaf_len[lslot] = Int32(1)
        end
        P.root = _vt_alloc_node!(P, idx, 0.0, Int32(1), lslot)
        return (id, true)
    end

    data, dist, ids = P.data, P.distance, P.ids
    left, right, pivot, rads, leaf_slot = P.left, P.right, P.pivot, P.radius, P.leaf_slot
    st = P.search_stack; sd = P.search_dists
    pnodes = P.path_nodes; pdists = P.path_dists
    empty!(st); empty!(sd); empty!(pnodes); empty!(pdists)

    u = P.root
    pu = @inbounds pivot[u]
    du = _col_distance(x, data, Int(pu), dist)
    du <= r && return (@inbounds(ids[pu]), false)
    push!(pnodes, u); push!(pdists, du)

    @inbounds while leaf_slot[u] == Int32(0)
        lc = left[u]; rc = right[u]
        pl = pivot[lc]; pr = pivot[rc]
        dl = pl == pu ? du : _col_distance(x, data, Int(pl), dist)
        dl <= r && return (ids[pl], false)
        dr = pr == pu ? du : _col_distance(x, data, Int(pr), dist)
        dr <= r && return (ids[pr], false)
        if dl <= dr
            if !_vt_can_prune(dr, dl, rads[rc], r)
                push!(st, rc); push!(sd, dr)
            end
            u = lc; pu = pl; du = dl
        else
            if !_vt_can_prune(dl, dr, rads[lc], r)
                push!(st, lc); push!(sd, dl)
            end
            u = rc; pu = pr; du = dr
        end
        push!(pnodes, u); push!(pdists, du)
    end

    # Check target leaf first (highest hit probability), then any unpruned sibling subtrees.
    ls = @inbounds leaf_slot[u]
    hit = _vt_scan_leaf(P, ls, du, x, r)
    hit === nothing || return (hit, false)
    if !isempty(st)
        hit2 = _vt_drain_search(P, x, r)
        hit2 === nothing || return (hit2, false)
    end

    # No match: insert at `u` using the already-recorded greedy path.
    new_idx = _vt_store_point!(P, x, id)
    @inbounds for k in eachindex(pnodes)
        nd = pnodes[k]
        P.subsize[nd] += Int32(1)
        dk = pdists[k]
        dk > P.radius[nd] && (P.radius[nd] = dk)
    end
    len = @inbounds Int(P.leaf_len[ls])
    if len < _VT_LEAF_CAP
        @inbounds begin
            P.leaf_pts[len + 1, ls] = new_idx
            P.leaf_pdist[len + 1, ls] = du
            P.leaf_len[ls] = Int32(len + 1)
        end
    else
        _vt_split_leaf!(P, u, new_idx)
    end

    # α = 3/4 scapegoat rebalancing check from top of path down.
    @inbounds for k = 1:(length(pnodes) - 1)
        nd = pnodes[k]
        sz = P.subsize[nd]
        sz >= P.rebuild_at[nd] || continue
        lc = P.left[nd]; rc = P.right[nd]
        if max(P.subsize[lc], P.subsize[rc]) > ((Int(sz) * 3) >> 2)
            _vt_rebuild_subtree!(P, nd)
            break
        end
    end
    (id, true)
end

function _point_groups(points; distance = _point_distance, triangle_inequality = nothing,
        group_action = nothing, group_actions = group_action, kwargs...)
    isempty(points) && return Vector{Int}[]
    T = mapreduce(eltype, promote_type, points)
    P = UniquePoints(Vector{T}(first(points)), 1; distance, triangle_inequality, group_actions)
    groups = Vector{Int}[]
    for i in eachindex(points)
        k, inserted = add!(P, points[i], length(groups) + 1; kwargs...)
        inserted && push!(groups, Int[])
        push!(groups[k], i)
    end
    groups
end

"""
    unique_points(points; distance, triangle_inequality, group_action, atol = 1e-14, rtol = 1e-8)

Return the first representative of each numerical group in input order. See
[`UniquePoints`](@ref) for the options. With `group_action`, the result contains one point of
each orbit.
"""
unique_points(points::AbstractVector; kwargs...) =
    points[first.(_point_groups(points; kwargs...))]

"""
    multiplicities(points; distance, triangle_inequality, group_action, atol = 1e-14, rtol = 1e-8)
    multiplicities(f, points; kwargs...)

Return groups of repeated point indices. These counts describe the input sample. The second
form compares the values `f(x)`. See [`UniquePoints`](@ref) for the options.

```julia
X = [[1, 2, 3, 4], [2, 1, 3, 4], [1, 2, 4, 3], [2, 1, 4, 3]]
multiplicities(X; group_action = x -> [x[2], x[1], x[3], x[4]])  # [[1, 2], [3, 4]]
```
"""
multiplicities(points::AbstractVector; kwargs...) =
    filter(g -> length(g) > 1, _point_groups(points; kwargs...))
multiplicities(f, points::AbstractVector; kwargs...) =
    multiplicities(map(f, points); kwargs...)

export AbstractNorm, EuclideanNorm, InfNorm, distance

"""
    AbstractNorm

A norm `N`. Use it as the option `distance`, for example in [`unique_points`](@ref), or call
`distance(u, v, N)` and `norm(u, N)`. Available are [`EuclideanNorm`](@ref) and [`InfNorm`](@ref).
"""
abstract type AbstractNorm <: Function end
"""
    EuclideanNorm()

The Euclidean norm. See [`AbstractNorm`](@ref).
"""
struct EuclideanNorm <: AbstractNorm end
"""
    InfNorm()

The maximum norm. See [`AbstractNorm`](@ref).
"""
struct InfNorm <: AbstractNorm end
"""
    distance(u, v, N::AbstractNorm)

The distance of `u` and `v` in the norm `N`.
"""
distance(u, v, N::AbstractNorm) = norm(u - v, N)
distance(u, v, ::EuclideanNorm) = _point_distance(u, v)
distance(u, v, ::InfNorm) = maximum(((a, b),) -> abs(a - b), zip(u, v); init = 0.0)
"""
    norm(u, N::AbstractNorm)

Compute the norm of `u` with respect to the given norm `N`. The call `N(u)` is equivalent.
"""
LinearAlgebra.norm(u, ::EuclideanNorm) = LinearAlgebra.norm(u)
LinearAlgebra.norm(u, ::InfNorm) = LinearAlgebra.norm(u, Inf)

import LinearAlgebra: norm
export norm, WeightedNorm, update!

"""Compute the norm of `x` with the supplied norm object."""
(N::AbstractNorm)(x) = norm(x, N)
(N::AbstractNorm)(x, y) = distance(x, y, N)

"""
    WeightedNorm(weights, norm)
    WeightedNorm(norm, n)
    WeightedNorm(norm, x)

Scale each coordinate by the inverse of its weight before computing the norm.
The last two constructors use unit weights. Use [`init!`](@ref) and [`update!`](@ref)
to adjust them to the coordinates of a path.
"""
struct WeightedNorm{N<:AbstractNorm} <: AbstractNorm
    weights::Vector{Float64}
    norm::N
    scale_min::Float64
    scale_abs_min::Float64
    scale_max::Float64
end
function WeightedNorm(d::AbstractVector, N::AbstractNorm; scale_min = 1e-4,
        scale_abs_min = 1e-6, scale_max = exp2(511.0))
    all(x -> isfinite(x) && x > 0, d) || throw(ArgumentError("weights must be finite and positive"))
    0 <= scale_min <= scale_max && scale_abs_min > 0 || throw(ArgumentError("invalid scale limits"))
    WeightedNorm(Float64.(d), N, Float64(scale_min), Float64(scale_abs_min), Float64(scale_max))
end
WeightedNorm(N::AbstractNorm, n::Integer; kwargs...) = WeightedNorm(ones(n), N; kwargs...)
WeightedNorm(N::AbstractNorm, x::AbstractVector; kwargs...) = WeightedNorm(N, length(x); kwargs...)
Base.length(w::WeightedNorm) = length(w.weights)
Base.size(w::WeightedNorm) = size(w.weights)
Base.ndims(::Type{<:WeightedNorm}) = 1
Base.getindex(w::WeightedNorm, i::Integer) = w.weights[i]
Base.setindex!(w::WeightedNorm, x, i::Integer) = setindex!(w.weights, x, i)
Base.copyto!(w::WeightedNorm, x) = (copyto!(w.weights, x); w)
function norm(x, w::WeightedNorm)
    length(x) == length(w) || throw(DimensionMismatch("one weight per coordinate required"))
    w.norm(x ./ w.weights)
end
distance(x, y, w::WeightedNorm) = norm(x - y, w)

function _update_weights!(w::WeightedNorm, x, initial)
    length(x) == length(w) || throw(DimensionMismatch("one weight per coordinate required"))
    s = initial ? w.norm(x) : w(x)
    for i in eachindex(x)
        v = initial ? abs(x[i]) : (abs(x[i]) + w[i]) / 2
        v = max(w.scale_abs_min, clamp(v, w.scale_min * s, w.scale_max * s))
        isfinite(v) && (w[i] = v)
    end
    w
end
"""Initialize the weights from the magnitudes of the coordinates of `x`."""
init!(w::WeightedNorm, x) = _update_weights!(w, x, true)
init!(N::AbstractNorm, x) = N
"""Average the previous weights and the magnitudes of the coordinates of `x`."""
update!(w::WeightedNorm, x) = _update_weights!(w, x, false)
update!(N::AbstractNorm, x) = N
