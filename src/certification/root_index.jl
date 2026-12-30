##########################################################################
## Unified Box-Aware `PackedKDTree` Spatial Index
##
## Single cache-friendly spatial index powering:
## - Certified box deduplication (`DistinctCertifiedSolutions`,
##   `StreamingDistinctCertified`, `_indexed_classes`)
## - Monodromy `FiberPool` (`:certified` and `:kantorovich` modes,
##   plus O(log N) `_fast_match_orbit` and `_partition_match`)
## - Default Euclidean `UniquePoints` (`src/core/solve/point_search.jl`)
##
## Key properties:
## - 32-byte packed `_KDNode` (2 nodes / 64-byte cache line; ~2.8 MB L2-hot
##   at N = 1,000,000, D = 64).
## - Fixed routing threshold `thresh` + monotonic box protrusion bound `max_over`
##   (0.0 for point-only mode): 100% sound for arbitrary-radius `CDisk`/`Acb`
##   enclosures with zero `wide_ids` fallback on finite boxes.
## - Gap-aware median splits: avoids overlap on discrete/symmetric roots
##   (e.g. `{±1}^k`), degenerate coordinate strata, and tight clusters.
## - 2-coordinate cached leaf filter (`leaf_c1, leaf_c2` + `leaf_r1, leaf_r2`):
##   eliminates ~100% of full-dimension point/disk fetches on misses and checks
##   only the matching candidate on hits.
## - α = 3/4 scapegoat rebalancing with node/leaf free-lists for O(N log N)
##   worst-case behavior even on sorted adversarial input order.
##########################################################################

const _KD_LEAF = 32

struct _KDNode
    left::Int32       # < 0 => -(leaf_slot); > 0 => left child node index
    right::Int32      # if leaf => leaf length (1.._KD_LEAF); else => right child
    axis::Int32       # split real-axis (1..rdim)
    subsize::Int32    # subtree item count (for α = 3/4 scapegoat rebalancing)
    thresh::Float64   # FIXED split threshold (coord <= thresh -> left, > thresh -> right)
    max_over::Float64 # max box protrusion across thresh from either side (>= 0.0)
end

mutable struct PackedKDTree
    const dim::Int
    const rdim::Int
    const is_complex::Bool
    const has_radii::Bool
    root::Int32
    n_items::Int
    nodes::Vector{_KDNode}
    rebuild_at::Vector{Int32}
    leaf_pts::Matrix{Int32}
    leaf_c1::Matrix{Float64}
    leaf_c2::Matrix{Float64}
    leaf_r1::Matrix{Float64}
    leaf_r2::Matrix{Float64}
    leaf_ax1::Vector{Int32}
    leaf_ax2::Vector{Int32}
    n_leaves::Int32
    const free_nodes::Vector{Int32}
    const free_leaves::Vector{Int32}
    const wide_ids::Vector{Int} # overflow ONLY for non-finite boxes or >32 identical-center items
    # Preallocated traversal & split/rebuild scratch (zero-alloc queries & splits)
    const stack::Vector{Int32}
    const path_u::Vector{Int32}
    const path_left::Vector{Bool}
    const path_over::Vector{Float64}
    const split_pts::Vector{Int32}
    const split_vals::Vector{Float64}
    const split_rads::Vector{Float64}
    const split_perm::Vector{Int32}
    const rebuild_buf::Vector{Int32}
    const rebuild_vals::Vector{Float64}
    const rebuild_rads::Vector{Float64}
    const rebuild_tmp_l::Vector{Int32}
    const rebuild_tmp_r::Vector{Int32}
end

const _RootIndex = PackedKDTree

function PackedKDTree(
        n::Int; is_complex::Bool = true, has_radii::Bool = true,
        cap_items::Int = 64
    )
    rdim = is_complex ? 2 * n : n
    cap_leaves = max(8, cld(cap_items, 16))
    cap_nodes = max(16, 2 * cap_leaves)
    nodes = _KDNode[]
    sizehint!(nodes, cap_nodes)
    rebuild_at = Int32[]
    sizehint!(rebuild_at, cap_nodes)
    leaf_ax1 = Int32[]; sizehint!(leaf_ax1, cap_leaves)
    leaf_ax2 = Int32[]; sizehint!(leaf_ax2, cap_leaves)
    r_mat1 = has_radii ? Matrix{Float64}(undef, _KD_LEAF, cap_leaves) : Matrix{Float64}(undef, 0, 0)
    r_mat2 = has_radii ? Matrix{Float64}(undef, _KD_LEAF, cap_leaves) : Matrix{Float64}(undef, 0, 0)
    return PackedKDTree(
        n, rdim, is_complex, has_radii,
        Int32(0), 0, nodes, rebuild_at,
        Matrix{Int32}(undef, _KD_LEAF, cap_leaves),
        Matrix{Float64}(undef, _KD_LEAF, cap_leaves),
        Matrix{Float64}(undef, _KD_LEAF, cap_leaves),
        r_mat1, r_mat2,
        leaf_ax1, leaf_ax2, Int32(0),
        Int32[], Int32[], Int[],
        Int32[], Int32[], Bool[], Float64[],
        Vector{Int32}(undef, _KD_LEAF + 1),
        Vector{Float64}(undef, _KD_LEAF + 1),
        Vector{Float64}(undef, _KD_LEAF + 1),
        Vector{Int32}(undef, _KD_LEAF + 1),
        Int32[], Float64[], Float64[], Int32[], Int32[],
    )
end

function Base.empty!(T::PackedKDTree)
    T.root = Int32(0)
    T.n_items = 0
    empty!(T.nodes)
    empty!(T.rebuild_at)
    empty!(T.leaf_ax1)
    empty!(T.leaf_ax2)
    T.n_leaves = Int32(0)
    empty!(T.free_nodes)
    empty!(T.free_leaves)
    empty!(T.wide_ids)
    return T
end

##########################################################################
## Real-Coordinate & Box-Radius Accessors (Zero-Copy Over Caller Storage)
##########################################################################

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

# Backing store: AbstractVector{SolutionCertificate} (DistinctCertifiedSolutions & _indexed_classes)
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

# Default: in-memory stores need no snapshot copy.
@inline _kd_snapshot(store, ::Vector{Int32}, ::Int, ::Int) = store

@inline _kd_midpoint(a::Float64, b::Float64) = 0.5 * a + 0.5 * b

@inline function _kd_is_finite_enc(enc::Vector{CDisk})::Bool
    @inbounds for b in enc
        (isfinite(real(b.m)) && isfinite(imag(b.m)) && isfinite(b.r) && b.r >= 0.0) || return false
    end
    return true
end

##########################################################################
## Node & Leaf Slab Allocation + Free-List Reclamation
##########################################################################

@inline function _kd_alloc_leaf!(T::PackedKDTree, ax1::Int32, ax2::Int32)::Int32
    if !isempty(T.free_leaves)
        ls = pop!(T.free_leaves)
        @inbounds T.leaf_ax1[ls] = ax1
        @inbounds T.leaf_ax2[ls] = ax2
        return ls
    end
    T.n_leaves += Int32(1)
    ls = T.n_leaves
    if ls > size(T.leaf_pts, 2)
        old_cap = size(T.leaf_pts, 2)
        nc = max(2 * old_cap, Int(ls))
        n_copy = _KD_LEAF * (Int(ls) - 1)
        lp = Matrix{Int32}(undef, _KD_LEAF, nc)
        c1 = Matrix{Float64}(undef, _KD_LEAF, nc)
        c2 = Matrix{Float64}(undef, _KD_LEAF, nc)
        copyto!(lp, 1, T.leaf_pts, 1, n_copy)
        copyto!(c1, 1, T.leaf_c1, 1, n_copy)
        copyto!(c2, 1, T.leaf_c2, 1, n_copy)
        T.leaf_pts = lp; T.leaf_c1 = c1; T.leaf_c2 = c2
        if T.has_radii
            r1 = Matrix{Float64}(undef, _KD_LEAF, nc)
            r2 = Matrix{Float64}(undef, _KD_LEAF, nc)
            copyto!(r1, 1, T.leaf_r1, 1, n_copy)
            copyto!(r2, 1, T.leaf_r2, 1, n_copy)
            T.leaf_r1 = r1; T.leaf_r2 = r2
        end
    end
    push!(T.leaf_ax1, ax1)
    push!(T.leaf_ax2, ax2)
    return ls
end

@inline function _kd_alloc_node!(T::PackedKDTree, nd::_KDNode)::Int32
    if !isempty(T.free_nodes)
        u = pop!(T.free_nodes)
        @inbounds T.nodes[u] = nd
        @inbounds T.rebuild_at[u] = Int32(0)
        return u
    end
    push!(T.nodes, nd)
    push!(T.rebuild_at, Int32(0))
    return Int32(length(T.nodes))
end

##########################################################################
## Gap-Aware Axis Selection, Leaf Splitting & α = 3/4 Scapegoat Rebuilding
##########################################################################

function _kd_pick_axes(T::PackedKDTree, store, pts::Vector{Int32}, lo::Int, hi::Int, salt::Int)
    rdim = T.rdim
    rdim == 0 && return (Int32(0), Int32(0), Int32(0), 0.0, 0.0)
    best_ax = Int32(1); best_sp = -1.0
    sec_ax = Int32(min(2, rdim)); sec_sp = -1.0
    third_ax = Int32(min(3, rdim)); third_sp = -1.0
    # Sample up to 8 strided axes first; fall back to full scan if degenerate
    # (e.g. real-only roots or coordinate strata where sampled axes have zero spread).
    n_samp = min(8, rdim)
    stride = max(1, rdim ÷ n_samp)
    start_a = mod1(salt * 5 + 1, rdim)
    # Sample at most 64 points when estimating spread inside large rebuilds.
    p_step = max(1, (hi - lo + 1) ÷ 64)
    @inbounds for s in 0:(n_samp - 1)
        ax = Int32(mod1(start_a + s * stride, rdim))
        v0 = _kd_store_coord(store, Int(pts[lo]), ax)
        lo_v = v0; hi_v = v0
        i = lo + p_step
        while i <= hi
            v = _kd_store_coord(store, Int(pts[i]), ax)
            v < lo_v && (lo_v = v)
            v > hi_v && (hi_v = v)
            i += p_step
        end
        if i - p_step != hi
            v = _kd_store_coord(store, Int(pts[hi]), ax)
            v < lo_v && (lo_v = v)
            v > hi_v && (hi_v = v)
        end
        sp = hi_v - lo_v
        if sp > best_sp
            if ax != best_ax
                third_sp = sec_sp; third_ax = sec_ax
                sec_sp = best_sp; sec_ax = best_ax
            end
            best_sp = sp; best_ax = ax
        elseif ax != best_ax && sp > sec_sp
            if ax != sec_ax
                third_sp = sec_sp; third_ax = sec_ax
            end
            sec_sp = sp; sec_ax = ax
        elseif ax != best_ax && ax != sec_ax && sp > third_sp
            third_sp = sp; third_ax = ax
        end
    end
    if best_sp <= 0.0 || (sec_sp <= 0.0 && rdim > n_samp)
        best_ax = Int32(1); best_sp = -1.0
        sec_ax = Int32(min(2, rdim)); sec_sp = -1.0
        third_ax = Int32(min(3, rdim)); third_sp = -1.0
        @inbounds for a in 1:rdim
            ax = Int32(a)
            v0 = _kd_store_coord(store, Int(pts[lo]), ax)
            lo_v = v0; hi_v = v0
            for i in (lo + 1):hi
                v = _kd_store_coord(store, Int(pts[i]), ax)
                v < lo_v && (lo_v = v)
                v > hi_v && (hi_v = v)
            end
            sp = hi_v - lo_v
            if sp > best_sp
                third_sp = sec_sp; third_ax = sec_ax
                sec_sp = best_sp; sec_ax = best_ax
                best_sp = sp; best_ax = ax
            elseif sp > sec_sp && ax != best_ax
                third_sp = sec_sp; third_ax = sec_ax
                sec_sp = sp; sec_ax = ax
            elseif sp > third_sp && ax != best_ax && ax != sec_ax
                third_sp = sp; third_ax = ax
            end
        end
    end
    return best_ax, sec_ax, third_ax, best_sp, third_sp
end

@inline function _kd_axis_varies(
        store, spts::Vector{Int32}, perm::Vector{Int32},
        p_lo::Int, p_hi::Int, ax::Int32
    )::Bool
    p_lo >= p_hi && return false
    v0 = @inbounds _kd_store_coord(store, Int(spts[perm[p_lo]]), ax)
    @inbounds for i in (p_lo + 1):p_hi
        _kd_store_coord(store, Int(spts[perm[i]]), ax) != v0 && return true
    end
    return false
end

@inline function _kd_alt_axis(rdim::Int, forbid1::Int32, forbid2::Int32, cand::Int32)::Int32
    cand != forbid1 && cand != forbid2 && return cand
    rdim <= 2 && return forbid1 == Int32(1) ? Int32(min(2, rdim)) : Int32(1)
    a = Int32(mod1(Int(forbid1) + 1, rdim))
    a == forbid2 && (a = Int32(mod1(Int(a) + 1, rdim)))
    return a
end

function _kd_pick_leaf_axis(
        T::PackedKDTree, store, spts::Vector{Int32}, perm::Vector{Int32},
        p_lo::Int, p_hi::Int, forbid_ax::Int32, cand_ax::Int32, cand_sp::Float64,
        fallback_ax::Int32
    )::Int32
    p_lo >= p_hi && return fallback_ax
    if cand_sp > 0.0 && cand_ax != forbid_ax && _kd_axis_varies(store, spts, perm, p_lo, p_hi, cand_ax)
        return cand_ax
    end
    rdim = T.rdim
    best_ax = fallback_ax
    best_sp = 0.0
    @inbounds for a in 1:rdim
        ax = Int32(a)
        ax == forbid_ax && continue
        v0 = _kd_store_coord(store, Int(spts[perm[p_lo]]), ax)
        lo_v = v0; hi_v = v0
        for i in (p_lo + 1):p_hi
            v = _kd_store_coord(store, Int(spts[perm[i]]), ax)
            v < lo_v && (lo_v = v)
            v > hi_v && (hi_v = v)
        end
        sp = hi_v - lo_v
        if sp > best_sp
            best_sp = sp
            best_ax = ax
        end
    end
    return best_ax
end

@noinline function _kd_split_leaf!(T::PackedKDTree, store, u::Int32, new_pt::Int32)::Bool
    nd = @inbounds T.nodes[u]
    ls = -nd.left
    n_tot = _KD_LEAF + 1
    spts = T.split_pts
    vals = T.split_vals
    rads = T.split_rads
    perm = T.split_perm
    @inbounds for i in 1:_KD_LEAF
        spts[i] = T.leaf_pts[i, ls]
    end
    @inbounds spts[n_tot] = new_pt
    snap = _kd_snapshot(store, spts, 1, n_tot)

    best_ax, sec_ax, third_ax, best_sp, third_sp = _kd_pick_axes(T, snap, spts, 1, n_tot, Int(u))
    if best_sp <= 0.0
        # All 33 items have bit-identical centers across every coordinate: route overflow to wide_ids.
        push!(T.wide_ids, Int(new_pt))
        return false
    end
    @inbounds for i in 1:n_tot
        pi = Int(spts[i])
        vals[i] = _kd_store_coord(snap, pi, best_ax)
        if T.has_radii
            rads[i] = _kd_store_rad(snap, pi, best_ax)
        end
        perm[i] = Int32(i)
    end
    # Zero-alloc insertion sort on 33 elements
    @inbounds for i in 2:n_tot
        ki = perm[i]
        vi = vals[ki]
        j = i - 1
        while j >= 1 && vals[perm[j]] > vi
            perm[j + 1] = perm[j]
            j -= 1
        end
        perm[j + 1] = ki
    end
    # Gap-aware cut: closest strict value gap `vals[perm[cut]] < vals[perm[cut + 1]]` to median.
    mid = n_tot >> 1
    cut = 0
    if @inbounds vals[perm[mid]] < vals[perm[mid + 1]]
        cut = mid
    else
        @inbounds for off in 1:(n_tot - 1)
            if mid - off >= 1 && vals[perm[mid - off]] < vals[perm[mid - off + 1]]
                cut = mid - off
                break
            elseif mid + off <= n_tot - 1 && vals[perm[mid + off]] < vals[perm[mid + off + 1]]
                cut = mid + off
                break
            end
        end
    end
    if cut == 0
        push!(T.wide_ids, Int(new_pt))
        return false
    end
    thr = @inbounds _kd_midpoint(vals[perm[cut]], vals[perm[cut + 1]])
    # Ensure exact routing separation (`vals[perm[cut]] <= thr < vals[perm[cut+1]]`);
    # if floats are adjacent ULPs, `thr == vals[perm[cut]]` or `vals[perm[cut+1]]`.
    if @inbounds thr >= vals[perm[cut + 1]]
        thr = @inbounds vals[perm[cut]]
    end

    mo = 0.0
    if T.has_radii
        @inbounds for i in 1:cut
            idx = perm[i]
            ov = (vals[idx] - thr) + rads[idx]
            ov > mo && (mo = ov)
        end
        @inbounds for i in (cut + 1):n_tot
            idx = perm[i]
            ov = (thr - vals[idx]) + rads[idx]
            ov > mo && (mo = ov)
        end
    end

    # On discrete strata (e.g., {±1}^k), splitting on `best_ax` collapses all
    # points on one or both sides to a single value. Replace a collapsed leaf
    # filter axis with a distinct coordinate that still varies on that child
    # (and on a 1-point skewed child, never fall back to the parent split axis).
    l_flat = @inbounds vals[perm[1]] == vals[perm[cut]]
    r_flat = @inbounds vals[perm[cut + 1]] == vals[perm[n_tot]]
    if (l_flat || r_flat) && third_sp <= 0.0 && T.rdim >= 3
        # Strided axis sampling may have missed a third varying coordinate on the parent.
        @inbounds for a in 1:T.rdim
            ax = Int32(a)
            (ax == best_ax || ax == sec_ax) && continue
            v0 = _kd_store_coord(snap, Int(spts[1]), ax)
            lo_v = v0; hi_v = v0
            for i in 2:n_tot
                v = _kd_store_coord(snap, Int(spts[i]), ax)
                v < lo_v && (lo_v = v)
                v > hi_v && (hi_v = v)
            end
            sp = hi_v - lo_v
            if sp > third_sp
                third_sp = sp
                third_ax = ax
            end
        end
    end
    ax1_l = l_flat && !_kd_axis_varies(snap, spts, perm, 1, cut, sec_ax) ?
        _kd_pick_leaf_axis(T, snap, spts, perm, 1, cut, best_ax, third_ax, third_sp, sec_ax) : sec_ax
    fb_l = _kd_alt_axis(T.rdim, ax1_l, best_ax, third_ax)
    ax2_l = l_flat ?
        _kd_pick_leaf_axis(T, snap, spts, perm, 1, cut, ax1_l, third_ax, third_sp, fb_l) : best_ax
    ax1_r = r_flat && !_kd_axis_varies(snap, spts, perm, cut + 1, n_tot, sec_ax) ?
        _kd_pick_leaf_axis(T, snap, spts, perm, cut + 1, n_tot, best_ax, third_ax, third_sp, sec_ax) : sec_ax
    fb_r = _kd_alt_axis(T.rdim, ax1_r, best_ax, third_ax)
    ax2_r = r_flat ?
        _kd_pick_leaf_axis(T, snap, spts, perm, cut + 1, n_tot, ax1_r, third_ax, third_sp, fb_r) : best_ax

    ls_l = ls
    ls_r = _kd_alloc_leaf!(T, ax1_r, ax2_r)
    @inbounds T.leaf_ax1[ls_l] = ax1_l
    @inbounds T.leaf_ax2[ls_l] = ax2_l
    @inbounds for i in 1:cut
        idx = perm[i]
        p = spts[idx]
        pi = Int(p)
        T.leaf_pts[i, ls_l] = p
        T.leaf_c1[i, ls_l] = _kd_store_coord(snap, pi, ax1_l)
        T.leaf_c2[i, ls_l] = ax2_l == best_ax ? vals[idx] : _kd_store_coord(snap, pi, ax2_l)
        if T.has_radii
            T.leaf_r1[i, ls_l] = _kd_store_rad(snap, pi, ax1_l)
            T.leaf_r2[i, ls_l] = ax2_l == best_ax ? rads[idx] : _kd_store_rad(snap, pi, ax2_l)
        end
    end
    nr = n_tot - cut
    @inbounds for i in 1:nr
        idx = perm[cut + i]
        p = spts[idx]
        pi = Int(p)
        T.leaf_pts[i, ls_r] = p
        T.leaf_c1[i, ls_r] = _kd_store_coord(snap, pi, ax1_r)
        T.leaf_c2[i, ls_r] = ax2_r == best_ax ? vals[idx] : _kd_store_coord(snap, pi, ax2_r)
        if T.has_radii
            T.leaf_r1[i, ls_r] = _kd_store_rad(snap, pi, ax1_r)
            T.leaf_r2[i, ls_r] = ax2_r == best_ax ? rads[idx] : _kd_store_rad(snap, pi, ax2_r)
        end
    end
    lc = _kd_alloc_node!(T, _KDNode(-ls_l, Int32(cut), Int32(0), Int32(cut), 0.0, 0.0))
    rc = _kd_alloc_node!(T, _KDNode(-ls_r, Int32(nr), Int32(0), Int32(nr), 0.0, 0.0))
    @inbounds T.nodes[u] = _KDNode(lc, rc, best_ax, Int32(n_tot), thr, mo)
    return true
end

function _kd_collect_and_free!(T::PackedKDTree, u::Int32, free_root::Bool)
    buf = T.rebuild_buf
    st = T.stack
    empty!(st)
    push!(st, u)
    @inbounds while !isempty(st)
        v = pop!(st)
        nd = T.nodes[v]
        if nd.left < Int32(0)
            ls = -nd.left
            for i in 1:Int(nd.right)
                push!(buf, T.leaf_pts[i, ls])
            end
            push!(T.free_leaves, ls)
        else
            push!(st, nd.left)
            push!(st, nd.right)
        end
        (v != u || free_root) && push!(T.free_nodes, v)
    end
    return nothing
end

function _kd_build_subtree!(
        T::PackedKDTree, store, pts::Vector{Int32}, lo::Int, hi::Int,
        reuse_u::Int32, depth::Int
    )::Int32
    cnt = hi - lo + 1
    if cnt <= _KD_LEAF
        ax1, ax2, _, _, _ = _kd_pick_axes(T, store, pts, lo, hi, depth + lo)
        ls = _kd_alloc_leaf!(T, ax1, ax2)
        @inbounds for i in 1:cnt
            p = pts[lo + i - 1]
            pi = Int(p)
            T.leaf_pts[i, ls] = p
            T.leaf_c1[i, ls] = _kd_store_coord(store, pi, ax1)
            T.leaf_c2[i, ls] = _kd_store_coord(store, pi, ax2)
            if T.has_radii
                T.leaf_r1[i, ls] = _kd_store_rad(store, pi, ax1)
                T.leaf_r2[i, ls] = _kd_store_rad(store, pi, ax2)
            end
        end
        nd = _KDNode(-ls, Int32(cnt), Int32(0), Int32(cnt), 0.0, 0.0)
        if reuse_u != Int32(0)
            @inbounds T.nodes[reuse_u] = nd
            @inbounds T.rebuild_at[reuse_u] = Int32(0)
            return reuse_u
        end
        return _kd_alloc_node!(T, nd)
    end
    best_ax, sec_ax, _, best_sp, _ = _kd_pick_axes(T, store, pts, lo, hi, depth + lo)
    if best_sp <= 0.0 || depth > 48
        # Degenerate identical-center subtree: keep first _KD_LEAF in leaf, rest in wide_ids
        n_keep = min(cnt, _KD_LEAF)
        ls = _kd_alloc_leaf!(T, Int32(1), Int32(min(2, max(1, T.rdim))))
        @inbounds for i in 1:n_keep
            p = pts[lo + i - 1]
            pi = Int(p)
            T.leaf_pts[i, ls] = p
            T.leaf_c1[i, ls] = T.rdim >= 1 ? _kd_store_coord(store, pi, Int32(1)) : 0.0
            T.leaf_c2[i, ls] = T.rdim >= 2 ? _kd_store_coord(store, pi, Int32(2)) : T.leaf_c1[i, ls]
            if T.has_radii
                T.leaf_r1[i, ls] = T.rdim >= 1 ? _kd_store_rad(store, pi, Int32(1)) : 0.0
                T.leaf_r2[i, ls] = T.rdim >= 2 ? _kd_store_rad(store, pi, Int32(2)) : T.leaf_r1[i, ls]
            end
        end
        @inbounds for i in (n_keep + 1):cnt
            push!(T.wide_ids, Int(pts[lo + i - 1]))
        end
        nd = _KDNode(-ls, Int32(n_keep), Int32(0), Int32(n_keep), 0.0, 0.0)
        if reuse_u != Int32(0)
            @inbounds T.nodes[reuse_u] = nd
            @inbounds T.rebuild_at[reuse_u] = Int32(0)
            return reuse_u
        end
        return _kd_alloc_node!(T, nd)
    end
    # Sample up to 65 values to estimate an accurate gap-aware split threshold in O(1)
    n_s = min(cnt, 65)
    vals = T.rebuild_vals
    resize!(vals, n_s)
    @inbounds for i in 1:n_s
        idx = lo + div((i - 1) * (cnt - 1), max(1, n_s - 1))
        vals[i] = _kd_store_coord(store, Int(pts[idx]), best_ax)
    end
    sort!(vals)
    mid_s = n_s >> 1
    thr = @inbounds _kd_midpoint(vals[mid_s], vals[mid_s + 1])
    if @inbounds vals[mid_s] == vals[mid_s + 1]
        found = false
        @inbounds for off in 1:(n_s - 1)
            if mid_s - off >= 1 && vals[mid_s - off] < vals[mid_s - off + 1]
                thr = _kd_midpoint(vals[mid_s - off], vals[mid_s - off + 1])
                thr >= vals[mid_s - off + 1] && (thr = vals[mid_s - off])
                found = true; break
            elseif mid_s + off <= n_s - 1 && vals[mid_s + off] < vals[mid_s + off + 1]
                thr = _kd_midpoint(vals[mid_s + off], vals[mid_s + off + 1])
                thr >= vals[mid_s + off + 1] && (thr = vals[mid_s + off])
                found = true; break
            end
        end
        if !found
            # Exact min/max midpoint guarantees strict split when best_sp > 0
            vmin = _kd_store_coord(store, Int(pts[lo]), best_ax)
            vmax = vmin
            @inbounds for i in (lo + 1):hi
                v = _kd_store_coord(store, Int(pts[i]), best_ax)
                v < vmin && (vmin = v)
                v > vmax && (vmax = v)
            end
            thr = _kd_midpoint(vmin, vmax)
            thr >= vmax && (thr = vmin)
        end
    elseif @inbounds thr >= vals[mid_s + 1]
        thr = @inbounds vals[mid_s]
    end
    # Partition pts[lo:hi] into <= thr (left) and > thr (right), computing exact max_over
    tl = T.rebuild_tmp_l; tr = T.rebuild_tmp_r
    empty!(tl); empty!(tr)
    mo = 0.0
    @inbounds for i in lo:hi
        p = pts[i]
        pi = Int(p)
        v = _kd_store_coord(store, pi, best_ax)
        if v <= thr
            push!(tl, p)
            if T.has_radii
                ov = (v - thr) + _kd_store_rad(store, pi, best_ax)
                ov > mo && (mo = ov)
            end
        else
            push!(tr, p)
            if T.has_radii
                ov = (thr - v) + _kd_store_rad(store, pi, best_ax)
                ov > mo && (mo = ov)
            end
        end
    end
    nl = length(tl); nr = length(tr)
    if nl == 0 || nr == 0
        # Fallback: exact min/max midpoint split
        vmin = _kd_store_coord(store, Int(pts[lo]), best_ax)
        vmax = vmin
        @inbounds for i in (lo + 1):hi
            v = _kd_store_coord(store, Int(pts[i]), best_ax)
            v < vmin && (vmin = v)
            v > vmax && (vmax = v)
        end
        thr = _kd_midpoint(vmin, vmax)
        thr >= vmax && (thr = vmin)
        empty!(tl); empty!(tr); mo = 0.0
        @inbounds for i in lo:hi
            p = pts[i]; pi = Int(p)
            v = _kd_store_coord(store, pi, best_ax)
            if v <= thr
                push!(tl, p)
                if T.has_radii
                    ov = (v - thr) + _kd_store_rad(store, pi, best_ax)
                    ov > mo && (mo = ov)
                end
            else
                push!(tr, p)
                if T.has_radii
                    ov = (thr - v) + _kd_store_rad(store, pi, best_ax)
                    ov > mo && (mo = ov)
                end
            end
        end
        nl = length(tl); nr = length(tr)
    end
    @inbounds for i in 1:nl
        pts[lo + i - 1] = tl[i]
    end
    @inbounds for i in 1:nr
        pts[lo + nl + i - 1] = tr[i]
    end
    u = reuse_u != Int32(0) ? reuse_u : _kd_alloc_node!(T, _KDNode(Int32(0), Int32(0), best_ax, Int32(cnt), thr, mo))
    lc = _kd_build_subtree!(T, store, pts, lo, lo + nl - 1, Int32(0), depth + 1)
    rc = _kd_build_subtree!(T, store, pts, lo + nl, hi, Int32(0), depth + 1)
    sz = @inbounds T.nodes[lc].subsize + T.nodes[rc].subsize
    @inbounds T.nodes[u] = _KDNode(lc, rc, best_ax, sz, thr, mo)
    # Cooldown if split remained lopsided (e.g. heavy discrete skew)
    @inbounds T.rebuild_at[u] = (max(nl, nr) * 4 > cnt * 3) ? Int32(sz + max(32, sz >> 1)) : Int32(0)
    return u
end

@noinline function _kd_rebuild_subtree!(T::PackedKDTree, store, u::Int32)::Int32
    empty!(T.rebuild_buf)
    _kd_collect_and_free!(T, u, false)
    cnt = length(T.rebuild_buf)
    cnt == 0 && return Int32(0)
    snap = _kd_snapshot(store, T.rebuild_buf, 1, cnt)
    _kd_build_subtree!(T, snap, T.rebuild_buf, 1, cnt, u, 0)
    return Int32(cnt) - @inbounds(T.nodes[u].subsize)
end

@inline function _kd_adjust_path_subsize!(T::PackedKDTree, pu::Vector{Int32}, stop_u::Int32, delta::Int32)
    delta == Int32(0) && return nothing
    nodes = T.nodes
    @inbounds for anc in pu
        anc == stop_u && break
        nd = nodes[anc]
        nodes[anc] = _KDNode(nd.left, nd.right, nd.axis, nd.subsize - delta, nd.thresh, nd.max_over)
    end
    return nothing
end

##########################################################################
## Generic Insertion (Box Mode & Point Mode)
##########################################################################

function _kd_insert_id!(T::PackedKDTree, store, id::Int)
    T.n_items += 1
    if T.rdim == 0
        push!(T.wide_ids, id)
        return nothing
    end
    p = Int32(id)
    if T.root == Int32(0)
        ax1 = Int32(1)
        ax2 = Int32(min(2, T.rdim))
        ls = _kd_alloc_leaf!(T, ax1, ax2)
        @inbounds T.leaf_pts[1, ls] = p
        @inbounds T.leaf_c1[1, ls] = _kd_store_coord(store, id, ax1)
        @inbounds T.leaf_c2[1, ls] = _kd_store_coord(store, id, ax2)
        if T.has_radii
            @inbounds T.leaf_r1[1, ls] = _kd_store_rad(store, id, ax1)
            @inbounds T.leaf_r2[1, ls] = _kd_store_rad(store, id, ax2)
        end
        T.root = _kd_alloc_node!(T, _KDNode(-ls, Int32(1), Int32(0), Int32(1), 0.0, 0.0))
        return nothing
    end
    nodes = T.nodes
    pu = T.path_u; pl = T.path_left; po = T.path_over
    empty!(pu); empty!(pl); empty!(po)
    u = T.root
    @inbounds while true
        nd = nodes[u]
        nd.left < Int32(0) && break
        v = _kd_store_coord(store, id, nd.axis)
        go_l = v <= nd.thresh
        ov = if T.has_radii
            rb = _kd_store_rad(store, id, nd.axis)
            go_l ? ((v - nd.thresh) + rb) : ((nd.thresh - v) + rb)
        else
            0.0
        end
        push!(pu, u); push!(pl, go_l); push!(po, ov)
        u = go_l ? nd.left : nd.right
    end
    # Update subsize & max_over along root-to-leaf path, detecting topmost scapegoat
    scapegoat = Int32(0)
    @inbounds for i in eachindex(pu)
        anc = pu[i]
        nd = nodes[anc]
        nsz = nd.subsize + Int32(1)
        mo = po[i] > nd.max_over ? po[i] : nd.max_over
        nodes[anc] = _KDNode(nd.left, nd.right, nd.axis, nsz, nd.thresh, mo)
        if scapegoat == Int32(0) && nsz >= Int32(64) && nsz >= T.rebuild_at[anc]
            child_sz = (pl[i] ? nodes[nd.left].subsize : nodes[nd.right].subsize) + Int32(1)
            if child_sz * Int32(4) > nsz * Int32(3)
                scapegoat = anc
            end
        end
    end
    nd_leaf = @inbounds nodes[u]
    ls = -nd_leaf.left
    len = Int(nd_leaf.right)
    if len < _KD_LEAF
        nl = len + 1
        ax1 = @inbounds T.leaf_ax1[ls]
        ax2 = @inbounds T.leaf_ax2[ls]
        @inbounds T.leaf_pts[nl, ls] = p
        @inbounds T.leaf_c1[nl, ls] = _kd_store_coord(store, id, ax1)
        @inbounds T.leaf_c2[nl, ls] = _kd_store_coord(store, id, ax2)
        if T.has_radii
            @inbounds T.leaf_r1[nl, ls] = _kd_store_rad(store, id, ax1)
            @inbounds T.leaf_r2[nl, ls] = _kd_store_rad(store, id, ax2)
        end
        @inbounds nodes[u] = _KDNode(-ls, Int32(nl), Int32(0), Int32(nl), 0.0, 0.0)
    else
        if !_kd_split_leaf!(T, store, u, p)
            _kd_adjust_path_subsize!(T, pu, Int32(0), Int32(1))
        end
    end
    if scapegoat != Int32(0)
        moved = _kd_rebuild_subtree!(T, store, scapegoat)
        _kd_adjust_path_subsize!(T, pu, scapegoat, moved)
    end
    return nothing
end

##########################################################################
## Certified Box Gather & Insert (`Vector{SolutionCertificate}` & `_RootStore`)
##########################################################################

function _kd_insert_cert!(T::PackedKDTree, store, id::Int, enc::Vector{CDisk})
    if !_kd_is_finite_enc(enc)
        T.n_items += 1
        push!(T.wide_ids, id)
        return nothing
    end
    return _kd_insert_id!(T, store, id)
end
_kd_insert_cert!(T::PackedKDTree, certs::AbstractVector{SolutionCertificate}, id::Int) =
    _kd_insert_cert!(T, certs, id, @inbounds(certs[id]).enclosure)

function _kd_collect_all!(cand::Vector{Int}, T::PackedKDTree)
    empty!(cand)
    T.n_items == 0 && return cand
    if T.root != Int32(0)
        nodes = T.nodes
        st = T.stack; empty!(st)
        push!(st, T.root)
        @inbounds while !isempty(st)
            v = pop!(st)
            nd = nodes[v]
            if nd.left < Int32(0)
                ls = -nd.left
                for i in 1:Int(nd.right)
                    push!(cand, Int(T.leaf_pts[i, ls]))
                end
            else
                push!(st, nd.left)
                push!(st, nd.right)
            end
        end
    end
    if !isempty(T.wide_ids)
        append!(cand, T.wide_ids)
    end
    return cand
end

function _kd_gather_cert!(cand::Vector{Int}, T::PackedKDTree, enc::Vector{CDisk})
    empty!(cand)
    T.n_items == 0 && return cand
    if !_kd_is_finite_enc(enc)
        return _kd_collect_all!(cand, T)
    end
    if T.root != Int32(0)
        nodes = T.nodes
        st = T.stack; empty!(st)
        u = T.root
        @inbounds while true
            nd = nodes[u]
            if nd.left < Int32(0)
                ls = -nd.left
                len = Int(nd.right)
                ax1 = T.leaf_ax1[ls]; ax2 = T.leaf_ax2[ls]
                c1 = _kd_enc_coord(enc, ax1); r1 = _kd_enc_rad(enc, ax1)
                c2 = _kd_enc_coord(enc, ax2); r2 = _kd_enc_rad(enc, ax2)
                lc1 = T.leaf_c1; lr1 = T.leaf_r1
                lc2 = T.leaf_c2; lr2 = T.leaf_r2
                for i in 1:len
                    s1 = (r1 + lr1[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                    if abs(c1 - lc1[i, ls]) <= s1
                        s2 = (r2 + lr2[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                        if abs(c2 - lc2[i, ls]) <= s2
                            push!(cand, Int(T.leaf_pts[i, ls]))
                        end
                    end
                end
                isempty(st) && break
                u = pop!(st)
            else
                ax = nd.axis
                q = _kd_enc_coord(enc, ax)
                rq = _kd_enc_rad(enc, ax)
                δ = q - nd.thresh
                m = (rq + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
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
    if !isempty(T.wide_ids)
        append!(cand, T.wide_ids)
    end
    return cand
end

# Fused gather-for-insert: descends once to the target insertion leaf `u` while recording
# `(path_u, path_left, path_over)` AND gathering all overlapping box candidates into `cand`.
# Follow with `_kd_commit_cert_path!(T, store, id, enc, leaf_u)` when inserting without
# intervening mutations to `T`.
function _kd_gather_cert_for_insert!(cand::Vector{Int}, T::PackedKDTree, enc::Vector{CDisk})::Int32
    empty!(cand)
    if T.n_items == 0 || T.root == Int32(0) || T.rdim == 0 || !_kd_is_finite_enc(enc)
        _kd_gather_cert!(cand, T, enc)
        return Int32(0)
    end
    nodes = T.nodes
    st = T.stack; pu = T.path_u; pl = T.path_left; po = T.path_over
    empty!(st); empty!(pu); empty!(pl); empty!(po)
    u = T.root
    @inbounds while true
        nd = nodes[u]
        nd.left < Int32(0) && break
        ax = nd.axis
        q = _kd_enc_coord(enc, ax)
        rq = _kd_enc_rad(enc, ax)
        δ = q - nd.thresh
        go_l = δ <= 0.0
        ov = go_l ? (δ + rq) : (-δ + rq)
        push!(pu, u); push!(pl, go_l); push!(po, ov)
        m = (rq + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
        if go_l
            -δ <= m && push!(st, nd.right)
            u = nd.left
        else
            δ <= m && push!(st, nd.left)
            u = nd.right
        end
    end
    target_leaf = u
    @inbounds while true
        nd = nodes[u]
        if nd.left < Int32(0)
            ls = -nd.left
            len = Int(nd.right)
            ax1 = T.leaf_ax1[ls]; ax2 = T.leaf_ax2[ls]
            c1 = _kd_enc_coord(enc, ax1); r1 = _kd_enc_rad(enc, ax1)
            c2 = _kd_enc_coord(enc, ax2); r2 = _kd_enc_rad(enc, ax2)
            lc1 = T.leaf_c1; lr1 = T.leaf_r1
            lc2 = T.leaf_c2; lr2 = T.leaf_r2
            for i in 1:len
                s1 = (r1 + lr1[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                if abs(c1 - lc1[i, ls]) <= s1
                    s2 = (r2 + lr2[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                    if abs(c2 - lc2[i, ls]) <= s2
                        push!(cand, Int(T.leaf_pts[i, ls]))
                    end
                end
            end
            isempty(st) && break
            u = pop!(st)
        else
            ax = nd.axis
            q = _kd_enc_coord(enc, ax)
            rq = _kd_enc_rad(enc, ax)
            δ = q - nd.thresh
            m = (rq + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
            if δ <= 0.0
                -δ <= m && push!(st, nd.right)
                u = nd.left
            else
                δ <= m && push!(st, nd.left)
                u = nd.right
            end
        end
    end
    if !isempty(T.wide_ids)
        append!(cand, T.wide_ids)
    end
    return target_leaf
end

function _kd_commit_cert_path!(T::PackedKDTree, store, id::Int, enc::Vector{CDisk}, leaf_u::Int32)
    if leaf_u == Int32(0)
        return _kd_insert_cert!(T, store, id, enc)
    end
    T.n_items += 1
    nodes = T.nodes
    pu = T.path_u; pl = T.path_left; po = T.path_over
    scapegoat = Int32(0)
    @inbounds for i in eachindex(pu)
        anc = pu[i]
        nd = nodes[anc]
        nsz = nd.subsize + Int32(1)
        mo = po[i] > nd.max_over ? po[i] : nd.max_over
        nodes[anc] = _KDNode(nd.left, nd.right, nd.axis, nsz, nd.thresh, mo)
        if scapegoat == Int32(0) && nsz >= Int32(64) && nsz >= T.rebuild_at[anc]
            child_sz = (pl[i] ? nodes[nd.left].subsize : nodes[nd.right].subsize) + Int32(1)
            if child_sz * Int32(4) > nsz * Int32(3)
                scapegoat = anc
            end
        end
    end
    nd_leaf = @inbounds nodes[leaf_u]
    ls = -nd_leaf.left
    len = Int(nd_leaf.right)
    p = Int32(id)
    if len < _KD_LEAF
        nl = len + 1
        @inbounds begin
            ax1 = T.leaf_ax1[ls]; ax2 = T.leaf_ax2[ls]
            T.leaf_pts[nl, ls] = p
            T.leaf_c1[nl, ls] = _kd_enc_coord(enc, ax1)
            T.leaf_c2[nl, ls] = _kd_enc_coord(enc, ax2)
            T.leaf_r1[nl, ls] = _kd_enc_rad(enc, ax1)
            T.leaf_r2[nl, ls] = _kd_enc_rad(enc, ax2)
            nodes[leaf_u] = _KDNode(-ls, Int32(nl), Int32(0), Int32(nl), 0.0, 0.0)
        end
    else
        if !_kd_split_leaf!(T, store, leaf_u, p)
            _kd_adjust_path_subsize!(T, pu, Int32(0), Int32(1))
        end
    end
    if scapegoat != Int32(0)
        moved = _kd_rebuild_subtree!(T, store, scapegoat)
        _kd_adjust_path_subsize!(T, pu, scapegoat, moved)
    end
    return nothing
end
function _kd_gather_scaled!(
        cand::Vector{Int}, T::PackedKDTree, x::AbstractVector{ComplexF64},
        r_base::Float64, scale::Vector{Float64}
    )
    empty!(cand)
    T.n_items == 0 && return cand
    if !isfinite(r_base) || !all(isfinite, x)
        return _kd_collect_all!(cand, T)
    end
    if T.root != Int32(0)
        nodes = T.nodes
        st = T.stack; empty!(st)
        u = T.root
        @inbounds while true
            nd = nodes[u]
            if nd.left < Int32(0)
                ls = -nd.left
                len = Int(nd.right)
                ax1 = T.leaf_ax1[ls]; ax2 = T.leaf_ax2[ls]
                c1 = _kd_vec_coord(x, ax1); r1 = r_base * scale[(Int(ax1) + 1) >> 1]
                c2 = _kd_vec_coord(x, ax2); r2 = r_base * scale[(Int(ax2) + 1) >> 1]
                lc1 = T.leaf_c1; lr1 = T.leaf_r1
                lc2 = T.leaf_c2; lr2 = T.leaf_r2
                for i in 1:len
                    s1 = (r1 + lr1[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                    if abs(c1 - lc1[i, ls]) <= s1
                        s2 = (r2 + lr2[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                        if abs(c2 - lc2[i, ls]) <= s2
                            push!(cand, Int(T.leaf_pts[i, ls]))
                        end
                    end
                end
                isempty(st) && break
                u = pop!(st)
            else
                ax = nd.axis
                q = _kd_vec_coord(x, ax)
                rq = r_base * scale[(Int(ax) + 1) >> 1]
                δ = q - nd.thresh
                m = (rq + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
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
    if !isempty(T.wide_ids)
        append!(cand, T.wide_ids)
    end
    return cand
end

# Early-exit search over box-aware PackedKDTree (zero allocations; used by `_fast_match_orbit`).
# Query point `x` has per-coordinate tolerance `r_tol * max(1.0, abs(x[j]))`.
# Calls `check_fn(pid::Int)::Int`; stops immediately on first nonzero return value.
function _kd_find_first(
        check_fn::F, T::PackedKDTree, x::AbstractVector{ComplexF64},
        r_tol::Float64
    )::Int where {F}
    T.n_items == 0 && return 0
    if T.root != Int32(0)
        nodes = T.nodes
        st = T.stack; empty!(st)
        u = T.root
        @inbounds while true
            nd = nodes[u]
            if nd.left < Int32(0)
                ls = -nd.left
                len = Int(nd.right)
                ax1 = T.leaf_ax1[ls]; ax2 = T.leaf_ax2[ls]
                j1 = (Int(ax1) + 1) >> 1; j2 = (Int(ax2) + 1) >> 1
                c1 = _kd_vec_coord(x, ax1); r1 = r_tol * max(1.0, abs(x[j1]))
                c2 = _kd_vec_coord(x, ax2); r2 = r_tol * max(1.0, abs(x[j2]))
                lc1 = T.leaf_c1; lr1 = T.leaf_r1
                lc2 = T.leaf_c2; lr2 = T.leaf_r2
                for i in 1:len
                    s1 = (r1 + lr1[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                    if abs(c1 - lc1[i, ls]) <= s1
                        s2 = (r2 + lr2[i, ls]) * (1.0 + 1.0e-12) + 1.0e-300
                        if abs(c2 - lc2[i, ls]) <= s2
                            res = check_fn(Int(T.leaf_pts[i, ls]))
                            res != 0 && return res
                        end
                    end
                end
                isempty(st) && break
                u = pop!(st)
            else
                ax = nd.axis
                j = (Int(ax) + 1) >> 1
                q = _kd_vec_coord(x, ax)
                rq = r_tol * max(1.0, abs(x[j]))
                δ = q - nd.thresh
                m = (rq + nd.max_over) * (1.0 + 1.0e-12) + 8.0 * eps(max(abs(q), abs(nd.thresh))) + 1.0e-300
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
    @inbounds for pid in T.wide_ids
        res = check_fn(pid)
        res != 0 && return res
    end
    return 0
end

##########################################################################
## SolutionCertificate Relation & Batch Distinctness (`_indexed_classes`)
##########################################################################

# Spatial proximity only selects candidates. Equality requires containment in
# a uniqueness box. An unresolved interval overlap cannot establish equality.
@noinline function _arb_certificate_relation(c::SolutionCertificate, other::SolutionCertificate)::Symbol
    _arb_disjoint(c.arb_enclosure, other.arb_enclosure) && return :distinct
    if (!isnothing(other.arb_uniqueness) && _arb_inside(c.arb_enclosure, other.arb_uniqueness)) ||
            (!isnothing(c.arb_uniqueness) && _arb_inside(other.arb_enclosure, c.arb_uniqueness))
        return :same
    end
    return :undecided
end

function _certificate_relation(c, other)
    disjoint(c.enclosure, other.enclosure) && return :distinct
    if !isnothing(c.arb_enclosure) && !isnothing(other.arb_enclosure)
        return @cold _arb_certificate_relation(c, other)::Symbol
    elseif inside(c.enclosure, other.uniqueness) || inside(other.enclosure, c.uniqueness)
        return :same
    end
    return :undecided
end

# Deterministic SplitMix64 hash into [1.0, 2.0): unlike linear Weyl sequences
# `1 + mod(α * i, 1)`, whose differences span a 2D Z-module and collide on
# discrete lattices such as `{±1}^n`, hashed weights avoid Z-linear collisions.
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

function _indexed_classes_kd(certs::AbstractVector{SolutionCertificate})
    N = length(certs)
    first_id = findfirst(is_certified, certs)
    isnothing(first_id) && return zeros(Int, N), Tuple{Int, Int}[]
    n = length(certs[first_id].enclosure)
    index = PackedKDTree(n; is_complex = true, has_radii = true, cap_items = N)
    classes = zeros(Int, N)
    cand = Int[]
    undecided_cand = Tuple{Int, Int}[]
    @inbounds for k in first_id:N
        c = certs[k]
        is_certified(c) || continue
        classes[k] = k
        leaf_u = _kd_gather_cert_for_insert!(cand, index, c.enclosure)
        for prev in cand
            rel = _certificate_relation(certs[prev], c)
            if rel === :same
                uf_union!(classes, prev, k)
            elseif rel === :undecided
                push!(undecided_cand, (prev, k))
            end
        end
        _kd_commit_cert_path!(index, certs, k, c.enclosure, leaf_u)
    end
    @inbounds for k in eachindex(classes)
        iszero(classes[k]) || (classes[k] = uf_find(classes, k))
    end
    undecided = Tuple{Int, Int}[]
    if !isempty(undecided_cand)
        for (i, j) in undecided_cand
            classes[i] == classes[j] || push!(undecided, (i, j))
        end
        sort!(undecided)
    end
    return classes, undecided
end

# Fast O(N log N) outward-rounded two-projection sweep for batch distinctness,
# with automatic fallback to `PackedKDTree` (`_indexed_classes_kd`) if the
# primary 1D projection degenerates (e.g., boxes aligned on a hyperplane
# orthogonal to the primary Weyl vector or dense wide enclosures).
function _indexed_classes(certs::AbstractVector{SolutionCertificate})
    N = length(certs)
    first_id = findfirst(is_certified, certs)
    isnothing(first_id) && return zeros(Int, N), Tuple{Int, Int}[]
    n = length(certs[first_id].enclosure)
    classes = zeros(Int, N)
    cert_ids = Int[]
    sizehint!(cert_ids, N - first_id + 1)
    @inbounds for k in first_id:N
        if is_certified(certs[k])
            classes[k] = k
            push!(cert_ids, k)
        end
    end
    M = length(cert_ids)
    M <= 1 && return classes, Tuple{Int, Int}[]
    n == 0 && return _indexed_classes_kd(certs)

    # Positive coordinate scales from a strided sample of at most 256 roots.
    # Any strictly positive scale preserves exact outward-rounded soundness.
    n_samp = min(M, 256)
    samp_buf = Vector{Float64}(undef, n_samp)
    wa1 = Vector{Float64}(undef, n)
    wb1 = Vector{Float64}(undef, n)
    wab1 = Vector{Float64}(undef, n)
    wa2 = Vector{Float64}(undef, n)
    wb2 = Vector{Float64}(undef, n)
    wab2 = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        ns = 0
        for s in 1:n_samp
            idx = M == n_samp ? s : 1 + div((s - 1) * (M - 1), n_samp - 1)
            v = abs(certs[cert_ids[idx]].solution[i])
            if isfinite(v)
                ns += 1
                samp_buf[ns] = v
            end
        end
        si = 1.0
        if ns > 0
            sort!(view(samp_buf, 1:ns))
            med = samp_buf[(ns + 1) >> 1]
            si = med > 0.0 ? med : (samp_buf[ns] > 0.0 ? samp_buf[ns] : 1.0)
        end
        inv_s = inv(si)
        isfinite(inv_s) || (inv_s = 1.0)
        a1 = _batch_proj_weight(i, _PROJ_SALT_A1) * inv_s
        b1 = _batch_proj_weight(i, _PROJ_SALT_B1) * inv_s
        a2 = _batch_proj_weight(i, _PROJ_SALT_A2) * inv_s
        b2 = _batch_proj_weight(i, _PROJ_SALT_B2) * inv_s
        wa1[i] = a1; wb1[i] = b1; wab1[i] = up(a1 + b1)
        wa2[i] = a2; wb2[i] = b2; wab2[i] = up(a2 + b2)
    end

    γ = (2 * n + 4) * BALL_U
    γ_scale = up(1.0 + γ)
    sub_eps = up((2 * n + 4) * nextfloat(0.0))
    fin_ids = Vector{Int}(undef, M)
    lo1 = Vector{Float64}(undef, M)
    hi1 = Vector{Float64}(undef, M)
    lo2 = Vector{Float64}(undef, M)
    hi2 = Vector{Float64}(undef, M)
    wide_ids = Int[]
    mf = 0
    @inbounds for pos in 1:M
        k = cert_ids[pos]
        enc = certs[k].enclosure
        if !_kd_is_finite_enc(enc)
            push!(wide_ids, k)
            continue
        end
        c1 = 0.0; s1 = 0.0; r1 = 0.0
        c2 = 0.0; s2 = 0.0; r2 = 0.0
        for i in 1:n
            bi = enc[i]
            rx = real(bi.m); ix = imag(bi.m); ri = bi.r
            t1a = wa1[i] * rx; t1b = wb1[i] * ix
            c1 += t1a + t1b
            s1 += abs(t1a) + abs(t1b)
            r1 = muladd(wab1[i], ri, r1)
            t2a = wa2[i] * rx; t2b = wb2[i] * ix
            c2 += t2a + t2b
            s2 += abs(t2a) + abs(t2b)
            r2 = muladd(wab2[i], ri, r2)
        end
        rad1 = up(fma(γ, s1, r1) * γ_scale + sub_eps)
        rad2 = up(fma(γ, s2, r2) * γ_scale + sub_eps)
        l1 = prevfloat(c1 - rad1); h1 = nextfloat(c1 + rad1)
        l2 = prevfloat(c2 - rad2); h2 = nextfloat(c2 + rad2)
        if isfinite(l1) && isfinite(h1) && isfinite(l2) && isfinite(h2)
            mf += 1
            fin_ids[mf] = k
            lo1[mf] = l1; hi1[mf] = h1
            lo2[mf] = l2; hi2[mf] = h2
        else
            push!(wide_ids, k)
        end
    end

    if length(wide_ids) > max(64, M >> 4)
        return _indexed_classes_kd(certs)
    end

    resize!(fin_ids, mf)
    resize!(lo1, mf); resize!(hi1, mf)
    resize!(lo2, mf); resize!(hi2, mf)

    undecided_cand = Tuple{Int, Int}[]
    if mf > 1
        order = sortperm(lo1)
        act_hi1 = Float64[]; sizehint!(act_hi1, 32)
        act_lo2 = Float64[]; sizehint!(act_lo2, 32)
        act_hi2 = Float64[]; sizehint!(act_hi2, 32)
        act_id = Int[]; sizehint!(act_id, 32)
        max_checks = max(65_536, 64 * mf)
        total_checks = 0
        @inbounds for p in 1:mf
            idx = order[p]
            k = fin_ids[idx]
            ck = certs[k]
            lk1 = lo1[idx]
            lk2 = lo2[idx]
            hk2 = hi2[idx]
            w = 0
            n_act = length(act_id)
            for j in 1:n_act
                h1j = act_hi1[j]
                if h1j >= lk1
                    w += 1
                    if w != j
                        act_hi1[w] = h1j
                        act_lo2[w] = act_lo2[j]
                        act_hi2[w] = act_hi2[j]
                        act_id[w] = act_id[j]
                    end
                end
            end
            resize!(act_hi1, w); resize!(act_lo2, w)
            resize!(act_hi2, w); resize!(act_id, w)

            total_checks += w
            if total_checks > max_checks
                return _indexed_classes_kd(certs)
            end

            for j in 1:w
                if act_hi2[j] >= lk2 && hk2 >= act_lo2[j]
                    prev = act_id[j]
                    rel = _certificate_relation(certs[prev], ck)
                    if rel === :same
                        uf_union!(classes, prev, k)
                    elseif rel === :undecided
                        push!(undecided_cand, prev < k ? (prev, k) : (k, prev))
                    end
                end
            end
            push!(act_hi1, hi1[idx])
            push!(act_lo2, lk2)
            push!(act_hi2, hk2)
            push!(act_id, k)
        end
    end

    @inbounds for (wi, wk) in enumerate(wide_ids)
        cw = certs[wk]
        for p in 1:mf
            other = fin_ids[p]
            rel = _certificate_relation(certs[other], cw)
            if rel === :same
                uf_union!(classes, other, wk)
            elseif rel === :undecided
                push!(undecided_cand, other < wk ? (other, wk) : (wk, other))
            end
        end
        for wj in 1:(wi - 1)
            other = wide_ids[wj]
            rel = _certificate_relation(certs[other], cw)
            if rel === :same
                uf_union!(classes, other, wk)
            elseif rel === :undecided
                push!(undecided_cand, other < wk ? (other, wk) : (wk, other))
            end
        end
    end

    @inbounds for k in cert_ids
        classes[k] = uf_find(classes, k)
    end
    undecided = Tuple{Int, Int}[]
    if !isempty(undecided_cand)
        for (i, j) in undecided_cand
            classes[i] == classes[j] || push!(undecided, (i, j))
        end
        sort!(undecided)
    end
    return classes, undecided
end
