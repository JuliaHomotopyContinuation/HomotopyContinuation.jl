# Pure-Julia, thread-safe, hash-consed expression DAG (`Variable` and `Expression`).
# Every unique DAG node is interned once in a monotonic append-only table (`child.id < parent.id`).

@enum UnaryOp::UInt8 begin
    UOP_SIN = 1; UOP_COS = 2; UOP_TAN = 3; UOP_ASIN = 4; UOP_ACOS = 5
    UOP_SINH = 6; UOP_COSH = 7; UOP_TANH = 8; UOP_EXP = 9; UOP_LOG = 10
    UOP_SQRT = 11; UOP_ATAN = 12; UOP_ASINH = 13; UOP_ACOSH = 14
    UOP_ATANH = 15; UOP_CBRT = 16; UOP_LOG1P = 17; UOP_EXPM1 = 18
end

@enum NodeKind::UInt8 begin
    NK_NUM = 1        # numeric literal (exact or inexact, real or complex)
    NK_CONST = 2      # symbolic math constant (:π, :ℯ, :γ, :catalan)
    NK_VAR = 3        # symbolic variable (var_id::Int32)
    NK_ADD = 4        # offset + ∑ c_k * term_k (sorted unit-coeff term IDs)
    NK_MUL = 5        # coeff * ∏ base_k^exp_k (sorted base IDs, nonzero integer exp_k)
    NK_POW = 6        # general non-integer power base^exp
    NK_UNARY = 7      # elementary unary function
end

const MAX_FLAT_TERMS = 32

struct Node
    kind::NodeKind
    num::LitVal
    sym::Symbol
    aux::Int32
    aux2::Int32
    pool_off::Int32
    pool_len::Int32
end

const _EMPTY_ADD_VEC = Tuple{Int32, LitVal}[]
const _EMPTY_MUL_VEC = Tuple{Int32, Int64}[]
const _EMPTY_ADD_VIEW = @view _EMPTY_ADD_VEC[1:0]
const _EMPTY_MUL_VIEW = @view _EMPTY_MUL_VEC[1:0]

const POOL_CHUNK_SHIFT = 14
const POOL_CHUNK_SIZE = 1 << POOL_CHUNK_SHIFT
const POOL_CHUNK_MASK = POOL_CHUNK_SIZE - 1
const POOL_MAX_CHUNKS = 32768
const POOL_SCRATCH_INIT_CHUNKS = 16
const ARENA_SCRATCH_INIT_CHUNKS = 16
const SCRATCH_FIRST_CHUNK = 128

# Most temporary arenas need only a few nodes. Grow their first chunk on
# demand. Copy instead of resizing so that previously returned views stay
# valid. Global chunks remain full sized and never move under readers.
function _grow_first_chunk(old::Vector{T}, needed::Int, limit::Int) where {T}
    buf = Vector{T}(undef, min(limit, max(needed, 8 * length(old))))
    return copyto!(buf, 1, old, 1, length(old))
end

mutable struct ChunkedPool{T}
    chunks::Memory{Vector{T}}
    len::Int64
    base_off::Int64
    oversized::Vector{Vector{T}}
    base_oversized::Int
    n_chunks::Int
    const first_capacity::Int
end

ChunkedPool{T}(
    base_off::Int64 = Int64(0), base_oversized::Int = 0,
    init_chunks::Int = POOL_MAX_CHUNKS, first_capacity::Int = POOL_CHUNK_SIZE
) where {T} =
    ChunkedPool{T}(Memory{Vector{T}}(undef, init_chunks), Int64(0), base_off, Vector{T}[], base_oversized, 0, first_capacity)

function _grow_chunk_mem(old::Memory{Vector{T}}, c_idx::Int, max_chunks::Int) where {T}
    new_len = min(max_chunks, max(c_idx, 2 * length(old)))
    c_idx <= new_len || error("DAGArena capacity exceeded")
    grown = Memory{Vector{T}}(undef, new_len)
    @inbounds for i in 1:length(old)
        isassigned(old, i) && (grown[i] = old[i])
    end
    return grown
end

function _pool_alloc_slot_unlocked!(pool::ChunkedPool{T}, L::Int) where {T}
    pos = pool.len
    rem = POOL_CHUNK_SIZE - (pos & POOL_CHUNK_MASK)
    L > rem && (pos += rem)
    global_off = pool.base_off + pos + 1
    global_off <= typemax(Int32) || error("DAGArena pool capacity exceeded")
    c_idx = Int(pos >>> POOL_CHUNK_SHIFT) + 1
    slot = Int(pos & POOL_CHUNK_MASK) + 1
    c_idx > length(pool.chunks) && (pool.chunks = _grow_chunk_mem(pool.chunks, c_idx, POOL_MAX_CHUNKS))
    if !isassigned(pool.chunks, c_idx)
        capacity = c_idx == 1 ? max(L, pool.first_capacity) : POOL_CHUNK_SIZE
        pool.chunks[c_idx] = Vector{T}(undef, capacity)
        pool.n_chunks += 1
    elseif c_idx == 1 && slot + L - 1 > length(pool.chunks[1])
        pool.chunks[1] = _grow_first_chunk(pool.chunks[1], slot + L - 1, POOL_CHUNK_SIZE)
    end
    pool.len = pos + L
    return (@inbounds(pool.chunks[c_idx]), slot, Int32(global_off))
end

function _pool_alloc_unlocked!(pool::ChunkedPool{T}, src::AbstractVector{T}) where {T}
    L = length(src)
    L == 0 && return (Int32(0), Int32(0))
    if L > POOL_CHUNK_SIZE
        push!(pool.oversized, Vector{T}(src))
        return (Int32(-(pool.base_oversized + length(pool.oversized))), Int32(L))
    end
    vec, slot, goff = _pool_alloc_slot_unlocked!(pool, L)
    @inbounds for i in 1:L
        vec[slot + i - 1] = src[i]
    end
    return (goff, Int32(L))
end

function _pool_alloc1_unlocked!(pool::ChunkedPool{T}, item::T) where {T}
    vec, slot, goff = _pool_alloc_slot_unlocked!(pool, 1)
    @inbounds vec[slot] = item
    return (goff, Int32(1))
end

const ARENA_CHUNK_SHIFT = 12
const ARENA_CHUNK_SIZE = 1 << ARENA_CHUNK_SHIFT
const ARENA_CHUNK_MASK = ARENA_CHUNK_SIZE - 1
const ARENA_MAX_CHUNKS = 16384

mutable struct DAGArena
    lock::ReentrantLock
    parent::Union{Nothing, DAGArena}
    base_nnodes::Int32
    base_nvars::Int32
    base_big::NTuple{7, Int64}
    chunks::Memory{Vector{Node}}
    nnodes::Int32
    n_node_chunks::Int
    add_pool::ChunkedPool{Tuple{Int32, LitVal}}
    mul_pool::ChunkedPool{Tuple{Int32, Int64}}
    big_literals::Union{Nothing, _BigLitPool}
    intern_ids::Vector{Int32}
    intern_hashes::Vector{UInt64}
    intern_count::Int
    var_names::Vector{Symbol}
    var_by_name::Dict{Symbol, Int32}
    var_expr_id::Vector{Int32}
    unique_counter::Int64
end

function _make_arena(
        parent::Union{Nothing, DAGArena} = nothing,
        base_nnodes::Int32 = Int32(0), base_nvars::Int32 = Int32(0),
        base_add_off::Int64 = Int64(0), base_mul_off::Int64 = Int64(0),
        base_add_ov::Int = 0, base_mul_ov::Int = 0,
        base_big::NTuple{7, Int64} = _ZERO_BIG_BASE,
        init_unique::Int64 = Int64(0), init_cap::Int = 256,
    )
    node_cap = ARENA_SCRATCH_INIT_CHUNKS
    pool_cap = POOL_SCRATCH_INIT_CHUNKS
    first_capacity = parent === nothing ? POOL_CHUNK_SIZE : SCRATCH_FIRST_CHUNK
    return DAGArena(
        ReentrantLock(), parent, base_nnodes, base_nvars, base_big,
        Memory{Vector{Node}}(undef, node_cap), Int32(0), 0,
        ChunkedPool{Tuple{Int32, LitVal}}(base_add_off, base_add_ov, pool_cap, first_capacity),
        ChunkedPool{Tuple{Int32, Int64}}(base_mul_off, base_mul_ov, pool_cap, first_capacity),
        nothing,
        zeros(Int32, init_cap), zeros(UInt64, init_cap), 0,
        Symbol[], Dict{Symbol, Int32}(), Int32[], init_unique,
    )
end

const ARENA = _make_arena()
const _ACTIVE_SCRATCH_COUNT = Threads.Atomic{Int}(0)

@inline function _current_arena()::DAGArena
    _ACTIVE_SCRATCH_COUNT[] == 0 && return ARENA
    return get(task_local_storage(), :_hc_dag_arena, ARENA)::DAGArena
end

# Arena-scoped arbitrary-precision literal side pool (lazily initialized on first
# non-inline literal in an arena, chained via immutable `base_big` snapshots just like
# `base_nnodes` / `base_nvars`, and protected by `arena.lock` in strict child -> parent order).
@inline function _ensure_big_literals_unlocked!(arena::DAGArena)::_BigLitPool
    p = arena.big_literals
    if p === nothing
        p = _BigLitPool()
        arena.big_literals = p
    end
    return p
end

@inline function _snapshot_big_unlocked(arena::DAGArena)::NTuple{7, Int64}
    p = arena.big_literals
    p === nothing && return arena.base_big
    b = arena.base_big
    lens = _big_pool_lens(p)
    return ntuple(i -> @inbounds(b[i] + lens[i]), Val(7))
end

@noinline function _probe_big_lit_ancestors(arena::DAGArena, ::Val{S}, key)::Int64 where {S}
    cur = arena
    while cur.parent !== nothing
        lim = @inbounds cur.base_big[S]
        lim == 0 && return Int64(0)
        anc = cur.parent::DAGArena
        if lim > @inbounds(anc.base_big[S])
            lock(anc.lock)
            found = try
                ap = anc.big_literals
                ap === nothing ? Int64(0) : get(_big_idx(ap, Val(S)), key, Int64(0))
            finally
                unlock(anc.lock)
            end
            (found != 0 && found <= lim) && return found
        end
        cur = anc
    end
    return Int64(0)
end

@noinline function _store_big_lit_in(arena::DAGArena, tag::LitTag, ::Val{S}, x::T)::LitVal where {S, T}
    key = _big_key(x)
    lock(arena.lock)
    try
        p = arena.big_literals
        if p !== nothing
            existing = get(_big_idx(p, Val(S)), key, Int64(0))
            existing != 0 && return LitVal(tag, UInt64(existing), UInt64(0))
        end
        if arena.parent !== nothing
            anc_idx = _probe_big_lit_ancestors(arena, Val(S), key)
            anc_idx != 0 && return LitVal(tag, UInt64(anc_idx), UInt64(0))
        end
        pool = _ensure_big_literals_unlocked!(arena)
        vec = _big_vec(pool, Val(S))
        push!(vec, x)
        global_idx = @inbounds(arena.base_big[S]) + Int64(length(vec))
        _big_idx(pool, Val(S))[key] = global_idx
        return LitVal(tag, UInt64(global_idx), UInt64(0))
    finally
        unlock(arena.lock)
    end
end

@inline _store_big_lit(tag::LitTag, slot::Val{S}, x::T) where {S, T} =
    _store_big_lit_in(_current_arena(), tag, slot, x)

@noinline function _get_big_lit_in(arena::DAGArena, ::Val{S}, idx::UInt64) where {S}
    i64 = Int64(idx)
    while arena.parent !== nothing && i64 <= @inbounds(arena.base_big[S])
        arena = arena.parent::DAGArena
    end
    local_idx = Int(i64 - @inbounds(arena.base_big[S]))
    lock(arena.lock)
    try
        return @inbounds _big_vec(arena.big_literals::_BigLitPool, Val(S))[local_idx]
    finally
        unlock(arena.lock)
    end
end

@inline _get_big_lit(slot::Val{S}, idx::UInt64) where {S} =
    _get_big_lit_in(_current_arena(), slot, idx)

# Promote a big `LitVal` owned by a detached scratch arena `src` into its parent `dst`.
@noinline function _promote_lit(v::LitVal, src::DAGArena, dst::DAGArena)::LitVal
    t = v.tag
    t <= LIT_CF64 && return v
    p = src.big_literals
    p === nothing && return v
    pool = p::_BigLitPool
    idx = Int64(v.a)
    if t === LIT_BIGINT
        idx <= src.base_big[1] && return v
        return _store_big_lit_in(dst, t, Val(1), @inbounds(pool.bigints[Int(idx - src.base_big[1])]))
    elseif t === LIT_BIGFLOAT
        idx <= src.base_big[2] && return v
        return _store_big_lit_in(dst, t, Val(2), @inbounds(pool.bigfloats[Int(idx - src.base_big[2])]))
    elseif t === LIT_RATBIG
        idx <= src.base_big[3] && return v
        return _store_big_lit_in(dst, t, Val(3), @inbounds(pool.ratbigs[Int(idx - src.base_big[3])]))
    elseif t === LIT_CBIGINT
        idx <= src.base_big[4] && return v
        return _store_big_lit_in(dst, t, Val(4), @inbounds(pool.cbigints[Int(idx - src.base_big[4])]))
    elseif t === LIT_CBIGFLOAT
        idx <= src.base_big[5] && return v
        return _store_big_lit_in(dst, t, Val(5), @inbounds(pool.cbigfloats[Int(idx - src.base_big[5])]))
    elseif t === LIT_CRAT64
        idx <= src.base_big[6] && return v
        return _store_big_lit_in(dst, t, Val(6), @inbounds(pool.crat64s[Int(idx - src.base_big[6])]))
    else
        idx <= src.base_big[7] && return v
        return _store_big_lit_in(dst, t, Val(7), @inbounds(pool.cratbigs[Int(idx - src.base_big[7])]))
    end
end

@inline function _node_in(arena::DAGArena, id::Int32)
    while arena.parent !== nothing && id <= arena.base_nnodes
        arena = arena.parent::DAGArena
    end
    idx0 = Int(id - arena.base_nnodes) - 1
    return @inbounds arena.chunks[(idx0 >>> ARENA_CHUNK_SHIFT) + 1][(idx0 & ARENA_CHUNK_MASK) + 1]
end
@inline _node(id::Int32) = _node_in(_current_arena(), id)

# A closure in `_pool_slice_in` would box `pool` and make every access type unstable.
@noinline function _oversized_slice(arena::DAGArena, pool::ChunkedPool, idx::Int)
    lock(arena.lock)
    try
        return @inbounds pool.oversized[idx - pool.base_oversized]
    finally
        unlock(arena.lock)
    end
end

@inline function _pool_slice_in(arena::DAGArena, ::Val{F}, empty_view, off::Int32, len::Int32) where {F}
    len == Int32(0) && return empty_view
    if off < Int32(0)
        idx = Int(-off)
        while arena.parent !== nothing && idx <= getfield(arena, F).base_oversized
            arena = arena.parent::DAGArena
        end
        return @inbounds @view _oversized_slice(arena, getfield(arena, F), idx)[1:Int(len)]
    end
    off64 = Int64(off)
    while arena.parent !== nothing && off64 <= getfield(arena, F).base_off
        arena = arena.parent::DAGArena
    end
    pool = getfield(arena, F)
    pos0 = off64 - pool.base_off - 1
    c_idx = Int(pos0 >>> POOL_CHUNK_SHIFT) + 1
    slot = Int(pos0 & POOL_CHUNK_MASK) + 1
    return @inbounds @view pool.chunks[c_idx][slot:(slot + Int(len) - 1)]
end
@inline _add_terms_in(arena::DAGArena, off::Int32, len::Int32) =
    _pool_slice_in(arena, Val(:add_pool), _EMPTY_ADD_VIEW, off, len)
@inline _mul_factors_in(arena::DAGArena, off::Int32, len::Int32) =
    _pool_slice_in(arena, Val(:mul_pool), _EMPTY_MUL_VIEW, off, len)

@inline function Base.getproperty(nd::Node, s::Symbol)
    s === :add_terms && return _add_terms_in(_current_arena(), getfield(nd, :pool_off), getfield(nd, :pool_len))
    s === :mul_factors && return _mul_factors_in(_current_arena(), getfield(nd, :pool_off), getfield(nd, :pool_len))
    return getfield(nd, s)
end

# Structural hashing & unified open-addressed hash-consing
const _DAG_HASH_SEED = 0x9e3779b97f4a7c15 % UInt
function _hash_header(kind::NodeKind, num::LitVal, sym::Symbol, aux::Int32, aux2::Int32)::UInt64
    return UInt64(hash(aux2, hash(aux, hash(sym, _lit_hash(num, hash(kind, _DAG_HASH_SEED))))))
end
function _hash_add(offset::LitVal, terms::AbstractVector{Tuple{Int32, LitVal}})::UInt64
    h = _hash_header(NK_ADD, offset, :none, Int32(0), Int32(0)) % UInt
    @inbounds for (id, c) in terms
        h = _lit_hash(c, hash(id, h))
    end
    return UInt64(h)
end
function _hash_mul(c::LitVal, facs::AbstractVector{Tuple{Int32, Int64}})::UInt64
    h = _hash_header(NK_MUL, c, :none, Int32(0), Int32(0)) % UInt
    @inbounds for (id, e) in facs
        h = hash(e, hash(id, h))
    end
    return UInt64(h)
end
_hash_mul1(c::LitVal, bid::Int32, bexp::Int64)::UInt64 =
    UInt64(hash(bexp, hash(bid, _hash_header(NK_MUL, c, :none, Int32(0), Int32(0)) % UInt)))

function _match_add(
        arena::DAGArena, nd::Node, offset::LitVal,
        terms::AbstractVector{Tuple{Int32, LitVal}}
    )
    (
        getfield(nd, :kind) === NK_ADD && Int(getfield(nd, :pool_len)) == length(terms) &&
            _lit_same(getfield(nd, :num), offset)
    ) || return false
    existing = _add_terms_in(arena, getfield(nd, :pool_off), getfield(nd, :pool_len))
    @inbounds for i in 1:length(terms)
        (existing[i][1] == terms[i][1] && _lit_same(existing[i][2], terms[i][2])) || return false
    end
    return true
end
function _match_mul(
        arena::DAGArena, nd::Node, c::LitVal,
        facs::AbstractVector{Tuple{Int32, Int64}}
    )
    (
        getfield(nd, :kind) === NK_MUL && Int(getfield(nd, :pool_len)) == length(facs) &&
            _lit_same(getfield(nd, :num), c)
    ) || return false
    existing = _mul_factors_in(arena, getfield(nd, :pool_off), getfield(nd, :pool_len))
    @inbounds for i in 1:length(facs)
        existing[i] == facs[i] || return false
    end
    return true
end

function _rehash_intern_unlocked!(arena::DAGArena)
    old_ids, old_hashes = arena.intern_ids, arena.intern_hashes
    new_cap = length(old_ids) << 1
    new_ids, new_hashes = zeros(Int32, new_cap), zeros(UInt64, new_cap)
    mask = new_cap - 1
    @inbounds for i in 1:length(old_ids)
        id = old_ids[i]
        id == Int32(0) && continue
        h = old_hashes[i]
        pos = Int(h & mask) + 1
        while new_ids[pos] != Int32(0)
            pos = (pos & mask) + 1
        end
        new_ids[pos] = id; new_hashes[pos] = h
    end
    arena.intern_ids = new_ids
    arena.intern_hashes = new_hashes
    return nothing
end

function _insert_node_unlocked!(arena::DAGArena, nd::Node, h::UInt64)::Int32
    new_local = arena.nnodes + Int32(1)
    new_id = arena.base_nnodes + new_local
    idx0 = Int(new_local) - 1
    c_idx = (idx0 >>> ARENA_CHUNK_SHIFT) + 1
    slot = (idx0 & ARENA_CHUNK_MASK) + 1
    c_idx > length(arena.chunks) && (arena.chunks = _grow_chunk_mem(arena.chunks, c_idx, ARENA_MAX_CHUNKS))
    if !isassigned(arena.chunks, c_idx)
        capacity = c_idx == 1 && arena.parent !== nothing ? SCRATCH_FIRST_CHUNK : ARENA_CHUNK_SIZE
        arena.chunks[c_idx] = Vector{Node}(undef, capacity)
        arena.n_node_chunks += 1
    elseif c_idx == 1 && slot > length(arena.chunks[1])
        arena.chunks[1] = _grow_first_chunk(arena.chunks[1], slot, ARENA_CHUNK_SIZE)
    end
    @inbounds arena.chunks[c_idx][slot] = nd
    arena.nnodes = new_local

    (arena.intern_count + 1) * 10 >= length(arena.intern_ids) * 7 && _rehash_intern_unlocked!(arena)
    ids, hashes = arena.intern_ids, arena.intern_hashes
    mask = length(ids) - 1
    pos = Int(h & mask) + 1
    @inbounds while ids[pos] != Int32(0)
        pos = (pos & mask) + 1
    end
    @inbounds ids[pos] = new_id; @inbounds hashes[pos] = h
    arena.intern_count += 1
    return new_id
end

@inline function _all_in_parent_add(terms::AbstractVector{Tuple{Int32, LitVal}}, base::Int32)::Bool
    @inbounds for i in eachindex(terms)
        terms[i][1] <= base || return false
    end
    return true
end
@inline function _all_in_parent_mul(facs::AbstractVector{Tuple{Int32, Int64}}, base::Int32)::Bool
    @inbounds for i in eachindex(facs)
        facs[i][1] <= base || return false
    end
    return true
end

@noinline function _probe_leaf_unlocked(
        arena::DAGArena, max_id::Int32, h::UInt64,
        kind::NodeKind, num::LitVal, sym::Symbol, aux::Int32, aux2::Int32
    )::Int32
    ids, hashes = arena.intern_ids, arena.intern_hashes
    mask = length(ids) - 1
    pos = Int(h & mask) + 1
    @inbounds while (cid = ids[pos]) != Int32(0)
        if hashes[pos] == h && cid <= max_id
            nd = _node_in(arena, cid)
            if getfield(nd, :kind) === kind && getfield(nd, :aux) == aux &&
                    getfield(nd, :aux2) == aux2 && getfield(nd, :sym) === sym &&
                    _lit_same(getfield(nd, :num), num)
                return cid
            end
        end
        pos = (pos & mask) + 1
    end
    return Int32(0)
end

@noinline function _probe_add_unlocked(
        arena::DAGArena, max_id::Int32, h::UInt64,
        offset::LitVal, terms::AbstractVector{Tuple{Int32, LitVal}}
    )::Int32
    ids, hashes = arena.intern_ids, arena.intern_hashes
    mask = length(ids) - 1
    pos = Int(h & mask) + 1
    @inbounds while (cid = ids[pos]) != Int32(0)
        if hashes[pos] == h && cid <= max_id && _match_add(arena, _node_in(arena, cid), offset, terms)
            return cid
        end
        pos = (pos & mask) + 1
    end
    return Int32(0)
end

@noinline function _probe_mul_unlocked(
        arena::DAGArena, max_id::Int32, h::UInt64,
        c::LitVal, facs::AbstractVector{Tuple{Int32, Int64}}
    )::Int32
    ids, hashes = arena.intern_ids, arena.intern_hashes
    mask = length(ids) - 1
    pos = Int(h & mask) + 1
    @inbounds while (cid = ids[pos]) != Int32(0)
        if hashes[pos] == h && cid <= max_id && _match_mul(arena, _node_in(arena, cid), c, facs)
            return cid
        end
        pos = (pos & mask) + 1
    end
    return Int32(0)
end

@noinline function _probe_mul1_unlocked(
        arena::DAGArena, max_id::Int32, h::UInt64,
        c::LitVal, bid::Int32, bexp::Int64
    )::Int32
    ids, hashes = arena.intern_ids, arena.intern_hashes
    mask = length(ids) - 1
    pos = Int(h & mask) + 1
    @inbounds while (cid = ids[pos]) != Int32(0)
        if hashes[pos] == h && cid <= max_id
            nd = _node_in(arena, cid)
            if getfield(nd, :kind) === NK_MUL && getfield(nd, :pool_len) == Int32(1) &&
                    _lit_same(getfield(nd, :num), c) &&
                    _mul_factors_in(arena, getfield(nd, :pool_off), Int32(1))[1] == (bid, bexp)
                return cid
            end
        end
        pos = (pos & mask) + 1
    end
    return Int32(0)
end

@noinline function _intern_leaf_unlocked!(
        arena::DAGArena, kind::NodeKind, num::LitVal,
        sym::Symbol, aux::Int32, aux2::Int32
    )::Int32
    h = _hash_header(kind, num, sym, aux, aux2)
    cid = _probe_leaf_unlocked(arena, typemax(Int32), h, kind, num, sym, aux, aux2)
    cid != Int32(0) && return cid
    in_parent = kind === NK_NUM || kind === NK_CONST ||
        (kind === NK_UNARY && aux2 <= arena.base_nnodes) ||
        (kind === NK_POW && aux <= arena.base_nnodes && aux2 <= arena.base_nnodes)
    if in_parent && arena.parent !== nothing
        cur = arena
        while cur.parent !== nothing
            lim, anc = cur.base_nnodes, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                _probe_leaf_unlocked(anc, lim, h, kind, num, sym, aux, aux2)
            finally
                unlock(anc.lock)
            end
            found != Int32(0) && return found
            cur = anc
        end
    end
    return _insert_node_unlocked!(arena, Node(kind, num, sym, aux, aux2, Int32(0), Int32(0)), h)
end

@noinline function _intern_leaf!(kind::NodeKind, num::LitVal, sym::Symbol, aux::Int32, aux2::Int32)::Int32
    arena = _current_arena()
    lock(arena.lock)
    res = try
        _intern_leaf_unlocked!(arena, kind, num, sym, aux, aux2)
    finally
        unlock(arena.lock)
    end
    return res
end

@noinline function _intern_add_unlocked!(
        arena::DAGArena, h::UInt64, offset::LitVal, terms::AbstractVector{Tuple{Int32, LitVal}}
    )::Int32
    cid = _probe_add_unlocked(arena, typemax(Int32), h, offset, terms)
    cid != Int32(0) && return cid
    if arena.parent !== nothing && _all_in_parent_add(terms, arena.base_nnodes)
        cur = arena
        while cur.parent !== nothing
            lim, anc = cur.base_nnodes, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                _probe_add_unlocked(anc, lim, h, offset, terms)
            finally
                unlock(anc.lock)
            end
            found != Int32(0) && return found
            cur = anc
        end
    end
    off, len = _pool_alloc_unlocked!(arena.add_pool, terms)
    return _insert_node_unlocked!(arena, Node(NK_ADD, offset, :none, Int32(0), Int32(0), off, len), h)
end

@noinline function _intern_add!(offset::LitVal, terms::AbstractVector{Tuple{Int32, LitVal}})::Int32
    arena = _current_arena()
    h = _hash_add(offset, terms)
    lock(arena.lock)
    res = try
        _intern_add_unlocked!(arena, h, offset, terms)
    finally
        unlock(arena.lock)
    end
    return res
end

@noinline function _intern_mul_unlocked!(
        arena::DAGArena, h::UInt64, c::LitVal, facs::AbstractVector{Tuple{Int32, Int64}}
    )::Int32
    cid = _probe_mul_unlocked(arena, typemax(Int32), h, c, facs)
    cid != Int32(0) && return cid
    if arena.parent !== nothing && _all_in_parent_mul(facs, arena.base_nnodes)
        cur = arena
        while cur.parent !== nothing
            lim, anc = cur.base_nnodes, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                _probe_mul_unlocked(anc, lim, h, c, facs)
            finally
                unlock(anc.lock)
            end
            found != Int32(0) && return found
            cur = anc
        end
    end
    off, len = _pool_alloc_unlocked!(arena.mul_pool, facs)
    return _insert_node_unlocked!(arena, Node(NK_MUL, c, :none, Int32(0), Int32(0), off, len), h)
end

@noinline function _intern_mul!(c::LitVal, facs::AbstractVector{Tuple{Int32, Int64}})::Int32
    arena = _current_arena()
    h = _hash_mul(c, facs)
    lock(arena.lock)
    res = try
        _intern_mul_unlocked!(arena, h, c, facs)
    finally
        unlock(arena.lock)
    end
    return res
end

@noinline function _intern_mul_single_unlocked!(
        arena::DAGArena, h::UInt64, c::LitVal, bid::Int32, bexp::Int64
    )::Int32
    cid = _probe_mul1_unlocked(arena, typemax(Int32), h, c, bid, bexp)
    cid != Int32(0) && return cid
    if arena.parent !== nothing && bid <= arena.base_nnodes
        cur = arena
        while cur.parent !== nothing
            lim, anc = cur.base_nnodes, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                _probe_mul1_unlocked(anc, lim, h, c, bid, bexp)
            finally
                unlock(anc.lock)
            end
            found != Int32(0) && return found
            cur = anc
        end
    end
    off, len = _pool_alloc1_unlocked!(arena.mul_pool, (bid, bexp))
    return _insert_node_unlocked!(arena, Node(NK_MUL, c, :none, Int32(0), Int32(0), off, len), h)
end

@noinline function _intern_mul_single!(c::LitVal, bid::Int32, bexp::Int64)::Int32
    arena = _current_arena()
    h = _hash_mul1(c, bid, bexp)
    lock(arena.lock)
    res = try
        _intern_mul_single_unlocked!(arena, h, c, bid, bexp)
    finally
        unlock(arena.lock)
    end
    return res
end

@noinline function _intern_mul_reuse_unlocked!(
        arena::DAGArena, h::UInt64, c::LitVal, off::Int32, len::Int32, facs
    )::Int32
    cid = _probe_mul_unlocked(arena, typemax(Int32), h, c, facs)
    cid != Int32(0) && return cid
    if arena.parent !== nothing && _all_in_parent_mul(facs, arena.base_nnodes)
        cur = arena
        while cur.parent !== nothing
            lim, anc = cur.base_nnodes, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                _probe_mul_unlocked(anc, lim, h, c, facs)
            finally
                unlock(anc.lock)
            end
            found != Int32(0) && return found
            cur = anc
        end
    end
    return _insert_node_unlocked!(arena, Node(NK_MUL, c, :none, Int32(0), Int32(0), off, len), h)
end

@noinline function _intern_mul_reuse!(c::LitVal, src_nd::Node)::Int32
    arena = _current_arena()
    off, len = getfield(src_nd, :pool_off), getfield(src_nd, :pool_len)
    facs = _mul_factors_in(arena, off, len)
    h = _hash_mul(c, facs)
    lock(arena.lock)
    res = try
        _intern_mul_reuse_unlocked!(arena, h, c, off, len, facs)
    finally
        unlock(arena.lock)
    end
    return res
end

"""
    arena_stats()

Returns a named tuple with the number of nodes, variables and big numbers that are currently stored for
all symbolic expressions. The field `is_scratch` is `true` inside of `ModelKit.with_arena`.
"""
arena_stats() = _arena_stats(_current_arena())
function _arena_stats(arena::DAGArena)
    lock(arena.lock)
    res = try
        (
            nodes = Int(arena.nnodes), node_chunks = arena.n_node_chunks,
            add_pool_entries = Int(arena.add_pool.len), mul_pool_entries = Int(arena.mul_pool.len),
            big_literals = arena.big_literals === nothing ? 0 : _big_pool_total(arena.big_literals::_BigLitPool),
            variables = length(arena.var_names), intern_capacity = length(arena.intern_ids),
            is_scratch = arena.parent !== nothing,
        )
    finally
        unlock(arena.lock)
    end
    return res
end

function _big_literal_counts(arena::DAGArena = _current_arena())
    lock(arena.lock)
    res = try
        p = arena.big_literals
        if p === nothing
            (
                bigints = 0, bigfloats = 0, ratbigs = 0,
                cbigints = 0, cbigfloats = 0, crat64s = 0, cratbigs = 0,
            )
        else
            (
                bigints = length(p.bigints),
                bigfloats = length(p.bigfloats),
                ratbigs = length(p.ratbigs),
                cbigints = length(p.cbigints),
                cbigfloats = length(p.cbigfloats),
                crat64s = length(p.crat64s),
                cratbigs = length(p.cratbigs),
            )
        end
    finally
        unlock(arena.lock)
    end
    return res
end

function Base.show(io::IO, arena::DAGArena)
    stats = _arena_stats(arena)
    return print(
        io, stats.is_scratch ? "Temporary DAGArena" : "DAGArena",
        " with ", _count_noun(stats.nodes, "node"), " and ", _count_noun(stats.variables, "variable")
    )
end

"""
    with_arena(f)

Run `f()` and afterwards free the memory of all expressions and variables which were created by `f`.
This is useful for large symbolic computations where only the final result is needed. Inside of `f` all existing
expressions can be used. Note that the expressions and variables created by `f` are invalid afterwards.
Therefore, `f` should only return values which do not depend on them, such as numbers or
`InstructionSequence`s.
"""
function with_arena(f::F) where {F}
    parent = _current_arena()
    lock(parent.lock)
    snap = try
        (
            parent.base_nnodes + parent.nnodes,
            parent.base_nvars + Int32(length(parent.var_names)),
            parent.add_pool.base_off + parent.add_pool.len,
            parent.mul_pool.base_off + parent.mul_pool.len,
            parent.add_pool.base_oversized + length(parent.add_pool.oversized),
            parent.mul_pool.base_oversized + length(parent.mul_pool.oversized),
            _snapshot_big_unlocked(parent),
            parent.unique_counter,
        )
    finally
        unlock(parent.lock)
    end
    scratch = _make_arena(parent, snap..., 256)
    tls = task_local_storage()
    had_prev = haskey(tls, :_hc_dag_arena)
    prev = had_prev ? tls[:_hc_dag_arena] : nothing
    Threads.atomic_add!(_ACTIVE_SCRATCH_COUNT, 1)
    tls[:_hc_dag_arena] = scratch
    try
        return f()
    finally
        had_prev ? (tls[:_hc_dag_arena] = prev) : delete!(tls, :_hc_dag_arena)
        Threads.atomic_sub!(_ACTIVE_SCRATCH_COUNT, 1)
    end
end

const ID_ZERO = _intern_leaf!(NK_NUM, LIT_ZERO, :none, Int32(0), Int32(0))
const ID_ONE = _intern_leaf!(NK_NUM, LIT_ONE, :none, Int32(0), Int32(0))
const ID_MONE = _intern_leaf!(NK_NUM, LIT_MONE, :none, Int32(0), Int32(0))
const ID_TWO = _intern_leaf!(NK_NUM, LIT_TWO, :none, Int32(0), Int32(0))
const ID_IM = _intern_leaf!(NK_NUM, LIT_IM, :none, Int32(0), Int32(0))

########################
## Variable & Expression
########################

"""
    Expression <: Number

A symbolic expression. Arithmetic with [`Variable`](@ref)s yields expressions.

```julia-repl
julia> Expression(2)
2

julia> Expression(Variable(:x))
x
```
"""
struct Expression <: Number
    id::Int32
    global _expr_from_id(id::Int32) = new(id)
end

"""
    Variable(name::Union{Symbol,String}, indices...) <: Number

A data structure representing a variable. Usually, variables are declared with [`@var`](@ref).

```julia-repl
julia> Variable(:a)
a

julia> Variable(:x, 1)
x₁

julia> Variable(:x, 10, 5)
x₁₀₋₅
```

### Equality and ordering

Variables are identified by their `name` and `indices`.
That is, two variables are equal if and only if they have the same `name` and `indices`.

```julia-repl
julia> Variable(:a) == Variable(:a)
true

julia> Variable(:a, 1) == Variable(:a, 2)
false
```

Similarly, variables are first ordered lexicographically by their name and then by their indices.

```julia-repl
julia> Variable(:a, 1) < Variable(:a, 2)
true

julia> Variable(:a, 1) < Variable(:b, 1)
true
```
"""
struct Variable <: Number
    var_id::Int32
    expr_id::Int32
    global _make_var(vid::Int32, eid::Int32) = new(vid, eid)
end

"""
The union of the types `Expression` and `Variable`.
"""
const Symbolic = Union{Expression, Variable}
const Basic = Symbolic

@noinline function _intern_var_unlocked!(arena::DAGArena, s::Symbol)::Variable
    vid = get(arena.var_by_name, s, Int32(0))
    vid != 0 && return _make_var(vid, arena.var_expr_id[Int(vid - arena.base_nvars)])
    if arena.parent !== nothing
        cur = arena
        while cur.parent !== nothing
            vlim, anc = cur.base_nvars, cur.parent::DAGArena
            lock(anc.lock)
            found = try
                av = get(anc.var_by_name, s, Int32(0))
                (av != 0 && av <= vlim) ? _make_var(av, anc.var_expr_id[Int(av - anc.base_nvars)]) : nothing
            finally
                unlock(anc.lock)
            end
            found !== nothing && return found::Variable
            cur = anc
        end
    end
    vid = arena.base_nvars + Int32(length(arena.var_names) + 1)
    push!(arena.var_names, s)
    arena.var_by_name[s] = vid
    eid = _intern_leaf_unlocked!(arena, NK_VAR, LIT_ZERO, s, vid, Int32(0))
    push!(arena.var_expr_id, eid)
    return _make_var(vid, eid)
end

function Variable(s::Symbol)::Variable
    arena = _current_arena()
    lock(arena.lock)
    res = try
        _intern_var_unlocked!(arena, s)
    finally
        unlock(arena.lock)
    end
    return res
end
Variable(s::AbstractString) = Variable(Symbol(s))

const SUBSCRIPTS = ('₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉')
@inline _is_subscript_digit(c::Char) = '₀' <= c <= '₉'
@inline _subscript_to_digit(c::Char) = Int(c) - Int('₀')
function _map_subscripts(index::Integer)
    s = string(index)
    io = IOBuffer()
    for c in s
        if '0' <= c <= '9'
            write(io, SUBSCRIPTS[Int(c) - Int('0') + 1])
        else
            write(io, c)
        end
    end
    return String(take!(io))
end

Variable(prefix::Union{Symbol, AbstractString}, indices::Integer...) =
    Variable("$(prefix)$(join(_map_subscripts.(indices), "₋"))")

name(v::Variable) = _node(v.expr_id).sym
Base.Symbol(v::Variable) = name(v)
to_string(x::Symbolic) = string(x)

function sort_key(v::Variable)
    nm = String(name(v))
    sub_start = findnext(_is_subscript_digit, nm, 1)
    isnothing(sub_start) && return (nm, Int[])
    suffix = @view nm[sub_start:end]
    for c in suffix
        (c == '₋' || _is_subscript_digit(c)) || return (nm, Int[])
    end
    var_base = nm[1:prevind(nm, sub_start)]
    parts = split(suffix, "₋")
    indices = Vector{Int}(undef, length(parts))
    for (k, s) in enumerate(parts)
        acc = 0
        for c in s
            acc = acc * 10 + _subscript_to_digit(c)
        end
        indices[k] = acc
    end
    return (var_base, reverse!(indices))
end

Base.isless(a::Variable, b::Variable) = isless(sort_key(a), sort_key(b))

Base.:(==)(a::Variable, b::Variable) = a.var_id == b.var_id
Base.:(==)(a::Expression, b::Expression) = a.id == b.id
Base.:(==)(a::Variable, b::Expression) = a.expr_id == b.id
Base.:(==)(a::Expression, b::Variable) = a.id == b.expr_id
function Base.:(==)(a::Symbolic, b::Union{Real, Complex})
    nd = _node(Expression(a).id)
    return nd.kind === NK_NUM && _lit_eq_num(nd.num, b)
end
Base.:(==)(a::Union{Real, Complex}, b::Symbolic) = (b == a)

Base.hash(v::Variable, h::UInt) = hash(v.expr_id, h)
Base.hash(e::Expression, h::UInt) = hash(e.id, h)
Base.copy(x::Symbolic) = x
Base.broadcastable(x::Symbolic) = Ref(x)
"""
    conj(expr::Expression)

This command returns back `expr`. This is intended, because complex conjugation is not algebraic.

If `f` is a polynomial, the polynomial obtained from `f` by conjugating its coefficients can be obtained as in
the following example.

```jldoctest
julia> using HomotopyContinuation

julia> @var x y;

julia> f = x + im*y;

julia> conj(f) == f
true

julia> vars = variables(f);

julia> e, c = exponents_coefficients(f, vars);

julia> poly_from_exponents_coefficients(e, conj.(c), vars) == x - im*y
true
```
"""
Base.conj(x::Symbolic) = x
Base.adjoint(x::Symbolic) = x
Base.transpose(x::Symbolic) = x

Expression(e::Expression) = e
Expression(v::Variable) = _expr_from_id(v.expr_id)

function _num_expr(c::LitVal)::Expression
    if c.tag === LIT_INT
        n = _lit_as_int(c)
        n == Int64(0) && return _expr_from_id(ID_ZERO)
        n == Int64(1) && return _expr_from_id(ID_ONE)
        n == Int64(-1) && return _expr_from_id(ID_MONE)
        n == Int64(2) && return _expr_from_id(ID_TWO)
    elseif c === LIT_IM
        return _expr_from_id(ID_IM)
    end
    return _expr_from_id(_intern_leaf!(NK_NUM, c, :none, Int32(0), Int32(0)))
end
Expression(v::LitVal) = _num_expr(v)
Expression(x::Union{Real, Complex}) = _num_expr(lit_val(x))
for sym in (:π, :ℯ, :γ, :catalan)
    @eval Expression(::Irrational{$(QuoteNode(sym))}) =
        _expr_from_id(_intern_leaf!(NK_CONST, LIT_ZERO, $(QuoteNode(sym)), Int32(0), Int32(0)))
end

Base.promote_rule(::Type{Expression}, ::Type{Variable}) = Expression
Base.promote_rule(::Type{<:Symbolic}, ::Type{<:Union{Real, Complex}}) = Expression
Base.convert(::Type{Expression}, e::Expression) = e
Base.convert(::Type{Expression}, v::Variable) = Expression(v)
Base.convert(::Type{Expression}, x::Real) = Expression(x)
Base.convert(::Type{Expression}, x::Complex) = Expression(x)

Base.zero(::Type{<:Symbolic}) = _expr_from_id(ID_ZERO)
Base.zero(::Symbolic) = _expr_from_id(ID_ZERO)
Base.one(::Type{<:Symbolic}) = _expr_from_id(ID_ONE)
Base.one(::Symbolic) = _expr_from_id(ID_ONE)

Base.iszero(x::Symbolic) = ((nd = _node(Expression(x).id)); nd.kind === NK_NUM && lit_iszero(nd.num))
Base.isone(x::Symbolic) = ((nd = _node(Expression(x).id)); nd.kind === NK_NUM && lit_isone(nd.num))
"""
    is_number(x)

Checks whether the expression `x` is a number.
"""
is_number(x::Symbolic) = _node(Expression(x).id).kind in (NK_NUM, NK_CONST)
is_number(::Number) = true

@inline function _math_const_val(s::Symbol)
    s === :π && return Base.MathConstants.π
    s === :ℯ && return Base.MathConstants.ℯ
    s === :γ && return Base.MathConstants.γ
    s === :catalan && return Base.MathConstants.catalan
    throw(KeyError(s))
end

"""
    to_number(x)

Tries to convert the expression `x` to a native number type. If this is not possible, `x` is returned.
"""
function to_number(x::Symbolic)
    nd = _node(Expression(x).id)
    nd.kind === NK_NUM && return lit_to_num(nd.num)
    nd.kind === NK_CONST && return _math_const_val(nd.sym)
    return Expression(x)
end
to_number(x) = x

const _BaseNumericTypes = Union{
    Float16, Float32, Float64, BigFloat,
    Int8, Int16, Int32, Int64, Int128,
    UInt8, UInt16, UInt32, UInt64, UInt128, BigInt,
    Rational, Complex,
}
function (::Type{T})(x::Symbolic) where {T <: _BaseNumericTypes}
    y = to_number(x)
    y isa Symbolic && throw(InexactError(nameof(T), T, x))
    return T(y)
end
Base.convert(::Type{T}, x::Symbolic) where {T <: _BaseNumericTypes} = T(x)

Base.real(x::Symbolic) = ((nd = _node(Expression(x).id)); nd.kind === NK_NUM ? Expression(lit_real(nd.num)) : Expression(x))
Base.imag(x::Symbolic) = ((nd = _node(Expression(x).id)); nd.kind === NK_NUM ? Expression(lit_imag(nd.num)) : zero(Expression))
Base.complex(x::Symbolic, y::Symbolic) = Expression(x) + Expression(y) * _expr_from_id(ID_IM)
Base.complex(x::Symbolic, y::Real) = Expression(x) + Expression(y) * _expr_from_id(ID_IM)
Base.complex(x::Real, y::Symbolic) = Expression(x) + Expression(y) * _expr_from_id(ID_IM)

##########################
## Variable Helper Macros
##########################

"""
    variables(prefix::Union{Symbol,AbstractString}, indices...)

Create an `Array` of variables with the given `prefix` and indices.
The expression `@var x[1:3, 1:2]` is equivalent to `x = variables(:x, 1:3, 1:2)`.
"""
variables(prefix::Union{Symbol, AbstractString}, indices...) =
    map(i -> Variable(prefix, i...), Iterators.product(indices...))

"""
    unique_variable(name::Symbol)

Create a variable with a unique name which starts with `name`.
"""
function unique_variable(base::Symbol = :w)
    arena = _current_arena()
    lock(arena.lock)
    k = try
        arena.unique_counter += 1
    finally
        unlock(arena.lock)
    end
    return Variable(Symbol(base, "#", k))
end
function unique_variable(var, vars::Vector{Variable}, params::Vector{Variable})
    v = Variable(var); k = 0
    while (v in vars || v in params)
        v = Variable("$var##$k"); k += 1
    end
    return v
end

function _buildvar(var; unique::Bool = false)
    if var isa Symbol
        return var, :($(esc(var)) = $(unique ? unique_variable : Variable)($(QuoteNode(var))))
    end
    (var isa Expr && Base.Meta.isexpr(var, :ref) && length(var.args) >= 2) ||
        error("Expected variable declaration name or name[idx...], got $var")
    vn = var.args[1]
    pfx = unique ? :(string($unique_variable($(QuoteNode(vn))))) : string(vn)
    return vn, :($(esc(vn)) = $variables($pfx, $(esc.(var.args[2:end])...)))
end

function _buildvars(args; unique::Bool = false)
    vars, exprs = Symbol[], Expr[]
    for arg in args
        items = (arg isa Expr && arg.head === :tuple) ? arg.args : (arg,)
        for a in items
            v, ex = _buildvar(a; unique)
            push!(vars, v); push!(exprs, ex)
        end
    end
    return vars, exprs
end

"""
    @var variable1 variable2 ...

Declare variables with the given names and automatically create the variable bindings.
The macro supports indexing notation to create `Array`s of variables.

## Examples

```julia-repl
julia> @var a b x[1:2] y[1:2,1:3]
(a, b, Variable[x₁, x₂], Variable[y₁₋₁ y₁₋₂ y₁₋₃; y₂₋₁ y₂₋₂ y₂₋₃])
```
"""
macro var(args...)
    vars, exprs = _buildvars(args; unique = false)
    return :($(foldl((x, y) -> :($x; $y), exprs; init = :())); $(Expr(:tuple, esc.(vars)...)))
end
"""
    @unique_var variable1 variable2 ...

This is similar to [`@var`](@ref) with the only difference that the macro automatically
changes the names of the variables to ensure uniqueness. However, the binding is still
to the declared name.
This is useful to ensure that there are no name collisions.
"""
macro unique_var(args...)
    vars, exprs = _buildvars(args; unique = true)
    return :($(foldl((x, y) -> :($x; $y), exprs; init = :())); $(Expr(:tuple, esc.(vars)...)))
end

################################################
## DAG-Preserving Shallow Canonical Arithmetic
################################################

function _split_coeff_core(id::Int32)
    nd = _node(id)
    if nd.kind === NK_MUL
        nd.num === LIT_ONE && return (LIT_ONE, id)
        length(nd.mul_factors) == 1 && nd.mul_factors[1][2] == 1 && return (nd.num, nd.mul_factors[1][1])
        return (nd.num, _intern_mul_reuse!(LIT_ONE, nd))
    end
    return (LIT_ONE, id)
end

function _build_scaled_term(core_id::Int32, c::LitVal)
    lit_iszero(c) && return ID_ZERO
    lit_isone(c) && return core_id
    nd = _node(core_id)
    nd.kind === NK_NUM && return Expression(lit_mul(c, nd.num)).id
    if nd.kind === NK_MUL
        c_tot = lit_mul(c, nd.num)
        lit_iszero(c_tot) && return ID_ZERO
        lit_isone(c_tot) && length(nd.mul_factors) == 1 && nd.mul_factors[1][2] == 1 &&
            return nd.mul_factors[1][1]
        return _intern_mul_reuse!(c_tot, nd)
    end
    return _intern_mul_single!(c, core_id, Int64(1))
end

function _make_add(offset::LitVal, pairs::Vector{Tuple{Int32, LitVal}})
    isempty(pairs) && return Expression(offset).id
    sort!(pairs; by = first)
    merged = Tuple{Int32, LitVal}[]; sizehint!(merged, length(pairs))
    cur_id, cur_c = pairs[1]
    for k in 2:length(pairs)
        id, c = pairs[k]
        if id == cur_id
            cur_c = lit_add(cur_c, c)
        else
            lit_iszero(cur_c) || push!(merged, (cur_id, cur_c))
            cur_id, cur_c = id, c
        end
    end
    lit_iszero(cur_c) || push!(merged, (cur_id, cur_c))
    isempty(merged) && return Expression(offset).id
    (lit_iszero(offset) && length(merged) == 1) && return _build_scaled_term(merged[1][1], merged[1][2])
    return _intern_add!(offset, merged)
end

function _push_add_operand!(
        offset::Base.RefValue{LitVal}, pairs::Vector{Tuple{Int32, LitVal}},
        id::Int32, scale::LitVal
    )
    lit_iszero(scale) && return
    nd = _node(id)
    return if nd.kind === NK_NUM
        offset[] = lit_add(offset[], lit_mul(scale, nd.num))
    elseif nd.kind === NK_ADD && length(nd.add_terms) <= MAX_FLAT_TERMS
        lit_iszero(nd.num) || (offset[] = lit_add(offset[], lit_mul(scale, nd.num)))
        for (tid, tc) in nd.add_terms
            push!(pairs, (tid, lit_mul(scale, tc)))
        end
    else
        c, core = _split_coeff_core(id)
        push!(pairs, (core, lit_mul(scale, c)))
    end
end

Base.:+(x::Symbolic) = Expression(x)
function Base.:-(x::Symbolic)
    id = Expression(x).id; nd = _node(id)
    nd.kind === NK_NUM && return Expression(lit_neg(nd.num))
    if nd.kind === NK_ADD && length(nd.add_terms) <= MAX_FLAT_TERMS
        return _expr_from_id(
            _intern_add!(
                lit_neg(nd.num),
                Tuple{Int32, LitVal}[(tid, lit_neg(tc)) for (tid, tc) in nd.add_terms]
            )
        )
    end
    c, core = _split_coeff_core(id)
    return _expr_from_id(_build_scaled_term(core, lit_neg(c)))
end

function Base.:+(a::Symbolic, b::Symbolic)
    ia, ib = Expression(a).id, Expression(b).id
    ia == ID_ZERO && return _expr_from_id(ib)
    ib == ID_ZERO && return _expr_from_id(ia)
    na, nb = _node(ia), _node(ib)
    (na.kind === NK_NUM && nb.kind === NK_NUM) && return Expression(lit_add(na.num, nb.num))
    offset = Ref{LitVal}(LIT_ZERO); pairs = Tuple{Int32, LitVal}[]
    _push_add_operand!(offset, pairs, ia, LIT_ONE)
    _push_add_operand!(offset, pairs, ib, LIT_ONE)
    return _expr_from_id(_make_add(offset[], pairs))
end

function Base.:-(a::Symbolic, b::Symbolic)
    ia, ib = Expression(a).id, Expression(b).id
    ia == ib && return _expr_from_id(ID_ZERO)
    ib == ID_ZERO && return _expr_from_id(ia)
    ia == ID_ZERO && return -_expr_from_id(ib)
    na, nb = _node(ia), _node(ib)
    (na.kind === NK_NUM && nb.kind === NK_NUM) && return Expression(lit_sub(na.num, nb.num))
    offset = Ref{LitVal}(LIT_ZERO); pairs = Tuple{Int32, LitVal}[]
    _push_add_operand!(offset, pairs, ia, LIT_ONE)
    _push_add_operand!(offset, pairs, ib, LIT_MONE)
    return _expr_from_id(_make_add(offset[], pairs))
end

function _push_mul_operand!(
        coeff::Base.RefValue{LitVal}, facs::Vector{Tuple{Int32, Int64}},
        id::Int32, power::Int64
    )
    power == 0 && return
    nd = _node(id)
    return if nd.kind === NK_NUM
        coeff[] = lit_mul(coeff[], lit_pow(nd.num, power))
    elseif nd.kind === NK_MUL && length(nd.mul_factors) <= MAX_FLAT_TERMS
        lit_isone(nd.num) || (coeff[] = lit_mul(coeff[], lit_pow(nd.num, power)))
        for (bid, bexp) in nd.mul_factors
            push!(facs, (bid, Base.Checked.checked_mul(bexp, power)))
        end
    elseif nd.kind === NK_UNARY && nd.aux == Int32(UOP_SQRT) && abs(power) >= 2
        q, r = fldmod(power, 2)
        q != 0 && _push_mul_operand!(coeff, facs, nd.aux2, q)
        r != 0 && push!(facs, (id, r))
    else
        push!(facs, (id, power))
    end
end

function _make_mul(c::LitVal, facs::Vector{Tuple{Int32, Int64}})
    lit_iszero(c) && return ID_ZERO
    isempty(facs) && return Expression(c).id
    sort!(facs; by = first)
    merged = Tuple{Int32, Int64}[]; sizehint!(merged, length(facs))
    cur_b, cur_e = facs[1]
    for k in 2:length(facs)
        b, e = facs[k]
        if b == cur_b
            cur_e = Base.Checked.checked_add(cur_e, e)
        else
            cur_e != 0 && push!(merged, (cur_b, cur_e))
            cur_b, cur_e = b, e
        end
    end
    cur_e != 0 && push!(merged, (cur_b, cur_e))

    pow_merges = Dict{Int, Int}()
    for (idx, (b, e)) in enumerate(merged)
        e == 1 || continue
        nb = _node(b)
        if nb.kind === NK_POW && _node(nb.aux2).kind === NK_NUM && !haskey(pow_merges, Int(nb.aux))
            pow_merges[Int(nb.aux)] = idx
        end
    end
    consumed = isempty(pow_merges) ? nothing : falses(length(merged))
    cleaned = Tuple{Int32, Int64}[]
    coeff = Ref{LitVal}(c)
    changed = false
    for (idx, (b, e)) in enumerate(merged)
        consumed !== nothing && consumed[idx] && continue
        nb = _node(b)
        if nb.kind === NK_NUM
            changed = true; coeff[] = lit_mul(coeff[], lit_pow(nb.num, e))
        elseif nb.kind === NK_UNARY && nb.aux == Int32(UOP_SQRT) && abs(e) >= 2
            changed = true; q, r = fldmod(e, 2)
            q != 0 && _push_mul_operand!(coeff, cleaned, nb.aux2, q)
            r != 0 && push!(cleaned, (b, r))
        elseif consumed !== nothing && haskey(pow_merges, Int(b))
            pidx = pow_merges[Int(b)]
            new_exp = lit_add(_node(_node(merged[pidx][1]).aux2).num, _lit_int(e))
            consumed[pidx] = true; changed = true
            _push_mul_operand!(coeff, cleaned, (_expr_from_id(b)^Expression(new_exp)).id, Int64(1))
        else
            push!(cleaned, (b, e))
        end
    end
    if changed
        lit_iszero(coeff[]) && return ID_ZERO
        return _make_mul(coeff[], cleaned)
    end
    isempty(merged) && return Expression(c).id
    (lit_isone(c) && length(merged) == 1 && merged[1][2] == 1) && return merged[1][1]
    return _intern_mul!(c, merged)
end

function Base.:*(a::Symbolic, b::Symbolic)
    ia, ib = Expression(a).id, Expression(b).id
    (ia == ID_ZERO || ib == ID_ZERO) && return _expr_from_id(ID_ZERO)
    ia == ID_ONE && return _expr_from_id(ib)
    ib == ID_ONE && return _expr_from_id(ia)
    na, nb = _node(ia), _node(ib)
    (na.kind === NK_NUM && nb.kind === NK_NUM) && return Expression(lit_mul(na.num, nb.num))
    coeff = Ref{LitVal}(LIT_ONE); facs = Tuple{Int32, Int64}[]
    _push_mul_operand!(coeff, facs, ia, Int64(1)); _push_mul_operand!(coeff, facs, ib, Int64(1))
    return _expr_from_id(_make_mul(coeff[], facs))
end

function Base.:/(a::Symbolic, b::Symbolic)
    ia, ib = Expression(a).id, Expression(b).id
    nb = _node(ib)
    nb.kind === NK_NUM && lit_iszero(nb.num) && throw(DivideError())
    ia == ID_ZERO && return _expr_from_id(ID_ZERO)
    ib == ID_ONE && return _expr_from_id(ia)
    ia == ib && return _expr_from_id(ID_ONE)
    na = _node(ia)
    (na.kind === NK_NUM && nb.kind === NK_NUM) && return Expression(lit_div(na.num, nb.num))
    coeff = Ref{LitVal}(LIT_ONE); facs = Tuple{Int32, Int64}[]
    _push_mul_operand!(coeff, facs, ia, Int64(1)); _push_mul_operand!(coeff, facs, ib, Int64(-1))
    return _expr_from_id(_make_mul(coeff[], facs))
end

Base.:(//)(a::Symbolic, b::Symbolic) = a / b
Base.:(//)(a::Symbolic, b::Real) = a / Expression(b)
Base.:(//)(a::Symbolic, b::Complex) = a / Expression(b)
Base.:(//)(a::Union{Real, Complex}, b::Symbolic) = Expression(a) / b

function Base.:^(a::Symbolic, k::Integer)
    ia = Expression(a).id
    k == 0 && return _expr_from_id(ID_ONE)
    k == 1 && return _expr_from_id(ia)
    na = _node(ia)
    if na.kind === NK_NUM
        lit_iszero(na.num) && k < 0 && throw(DivideError())
        return Expression(lit_pow(na.num, k))
    end
    coeff = Ref{LitVal}(LIT_ONE); facs = Tuple{Int32, Int64}[]
    _push_mul_operand!(coeff, facs, ia, Int64(k))
    return _expr_from_id(_make_mul(coeff[], facs))
end

function Base.:^(a::Symbolic, k::Rational)
    denominator(k) == 1 && return a^numerator(k)
    denominator(k) == 2 && return sqrt(a)^numerator(k)
    return _expr_from_id(_intern_leaf!(NK_POW, LIT_ZERO, :none, Expression(a).id, Expression(k).id))
end

@noinline function _pow_big_exp(a::Symbolic, v::LitVal)::Expression
    n = lit_to_num(v)
    n isa Integer && return a^Int64(n)
    n isa Rational && return a^n
    return _expr_from_id(_intern_leaf!(NK_POW, LIT_ZERO, :none, Expression(a).id, Expression(v).id))
end

function Base.:^(a::Symbolic, b::Symbolic)
    ia, ib = Expression(a).id, Expression(b).id
    nb = _node(ib)
    if nb.kind === NK_NUM
        t = nb.num.tag
        t === LIT_INT && return a^_lit_as_int(nb.num)
        t === LIT_RAT64 && return a^Rational{Int64}(reinterpret(Int64, nb.num.a), reinterpret(Int64, nb.num.b))
        (t === LIT_BIGINT || t === LIT_RATBIG) && return @cold _pow_big_exp(a, nb.num)::Expression
    end
    na = _node(ia)
    (na.kind === NK_CONST && na.sym === :ℯ) && return exp(_expr_from_id(ib))
    return _expr_from_id(_intern_leaf!(NK_POW, LIT_ZERO, :none, ia, ib))
end
Base.:^(a::Symbolic, b::Real) = a^Expression(b)
Base.:^(a::Real, b::Symbolic) = Expression(a)^b
Base.:^(::Irrational{:ℯ}, b::Symbolic) = exp(b)

"""
    dag_sum(exs)

Compute the sum of the given expressions. The empty sum is zero.
"""
function dag_sum(exs)
    offset = Ref{LitVal}(LIT_ZERO); pairs = Tuple{Int32, LitVal}[]
    for e in exs
        _push_add_operand!(offset, pairs, Expression(e).id, LIT_ONE)
    end
    return _expr_from_id(_make_add(offset[], pairs))
end
"""
    dag_prod(exs)

Compute the product of the given expressions. The empty product is one.
"""
function dag_prod(exs)
    coeff = Ref{LitVal}(LIT_ONE); facs = Tuple{Int32, Int64}[]
    for e in exs
        _push_mul_operand!(coeff, facs, Expression(e).id, Int64(1))
        lit_iszero(coeff[]) && return _expr_from_id(ID_ZERO)
    end
    return _expr_from_id(_make_mul(coeff[], facs))
end

@inline _complex_real(x::Real) = (fx = float(x); Complex(fx, zero(fx)))
@inline _dag_sqrt(x::Real) = x >= 0 ? sqrt(x) : sqrt(_complex_real(x))
@inline _dag_sqrt(z) = sqrt(z)
@inline _dag_log(x::Real) = x >= 0 ? log(x) : log(_complex_real(x))
@inline _dag_log(z) = log(z)
@inline _dag_log1p(x::Real) = x >= -1 ? log1p(x) : log1p(_complex_real(x))
@inline _dag_log1p(z) = log1p(z)
@inline _dag_asin(x::Real) = abs(x) <= 1 ? asin(x) : asin(_complex_real(x))
@inline _dag_asin(z) = asin(z)
@inline _dag_acos(x::Real) = abs(x) <= 1 ? acos(x) : acos(_complex_real(x))
@inline _dag_acos(z) = acos(z)
@inline _dag_acosh(x::Real) = x >= 1 ? acosh(x) : acosh(_complex_real(x))
@inline _dag_acosh(z) = acosh(z)
@inline _dag_atanh(x::Real) = abs(x) <= 1 ? atanh(x) : atanh(_complex_real(x))
@inline _dag_atanh(z) = atanh(z)

@inline function _dag_cbrt(x::Real)
    x >= 0 && return cbrt(x)
    return _dag_cbrt(_complex_real(x))
end
@inline function _dag_cbrt(z::Complex)
    iszero(z) && return zero(z)
    r = cbrt(hypot(real(z), imag(z)))
    s, c = sincos(atan(imag(z), real(z)) / 3)
    return Complex(r * c, r * s)
end
@inline _dag_cbrt(z) = cbrt(z)

# Unified 18-op unary metadata: (uop, fn_sym, num_eval_fn, at_zero_id, at_one_id)
const _UNARY_SPEC = (
    (UOP_SIN, :sin, :sin, ID_ZERO, Int32(0)),
    (UOP_COS, :cos, :cos, Int32(0), ID_ONE),
    (UOP_TAN, :tan, :tan, ID_ZERO, Int32(0)),
    (UOP_ASIN, :asin, :_dag_asin, ID_ZERO, Int32(0)),
    (UOP_ACOS, :acos, :_dag_acos, Int32(0), Int32(0)),
    (UOP_SINH, :sinh, :sinh, ID_ZERO, Int32(0)),
    (UOP_COSH, :cosh, :cosh, Int32(0), ID_ONE),
    (UOP_TANH, :tanh, :tanh, ID_ZERO, Int32(0)),
    (UOP_EXP, :exp, :exp, ID_ONE, Int32(0)),
    (UOP_LOG, :log, :_dag_log, Int32(0), ID_ZERO),
    (UOP_SQRT, :sqrt, :_dag_sqrt, ID_ZERO, ID_ONE),
    (UOP_ATAN, :atan, :atan, ID_ZERO, Int32(0)),
    (UOP_ASINH, :asinh, :asinh, ID_ZERO, Int32(0)),
    (UOP_ACOSH, :acosh, :_dag_acosh, Int32(0), ID_ZERO),
    (UOP_ATANH, :atanh, :_dag_atanh, ID_ZERO, Int32(0)),
    (UOP_CBRT, :cbrt, :_dag_cbrt, ID_ZERO, ID_ONE),
    (UOP_LOG1P, :log1p, :_dag_log1p, ID_ZERO, Int32(0)),
    (UOP_EXPM1, :expm1, :expm1, ID_ZERO, Int32(0)),
)
@noinline function _eval_unary_big(eval_fn::F, v::LitVal)::Expression where {F}
    x = lit_to_num(v)
    return _with_bf_prec(x) do
        Expression(eval_fn(x))
    end
end
@inline function _eval_unary_inexact(eval_fn::F, v::LitVal)::Expression where {F}
    v.tag === LIT_FLOAT && return Expression(eval_fn(_lit_as_float(v)))
    v.tag === LIT_CF64 && return Expression(eval_fn(_lit_as_cf64(v)))
    return @cold _eval_unary_big(eval_fn, v)::Expression
end

for (uop, fn, eval_fn, z_id, o_id) in _UNARY_SPEC
    @eval function Base.$fn(x::Symbolic)
        id = Expression(x).id; nd = _node(id)
        if nd.kind === NK_NUM && !is_exact_num(nd.num)
            return _eval_unary_inexact($eval_fn, nd.num)
        end
        ($z_id != Int32(0) && id == ID_ZERO) && return _expr_from_id($z_id)
        ($o_id != Int32(0) && id == ID_ONE) && return _expr_from_id($o_id)
        return _expr_from_id(_intern_leaf!(NK_UNARY, LIT_ZERO, :none, Int32($uop), id))
    end
end
Base.sincos(x::Symbolic) = (sin(x), cos(x))

const _UNARY_EXPR_FNS = (
    Base.sin, Base.cos, Base.tan, Base.asin, Base.acos, Base.sinh, Base.cosh, Base.tanh,
    Base.exp, Base.log, Base.sqrt, Base.atan, Base.asinh, Base.acosh, Base.atanh,
    Base.cbrt, Base.log1p, Base.expm1,
)
const _UNARY_NUM_FNS = (
    sin, cos, tan, _dag_asin, _dag_acos, sinh, cosh, tanh,
    exp, _dag_log, _dag_sqrt, atan, asinh, _dag_acosh, _dag_atanh,
    _dag_cbrt, _dag_log1p, expm1,
)
const _UOP_NAMES = (
    "sin", "cos", "tan", "asin", "acos", "sinh", "cosh", "tanh",
    "exp", "log", "sqrt", "atan", "asinh", "acosh", "atanh",
    "cbrt", "log1p", "expm1",
)
_apply_unary_expr(uop::UnaryOp, arg::Expression) = _UNARY_EXPR_FNS[Int(uop)](arg)

#####################################################
## Symbolic Determinant (`symbolic_det` / `det`)
#####################################################

const _LAPLACE_MEMO_LIMIT = 8192

function _memoized_laplace_det(S::Matrix{Expression})
    k = size(S, 1)
    rnnz = [count(j -> !iszero(S[i, j]), 1:k) for i in 1:k]
    cnnz = [count(i -> !iszero(S[i, j]), 1:k) for j in 1:k]
    if sort(cnnz) < sort(rnnz)
        S = permutedims(S); rnnz = cnnz
    end
    col_masks = [foldl((m, j) -> iszero(S[i, j]) ? m : (m | (UInt64(1) << (j - 1))), 1:k; init = UInt64(0)) for i in 1:k]
    used = falses(k); perm = Vector{Int}(undef, k); active_cols = UInt64(0)
    for pos in 1:k
        best, best_new, best_deg = 0, typemax(Int), typemax(Int)
        for i in 1:k
            used[i] && continue
            nc, dg = count_ones(col_masks[i] & ~active_cols), rnnz[i]
            if nc < best_new || (nc == best_new && dg < best_deg)
                best, best_new, best_deg = i, nc, dg
            end
        end
        used[best] = true; perm[pos] = best; active_cols |= col_masks[best]
    end
    inv_cnt = count(p -> perm[p[1]] > perm[p[2]], ((i, j) for i in 1:k for j in (i + 1):k))
    Sp = S[perm, :]

    memo = Dict{UInt64, Expression}(); aborted = Ref(false)
    function rec(r::Int, col_mask::UInt64)::Expression
        aborted[] && return zero(Expression)
        rem = k - r + 1
        if rem == 1
            return @inbounds Sp[r, trailing_zeros(col_mask) + 1]
        elseif rem == 2
            c1 = trailing_zeros(col_mask) + 1
            c2 = trailing_zeros(col_mask ⊻ (UInt64(1) << (c1 - 1))) + 1
            @inbounds return Sp[r, c1] * Sp[r + 1, c2] - Sp[r, c2] * Sp[r + 1, c1]
        end
        cached = get(memo, col_mask, nothing)
        cached !== nothing && return cached
        length(memo) >= _LAPLACE_MEMO_LIMIT && (aborted[] = true; return zero(Expression))
        terms = Expression[]; mask = col_mask; pos = 0
        while mask != UInt64(0)
            pos += 1; c = trailing_zeros(mask) + 1; bit = UInt64(1) << (c - 1); mask ⊻= bit
            a = @inbounds Sp[r, c]
            iszero(a) && continue
            sub = rec(r + 1, col_mask ⊻ bit)
            (aborted[] || iszero(sub)) && continue
            t = a * sub
            push!(terms, isodd(pos) ? t : -t)
        end
        val = isempty(terms) ? zero(Expression) : dag_sum(terms)
        return memo[col_mask] = val
    end

    res = rec(1, (UInt64(1) << k) - UInt64(1))
    aborted[] && return nothing
    return isodd(inv_cnt) ? -res : res
end

function _det_bipartite_components(S::Matrix{Expression})
    k = size(S, 1)
    r_vis, c_vis = falses(k), falses(k)
    r_perm, c_perm = Int[], Int[]
    blocks = Tuple{Vector{Int}, Vector{Int}}[]
    for r0 in 1:k
        r_vis[r0] && continue
        rq = Int[r0]; r_vis[r0] = true; cq = Int[]
        ri, ci = 1, 1
        while ri <= length(rq) || ci <= length(cq)
            while ri <= length(rq)
                r = rq[ri]; ri += 1
                for c in 1:k
                    (!c_vis[c] && !iszero(S[r, c])) && (c_vis[c] = true; push!(cq, c))
                end
            end
            while ci <= length(cq)
                c = cq[ci]; ci += 1
                for r in 1:k
                    (!r_vis[r] && !iszero(S[r, c])) && (r_vis[r] = true; push!(rq, r))
                end
            end
        end
        length(rq) == length(cq) || return (nothing, false)
        sort!(rq); sort!(cq)
        append!(r_perm, rq); append!(c_perm, cq)
        push!(blocks, (rq, cq))
    end
    (length(r_perm) == k && length(c_perm) == k) || return (nothing, false)
    inv_cnt = sum(
        i -> count(j -> r_perm[i] > r_perm[j], (i + 1):k) +
            count(j -> c_perm[i] > c_perm[j], (i + 1):k), 1:k; init = 0
    )
    return (blocks, isodd(inv_cnt))
end

function _det_core_expr(S::Matrix{Expression})
    k = size(S, 1)
    k == 0 && return one(Expression)
    k == 1 && return S[1, 1]
    k == 2 && return S[1, 1] * S[2, 2] - S[1, 2] * S[2, 1]
    if k <= 10 || (k <= 63 && count(e -> !iszero(e), S) <= 2 * k + 6)
        lap = _memoized_laplace_det(S)
        lap !== nothing && return lap
    end
    return _mahajan_vinay_det_expr(S)
end

function _peel_single_nz!(E::Matrix{Expression}, rows::Vector{Int}, cols::Vector{Int}, by_row::Bool)
    k = length(rows)
    for p1 in 1:k
        nz_cnt = 0; last_p2 = 0
        for p2 in 1:k
            e = by_row ? E[rows[p1], cols[p2]] : E[rows[p2], cols[p1]]
            if !iszero(e)
                nz_cnt += 1; last_p2 = p2; nz_cnt > 1 && break
            end
        end
        nz_cnt == 0 && return (:zero, zero(Expression), false)
        if nz_cnt == 1
            pr, pc = by_row ? (p1, last_p2) : (last_p2, p1)
            val = E[rows[pr], cols[pc]]
            deleteat!(rows, pr); deleteat!(cols, pc)
            return (:peeled, val, isodd(pr + pc))
        end
    end
    return (:none, one(Expression), false)
end

"""
    symbolic_det(M)

Compute the determinant of a square matrix `M` of expressions. Note that the determinant is computed
numerically if all entries of `M` are numbers and some of them are floating point numbers.
"""
function symbolic_det(M::AbstractMatrix)
    m, n = size(M)
    m == n || throw(DimensionMismatch("Determinant requires a square matrix, got $m × $n"))
    m == 0 && return one(Expression)
    m == 1 && return Expression(M[1, 1])
    m == 2 && return Expression(M[1, 1]) * Expression(M[2, 2]) - Expression(M[1, 2]) * Expression(M[2, 1])

    E = Matrix{Expression}(undef, m, m)
    all_num = true
    @inbounds for j in 1:m, i in 1:m
        e = Expression(M[i, j]); E[i, j] = e
        _node(e.id).kind === NK_NUM || (all_num = false)
    end
    if all_num
        all_exact = true
        @inbounds for j in 1:m, i in 1:m
            if !is_exact_num(_node(E[i, j].id).num)
                all_exact = false
                break
            end
        end
        if all_exact
            return _mahajan_vinay_det_expr(E)
        end
        Ac = Matrix{ComplexF64}(undef, m, m)
        @inbounds for j in 1:m, i in 1:m
            Ac[i, j] = lit_to_complex_f64(_node(E[i, j].id).num)
        end
        return Expression(_mk_dense_det(Ac))
    end

    rows, cols = collect(1:m), collect(1:m)
    factor, neg = one(Expression), false
    while length(rows) > 2
        st, val, flip = _peel_single_nz!(E, rows, cols, true)
        st === :zero && return zero(Expression)
        if st === :peeled
            factor = factor * val; flip && (neg = !neg); continue
        end
        st, val, flip = _peel_single_nz!(E, rows, cols, false)
        st === :zero && return zero(Expression)
        if st === :peeled
            factor = factor * val; flip && (neg = !neg); continue
        end
        break
    end

    k = length(rows)
    core = if k <= 2
        _det_core_expr(E[rows, cols])
    else
        S = E[rows, cols]
        blocks, blk_neg = _det_bipartite_components(S)
        blocks === nothing && return zero(Expression)
        if length(blocks) > 1
            blk_neg && (neg = !neg)
            prod_b = one(Expression)
            for (rb, cb) in blocks
                db = _det_core_expr(S[rb, cb])
                iszero(db) && return zero(Expression)
                prod_b = prod_b * db
            end
            prod_b
        else
            _det_core_expr(S)
        end
    end
    res = factor * core
    return neg ? -res : res
end
LinearAlgebra.det(M::AbstractMatrix{<:Symbolic}) = symbolic_det(M)

function _mahajan_vinay_det_expr(M::AbstractMatrix)
    m, n = size(M)
    m == n || throw(DimensionMismatch("Square matrix required"))
    m == 0 && return one(Expression)
    m == 1 && return Expression(M[1, 1])
    m == 2 && return Expression(M[1, 1]) * Expression(M[2, 2]) - Expression(M[1, 2]) * Expression(M[2, 1])
    Z = zero(Expression)
    dp = fill(Z, m, m)
    for h in 1:m
        dp[h, h] = one(Expression)
    end
    nxt = fill(Z, m, m)
    for _ in 1:(m - 1)
        fill!(nxt, Z)
        for h in 1:m, u in h:m
            w = dp[h, u]; w.id == ID_ZERO && continue
            for v in (h + 1):m
                e = Expression(M[u, v]); e.id == ID_ZERO && continue
                nxt[h, v] = nxt[h, v] + w * e
            end
            eh = Expression(M[u, h])
            if eh.id != ID_ZERO && h < m
                closed = -(w * eh)
                for h2 in (h + 1):m
                    nxt[h2, h2] = nxt[h2, h2] + closed
                end
            end
        end
        dp, nxt = nxt, dp
    end
    total = Z
    for h in 1:m, u in h:m
        w = dp[h, u]; w.id == ID_ZERO && continue
        eh = Expression(M[u, h]); eh.id == ID_ZERO && continue
        total = total - w * eh
    end
    return isodd(m) ? -total : total
end
"""
    mahajan_vinay_det(M)

Compute the determinant of a square matrix `M` with the algorithm of Mahajan and Vinay.
This algorithm does not need divisions.
"""
mahajan_vinay_det(M::AbstractMatrix) = _mahajan_vinay_det_expr(M)

####################################
## DAG Traversal, Queries & Printing
####################################

@inline function _each_dag_child(f::F, nd::Node) where {F}
    k = nd.kind
    if k === NK_ADD
        for (tid, _) in nd.add_terms
            f(tid)
        end
    elseif k === NK_MUL
        for (bid, _) in nd.mul_factors
            f(bid)
        end
    elseif k === NK_POW
        f(nd.aux); f(nd.aux2)
    elseif k === NK_UNARY
        f(nd.aux2)
    end
    return nothing
end

# A map from node ids to values. All value types share one dictionary type.
# Mutable, because a dynamic call would otherwise copy it to the heap.
mutable struct IdMap{V}
    const slots::Dict{Int, Int}
    const values::Vector{V}
end
IdMap{V}() where {V} = IdMap{V}(Dict{Int, Int}(), V[])
Base.isempty(m::IdMap) = isempty(m.values)
Base.empty!(m::IdMap) = (empty!(m.slots); empty!(m.values); m)
Base.haskey(m::IdMap, id::Integer) = haskey(m.slots, Int(id))
Base.getindex(m::IdMap, id::Integer) = m.values[m.slots[Int(id)]]
function Base.get(m::IdMap, id::Integer, default)
    slot = get(m.slots, Int(id), 0)
    return slot == 0 ? default : m.values[slot]
end
function value_slot!(m::IdMap, id::Int)
    slot = get(m.slots, id, 0)
    slot == 0 || return slot
    slot = length(m.values) + 1
    resize!(m.values, slot)
    return m.slots[id] = slot
end
Base.setindex!(m::IdMap, value, id::Integer) = (m.values[value_slot!(m, Int(id))] = value; m)
# The value is on the heap already. A specialized method would copy it.
Base.setindex!(m::IdMap{Any}, @nospecialize(value), id::Integer) =
    (m.values[value_slot!(m, Int(id))] = value; m)

# The ids of all nodes below `root_ids`, from children to parents. Sets of node ids are
# hash sets: a `BitSet` needs time and memory for all ids that the session has used.
function _reachable_dag_ids(root_ids; min_id::Int32 = Int32(1))
    seen = Set{Int}()
    stack = Int32[]
    for id in root_ids
        push!(stack, id)
    end
    while !isempty(stack)
        id = pop!(stack)
        (id < min_id || id in seen) && continue
        push!(seen, id)
        _each_dag_child(cid -> cid >= min_id && push!(stack, cid), _node(id))
    end
    ids = Int[]
    for id in seen
        push!(ids, id)
    end
    return sort!(ids)
end
_expression_ids(exs) = Int32[Expression(e).id for e in exs]

# The position of each variable, by node id.
function _id_positions(vars)
    positions = Dict{Int, Int}()
    for (k, v) in enumerate(vars)
        positions[Int(v.expr_id)] = k
    end
    return positions
end
_variable_ids(vars) = Set{Int}(Int[Expression(v).id for v in vars])
# `vars` without the variables in `excluded`, in the same order.
function _without(vars, excluded)
    ids = _variable_ids(excluded)
    return Variable[v for v in vars if !(v.expr_id in ids)]
end

_has_exact_literals(nd::Node) = is_exact_num(nd.num) &&
    (nd.kind !== NK_ADD || all(t -> is_exact_num(last(t)), nd.add_terms))

_has_finite_literals(nd::Node) = _lit_isfinite(nd.num) &&
    (nd.kind !== NK_ADD || all(t -> _lit_isfinite(last(t)), nd.add_terms))

"""
    dag_node_count(ex)
    dag_node_count(exs)

Returns the number of nodes in the expression graph of the given expression or expressions.
Subexpressions that appear several times are counted once.
"""
dag_node_count(ex::Symbolic) = length(_reachable_dag_ids((Expression(ex).id,)))
dag_node_count(exs) = length(_reachable_dag_ids(_expression_ids(exs)))

"""
    variables(expr; parameters = Variable[])
    variables(F::Union{System,Homotopy})

Obtain all variables used in the given expression (or array of expressions) up to the ones declared in
`parameters`. For a system or homotopy the variables are returned in their given order.

```jldoctest
julia> using HomotopyContinuation

julia> @var x y a;

julia> variables(x^2 + a*y; parameters = [a]) == [x, y]
true
```
"""
variables(x::Symbolic; parameters = Variable[]) = variables([Expression(x)]; parameters)
function variables(exs::AbstractArray{<:Symbolic}; parameters = Variable[])
    out = Variable[]
    for id in _reachable_dag_ids(_expression_ids(exs))
        nd = _node(Int32(id))
        nd.kind === NK_VAR && push!(out, _make_var(nd.aux, Int32(id)))
    end
    sort!(out)
    return isempty(parameters) ? out : _without(out, parameters)
end
nvariables(x::Symbolic; kwargs...) = length(variables(x; kwargs...))
nvariables(exs::AbstractArray{<:Symbolic}; kwargs...) = length(variables(exs; kwargs...))

########################
## DAG-Memoized `subs` & `rationalize_literals`
########################

function _seed_id_map!(d::IdMap, val_conv::F, rules...) where {F}
    for r in rules
        if r isa Pair
            k, v = r.first, r.second
            if k isa AbstractArray && v isa AbstractArray
                size(k) == size(v) || throw(ArgumentError("Substitution arrays must have matching sizes"))
                for (ki, vi) in zip(k, v)
                    d[Int(Expression(ki).id)] = val_conv(vi)
                end
            else
                d[Int(Expression(k).id)] = val_conv(v)
            end
        elseif r isa AbstractDict
            for (k, v) in r
                d[Int(Expression(k).id)] = val_conv(v)
            end
        end
    end
    return d
end

function _rewrite_dag!(memo::IdMap{Expression}, id::Int32, exactify::Bool)::Expression
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    nd = _node(id)
    res = if nd.kind === NK_NUM
        (exactify && !is_exact_num(nd.num)) ? Expression(exactify_lit(nd.num)) : _expr_from_id(id)
    elseif nd.kind in (NK_CONST, NK_VAR)
        _expr_from_id(id)
    elseif nd.kind === NK_ADD
        n_t = length(nd.add_terms)
        changed = exactify && !_has_exact_literals(nd)
        sub_ids = Vector{Int32}(undef, n_t)
        for k in 1:n_t
            tid = nd.add_terms[k][1]
            st = _rewrite_dag!(memo, tid, exactify)
            sub_ids[k] = st.id
            st.id != tid && (changed = true)
        end
        if !changed
            _expr_from_id(id)
        else
            offset = Ref{LitVal}(exactify ? exactify_lit(nd.num) : nd.num)
            pairs = Tuple{Int32, LitVal}[]; sizehint!(pairs, n_t)
            for k in 1:n_t
                tc = exactify ? exactify_lit(nd.add_terms[k][2]) : nd.add_terms[k][2]
                if exactify && _node(sub_ids[k]).kind === NK_ADD
                    lit_iszero(tc) || push!(pairs, (sub_ids[k], tc))
                else
                    _push_add_operand!(offset, pairs, sub_ids[k], tc)
                end
            end
            _expr_from_id(_make_add(offset[], pairs))
        end
    elseif nd.kind === NK_MUL
        n_f = length(nd.mul_factors)
        changed = exactify && !is_exact_num(nd.num)
        sub_ids = Vector{Int32}(undef, n_f)
        for k in 1:n_f
            bid = nd.mul_factors[k][1]
            sb = _rewrite_dag!(memo, bid, exactify)
            sub_ids[k] = sb.id
            sb.id != bid && (changed = true)
        end
        if !changed
            _expr_from_id(id)
        else
            coeff = Ref{LitVal}(exactify ? exactify_lit(nd.num) : nd.num)
            facs = Tuple{Int32, Int64}[]; sizehint!(facs, n_f)
            for k in 1:n_f
                if exactify && _node(sub_ids[k]).kind === NK_MUL
                    push!(facs, (sub_ids[k], nd.mul_factors[k][2]))
                else
                    _push_mul_operand!(coeff, facs, sub_ids[k], nd.mul_factors[k][2])
                end
                lit_iszero(coeff[]) && break
            end
            _expr_from_id(_make_mul(coeff[], facs))
        end
    elseif nd.kind === NK_POW
        b = _rewrite_dag!(memo, nd.aux, exactify)
        e = _rewrite_dag!(memo, nd.aux2, exactify)
        (b.id == nd.aux && e.id == nd.aux2) ? _expr_from_id(id) : b^e
    else # NK_UNARY
        arg = _rewrite_dag!(memo, nd.aux2, exactify)
        arg.id == nd.aux2 ? _expr_from_id(id) : _apply_unary_expr(UnaryOp(nd.aux), arg)
    end
    return memo[iid] = res
end
_subs_dag!(memo::IdMap{Expression}, id::Int32) = _rewrite_dag!(memo, id, false)
_exactify_dag!(memo::IdMap{Expression}, id::Int32) = _rewrite_dag!(memo, id, true)

const SymbolicSubRule = Union{Pair{<:Symbolic}, Pair{<:AbstractArray{<:Symbolic}}, AbstractDict}

subs(ex::Symbolic) = Expression(ex)
"""
    subs(expr, substitutions...)
    subs(exprs::AbstractArray, substitutions...)

Apply the given substitutions to the given expressions. All substitutions are applied simultaneously.
It is also possible to give the substitutions as a dictionary.

```jldoctest
julia> using HomotopyContinuation

julia> @var x y;

julia> subs(x^2, x => y) == y^2
true

julia> subs(x*y, [x, y] => [x+2, y+2]) == (x*y)([x, y] => [x+2, y+2])
true

julia> subs([x+y, x^2], x => y+2, y => x+2) == [4+x+y, (2+y)^2]
true
```
"""
function subs(ex::Symbolic, r1::SymbolicSubRule, rules::SymbolicSubRule...)
    memo = _seed_id_map!(IdMap{Expression}(), Expression, r1, rules...)
    return isempty(memo) ? Expression(ex) : _subs_dag!(memo, Expression(ex).id)
end
subs(exs::AbstractArray{<:Symbolic}) = Expression.(exs)
function subs(exs::AbstractArray{<:Symbolic}, r1::SymbolicSubRule, rules::SymbolicSubRule...)
    memo = _seed_id_map!(IdMap{Expression}(), Expression, r1, rules...)
    return isempty(memo) ? Expression.(exs) : map(e -> _subs_dag!(memo, Expression(e).id), exs)
end

"""
    rationalize_literals(f)

Replace the floating point numbers in the given expression `f` by exact numbers of the same value.
"""
rationalize_literals(ex::Symbolic) = _exactify_dag!(IdMap{Expression}(), Expression(ex).id)
function rationalize_literals(exs::AbstractArray{<:Symbolic})
    memo = IdMap{Expression}()
    return map(e -> _exactify_dag!(memo, Expression(e).id), exs)
end

#########################################
## Direct DAG Evaluation & Pretty-Print
#########################################

@inline _eval_add(a::ExactNum, b::ExactNum) = lit_add(a, b)
@inline _eval_add(a, b) = a + b
@inline _eval_mul(a::ExactNum, b::ExactNum) = lit_mul(a, b)
@inline _eval_mul(a, b) = a * b
@inline _eval_pow(a::ExactNum, k::Int64) = lit_pow(a, k)
@inline _eval_pow(a, k::Int64) = (a isa Integer && k < 0) ? (a // 1)^k : a^k

@inline function _eval_gen_pow(a, b)
    (a isa Real && a < 0 && b isa Real && !isinteger(b)) && return _complex_real(a)^b
    return a^b
end

function _eval_dag!(memo::IdMap{Any}, id::Int32)
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    nd = _node(id)
    val = if nd.kind === NK_NUM
        lit_to_num(nd.num)
    elseif nd.kind === NK_CONST
        _math_const_val(nd.sym)
    elseif nd.kind === NK_VAR
        _expr_from_id(id)
    elseif nd.kind === NK_ADD
        acc::Any = lit_to_num(nd.num)
        for (tid, tc) in nd.add_terms
            acc = _eval_add(acc, _eval_mul(lit_to_num(tc), _eval_dag!(memo, tid)))
        end
        acc
    elseif nd.kind === NK_MUL
        acc_m::Any = lit_to_num(nd.num)
        for (bid, bexp) in nd.mul_factors
            acc_m = _eval_mul(acc_m, _eval_pow(_eval_dag!(memo, bid), bexp))
        end
        acc_m
    elseif nd.kind === NK_POW
        _eval_gen_pow(_eval_dag!(memo, nd.aux), _eval_dag!(memo, nd.aux2))
    else # NK_UNARY
        v = _eval_dag!(memo, nd.aux2)
        v_num = v isa ExactReal ? Float64(v) :
            v isa ExactNum ? Float64(real(v)) + (iszero(imag(v)) ? 0 : im * Float64(imag(v))) : v
        _UNARY_NUM_FNS[Int(nd.aux)](v_num)
    end
    return memo[iid] = val
end

_seed_eval_memo(rules...) = _seed_id_map!(IdMap{Any}(), identity, rules...)

function _narrow_array(A::AbstractArray)
    isempty(A) && return A
    T = typeof(first(A))
    for a in A
        typeof(a) <: T || (T = promote_type(T, typeof(a)))
    end
    out = similar(A, T)
    @inbounds for i in eachindex(out, A)
        out[i] = convert(T, A[i])
    end
    return out
end

"""
    evaluate(expr, substitutions...)
    evaluate(exprs::AbstractArray, substitutions...)

Evaluate the given expression. For symbolic substitutions see [`subs`](@ref).

```julia-repl
julia> @var x y;

julia> evaluate(x * y, [x, y] => [2, 3])
6

julia> evaluate([x^2, x * y], [x, y] => [2, 3])
2-element Vector{Int64}:
 4
 6
```

You can also use the callable syntax `(x * y)([x, y] => [2, 3])`.
"""
evaluate(ex::Symbolic, rules...) = _eval_dag!(_seed_eval_memo(rules...), Expression(ex).id)
function evaluate(exs::AbstractArray{<:Symbolic}, rules...)
    memo = _seed_eval_memo(rules...)
    out = map(e -> _eval_dag!(memo, Expression(e).id), exs)
    return isconcretetype(eltype(out)) ? out : _narrow_array(out)
end
function evaluate!(u::AbstractArray, exs::AbstractArray{<:Symbolic}, rules...)
    memo = _seed_eval_memo(rules...)
    return map!(e -> _eval_dag!(memo, Expression(e).id), u, exs)
end

function _is_sym_sub_args(args)
    return any(args) do a
        a isa Pair || return false
        v = a.second
        v isa Symbolic || (v isa AbstractArray && !isempty(v) && any(x -> x isa Symbolic, v))
    end
end
(f::Symbolic)(args...) = _is_sym_sub_args(args) ? subs(f, args...) : evaluate(f, args...)
(F::AbstractArray{<:Symbolic})(args...) = _is_sym_sub_args(args) ? subs(F, args...) : evaluate(F, args...)

function _needs_parens(id::Int32; power_base::Bool = false, denominator::Bool = false)
    nd = _node(id)
    # Julia parses x^y^z as x^(y^z). Preserve a power used as the base.
    return nd.kind === NK_ADD ||
        (nd.kind === NK_POW && power_base) ||
        (nd.kind === NK_MUL && (power_base || denominator)) ||
        (nd.kind === NK_NUM && lit_needs_parens(nd.num))
end
function _print_wrapped(io::IO, id::Int32, wrap::Bool)
    wrap && print(io, "("); _print_expr(io, id)
    return wrap && print(io, ")")
end
function _print_lit_coeff(io::IO, c::LitVal)
    need_p = lit_needs_coeff_parens(c)
    need_p && print(io, "("); print(io, lit_to_num(c))
    return need_p && print(io, ")")
end

function _print_expr(io::IO, id::Int32)
    nd = _node(id)
    return if nd.kind === NK_NUM
        print(io, lit_to_num(nd.num))
    elseif nd.kind === NK_CONST || nd.kind === NK_VAR
        print(io, nd.sym)
    elseif nd.kind === NK_UNARY
        print(io, _UOP_NAMES[Int(nd.aux)], "("); _print_expr(io, nd.aux2); print(io, ")")
    elseif nd.kind === NK_POW
        _print_wrapped(io, nd.aux, _needs_parens(nd.aux; power_base = true))
        print(io, "^("); _print_expr(io, nd.aux2); print(io, ")")
    elseif nd.kind === NK_MUL
        num_facs = Tuple{Int32, Int64}[(b, e) for (b, e) in nd.mul_factors if e > 0]
        den_facs = Tuple{Int32, Int64}[(b, -e) for (b, e) in nd.mul_factors if e < 0]
        first_tok = true
        if lit_isminusone(nd.num) && !isempty(num_facs)
            print(io, "-")
        elseif !lit_isone(nd.num) || isempty(num_facs)
            _print_lit_coeff(io, nd.num); first_tok = false
        end
        for (b, e) in num_facs
            first_tok || print(io, "*"); first_tok = false
            _print_wrapped(io, b, _needs_parens(b; power_base = e != 1))
            e != 1 && print(io, "^", e)
        end
        if !isempty(den_facs)
            print(io, "/"); wrap_den = length(den_facs) > 1; wrap_den && print(io, "(")
            for (idx, (b, e)) in enumerate(den_facs)
                idx > 1 && print(io, "*")
                _print_wrapped(io, b, _needs_parens(b; power_base = e != 1, denominator = true))
                e != 1 && print(io, "^", e)
            end
            wrap_den && print(io, ")")
        end
    else # NK_ADD
        first_term = true
        if !lit_iszero(nd.num)
            print(io, lit_to_num(nd.num)); first_term = false
        end
        for (tid, tc) in nd.add_terms
            is_neg_real = lit_isnegreal(tc)
            if first_term
                if lit_isminusone(tc)
                    print(io, "-")
                elseif !lit_isone(tc)
                    _print_lit_coeff(io, tc); print(io, "*")
                end
                first_term = false
            else
                print(io, is_neg_real ? " - " : " + ")
                mag = is_neg_real ? lit_neg(tc) : tc
                if !lit_isone(mag)
                    _print_lit_coeff(io, mag); print(io, "*")
                end
            end
            _print_wrapped(io, tid, _node(tid).kind === NK_ADD)
        end
    end
end

Base.show(io::IO, v::Variable) = print(io, name(v))
Base.show(io::IO, e::Expression) = _print_expr(io, e.id)
const to_smallest_eltype = _narrow_array

##########################################################################
## Safe Cross-Process Serialization (Re-Interning Reachable DAG Subgraphs)
##########################################################################

struct _SerializedDAG
    kinds::Vector{UInt8}
    nums::Vector{LitNum}
    syms::Vector{Symbol}
    auxs::Vector{Int32}
    aux2s::Vector{Int32}
    add_ids::Vector{Int32}
    add_coeffs::Vector{LitNum}
    add_lens::Vector{Int32}
    mul_ids::Vector{Int32}
    mul_exps::Vector{Int64}
    mul_lens::Vector{Int32}
    roots::Vector{Int32}
end

function _pack_dag_roots(root_ids::AbstractVector{Int32})::_SerializedDAG
    orig_to_local = IdMap{Int32}()
    kinds, nums, syms = UInt8[], LitNum[], Symbol[]
    auxs, aux2s = Int32[], Int32[]
    add_ids, add_coeffs, add_lens = Int32[], LitNum[], Int32[]
    mul_ids, mul_exps, mul_lens = Int32[], Int64[], Int32[]

    function visit(id::Int32)::Int32
        lid = get(orig_to_local, Int(id), Int32(0))
        lid != Int32(0) && return lid
        nd = _node(id); k = nd.kind
        a1, a2, num, sym = Int32(0), Int32(0), Int64(0)::LitNum, :none
        if k === NK_NUM || k === NK_CONST || k === NK_VAR
            num, sym = lit_to_num(nd.num), nd.sym
        elseif k === NK_UNARY
            a1, a2 = nd.aux, visit(nd.aux2)
        elseif k === NK_POW
            a1, a2 = visit(nd.aux), visit(nd.aux2)
        elseif k === NK_ADD
            terms = nd.add_terms; num = lit_to_num(nd.num)
            l_ids = Int32[visit(t[1]) for t in terms]
            push!(add_lens, Int32(length(terms)))
            for i in eachindex(terms)
                push!(add_ids, l_ids[i]); push!(add_coeffs, lit_to_num(terms[i][2]))
            end
        else # NK_MUL
            facs = nd.mul_factors; num = lit_to_num(nd.num)
            l_ids = Int32[visit(f[1]) for f in facs]
            push!(mul_lens, Int32(length(facs)))
            for i in eachindex(facs)
                push!(mul_ids, l_ids[i]); push!(mul_exps, facs[i][2])
            end
        end
        push!(kinds, UInt8(k)); push!(nums, num); push!(syms, sym)
        push!(auxs, a1); push!(aux2s, a2)
        return orig_to_local[Int(id)] = Int32(length(kinds))
    end

    roots = Int32[visit(rid) for rid in root_ids]
    return _SerializedDAG(kinds, nums, syms, auxs, aux2s, add_ids, add_coeffs, add_lens, mul_ids, mul_exps, mul_lens, roots)
end

function _unpack_dag_roots(packed::_SerializedDAG)::Vector{Int32}
    n = length(packed.kinds)
    local_to_arena = Vector{Int32}(undef, n)
    add_cursor = 1; add_node_idx = 0; mul_cursor = 1; mul_node_idx = 0
    @inbounds for i in 1:n
        k = NodeKind(packed.kinds[i])
        aid = if k === NK_NUM
            _intern_leaf!(NK_NUM, lit_val(packed.nums[i]), :none, Int32(0), Int32(0))
        elseif k === NK_CONST
            _intern_leaf!(NK_CONST, LIT_ZERO, packed.syms[i], Int32(0), Int32(0))
        elseif k === NK_VAR
            sym = packed.syms[i]; s_str = String(sym); hi = findlast('#', s_str)
            if hi !== nothing && hi < lastindex(s_str)
                pn = tryparse(Int64, @view s_str[nextind(s_str, hi):end])
                if pn !== nothing
                    arena = _current_arena()
                    lock(arena.lock)
                    try
                        pn > arena.unique_counter && (arena.unique_counter = pn)
                    finally
                        unlock(arena.lock)
                    end
                end
            end
            Variable(sym).expr_id
        elseif k === NK_UNARY
            _intern_leaf!(NK_UNARY, LIT_ZERO, :none, packed.auxs[i], local_to_arena[packed.aux2s[i]])
        elseif k === NK_POW
            _intern_leaf!(NK_POW, LIT_ZERO, :none, local_to_arena[packed.auxs[i]], local_to_arena[packed.aux2s[i]])
        elseif k === NK_ADD
            len = Int(packed.add_lens[add_node_idx += 1])
            terms = Tuple{Int32, LitVal}[
                (
                    local_to_arena[packed.add_ids[add_cursor + j - 1]],
                    lit_val(packed.add_coeffs[add_cursor + j - 1]),
                ) for j in 1:len
            ]
            add_cursor += len
            _intern_add!(lit_val(packed.nums[i]), sort!(terms; by = first))
        else # NK_MUL
            len = Int(packed.mul_lens[mul_node_idx += 1])
            facs = Tuple{Int32, Int64}[
                (
                    local_to_arena[packed.mul_ids[mul_cursor + j - 1]],
                    packed.mul_exps[mul_cursor + j - 1],
                ) for j in 1:len
            ]
            mul_cursor += len
            _intern_mul!(lit_val(packed.nums[i]), sort!(facs; by = first))
        end
        local_to_arena[i] = aid
    end
    return Int32[local_to_arena[r] for r in packed.roots]
end

Serialization.serialize(s::Serialization.AbstractSerializer, v::Variable) =
    (Serialization.serialize_type(s, Variable); Serialization.serialize(s, name(v)))
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Variable}) =
    Variable(Serialization.deserialize(s)::Symbol)

Serialization.serialize(s::Serialization.AbstractSerializer, e::Expression) =
    (Serialization.serialize_type(s, Expression); Serialization.serialize(s, _pack_dag_roots(Int32[e.id])))
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Expression}) =
    _expr_from_id(_unpack_dag_roots(Serialization.deserialize(s)::_SerializedDAG)[1])

# Unified serialization helpers for `Array{T,N}` and `Memory{T}` over isbits DAG handles
function _ser_container(s, C, ::Type{CT}, payload_fn) where {CT}
    Serialization.serialize_cycle(s, C) && return
    Serialization.serialize_type(s, CT, true)
    C isa Array && Serialization.serialize(s, size(C))
    return payload_fn(s, C)
end
function _deser_container(s, ::Type{Array{T, N}}, build_fn) where {T, N}
    dims = Serialization.deserialize(s)::NTuple{N, Int}
    out = reshape(build_fn(s), dims)
    Serialization.deserialize_cycle(s, out)
    return out
end
function _deser_container(s, ::Type{Memory{T}}, build_fn) where {T}
    v = build_fn(s)
    out = Memory{T}(undef, length(v))
    @inbounds for i in eachindex(v)
        out[i] = v[i]
    end
    Serialization.deserialize_cycle(s, out)
    return out
end

for CT in (:(Array{Variable, N} where {N}), :(Memory{Variable}))
    @eval Serialization.serialize(s::Serialization.AbstractSerializer, A::$CT) =
        _ser_container(s, A, typeof(A), (io, c) -> Serialization.serialize(io, Symbol[name(v) for v in vec(c)]))
end
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Array{Variable, N}}) where {N} =
    _deser_container(s, Array{Variable, N}, io -> Variable[Variable(sym) for sym in Serialization.deserialize(io)::Vector{Symbol}])
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Memory{Variable}}) =
    _deser_container(s, Memory{Variable}, io -> Variable[Variable(sym) for sym in Serialization.deserialize(io)::Vector{Symbol}])

for CT in (:(Array{Expression, N} where {N}), :(Memory{Expression}))
    @eval Serialization.serialize(s::Serialization.AbstractSerializer, A::$CT) =
        _ser_container(s, A, typeof(A), (io, c) -> Serialization.serialize(io, _pack_dag_roots(Int32[e.id for e in vec(c)])))
end
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Array{Expression, N}}) where {N} =
    _deser_container(s, Array{Expression, N}, io -> Expression[_expr_from_id(id) for id in _unpack_dag_roots(Serialization.deserialize(io)::_SerializedDAG)])
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Memory{Expression}}) =
    _deser_container(s, Memory{Expression}, io -> Expression[_expr_from_id(id) for id in _unpack_dag_roots(Serialization.deserialize(io)::_SerializedDAG)])

Serialization.serialize(s::Serialization.AbstractSerializer, A::Array{Pair{Variable, Expression}, N}) where {N} =
    _ser_container(
    s, A, Array{Pair{Variable, Expression}, N}, (io, c) -> begin
        v = vec(c)
        Serialization.serialize(io, Symbol[name(first(p)) for p in v])
        Serialization.serialize(io, _pack_dag_roots(Int32[last(p).id for p in v]))
    end
)
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Array{Pair{Variable, Expression}, N}}) where {N} =
    _deser_container(
    s, Array{Pair{Variable, Expression}, N}, io -> begin
        syms = Serialization.deserialize(io)::Vector{Symbol}
        ids = _unpack_dag_roots(Serialization.deserialize(io)::_SerializedDAG)
        Pair{Variable, Expression}[Variable(syms[i]) => _expr_from_id(ids[i]) for i in eachindex(syms)]
    end
)

Serialization.serialize(s::Serialization.AbstractSerializer, A::Array{Pair{Expression, Expression}, N}) where {N} =
    _ser_container(
    s, A, Array{Pair{Expression, Expression}, N}, (io, c) -> begin
        v = vec(c); rids = Vector{Int32}(undef, 2 * length(v))
        for (i, p) in enumerate(v)
            rids[2i - 1] = first(p).id; rids[2i] = last(p).id
        end
        Serialization.serialize(io, _pack_dag_roots(rids))
    end
)
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Array{Pair{Expression, Expression}, N}}) where {N} =
    _deser_container(
    s, Array{Pair{Expression, Expression}, N}, io -> begin
        ids = _unpack_dag_roots(Serialization.deserialize(io)::_SerializedDAG)
        Pair{Expression, Expression}[_expr_from_id(ids[2i - 1]) => _expr_from_id(ids[2i]) for i in 1:(length(ids) ÷ 2)]
    end
)
