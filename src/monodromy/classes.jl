# Class comparisons use the original coordinates at the current node. Keep
# only the core point in the pool. Each worker owns both reconstruction
# buffers, so reading a prior representative never overwrites the candidate.
struct _ClassLift
    eval::ModelKit.Interpreter{Vector{ComplexDF64}}
    params::Vector{ComplexDF64}
    core::Vector{ComplexDF64}
    full::Vector{ComplexDF64}
    candidate::Vector{ComplexF64}
    other::Vector{ComplexF64}
end

function _ClassLift(F::ModelKit.InterpretedSystem)
    m, n = size(F)
    return _ClassLift(
        ModelKit.tapes(F.cache, Vector{ComplexDF64}).eval,
        zeros(ComplexDF64, ModelKit.nparameters(F)), zeros(ComplexDF64, n),
        zeros(ComplexDF64, m), zeros(ComplexF64, m), zeros(ComplexF64, m)
    )
end

function _try_reconstruct!(out, ctx::_ClassLift, x)
    copyto!(ctx.core, x)
    ModelKit.execute!(ctx.full, ctx.eval, ctx.core, ctx.params)
    copyto!(out, ctx.full)
    return all(isfinite, out) ? out : nothing
end

function _reconstruct!(out, ctx::_ClassLift, x)
    res = _try_reconstruct!(out, ctx, x)
    isnothing(res) && throw(ArgumentError("nonfinite class representative after lifting"))
    return res
end

_class_candidate(::Nothing, x, p) = x
function _class_candidate(ctx::_ClassLift, x, p)
    copyto!(ctx.params, p)
    return _reconstruct!(ctx.candidate, ctx, x)
end
_try_class_candidate(::Nothing, x, p) = x
function _try_class_candidate(ctx::_ClassLift, x, p)
    copyto!(ctx.params, p)
    return _try_reconstruct!(ctx.candidate, ctx, x)
end
_class_other(::Nothing, x) = x
_class_other(ctx::_ClassLift, x) = _reconstruct!(ctx.other, ctx, x)

# Pre-certification quotient fast-match under `pool.lock`. Only matches cleanly
# refined endpoints (`acc <= 1e-10`) so rough arrivals still fall through to
# Krawczyk/Arb certification before class evaluation.
_fast_match_class(pool, x, acc::Float64, ::Any, lift) = 0
function _fast_match_class(
        pool, x::Vector{ComplexF64}, acc::Float64,
        comparison::_ClassComparison, lift
    )
    isempty(pool.points) && return 0
    (isfinite(acc) && acc <= 1.0e-10 && all(isfinite, x)) || return 0
    cand = _try_class_candidate(lift, x, pool.p)
    isnothing(cand) && return 0
    same = comparison.same_class
    if same isa _BlockClasses
        s = LinearAlgebra.norm(cand, Inf)
        r = max(same.atol, same.rtol * s)
        (isfinite(s) && isfinite(r)) || return 0
        isnothing(pool.class_index) && (pool.class_index = _class_index(same))
    end
    pid = _class_match(pool.points, cand, pool.p, same, lift, pool.class_index)
    return isnothing(pid) ? 0 : pool.point_to_orbit[pid]
end

# Return a point index, not an edge partner. The same relation is used after
# transport to the requested fiber. No metric is required.
function _class_match(points, x, p, same, lift, index)
    with_p = applicable(same, x, x, p)
    for i in eachindex(points)
        y = _class_other(lift, points[i])
        match = with_p ? same(x, y, p) : same(x, y)
        match::Bool && return i
    end
    return nothing
end

struct _BlockClasses
    width::Int
    count::Int
    atol::Float64
    rtol::Float64
end

"""
    block_permutation_classes(blocks; atol = 1e-14, rtol = 1e-8)

Construct an equivalence relation for the option `same_class` of [`monodromy_solve`](@ref). Two points are
equivalent if they agree up to a permutation of the given `blocks` of variables. The blocks must be
contiguous, have equal lengths and cover all variables in order. For example, `block_permutation_classes([1:2, 3:4])`
identifies `[a, b, c, d]` and `[c, d, a, b]`.

Two points `x` and `y` are considered equal if all coordinates differ by at most `max(atol, rtol * norm(x, Inf))`.
Note that this requires that the equivalence relation is preserved along the paths.
"""
function block_permutation_classes(blocks; atol::Real = 1.0e-14, rtol::Real = 1.0e-8)
    isempty(blocks) && throw(ArgumentError("expected at least one block"))
    w = length(first(blocks))
    w > 0 && all(b -> length(b) == w, blocks) &&
        reduce(vcat, blocks) == collect(1:(w * length(blocks))) ||
        throw(ArgumentError("expected contiguous blocks of equal length in variable order"))
    a, r = Float64(atol), Float64(rtol)
    isfinite(a) && isfinite(r) && min(a, r) >= 0 ||
        throw(ArgumentError("invalid block tolerance"))
    return _BlockClasses(w, length(blocks), a, r)
end

function _check_class_dimension(c::_BlockClasses, n)
    return c.width * c.count == n || throw(DimensionMismatch("blocks must cover all $n variables"))
end
_check_class_dimension(c, n) = nothing

# An augmenting path can reassign an earlier block when a greedy choice
# would prevent a bijection.
function _assign_block!(x, y, w, r, i, owner, seen)
    for j in eachindex(owner)
        seen[j] && continue
        close = true
        for k in 1:w
            if abs(x[(i - 1) * w + k] - y[(j - 1) * w + k]) > r
                close = false
                break
            end
        end
        close || continue
        seen[j] = true
        if owner[j] == 0 || _assign_block!(x, y, w, r, owner[j], owner, seen)
            owner[j] = i
            return true
        end
    end
    return false
end

function _within_blocks(x, y, w, r, owner, seen)
    fill!(owner, 0)
    for i in eachindex(owner)
        _assign_block!(x, y, w, r, i, owner, fill!(seen, false)) || return false
    end
    return true
end

function (c::_BlockClasses)(x, y)
    _check_class_dimension(c, length(x))
    _check_class_dimension(c, length(y))
    all(isfinite, x) && all(isfinite, y) || return false
    radius = max(c.atol, c.rtol * LinearAlgebra.norm(x, Inf))
    return _within_blocks(x, y, c.width, radius, zeros(Int, c.count), falses(c.count))
end

# One index per append-only pool. Rebuild on demand after a restart. No
# index retains a reference to the points of a retired graph node.
mutable struct _BlockClassIndex
    buckets::Dict{Int, Vector{Int}}
    indexed::Int
    owner::Vector{Int}
    seen::BitVector
end
_class_index(c::_BlockClasses) =
    _BlockClassIndex(Dict{Int, Vector{Int}}(), 0, zeros(Int, c.count), falses(c.count))
_class_index(c) = nothing
_class_bucket(s) = floor(Int, 1.0e5 * log1p(s))

function _class_match(points, x, p, c::_BlockClasses, lift, idx::_BlockClassIndex)
    _check_class_dimension(c, length(x))
    s = LinearAlgebra.norm(x, Inf)
    r = max(c.atol, c.rtol * s)
    isfinite(s) && isfinite(r) || throw(ArgumentError("invalid block comparison radius"))
    for i in (idx.indexed + 1):length(points)
        y = _class_other(lift, points[i])
        key = _class_bucket(LinearAlgebra.norm(y, Inf))
        push!(get!(Vector{Int}, idx.buckets, key), i)
    end
    idx.indexed = length(points)
    # The infinity norm is invariant under block permutation. Use the
    # reverse triangle inequality only as a filter, then test all blocks.
    lo = _class_bucket(max(0.0, s - r)) - 1
    hi = isfinite(s + r) ? _class_bucket(s + r) + 1 : typemax(Int)
    if hi == typemax(Int) || hi - lo > length(points)
        for i in eachindex(points)
            y = _class_other(lift, points[i])
            _within_blocks(x, y, c.width, r, idx.owner, idx.seen) && return i
        end
        return nothing
    end
    best = typemax(Int)
    for key in lo:hi
        bucket = get(idx.buckets, key, nothing)
        isnothing(bucket) && continue
        for i in bucket
            i >= best && break
            y = _class_other(lift, points[i])
            if _within_blocks(x, y, c.width, r, idx.owner, idx.seen)
                best = i
                break
            end
        end
    end
    return best == typemax(Int) ? nothing : best
end

function _class_representatives(xs, p, same)
    points = Vector{ComplexF64}[]
    kept = Int[]
    index = _class_index(same)
    for (i, x) in enumerate(xs)
        isnothing(_class_match(points, x, p, same, nothing, index)) || continue
        push!(points, x)
        push!(kept, i)
    end
    return kept
end
