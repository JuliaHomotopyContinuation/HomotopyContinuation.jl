# Parallel-slice trace test primitives.
# Use one complex line of parallel slices b + t*d. Symmetric samples at
# t = ±1 cancel identically on any odd branch through the base point.
# Choose a common phase away from ±1 and compare slopes at t = 1 and t = ρ.
function _trace_parameters(p0, b_indices, rng, step_scale)
    step = step_scale * max(1.0, LinearAlgebra.norm(view(p0, b_indices)))
    ρ = cispi(0.35 + 0.3 * rand(rng))
    base = ComplexDF64.(p0)
    p1, p2 = copy(base), copy(base)
    for i in b_indices
        d = ComplexDF64(step * cis(2π * rand(rng)))
        p1[i] += d
        p2[i] += ComplexDF64(ρ) * d
    end
    return base, p1, p2, ρ
end

# Multiply the slope difference by ρ to avoid division. |ρ| = 1.
@inline _trace_defect(x0, x1, x2, ρ) = (x2 - x0) - ρ * (x1 - x0)

function _trace_translate(F, xs, p0, p, workers, profile; options = nothing, retrack = nothing)
    H = ParameterHomotopy(F, p0, ComplexF64.(p))
    # A trace check can run on a graph worker. It must not open another panel.
    opts = (;
        targets = :regular, certify = :none, verify = :none, endgame = nothing,
        workers, tearing = :none, normalize = Inf, progress = nothing,
    )
    R = solve(H, xs; profile, options, retrack, opts...)
    if profile === :fast && !all(is_success, R.records)
        R = solve(H, xs; profile = :default, opts...)
    end
    return R.records
end

# Return the trace defect relative to the displacement, or Inf on tracking failure.
function _parallel_trace_error(
        F_slice::ModelKit.InterpretedSystem,
        xs::Vector{Vector{ComplexF64}},
        p0::Vector{ComplexF64},
        b_indices::AbstractVector{Int},
        rng::Random.AbstractRNG;
        workers::Int = 1,
        step_scale::Float64 = 0.2,
        polish::Bool = false,
        trace_point = identity,
    )
    isempty(xs) && return Inf
    base, p1, p2, ρ = _trace_parameters(p0, b_indices, rng, step_scale)
    profile = polish ? :fast : :default
    r1 = _trace_translate(F_slice, xs, p0, p1, workers, profile)
    all(is_success, r1) || return Inf
    r2 = _trace_translate(F_slice, xs, p0, p2, workers, profile)
    all(is_success, r2) || return Inf
    xs1 = [r.x for r in r1]
    xs2 = [r.x for r in r2]
    if polish
        return _relative_trace_error(
            trace_point.(refine_dd_batch(F_slice, xs, base, workers)),
            trace_point.(refine_dd_batch(F_slice, xs1, p1, workers)),
            trace_point.(refine_dd_batch(F_slice, xs2, p2, workers)),
            ComplexDF64(ρ), 1.0e-12
        )
    end
    _relative_trace_error(trace_point.(xs), trace_point.(xs1), trace_point.(xs2), ρ, 1.0e-3)
end

function _relative_trace_error(xs, xs1, xs2, ρ, scale_floor)
    defect = zeros(typeof(ρ), length(first(xs)))
    max_disp = 0.0
    max_x = 1.0
    for k in eachindex(xs)
        x0, x1, x2 = xs[k], xs1[k], xs2[k]
        for i in eachindex(x0)
            defect[i] += _trace_defect(x0[i], x1[i], x2[i], ρ)
            max_disp = max(max_disp, Float64(abs(x1[i] - x0[i])), Float64(abs(x2[i] - x0[i])))
            max_x = max(max_x, Float64(abs(x0[i])))
        end
    end
    return maximum(z -> Float64(abs(z)), defect) / max(max_disp, scale_floor * max_x)
end

# Even a complete permutation can contain a path swap. Use a smaller
# trust region for numerical partition loops and their trace samples.
# The first retry increases the work budget without relaxing the cap.
_partition_options() = with_options(
    first_pass_options(:thorough);
    β_τ = 0.2, regular = STRICT_RULES
)
function _partition_retrack()
    po = _partition_options()
    base = default_retrack(:thorough)
    out = Vector{TrackerOptions{Nothing}}(undef, length(base))
    for i in eachindex(base)
        o = base[i]
        out[i] = with_options(o; β_τ = min(o.β_τ, po.β_τ))
    end
    return out
end

_partition_translate(F, points, p, q, workers) = _trace_translate(
    F, points, p, q, workers, :thorough; options = _partition_options(), retrack = _partition_retrack()
)

# A loop permutes all active labels. One path jump can displace an entire
# chain of matches. Discard the whole map before changing any orbit.
function _merge_numerical_loop!(parent, hits, closed)
    length(hits) == length(parent) || return false
    seen = falses(length(parent))
    for (i, j) in pairs(hits)
        closed[i] && continue
        1 <= j <= length(parent) && !closed[j] && !seen[j] || return false
        seen[j] = true
    end
    merged = false
    for (i, j) in pairs(hits)
        closed[i] && continue
        if uf_find(parent, i) != uf_find(parent, j)
            uf_union!(parent, i, j)
            merged = true
        end
    end
    return merged
end

struct _PartitionTraces
    defects::Vector{Vector{ComplexDF64}}
    displacements::Vector{Float64}
    valid::BitVector
    floor::Float64
    tracked_paths::Int
end

# The trace sums `trace_point(x)`: the point itself for witness sets, its image for
# pseudo-witness sets.
function _partition_traces(
        F_slice, W0, base, p1, p2, ρ, r1, r2, eff_workers;
        indices = eachindex(W0), D = length(W0), moved = 0, partners = nothing,
        trace_point = identity
    )
    mirrored = isnothing(r2)
    if mirrored
        @assert length(partners) == length(r1) == length(W0) && all(is_success, r1)
        @assert all(i -> partners[partners[i]] == i, eachindex(partners))
    end
    ok_idx = Int[j for j in eachindex(W0) if is_success(r1[j]) && (mirrored || is_success(r2[j]))]
    W0_dd = refine_dd_batch(F_slice, W0[ok_idx], base, eff_workers)
    x1_dd = refine_dd_batch(F_slice, [r1[j].x for j in ok_idx], p1, eff_workers)
    # For a complete real slice, endpoint j at the second translation is
    # the conjugate of endpoint partners[j] at the first translation.
    x2_dd = mirrored ? nothing :
        refine_dd_batch(F_slice, [r2[j].x for j in ok_idx], p2, eff_workers)

    δ_vecs = fill(ComplexDF64[], D)
    pt_disp = zeros(Float64, D)
    valid_trace = falses(D)
    max_x = 1.0
    for (pos, k) in enumerate(ok_idx)
        j = indices[k]
        valid_trace[j] = true
        x0, x1 = trace_point(W0_dd[pos]), trace_point(x1_dd[pos])
        x2 = mirrored ? trace_point(conj.(x1_dd[partners[k]])) : trace_point(x2_dd[pos])
        n = length(x0)
        dj = Vector{ComplexDF64}(undef, n)
        md = 0.0
        @inbounds for i in 1:n
            y = x2[i]
            dj[i] = _trace_defect(x0[i], x1[i], y, ComplexDF64(ρ))
            dp = Float64(abs(x1[i] - x0[i]))
            dm = Float64(abs(y - x0[i]))
            dp > md && (md = dp)
            dm > md && (md = dm)
            ax = Float64(abs(x0[i]))
            ax > max_x && (max_x = ax)
        end
        δ_vecs[j] = dj
        pt_disp[j] = md
    end
    return _PartitionTraces(δ_vecs, pt_disp, valid_trace, 1.0e-12 * max_x, moved + (mirrored ? 1 : 2) * length(W0))
end

# Trace samples on a second slice of the family. The default family is that of
# affine slices of codimension `length(b_indices)`.
function _tilted_traces(
        F, points, p0, b_indices, seed, workers; salt::UInt64 = 0x8db43fa23ce913b7,
        family::_SliceFamily = _LinearSlices(size(F, 2), length(b_indices), nothing)
    )
    rng = Random.Xoshiro(UInt64(seed) ⊻ salt)
    D = length(points)
    total_moved = 0
    for attempt in 1:2
        q = _slice_sample(family, max(1.0, LinearAlgebra.norm(view(p0, b_indices))), rng)
        # Track p0 -> q AND verify the return trip q -> p0 so a path swap during
        # the tilt cannot silently corrupt both subsequent trace samples.
        moved = _partition_translate(F, points, p0, q, workers)
        total_moved += D
        ok_fwd = findall(is_success, moved)
        xs_fwd = Vector{ComplexF64}[moved[j].x for j in ok_fwd]
        returned = isempty(xs_fwd) ? PathResult[] : _partition_translate(F, xs_fwd, q, p0, workers)
        total_moved += length(xs_fwd)
        indices = Int[]
        xs = Vector{ComplexF64}[]
        swapped = false
        for (pos, j) in enumerate(ok_fwd)
            r_back = returned[pos]
            s_j = max(1.0, LinearAlgebra.norm(points[j], Inf))
            if is_success(r_back) && LinearAlgebra.norm(r_back.x - points[j], Inf) <= 1.0e-6 * s_j
                push!(indices, j)
                push!(xs, xs_fwd[pos])
            else
                swapped = true
            end
        end
        # Retry once with a fresh tilted orientation if any path failed or swapped.
        if (swapped || length(indices) < D) && attempt == 1
            continue
        end
        base, q1, q2, ρ = _trace_parameters(q, b_indices, rng, 0.2)
        r1 = isempty(xs) ? PathResult[] : _partition_translate(F, xs, q, q1, workers)
        r2 = isempty(xs) ? PathResult[] : _partition_translate(F, xs, q, q2, workers)
        return _partition_traces(
            F, xs, base, q1, q2, ρ, r1, r2, workers;
            indices, D, moved = total_moved, trace_point = x -> _slice_trace_point(family, x)
        )
    end
    return
end

function _partition_trace_error(t::_PartitionTraces, group)
    all(i -> t.valid[i], group) || return NaN
    scale = maximum(i -> t.displacements[i], group; init = t.floor)
    worst = 0.0
    for j in eachindex(t.defects[first(group)])
        s = zero(ComplexDF64)
        for i in group
            s += t.defects[i][j]
        end
        worst = max(worst, Float64(abs(s)))
    end
    return worst / scale
end

# Deterministic unit-ℓ₁ 1D real projections of complex defect vectors:
# By Hölder's inequality (`|Re ∑ w_j z_j| ≤ (∑ |w_j|) max_j |z_j|`), any subset `S`
# whose ∞-norm trace error is `< tol * scale(S)` satisfies `|∑_{i ∈ S} s_i| < tol * max_scale + ε_fp`
# with ZERO false negatives. Using two independent projections rejects almost all spurious 1D hits.
function _trace_1d_projections(
        vecs::AbstractVector{<:AbstractVector{ComplexDF64}},
        displacements::AbstractVector{Float64}, floor_val::Float64, tol::Float64
    )
    m = length(vecs)
    d = isempty(vecs) ? 0 : length(vecs[1])
    s1 = Vector{Float64}(undef, m)
    s2 = Vector{Float64}(undef, m)
    max_scale = floor_val
    @inbounds for i in 1:m
        di = displacements[i]
        di > max_scale && (max_scale = di)
    end
    if d == 0
        fill!(s1, 0.0)
        fill!(s2, 0.0)
        return s1, s2, tol * max_scale, tol * max_scale
    end
    # Two deterministic equidistributed unit-ℓ₁ complex weight vectors (`|w_j| = 1/d`).
    inv_d = 1.0 / d
    w1 = Vector{ComplexF64}(undef, d)
    w2 = Vector{ComplexF64}(undef, d)
    @inbounds for j in 1:d
        w1[j] = inv_d * cis(2.39996322972865332 * j + 0.31)
        w2[j] = inv_d * cis(3.88322207745093315 * j + 1.17)
    end
    sum_abs1 = 0.0
    sum_abs2 = 0.0
    @inbounds for i in 1:m
        vi = vecs[i]
        a1 = 0.0
        a2 = 0.0
        for j in 1:d
            z = ComplexF64(vi[j])
            a1 += real(w1[j]) * real(z) - imag(w1[j]) * imag(z)
            a2 += real(w2[j]) * real(z) - imag(w2[j]) * imag(z)
        end
        s1[i] = a1
        s2[i] = a2
        sum_abs1 += abs(a1)
        sum_abs2 += abs(a2)
    end
    base_eps = tol * max_scale
    eps1 = base_eps + 64.0 * eps() * max(1.0, sum_abs1)
    eps2 = base_eps + 64.0 * eps() * max(1.0, sum_abs2)
    return s1, s2, eps1, eps2
end

function _build_half_sums(
        s1::AbstractVector{Float64}, s2::AbstractVector{Float64},
        lo::Int, hi::Int
    )
    len = hi - lo + 1
    cnt = 1 << len
    tbl = Vector{Tuple{Float64, Float64, UInt32}}(undef, cnt)
    @inbounds tbl[1] = (0.0, 0.0, UInt32(0))
    filled = 1
    @inbounds for bit in 0:(len - 1)
        v1 = s1[lo + bit]
        v2 = s2[lo + bit]
        bmask = UInt32(1) << bit
        for j in 1:filled
            a1, a2, m = tbl[j]
            tbl[filled + j] = (a1 + v1, a2 + v2, m | bmask)
        end
        filled <<= 1
    end
    sort!(tbl; by = first)
    return tbl
end

# Exact sound 1D/2D meet-in-the-middle subset search returning all masks `mask ∈ 1:(2^m - 1)`
# with `min_k ≤ count_ones(mask) ≤ max_k` whose projected sums vanish within `(eps1, eps2)`.
function _mitm_zero_sum_masks(
        s1::Vector{Float64}, s2::Vector{Float64},
        eps1::Float64, eps2::Float64; min_k::Int, max_k::Int, break_complement::Bool = false
    )
    m = length(s1)
    n1 = m >> 1
    left = _build_half_sums(s1, s2, 1, n1)
    right = _build_half_sums(s1, s2, n1 + 1, m)
    nR = length(right)
    masks = UInt32[]
    # Two-pointer sliding window: as `va` increases, `-va` decreases monotonically.
    hi = nR
    lo = nR
    @inbounds for (va1, va2, ma) in left
        target_hi = -va1 + eps1
        target_lo = -va1 - eps1
        while hi >= 1 && right[hi][1] > target_hi
            hi -= 1
        end
        hi < 1 && break
        if lo > hi
            lo = hi
        end
        while lo >= 1 && right[lo][1] >= target_lo
            lo -= 1
        end
        ka = count_ones(ma)
        for r in (lo + 1):hi
            vb1, vb2, mb = right[r]
            abs(va2 + vb2) <= eps2 || continue
            k = ka + count_ones(mb)
            (min_k <= k <= max_k) || continue
            full_mask = ma | (mb << n1)
            if break_complement && 2 * k == m && iseven(full_mask)
                continue
            end
            push!(masks, full_mask)
        end
    end
    return masks
end

# A union of two components passes the trace test too. Require each
# proposed part and its complement to pass in both orientations. A single
# point is weak evidence and is handled before loop tracking instead.
function _trace_split(group, primary, second_trace, tol)
    n = length(group)
    n < 4 && return nothing
    all(i -> primary.valid[i], group) || return nothing
    function confirm(part)
        _partition_trace_error(primary, part) < tol || return nothing
        rest = setdiff(group, part)
        _partition_trace_error(primary, rest) < tol || return nothing
        t = second_trace()
        return _partition_trace_error(t, part) < tol && _partition_trace_error(t, rest) < tol ?
            (collect(part), rest) : nothing
    end
    vecs = [primary.defects[i] for i in group]
    disps = Float64[primary.displacements[i] for i in group]
    s1, s2, eps1, eps2 = _trace_1d_projections(vecs, disps, primary.floor, Float64(tol))
    # Bound the cost of the numerical safeguard on high-degree systems.
    if n <= 64
        @inbounds for i in 1:(n - 1), j in (i + 1):n
            abs(s1[i] + s1[j]) <= eps1 || continue
            abs(s2[i] + s2[j]) <= eps2 || continue
            split = confirm((group[i], group[j]))
            isnothing(split) || return split
        end
    end
    if 6 <= n <= 24
        cand_masks = _mitm_zero_sum_masks(
            s1, s2, eps1, eps2;
            min_k = 3, max_k = n >> 1, break_complement = true
        )
        part = Int[]
        for mask in cand_masks
            empty!(part)
            for i in 1:n
                isodd(mask >> (i - 1)) && push!(part, group[i])
            end
            split = confirm(part)
            isnothing(split) || return split
        end
    end
    return nothing
end

function _split_trace_group!(out, group, primary, second_trace, tol)
    split = _trace_split(group, primary, second_trace, tol)
    if isnothing(split)
        push!(out, group)
    else
        for part in split
            _split_trace_group!(out, part, primary, second_trace, tol)
        end
    end
    return out
end

const _MAX_COMBINATORIAL_ORBITS = 20

# 2-3 orientation DD combinatorial orbit unions (upgraded from v2's `certify_orbit_unions!`):
# When monodromy stalls with unmerged unverified sub-orbits (2 <= m <= max_orbits) whose own
# traces do NOT vanish, find minimal unions of >= 2 orbits that pass BOTH the primary DD trace
# AND an independent tilted orientation (plus a 3rd orientation for weak DD passes > 1e-18)
# with no passing proper subset. Marks merged members in `uncert_members` and returns the
# union records so callers preserve honest `:trace_union` provenance.
function _combine_trace_orbits!(
        parent::Vector{Int}, is_ver::BitVector,
        comp_err::Dict{Int, Float64}, uncert_members::BitVector,
        primary::_PartitionTraces, second_trace, third_trace, trace_tol::Real;
        max_orbits::Int = _MAX_COMBINATORIAL_ORBITS
    )
    D = length(parent)
    groups = Dict{Int, Vector{Int}}()
    for j in 1:D
        push!(get!(groups, uf_find(parent, j), Int[]), j)
    end
    candidates = Vector{Int}[]
    for mem in values(groups)
        any(j -> is_ver[j], mem) && continue
        sort!(mem)
        e1 = _partition_trace_error(primary, mem)
        isfinite(e1) && e1 >= trace_tol || continue
        push!(candidates, mem)
    end
    sort!(candidates; by = first)
    m = length(candidates)
    unions = NamedTuple[]
    (2 <= m <= max_orbits) || return unions

    # Pre-aggregate per-orbit defect sums & displacements for sound 1D/2D MITM search.
    d_amb = length(primary.defects[first(candidates[1])])
    orb_vecs = Vector{Vector{ComplexDF64}}(undef, m)
    orb_disps = Vector{Float64}(undef, m)
    for k in 1:m
        mem = candidates[k]
        v = zeros(ComplexDF64, d_amb)
        md = primary.floor
        for i in mem
            di = primary.displacements[i]
            di > md && (md = di)
            dv = primary.defects[i]
            @inbounds for j in 1:d_amb
                v[j] += dv[j]
            end
        end
        orb_vecs[k] = v
        orb_disps[k] = md
    end
    s1, s2, eps1, eps2 = _trace_1d_projections(orb_vecs, orb_disps, primary.floor, Float64(trace_tol))
    masks = _mitm_zero_sum_masks(s1, s2, eps1, eps2; min_k = 2, max_k = m)
    sort!(masks; by = count_ones)
    used = UInt32(0)
    for mask in masks
        (mask & used) == 0 || continue
        idx = Int[]
        parts = Vector{Int}[]
        for k in 1:m
            if isodd(mask >> (k - 1))
                push!(parts, candidates[k])
                append!(idx, candidates[k])
            end
        end
        sort!(idx)
        e1 = _partition_trace_error(primary, idx)
        isfinite(e1) && e1 < trace_tol || continue
        e2 = _partition_trace_error(second_trace(), idx)
        isfinite(e2) && e2 < trace_tol || continue
        err = max(e1, e2)
        if err > 1.0e-18
            e3 = _partition_trace_error(third_trace(), idx)
            isfinite(e3) && e3 < trace_tol || continue
            err = max(err, e3)
        end
        isnothing(_trace_split(idx, primary, second_trace, trace_tol)) || continue

        used |= mask
        anchor = first(idx)
        for j in idx
            uf_union!(parent, anchor, j)
            is_ver[j] = true
            uncert_members[j] = true
        end
        comp_err[uf_find(parent, anchor)] = err
        push!(unions, (; orbits = parts, indices = idx, trace_error = err))
    end
    return unions
end
