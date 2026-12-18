# Even a complete permutation can contain a path swap. Use a smaller
# trust region for numerical partition loops and their trace samples.
# The first retry increases the work budget without relaxing the cap.
const _PARTITION_OPTIONS = with_options(first_pass_options(:thorough); β_τ = 0.2)
const _PARTITION_RETRACK = map(default_retrack(:thorough)) do o
    with_options(o; β_τ = min(o.β_τ, _PARTITION_OPTIONS.β_τ))
end

_partition_translate(F, points, p, q, workers) = _trace_translate(
    F, points, p, q, workers, :thorough; options = _PARTITION_OPTIONS, retrack = _PARTITION_RETRACK)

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
    merged
end

struct _PartitionTraces
    defects::Vector{Vector{ComplexDF64}}
    displacements::Vector{Float64}
    valid::BitVector
    floor::Float64
    tracked_paths::Int
end

function _partition_traces(F_slice, W0, base, p1, p2, ρ, r1, r2, eff_workers;
        indices = eachindex(W0), D = length(W0), moved = 0, partners = nothing)
    n = size(F_slice, 2)
    mirrored = isnothing(r2)
    if mirrored
        @assert length(partners) == length(r1) == length(W0) && all(is_success, r1)
        @assert all(i -> partners[partners[i]] == i, eachindex(partners))
    end
    ok_idx = Int[j for j in eachindex(W0) if is_success(r1[j]) && (mirrored || is_success(r2[j]))]
    W0_dd = _refine_dd_batch(F_slice, W0[ok_idx], base, eff_workers)
    x1_dd = _refine_dd_batch(F_slice, [r1[j].x for j in ok_idx], p1, eff_workers)
    # For a complete real slice, endpoint j at the second translation is
    # the conjugate of endpoint partners[j] at the first translation.
    x2_dd = mirrored ? nothing :
        _refine_dd_batch(F_slice, [r2[j].x for j in ok_idx], p2, eff_workers)

    δ_vecs = fill(ComplexDF64[], D)
    pt_disp = zeros(Float64, D)
    valid_trace = falses(D)
    max_x = 1.0
    for (pos, k) in enumerate(ok_idx)
        j = indices[k]
        valid_trace[j] = true
        x0, x1 = W0_dd[pos], x1_dd[pos]
        x2 = mirrored ? x1_dd[partners[k]] : x2_dd[pos]
        dj = Vector{ComplexDF64}(undef, n)
        md = 0.0
        @inbounds for i = 1:n
            y = mirrored ? conj(x2[i]) : x2[i]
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
    _PartitionTraces(δ_vecs, pt_disp, valid_trace, 1e-12 * max_x, moved + (mirrored ? 1 : 2) * length(W0))
end

function _tilted_traces(F, points, p0, b_indices, seed, workers; salt::UInt64 = 0x8db43fa23ce913b7)
    rng = Random.Xoshiro(UInt64(seed) ⊻ salt)
    D = length(points)
    total_moved = 0
    for attempt in 1:2
        L = _sample_scaled_subspace(size(F, 2), length(b_indices),
            max(1.0, LinearAlgebra.norm(view(p0, b_indices))), rng)
        q = _subspace_to_params(L)
        # Track p0 -> q AND verify the return trip q -> p0 so a path swap during
        # the tilt cannot silently corrupt both subsequent trace samples.
        moved = _partition_translate(F, points, p0, q, workers)
        total_moved += D
        ok_fwd = findall(is_success, moved)
        xs_fwd = Vector{ComplexF64}[moved[j].x for j in ok_fwd]
        returned = isempty(xs_fwd) ? PathRecord[] : _partition_translate(F, xs_fwd, q, p0, workers)
        total_moved += length(xs_fwd)
        indices = Int[]
        xs = Vector{ComplexF64}[]
        swapped = false
        for (pos, j) in enumerate(ok_fwd)
            r_back = returned[pos]
            s_j = max(1.0, LinearAlgebra.norm(points[j], Inf))
            if is_success(r_back) && LinearAlgebra.norm(r_back.x - points[j], Inf) <= 1e-6 * s_j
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
        r1 = isempty(xs) ? PathRecord[] : _partition_translate(F, xs, q, q1, workers)
        r2 = isempty(xs) ? PathRecord[] : _partition_translate(F, xs, q, q2, workers)
        return _partition_traces(F, xs, base, q1, q2, ρ, r1, r2, workers;
            indices, D, moved = total_moved)
    end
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
    worst / scale
end

# A union of two components passes the trace test too. Require each
# proposed part and its complement to pass in both orientations. A single
# point is weak evidence and is handled before loop tracking instead.
function _trace_split(group, primary, second_trace, tol)
    n = length(group)
    n < 4 && return nothing
    function confirm(part)
        _partition_trace_error(primary, part) < tol || return nothing
        rest = setdiff(group, part)
        _partition_trace_error(primary, rest) < tol || return nothing
        t = second_trace()
        _partition_trace_error(t, part) < tol && _partition_trace_error(t, rest) < tol ?
            (collect(part), rest) : nothing
    end
    # Bound the cost of the numerical safeguard on high-degree systems.
    if n <= 64
        for i in 1:n-1, j in i+1:n
            split = confirm((group[i], group[j]))
            isnothing(split) || return split
        end
    end
    if 6 <= n <= 12
        part = Int[]
        for mask in 1:(1 << n)-1
            3 <= count_ones(mask) <= n ÷ 2 || continue
            empty!(part)
            for i in 1:n
                isodd(mask >> (i-1)) && push!(part, group[i])
            end
            split = confirm(part)
            isnothing(split) || return split
        end
    end
    nothing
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
    out
end

const _MAX_COMBINATORIAL_ORBITS = 10

# 2-3 orientation DD combinatorial orbit unions (upgraded from HC.jl's `certify_orbit_unions!`):
# When monodromy stalls with unmerged unverified sub-orbits (2 <= m <= max_orbits) whose own
# traces do NOT vanish, find minimal unions of >= 2 orbits that pass BOTH the primary DD trace
# AND an independent tilted orientation (plus a 3rd orientation for weak DD passes > 1e-18)
# with no passing proper subset. Marks merged members in `uncert_members` and returns the
# union records so callers preserve honest `:trace_union` provenance.
function _combine_trace_orbits!(parent::Vector{Int}, is_ver::BitVector,
        comp_err::Dict{Int,Float64}, uncert_members::BitVector,
        primary::_PartitionTraces, second_trace, third_trace, trace_tol::Real;
        max_orbits::Int = _MAX_COMBINATORIAL_ORBITS)
    D = length(parent)
    groups = Dict{Int,Vector{Int}}()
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

    masks = Int[mask for mask in 1:((1 << m) - 1) if count_ones(mask) >= 2]
    sort!(masks; by = count_ones)
    used = 0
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
        if err > 1e-18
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
    unions
end
