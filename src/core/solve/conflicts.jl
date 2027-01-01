# Both find_duplicates and distinct_classes store the smallest member index
# as the class representative. Allocate a group only at the second member.
function _conflict_groups(ok::Vector{Int}, classes::Vector{Int})
    groups = Dict{Int, Vector{Int}}()
    for (k, c) in enumerate(classes)
        (iszero(c) || c == k) && continue
        group = get!(groups, c) do
            Int[ok[c]]
        end
        push!(group, ok[k])
    end
    return sort!([sort!(group) for group in values(groups)])
end

# Conflict clusters and undecided pairs directly from already-proven Certificates
# (O(N log N) via `distinct_classes`, replacing `duplicates!` when every regular endpoint
# certified during the endgame).
function cert_conflicts(ok::Vector{Int}, certs::Vector{Union{Nothing, SolutionCertificate}})
    isempty(ok) && return Vector{Int}[], Int[], Int[]
    cs = SolutionCertificate[certs[i]::SolutionCertificate for i in ok]
    classes, undecided = distinct_classes(cs)
    conflicts = _conflict_groups(ok, classes)
    paired = sort!(unique!([ok[k] for k in [first.(undecided); last.(undecided)]]))
    return conflicts, copy(paired), paired
end

Base.@nospecializeinfer function regular_conflicts(
        @nospecialize(Hs), records::Vector{PathResult},
        @nospecialize(rtol::Real), @nospecialize(certs);
        @nospecialize(dup_caches = nothing), @nospecialize(Ws_ref = nothing)
    )
    ok = [r.start for r in records if is_nonsingular(r)]
    if certs !== nothing && all(i -> certs[i] !== nothing && is_certified(certs[i]), ok)
        return cert_conflicts(ok, certs)
    end
    endpoint_conflicts(Hs, records, rtol; dup_caches, Ws_ref)
end

# Coordinate-wise pure median scale (no `1e-8 * max` outlier inflation so extreme roots at
# 1e20 do not crush moderate roots at 1e1 in `clusters`). Strictly column-scale invariant.
function _median_scale(xs::AbstractVector{<:AbstractVector})
    return Certification.coordinate_scales(xs) do m, hi
        m > 0 ? m : (hi > 0 ? hi : 1.0)
    end
end

# If a coordinate is zero at all endpoints up to rounding, then its size is not a scale.
# Newton's method cannot converge in such a weight, and copies of an endpoint look different.
function _floor_noise_scales(w, xs)
    top = maximum((w[i] for i in eachindex(w) if any(x -> !iszero(x[i]), xs)); init = 0.0)
    return max.(w, 1.0e-14 * top)
end

# Conflict clusters (records whose endpoints are the same zero) and unsure records among the
# successful records, from the Newton–Kantorovich duplicate detector (`duplicates!`, which
# also refines the endpoints in place).
endpoint_conflicts(
    H::AbstractHomotopy, records, rtol,
    params = last(target_system_and_params(H)), r_e::Real = 0.0
) =
    endpoint_conflicts([H], records, rtol, params, r_e)

Base.@nospecializeinfer @noinline function _refine_ext_conflicts(
        conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
        paired::Vector{Int}, records::Vector{PathResult}, @nospecialize(Hs::AbstractVector),
        @nospecialize(params), r_e::Float64 = 0.0
    )
    F1, _ = r_e != 0.0 ? slice_system_and_params(Hs[1], r_e) : target_system_and_params(Hs[1])
    csys = certifiable(F1)
    csys === nothing && return conflicts, unsure, paired
    p_cert = r_e != 0.0 ? slice_params_ext(Hs[1], r_e) : params
    check_set = Set{Int}()
    for c in conflicts
        if any(i -> records[i].x_ext !== nothing, c)
            union!(check_set, c)
        end
    end
    if any(i -> records[i].x_ext !== nothing, paired)
        union!(check_set, paired)
    end
    if r_e == 0.0
        for i in unsure
            records[i].x_ext !== nothing && push!(check_set, i)
        end
    end
    isempty(check_set) && return conflicts, unsure, paired
    check_idx = sort!(collect(check_set))
    nw = min(length(Hs), length(check_idx))
    ccs = [
        certify_cache(
            certifiable(
                first(
                    r_e != 0.0 ?
                        slice_system_and_params(Hs[w], r_e) : target_system_and_params(Hs[w])
                )
            )
        ) for w in 1:nw
    ]
    any(isnothing, ccs) && return conflicts, unsure, paired
    real_sys = is_real_cert_system(csys, params)
    certs_sub = Vector{SolutionCertificate}(undef, length(check_idx))
    each_path(ccs, length(check_idx)) do ccw, k
        i = check_idx[k]
        xi = records[i].x_ext !== nothing ? records[i].x_ext : records[i].x
        certs_sub[k] = certify_endpoint!(
            ccw, xi, p_cert, k;
            level = :full, max_precision = 512, real_system = real_sys
        )
    end
    classes_sub, undecided_sub = distinct_classes(certs_sub)
    class_of = Dict{Int, Int}()
    uncert_set = Set{Int}()
    for (k, i) in enumerate(check_idx)
        if classes_sub[k] > 0
            class_of[i] = classes_sub[k]
        else
            push!(uncert_set, i)
        end
    end
    undecided_set = Set{Int}()
    for (a, b) in undecided_sub
        push!(undecided_set, check_idx[a])
        push!(undecided_set, check_idx[b])
    end
    new_conflicts = Vector{Int}[]
    extra_paired = Set{Int}()
    for c in conflicts
        if !any(i -> i in check_set, c)
            push!(new_conflicts, c)
            continue
        end
        cert_c = Int[i for i in c if haskey(class_of, i)]
        uncert_c = Int[i for i in c if !haskey(class_of, i)]
        if isempty(cert_c)
            push!(new_conflicts, c)
        else
            by_cls = Dict{Int, Vector{Int}}()
            for i in cert_c
                push!(get!(by_cls, class_of[i], Int[]), i)
            end
            for g in values(by_cls)
                length(g) > 1 && push!(new_conflicts, sort!(g))
            end
            if length(uncert_c) > 1
                push!(new_conflicts, sort!(uncert_c))
            elseif length(uncert_c) == 1
                push!(extra_paired, uncert_c[1])
            end
        end
    end
    sort!(new_conflicts)
    # Any certified pair sharing a class inside check_set is a proven conflict even if
    # duplicates! only marked them paired/unconverged.
    by_all = Dict{Int, Vector{Int}}()
    for (i, cls) in class_of
        push!(get!(by_all, cls, Int[]), i)
    end
    for g in values(by_all)
        if length(g) > 1
            sg = sort!(g)
            any(==(sg), new_conflicts) || push!(new_conflicts, sg)
        end
    end
    sort!(new_conflicts)
    all_checked_cert = isempty(uncert_set)
    new_paired = Int[]
    for i in paired
        if haskey(class_of, i) && !(i in undecided_set) && all_checked_cert
            continue
        end
        push!(new_paired, i)
    end
    union!(new_paired, extra_paired, undecided_set)
    sort!(unique!(new_paired))
    new_unsure = Int[]
    for i in unsure
        if haskey(class_of, i) && !(i in undecided_set) &&
                (!(i in paired) || all_checked_cert)
            continue
        end
        push!(new_unsure, i)
    end
    union!(new_unsure, new_paired)
    sort!(unique!(new_unsure))
    new_conflicts, new_unsure, new_paired
end

@noinline function _endpoint_estimates_single!(
        est::Vector{NewtonEstimate}, dc,
        xs::Vector{Vector{ComplexF64}}, p::Union{Nothing, Vector{ComplexF64}},
        weights::Vector{Float64}
    )
    @inbounds for k in eachindex(est)
        est[k] = newton_estimate!(dc, xs[k], p, weights)
    end
    return est
end

const _DUP_BATCH_CHUNK = 64
const _DUP_BATCH_OPTS = TrackerOptions()

@inline function _batch_wnorm_lane(raw::AbstractMatrix{Float64}, w::Int, W_w::Int, inv_w::Vector{Float64}, n::Int)
    wi = W_w + w
    mx = 0.0
    @inbounds for i in 1:n
        re = raw[w, i]; im = raw[wi, i]
        (isfinite(re) && isfinite(im)) || return Inf
        r2 = muladd(re, re, im * im)
        a = 0x1p-996 <= r2 < 0x1p996 ? sqrt(r2) : (r2 == 0.0 ? 0.0 : hypot(re, im))
        v = a * inv_w[i]
        v > mx && (mx = v)
    end
    return mx
end

@inline function _can_batch_endpoint_estimates(Ws, F1, p, nok::Int)
    WASM_BUILD && return false
    (Ws !== nothing && !isempty(Ws) && p !== nothing) || return false
    W1 = first(Ws)
    W1 isa BatchWorkspace || return false
    W_w = _width(W1)
    nok >= W_w || return false
    return W1.F_sys === F1 && F1 isa ModelKit.InterpretedSystem &&
        W1.m == W1.n && W1.scale_c === nothing && W1.scale_d === nothing &&
        W1.has_direct_param_tape && W1.lu8.tag != BLU_SLOT && W1.lu8.tag != BLU_QR &&
        length(p) == length(W1.p8)
end

@noinline function _batch_endpoint_chunk!(
        W::BatchWorkspace{N}, est::Vector{NewtonEstimate}, fallback::Vector{Bool},
        xs::Vector{Vector{ComplexF64}}, p::Vector{ComplexF64},
        weights::Vector{Float64}, inv_w::Vector{Float64},
        phases::Matrix{ComplexF64}, lo::Int, hi::Int,
        u0::Vector{ComplexVec{N}}, x_save::Vector{ComplexVec{N}},
        β1::Vector{Float64}, β2::Vector{Float64}, ωv::Vector{Float64}
    ) where {N}
    F = W.F_sys::ModelKit.InterpretedSystem
    n = W.n
    CV = ComplexVec{N}
    raw_x = reinterpret(reshape, Float64, W.x8)
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    raw_xs = reinterpret(reshape, Float64, x_save)
    up = W.dy1
    um = W.dy2
    ρ = 1.0e-4
    inv_ρ2 = 1.0 / (ρ * ρ)
    safety = 4.0
    i = lo
    while i + N - 1 <= hi
        fb_mask = 0
        first_ok = 0
        @inbounds for w in 1:N
            xk = xs[i + w - 1]
            fin = true
            wi = N + w
            for j in 1:n
                zj = xk[j]
                re, im = real(zj), imag(zj)
                if !(isfinite(re) && isfinite(im))
                    fin = false
                    break
                end
                raw_x[w, j] = re
                raw_x[wi, j] = im
            end
            if fin
                first_ok == 0 && (first_ok = w)
            else
                fb_mask |= 1 << (w - 1)
            end
        end
        if first_ok == 0
            @inbounds for w in 1:N
                fallback[i + w - 1] = true
            end
            i += N
            continue
        end
        if fb_mask != 0
            @inbounds for w in 1:N
                ((fb_mask >> (w - 1)) & 1) == 0 && continue
                wi = N + w; fwi = N + first_ok
                for j in 1:n
                    raw_x[w, j] = raw_x[first_ok, j]
                    raw_x[wi, j] = raw_x[fwi, j]
                end
            end
        end
        # Step 1: 8-wide F+J + LU + Newton update (brings 1e-8 boundary points to ~1e-16).
        _evaluate_factor!(W, _DUP_BATCH_OPTS, false)
        batch_ldiv!(W.Δx8, W.lu8, W.u8)
        all_fb = true
        @inbounds for w in 1:N
            if ((fb_mask >> (w - 1)) & 1) != 0 || !W.lu8.nonsingular[w]
                fb_mask |= 1 << (w - 1)
                β1[w] = Inf
                continue
            end
            b1 = _batch_wnorm_lane(raw_dx, w, N, inv_w, n)
            β1[w] = b1
            if isfinite(b1) && b1 <= 1.0e-4
                all_fb = false
                wi = N + w
                for j in 1:n
                    raw_x[w, j] -= raw_dx[w, j]
                    raw_x[wi, j] -= raw_dx[wi, j]
                end
            else
                fb_mask |= 1 << (w - 1)
            end
        end
        if all_fb
            @inbounds for w in 1:N
                fallback[i + w - 1] = true
            end
            i += N
            continue
        end
        # Step 2: 8-wide chord check at updated x reusing hot W.lu8.
        ModelKit.evaluate!(W.u8, F, W.x8, W.p8)
        batch_ldiv!(W.Δx8, W.lu8, W.u8)
        need_u0_reval = false
        all_fb = true
        @inbounds for w in 1:N
            if ((fb_mask >> (w - 1)) & 1) != 0
                β2[w] = Inf
                continue
            end
            b2 = _batch_wnorm_lane(raw_dx, w, N, inv_w, n)
            β2[w] = b2
            if isfinite(b2) && b2 <= 1.0e-10
                all_fb = false
                b2 > 1.0e-13 && (need_u0_reval = true)
                wi = N + w
                for j in 1:n
                    raw_x[w, j] -= raw_dx[w, j]
                    raw_x[wi, j] -= raw_dx[wi, j]
                end
            else
                fb_mask |= 1 << (w - 1)
            end
        end
        if all_fb
            @inbounds for w in 1:N
                fallback[i + w - 1] = true
            end
            i += N
            continue
        end
        copyto!(x_save, W.x8)
        if need_u0_reval
            ModelKit.evaluate!(u0, F, x_save, W.p8)
        else
            copyto!(u0, W.u8)
        end
        # Step 3: 8-wide central-difference ω probes along the exact two default directions.
        fill!(ωv, 0.0)
        @inbounds for k in 1:2
            for j in 1:n
                δ = ρ * weights[j] * phases[j, k]
                W.x8[j] = ModelKit.op_add(x_save[j], δ)
            end
            ModelKit.evaluate!(up, F, W.x8, W.p8)
            for j in 1:n
                δ = ρ * weights[j] * phases[j, k]
                W.x8[j] = ModelKit.op_sub(x_save[j], δ)
            end
            ModelKit.evaluate!(um, F, W.x8, W.p8)
            for j in 1:n
                u0j = u0[j]
                W.u8[j] = ModelKit.op_sub(ModelKit.op_add(up[j], um[j]), ModelKit.op_add(u0j, u0j))
            end
            batch_ldiv!(W.Δx8, W.lu8, W.u8)
            for w in 1:N
                ((fb_mask >> (w - 1)) & 1) != 0 && continue
                om = _batch_wnorm_lane(raw_dx, w, N, inv_w, n) * inv_ρ2
                ωv[w] = max(ωv[w], om)
            end
        end
        # Step 4: Strict fast-screen acceptance (h ≤ 0.1, r₋ ≤ 1e-7); anything else falls back to DD.
        @inbounds for w in 1:N
            idx = i + w - 1
            if ((fb_mask >> (w - 1)) & 1) != 0
                fallback[idx] = true
                continue
            end
            xn = _batch_wnorm_lane(raw_xs, w, N, inv_w, n)
            om = ωv[w]
            β = max(β2[w], 4.0 * eps() * xn) + 4.0 * eps() * xn
            h = β * (safety * om)
            if isfinite(h) && h <= 0.1
                e = NewtonEstimate(β, om, safety)
                if isfinite(e.r₋) && e.r₋ <= 1.0e-7
                    xk = xs[idx]
                    wi = N + w
                    for j in 1:n
                        xk[j] = ComplexF64(raw_xs[w, j], raw_xs[wi, j])
                    end
                    est[idx] = e
                    continue
                end
            end
            fallback[idx] = true
        end
        i += N
    end
    @inbounds while i <= hi
        fallback[i] = true
        i += 1
    end
    return nothing
end

@noinline function _batch_endpoint_estimates!(
        est::Vector{NewtonEstimate}, fallback::Vector{Bool},
        Ws::AbstractVector{<:BatchWorkspace{N}},
        xs::Vector{Vector{ComplexF64}}, p::Vector{ComplexF64},
        weights::Vector{Float64}
    ) where {N}
    n = length(weights)
    inv_w = Float64[1.0 / weights[j] for j in 1:n]
    phases = Certification.probe_phases(n)
    CV = ComplexVec{N}
    M = length(xs)
    nw = min(length(Ws), cld(M, _DUP_BATCH_CHUNK))
    work = [
        let W = Ws[w]
            W.p_in_jac = false
            @inbounds for j in eachindex(W.p8)
                W.p8[j] = CV(p[j])
            end
            (
                W,
                Vector{CV}(undef, n),
                Vector{CV}(undef, n),
                Vector{Float64}(undef, N),
                Vector{Float64}(undef, N),
                Vector{Float64}(undef, N),
            )
        end for w in 1:nw
    ]
    nchunks = cld(M, _DUP_BATCH_CHUNK)
    each_chunk(work, nchunks) do (W, u0, x_save, β1, β2, ωv), ch
        lo = (ch - 1) * _DUP_BATCH_CHUNK + 1
        hi = min(M, ch * _DUP_BATCH_CHUNK)
        _batch_endpoint_chunk!(
            W, est, fallback, xs, p, weights, inv_w, phases, lo, hi,
            u0, x_save, β1, β2, ωv
        )
    end
    return nothing
end

@noinline function _run_scalar_dup_subset!(
        est::Vector{NewtonEstimate}, indices::Vector{Int},
        Hs::AbstractVector, F1, xs::Vector{Vector{ComplexF64}},
        p::Union{Nothing, Vector{ComplexF64}}, weights::Vector{Float64},
        r_e::Real, dup_caches, use_pool::Bool
    )
    isempty(indices) && return nothing
    nw = use_pool ? min(length(dup_caches), length(Hs), length(indices)) :
        min(length(Hs), length(indices))
    if nw <= 1
        dc = use_pool ? dup_caches[1] : DuplicateCache(F1)
        @inbounds for k in indices
            est[k] = newton_estimate!(dc, xs[k], p, weights)
        end
    else
        dcs_use = if use_pool
            nw == length(dup_caches) ? dup_caches : view(dup_caches, 1:nw)
        else
            [
                DuplicateCache(
                    first(
                        r_e != 0.0 ? slice_system_and_params(Hs[w], r_e) :
                            target_system_and_params(Hs[w])
                    )
                ) for w in 1:nw
            ]
        end
        each_path(dcs_use, length(indices)) do dc, j
            k = indices[j]
            est[k] = newton_estimate!(dc, xs[k], p, weights)
        end
    end
    return nothing
end

# Fast O(N log N) spatial pre-filter at an intermediate endgame boundary `r_e > 0`:
# any Float64 endpoint that converged cleanly (`accuracy <= 1e-7`) and has no neighbour
# within weighted ∞-norm distance `pre_tol = max(1e-3, 100 * rtol)` cannot collide with
# another endpoint. Returns the sorted subset of indices `1:length(ok)` that still require
# Newton–Kantorovich duplicate verification (typically empty on clean solves).
function _boundary_conflict_candidates(
        records::Vector{PathResult}, ok::Vector{Int},
        xs::Vector{Vector{ComplexF64}}, weights::Vector{Float64}, rtol::Float64
    )
    N = length(ok)
    n = length(weights)
    pre_tol = max(1.0e-3, 100.0 * rtol)
    inv_w = Float64[1.0 / weights[d] for d in 1:n]
    a, b = Certification.projection_coefficients(n)
    L = sum(a) + sum(b)
    half_span = 0.5 * L * pre_tol

    need = fill(false, N)
    lo = Vector{Float64}(undef, N)
    hi = Vector{Float64}(undef, N)
    finite_idx = Int[]
    sizehint!(finite_idx, N)
    @inbounds for k in 1:N
        rec = records[ok[k]]
        xk = xs[k]
        ℓ = 0.0
        s = 0.0
        fin = true
        for d in 1:n
            z = xk[d]
            zr, zi = real(z), imag(z)
            if !(isfinite(zr) && isfinite(zi))
                fin = false
                break
            end
            iw = inv_w[d]
            ad, bd = a[d], b[d]
            ℓ += (ad * zr + bd * zi) * iw
            s += (ad + bd) * max(abs(zr), abs(zi)) * iw
        end
        if !fin || !isfinite(ℓ) || !isfinite(s)
            need[k] = true
            continue
        end
        r = half_span + 1.0e-12 * s
        lo[k] = ℓ - r
        hi[k] = ℓ + r
        push!(finite_idx, k)
        if rec.x_ext !== nothing || isempty(rec.attempts) ||
                !(rec.attempts[end].accuracy <= 1.0e-4)
            need[k] = true
        end
    end

    # Check every pair whose 1D projections overlap against the exact weighted ∞-norm.
    Certification.overlapping_pairs(finite_idx, lo, hi) do i, j
        (need[i] && need[j]) && return
        xi, xj = xs[i], xs[j]
        far = false
        @inbounds for d in 1:n
            if abs(xi[d] - xj[d]) * inv_w[d] > pre_tol
                far = true
                break
            end
        end
        if !far
            need[i] = true
            need[j] = true
        end
    end
    return findall(need)
end

@noinline function _batch_endpoint_conflicts(
        Ws_cached, Hs::AbstractVector, F1,
        xs_eval::Vector{Vector{ComplexF64}}, p_vec::Vector{ComplexF64},
        weights_full::Union{Nothing, Vector{Float64}}, r_e::Float64,
        dup_caches, use_pool::Bool
    )
    weights = weights_full === nothing ? endpoint_weights(xs_eval) : weights_full
    est = Vector{NewtonEstimate}(undef, length(xs_eval))
    fallback = fill(false, length(xs_eval))
    _batch_endpoint_estimates!(est, fallback, Ws_cached, xs_eval, p_vec, weights)
    fb_idx = findall(fallback)
    _run_scalar_dup_subset!(est, fb_idx, Hs, F1, xs_eval, p_vec, weights, r_e, dup_caches, use_pool)
    D_fast = find_duplicates(xs_eval, est; weights)
    # Re-verify any detected conflict cluster, unsure pair, or unconverged path using
    # exact double-double scalar `newton_estimate!` if it was fast-screened in Float64.
    recheck = BitSet()
    for k in eachindex(D_fast.cluster)
        c = D_fast.cluster[k]
        if c != k
            fallback[k] || push!(recheck, k)
            fallback[c] || push!(recheck, c)
        end
    end
    for (a, b) in D_fast.unsure
        fallback[a] || push!(recheck, a)
        fallback[b] || push!(recheck, b)
    end
    for k in D_fast.unconverged
        fallback[k] || push!(recheck, k)
    end
    if !isempty(recheck)
        rc_idx = collect(recheck)
        _run_scalar_dup_subset!(est, rc_idx, Hs, F1, xs_eval, p_vec, weights, r_e, dup_caches, use_pool)
        D_fast = find_duplicates(xs_eval, est; weights)
    end
    return D_fast
end

Base.@nospecializeinfer @noinline function endpoint_conflicts(
        @nospecialize(Hs::AbstractVector),
        records::Vector{PathResult}, @nospecialize(rtol::Real), @nospecialize(params = nothing),
        @nospecialize(r_e::Real = 0.0); @nospecialize(dup_caches = nothing),
        @nospecialize(Ws_ref = nothing)
    )
    ok = [r.start for r in records if is_nonsingular(r)]
    isempty(ok) && return Vector{Int}[], Int[], Int[]
    r_e > 0.0 && length(ok) < 2 && return Vector{Int}[], Int[], Int[]
    F1, p1 = r_e != 0.0 ? slice_system_and_params(Hs[1], r_e) : target_system_and_params(Hs[1])
    p_eff = params === nothing ? p1 : params
    has_ext = any(i -> records[i].x_ext !== nothing, ok)
    xs = [records[i].x_ext === nothing ? records[i].x : copy(records[i].x) for i in ok] # refined in place for Float64 records
    ok_eval = ok
    xs_eval = xs
    weights_full = nothing
    if r_e > 0.0
        weights_full = endpoint_weights(xs)
        cand = _boundary_conflict_candidates(records, ok, xs, weights_full, Float64(rtol))
        isempty(cand) && return Vector{Int}[], Int[], Int[]
        if length(cand) < length(ok)
            ok_eval = Int[ok[k] for k in cand]
            xs_eval = Vector{ComplexF64}[xs[k] for k in cand]
        end
    end
    use_pool = dup_caches !== nothing && !isempty(dup_caches) &&
        (r_e == 0.0 || dup_caches[1].F === F1)
    nw = use_pool ? min(length(dup_caches), length(Hs), length(ok_eval)) : min(length(Hs), length(ok_eval))
    Ws_cached = Ws_ref === nothing ? nothing : Ws_ref[]
    p_vec = isnothing(p_eff) ? nothing : Vector{ComplexF64}(p_eff)
    D = if _can_batch_endpoint_estimates(Ws_cached, F1, p_vec, length(ok_eval))
        @cold _batch_endpoint_conflicts(
            Ws_cached, Hs, F1, xs_eval, p_vec::Vector{ComplexF64},
            weights_full, Float64(r_e), dup_caches, use_pool
        )::Certification.DuplicateResult
    elseif !use_pool && (nw ≤ 1 || length(ok_eval) < 2)
        weights_full === nothing ? duplicates!(F1, xs_eval, p_eff) :
            duplicates!(F1, xs_eval, p_eff; weights = weights_full)
    else
        weights = weights_full === nothing ? endpoint_weights(xs_eval) : weights_full
        est = Vector{NewtonEstimate}(undef, length(ok_eval))
        if use_pool && nw == 1
            _endpoint_estimates_single!(est, dup_caches[1], xs_eval, p_vec, weights)
        else
            dcs_use = if use_pool
                nw == length(dup_caches) ? dup_caches : view(dup_caches, 1:nw)
            else
                [
                    DuplicateCache(
                        first(
                            r_e != 0.0 ? slice_system_and_params(Hs[w], r_e) :
                                target_system_and_params(Hs[w])
                        )
                    ) for w in 1:nw
                ]
            end
            each_path(dcs_use, length(ok_eval)) do dc, k
                est[k] = newton_estimate!(dc, xs_eval[k], p_vec, weights)
            end
        end
        find_duplicates(xs_eval, est; weights)
    end
    if !isempty(D.unconverged)
        # Tiny coordinates of regular endpoints converge with their own scale. Only otherwise
        # treat them as rounding noise.
        strict = weights_full === nothing ? endpoint_weights(xs) : weights_full
        weights = _floor_noise_scales(strict, xs)
        weights == strict || (D = duplicates!(F1, xs_eval, p_eff; weights))
    end
    conflicts = _conflict_groups(ok_eval, D.cluster)
    paired = sort!(unique!(Int[ok_eval[k] for k in [first.(D.unsure); last.(D.unsure)]]))
    # the detector has no radius for an unconverged endpoint: fall back to the tolerance
    # for its neighbours
    loose = Int[ok_eval[k] for k in D.unconverged]
    if !isempty(loose)
        w_loose = _median_scale(xs)
        for c in clusters([r.x for r in records], ok; rtol, σ = w_loose)
            any(in(loose), c) && union!(paired, c)
        end
        sort!(paired)
    end
    unsure = sort!(unique!(Int[paired; loose]))
    # `paired`: the unsure records that may coincide with another endpoint (retracked like
    # conflicts); an unconverged endpoint alone (e.g. singular) is not helped by tracking it
    # again
    if has_ext && (!isempty(conflicts) || !isempty(unsure))
        return Base.inferencebarrier(_refine_ext_conflicts)(
            conflicts, unsure, paired, records,
            Hs, p_eff, Float64(r_e)
        )::Tuple{Vector{Vector{Int}}, Vector{Int}, Vector{Int}}
    end
    conflicts, unsure, paired
end

# Singular endpoints grouped by scale-invariant relative distance `rtol` (singletons
# included), with the complete-cycle check; sets `cluster` of the records (0 for the others)
Base.@nospecializeinfer function singular_clusters!(
        records::Vector{PathResult},
        @nospecialize(rtol::Real),
        @nospecialize(σ::Union{Nothing, AbstractVector{<:Real}} = nothing)
    )
    foreach(rec -> rec.cluster = 0, records)
    idx = [
        r.start for r in records if r.kind === :singular &&
            !(r.endgame !== nothing && r.endgame.confirmation === :positive_dim_drop)
    ]
    isempty(idx) && return SingularCluster[]
    xs = [r.x for r in records]
    groups = clusters(xs, idx; rtol, σ)
    inside = Set(reduce(vcat, groups; init = Int[]))
    append!(groups, [[i] for i in idx if !(i in inside)])
    sort!(groups)
    map(enumerate(groups)) do (k, g)
        foreach(i -> records[i].cluster = k, g)
        w = [records[i].winding for i in g]
        consistent = all(m -> m > 0 && count(==(m), w) % m == 0, w)
        SingularCluster(g, sum(xs[g]) ./ length(g), length(g), w, consistent)
    end
end

Base.@nospecializeinfer function _reconcile_cert_conflicts!(
        conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
        cert::CertificationResult, ok::Vector{Int}, records::Vector{PathResult},
        @nospecialize(endgame), certify::Symbol, rtol::Float64
    )
    isempty(ok) && return
    fcerts = cert.certificates
    by_cls = Dict{Int, Vector{Int}}()
    for (k, cl_id) in enumerate(cert.classes)
        cl_id > 0 && push!(get!(by_cls, cl_id, Int[]), ok[k])
    end
    for g in values(by_cls)
        if length(g) > 1
            sg = sort!(g)
            any(==(sg), conflicts) || push!(conflicts, sg)
        end
    end
    sort!(conflicts)
    undec_ks = Set{Int}()
    for (a, b) in cert.undecided
        push!(undec_ks, a, b)
    end
    decided_ok = Set{Int}(ok[k] for k in eachindex(ok) if is_certified(fcerts[k]) && !(k in undec_ks))
    filter!(i -> !(i in decided_ok), unsure)
    for (a, b) in cert.undecided
        push!(unsure, ok[a], ok[b])
    end
    uncert_ok = Int[ok[k] for k in eachindex(ok) if !is_certified(fcerts[k])]
    if !isempty(uncert_ok)
        if endgame !== nothing || certify === :full
            append!(unsure, uncert_ok)
        else
            w_uc = _median_scale([records[i].x for i in ok])
            for c in clusters([r.x for r in records], ok; rtol, σ = w_uc)
                any(in(uncert_ok), c) && append!(unsure, c)
            end
        end
    end
    sort!(unique!(unsure))
    nothing
end

Base.@nospecializeinfer @noinline function _make_certify_caches(@nospecialize(systems::AbstractVector), nw::Int = length(systems))
    cc1 = certify_cache(systems[1])
    cc1 === nothing && return nothing
    ccs = Vector{typeof(cc1)}(undef, nw)
    ccs[1] = cc1
    if nw > 1
        s1 = systems[1]
        if s1 isa ModelKit.InterpretedSystem
            P1 = certification_system(s1)
            for k in 2:nw
                sk = systems[k]
                if sk isa ModelKit.InterpretedSystem && sk.certification_system === nothing && sk.system === s1.system
                    sk.certification_system = P1 === s1 ? sk : P1
                end
            end
        end
        with_single_blas_thread() do
            @sync for k in 2:nw
                Threads.@spawn :default begin
                    ccs[k] = certify_cache(systems[k])
                end
            end
        end
    end
    ccs
end

Base.@nospecializeinfer @noinline function _tighten_undecided_certs!(
        @nospecialize(ccs),
        final_certs::Vector{SolutionCertificate}, undecided::Vector{Tuple{Int, Int}},
        ok::Vector{Int}, records::Vector{PathResult}, @nospecialize(q), real_sys::Bool
    )
    u_ks = sort!(unique!(vcat(first.(undecided), last.(undecided))))
    each_path(view(ccs, 1:min(length(ccs), length(u_ks))), length(u_ks)) do ccw, j
        k = u_ks[j]
        i = ok[k]
        xi = records[i].x_ext !== nothing ? records[i].x_ext : records[i].x
        fc = certify_endpoint!(
            ccw, xi, q, k;
            level = :full, max_precision = max(CERTIFY_MAX_PRECISION, 512),
            real_system = real_sys
        )
        is_certified(fc) && (final_certs[k] = fc)
    end
    distinct_classes(final_certs)
end

Base.@nospecializeinfer function _certify_records!(
        records::Vector{PathResult}, conflicts::Vector{Vector{Int}},
        unsure::Vector{Int}, @nospecialize(csys), @nospecialize(q), @nospecialize(endgame),
        certify::Symbol, rtol::Float64, seconds::Dict{Symbol, Float64};
        workers::Int = 1,
        @nospecialize(Hs = nothing),
        @nospecialize(ccs_pool = nothing),
        @nospecialize(pre_certs = nothing),
        pre_cert_map::Union{Nothing, Dict{Int, SolutionCertificate}} = nothing,
        reuse_square_only::Bool = false,
        tighten_undecided::Bool = true,
        progress::Bool = false
    )
    _certify_records_impl!(
        records, conflicts, unsure, csys, q, endgame, certify, rtol, seconds,
        workers, Hs, ccs_pool, pre_certs, pre_cert_map, reuse_square_only, tighten_undecided,
        progress
    )
end

Base.@nospecializeinfer @noinline function _certify_records_impl!(
        records::Vector{PathResult},
        conflicts::Vector{Vector{Int}}, unsure::Vector{Int}, @nospecialize(csys), @nospecialize(q),
        @nospecialize(endgame), certify::Symbol, rtol::Float64, seconds::Dict{Symbol, Float64},
        workers::Int, @nospecialize(Hs), @nospecialize(ccs_pool), @nospecialize(pre_certs),
        pre_cert_map::Union{Nothing, Dict{Int, SolutionCertificate}}, reuse_square_only::Bool,
        tighten_undecided::Bool, progress::Bool
    )
    certify === :none && return nothing
    t0 = time()
    ok = Int[r.start for r in records if is_nonsingular(r)]
    if isempty(ok)
        seconds[:certify] = get(seconds, :certify, 0.0) + (time() - t0)
        return CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
    end
    nw = Hs !== nothing ? min(length(Hs), length(ok)) :
        max(1, min(workers, Threads.nthreads(:default), length(ok)))
    ccs = if ccs_pool !== nothing && length(ccs_pool) ≥ nw
        nw == length(ccs_pool) ? ccs_pool : view(ccs_pool, 1:nw)
    elseif Hs !== nothing
        _make_certify_caches([certifiable(first(target_system_and_params(Hs[k]))) for k in 1:nw], nw)
    else
        _make_certify_caches([k == 1 ? csys : worker_system(csys) for k in 1:nw], nw)
    end
    cert = if ccs !== nothing
        real_sys = is_real_cert_system(csys, q)
        can_reuse = !reuse_square_only || (
            let (mc, nc) = size(csys)
                mc == nc
            end
        )
        final_certs = Vector{SolutionCertificate}(undef, length(ok))
        counter = progress ? Progress.path_progress(:certification, length(ok)) : nothing
        progress && Progress.observing(:solve) && Progress.batch(:certification, 0, length(ok))
        each_path(ccs, length(ok)) do ccw, k
            i = ok[k]
            c = if !can_reuse
                nothing
            elseif pre_cert_map !== nothing
                get(pre_cert_map, i, nothing)
            elseif pre_certs !== nothing
                pre_certs[i]
            else
                nothing
            end
            if c !== nothing && is_certified(c)
                final_certs[k] = Certification.reindex_certificate(c, k)
            else
                xi = records[i].x_ext !== nothing ? records[i].x_ext : records[i].x
                lvl = records[i].x_ext !== nothing ? :full : certify
                fc = certify_endpoint!(ccw, xi, q, k; level = lvl, real_system = real_sys)
                # Escalate the rare ill-conditioned regular endpoint that :mild
                # Float64/DD balls cannot enclose (e.g. cond ~ 1e15) to Arb :full.
                if !is_certified(fc) && lvl === :mild
                    fc = certify_endpoint!(ccw, xi, q, k; level = :full, real_system = real_sys)
                end
                final_certs[k] = fc
            end
            counter === nothing || Progress.advance_paths!(
                counter;
                certified = is_certified(final_certs[k]), real_certified = is_real(final_certs[k]),
                failed = !is_certified(final_certs[k])
            )
        end
        if counter !== nothing
            Progress.finish_paths!(counter)
        elseif progress && Progress.observing(:solve)
            Progress.batch(:certification, length(ok), length(ok))
        end
        classes, undecided = distinct_classes(final_certs)
        if tighten_undecided && !isempty(undecided)
            classes, undecided = Base.inferencebarrier(_tighten_undecided_certs!)(
                ccs, final_certs,
                undecided, ok, records, q, real_sys
            )::Tuple{Vector{Int}, Vector{Tuple{Int, Int}}}
        end
        CertificationResult(final_certs, classes, undecided)
    else
        Certification.certify(csys, [records[i].x for i in ok], q; level = certify, workers = 1)
    end
    if cert !== nothing
        _reconcile_cert_conflicts!(conflicts, unsure, cert, ok, records, endgame, certify, rtol)
    end
    seconds[:certify] = get(seconds, :certify, 0.0) + (time() - t0)
    cert
end
