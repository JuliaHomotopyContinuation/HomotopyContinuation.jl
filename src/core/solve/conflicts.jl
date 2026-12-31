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
        @nospecialize(rtol::Real), @nospecialize(certs); @nospecialize(dup_caches = nothing)
    )
    ok = [r.start for r in records if is_nonsingular(r)]
    if certs !== nothing && all(i -> certs[i] !== nothing && is_certified(certs[i]), ok)
        return cert_conflicts(ok, certs)
    end
    endpoint_conflicts(Hs, records, rtol; dup_caches)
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

Base.@nospecializeinfer @noinline function endpoint_conflicts(
        @nospecialize(Hs::AbstractVector),
        records::Vector{PathResult}, @nospecialize(rtol::Real), @nospecialize(params = nothing),
        @nospecialize(r_e::Real = 0.0); @nospecialize(dup_caches = nothing)
    )
    ok = [r.start for r in records if is_nonsingular(r)]
    isempty(ok) && return Vector{Int}[], Int[], Int[]
    F1, p1 = r_e != 0.0 ? slice_system_and_params(Hs[1], r_e) : target_system_and_params(Hs[1])
    p_eff = params === nothing ? p1 : params
    has_ext = any(i -> records[i].x_ext !== nothing, ok)
    xs = [records[i].x_ext === nothing ? records[i].x : copy(records[i].x) for i in ok] # refined in place for Float64 records
    use_pool = dup_caches !== nothing && !isempty(dup_caches) &&
        (r_e == 0.0 || dup_caches[1].F === F1)
    nw = use_pool ? min(length(dup_caches), length(Hs), length(ok)) : min(length(Hs), length(ok))
    D = if !use_pool && (nw ≤ 1 || length(ok) < 2)
        duplicates!(F1, xs, p_eff)
    else
        weights = endpoint_weights(xs)
        p = isnothing(p_eff) ? nothing : Vector{ComplexF64}(p_eff)
        est = Vector{NewtonEstimate}(undef, length(ok))
        if use_pool && nw == 1
            _endpoint_estimates_single!(est, dup_caches[1], xs, p, weights)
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
            each_path(dcs_use, length(ok)) do dc, k
                est[k] = newton_estimate!(dc, xs[k], p, weights)
            end
        end
        find_duplicates(xs, est; weights)
    end
    if !isempty(D.unconverged)
        # Tiny coordinates of regular endpoints converge with their own scale. Only otherwise
        # treat them as rounding noise.
        strict = endpoint_weights(xs)
        weights = _floor_noise_scales(strict, xs)
        weights == strict || (D = duplicates!(F1, xs, p_eff; weights))
    end
    conflicts = _conflict_groups(ok, D.cluster)
    paired = sort!(unique!([ok[k] for k in [first.(D.unsure); last.(D.unsure)]]))
    # the detector has no radius for an unconverged endpoint: fall back to the tolerance
    # for its neighbours
    loose = [ok[k] for k in D.unconverged]
    if !isempty(loose)
        w_loose = _median_scale(xs)
        for c in clusters([r.x for r in records], ok; rtol, σ = w_loose)
            any(in(loose), c) && union!(paired, c)
        end
        sort!(paired)
    end
    unsure = sort!(union(paired, loose))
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
