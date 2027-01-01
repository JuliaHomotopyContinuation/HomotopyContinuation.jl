# the record's verdict from an endgame result
function set_verdict!(rec::PathResult, res::EndgameResult)
    rec.endgame, rec.kind, rec.winding, rec.x, rec.x_ext =
        res, res.kind, res.winding, res.x, res.x_ext
    rec.residual = NaN
    rec.cond = NaN
    return rec.status = res.kind === :regular ? :success :
        res.kind === :failed ? :endgame_failed : res.kind
end

# Build `Endgame` workers: construct worker 1 serially to warm shared caches/scale,
# then allocate remaining task-private `Endgame` workers in parallel.
Base.@nospecializeinfer @noinline function _make_endgame_workers(
        @nospecialize(Hs), @nospecialize(starts);
        @nospecialize(options), endgame, certify_level, scale, chart_templates
    )
    nw = length(Hs)
    E1 = Endgame(Hs[1], starts; options, endgame, certify_level, scale, chart_templates)
    Es = Vector{typeof(E1)}(undef, nw)
    Es[1] = E1
    if nw > 1
        s_eg = E1.tracker.s
        with_single_blas_thread() do
            @sync for k in 2:nw
                Threads.@spawn :default begin
                    Es[k] = Endgame(
                        Hs[k], starts; options, endgame, certify_level,
                        scale = s_eg, chart_templates
                    )
                end
            end
        end
    end
    Es
end

Base.@nospecializeinfer @noinline function _checkpoint_endgames_run!(
        @nospecialize(batches),
        @nospecialize(Hs), @nospecialize(Es), records::Vector{PathResult},
        boundary::Vector{Vector{ComplexF64}}, boundary_ext::Vector{ExtPoint},
        ok_idx::Vector{Int}, @nospecialize(options), s_eg::Vector{Float64},
        eo::EndgameOptions, certify::Symbol, r_e::Float64,
        certs::Union{Nothing, Vector{Union{Nothing, SolutionCertificate}}},
        Ws_ref::Union{Nothing, Base.RefValue{Any}},
        scratch::Base.RefValue{Union{Nothing, Vector{Any}}}
    )
    _checkpoint_endgames!(batches, Hs[1], records, certs, ok_idx, options, s_eg, eo, certify) do ids
        _initial_endgames!(records, Hs, Es, boundary, boundary_ext, ids, r_e, eo, certs, Ws_ref, scratch)
    end
end

# Steps 3–4 of the endgame part of `solve`: the endgame of every path that reached the
# boundary, then the checks of the set (doubtful singular clusters, clusters that are not
# complete cycles, regular endpoints that coincide). Returns the singular clusters and the
# conflicts, unsure and paired records of the regular endpoints.
Base.@nospecializeinfer function endgame_stage!(
        records::Vector{PathResult}, @nospecialize(Hs), @nospecialize(starts),
        @nospecialize(options::TrackerOptions), @nospecialize(retrack), eo::EndgameOptions, r_e::Float64,
        rtol::Float64, certify::Symbol = :none,
        certs::Union{Nothing, Vector{Union{Nothing, SolutionCertificate}}} = nothing;
        scale::Union{Nothing, Vector{Float64}} = nothing,
        Ws_ref::Union{Nothing, Base.RefValue{Any}} = nothing,
        deflation::DeflationOptions = DeflationOptions(),
        @nospecialize(Es_pool = nothing),
        chart_templates_pool::Union{Nothing, ChartTemplateDict} = nothing,
        @nospecialize(dup_caches = nothing), @nospecialize(batches = nothing)
    )
    _endgame_stage_impl!(
        records, Hs, starts, options, retrack, eo, r_e, rtol, certify, certs,
        scale, Ws_ref, deflation, Es_pool, chart_templates_pool, dup_caches, batches
    )
end

Base.@nospecializeinfer @noinline function _endgame_retrack_conflicts!(
        records::Vector{PathResult},
        @nospecialize(Hs), @nospecialize(starts), @nospecialize(options::TrackerOptions),
        @nospecialize(retrack), eo::EndgameOptions, r_e::Float64, rtol::Float64,
        certify::Symbol, @nospecialize(s_eg), @nospecialize(chart_templates),
        boundary::Vector{Vector{ComplexF64}}, boundary_ext::Vector{ExtPoint},
        @nospecialize(certs), deflation::DeflationOptions, @nospecialize(E), @nospecialize(dup_caches),
        sclusters::Vector{SingularCluster}, conflicts::Vector{Vector{Int}},
        unsure::Vector{Int}, paired::Vector{Int}
    )
    prev = options
    for o in retrack
        todo = sort!(union(reduce(vcat, conflicts; init = Int[]), paired))
        isempty(todo) && break
        o == prev && continue
        prev = o
        Progress.solve_stage(:endgame_retry, length(todo))
        nw = min(length(Hs), length(todo))
        Eks = _make_endgame_workers(
            view(Hs, 1:nw), starts; options = o, endgame = eo,
            certify_level = certify, scale = s_eg, chart_templates
        )
        each_path(Eks, length(todo)) do Ek, j
            i = todo[j]
            xb = boundary_ext[i] !== nothing ? boundary_ext[i] : boundary[i]
            _run_endgame_record!(
                records[i], Ek, xb, r_e, certs, nothing;
                defer_singular = false, allow_endgame_detour = false
            )
        end
        sclusters = eo.check_cycles || deflation.enabled ?
            singular_clusters!(records, eo.cluster_rtol, E.σ) : SingularCluster[]
        conflicts, unsure, paired = regular_conflicts(Hs, records, rtol, certs; dup_caches)
    end
    sclusters, conflicts, unsure, paired
end

Base.@nospecializeinfer @noinline function _endgame_stage_impl!(
        records::Vector{PathResult},
        @nospecialize(Hs), @nospecialize(starts), @nospecialize(options::TrackerOptions),
        @nospecialize(retrack), eo::EndgameOptions, r_e::Float64, rtol::Float64,
        certify::Symbol, @nospecialize(certs::Union{Nothing, Vector{Union{Nothing, SolutionCertificate}}}),
        @nospecialize(scale::Union{Nothing, Vector{Float64}}),
        @nospecialize(Ws_ref::Union{Nothing, Base.RefValue{Any}}),
        deflation::DeflationOptions, @nospecialize(Es_pool),
        @nospecialize(chart_templates_pool::Union{Nothing, ChartTemplateDict}),
        @nospecialize(dup_caches), @nospecialize(batches)
    )
    if iszero(eo.max_total_cost)
        for rec in records
            if is_nonsingular(rec)
                set_verdict!(rec, EndgameResult(:failed, rec.x, 0, Inf, NaN, r_e, 0, :budget_exhausted))
            else
                rec.kind = :failed
            end
        end
        return SingularCluster[], Vector{Int}[], Int[], Int[]
    end
    chart_templates = chart_templates_pool === nothing ? _solve_chart_templates(Hs[1]) : chart_templates_pool
    Es = if Es_pool !== nothing && length(Es_pool) ≥ length(Hs)
        nw_e = length(Hs)
        sc_e = scale === nothing ? _start_scale!(zeros(Float64, size(Hs[1])[2]), Hs[1], starts) : scale
        _, q_t = target_system_and_params(Hs[1])
        Es_v = view(Es_pool, 1:nw_e)
        if nw_e == 1
            _refresh_endgame_worker!(Es_v[1], sc_e, q_t)
        else
            with_single_blas_thread() do
                @sync for k in 1:nw_e
                    Threads.@spawn :default _refresh_endgame_worker!(Es_v[k], sc_e, q_t)
                end
            end
        end
        Es_v
    else
        _make_endgame_workers(
            Hs, starts; options, endgame = eo, certify_level = certify,
            scale, chart_templates
        )
    end
    H, E = Hs[1], Es[1]
    s_eg = E.tracker.s
    # every later stage restarts from the path's boundary point
    boundary = Vector{Vector{ComplexF64}}(undef, length(records))
    boundary_ext = Vector{ExtPoint}(nothing, length(records))
    ok_idx = Int[]
    sizehint!(ok_idx, length(records))
    for i in eachindex(records)
        rec = records[i]
        if is_nonsingular(rec)
            boundary[rec.start] = copy(rec.x)
            boundary_ext[rec.start] = rec.x_ext
            push!(ok_idx, i)
        else
            rec.kind = :failed
        end
    end
    scratch = Ref{Union{Nothing, Vector{Any}}}(nothing)
    Progress.batch(:endgame, 0, length(ok_idx))
    if isnothing(batches)
        counter = Progress.path_progress(:endgame, length(ok_idx))
        _initial_endgames!(
            records, Hs, Es, boundary, boundary_ext, ok_idx, r_e, eo, certs, Ws_ref, scratch,
            counter
        )
        counter === nothing ? Progress.batch(:endgame, length(ok_idx), length(ok_idx)) :
            Progress.finish_paths!(counter)
    else
        Base.inferencebarrier(_checkpoint_endgames_run!)(
            batches, Hs, Es, records, boundary,
            boundary_ext, ok_idx, options, s_eg, eo, certify, r_e, certs, Ws_ref, scratch
        )
    end
    sclusters = eo.check_cycles || deflation.enabled ?
        singular_clusters!(records, eo.cluster_rtol, E.σ) : SingularCluster[]
    if eo.check_cycles && !isempty(sclusters)
        eo.confirm !== :none &&
            (
            sclusters = Base.inferencebarrier(_confirm_doubtful_impl!)(
                records, sclusters, Es,
                boundary, r_e, eo.cluster_rtol, certs, boundary_ext
            )::Vector{SingularCluster}
        )
        isempty(sclusters) ||
            (
            sclusters = Base.inferencebarrier(rewind_inconsistent!)(
                records, sclusters, Es,
                boundary, r_e, eo.cluster_rtol, certs
            )::Vector{SingularCluster}
        )
    end
    # regular endpoints: distinct? Two paths at the same regular point jumped inside the
    # endgame zone (its trackers use `options`): their endgames run again from the boundary
    # points with the retrack settings, as in step 2
    conflicts, unsure, paired = regular_conflicts(Hs, records, rtol, certs; dup_caches, Ws_ref)
    if (!isempty(conflicts) || !isempty(paired)) && !isempty(retrack)
        sclusters, conflicts, unsure, paired = Base.inferencebarrier(_endgame_retrack_conflicts!)(
            records, Hs, starts, options, retrack, eo, r_e, rtol, certify, s_eg, chart_templates,
            boundary, boundary_ext, certs, deflation, E, dup_caches, sclusters, conflicts, unsure, paired
        )
    end
    if !isempty(conflicts)
        Base.inferencebarrier(keep_owners!)(
            records, conflicts, H, starts,
            isempty(retrack) ? options : last(retrack), eo, boundary, r_e, certs
        )
        sclusters = eo.check_cycles || deflation.enabled ?
            singular_clusters!(records, eo.cluster_rtol, E.σ) : SingularCluster[]
        conflicts, unsure, paired = regular_conflicts(Hs, records, rtol, certs; dup_caches, Ws_ref)
    end
    if deflation.enabled && !isempty(sclusters)
        sclusters = Base.inferencebarrier(_deflate_clusters_impl!)(
            sclusters, records, Es,
            eo.cluster_rtol, deflation
        )::Vector{SingularCluster}
    elseif !deflation.enabled
        foreach(rec -> rec.cluster = 0, records)
        empty!(sclusters)
    end
    # All attempts to settle regular owners are complete. A recovery can only
    # add a certified root disjoint from these owners.
    if certs !== nothing && eo.confirm !== :none && eo.rational_recovery_budget > 0 &&
            E.denom_state !== nothing && E.cert_cache !== nothing && r_e > 0.0
        Base.inferencebarrier(_recover_rational_endpoints!)(records, Es, boundary, boundary_ext, r_e, options, certs)
    end
    sclusters, conflicts, unsure, paired
end

# A small denominator on the way to the target does not prove a pole there.
# Check the original route in both directions. Keep the boundary attempt and
# its reverse status separate from this check of the last segment.
Base.@nospecializeinfer @noinline function _probe_rational_endpoint!(
        @nospecialize(E), @nospecialize(T),
        @nospecialize(x), r_e::Float64, @nospecialize(params)
    )
    E.steps = 0
    E.cost_units = 0
    # A native QD start would override a lower tracker precision limit.
    limit = T.options.max_precision
    if (x isa Vector{ComplexQD} && limit !== :quad_double) ||
            (x isa Vector{ComplexDF64} && limit === :float64)
        return nothing
    end
    r = seg!(E, T, x, r_e, 0.0)
    is_success(r) || return nothing
    y = r.x_ext === nothing ? r.x : r.x_ext
    _, q_probe = target_system_and_params(E.homotopy)
    c = certify_endpoint!(
        E.cert_cache, y, q_probe, 0;
        level = :full, max_precision = 512, real_system = E.real_system
    )
    is_certified(c) || return nothing
    denom_enclosure_nonzero(E.denom_state, c.enclosure, q_probe, nothing) ||
        return nothing

    # Preserve the native endpoint when available. Start the return in
    # double-double precision if the Float64 return fails near a pole.
    seed = r.x_ext === nothing ? c.solution : r.x_ext
    for attempt in 1:2
        attempt == 2 && (r.x_ext !== nothing || limit === :float64) && break
        start = attempt == 1 ? seed : ComplexDF64.(seed)
        back = seg!(E, T, start, 0.0, r_e)
        is_success(back) || continue
        z = back.x_ext === nothing ? back.x : back.x_ext
        pair = certify(
            E.certsys, AbstractVector[x, z], params; level = :full,
            max_precision = 512, cache = E.cert_cache
        )
        ncertified(pair) == 2 && isempty(pair.undecided) &&
            ndistinct_certified(pair) == 1 || return nothing
        return (r, c)
    end
    nothing
end

# A trial must have a distinct certified root. Decline both candidates if two
# trials overlap, so scheduling or the order of the starts cannot choose an owner.
Base.@nospecializeinfer @noinline function _recover_rational_endpoints!(
        records::Vector{PathResult},
        @nospecialize(Es), boundary::Vector{Vector{ComplexF64}}, boundary_ext::Vector{ExtPoint},
        r_e::Float64, @nospecialize(opts), @nospecialize(certs)
    )
    E = first(Es)
    H, eo = E.homotopy, E.options
    H_raw = unwrap_homotopy(H)
    if certs === nothing || eo.confirm === :none || eo.rational_recovery_budget == 0 ||
            E.denom_state === nothing || E.cert_cache === nothing || r_e <= 0 ||
            !(H_raw isa ParameterHomotopy{InterpretedSystem}) || size(H, 1) != size(H, 2)
        return
    end
    budget = min(eo.rational_recovery_budget, opts.max_cost_units, eo.max_total_cost)
    steps = min(500, eo.confirm_budget, opts.max_steps)
    min(budget, steps) > 0 || return
    ids = Int[
        r.start for r in records if r.kind === :at_infinity &&
            r.endgame.confirmation in (:rational_pole, :step_size_too_small)
    ]
    isempty(ids) && return
    limits = with_options(
        opts; mode = :main, β_τ = min(0.2, opts.β_τ),
        max_precision = E.confirm.options.max_precision, max_steps = steps, max_cost_units = budget
    )
    work = map(view(Es, 1:min(length(ids), length(Es)))) do Ew
        T = Tracker(Ew.homotopy; options = limits)
        copyto!(T.s, Ew.tracker.s)
        (Ew, T)
    end
    params = slice_params_ext(H, r_e)
    trials = Vector{Union{Nothing, Tuple{TrackerResult, SolutionCertificate}}}(nothing, length(ids))
    each_path(work, length(ids)) do (Ew, T), j
        i = ids[j]
        x = boundary_ext[i] === nothing ? boundary[i] : boundary_ext[i]
        trials[j] = _probe_rational_endpoint!(Ew, T, x, r_e, params)
        old = records[i].endgame
        records[i].endgame = with_fields(old; steps = old.steps + Ew.steps)
    end
    valid = findall(!isnothing, trials)
    isempty(valid) && return

    # Some regular paths only get a certificate in the final solve pass.
    # Check them now. The duplicate detector can also refine Float64 points
    # in place. If a point left its uniqueness box, check both enclosures.
    owners = SolutionCertificate[]
    uncertified_owners = Vector{ComplexF64}[]
    pending = Pair{Int, SolutionCertificate}[]
    for rec in records
        is_nonsingular(rec) || continue
        c = certs[rec.start]
        have_cert = c !== nothing && is_certified(c)
        if have_cert
            push!(owners, c)
            (rec.x_ext !== nothing || inside(CDisk.(rec.x), c.uniqueness)) && continue
        end
        x = rec.x_ext === nothing ? rec.x : rec.x_ext
        checked = certify_endpoint!(
            E.cert_cache, x, H_raw.q, 0;
            level = :full, max_precision = 512, real_system = E.real_system
        )
        if is_certified(checked)
            push!(owners, checked)
            have_cert || push!(pending, rec.start => checked)
        else
            push!(uncertified_owners, rec.x)
        end
    end
    singular = [r.x for r in records if r.kind === :singular]
    for j in valid
        i = ids[j]
        r, c = trials[j]
        all(a -> disjoint(a.enclosure, c.enclosure), owners) || continue
        all(
            x -> sigma_reldist(x, c.solution, E.σ) > eo.cluster_rtol &&
                disjoint(CDisk.(x), c.uniqueness), uncertified_owners
        ) || continue
        all(k -> k == j || disjoint(trials[k][2].enclosure, c.enclosure), valid) || continue
        all(
            x -> sigma_reldist(x, c.solution, E.σ) > eo.cluster_rtol &&
                disjoint(CDisk.(x), c.uniqueness), singular
        ) || continue
        rec = records[i]
        point = r.x_ext === nothing ? copy(c.solution) : r.x
        set_verdict!(
            rec, EndgameResult(
                :regular, point, 1, r.accuracy, NaN,
                0.0, rec.endgame.steps, :rational_recovered, r.x_ext
            )
        )
        certs[i] = c
        for (k, owner) in pending
            certs[k] = owner
        end
        empty!(pending)
    end
    nothing
end

function _run_endgame_record!(
        rec::PathResult, Ew::Endgame, xb, r_e::Float64,
        certs, counter; defer_singular::Bool = true, prefix_in = :compute,
        skip_regular_finish::Bool = false, allow_endgame_detour::Bool = true
    )
    res = endgame(Ew, xb, r_e; defer_singular, prefix_in, skip_regular_finish, allow_endgame_detour)
    rec.valuation = Ew.valuation
    set_verdict!(rec, res)
    if res.kind === :regular && Ew.coord_scale === nothing && rec.x_ext === nothing &&
            !isnan(Ew.last_residual) && !isnan(Ew.last_cond)
        rec.residual = Ew.last_residual
        rec.cond = Ew.last_cond
    end
    certs === nothing || (certs[rec.start] = res.kind === :regular ? Ew.last_cert : nothing)
    counter === nothing || Progress.advance_paths!(counter; _outcome_counts((rec,), 1:1)...)
    return res
end

Base.@nospecializeinfer function _initial_endgames!(
        records::Vector{PathResult}, @nospecialize(Hs), @nospecialize(Es),
        boundary::Vector{Vector{ComplexF64}}, boundary_ext::Vector{ExtPoint},
        ok_idx::Vector{Int}, r_e::Float64, eo::EndgameOptions,
        certs::Union{Nothing, Vector{Union{Nothing, SolutionCertificate}}},
        Ws_ref::Union{Nothing, Base.RefValue{Any}},
        scratch::Base.RefValue{Union{Nothing, Vector{Any}}},
        @nospecialize(counter = nothing)
    )
    E = Es[1]
    scalar = ok_idx
    f64_ok = Int[i for i in ok_idx if boundary_ext[records[i].start] === nothing]
    if _batch_group(first(Hs), length(f64_ok)) && r_e > 0.0 && _can_resume_finish(eo) &&
            can_batch_track(E.confirm) && all(e -> e.confirm.LU isa SolverLU, Es)
        scalar = Int[i for i in ok_idx if boundary_ext[records[i].start] !== nothing]
        if isnothing(scratch[])
            scratch[] = Vector{Any}(nothing, length(records))
        end
        deferred = scratch[]
        Ws = _get_batch_workspaces(Hs, Ws_ref, length(f64_ok))
        work = [
            (
                Es[k], Ws[k],
                EndgameFinishSink(
                    records, Es[k], certs, deferred,
                    _can_batch_regular(Es[k], Ws[k])
                ),
            )
                for k in eachindex(Es)
        ]
        chunks = _first_pass_chunks(length(f64_ok))
        each_chunk(work, chunks.count) do (Ew, W, sink), c
            paths = _first_pass_range(chunks, c)
            slice = view(f64_ok, paths)
            batch_track_chunk!(
                W, Ew.confirm, sink, boundary, slice,
                r_e, 0.0, eo.finish_budget, true, _finish_limits(Ew, false)...
            )
            _flush_endgame_sink!(sink, W)
            # Paused paths count only after the scalar endgame has finished.
            if !isnothing(counter)
                finished = [i for i in slice if isnothing(deferred[i])]
                Progress.advance_paths!(counter, length(finished); _outcome_counts(records, finished)...)
            end
        end
        # Distribute slow paths individually so one chunk cannot hold up the others.
        todo = Int[i for i in f64_ok if deferred[i] !== nothing]
        if !isempty(todo)
            each_path(view(Es, 1:min(length(Es), length(todo))), length(todo)) do Ew, j
                i = todo[j]
                rec = records[i]
                prefix = deferred[i]
                if prefix isa PausedTrackerState
                    restore_paused_tracker!(Ew.confirm, prefix, Ew.homotopy, r_e)
                    prefix = prefix.st
                end
                _run_endgame_record!(
                    rec, Ew, boundary[rec.start], r_e, certs, counter;
                    prefix_in = prefix, skip_regular_finish = prefix isa TrackerResult
                )
            end
        end
    end
    if !isempty(scalar)
        each_path(view(Es, 1:min(length(Es), length(scalar))), length(scalar)) do Ew, k
            rec = records[scalar[k]]
            xb = something(boundary_ext[rec.start], boundary[rec.start])
            _run_endgame_record!(rec, Ew, xb, r_e, certs, counter)
        end
    end
    nothing
end

# Refine isolated singular clusters via iterated LVZ deflation (`src/core/endgame/deflation.jl`),
# classify whether each cluster attained full column rank (`dim == 0` / `isolated = true` vs
# `dim ≥ 1` / `isolated = false` vs undecided `nothing`), and merge pre-deflation split clusters.
deflate_clusters!(
    sclusters::Vector{SingularCluster}, records, E::Endgame,
    cluster_rtol::Float64 = 1.0e-4; options::DeflationOptions = DeflationOptions()
) =
    _deflate_clusters_impl!(sclusters, records, [E], cluster_rtol, options)

deflate_clusters!(
    sclusters::Vector{SingularCluster}, records, @nospecialize(Es::AbstractVector),
    cluster_rtol::Float64 = 1.0e-4; options::DeflationOptions = DeflationOptions()
) =
    _deflate_clusters_impl!(sclusters, records, Es, cluster_rtol, options)

Base.@nospecializeinfer @noinline function _deflate_clusters_impl!(
        sclusters::Vector{SingularCluster},
        @nospecialize(records), @nospecialize(Es::AbstractVector),
        cluster_rtol::Float64, options::DeflationOptions
    )
    E = Es[1]
    (isempty(sclusters) || E.poly_sys === nothing) && return sclusters
    d = E.coord_scale
    base_F = d === nothing ? E.certsys : certifiable(batch_eval_target(E.homotopy))
    base_F isa ModelKit.InterpretedSystem || return sclusters
    _, q_e = target_system_and_params(E.homotopy)
    q_def = q_e === nothing ? ComplexF64[] : q_e
    out = Vector{SingularCluster}(undef, length(sclusters))
    nw = min(length(Es), length(sclusters))
    templates = DeflationTemplateDict()
    caches = [
        begin
            Ew = Es[w]
            dw = Ew.coord_scale
            Fw = dw === nothing ? Ew.certsys : certifiable(batch_eval_target(Ew.homotopy))
            _, q_w = target_system_and_params(Ew.homotopy)
            σ_w = dw === nothing ? Ew.σ : dw .* Ew.σ
            DeflationCache(
                Ew.poly_sys, Fw::ModelKit.InterpretedSystem,
                q_w === nothing ? ComplexF64[] : q_w; σ = σ_w, templates
            )
        end for w in 1:nw
    ]
    each_path(caches, length(sclusters)) do cache, k
        cl = sclusters[k]
        x₀ = d === nothing ? cl.point : d .* cl.point
        res = deflate_singular!(cache, x₀; options)
        pt_out = if res.converged
            pt = d === nothing ? res.x : res.x ./ d
            keep_pt = res.isolated === true || sigma_reldist(pt, cl.point, E.σ) ≤ max(cluster_rtol, 1.0e-2)
            keep_pt ? pt : cl.point
        else
            cl.point
        end
        out[k] = SingularCluster(
            cl.members, pt_out, cl.multiplicity,
            cl.windings, cl.consistent, res.dim, res.isolated
        )
    end
    out = _merge_singular_clusters!(records, out, min(cluster_rtol, 1.0e-10), E.σ; reindex = false)
    if options.drop_positive_dim
        kept = SingularCluster[]
        for cl in out
            if cl.dim !== nothing && cl.dim ≥ 1
                for i in cl.members
                    records[i].cluster = 0
                end
            else
                push!(kept, cl)
            end
        end
        out = kept
    end
    for (k, cl) in enumerate(out)
        for i in cl.members
            records[i].cluster = k
        end
    end
    out
end

_is_posdim_cluster(E0::Endgame, c::SingularCluster) =
    E0.poly_sys !== nothing && all(isfinite, c.point) &&
    all(k -> abs(c.point[k]) ≤ 100.0 * E0.σ[k], eachindex(E0.σ)) &&
    residual_ratio(E0, c.point) < 1.0e-6 && _probe_endgame_posdim(E0, c.point)[1]

# Singular verdicts in clusters that are not complete cycles, or of multiplicity 1 (one path
# with winding number 1: a regular zero by the count, #414), confirmed by tracking (a
# regular zero reached by plain tracking makes the path regular). Returns the new clusters.
confirm_doubtful!(
    records, sclusters, @nospecialize(Es::AbstractVector), boundary, r_e, cluster_rtol,
    @nospecialize(certs = nothing); @nospecialize(boundary_ext = nothing)
) =
    _confirm_doubtful_impl!(
    records, sclusters, Es, boundary, Float64(r_e), Float64(cluster_rtol),
    certs, boundary_ext
)

Base.@nospecializeinfer @noinline function _confirm_doubtful_impl!(
        records::Vector{PathResult},
        sclusters::Vector{SingularCluster}, @nospecialize(Es::AbstractVector),
        boundary::Vector{Vector{ComplexF64}}, r_e::Float64, cluster_rtol::Float64,
        @nospecialize(certs), @nospecialize(boundary_ext)
    )
    E0 = Es[1]
    doubtful(c) = !c.consistent || c.multiplicity == 1 ||
        (
        all(==(1), c.windings) && all(isfinite, c.point) &&
            any(k -> abs(c.point[k]) > 100.0 * E0.σ[k], eachindex(E0.σ))
    )
    todo = Tuple{Int, Bool}[]
    for c in sclusters
        doubtful(c) || continue
        # Deduplicated per-cluster positive-dim skip: probe `c.point` ONCE per doubtful cluster
        # (never per path) so positive-dim clusters skip expensive affine confirmation.
        _is_posdim_cluster(E0, c) && continue
        is_sing = c.multiplicity == 1
        for i in c.members
            push!(todo, (i, is_sing))
        end
    end
    isempty(todo) && return sclusters
    nw = min(length(Es), length(todo))
    each_path(view(Es, 1:nw), length(todo)) do Ew, j
        i, is_singleton = todo[j]
        R = records[i].endgame
        if is_singleton && R.winding > 1 && R.accuracy < 1.0e-6 &&
                all(isfinite, R.x) &&
                all(k -> abs(R.x[k]) ≤ 100.0 * Ew.σ[k], eachindex(Ew.σ)) &&
                residual_ratio(Ew, R.x) < 1.0e-8
            ok_reg, _, _, _ = check_regular(Ew, R.x)
            ok_reg || return
        end
        Ew.steps = 0
        Ew.cost_units = 0
        xb = (boundary_ext !== nothing && boundary_ext[i] !== nothing) ? boundary_ext[i] : boundary[i]
        res = confirm(Ew, xb, r_e, R)
        set_verdict!(records[i], res)
        certs === nothing || (certs[i] = res.kind === :regular ? Ew.last_cert : nothing)
    end
    singular_clusters!(records, cluster_rtol, Es[1].σ)
end

# Clusters that are still not complete cycles: a cycle merged with the sheets of nearby
# zeros down to a small radius; smaller Cauchy loops separate them (`rewind`). Returns the
# new clusters.
Base.@nospecializeinfer @noinline function rewind_inconsistent!(
        records::Vector{PathResult},
        sclusters::Vector{SingularCluster}, @nospecialize(Es::AbstractVector),
        boundary::Vector{Vector{ComplexF64}}, r_e::Float64, cluster_rtol::Float64,
        @nospecialize(certs = nothing)
    )
    # `rewind` only accepts a cycle `m > 1` dividing `c.multiplicity`, which is impossible
    # for a singleton (`c.multiplicity == 1`, e.g. paths on a non-reduced positive-dimensional
    # component with w > 1 landing at distinct points); also skip clusters already proven
    # `dim ≥ 1` (probed ONCE per cluster).
    E0 = Es[1]
    todo = Tuple{Int, Int}[]
    for c in sclusters
        (!c.consistent && c.multiplicity > 1) || continue
        _is_posdim_cluster(E0, c) && continue
        for i in c.members
            wi = records[i].winding
            (wi > 0 && count(==(wi), c.windings) % wi == 0) && continue
            push!(todo, (i, c.multiplicity))
        end
    end
    isempty(todo) && return sclusters
    nw = min(length(Es), length(todo))
    each_path(view(Es, 1:nw), length(todo)) do Ew, j
        i, mult = todo[j]
        Ew.steps = 0
        Ew.cost_units = 0
        res = rewind(Ew, boundary[i], r_e, records[i].endgame, mult)
        set_verdict!(records[i], res)
        certs === nothing || (certs[i] = nothing)
    end
    singular_clusters!(records, cluster_rtol, Es[1].σ)
end

# Regular endpoints that are still the same zero after the retracks: the confirmation's
# plain tracking of a diverging path ended on another path's zero (stress test sparse6,
# Caprasse, Bertini's deficient pole: the owner reaches it in 9–12 steps, the others in
# 350–510). Members that reach it only through confirmation get their unconfirmed verdict
# back, if a member keeps the zero without confirmation.
Base.@nospecializeinfer @noinline function keep_owners!(
        records::Vector{PathResult},
        conflicts::Vector{Vector{Int}}, @nospecialize(H), @nospecialize(starts),
        @nospecialize(options), eo::EndgameOptions, boundary::Vector{Vector{ComplexF64}},
        r_e::Float64, @nospecialize(certs = nothing)
    )
    Es = Endgame(
        H, starts; options, endgame = EndgameOptions(;
            (f => getfield(eo, f) for f in fieldnames(EndgameOptions))..., confirm = :none
        )
    )
    for c in conflicts
        res = [endgame(Es, boundary[i], r_e) for i in c]
        any(r -> r.kind === :regular, res) || continue
        for k in eachindex(c)
            if res[k].kind !== :regular
                set_verdict!(records[c[k]], res[k])
                certs === nothing || (certs[c[k]] = nothing)
            end
        end
    end
end

# Unconverged endpoints without a neighbour (`unsure` but not `paired`): certified (cheap,
# they are few); a certified one is a regular zero and leaves `unsure`. Arb only for those
# the Float64 and double-double balls cannot certify. Needs a `certifiable` system `csys`.
Base.@nospecializeinfer @noinline function certify_lone!(
        unsure::Vector{Int}, paired::Vector{Int},
        records::Vector{PathResult}, @nospecialize(csys), @nospecialize(q),
        seconds::Dict{Symbol, Float64}, @nospecialize(certs = nothing)
    )
    lone = setdiff(unsure, paired)
    (isempty(lone) || csys === nothing) && return
    t0 = time()
    C = certify(
        csys, [records[i].x_ext !== nothing ? records[i].x_ext : records[i].x for i in lone],
        q; level = LONE_CERTIFY_LEVEL, max_precision = LONE_CERTIFY_MAX_PRECISION
    )
    for k in eachindex(lone)
        if is_certified(C.certificates[k])
            certs === nothing || (certs[lone[k]] = C.certificates[k])
        end
    end
    setdiff!(unsure, [lone[k] for k in eachindex(lone) if is_certified(C.certificates[k])])
    seconds[:certify] += time() - t0
end
