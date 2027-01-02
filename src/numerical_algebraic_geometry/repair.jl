export retrack, resolve_singular, refine_partition, retry_stage,
    compare_decompositions, DecompositionComparison

function _latest_partition_map(D::NumericalIrreducibleDecomposition)
    parts = [r for r in D.reports if r.stage === :partition]
    by_ws = Dict{Int, NamedTuple}()
    if length(parts) >= length(D.sets)
        for (i, r) in enumerate(last(parts, length(D.sets)))
            by_ws[i] = r.result
        end
    else
        for (i, r) in enumerate(parts)
            if haskey(r, :witness_set)
                by_ws[r.witness_set] = r.result
            elseif i <= length(D.sets) && r.dimension == dim(D.sets[i])
                by_ws[i] = r.result
            end
        end
    end
    return by_ws
end

function _rebuild_components_for_set(W::WitnessSet, info::NamedTuple)
    projected = !isnothing(W.square)
    square = projected ? W.square.system : nothing
    union_members = hasproperty(info, :trace_unions) && !isempty(info.trace_unions) ?
        Set{Int}(j for u in info.trace_unions for j in u.indices) : Set{Int}()
    out = WitnessSet[]
    for (i, group) in enumerate(info.components)
        status = hasproperty(info, :trace_statuses) ? info.trace_statuses[i] :
            !info.verified[i] ? :inconclusive :
            any(j -> j in union_members, group) ? :trace_union : :heuristic_complete
        coverage = dim(W) == 0 && !projected ? :degree_bound :
            W.coverage === :partial ? :partial : :numerical
        push!(
            out, _witness_subset(
                W.system, W.support, W.slice, W.points,
                _witness_certificates(W), group, coverage, status; square, records = W.records
            )
        )
    end
    return out
end

"""
    retrack(D, stage_id, path_ids = nothing; options...)

Tracks the paths `path_ids` in the stage `D.reports[stage_id]` again. If no `path_ids` are given, all failed and suspicious paths of this stage are used.
The decomposition `D` is not changed. Returns a [`DecompositionUpdate`](@ref) with the fields `decomposition`, `stage_id`, `retracked`, `recovered`, `still_unresolved` and `new_points`.

Note that in the stages `:slice` and `:cascade_start` the whole system is solved again.

### Options

* `certified = true`: if `true`, certified path tracking is used. This does not apply to paths where a linear subspace is moved, so their endpoints are only numerical.
* `profile = :thorough` and `scaling = :none`: see [`solve`](@ref).
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results. See [Checkpoints](@ref).
"""
Base.@nospecializeinfer function retrack(
        D::NumericalIrreducibleDecomposition, stage_id::Int,
        @nospecialize(path_ids::Union{Nothing, AbstractVector{<:Integer}} = nothing);
        certified::Bool = true, profile::Symbol = :thorough, scaling::Symbol = :none,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        seed::Union{Nothing, Integer} = nothing
    )
    pids = isnothing(path_ids) ? nothing : Int[Int(i) for i in path_ids]
    eff_seed = isnothing(seed) ? xor(D.seed, UInt64(stage_id) * 0x9e3779b97f4a7c15) : UInt64(seed)
    _retrack_impl(
        D, stage_id, pids, certified, profile, scaling, workers, checkpoints,
        checkpoint_revision, eff_seed
    )
end

Base.@nospecializeinfer @noinline function _retrack_impl(
        D::NumericalIrreducibleDecomposition, stage_id::Int,
        @nospecialize(path_ids::Union{Nothing, Vector{Int}}), certified::Bool, profile::Symbol,
        scaling::Symbol, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        eff_seed::UInt64
    )
    1 <= stage_id <= length(D.reports) || throw(ArgumentError("invalid stage_id $stage_id"))
    r = D.reports[stage_id]
    stage = r.stage
    handles = _stage_replay_handles(stage_id, r)
    ids = isnothing(path_ids) ? Int[h.path_index for h in handles] : copy(path_ids)
    sort!(unique!(ids))
    if isempty(ids)
        return DecompositionUpdate(
            (;
                operation = :retrack, decomposition = D, stage_id,
                retracked = Int[], recovered = Int[], still_unresolved = Int[], new_points = _Point[],
            )
        )
    end
    reports = copy(D.reports)
    sets = copy(D.sets)
    comps = copy(D.components)
    recovered = Int[]
    still_unresolved = Int[]
    new_points = _Point[]

    if stage in (:u_regeneration, :regeneration, :prepare, :cascade) &&
            haskey(r, :starts) && haskey(r, :p) && haskey(r, :q) && haskey(r, :system)
        F = r.system
        sys_interp = InterpretedSystem(F)
        subspaces = get(r, :subspaces, nothing)
        p, q = r.p, r.q
        starts_vec = r.starts
        new_retries = NamedTuple[t for t in get(r, :retries, NamedTuple[])]
        new_collisions = Set{Int}(get(r, :collisions, Int[]))
        for id in ids
            1 <= id <= length(starts_vec) || throw(ArgumentError("path_id $id out of range 1:$(length(starts_vec))"))
            x0 = starts_vec[id]
            if !isnothing(subspaces)
                # A different path can have a different endpoint. Track the same geodesic.
                rec = _retrack_leg(r, x0)
                if is_accepted(rec)
                    push!(recovered, id)
                    delete!(new_collisions, id)
                    push!(new_points, copy(rec.x))
                    push!(
                        new_retries, (;
                            index = id, reason = :surgical_retrack,
                            result = (; certified = false, return_code = :retracked),
                        )
                    )
                else
                    push!(still_unresolved, id)
                end
            elseif certified
                res = only(certify_paths(F, [x0], p, q; workers = 1))
                push!(new_retries, (; index = id, reason = :surgical_retrack, result = res))
                if res.certified
                    push!(recovered, id)
                    delete!(new_collisions, id)
                    push!(new_points, copy(res.end_box.center))
                else
                    push!(still_unresolved, id)
                end
            else
                H = ParameterHomotopy(sys_interp, p, q)
                R = solve(
                    H, [x0]; workers = 1, profile, scaling, targets = :all,
                    tearing = :none, normalize = Inf, certify = :full, verify = :all
                )
                rec = only(R.records)
                if is_success(rec) && rec.reverse ∉ (:mismatch, :failed) &&
                        !isempty(certificates(R.certification)) &&
                        is_certified(only(certificates(R.certification)))
                    pt = copy(only(certificates(R.certification)).solution)
                    push!(recovered, id)
                    delete!(new_collisions, id)
                    push!(new_points, pt)
                    # Record a compatible retry entry for downstream accounting.
                    c = only(certificates(R.certification))
                    push!(
                        new_retries, (;
                            index = id, reason = :surgical_retrack,
                            result = (; certified = true, return_code = :certified, end_box = c.enclosure),
                        )
                    )
                else
                    push!(still_unresolved, id)
                end
            end
        end
        col_vec = sort!(collect(new_collisions))
        n_amb = nvariables(D.system)
        # If newly recovered points match an existing witness set at `r.dimension`, merge them safely.
        if !isempty(new_points) && stage in (:u_regeneration, :regeneration, :cascade)
            amb_pts = _Point[pt[1:min(n_amb, length(pt))] for pt in new_points]
            for (ws_i, W) in enumerate(sets)
                dim(W) == r.dimension || continue
                V = _recovered_witness(W, [W.points; amb_pts]; workers)
                !isnothing(V) && (sets[ws_i] = V)
            end
        end
        old_acc = path_accounting(merge(r, (; retries = new_retries, collisions = col_vec)))
        new_cov = !isnothing(old_acc) && old_acc.status === :clean ? :numerical : :partial
        reports[stage_id] = merge(
            r, (;
                retries = new_retries, collisions = col_vec,
                coverage = new_cov,
            )
        )
    elseif stage === :slice && haskey(r, :slice) && haskey(r, :statuses)
        support = reduced_support(D.system)
        L = r.slice
        W_idx = findfirst(W -> W.slice.A == L.A && W.slice.b == L.b && dim(W) == r.dimension, sets)
        V, r2 = _direct_slice(
            D.system, support, L, Random.Xoshiro(eff_seed);
            start_system = :total_degree, seed = eff_seed, workers, checkpoints,
            checkpoint_revision, max_paths = typemax(Int), batch_size = 64,
            profile, scaling, endgame = EndgameOptions(:all, :thorough; method = :cauchy),
            certify_overdetermined = !isnothing(W_idx) && isnothing(sets[W_idx].square)
        )
        if !isnothing(W_idx)
            old_W = sets[W_idx]
            V_ext = _recovered_witness(old_W, [old_W.points; V.points]; workers)
            if !isnothing(V_ext)
                append!(new_points, V_ext.points[(degree(old_W) + 1):end])
                sets[W_idx] = V_ext
            end
        elseif !isempty(V.points)
            append!(new_points, V.points)
            push!(sets, V)
        end
        old_unres = count(!_resolved_path, r.statuses)
        new_unres = count(!_resolved_path, r2.statuses)
        if new_unres < old_unres && (isnothing(W_idx) || _retains_witnesses(sets[W_idx], V; workers))
            reports[stage_id] = merge(
                r2, (;
                    surgical_retrack = (;
                        previous = r, seed = eff_seed,
                        profile, scaling, path_ids = ids,
                    ),
                )
            )
            recovered = copy(ids)
        else
            reports[stage_id] = merge(
                r, (;
                    surgical_retrack = (;
                        attempt = r2, seed = eff_seed,
                        profile, scaling, path_ids = ids, accepted = false,
                    ),
                )
            )
            still_unresolved = copy(ids)
        end
    elseif stage === :cascade_start && haskey(r, :system)
        R2 = solve(
            r.system; projective = false, start_system = :total_degree, targets = :all, certify = :full,
            profile, scaling, workers, seed = eff_seed, tearing = :none, checkpoints,
            checkpoint_revision
        )
        acc1 = path_accounting(r)
        acc2 = path_accounting(merge(r, (; result = R2)))
        if !isnothing(acc1) && !isnothing(acc2) &&
                (acc2.failed + acc2.suspicious) < (acc1.failed + acc1.suspicious)
            reports[stage_id] = merge(
                r, (;
                    result = R2,
                    coverage = acc2.status === :clean ? :numerical : :partial,
                    surgical_retrack = (; previous = r.result, seed = eff_seed, accepted = true),
                )
            )
            recovered = copy(ids)
        else
            still_unresolved = copy(ids)
        end
    else
        throw(ArgumentError("stage [$stage_id] (:$stage) does not support surgical retracking"))
    end

    D_new = NumericalIrreducibleDecomposition(D.system, sets, comps, reports, D.seed)
    DecompositionUpdate(
        (;
            operation = :retrack, decomposition = D_new, stage_id,
            retracked = ids, recovered, still_unresolved, new_points,
        )
    )
end

Base.@nospecializeinfer function _resolve_slice_enhanced(
        sys::System, support::System,
        @nospecialize(W::Union{Nothing, WitnessSet}), @nospecialize(report),
        higher::Vector{WitnessSet}; seed::Integer, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, max_forward_degree::Int = 64, use_lvz::Bool = true,
        dd_ldt::Bool = true
    )
    _resolve_slice_enhanced_impl(
        sys, support, W, report, higher, UInt64(seed), workers,
        checkpoints, checkpoint_revision, max_forward_degree, use_lvz, dd_ldt
    )
end

Base.@nospecializeinfer @noinline function _resolve_slice_enhanced_impl(
        sys::System,
        support::System, @nospecialize(W::Union{Nothing, WitnessSet}), @nospecialize(report),
        higher::Vector{WitnessSet}, seed::UInt64, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, max_forward_degree::Int, use_lvz::Bool, dd_ldt::Bool
    )
    L = report.slice
    full = HCCore.sliced_system(support, L)
    statuses = copy(report.statuses)
    decisions = NamedTuple[d for d in get(report, :decisions, NamedTuple[])]
    lvz_deflations = NamedTuple[]
    recovered_sets = WitnessSet[]
    existing_boxes = isnothing(W) ? SolutionCertificate[] : copy(certificates(_witness_certificates(W)))
    n_higher_resolved = 0
    n_deflated = 0

    for c in report.result.clusters
        all(i -> statuses[i] === :singular, c.members) || continue
        _on_system(full, c.point) || continue
        # 1. Early-cutout LDT check: if proved non-isolated (`isolated === false`), go straight to higher-dim membership!
        lm = c.consistent && c.isolated !== false ?
            _local_multiplicity_info(full, c.point, c.multiplicity; precision = dd_ldt ? :dd : :f64) :
            (; multiplicity = nothing, isolated = c.isolated)
        mult = lm.multiplicity
        if lm.isolated === false || isnothing(mult) || mult != c.multiplicity || mult != length(c.members)
            hit = _higher_witness(
                higher, c.point, report.dimension, c.dim;
                seed, workers, checkpoints, checkpoint_revision, max_forward_degree
            )
            if !isnothing(hit)
                j, action = hit
                statuses[c.members] .= :higher_dimensional
                push!(decisions, (; indices = c.members, action, higher = j))
                n_higher_resolved += length(c.members)
                continue
            elseif lm.isolated === false && !isempty(higher)
                # Proved non-isolated by early-cutout LDT even when forward membership missed
                push!(
                    decisions, (;
                        indices = c.members, action = :ldt_non_isolated,
                        multiplicity_bound = c.multiplicity,
                    )
                )
            end
            continue
        end
        # 2. Try ambient regularization (coordinate / minor / product stratum).
        rec = _recover_cluster(sys, support, L, full, c)
        if !isnothing(rec)
            if all(other -> disjoint(rec.cert.enclosure, other.enclosure), existing_boxes)
                push!(existing_boxes, rec.cert)
                W_new = _checked_set(sys, rec.tracking, L, [rec.point]; coverage = :numerical, workers)
                push!(recovered_sets, W_new)
                statuses[c.members] .= :deflated
                push!(
                    decisions, (;
                        indices = c.members, action = rec.action,
                        multiplicity = rec.mult, witness_set = length(higher) + length(recovered_sets), point = 1,
                    )
                )
                n_deflated += length(c.members)
                continue
            end
        end
        # 3. Fallback: Bertini-style slice-constrained LVZ lifted deflation (works at any codimension!).
        if use_lvz
            lvz = try
                deflate_lvz(support, L, c.point; seed, workers)
            catch
                nothing
            end
            if !isnothing(lvz) && lvz.regular
                statuses[c.members] .= :deflated
                push!(lvz_deflations, (; indices = c.members, multiplicity = mult, lvz))
                push!(
                    decisions, (;
                        indices = c.members, action = :lvz_deflation,
                        multiplicity = mult, depth = lvz.depth, lifted_dim = lvz.lifted_dim,
                    )
                )
                n_deflated += length(c.members)
                continue
            end
        end
        # 4. Still unresolved: try higher-dim membership as last resort.
        hit = _higher_witness(
            higher, c.point, report.dimension, c.dim;
            seed, workers, checkpoints, checkpoint_revision, max_forward_degree
        )
        if !isnothing(hit)
            j, action = hit
            statuses[c.members] .= :higher_dimensional
            push!(decisions, (; indices = c.members, action, higher = j))
            n_higher_resolved += length(c.members)
        end
    end

    # Also check any remaining unsure regular records against higher-dim witness sets.
    for i in report.result.unsure
        statuses[i] === :unresolved || continue
        rec = report.result.records[i]
        rec.reverse in (:failed, :mismatch) && continue
        _on_system(full, rec.x; tol = 1.0e-10) || continue
        hit = _higher_witness(
            higher, rec.x, report.dimension, nothing;
            seed, workers, checkpoints, checkpoint_revision, max_forward_degree
        )
        isnothing(hit) && continue
        j, action = hit
        statuses[i] = :higher_dimensional
        push!(decisions, (; indices = [i], action, higher = j))
        n_higher_resolved += 1
    end

    coverage = all(_resolved_path, statuses) ? :numerical : :partial
    new_report = merge(
        report, (;
            statuses,
            raw_statuses = get(report, :raw_statuses, report.statuses),
            decisions, coverage,
        )
    )
    (;
        report = new_report, recovered_sets, lvz_deflations,
        higher_dimensional = n_higher_resolved, deflated = n_deflated,
        remaining_singular = count(==(:singular), statuses),
    )
end

"""
    resolve_singular(D, stage_id = nothing; options...)

Tries to explain the singular endpoints in the stage `D.reports[stage_id]`, or in all stages if no `stage_id` is given. For every singular endpoint it is tested whether it lies on a component
of higher dimension. Otherwise, the multiplicity is computed and the point is deflated, see [`local_algebra`](@ref) and [`deflate_lvz`](@ref).

The decomposition `D` is not changed. Returns a [`DecompositionUpdate`](@ref) with the fields `decomposition`, `resolved_stages`, `higher_dimensional`, `deflated`, `lvz_deflations` and `remaining_singular`.

### Options

* `max_forward_degree = 64`: the maximal degree of a higher dimensional component for the membership test.
* `use_lvz = true`: if `true`, [`deflate_lvz`](@ref) is used.
* `dd_ldt = true`: if `true`, multiplicities are computed in double-double arithmetic.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results. See [Checkpoints](@ref).
"""
Base.@nospecializeinfer function resolve_singular(
        D::NumericalIrreducibleDecomposition,
        stage_id::Union{Nothing, Int} = nothing;
        max_forward_degree::Int = 64, use_lvz::Bool = true, dd_ldt::Bool = true,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        seed::Union{Nothing, Integer} = nothing
    )
    sid = isnothing(stage_id) ? -1 : stage_id
    has_seed = !isnothing(seed)
    seed_u64 = has_seed ? UInt64(seed) : UInt64(0)
    _resolve_singular_impl(
        D, sid, max_forward_degree, use_lvz, dd_ldt, workers, checkpoints,
        checkpoint_revision, has_seed, seed_u64
    )
end

Base.@nospecializeinfer @noinline function _resolve_singular_impl(
        D::NumericalIrreducibleDecomposition,
        stage_id_raw::Int, max_forward_degree::Int, use_lvz::Bool, dd_ldt::Bool, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, has_seed::Bool, seed_u64::UInt64
    )
    stage_id = stage_id_raw < 0 ? nothing : stage_id_raw
    seed = has_seed ? seed_u64 : nothing
    target_ids = if isnothing(stage_id)
        Int[
            i for (i, r) in enumerate(D.reports) if
                (r.stage === :slice && (:singular in r.statuses || :unresolved in r.statuses)) ||
                (r.stage in (:u_regeneration, :regeneration, :cascade, :cascade_start) && haskey(r, :result))
        ]
    else
        1 <= stage_id <= length(D.reports) || throw(ArgumentError("invalid stage_id $stage_id"))
        Int[stage_id]
    end
    reports = copy(D.reports)
    sets = copy(D.sets)
    comps = copy(D.components)
    support = reduced_support(D.system)
    n_amb = nvariables(D.system)

    resolved_stages = Int[]
    total_higher = 0
    total_deflated = 0
    total_rem_sing = 0
    all_lvz = NamedTuple[]

    for sid in target_ids
        r = reports[sid]
        eff_seed = isnothing(seed) ? xor(D.seed, UInt64(sid) * 0x517cc1b727220a95) : UInt64(seed)
        if r.stage === :slice && haskey(r, :statuses) && haskey(r, :result) && r.result isa Result
            higher = WitnessSet[W for W in sets if dim(W) > r.dimension]
            W_match = findfirst(W -> W.slice.A == r.slice.A && W.slice.b == r.slice.b && dim(W) == r.dimension, sets)
            W_cur = isnothing(W_match) ? nothing : sets[W_match]
            sup_cur = isnothing(W_cur) ? support : W_cur.support
            res = _resolve_slice_enhanced(
                D.system, sup_cur, W_cur, r, higher;
                seed = eff_seed, workers, checkpoints, checkpoint_revision,
                max_forward_degree, use_lvz, dd_ldt
            )
            reports[sid] = res.report
            if !isempty(res.recovered_sets)
                append!(sets, res.recovered_sets)
            end
            if res.higher_dimensional > 0 || res.deflated > 0
                push!(resolved_stages, sid)
            end
            total_higher += res.higher_dimensional
            total_deflated += res.deflated
            total_rem_sing += res.remaining_singular
            append!(all_lvz, res.lvz_deflations)
        elseif r.stage in (:u_regeneration, :regeneration, :cascade, :cascade_start) && haskey(r, :result)
            batches = r.result isa Result ? Result[r.result] :
                r.result isa AbstractVector{Result} ? r.result : Result[]
            isempty(batches) && continue
            decisions = NamedTuple[d for d in get(r, :decisions, NamedTuple[])]
            already = Set{Int}()
            for dec in decisions
                union!(already, dec.indices)
            end
            higher = WitnessSet[W for W in sets if dim(W) > r.dimension]
            # Find slice matching r.dimension if available
            W_dim = findfirst(W -> dim(W) == r.dimension, sets)
            L_dim = isnothing(W_dim) ? nothing : sets[W_dim].slice
            offset = 0
            stage_changed = false
            for batch in batches
                for c in batch.clusters
                    g_members = Int[offset + m for m in c.members]
                    all(m -> !(m in already), g_members) || continue
                    length(c.point) >= n_amb || continue
                    x_amb = _Point(c.point[1:n_amb])
                    _on_system(support, x_amb; tol = 1.0e-8) || continue
                    hit = _higher_witness(
                        higher, x_amb, r.dimension, c.dim;
                        seed = eff_seed, workers, checkpoints, checkpoint_revision,
                        max_forward_degree
                    )
                    if !isnothing(hit)
                        j, action = hit
                        push!(decisions, (; indices = g_members, action, higher = j))
                        total_higher += length(g_members)
                        stage_changed = true
                        continue
                    end
                    if use_lvz && !isnothing(L_dim) && _on_system(HCCore.sliced_system(support, L_dim), x_amb; tol = 1.0e-8)
                        full = HCCore.sliced_system(support, L_dim)
                        mult = _local_multiplicity(
                            full, x_amb, c.multiplicity;
                            precision = dd_ldt ? :dd : :f64
                        )
                        if !isnothing(mult) && mult > 0
                            lvz = try
                                deflate_lvz(support, L_dim, x_amb; seed = eff_seed, workers)
                            catch
                                nothing
                            end
                            if !isnothing(lvz) && lvz.regular
                                push!(
                                    all_lvz, (;
                                        stage_id = sid, indices = g_members,
                                        multiplicity = mult, lvz,
                                    )
                                )
                                push!(
                                    decisions, (;
                                        indices = g_members, action = :lvz_deflation,
                                        multiplicity = mult, depth = lvz.depth, lifted_dim = lvz.lifted_dim,
                                    )
                                )
                                total_deflated += length(g_members)
                                stage_changed = true
                                continue
                            end
                        end
                    end
                    total_rem_sing += length(g_members)
                end
                offset += length(batch.records)
            end
            if stage_changed
                acc = path_accounting(merge(r, (; decisions)))
                new_cov = !isnothing(acc) && acc.status === :clean ? :numerical : get(r, :coverage, :partial)
                reports[sid] = merge(r, (; decisions, coverage = new_cov))
                push!(resolved_stages, sid)
            end
        end
    end

    D_new = NumericalIrreducibleDecomposition(D.system, sets, comps, reports, D.seed)
    DecompositionUpdate(
        (;
            operation = :resolve_singular, decomposition = D_new,
            resolved_stages, higher_dimensional = total_higher, deflated = total_deflated,
            lvz_deflations = all_lvz, remaining_singular = total_rem_sing,
        )
    )
end

"""
    refine_partition(D, ws_idx = nothing; options...)

Repeats the decomposition of the witness set with index `ws_idx` into irreducible components with additional monodromy loops. If no index is given, this is done for
all witness sets whose decomposition is not yet verified. The decomposition `D` is not changed. Returns a [`DecompositionUpdate`](@ref).

### Options

* `more_loops = 30`: the number of additional monodromy loops.
* `recover_missing = true`: if `true`, missing witness points are added.
* `certify_merges = true`: if `true`, the loops that connect the points of a component are certified.
* `combinatorial_trace = true`: if `true`, unions of orbits are also tested with the trace test.
* `confirm_overdetermined = false`: if `true`, the witness points of overdetermined systems are confirmed in double-double arithmetic.
* `trace_tol = 1e-6`: the tolerance for the trace test.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results. See [Checkpoints](@ref).
"""
Base.@nospecializeinfer function refine_partition(
        D::NumericalIrreducibleDecomposition,
        ws_idx::Union{Nothing, Int} = nothing;
        more_loops::Int = 30, recover_missing::Bool = true, certify_merges::Bool = true,
        combinatorial_trace::Bool = true, confirm_overdetermined::Bool = false,
        trace_tol::Real = 1.0e-6, seed::Union{Nothing, Integer} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    wi = isnothing(ws_idx) ? -1 : ws_idx
    has_seed = !isnothing(seed)
    seed_u64 = has_seed ? UInt64(seed) : UInt64(0)
    _refine_partition_impl(
        D, wi, more_loops, recover_missing, certify_merges,
        combinatorial_trace, confirm_overdetermined, Float64(trace_tol), has_seed, seed_u64,
        workers, checkpoints, checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _refine_partition_impl(
        D::NumericalIrreducibleDecomposition,
        ws_idx_raw::Int, more_loops::Int, recover_missing::Bool, certify_merges::Bool,
        combinatorial_trace::Bool, confirm_overdetermined::Bool, trace_tol::Float64,
        has_seed::Bool, seed_u64::UInt64, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int
    )
    ws_idx = ws_idx_raw < 0 ? nothing : ws_idx_raw
    seed = has_seed ? seed_u64 : nothing
    by_ws = _latest_partition_map(D)
    targets = if isnothing(ws_idx)
        Int[
            i for (i, W) in enumerate(D.sets) if begin
                    info = get(by_ws, i, nothing)
                    isnothing(info) || !all(info.verified) ||
                    (hasproperty(info, :trace_unions) && !isempty(info.trace_unions)) ||
                    (certify_merges && hasproperty(info, :merges_certified) && !info.merges_certified) ||
                    (confirm_overdetermined && isnothing(W.certification) && !isnothing(W.square))
                end
        ]
    else
        1 <= ws_idx <= length(D.sets) || throw(ArgumentError("invalid witness set index $ws_idx"))
        Int[ws_idx]
    end
    sets = copy(D.sets)
    reports = copy(D.reports)
    refined_sets = Int[]
    upgraded_components = Int[]
    recovered_witnesses = 0
    updated_info = Dict{Int, NamedTuple}(by_ws)

    for idx in targets
        W = sets[idx]
        eff_seed = isnothing(seed) ? xor(D.seed, UInt64(idx) * 0x6a09e667f3bcc909) : UInt64(seed)
        if confirm_overdetermined && isnothing(W.certification) && !isnothing(W.square)
            od = _confirm_overdetermined_roots(W.support, W.slice, W.points; seed = eff_seed, workers)
            push!(
                reports, (;
                    stage = :overdet_confirmation, dimension = dim(W), witness_set = idx,
                    od.verdicts, od.residuals, od.steps,
                )
            )
        end
        if dim(W) == 0 || dim(W) == ambient_dim(W)
            old_info0 = get(updated_info, idx, nothing)
            groups = [[j] for j in eachindex(W.points)]
            updated_info[idx] = (;
                components = groups, trace_statuses = fill(:not_applicable, length(groups)),
                verified = trues(length(groups)), tracked_paths = 0, loops = 0,
            )
            if isnothing(old_info0) || length(old_info0.components) != length(groups)
                push!(refined_sets, idx)
                push!(upgraded_components, length(groups))
            end
            continue
        end
        old_info = get(updated_info, idx, nothing)
        old_deg = degree(W)
        discoveries = recover_missing ? _Point[] : nothing
        checked = W
        info = monodromy_decompose_impl!(
            W.support, copy.(W.points), W.slice, W.square;
            seed = eff_seed, workers, discoveries, certified_tracking = false,
            conjugation = true, checkpoints, checkpoint_revision, trace_tol,
            max_loops_no_progress = more_loops, verify_merges = certify_merges ? :certified : :reverse,
            combinatorial_trace = false
        )
        found_new = !isnothing(discoveries) && !isempty(discoveries)
        whole_err = get(info, :whole_trace_error, NaN)
        if recover_missing && !found_new && !all(info.verified) && isnan(whole_err)
            whole_err = trace_test(checked; seed = xor(eff_seed, 0xbb67ae8584caa73b), workers, polish = true)
        end
        if recover_missing && (found_new || (!all(info.verified) && isfinite(whole_err) && whole_err >= trace_tol))
            checked, info = _recover_partition_impl(
                checked, info, discoveries, eff_seed, workers,
                checkpoints, true, checkpoint_revision, trace_tol, more_loops, Float64(whole_err)
            )
        end
        if !all(info.verified)
            info = _retry_partition_impl(
                checked, info, eff_seed, false, more_loops, workers,
                checkpoints, checkpoint_revision, trace_tol
            )
        end
        # If combinatorial_trace was requested explicitly and still not all verified, run a pass with it enabled.
        if combinatorial_trace && !all(info.verified)
            info_ct = monodromy_decompose_impl!(
                checked.support, copy.(checked.points), checked.slice, checked.square;
                seed = xor(eff_seed, 0x3c6ef372fe94f82b), workers, certified_tracking = false,
                conjugation = false, checkpoints, checkpoint_revision, trace_tol,
                max_loops_no_progress = max(more_loops, 1), verify_merges = certify_merges ? :certified : :reverse,
                combinatorial_trace = true
            )
            if count(info_ct.verified) > count(info.verified)
                info = info_ct
            end
        end

        improved = isnothing(old_info) ||
            sum(length, old_info.components; init = 0) != degree(checked) ||
            degree(checked) > old_deg ||
            count(info.verified) > count(old_info.verified) ||
            (
            all(info.verified) && hasproperty(old_info, :trace_unions) && !isempty(old_info.trace_unions) &&
                (!hasproperty(info, :trace_unions) || isempty(info.trace_unions))
        ) ||
            (
            all(info.verified) && hasproperty(info, :merges_certified) && info.merges_certified &&
                (!hasproperty(old_info, :merges_certified) || !old_info.merges_certified)
        )
        if improved
            sets[idx] = checked
            updated_info[idx] = info
            push!(refined_sets, idx)
            recovered_witnesses += max(0, degree(checked) - old_deg)
            push!(upgraded_components, length(info.components))
        end
    end

    # Rebuild full components vector and append a fresh ordered block of :partition reports
    # so `_component_partitions(D_new)` and `certify_component_groups(D_new)` stay aligned.
    new_comps = WitnessSet[]
    if !isempty(refined_sets) || isempty(D.components)
        for (i, W) in enumerate(sets)
            info_i = get(updated_info, i, nothing)
            if isnothing(info_i)
                W_i, c_i, info_i = _split_witness_impl(
                    W, D.seed + UInt64(i), workers, checkpoints,
                    checkpoint_revision, true, recover_missing, false, trace_tol, more_loops,
                    isnothing(W.square), true
                )
                sets[i] = W_i
                append!(new_comps, c_i)
                push!(reports, (; stage = :partition, dimension = dim(W_i), witness_set = i, result = info_i))
            else
                append!(new_comps, _rebuild_components_for_set(W, info_i))
                push!(reports, (; stage = :partition, dimension = dim(W), witness_set = i, result = info_i))
            end
        end
    else
        append!(new_comps, D.components)
    end

    D_new = NumericalIrreducibleDecomposition(D.system, sets, new_comps, reports, D.seed)
    DecompositionUpdate(
        (;
            operation = :refine_partition, decomposition = D_new,
            refined_sets, upgraded_components, recovered_witnesses,
        )
    )
end

"""
    retry_stage(D, stage_id; options...)

Repeats the stage `D.reports[stage_id]` with new random choices. The other stages are not repeated and `D` is not changed. Returns a [`DecompositionUpdate`](@ref).

What is done depends on the stage:

* `:slice`: the system is intersected with a linear subspace and solved again. If `action = :new_slice`, a new random subspace is used. If `action = :fresh_squaring`, the subspace is the same, but the equations are combined with new random coefficients.
* `:containment` and `:split`: it is tested again in double-double arithmetic which points satisfy the equations.
* `:cascade_start`: the start system is solved again.
* `:u_regeneration`, `:regeneration`, `:cascade` and `:prepare`: the failed paths are tracked again with [`retrack`](@ref).

### Options

* `action = :auto`: only used for the stage `:slice`. By default, it is `:fresh_squaring` for overdetermined systems and `:new_slice` otherwise.
* `trace_tol = 1e-6`: the tolerance for the trace test.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results. See [Checkpoints](@ref).
"""
Base.@nospecializeinfer function retry_stage(
        D::NumericalIrreducibleDecomposition, stage_id::Int;
        action::Symbol = :auto, seed::Union{Nothing, Integer} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        trace_tol::Real = 1.0e-6
    )
    eff_seed = isnothing(seed) ? xor(D.seed, UInt64(stage_id) * 0xa54ff53a5f1d36f1) : UInt64(seed)
    _retry_stage_impl(
        D, stage_id, action, eff_seed, workers, checkpoints, checkpoint_revision,
        Float64(trace_tol)
    )
end

Base.@nospecializeinfer @noinline function _retry_stage_impl(
        D::NumericalIrreducibleDecomposition,
        stage_id::Int, action::Symbol, eff_seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, trace_tol::Float64
    )
    1 <= stage_id <= length(D.reports) || throw(ArgumentError("invalid stage_id $stage_id"))
    r = D.reports[stage_id]
    stage = r.stage
    reports = copy(D.reports)
    sets = copy(D.sets)
    comps = copy(D.components)
    support = reduced_support(D.system)
    improved = false
    eff_action = action

    if stage === :slice && haskey(r, :slice)
        overdet = length(support) > dim(r.slice)
        eff_action = action === :auto ? (overdet ? :fresh_squaring : :new_slice) : action
        L_try = eff_action === :new_slice ?
            rand_subspace(ambient_dim(r.slice); dim = dim(r.slice), rng = Random.Xoshiro(eff_seed)) :
            r.slice
        W_idx = findfirst(W -> W.slice.A == r.slice.A && W.slice.b == r.slice.b && dim(W) == r.dimension, sets)
        V, r2 = _direct_slice(
            D.system, support, L_try, Random.Xoshiro(eff_seed);
            start_system = :total_degree, seed = eff_seed, workers, checkpoints,
            checkpoint_revision, max_paths = typemax(Int), batch_size = 64,
            profile = :thorough, scaling = :none,
            endgame = EndgameOptions(:all, :thorough; method = :cauchy),
            certify_overdetermined = !isnothing(W_idx) && isnothing(sets[W_idx].square)
        )
        higher = WitnessSet[W for W in sets if dim(W) > r.dimension]
        if !isempty(r2.result.clusters) || (!isempty(higher) && !isempty(r2.result.unsure))
            res_sing = _resolve_slice_enhanced(
                D.system, support, V, r2, higher;
                seed = eff_seed, workers, checkpoints, checkpoint_revision
            )
            r2 = res_sing.report
        end
        old_unres = count(!_resolved_path, r.statuses)
        new_unres = count(!_resolved_path, r2.statuses)
        retained = eff_action === :new_slice ?
            (isnothing(W_idx) || degree(V) >= degree(sets[W_idx])) :
            (isnothing(W_idx) || _retains_witnesses(sets[W_idx], V; workers))
        if retained && (new_unres < old_unres || (!isnothing(W_idx) && degree(V) > degree(sets[W_idx])))
            improved = true
            reports[stage_id] = merge(r2, (; stage_retry = (; action = eff_action, seed = eff_seed, previous = r)))
            if !isnothing(W_idx)
                sets[W_idx] = V
            elseif !isempty(V.points)
                push!(sets, V)
            end
        end
    elseif stage === :containment && haskey(r, :equation)
        eff_action = :recheck_containment
        W_idx = findfirst(W -> dim(W) == r.dimension, sets)
        sup_ref = haskey(r, :support) ? r.support : (!isnothing(W_idx) ? sets[W_idx].support : nothing)
        L_ref = haskey(r, :slice) ? r.slice : (!isnothing(W_idx) ? sets[W_idx].slice : nothing)
        pts = _Point[r.keep; r.cut]
        if !isnothing(sup_ref) && !isnothing(L_ref) && !isempty(pts)
            cls = _classify_on_equations(
                sup_ref, L_ref, r.equation, pts;
                dd_on_tol = 1.0e-28, dd_off_tol = 1.0e-2, resample = true,
                rng = Random.Xoshiro(eff_seed), workers
            )
            tr = _parallel_trace_cache(sup_ref, pts, L_ref; seed = eff_seed, workers)
            torn = false
            trace_info = nothing
            if !isnothing(tr)
                err_all = partition_trace_error(tr, collect(eachindex(pts)))
                err_keep = isempty(cls.on) ? 0.0 : partition_trace_error(tr, cls.on)
                err_cut = isempty(cls.off) ? 0.0 : partition_trace_error(tr, cls.off)
                torn = isfinite(err_all) && err_all < trace_tol &&
                    (
                    (isfinite(err_keep) && err_keep >= trace_tol) ||
                        (isfinite(err_cut) && err_cut >= trace_tol)
                )
                trace_info = (; err_all, err_keep, err_cut, repaired = !torn)
            end
            improved = (!torn && get(r, :torn, false)) ||
                (length(cls.grey_zone) < length(get(r, :grey_zone, Int[])))
            reports[stage_id] = merge(
                r, (;
                    keep = pts[cls.on], cut = pts[cls.off],
                    verdicts = cls.verdicts, grey_zone = cls.grey_zone, trace = trace_info, torn,
                )
            )
        end
    elseif stage === :split && haskey(r, :hits) && haskey(r, :remaining)
        eff_action = :recheck_containment
        pts = _Point[r.hits; r.remaining]
        merge_r = findlast(rep -> rep.stage === :merge && rep.dimension == r.dimension && haskey(rep, :slice), reports)
        W_idx = findfirst(W -> dim(W) == r.dimension, sets)
        L_ref = !isnothing(W_idx) ? sets[W_idx].slice :
            (!isnothing(merge_r) ? reports[merge_r].slice : nothing)
        if !isnothing(L_ref) && !isempty(pts)
            spec = Certification.row_scale_spec(support, L_ref)
            ref = _refine_dd_system(spec, pts; workers)
            u_dd = Vector{ComplexDF64}(undef, size(spec.sys, 1))
            hits_new = _Point[]
            rem_new = _Point[]
            verdicts_new = Symbol[]
            grey_new = Int[]
            for (k, x) in enumerate(pts)
                x_dd = ref.points[k]
                scale = max(1.0, LinearAlgebra.norm(x, Inf))
                same_pt = ref.converged[k] &&
                    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) &&
                    LinearAlgebra.norm(ComplexF64.(x_dd) - x, Inf) <= 1.0e-10 * scale
                res_dd = Certification.dd_scaled_residual(spec, same_pt ? x_dd : ComplexDF64.(x), u_dd)
                if res_dd <= 1.0e-20
                    push!(hits_new, x)
                    push!(verdicts_new, :on_dd)
                elseif res_dd >= 1.0e-6
                    push!(rem_new, x)
                    push!(verdicts_new, :off_dd)
                else
                    push!(grey_new, k)
                    push!(res_dd < 1.0e-12 ? hits_new : rem_new, x)
                    push!(verdicts_new, :grey_zone)
                end
            end
            improved = length(grey_new) < length(get(r, :grey_zone, Int[]))
            reports[stage_id] = merge(
                r, (;
                    hits = hits_new, remaining = rem_new,
                    verdicts = verdicts_new, grey_zone = grey_new,
                )
            )
        end
    elseif stage === :cascade_start
        eff_action = :unscaled_solve
        rt = retrack(
            D, stage_id; certified = false, profile = :thorough, scaling = :none,
            workers, checkpoints, checkpoint_revision, seed = eff_seed
        )
        return DecompositionUpdate(
            (;
                operation = :retry_stage,
                decomposition = rt.decomposition, stage_id, action = eff_action,
                improved = !isempty(rt.recovered),
            )
        )
    elseif stage in (:u_regeneration, :regeneration, :prepare, :cascade)
        eff_action = :certify_failed_paths
        rt = retrack(D, stage_id; certified = true, workers, checkpoints, checkpoint_revision, seed = eff_seed)
        return DecompositionUpdate(
            (;
                operation = :retry_stage,
                decomposition = rt.decomposition, stage_id, action = eff_action,
                improved = !isempty(rt.recovered),
            )
        )
    else
        throw(ArgumentError("stage [$stage_id] (:$stage) does not support retry_stage"))
    end

    D_new = NumericalIrreducibleDecomposition(D.system, sets, comps, reports, D.seed)
    DecompositionUpdate(
        (;
            operation = :retry_stage, decomposition = D_new, stage_id,
            action = eff_action, improved,
        )
    )
end

"""
    DecompositionComparison

The result of [`compare_decompositions`](@ref). The field `agree` is `true` if both decompositions have the same components. Otherwise, the differences are stored in `only_in_first`, `only_in_second`,
`splits_or_merges` and `inconclusive`. Equal components are stored in `matches`.
"""
struct DecompositionComparison
    agree::Bool
    degrees_1::Dict{Int, Vector{Int}}
    degrees_2::Dict{Int, Vector{Int}}
    matches::Vector{NamedTuple}
    only_in_first::Vector{Tuple{Int, Int}}
    only_in_second::Vector{Tuple{Int, Int}}
    splits_or_merges::Vector{NamedTuple}
    inconclusive::Vector{NamedTuple}
end

function Base.show(io::IO, c::DecompositionComparison)
    return print(
        io, "DecompositionComparison(agree=", c.agree,
        ", matches=", count(m -> m.relation === :exact_match, c.matches),
        ", only_1=", length(c.only_in_first),
        ", only_2=", length(c.only_in_second),
        ", splits_or_merges=", length(c.splits_or_merges),
        ", inconclusive=", length(c.inconclusive), ")"
    )
end

function _component_contained_in(
        W_src::WitnessSet, W_dst::WitnessSet;
        seed::Integer = 0, tol::Real = 1.0e-8, workers::Int = 1, assume_complete::Bool = true
    )
    dim(W_src) == dim(W_dst) || return :nonmember
    isempty(W_src.points) && return :inconclusive
    if dim(W_src) == 0
        # 0-dim: compare coordinates directly (each component is 1 isolated point)
        p = only(W_src.points)
        s = max(1.0, LinearAlgebra.norm(p, Inf))
        return any(q -> LinearAlgebra.norm(p - q, Inf) <= tol * s, W_dst.points) ? :member : :nonmember
    end
    # Positive-dim: test witness points of W_src for membership in W_dst across slices.
    verdicts = _membership_statuses(W_dst, W_src.points; seed, tol, workers, assume_complete)
    all(==(:member), verdicts) && return :member
    all(==(:nonmember), verdicts) && return :nonmember
    (:member in verdicts && :nonmember in verdicts) && return :partial_overlap
    return :inconclusive
end

"""
    compare_decompositions(D1, D2; options...)

Checks whether two numerical irreducible decompositions have the same components. Returns a [`DecompositionComparison`](@ref).

For every pair of components of the same dimension it is tested whether the witness points of one component are contained in the other. Therefore, `D1` and `D2` can be computed with different linear subspaces or different methods.
Components that are contained in only one decomposition, or that are split in one of them, are listed separately.

### Options

* `tol = 1e-8`: the tolerance for the [`membership`](@ref) tests.
* `assume_complete = true`: if `true`, it is not checked whether witness points are missing in a component.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
function compare_decompositions(
        D1::NumericalIrreducibleDecomposition, D2::NumericalIrreducibleDecomposition;
        seed::Integer = 0, tol::Real = 1.0e-8,
        threading::Bool = true, workers::Int = default_workers(threading), assume_complete::Bool = true
    )
    degs1 = Dict{Int, Vector{Int}}()
    degs2 = Dict{Int, Vector{Int}}()
    c1_by_dim = Dict{Int, Vector{Tuple{Int, WitnessSet}}}()
    c2_by_dim = Dict{Int, Vector{Tuple{Int, WitnessSet}}}()
    for (i, W) in enumerate(components(D1))
        d = dim(W)
        push!(get!(c1_by_dim, d, Tuple{Int, WitnessSet}[]), (i, W))
        push!(get!(degs1, d, Int[]), degree(W))
    end
    for (j, W) in enumerate(components(D2))
        d = dim(W)
        push!(get!(c2_by_dim, d, Tuple{Int, WitnessSet}[]), (j, W))
        push!(get!(degs2, d, Int[]), degree(W))
    end
    for v in values(degs1)
        sort!(v; rev = true)
    end
    for v in values(degs2)
        sort!(v; rev = true)
    end

    all_dims = sort!(collect(union(keys(c1_by_dim), keys(c2_by_dim))); rev = true)
    matches = NamedTuple[]
    only_1 = Tuple{Int, Int}[]
    only_2 = Tuple{Int, Int}[]
    splits_or_merges = NamedTuple[]
    inconclusive = NamedTuple[]

    for d in all_dims
        list1 = get(c1_by_dim, d, Tuple{Int, WitnessSet}[])
        list2 = get(c2_by_dim, d, Tuple{Int, WitnessSet}[])
        n1, n2 = length(list1), length(list2)
        fwd = Matrix{Symbol}(undef, n1, n2)
        bwd = Matrix{Symbol}(undef, n2, n1)
        for a in 1:n1, b in 1:n2
            fwd[a, b] = _component_contained_in(
                list1[a][2], list2[b][2];
                seed = UInt64(seed) + UInt64(a * 131 + b), tol, workers, assume_complete
            )
            bwd[b, a] = _component_contained_in(
                list2[b][2], list1[a][2];
                seed = UInt64(seed) + UInt64(b * 257 + a + 17), tol, workers, assume_complete
            )
        end
        matched2 = falses(n2)
        recorded_merged2 = Set{Int}()
        for a in 1:n1
            idx1, W1 = list1[a]
            hits_fwd = [b for b in 1:n2 if fwd[a, b] === :member]
            hits_partial = [b for b in 1:n2 if fwd[a, b] === :partial_overlap || bwd[b, a] === :partial_overlap]
            hits_inc = [b for b in 1:n2 if fwd[a, b] === :inconclusive || bwd[b, a] === :inconclusive]
            if length(hits_fwd) == 1
                b = only(hits_fwd)
                idx2, W2 = list2[b]
                rev_hits = [a2 for a2 in 1:n1 if fwd[a2, b] === :member]
                if length(rev_hits) == 1 && bwd[b, a] === :member && degree(W1) == degree(W2)
                    matched2[b] = true
                    push!(
                        matches, (;
                            dimension = d, first_index = idx1, second_index = idx2,
                            degree_1 = degree(W1), degree_2 = degree(W2), relation = :exact_match,
                        )
                    )
                else
                    matched2[b] = true
                    if !(b in recorded_merged2)
                        push!(recorded_merged2, b)
                        rec = (;
                            dimension = d, first_indices = [list1[a2][1] for a2 in rev_hits],
                            second_index = idx2, degree_1 = degree(W1), degree_2 = degree(W2),
                            relation = length(rev_hits) > 1 ? :merged_in_second : :degree_mismatch,
                        )
                        push!(splits_or_merges, rec)
                        push!(matches, rec)
                    end
                end
            elseif !isempty(hits_partial)
                for b in hits_partial
                    matched2[b] = true
                end
                rec = (;
                    dimension = d, first_index = idx1,
                    second_indices = [list2[b][1] for b in hits_partial],
                    relation = :split_in_second,
                )
                push!(splits_or_merges, rec)
                push!(matches, rec)
            elseif !isempty(hits_inc)
                push!(
                    inconclusive, (;
                        dimension = d, first_index = idx1,
                        candidates_second = [list2[b][1] for b in hits_inc],
                    )
                )
            else
                push!(only_1, (d, idx1))
            end
        end
        for b in 1:n2
            matched2[b] && continue
            idx2, _ = list2[b]
            any_bwd = any(a -> bwd[b, a] in (:member, :partial_overlap), 1:n1)
            any_inc = any(a -> bwd[b, a] === :inconclusive, 1:n1)
            if any_bwd
                # Already recorded as split/merge from first's perspective
                continue
            elseif any_inc
                push!(inconclusive, (; dimension = d, second_index = idx2))
            else
                push!(only_2, (d, idx2))
            end
        end
    end

    agree = isempty(only_1) && isempty(only_2) && isempty(splits_or_merges) &&
        isempty(inconclusive) && degs1 == degs2
    return DecompositionComparison(
        agree, degs1, degs2, matches, only_1, only_2,
        splits_or_merges, inconclusive
    )
end

"""
    DecompositionUpdate

The result of [`retrack`](@ref), [`resolve_singular`](@ref), [`refine_partition`](@ref),
[`retry_stage`](@ref) and `cross_check(D)`. The field `decomposition` contains the new
[`NumericalIrreducibleDecomposition`](@ref) and `operation` is the name of the function. The other fields
depend on the operation.
"""
@named_result DecompositionUpdate
export DecompositionUpdate

Base.show(io::IO, U::DecompositionUpdate) = print(
    io, "DecompositionUpdate(:", U.operation,
    ", ", _update_summary(U), ")"
)

_update_value(v::AbstractVector) = isempty(v) ? "none" :
    eltype(v) <: Integer ? Printing.short_list(v) : string(length(v))
_update_value(v::Bool) = v ? "yes" : "no"
_update_value(v::Symbol) = string(v)
_update_value(v) = string(v)

function _update_summary(U::DecompositionUpdate)
    op = U.operation
    op === :retrack && return "$(length(U.recovered)) of $(length(U.retracked)) paths recovered"
    op === :resolve_singular && return "$(U.remaining_singular) singular endpoints remain"
    op === :refine_partition && return "$(length(U.refined_sets)) witness sets refined"
    op === :retry_stage && return U.improved ? "improved" : "no improvement"
    op === :cross_check && return U.passed ? "passed" : "failed"
    return ""
end

function _update_label(k::Symbol)::String
    k === :stage_id && return "stage"
    k === :retracked && return "retracked paths"
    k === :recovered && return "recovered paths"
    k === :still_unresolved && return "still unresolved paths"
    k === :new_points && return "new witness points"
    k === :resolved_stages && return "resolved stages"
    k === :higher_dimensional && return "endpoints on larger components"
    k === :deflated && return "deflated endpoints"
    k === :lvz_deflations && return "LVZ deflations"
    k === :remaining_singular && return "remaining singular endpoints"
    k === :refined_sets && return "refined witness sets"
    k === :upgraded_components && return "upgraded components"
    k === :recovered_witnesses && return "recovered witnesses"
    k === :action && return "action"
    k === :improved && return "improved"
    k === :passed && return "passed"
    k === :results && return "checks"
    k === :extra_paths && return "extra paths"
    return string(k)
end

function Base.show(io::IO, ::MIME"text/plain", U::DecompositionUpdate)
    return Printing.block(io) do io
        println(io, "DecompositionUpdate (", U.operation, "):")
        for k in keys(U)
            k in (:operation, :decomposition) && continue
            v = getproperty(U, k)
            label = _update_label(k)
            if k === :results
                println(io, " • checks → ", count(r -> r.passed, v), " of ", length(v), " passed")
                for r in v
                    println(io, "     ", sprint(show, r))
                end
            else
                println(io, " • ", label, " → ", _update_value(v))
            end
        end
        print(io, " • decomposition → ", sprint(show, U.decomposition))
    end
end
