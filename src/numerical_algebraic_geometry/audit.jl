export PathAccounting, PathReplayHandle, EvidenceCard, RepairAction, AuditFinding, AuditReport,
    audit, path_accounting, evidence_cards

"""
    PathAccounting

A data structure for the number of paths of each kind in one stage of a decomposition. We have
`regular_distinct + proved_excess + higher_dim + deflated + confirmed_infinity + suspicious + failed == total_starts`.

The `status` is `:clean` if there are no failed and no suspicious paths, `:needs_resolution` if there are suspicious but no failed paths,
and `:loss` if there are failed paths. See also `path_accounting`.
"""
struct PathAccounting
    total_starts::Int
    regular_distinct::Int
    proved_excess::Int
    higher_dim::Int
    deflated::Int
    confirmed_infinity::Int
    suspicious::Int
    failed::Int
    status::Symbol
end

function PathAccounting(
        total_starts::Int, regular_distinct::Int, proved_excess::Int,
        higher_dim::Int, deflated::Int, confirmed_infinity::Int, suspicious::Int, failed::Int
    )
    sum_counts = regular_distinct + proved_excess + higher_dim + deflated +
        confirmed_infinity + suspicious + failed
    sum_counts == total_starts || throw(
        ArgumentError(
            "path accounting violation: sum $sum_counts != total_starts $total_starts"
        )
    )
    status = failed > 0 ? :loss : suspicious > 0 ? :needs_resolution : :clean
    return PathAccounting(
        total_starts, regular_distinct, proved_excess, higher_dim, deflated,
        confirmed_infinity, suspicious, failed, status
    )
end

function Base.show(io::IO, a::PathAccounting)
    return print(
        io, "PathAccounting(", a.status, ": ", a.total_starts, " starts = ",
        a.regular_distinct, " reg, ", a.proved_excess, " excess, ",
        a.higher_dim, " higher, ", a.deflated, " deflated, ",
        a.confirmed_infinity, " inf, ", a.suspicious, " suspicious, ", a.failed, " failed)"
    )
end

"""
    PathReplayHandle

Contains the data of a failed or suspicious path, for instance the start point `x_start`, the last point `x_stop`, the value `t_stop` where the tracking stopped and the `reason`.
Such a path can be tracked again with `retrack`.
"""
struct PathReplayHandle
    stage_id::Int
    stage::Symbol
    dimension::Int
    leg::Union{Nothing, Int}
    path_index::Int
    x_start::Union{Nothing, _Point}
    p_start::Union{Nothing, _Point}
    p_target::Union{Nothing, _Point}
    t_stop::Float64
    x_stop::Union{Nothing, _Point}
    status::Symbol
    reason::Symbol
    endgame_confirmation::Symbol
    residual_inf::Float64
    cond_2::Float64
end

"""
    EvidenceCard

Contains the results of the tests for one irreducible component. This includes how the equations were verified (`equations`),
the largest residual in double-double arithmetic (`worst_dd_residual`), whether the witness points are certified to be distinct (`distinctness`),
how the points were shown to lie on the same component (`merges`), the `trace_status`, the `multiplicity` and the `cross_check`s that were passed (`cross_checks`).
See also `evidence_cards`.
"""
struct EvidenceCard
    component_index::Int
    witness_set_index::Int
    dimension::Int
    degree::Int
    equations::Symbol
    worst_dd_residual::Float64
    distinctness::Symbol
    merges::Symbol
    merge_loop_count::Int
    trace_status::Symbol
    trace_error::Float64
    multiplicity::Union{Nothing, Int}
    evidence_level::Symbol
    cross_checks::Vector{Symbol}
end

"""Describes how a problem found by `audit(D)` can be repaired. The field `verb` is the name of the function and `kwargs` are the arguments."""
struct RepairAction
    verb::Symbol
    description::String
    kwargs::NamedTuple
end

"""A problem found by `audit(D)`. Contains the `kind`, the `severity`, the affected stage and paths, and possible repairs in `actions`."""
struct AuditFinding
    kind::Symbol
    severity::Symbol
    stage_id::Union{Nothing, Int}
    stage::Symbol
    dimension::Union{Nothing, Int}
    witness_set_index::Union{Nothing, Int}
    path_indices::Vector{Int}
    handles::Vector{PathReplayHandle}
    details::NamedTuple
    actions::Vector{RepairAction}
end

"""The result of `audit`. The fields are `status`, `evidence_level`, `accounting`, `findings`, `cards` and `handles`."""
struct AuditReport
    status::Symbol
    evidence_level::Symbol
    accounting::Vector{Pair{Int, PathAccounting}}
    findings::Vector{AuditFinding}
    cards::Vector{EvidenceCard}
    handles::Vector{PathReplayHandle}
end

function _solve_record_buckets(
        R::Result; rejected::Set{Int} = Set{Int}(),
        recovered::Set{Int} = Set{Int}(), decisions::Vector{NamedTuple} = NamedTuple[],
        offset::Int = 0
    )
    reg = exc = hdim = defl = cinf = susp = fail = 0
    higher_ids = Set{Int}()
    deflated_ids = Set{Int}()
    for dec in decisions
        act = get(dec, :action, :none)
        if act in (:membership, :line_membership)
            union!(higher_ids, dec.indices)
        elseif act in (:coordinate_stratum, :jacobian_minors, :product_stratum, :lvz_deflation)
            union!(deflated_ids, dec.indices)
        end
    end
    for (local_i, r) in enumerate(R.records)
        id = offset + local_i
        if id in higher_ids
            hdim += 1
        elseif id in deflated_ids
            defl += 1
        elseif id in rejected
            fail += 1
        elseif id in recovered
            reg += 1
        elseif is_nonsingular(r)
            if r.reverse in (:mismatch, :failed) || local_i in R.unsure
                susp += 1
            else
                reg += 1
            end
        elseif r.status === :excess_solution
            exc += 1
        elseif r.kind === :at_infinity
            if is_unconfirmed_infinity(r) || r.reverse in (:mismatch, :failed)
                susp += 1
            else
                cinf += 1
            end
        elseif r.kind === :singular
            susp += 1
        else
            fail += 1
        end
    end
    return (reg, exc, hdim, defl, cinf, susp, fail)
end

"""Returns the `PathAccounting` for the report `r` of a stage, or `nothing` if no paths were tracked in this stage."""
function path_accounting(r::NamedTuple)
    stage = r.stage
    if stage === :slice && haskey(r, :statuses)
        reg = exc = hdim = defl = cinf = susp = fail = 0
        for s in r.statuses
            if s in (:regular, :rechecked)
                reg += 1
            elseif s === :excess
                exc += 1
            elseif s === :higher_dimensional
                hdim += 1
            elseif s === :deflated
                defl += 1
            elseif s === :at_infinity
                cinf += 1
            elseif s in (:singular, :unconfirmed_infinity, :inconsistent_cycle, :unresolved, :duplicate)
                susp += 1
            else
                fail += 1
            end
        end
        return PathAccounting(length(r.statuses), reg, exc, hdim, defl, cinf, susp, fail)
    elseif stage in (:u_regeneration, :regeneration, :prepare, :cascade) && haskey(r, :result)
        if r.result isa AbstractVector{Result}
            total = r.paths
            recovered = _recovered_cut_indices(r)
            rejected = Set{Int}(get(r, :collisions, ()))
            union!(rejected, get(r, :probe_failed, ()))
            decisions = NamedTuple[d for d in get(r, :decisions, NamedTuple[])]
            reg = exc = hdim = defl = cinf = susp = fail = 0
            offset = 0
            for batch in r.result
                a, b, c, d, e, f, g = _solve_record_buckets(batch; rejected, recovered, decisions, offset)
                reg += a; exc += b; hdim += c; defl += d; cinf += e; susp += f; fail += g
                offset += length(batch.records)
            end
            # Early-aborted chunks (fail-fast probe) leave remaining starts unexecuted -> suspicious.
            untracked = max(0, total - offset)
            susp += untracked
            return PathAccounting(total, reg, exc, hdim, defl, cinf, susp, fail)
        elseif hasproperty(r.result, :boxes)
            total = r.paths
            reg = length(r.result.boxes)
            fail = max(0, total - reg)
            return PathAccounting(total, reg, 0, 0, 0, 0, 0, fail)
        end
    elseif stage in (:cascade_start, :diagonal) && haskey(r, :result) && r.result isa Result
        total = length(r.result.records)
        decisions = NamedTuple[d for d in get(r, :decisions, NamedTuple[])]
        reg, exc, hdim, defl, cinf, susp, fail = _solve_record_buckets(r.result; decisions)
        return PathAccounting(total, reg, exc, hdim, defl, cinf, susp, fail)
    end
    return nothing
end

function _record_replay_handle(
        stage_id::Int, stage::Symbol, dim::Int, leg, path_idx::Int,
        r::PathResult, status::Symbol, reason::Symbol;
        x_start = nothing, p_start = nothing, p_target = nothing, eval_sys = nothing
    )
    t_stop = isempty(r.attempts) ? NaN : Float64(last(r.attempts).t)
    x_stop = isempty(r.x) ? nothing : copy(r.x)
    eg_conf = isnothing(r.endgame) ? :none : r.endgame.confirmation
    cond2 = isnothing(r.endgame) ? NaN : Float64(r.endgame.cond)
    res_inf = NaN
    if !isnothing(eval_sys) && !isnothing(x_stop) && all(isfinite, x_stop)
        try
            vals = isnothing(p_target) ? eval_sys(x_stop) : eval_sys(x_stop, p_target)
            res_inf = isempty(vals) ? 0.0 : maximum(abs, vals)
        catch
            res_inf = NaN
        end
    end
    return PathReplayHandle(
        stage_id, stage, dim, leg, path_idx,
        isnothing(x_start) ? nothing : copy(x_start),
        isnothing(p_start) ? nothing : copy(p_start),
        isnothing(p_target) ? nothing : copy(p_target),
        t_stop, x_stop, status, reason, eg_conf, res_inf, cond2
    )
end

function _stage_replay_handles(stage_id::Int, r::NamedTuple)
    handles = PathReplayHandle[]
    stage = r.stage
    dim = get(r, :dimension, -1)
    if stage === :slice && haskey(r, :statuses) && haskey(r, :result) && r.result isa Result
        eval_sys = get(r, :square, nothing)
        for (i, s) in enumerate(r.statuses)
            _resolved_path(s) && continue
            rec = r.result.records[i]
            reason = s === :unconfirmed_infinity ? :unconfirmed_infinity :
                s === :singular ? :unexplained_singular :
                s === :inconsistent_cycle ? :inconsistent_cycle :
                s === :duplicate ? :duplicate_collision : s
            push!(handles, _record_replay_handle(stage_id, stage, dim, nothing, i, rec, s, reason; eval_sys))
        end
    elseif stage in (:u_regeneration, :regeneration, :prepare, :cascade) &&
            haskey(r, :result) && r.result isa AbstractVector{Result}
        subspaces = get(r, :subspaces, nothing)
        eval_sys = isnothing(subspaces) ? get(r, :system, nothing) : HCCore.sliced_system(r.system, subspaces[2])
        p_s = get(r, :p, nothing)
        p_t = get(r, :q, nothing)
        leg = get(r, :leg, nothing)
        starts_vec = get(r, :starts, nothing)
        recovered = _recovered_cut_indices(r)
        collisions = Set{Int}(get(r, :collisions, Int[]))
        probe_failed = Set{Int}(get(r, :probe_failed, ()))
        resolved_ids = Set{Int}()
        for dec in get(r, :decisions, NamedTuple[])
            union!(resolved_ids, dec.indices)
        end
        offset = 0
        for batch in r.result
            for (local_i, rec) in enumerate(batch.records)
                id = offset + local_i
                (id in recovered || id in resolved_ids) && continue
                xs = !isnothing(starts_vec) && 1 <= id <= length(starts_vec) ? starts_vec[id] : nothing
                if id in collisions
                    push!(
                        handles, _record_replay_handle(
                            stage_id, stage, dim, leg, id, rec,
                            :duplicate, :duplicate_collision; x_start = xs, p_start = p_s, p_target = p_t, eval_sys
                        )
                    )
                elseif id in probe_failed
                    push!(
                        handles, _record_replay_handle(
                            stage_id, stage, dim, leg, id, rec,
                            :invalid_start, :probe_failed; x_start = xs, p_start = p_s, p_target = p_t, eval_sys
                        )
                    )
                elseif is_nonsingular(rec) && rec.reverse ∉ (:mismatch, :failed) && !(local_i in batch.unsure)
                    continue
                elseif rec.kind === :at_infinity && !is_unconfirmed_infinity(rec) &&
                        rec.reverse ∉ (:mismatch, :failed)
                    continue
                else
                    st = is_unconfirmed_infinity(rec) ? :unconfirmed_infinity :
                        rec.kind === :singular ? :singular :
                        rec.reverse in (:mismatch, :failed) ? :reverse_mismatch : rec.status
                    reason = st === :singular ? :unexplained_singular : st
                    push!(
                        handles, _record_replay_handle(
                            stage_id, stage, dim, leg, id, rec,
                            st, reason; x_start = xs, p_start = p_s, p_target = p_t, eval_sys
                        )
                    )
                end
            end
            offset += length(batch.records)
        end
    elseif stage === :cascade_start && haskey(r, :result) && r.result isa Result
        eval_sys = get(r, :system, nothing)
        resolved_ids = Set{Int}()
        for dec in get(r, :decisions, NamedTuple[])
            union!(resolved_ids, dec.indices)
        end
        for (i, rec) in enumerate(r.result.records)
            i in resolved_ids && continue
            if is_nonsingular(rec) && rec.reverse ∉ (:mismatch, :failed) && !(i in r.result.unsure)
                continue
            elseif rec.kind === :at_infinity && !is_unconfirmed_infinity(rec) &&
                    rec.reverse ∉ (:mismatch, :failed)
                continue
            else
                st = is_unconfirmed_infinity(rec) ? :unconfirmed_infinity :
                    rec.kind === :singular ? :singular :
                    rec.reverse in (:mismatch, :failed) ? :reverse_mismatch : rec.status
                reason = st === :singular ? :unexplained_singular : st
                push!(
                    handles, _record_replay_handle(
                        stage_id, stage, dim, nothing, i, rec,
                        st, reason; eval_sys
                    )
                )
            end
        end
    end
    return handles
end

function _worst_dd_residual_on_witness(W::WitnessSet)
    isempty(W.points) && return 0.0
    spec = Certification.row_scale_spec(W.support, W.slice)
    ref = _refine_dd_system(spec, W.points; workers = 1)
    u = Vector{ComplexDF64}(undef, size(spec.sys, 1))
    worst = 0.0
    for (j, x) in enumerate(W.points)
        x_dd = ref.points[j]
        scale = max(1.0, LinearAlgebra.norm(x, Inf))
        same_pt = ref.converged[j] &&
            all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) &&
            LinearAlgebra.norm(ComplexF64.(x_dd) - x, Inf) <= 1.0e-10 * scale
        r = Certification.dd_scaled_residual(spec, same_pt ? x_dd : ComplexDF64.(x), u)
        r > worst && (worst = r)
    end
    return worst
end

function _component_evidence_cards(D::NumericalIrreducibleDecomposition)
    cards = EvidenceCard[]
    isempty(D.components) && return cards
    # Map each component back to its parent witness set and latest :partition report.
    partitions = [r for r in D.reports if r.stage === :partition]
    part_by_ws = Dict{Int, NamedTuple}()
    if length(partitions) >= length(D.sets)
        for (ws_i, r) in enumerate(last(partitions, length(D.sets)))
            part_by_ws[ws_i] = r.result
        end
    else
        for r in partitions
            haskey(r, :witness_set) && (part_by_ws[r.witness_set] = r.result)
        end
    end
    # Check whether any overdetermined confirmation ran on each dimension.
    od_confirmed_dims = Set{Int}()
    for r in D.reports
        if haskey(r, :overdet_confirmation) && !isnothing(r.overdet_confirmation)
            all(==(:confirmed_dd), r.overdet_confirmation.verdicts) && push!(od_confirmed_dims, r.dimension)
        elseif r.stage === :overdet_confirmation && haskey(r, :verdicts)
            all(==(:confirmed_dd), r.verdicts) && push!(od_confirmed_dims, r.dimension)
        end
    end
    # Collect multiplicity decisions by witness_set index.
    mult_by_ws = Dict{Int, Int}()
    for r in D.reports, dec in get(r, :decisions, NamedTuple[])
        if haskey(dec, :multiplicity) && haskey(dec, :witness_set)
            mult_by_ws[dec.witness_set] = dec.multiplicity
        end
    end

    comp_idx = 0
    # Match components sequentially against D.sets using recorded partitions if consistent.
    ws_map = Dict{Int, Tuple{Int, Int}}() # comp_idx => (ws_idx, local_group_idx)
    if length(part_by_ws) == length(D.sets)
        k = 0
        ok_map = true
        for ws_i in eachindex(D.sets)
            info = part_by_ws[ws_i]
            for g_i in eachindex(info.components)
                k += 1
                if k <= length(D.components) && D.components[k].slice.A == D.sets[ws_i].slice.A &&
                        D.components[k].slice.b == D.sets[ws_i].slice.b
                    ws_map[k] = (ws_i, g_i)
                else
                    ok_map = false
                    break
                end
            end
            ok_map || break
        end
        ok_map || empty!(ws_map)
    end

    for (k, W) in enumerate(D.components)
        comp_idx = k
        ws_i, g_i = get(ws_map, k, (0, 0))
        info = ws_i > 0 ? get(part_by_ws, ws_i, nothing) : nothing
        d = dim(W)
        deg = degree(W)
        worst_res = _worst_dd_residual_on_witness(W)

        # Equation verification level
        eq_level = if !isnothing(W.certification)
            :arb_full
        elseif d in od_confirmed_dims || worst_res <= 1.0e-20
            :squaring_invariant_dd
        else
            :residual_only
        end

        # Distinctness proof level
        cert_obj = _witness_certificates(W)
        dist_level = (
                !isnothing(cert_obj) && distinctness_proven(cert_obj) &&
                ndistinct_certified(cert_obj) == deg
            ) ? :certified_disjoint : :numerical

        # Merge proof level & trace error
        merge_loops_cnt = 0
        tr_err = NaN
        merge_level = if d == 0 || d == ambient_dim(W)
            :single_point
        elseif W.trace_status === :trace_union
            :trace_union
        elseif deg == 1
            W.trace_status === :heuristic_complete ? :proved_linear : :single_point
        elseif !isnothing(info)
            mloops = hasproperty(info, :merge_loops) ? info.merge_loops : NamedTuple[]
            merge_loops_cnt = length(mloops)
            if hasproperty(info, :trace_errors) && 1 <= g_i <= length(info.trace_errors)
                tr_err = Float64(info.trace_errors[g_i])
            end
            if hasproperty(info, :merges_certified) && info.merges_certified &&
                    any(ml -> get(ml, :method, :none) === :certified_subsystem, mloops)
                :certified_subsystem
            elseif hasproperty(info, :merges_certified) && info.merges_certified && merge_loops_cnt > 0
                :certified_spanning_tree
            elseif any(ml -> get(ml, :method, :none) === :reverse_verified, mloops)
                :reverse_verified
            else
                :numerical
            end
        else
            :numerical
        end
        if isnan(tr_err) && !isnothing(info) && hasproperty(info, :trace_errors) &&
                1 <= g_i <= length(info.trace_errors)
            tr_err = Float64(info.trace_errors[g_i])
        end

        # Cross-checks recorded on reports (latest per (kind, dimension) wins)
        latest_xc = Dict{Tuple{Symbol, Any}, Int}()
        for (ri, r) in enumerate(D.reports)
            if r.stage === :cross_check
                latest_xc[(get(r, :kind, :cross_check), get(r, :dimension, nothing))] = ri
            end
        end
        xchecks = Symbol[]
        for ((kind, r_dim), ri) in latest_xc
            r = D.reports[ri]
            if (isnothing(r_dim) || r_dim == d) && get(r, :passed, false)
                push!(xchecks, kind)
            end
        end
        sort!(unique!(xchecks))

        mult = ws_i > 0 ? get(mult_by_ws, ws_i, nothing) : nothing

        ev_level = if W.coverage === :degree_bound && eq_level === :arb_full && dist_level === :certified_disjoint
            :certified_global
        elseif !isempty(xchecks)
            :cross_verified
        elseif dist_level === :certified_disjoint &&
                (merge_level in (:certified_spanning_tree, :certified_subsystem, :reverse_verified, :proved_linear, :single_point)) &&
                W.trace_status in (:heuristic_complete, :not_applicable)
            :trace_and_merge_verified
        else
            :numerical
        end

        push!(
            cards, EvidenceCard(
                comp_idx, ws_i, d, deg, eq_level, worst_res, dist_level,
                merge_level, merge_loops_cnt, W.trace_status, tr_err, mult, ev_level, xchecks
            )
        )
    end
    return cards
end

"""
    evidence_cards(D::NumericalIrreducibleDecomposition)

Returns a vector with one `EvidenceCard` for every component in `components(D)`.
"""
evidence_cards(D::NumericalIrreducibleDecomposition) = _component_evidence_cards(D)

"""
    audit(D::NumericalIrreducibleDecomposition)

Checks the reports of all stages in the computation of `D`. Returns an `AuditReport`.

For every stage where paths were tracked the paths are counted, see `PathAccounting`. The report contains a `PathReplayHandle` for every failed or
suspicious path, an `EvidenceCard` for every component, and an `AuditFinding` for every problem together with possible repairs.
The `status` of the report is `:clean`, `:needs_resolution`, `:loss` or `:contradiction`. No new paths are tracked.
"""
function audit(D::NumericalIrreducibleDecomposition)
    accounting = Pair{Int, PathAccounting}[]
    findings = AuditFinding[]
    all_handles = PathReplayHandle[]

    # Identify superseded stages (e.g. a Leg-1 slice retry that already restarted,
    # or older :partition reports superseded by refine_partition).
    restarted_reports = Set{Int}()
    for r in D.reports
        if r.stage === :retry_slice && haskey(r, :failed_report)
            push!(restarted_reports, r.failed_report)
        end
    end
    partition_ids = Int[i for (i, r) in enumerate(D.reports) if r.stage === :partition]
    active_part_ws = Dict{Int, Int}()
    if !isempty(partition_ids) && !isempty(D.sets)
        if length(partition_ids) >= length(D.sets)
            n_sup = length(partition_ids) - length(D.sets)
            for k in 1:n_sup
                push!(restarted_reports, partition_ids[k])
            end
            for (ws_i, rid) in enumerate(partition_ids[(n_sup + 1):end])
                active_part_ws[rid] = get(D.reports[rid], :witness_set, ws_i)
            end
        else
            for (ws_i, rid) in enumerate(partition_ids)
                active_part_ws[rid] = get(D.reports[rid], :witness_set, ws_i)
            end
        end
    end

    # Supersede older :cross_check reports for the same (kind, dimension),
    # and supersede any earlier whole-decomposition (`dimension === nothing`) report of `kind`
    # once a newer report of the same `kind` is recorded.
    latest_xc_idx = Dict{Tuple{Symbol, Any}, Int}()
    whole_xc_idx = Dict{Symbol, Int}()
    for (i, r) in enumerate(D.reports)
        if r.stage === :cross_check
            kind_xc = get(r, :kind, :cross_check)
            dim_xc = get(r, :dimension, nothing)
            key = (kind_xc, dim_xc)
            prev = get(latest_xc_idx, key, 0)
            prev != 0 && push!(restarted_reports, prev)
            latest_xc_idx[key] = i
            if isnothing(dim_xc)
                whole_xc_idx[kind_xc] = i
            else
                prev_whole = get(whole_xc_idx, kind_xc, 0)
                prev_whole != 0 && push!(restarted_reports, prev_whole)
            end
        end
    end

    for (i, r) in enumerate(D.reports)
        stage = r.stage
        dim = get(r, :dimension, nothing)
        acc = path_accounting(r)
        if !isnothing(acc)
            push!(accounting, i => acc)
        end

        # Skip findings for already-restarted preparation attempts if a retry immediately followed.
        if i in restarted_reports
            continue
        end

        handles = _stage_replay_handles(i, r)
        append!(all_handles, handles)

        if !isempty(handles)
            by_reason = Dict{Symbol, Vector{PathReplayHandle}}()
            for h in handles
                push!(get!(by_reason, h.reason, PathReplayHandle[]), h)
            end
            for reason in sort!(collect(keys(by_reason)))
                hs = by_reason[reason]
                pids = Int[h.path_index for h in hs]
                kind, sev, acts = if reason === :unconfirmed_infinity
                    (
                        :unconfirmed_infinity, :unexplained, [
                            RepairAction(
                                :retrack, "Retrack unconfirmed infinite paths without scaling or in a projective chart",
                                (; stage_id = i, path_ids = pids, scaling = :none, profile = :thorough)
                            ),
                            RepairAction(
                                :retry_stage, "Retry stage with a fresh slice or squaring matrix",
                                (; stage_id = i, action = :fresh_squaring)
                            ),
                        ],
                    )
                elseif reason === :unexplained_singular || reason === :inconsistent_cycle
                    (
                        :unexplained_singular, :unexplained, [
                            RepairAction(
                                :resolve_singular, "Run early-cutout DD LDT, higher-dim membership, and LVZ deflation",
                                (; stage_id = i, use_lvz = true, dd_ldt = true)
                            ),
                            RepairAction(
                                :retrack, "Retrack singular/inconsistent paths with thorough Cauchy endgame",
                                (; stage_id = i, path_ids = pids, profile = :thorough, scaling = :none)
                            ),
                        ],
                    )
                elseif reason === :duplicate_collision
                    (
                        :duplicate_collision, :loss, [
                            RepairAction(
                                :retrack, "Retrack colliding starts with certified path tracking",
                                (; stage_id = i, path_ids = pids, certified = true)
                            ),
                            RepairAction(
                                :retry_stage, "Retry stage with a fresh auxiliary slice",
                                (; stage_id = i, action = :new_slice)
                            ),
                        ],
                    )
                else
                    (
                        :failed_paths, :loss, [
                            RepairAction(
                                :retrack, "Retrack failed/unresolved paths with thorough unscaled solver or certified paths",
                                (; stage_id = i, path_ids = pids, profile = :thorough, scaling = :none)
                            ),
                            RepairAction(
                                :retry_stage, "Retry stage with fresh random slice/factors",
                                (; stage_id = i, action = :auto)
                            ),
                        ],
                    )
                end
                push!(
                    findings, AuditFinding(
                        kind, sev, i, stage, dim, nothing, pids, hs,
                        (; count = length(pids), leg = get(r, :leg, nothing)), acts
                    )
                )
            end
        end

        # Non-handle stage-level findings
        if stage === :containment
            if get(r, :torn, false)
                push!(
                    findings, AuditFinding(
                        :torn_containment, :contradiction, i, stage, dim, nothing,
                        Int[], PathReplayHandle[], (; trace = get(r, :trace, nothing)), [
                            RepairAction(
                                :retry_stage, "Re-classify containment with forced DD perturbed-slice resampling",
                                (; stage_id = i, action = :recheck_containment)
                            ),
                        ]
                    )
                )
            elseif !isempty(get(r, :grey_zone, Int[]))
                push!(
                    findings, AuditFinding(
                        :grey_zone_split, :unexplained, i, stage, dim, nothing,
                        copy(r.grey_zone), PathReplayHandle[], (; verdicts = get(r, :verdicts, Symbol[])), [
                            RepairAction(
                                :retry_stage, "Re-classify grey-zone points with tighter DD + perturbed-slice resampling",
                                (; stage_id = i, action = :recheck_containment)
                            ),
                        ]
                    )
                )
            end
        elseif stage === :split && !isempty(get(r, :grey_zone, Int[]))
            push!(
                findings, AuditFinding(
                    :grey_zone_split, :unexplained, i, stage, dim, nothing,
                    copy(r.grey_zone), PathReplayHandle[], (; trace = get(r, :trace, nothing)), [
                        RepairAction(
                            :retry_stage, "Re-classify grey-zone cascade points with perturbed-slice resampling",
                            (; stage_id = i, action = :recheck_containment)
                        ),
                    ]
                )
            )
        elseif stage === :cascade_starts_dropped
            push!(
                findings, AuditFinding(
                    :dropped_starts, :loss, i, stage, dim, nothing,
                    Int[], PathReplayHandle[], (; dropped = r.dropped, total = r.total), [
                        RepairAction(
                            :retry_stage, "Retry cascade level with fresh seed or switch method",
                            (; stage_id = i, action = :auto)
                        ),
                    ]
                )
            )
        elseif stage === :merge && !isempty(get(r, :unresolved, _Point[]))
            push!(
                findings, AuditFinding(
                    :failed_paths, :loss, i, stage, dim, nothing,
                    Int[], PathReplayHandle[], (; unresolved_count = length(r.unresolved)), [
                        RepairAction(
                            :retry_stage, "Retry cut stage with fresh slice",
                            (; stage_id = i, action = :new_slice)
                        ),
                    ]
                )
            )
        elseif stage === :cross_check
            sev_xc = get(r, :severity, :unexplained)
            if !get(r, :passed, false) && sev_xc !== :skipped
                kind_xc = get(r, :kind, :cross_check)
                eff_sev = sev_xc === :contradiction ? :contradiction : :unexplained
                acts = if kind_xc in (:degree_slice, :component_groups)
                    ws_match = isnothing(dim) ? nothing : findfirst(W -> HCCore.dim(W) == dim, D.sets)
                    [
                        RepairAction(
                            :refine_partition, "Refine partition and re-verify on an independent slice or certified monodromy loops",
                            (; ws_idx = ws_match, more_loops = 40, recover_missing = true, certify_merges = true)
                        ),
                    ]
                elseif kind_xc === :overdetermined_dd
                    ws_match = isnothing(dim) ? nothing : findfirst(W -> HCCore.dim(W) == dim, D.sets)
                    [
                        RepairAction(
                            :refine_partition, "Re-confirm overdetermined witness roots with fresh squaring and DD QR",
                            (; ws_idx = ws_match, confirm_overdetermined = true)
                        ),
                    ]
                else
                    [
                        RepairAction(
                            :verify_decomposition, "Reconcile cross-check discrepancy and re-verify decomposition",
                            (; level = :thorough)
                        ),
                    ]
                end
                push!(
                    findings, AuditFinding(
                        :cross_check_failed, eff_sev, i, stage, dim, nothing,
                        Int[], PathReplayHandle[],
                        (; kind = kind_xc, summary = get(r, :summary, ""), details = get(r, :details, NamedTuple())),
                        acts
                    )
                )
            end
        elseif stage === :partition
            info = r.result
            ws_idx = get(active_part_ws, i, get(r, :witness_set, nothing))
            for (g_i, grp) in enumerate(info.components)
                if !info.verified[g_i]
                    push!(
                        findings, AuditFinding(
                            :trace_inconclusive, :unexplained, i, stage, dim, ws_idx,
                            copy(grp), PathReplayHandle[],
                            (; group_index = g_i, whole_trace_error = get(info, :whole_trace_error, NaN)), [
                                RepairAction(
                                    :refine_partition, "Run more monodromy loops, witness recovery, or combinatorial DD trace union",
                                    (; ws_idx, more_loops = 40, recover_missing = true, combinatorial_trace = true)
                                ),
                            ]
                        )
                    )
                end
            end
            if hasproperty(info, :trace_unions) && !isempty(info.trace_unions)
                for u in info.trace_unions
                    push!(
                        findings, AuditFinding(
                            :trace_union, :weak_evidence, i, stage, dim, ws_idx,
                            copy(u.indices), PathReplayHandle[],
                            (; orbits = u.orbits, trace_error = u.trace_error), [
                                RepairAction(
                                    :refine_partition, "Run targeted monodromy loops to connect trace-union sub-orbits with certified paths",
                                    (; ws_idx, more_loops = 40, certify_merges = true, combinatorial_trace = false)
                                ),
                            ]
                        )
                    )
                end
            end
            if hasproperty(info, :merges_certified) && !info.merges_certified &&
                    !isempty(get(info, :merge_loops, NamedTuple[]))
                push!(
                    findings, AuditFinding(
                        :unverified_merge, :weak_evidence, i, stage, dim, ws_idx,
                        Int[], PathReplayHandle[],
                        (; merge_loops = length(info.merge_loops), rejected_jumps = get(info, :rejected_jumps, 0)), [
                            RepairAction(
                                :refine_partition, "Certify spanning-tree merge edges or cross-check on a second slice",
                                (; ws_idx, certify_merges = true)
                            ),
                        ]
                    )
                )
            end
        end
    end

    cards = _component_evidence_cards(D)

    # Check for overdetermined uncertified witness sets (only square subsystem certified).
    for (ws_i, W) in enumerate(D.sets)
        if isnothing(W.certification) && !isnothing(W.square)
            push!(
                findings, AuditFinding(
                    :overdetermined_uncertified, :weak_evidence, nothing,
                    :witness_set, dim(W), ws_i, collect(1:degree(W)), PathReplayHandle[],
                    (; n_equations = length(W.support), codim = dim(W.slice)), [
                        RepairAction(
                            :refine_partition, "Re-confirm overdetermined roots with DD QR + second squaring or full certification",
                            (; ws_idx = ws_i, confirm_overdetermined = true)
                        ),
                    ]
                )
            )
        end
    end

    overall_status = if any(f -> f.severity === :contradiction, findings)
        :contradiction
    elseif any(f -> f.severity === :loss, findings) ||
            any(p -> !(first(p) in restarted_reports) && last(p).status === :loss, accounting)
        :loss
    elseif any(f -> f.severity === :unexplained, findings) ||
            any(p -> !(first(p) in restarted_reports) && last(p).status === :needs_resolution, accounting)
        :needs_resolution
    else
        :clean
    end

    level_rank(s) = s === :certified_global ? 4 : s === :cross_verified ? 3 :
        s === :trace_and_merge_verified ? 2 : 1
    ev_levels = [c.evidence_level for c in cards]
    overall_ev = isempty(ev_levels) ? :numerical :
        ev_levels[argmin(level_rank.(ev_levels))]

    return AuditReport(overall_status, overall_ev, accounting, findings, cards, all_handles)
end

function Base.show(io::IO, r::AuditReport)
    return print(
        io, "AuditReport(", r.status, ", evidence=", r.evidence_level,
        ", ", length(r.accounting), " stages, ", length(r.findings), " findings, ",
        length(r.cards), " components)"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::AuditReport)
    show(io, r)
    if !isempty(r.accounting)
        println(io, "\nPath accounting:")
        for (sid, acc) in r.accounting
            println(io, "  stage [", sid, "]   ", acc)
        end
    end
    if !isempty(r.findings)
        println(io, "Findings:")
        for f in Iterators.take(r.findings, 12)
            print(io, "  [", f.severity, "] ", f.kind, " @ ", f.stage)
            isnothing(f.stage_id) || print(io, " [", f.stage_id, "]")
            isnothing(f.dimension) || print(io, " dim=", f.dimension)
            isempty(f.path_indices) || print(io, " paths=", length(f.path_indices))
            !isempty(f.actions) && print(io, "   -> ", first(f.actions).verb)
            println(io)
        end
        length(r.findings) > 12 && println(io, "  ... (", length(r.findings) - 12, " more findings)")
    end
    return if !isempty(r.cards)
        print(io, "Components:")
        for c in Iterators.take(r.cards, 12)
            print(
                io, "\n  #", c.component_index, " dim=", c.dimension, " deg=", c.degree,
                "   eq=", c.equations, " merges=", c.merges, " trace=", c.trace_status,
                "   level=", c.evidence_level
            )
        end
        length(r.cards) > 12 && print(io, "\n  ... (", length(r.cards) - 12, " more components)")
    end
end
