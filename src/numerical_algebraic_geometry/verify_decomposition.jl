export CrossCheckResult, RepairStep, RepairReport, VerificationReport,
    cross_check, repair_decomposition, verify_decomposition

"""
    CrossCheckResult

The result of one of the tests in `cross_check`. The fields are `kind` (the name of the test), `dimension`, `passed`, `severity` (`:ok`, `:skipped`, `:inconclusive`
or `:contradiction`), `summary`, `details` and `extra_paths` (the number of tracked paths).
"""
struct CrossCheckResult
    kind::Symbol
    dimension::Union{Nothing, Int}
    passed::Bool
    severity::Symbol # :ok, :skipped, :inconclusive, :contradiction
    summary::String
    details::NamedTuple
    extra_paths::Int
end

function Base.show(io::IO, r::CrossCheckResult)
    return print(
        io, "CrossCheckResult(", r.kind,
        isnothing(r.dimension) ? "" : ", dim=$(r.dimension)",
        ", ", r.passed ? "passed" : string(r.severity),
        ", extra_paths=", r.extra_paths, ")"
    )
end

"""One step of `repair_decomposition`. The field `verb` is the name of the function that was called and `improved` indicates whether this was successful."""
struct RepairStep
    round::Int
    finding_kind::Symbol
    verb::Symbol
    stage_id::Union{Nothing, Int}
    witness_set_index::Union{Nothing, Int}
    improved::Bool
    summary::String
end

"""The result of `repair_decomposition`. It contains the new `decomposition`, its `audit`, the `steps`, and the status before and after the repair."""
struct RepairReport
    initial_status::Symbol
    final_status::Symbol
    rounds::Int
    steps::Vector{RepairStep}
    decomposition::NumericalIrreducibleDecomposition
    audit::AuditReport
end

function Base.show(io::IO, r::RepairReport)
    return print(
        io, "RepairReport(", r.initial_status, " -> ", r.final_status,
        ", rounds=", r.rounds, ", steps=", length(r.steps),
        ", improved=", count(s -> s.improved, r.steps), ")"
    )
end

"""The result of `verify_decomposition`. The `status` is `:verified`, `:repaired_and_verified`, `:needs_resolution` or `:contradiction`."""
struct VerificationReport
    status::Symbol # :verified, :repaired_and_verified, :needs_resolution, :contradiction
    evidence_level::Symbol
    level::Symbol  # :standard, :thorough, :paranoid
    decomposition::NumericalIrreducibleDecomposition
    audit::AuditReport
    repairs::Vector{RepairStep}
    cross_checks::Vector{CrossCheckResult}
    extra_paths::Int
end

function Base.show(io::IO, r::VerificationReport)
    n_pass = count(c -> c.passed, r.cross_checks)
    n_tot = count(c -> c.severity !== :skipped, r.cross_checks)
    return print(
        io, "VerificationReport(", r.status, ", level=", r.level,
        ", evidence=", r.evidence_level, ", checks=", n_pass, "/", n_tot,
        ", repairs=", count(s -> s.improved, r.repairs),
        ", extra_paths=", r.extra_paths, ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::VerificationReport)
    show(io, r)
    if !isempty(r.cross_checks)
        println(io, "\nCross-checks:")
        for c in r.cross_checks
            print(io, "  [", c.passed ? "ok" : string(c.severity), "] ", c.kind)
            isnothing(c.dimension) || print(io, " dim=", c.dimension)
            println(io, " — ", c.summary)
        end
    end
    if !isempty(r.repairs)
        println(io, "Repair steps:")
        for s in r.repairs
            println(
                io, "  round ", s.round, " [", s.improved ? "improved" : "no-op", "] ",
                s.finding_kind, " -> ", s.verb, ": ", s.summary
            )
        end
    end
    return print(io, "\n", sprint(show, MIME("text/plain"), r.audit))
end

##########################################################################
## Independent Cross-Check Verifiers
##########################################################################

function _infer_discovery_method(D::NumericalIrreducibleDecomposition)
    stages = Set{Symbol}(r.stage for r in D.reports)
    :u_regeneration in stages && return :u_regeneration
    (:regeneration in stages || :prepare in stages) && return :regeneration
    :slice in stages && return :slices
    return :slices
end

function _choose_alternate_method(D::NumericalIrreducibleDecomposition, alt_method::Union{Nothing, Symbol})
    if !isnothing(alt_method)
        alt_method in (:slices, :u_regeneration, :regeneration) ||
            throw(ArgumentError("unknown alternate method $alt_method"))
        return alt_method
    end
    orig = _infer_discovery_method(D)
    return orig === :u_regeneration ? :regeneration : :u_regeneration
end

function _cross_check_overdetermined_dd(D::NumericalIrreducibleDecomposition, base_seed::UInt64, workers::Int)
    out = CrossCheckResult[]
    any_overdet = false
    for (ws_i, W) in enumerate(D.sets)
        length(W.support) > dim(W.slice) || continue
        isempty(W.points) && continue
        any_overdet = true
        s_i = xor(base_seed, UInt64(ws_i) * 0x9e3779b97f4a7c15)
        od = _confirm_overdetermined_roots(W.support, W.slice, W.points; seed = s_i, workers)
        excess_ids = findall(==(:excess_dd), od.verdicts)
        undec_ids = findall(==(:undecided_dd), od.verdicts)
        if isempty(excess_ids) && isempty(undec_ids)
            max_r = isempty(od.residuals) ? 0.0 : maximum(od.residuals)
            push!(
                out, CrossCheckResult(
                    :overdetermined_dd, dim(W), true, :ok,
                    "all $(degree(W)) overdetermined roots confirmed in DD + 2nd squaring (max res $(round(max_r; sigdigits = 2)))",
                    (; witness_set = ws_i, verdicts = od.verdicts, max_residual = max_r), 0
                )
            )
        elseif !isempty(excess_ids)
            push!(
                out, CrossCheckResult(
                    :overdetermined_dd, dim(W), false, :contradiction,
                    "$(length(excess_ids))/$(degree(W)) overdetermined root(s) refuted as excess under independent 2nd squaring",
                    (;
                        witness_set = ws_i, excess_indices = excess_ids, verdicts = od.verdicts,
                        residuals = od.residuals,
                    ), 0
                )
            )
        else
            push!(
                out, CrossCheckResult(
                    :overdetermined_dd, dim(W), false, :inconclusive,
                    "$(length(undec_ids))/$(degree(W)) overdetermined root(s) undecided in DD confirmation",
                    (;
                        witness_set = ws_i, undecided_indices = undec_ids, verdicts = od.verdicts,
                        residuals = od.residuals,
                    ), 0
                )
            )
        end
    end
    if !any_overdet
        push!(
            out, CrossCheckResult(
                :overdetermined_dd, nothing, true, :ok,
                "all witness sets are codimension-square (no excess rows to check)",
                (; n_sets = length(D.sets)), 0
            )
        )
    end
    return out
end

function _cross_check_degree_slice(
        D::NumericalIrreducibleDecomposition, base_seed::UInt64,
        workers::Int, trace_tol::Real, checkpoints, checkpoint_revision::Int
    )
    out = CrossCheckResult[]
    by_ws = _latest_partition_map(D)
    for (ws_i, W) in enumerate(D.sets)
        d = dim(W)
        n = ambient_dim(W)
        if isempty(W.points)
            continue
        elseif d == 0
            worst_res = _worst_dd_residual_on_witness(W)
            cert_obj = _witness_certificates(W)
            dist_ok = !isnothing(cert_obj) && distinctness_proven(cert_obj) &&
                ndistinct_certified(cert_obj) == degree(W)
            ok = worst_res <= 1.0e-20 && dist_ok
            push!(
                out, CrossCheckResult(
                    :degree_slice, 0, ok, ok ? :ok : :contradiction,
                    ok ? "all $(degree(W)) isolated roots verified in DD (max res $(round(worst_res; sigdigits = 2))) and Arb-distinct" :
                        "isolated root check failed (worst_dd_residual=$worst_res, distinct=$dist_ok)",
                    (; witness_set = ws_i, worst_dd_residual = worst_res, distinct = dist_ok), 0
                )
            )
            continue
        elseif d == n
            push!(
                out, CrossCheckResult(
                    :degree_slice, d, true, :ok,
                    "full ambient-dimension component trivially verified",
                    (; witness_set = ws_i), 0
                )
            )
            continue
        end

        info = get(by_ws, ws_i, nothing)
        groups = !isnothing(info) && hasproperty(info, :components) &&
            sum(length, info.components; init = 0) == degree(W) ?
            info.components : [collect(1:degree(W))]

        extra = 0
        passed = false
        sev = :inconclusive
        summary = ""
        details = NamedTuple()

        for attempt in 1:2
            s_try = xor(base_seed, UInt64(ws_i) * 0x517cc1b727220a95, UInt64(attempt) * 0x6a09e667f3bcc909)
            rng_try = Random.Xoshiro(s_try)
            L2 = rand_subspace(n; codim = d, affine = !W.projective, rng = rng_try)
            extra += degree(W)
            V2 = try
                move_slice(
                    W, L2; seed = rand(rng_try, UInt64), workers, checkpoints,
                    checkpoint_revision, certify_overdetermined = isnothing(W.square)
                )
            catch
                nothing
            end
            isnothing(V2) && continue
            worst_res = _worst_dd_residual_on_witness(V2)
            if worst_res > 1.0e-18
                sev = :contradiction
                summary = "transported witnesses on fresh slice failed DD residual check ($worst_res)"
                details = (; witness_set = ws_i, worst_dd_residual = worst_res, attempt)
                break
            end
            tr2 = _parallel_trace_cache(
                V2.support, V2.points, L2;
                seed = rand(rng_try, UInt64), workers
            )
            extra += 2 * degree(V2)
            if isnothing(tr2)
                summary = "parallel trace cache failed on independent slice L2"
                details = (; witness_set = ws_i, attempt)
                continue
            end
            err_all = partition_trace_error(tr2, collect(1:degree(V2)))
            group_errs = Float64[partition_trace_error(tr2, g) for g in groups]
            if isfinite(err_all) && err_all < trace_tol && all(e -> isfinite(e) && e < trace_tol, group_errs)
                passed = true
                sev = :ok
                max_ge = maximum(group_errs; init = 0.0)
                summary = "transported $(degree(W)) witnesses to independent slice L2: DD res $(round(worst_res; sigdigits = 2)), max group trace $(round(max_ge; sigdigits = 2))"
                details = (;
                    witness_set = ws_i, worst_dd_residual = worst_res,
                    whole_trace_error = err_all, group_trace_errors = group_errs, attempt,
                )
                break
            elseif any(e -> isfinite(e) && e >= trace_tol, group_errs) ||
                    (isfinite(err_all) && err_all >= trace_tol)
                sev = :contradiction
                bad_groups = findall(e -> isfinite(e) && e >= trace_tol, group_errs)
                summary = "independent slice L2 refuted trace test (whole=$err_all, bad groups=$bad_groups)"
                details = (;
                    witness_set = ws_i, worst_dd_residual = worst_res,
                    whole_trace_error = err_all, group_trace_errors = group_errs,
                    bad_groups, attempt,
                )
                break
            else
                summary = "independent slice L2 trace tracking returned non-finite error"
                details = (;
                    witness_set = ws_i, whole_trace_error = err_all,
                    group_trace_errors = group_errs, attempt,
                )
            end
        end

        push!(out, CrossCheckResult(:degree_slice, d, passed, sev, summary, details, extra))
    end
    return out
end

function _cross_check_component_groups(
        D::NumericalIrreducibleDecomposition, base_seed::UInt64,
        nloops::Int, workers::Int, checkpoints, checkpoint_revision::Int
    )
    out = CrossCheckResult[]
    if isempty(D.components) || !any(W -> 0 < dim(W) < ambient_dim(W), D.sets)
        return out
    end
    cg = try
        certify_component_groups(
            D; nloops, seed = base_seed, workers,
            checkpoints, checkpoint_revision, use_recorded_loops = true
        )
    catch err
        return CrossCheckResult[
            CrossCheckResult(
                :component_groups, nothing, false, :inconclusive,
                "certify_component_groups failed: $(sprint(showerror, err))",
                (; error = err), 0
            ),
        ]
    end
    for (ws_i, layer) in enumerate(cg.layers)
        layer.status === :not_applicable && continue
        d = layer.dimension
        extra = isnothing(layer.routes) ? 0 :
            sum(r -> max(0, length(r) - 1), layer.routes; init = 0) *
            sum(length, layer.expected; init = 0)
        if layer.status === :verified
            push!(
                out, CrossCheckResult(
                    :component_groups, d, true, :ok,
                    "Arblib certified monodromy group verified $(length(layer.expected)) component(s)",
                    (;
                        witness_set = ws_i, reason = layer.reason,
                        full_symmetric = layer.full_symmetric, fiber_complete = layer.fiber_complete,
                    ),
                    extra
                )
            )
        elseif layer.status === :conflict
            push!(
                out, CrossCheckResult(
                    :component_groups, d, false, :contradiction,
                    "Arblib certified monodromy conflict: $(layer.reason)",
                    (; witness_set = ws_i, reason = layer.reason), extra
                )
            )
        elseif layer.status === :unsupported
            push!(
                out, CrossCheckResult(
                    :component_groups, d, false, :skipped,
                    "certified monodromy skipped ($(layer.reason))",
                    (; witness_set = ws_i, reason = layer.reason), 0
                )
            )
        else
            push!(
                out, CrossCheckResult(
                    :component_groups, d, false, :inconclusive,
                    "certified monodromy inconclusive ($(layer.reason))",
                    (; witness_set = ws_i, reason = layer.reason), extra
                )
            )
        end
    end
    return out
end

function _point_in_witness_list(
        W_list::Vector{WitnessSet}, x::_Point, d::Int;
        seed::UInt64, workers::Int, tol::Real = 1.0e-8
    )
    isempty(W_list) && return :nonmember
    if d == 0
        s = max(1.0, LinearAlgebra.norm(x, Inf))
        for W in W_list
            any(q -> LinearAlgebra.norm(x - q, Inf) <= tol * s, W.points) && return :member
        end
        return :nonmember
    end
    any_inc = false
    for (k, W) in enumerate(W_list)
        v = membership(
            W, x; assume_complete = true, tol,
            seed = xor(seed, UInt64(k) * 0x243f6a8885a308d3), workers
        )
        v === :member && return :member
        v === :inconclusive && (any_inc = true)
    end
    return any_inc ? :inconclusive : :nonmember
end

function _cross_check_fresh_slice_count(
        D::NumericalIrreducibleDecomposition, base_seed::UInt64,
        max_slice_paths::Int, workers::Int, checkpoints, checkpoint_revision::Int
    )
    out = CrossCheckResult[]
    if !ModelKit.is_polynomial(D.system)
        push!(
            out, CrossCheckResult(
                :fresh_slice_count, nothing, false, :skipped,
                "fresh total-degree slice count skipped for rational system",
                (; reason = :rational_system), 0
            )
        )
        return out
    end
    support = reduced_support(D.system)
    m, n = size(support)
    m == 0 && return out
    vars = variables(support)

    for d in (n - 1):-1:0
        k = n - d
        m >= k || continue
        s_d = xor(base_seed, UInt64(d + 1) * 0xbb67ae8584caa73b)
        rng_d = Random.Xoshiro(s_d)
        L2 = rand_subspace(n; codim = d, rng = rng_d)
        sq_rows = m == k ? expressions(support) : _square_rows(support, k, rng_d)
        probe_sys = HCCore.sliced_system(System(sq_rows, vars), L2)
        n_paths = paths_to_track(probe_sys; start_system = :total_degree, projective = false, tearing = :none)
        if n_paths > max_slice_paths
            push!(
                out, CrossCheckResult(
                    :fresh_slice_count, d, false, :skipped,
                    "fresh slice skipped: total-degree bound $n_paths exceeds max_slice_paths=$max_slice_paths",
                    (; n_paths, max_slice_paths), 0
                )
            )
            continue
        end
        V, rep = _direct_slice(
            D.system, support, L2, Random.Xoshiro(xor(s_d, 0x3c6ef372fe94f82b));
            start_system = :total_degree, seed = s_d, workers, checkpoints, checkpoint_revision,
            max_paths = max_slice_paths, batch_size = 64, certify_overdetermined = false
        )
        higher = WitnessSet[W for W in D.sets if dim(W) > d]
        res_s = _resolve_slice_enhanced(
            D.system, support, V, rep, higher;
            seed = xor(s_d, 0xa54ff53a5f1d36f1), workers, checkpoints, checkpoint_revision
        )
        rep = res_s.report
        expected_sets = WitnessSet[W for W in D.sets if dim(W) == d]
        expected_deg = sum(degree, expected_sets; init = 0)
        found_deg = degree(V) + sum(degree, res_s.recovered_sets; init = 0)

        # Check every fresh regular witness point against existing sets at dim >= d.
        missed = _Point[]
        missed_ids = Int[]
        inc_ids = Int[]
        for (pi, x) in enumerate(V.points)
            v_same = _point_in_witness_list(
                expected_sets, x, d;
                seed = xor(s_d, UInt64(pi) * 0x9e3779b9), workers
            )
            v_same === :member && continue
            v_hi = _point_in_witness_list(
                higher, x, d + 1;
                seed = xor(s_d, UInt64(pi) * 0x517cc1b7), workers
            )
            v_hi === :member && continue
            if v_same === :nonmember && (isempty(higher) || v_hi === :nonmember)
                push!(missed, x)
                push!(missed_ids, pi)
            else
                push!(inc_ids, pi)
            end
        end

        if !isempty(missed)
            push!(
                out, CrossCheckResult(
                    :fresh_slice_count, d, false, :contradiction,
                    "fresh independent slice found $(length(missed)) regular witness point(s) missing from decomposition (found $found_deg vs expected $expected_deg)",
                    (;
                        expected_degree = expected_deg, found_degree = found_deg,
                        missed_points = missed, missed_indices = missed_ids, fresh_witness = V,
                    ),
                    n_paths
                )
            )
        elseif found_deg == expected_deg && all(_resolved_path, rep.statuses) && isempty(inc_ids)
            push!(
                out, CrossCheckResult(
                    :fresh_slice_count, d, true, :ok,
                    "fresh independent slice matched degree $expected_deg across all $n_paths paths",
                    (; expected_degree = expected_deg, found_degree = found_deg, n_paths),
                    n_paths
                )
            )
        else
            push!(
                out, CrossCheckResult(
                    :fresh_slice_count, d, false, :inconclusive,
                    "fresh slice inconclusive (found $found_deg vs expected $expected_deg, unresolved=$(count(!_resolved_path, rep.statuses)), inc=$(length(inc_ids)))",
                    (;
                        expected_degree = expected_deg, found_degree = found_deg,
                        unresolved = count(!_resolved_path, rep.statuses), fresh_witness = V,
                    ),
                    n_paths
                )
            )
        end
    end
    return out
end

function _cross_check_alternate_method(
        D::NumericalIrreducibleDecomposition, base_seed::UInt64,
        alt_method::Union{Nothing, Symbol}, max_alt_paths::Integer,
        workers::Int, checkpoints, checkpoint_revision::Int
    )
    chosen = _choose_alternate_method(D, alt_method)
    alt_seed = xor(base_seed, 0x1f83d9abfb41bd6b)
    D2 = try
        nid(
            D.system; method = chosen, seed = alt_seed, workers,
            max_paths = max_alt_paths, progress = false,
            checkpoints, checkpoint_revision
        )
    catch err
        if err isa ArgumentError && occursin("max_paths", sprint(showerror, err))
            return CrossCheckResult[
                CrossCheckResult(
                    :alternate_method, nothing, false, :skipped,
                    "alternate method :$chosen exceeded max_alt_paths=$max_alt_paths",
                    (; alt_method = chosen, max_alt_paths), 0
                ),
            ]
        end
        return CrossCheckResult[
            CrossCheckResult(
                :alternate_method, nothing, false, :inconclusive,
                "alternate method :$chosen errored: $(sprint(showerror, err))",
                (; alt_method = chosen, error = err), 0
            ),
        ]
    end
    aud2 = audit(D2)
    extra = sum(p -> last(p).total_starts, aud2.accounting; init = 0)
    # If D has no components yet, decompose D in memory for comparison only.
    D1_cmp = isempty(D.components) && !isempty(D.sets) ?
        decompose(D; workers, checkpoints, checkpoint_revision, progress = false) : D
    cmp = compare_decompositions(D1_cmp, D2; seed = xor(alt_seed, 0x5be0cd19137e2179), workers)
    if cmp.agree
        return CrossCheckResult[
            CrossCheckResult(
                :alternate_method, nothing, true, :ok,
                "independent :$chosen decomposition agreed on all $(length(cmp.matches)) component(s) across independent slices",
                (; alt_method = chosen, alt_seed, comparison = cmp), extra
            ),
        ]
    end
    has_concrete_diff = !isempty(cmp.only_in_first) || !isempty(cmp.only_in_second) ||
        !isempty(cmp.splits_or_merges)
    sev = has_concrete_diff ? :contradiction : :inconclusive
    summary = "independent :$chosen disagreed (only_1=$(length(cmp.only_in_first)), only_2=$(length(cmp.only_in_second)), splits_or_merges=$(length(cmp.splits_or_merges)), inc=$(length(cmp.inconclusive)))"
    return CrossCheckResult[
        CrossCheckResult(
            :alternate_method, nothing, false, sev, summary,
            (; alt_method = chosen, alt_seed, comparison = cmp, alt_decomposition = D2), extra
        ),
    ]
end

"""
    cross_check(D; options...)

Performs further tests for the numerical irreducible decomposition `D`. The decomposition is not changed. Returns a `DecompositionUpdate` with the fields `decomposition`, `passed`, `results` and `extra_paths`.
Here, `results` is a vector of `CrossCheckResult`s. The results are also added to the reports of the new decomposition, so that they are used by `audit`.

### Options

* `checks = (:overdetermined_dd, :degree_slice)`: the tests. Possible values are
  - `:overdetermined_dd`: confirm the witness points of overdetermined systems in double-double arithmetic.
  - `:degree_slice`: move the witness points to a new random linear subspace and repeat the trace test for every component.
  - `:component_groups`: certify monodromy loops with `certify_component_groups`.
  - `:fresh_slice_count`: intersect with a new random linear subspace, solve the system with a total degree homotopy and check whether all solutions are contained in `D`.
  - `:alternate_method`: compute the decomposition with another method and call `compare_decompositions`.
* `trace_tol = 1e-6`: the tolerance for the trace test.
* `nloops = 15`: the number of loops for `:component_groups`.
* `max_slice_paths = 512`: the test `:fresh_slice_count` is skipped, if more paths are needed.
* `max_alt_paths = typemax(Int)`: the test `:alternate_method` is skipped, if more paths are needed.
* `alt_method = nothing`: the method for `:alternate_method`. By default, it is chosen automatically.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results.
"""
Base.@nospecializeinfer function cross_check(
        D::NumericalIrreducibleDecomposition;
        @nospecialize(checks = (:overdetermined_dd, :degree_slice)),
        seed::Union{Nothing, Integer} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        trace_tol::Real = 1.0e-6, nloops::Int = 15,
        max_slice_paths::Int = 512, max_alt_paths::Integer = typemax(Int),
        @nospecialize(alt_method::Union{Nothing, Symbol} = nothing),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    chk_list = checks isa Symbol ? Symbol[checks] : Symbol[c for c in checks]
    base_seed = isnothing(seed) ? xor(D.seed, 0x428a2f98d728ae22) : UInt64(seed)
    _cross_check_decomp_impl(
        D, chk_list, base_seed, workers, Float64(trace_tol), nloops,
        max_slice_paths, Int(max_alt_paths), alt_method, checkpoints, checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _cross_check_decomp_impl(
        D::NumericalIrreducibleDecomposition,
        chk_list::Vector{Symbol}, base_seed::UInt64, workers::Int, trace_tol::Float64,
        nloops::Int, max_slice_paths::Int, max_alt_paths::Int,
        @nospecialize(alt_method::Union{Nothing, Symbol}), @nospecialize(checkpoints),
        checkpoint_revision::Int
    )
    valid_checks = (
        :overdetermined_dd, :degree_slice, :component_groups,
        :fresh_slice_count, :alternate_method,
    )
    for c in chk_list
        c in valid_checks || throw(ArgumentError("unknown cross-check :$c; expected one of $valid_checks"))
    end
    results = CrossCheckResult[]
    for (idx, c) in enumerate(chk_list)
        s_c = xor(base_seed, UInt64(idx) * 0x7137449123ef65cd)
        if c === :overdetermined_dd
            append!(results, _cross_check_overdetermined_dd(D, s_c, workers))
        elseif c === :degree_slice
            append!(
                results, _cross_check_degree_slice(
                    D, s_c, workers, trace_tol,
                    checkpoints, checkpoint_revision
                )
            )
        elseif c === :component_groups
            append!(
                results, _cross_check_component_groups(
                    D, s_c, nloops, workers,
                    checkpoints, checkpoint_revision
                )
            )
        elseif c === :fresh_slice_count
            append!(
                results, _cross_check_fresh_slice_count(
                    D, s_c, max_slice_paths, workers,
                    checkpoints, checkpoint_revision
                )
            )
        elseif c === :alternate_method
            append!(
                results, _cross_check_alternate_method(
                    D, s_c, alt_method, max_alt_paths,
                    workers, checkpoints, checkpoint_revision
                )
            )
        end
    end

    reports = copy(D.reports)
    for res in results
        # Strip heavy nested decomposition objects before recording into reports to stay lean.
        lean_details = if haskey(res.details, :alt_decomposition)
            (; (k => v for (k, v) in pairs(res.details) if k !== :alt_decomposition)...)
        elseif haskey(res.details, :fresh_witness)
            (; (k => v for (k, v) in pairs(res.details) if k !== :fresh_witness)...)
        else
            res.details
        end
        push!(
            reports, (;
                stage = :cross_check, kind = res.kind, dimension = res.dimension,
                passed = res.passed, severity = res.severity, summary = res.summary,
                details = lean_details, extra_paths = res.extra_paths,
            )
        )
    end
    D_new = NumericalIrreducibleDecomposition(D.system, copy(D.sets), copy(D.components), reports, D.seed)
    passed = all(r -> r.passed || r.severity === :skipped, results)
    extra_paths = sum(r -> r.extra_paths, results; init = 0)
    DecompositionUpdate(
        (;
            operation = :cross_check, decomposition = D_new, passed, results,
            extra_paths,
        )
    )
end

##########################################################################
## Automatic Budgeted Repair Loop
##########################################################################

function _merge_missing_witness_points(
        D::NumericalIrreducibleDecomposition, d::Int,
        source_W::WitnessSet, pts_on_source::Vector{_Point};
        seed::UInt64, workers::Int, checkpoints, checkpoint_revision::Int
    )
    isempty(pts_on_source) && return D, false, nothing
    sets = copy(D.sets)
    ws_idx = findfirst(W -> dim(W) == d, sets)
    if isnothing(ws_idx)
        # Entire dimension d was missed: adopt the source witness set at dim d!
        W_sub = if length(pts_on_source) == degree(source_W)
            source_W
        else
            square = isnothing(source_W.square) ? nothing : source_W.square.system
            _checked_set(
                D.system, source_W.support, source_W.slice, pts_on_source;
                coverage = :numerical, workers, square
            )
        end
        push!(sets, W_sub)
        D_ext = NumericalIrreducibleDecomposition(D.system, sets, copy(D.components), copy(D.reports), D.seed)
        return D_ext, true, length(sets)
    end
    W_dst = sets[ws_idx]
    if d == 0
        V_ext = _recovered_witness(W_dst, [W_dst.points; pts_on_source]; workers)
        if !isnothing(V_ext) && degree(V_ext) > degree(W_dst)
            sets[ws_idx] = V_ext
            return NumericalIrreducibleDecomposition(D.system, sets, copy(D.components), copy(D.reports), D.seed),
                true, ws_idx
        end
        return D, false, ws_idx
    end
    # Positive dimension: transport missing points from source_W.slice to W_dst.slice!
    W_src_sub = try
        if length(pts_on_source) == degree(source_W)
            source_W
        else
            square = isnothing(source_W.square) ? nothing : source_W.square.system
            _checked_set(
                D.system, source_W.support, source_W.slice, pts_on_source;
                coverage = :numerical, workers, square
            )
        end
    catch
        nothing
    end
    isnothing(W_src_sub) && return D, false, ws_idx
    moved, ok = try
        _transport(W_src_sub, W_dst.slice; seed, workers, checkpoints, checkpoint_revision)
    catch
        (_Point[], false)
    end
    isempty(moved) && return D, false, ws_idx
    V_ext = _recovered_witness(W_dst, [W_dst.points; moved]; workers)
    if !isnothing(V_ext) && degree(V_ext) > degree(W_dst)
        sets[ws_idx] = V_ext
        return NumericalIrreducibleDecomposition(D.system, sets, copy(D.components), copy(D.reports), D.seed),
            true, ws_idx
    end
    return D, false, ws_idx
end

function _reconcile_cross_checks(
        D::NumericalIrreducibleDecomposition, xcs::Vector{CrossCheckResult},
        round::Int, seed::UInt64, workers::Int, checkpoints, checkpoint_revision::Int, trace_tol::Real
    )
    steps = RepairStep[]
    D_cur = D
    ws_to_refine = Set{Int}()

    for (xi, xc) in enumerate(xcs)
        (xc.passed || xc.severity === :skipped) && continue
        s_x = xor(seed, UInt64(round * 31 + xi) * 0x9e3779b97f4a7c15)
        if xc.kind === :fresh_slice_count && haskey(xc.details, :fresh_witness) &&
                haskey(xc.details, :missed_points) && !isnothing(xc.dimension)
            d = xc.dimension
            D_next, merged, ws_idx = _merge_missing_witness_points(
                D_cur, d,
                xc.details.fresh_witness, xc.details.missed_points;
                seed = s_x, workers, checkpoints, checkpoint_revision
            )
            if merged
                D_cur = D_next
                !isnothing(ws_idx) && push!(ws_to_refine, ws_idx)
                push!(
                    steps, RepairStep(
                        round, :missed_witnesses, :adopt_fresh_slice, nothing, ws_idx, true,
                        "merged $(length(xc.details.missed_points)) missed witness point(s) at dim=$d from fresh slice"
                    )
                )
            else
                push!(
                    steps, RepairStep(
                        round, :missed_witnesses, :adopt_fresh_slice, nothing, ws_idx, false,
                        "could not transport/merge missed witnesses at dim=$d"
                    )
                )
            end
        elseif xc.kind === :alternate_method && haskey(xc.details, :comparison) &&
                haskey(xc.details, :alt_decomposition)
            cmp = xc.details.comparison
            D2 = xc.details.alt_decomposition
            comps2 = components(D2)
            # 1. Adopt components present only in D2
            for (d, idx2) in cmp.only_in_second
                C2 = comps2[idx2]
                D_next, merged, ws_idx = _merge_missing_witness_points(
                    D_cur, d, C2, C2.points;
                    seed = xor(s_x, UInt64(idx2) * 0x517cc1b7), workers, checkpoints, checkpoint_revision
                )
                if merged
                    D_cur = D_next
                    !isnothing(ws_idx) && push!(ws_to_refine, ws_idx)
                    push!(
                        steps, RepairStep(
                            round, :missed_component, :adopt_alt_component, nothing, ws_idx, true,
                            "adopted missed dim=$d deg=$(degree(C2)) component from :$(xc.details.alt_method)"
                        )
                    )
                else
                    push!(
                        steps, RepairStep(
                            round, :missed_component, :adopt_alt_component, nothing, ws_idx, false,
                            "could not transport missed dim=$d component from :$(xc.details.alt_method)"
                        )
                    )
                end
            end
            # 2. Re-partition witness sets where D1 fused components that D2 split
            for sm in cmp.splits_or_merges
                sm.relation === :split_in_second || continue
                ws_idx = findfirst(W -> dim(W) == sm.dimension, D_cur.sets)
                !isnothing(ws_idx) && push!(ws_to_refine, ws_idx)
            end
        elseif xc.kind in (:degree_slice, :component_groups) && haskey(xc.details, :witness_set)
            push!(ws_to_refine, xc.details.witness_set)
        elseif xc.kind === :overdetermined_dd && haskey(xc.details, :witness_set)
            ws_i = xc.details.witness_set
            ref = refine_partition(
                D_cur, ws_i; more_loops = 20, recover_missing = false,
                certify_merges = false, confirm_overdetermined = true,
                seed = s_x, workers, checkpoints, checkpoint_revision, trace_tol
            )
            D_cur = ref.decomposition
            push!(
                steps, RepairStep(
                    round, :overdetermined_dd, :refine_partition, nothing, ws_i,
                    !isempty(ref.refined_sets), "re-confirmed overdetermined roots on witness set $ws_i"
                )
            )
        end
    end

    for ws_i in sort!(collect(ws_to_refine))
        1 <= ws_i <= length(D_cur.sets) || continue
        ref = refine_partition(
            D_cur, ws_i; more_loops = 40, recover_missing = true,
            certify_merges = true, combinatorial_trace = true,
            seed = xor(seed, UInt64(round * 97 + ws_i)), workers, checkpoints,
            checkpoint_revision, trace_tol
        )
        # Always accept rebuilt components if sets grew (even if old_info was missing)
        D_cur = ref.decomposition
        push!(
            steps, RepairStep(
                round, :cross_check_repartition, :refine_partition, nothing, ws_i,
                !isempty(ref.refined_sets) || ref.recovered_witnesses > 0,
                "refined partition for witness set $ws_i (recovered=$(ref.recovered_witnesses))"
            )
        )
    end
    return D_cur, steps
end

_finding_priority(f::AuditFinding) =
    f.severity === :contradiction ? 1 :
    f.severity === :loss ? 2 :
    f.severity === :unexplained ? 3 : 4

"""
    repair_decomposition(D; options...)

Tries to repair the problems found by `audit`. For this, `retrack`, `resolve_singular`,
`refine_partition` and `retry_stage` are called until the status is `:clean`, there is no further improvement, or the maximal number of rounds is reached.
The decomposition `D` is not changed. Returns a `RepairReport`.

### Options

* `max_rounds = 3`: the maximal number of rounds.
* `upgrade_weak = false`: if `true`, components for which fewer tests were performed are also considered.
* `cross_checks = CrossCheckResult[]`: results of `cross_check`. If a test has failed, the corresponding components are also repaired.
* `trace_tol = 1e-6`: the tolerance for the trace test.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results.
"""
Base.@nospecializeinfer function repair_decomposition(
        D::NumericalIrreducibleDecomposition;
        max_rounds::Int = 3, upgrade_weak::Bool = false,
        cross_checks::Vector{CrossCheckResult} = CrossCheckResult[],
        seed::Union{Nothing, Integer} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        trace_tol::Real = 1.0e-6
    )
    base_seed = isnothing(seed) ? xor(D.seed, 0xe9b5dba5b5c0fbcf) : UInt64(seed)
    _repair_decomposition_impl(
        D, max_rounds, upgrade_weak, cross_checks, base_seed, workers,
        checkpoints, checkpoint_revision, Float64(trace_tol)
    )
end

Base.@nospecializeinfer @noinline function _repair_decomposition_impl(
        D::NumericalIrreducibleDecomposition,
        max_rounds::Int, upgrade_weak::Bool, cross_checks::Vector{CrossCheckResult},
        base_seed::UInt64, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        trace_tol::Float64
    )
    max_rounds >= 1 || throw(ArgumentError("max_rounds must be >= 1"))
    D_cur = D
    aud_init = audit(D_cur)
    steps = RepairStep[]
    rounds_run = 0
    pending_xcs = copy(cross_checks)

    for round in 1:max_rounds
        rounds_run = round
        round_improved = false
        s_r = xor(base_seed, UInt64(round) * 0x3956c25b59f111f1)

        # First reconcile any failed cross-checks passed in (once, on round 1).
        if !isempty(pending_xcs)
            D_cur, xc_steps = _reconcile_cross_checks(
                D_cur, pending_xcs, round, s_r,
                workers, checkpoints, checkpoint_revision, trace_tol
            )
            append!(steps, xc_steps)
            round_improved |= any(s -> s.improved, xc_steps)
            empty!(pending_xcs)
        end

        aud = audit(D_cur)
        actionable = AuditFinding[
            f for f in aud.findings if
                f.severity in (:contradiction, :loss, :unexplained) ||
                (upgrade_weak && f.severity === :weak_evidence)
        ]
        if isempty(actionable) && aud.status === :clean
            break
        end
        sort!(actionable; by = _finding_priority)

        tried = Set{Tuple{Symbol, Any, Any}}()
        repartition_sets = Set{Int}()
        for (fi, f) in enumerate(actionable)
            key = (f.kind, f.stage_id, f.witness_set_index)
            key in tried && continue
            push!(tried, key)
            s_f = xor(s_r, UInt64(fi) * 0x923f82a4af194f9b)

            if f.kind in (:torn_containment, :grey_zone_split) && !isnothing(f.stage_id)
                res = try
                    retry_stage(
                        D_cur, f.stage_id; action = :recheck_containment,
                        seed = s_f, workers, checkpoints, checkpoint_revision, trace_tol
                    )
                catch
                    nothing
                end
                imp = !isnothing(res) && res.improved
                imp && (D_cur = res.decomposition)
                round_improved |= imp
                push!(
                    steps, RepairStep(
                        round, f.kind, :retry_stage, f.stage_id, nothing, imp,
                        imp ? "re-classified containment/split cleanly" : "recheck did not resolve $(f.kind)"
                    )
                )

            elseif f.kind === :duplicate_collision && !isnothing(f.stage_id)
                rt = try
                    retrack(
                        D_cur, f.stage_id, f.path_indices; certified = true,
                        seed = s_f, workers, checkpoints, checkpoint_revision
                    )
                catch
                    nothing
                end
                imp = !isnothing(rt) && !isempty(rt.recovered)
                if imp
                    D_cur = rt.decomposition
                    if !isempty(D_cur.components) && !isempty(rt.new_points) && !isnothing(f.dimension)
                        ws_i = findfirst(W -> dim(W) == f.dimension, D_cur.sets)
                        !isnothing(ws_i) && push!(repartition_sets, ws_i)
                    end
                end
                round_improved |= imp
                push!(
                    steps, RepairStep(
                        round, f.kind, :retrack, f.stage_id, nothing, imp,
                        imp ? "certified retrack recovered $(length(rt.recovered)) colliding path(s)" :
                            "colliding path(s) could not be recovered"
                    )
                )

            elseif f.kind === :failed_paths && !isnothing(f.stage_id)
                cert_mode = f.stage in (:u_regeneration, :regeneration, :prepare, :cascade)
                rt = try
                    retrack(
                        D_cur, f.stage_id, isempty(f.path_indices) ? nothing : f.path_indices;
                        certified = cert_mode, profile = :thorough, scaling = :none,
                        seed = s_f, workers, checkpoints, checkpoint_revision
                    )
                catch
                    nothing
                end
                if !isnothing(rt) && !isempty(rt.recovered)
                    D_cur = rt.decomposition
                    round_improved = true
                    if !isempty(D_cur.components) && !isempty(rt.new_points) && !isnothing(f.dimension)
                        ws_i = findfirst(W -> dim(W) == f.dimension, D_cur.sets)
                        !isnothing(ws_i) && push!(repartition_sets, ws_i)
                    end
                    push!(
                        steps, RepairStep(
                            round, f.kind, :retrack, f.stage_id, nothing, true,
                            "retrack recovered $(length(rt.recovered)) failed path(s)"
                        )
                    )
                else
                    rs = try
                        retry_stage(
                            D_cur, f.stage_id; action = :auto,
                            seed = xor(s_f, 0xab1c5ed5da6d8118), workers, checkpoints,
                            checkpoint_revision, trace_tol
                        )
                    catch
                        nothing
                    end
                    imp = !isnothing(rs) && rs.improved
                    imp && (D_cur = rs.decomposition)
                    round_improved |= imp
                    push!(
                        steps, RepairStep(
                            round, f.kind, :retry_stage, f.stage_id, nothing, imp,
                            imp ? "stage retry improved $(f.stage) [$(f.stage_id)]" :
                                "neither retrack nor stage retry recovered failed paths"
                        )
                    )
                end

            elseif f.kind === :unconfirmed_infinity && !isnothing(f.stage_id)
                rt = try
                    retrack(
                        D_cur, f.stage_id, f.path_indices; certified = false,
                        profile = :thorough, scaling = :none, seed = s_f,
                        workers, checkpoints, checkpoint_revision
                    )
                catch
                    nothing
                end
                imp = !isnothing(rt) && !isempty(rt.recovered)
                imp && (D_cur = rt.decomposition)
                round_improved |= imp
                push!(
                    steps, RepairStep(
                        round, f.kind, :retrack, f.stage_id, nothing, imp,
                        imp ? "unscaled thorough retrack resolved $(length(rt.recovered)) unconfirmed infinite path(s)" :
                            "unconfirmed infinite path(s) remained unresolved"
                    )
                )

            elseif f.kind === :unexplained_singular && !isnothing(f.stage_id)
                rs = try
                    resolve_singular(
                        D_cur, f.stage_id; max_forward_degree = 64,
                        use_lvz = true, dd_ldt = true, seed = s_f,
                        workers, checkpoints, checkpoint_revision
                    )
                catch
                    nothing
                end
                imp = !isnothing(rs) && (rs.higher_dimensional > 0 || rs.deflated > 0)
                imp && (D_cur = rs.decomposition)
                round_improved |= imp
                push!(
                    steps, RepairStep(
                        round, f.kind, :resolve_singular, f.stage_id, nothing, imp,
                        imp ? "resolved $(rs.higher_dimensional) higher-dim and $(rs.deflated) deflated singular path(s)" :
                            "singular cluster(s) remained unresolved"
                    )
                )

            elseif f.kind in (:trace_inconclusive, :trace_union, :unverified_merge)
                ws_i = f.witness_set_index
                if !isnothing(ws_i) && 1 <= ws_i <= length(D_cur.sets)
                    comb = f.kind === :trace_inconclusive
                    ref = try
                        refine_partition(
                            D_cur, ws_i; more_loops = 40, recover_missing = true,
                            certify_merges = true, combinatorial_trace = comb,
                            seed = s_f, workers, checkpoints, checkpoint_revision, trace_tol
                        )
                    catch
                        nothing
                    end
                    imp = !isnothing(ref) && (!isempty(ref.refined_sets) || ref.recovered_witnesses > 0)
                    imp && (D_cur = ref.decomposition)
                    round_improved |= imp
                    push!(
                        steps, RepairStep(
                            round, f.kind, :refine_partition, f.stage_id, ws_i, imp,
                            imp ? "refined witness set $ws_i (recovered=$(ref.recovered_witnesses))" :
                                "partition refinement made no further progress on witness set $ws_i"
                        )
                    )
                end

            elseif f.kind === :overdetermined_uncertified && upgrade_weak
                ws_i = f.witness_set_index
                if !isnothing(ws_i) && 1 <= ws_i <= length(D_cur.sets)
                    # Only run if not already confirmed in DD on this witness set
                    already_od = any(
                        r -> r.stage === :overdet_confirmation &&
                            get(r, :witness_set, 0) == ws_i && all(==(:confirmed_dd), r.verdicts), D_cur.reports
                    )
                    if !already_od
                        ref = try
                            refine_partition(
                                D_cur, ws_i; more_loops = 15, recover_missing = false,
                                certify_merges = false, confirm_overdetermined = true,
                                seed = s_f, workers, checkpoints, checkpoint_revision, trace_tol
                            )
                        catch
                            nothing
                        end
                        if !isnothing(ref)
                            D_cur = ref.decomposition
                            round_improved = true
                            push!(
                                steps, RepairStep(
                                    round, f.kind, :refine_partition, nothing, ws_i, true,
                                    "confirmed overdetermined roots in DD + 2nd squaring on witness set $ws_i"
                                )
                            )
                        end
                    end
                end
            end
        end

        for ws_i in sort!(collect(repartition_sets))
            1 <= ws_i <= length(D_cur.sets) || continue
            ref = refine_partition(
                D_cur, ws_i; more_loops = 30, recover_missing = true,
                certify_merges = true, seed = xor(s_r, UInt64(ws_i) * 0xd807aa98a3030242),
                workers, checkpoints, checkpoint_revision, trace_tol
            )
            D_cur = ref.decomposition
        end

        round_improved || break
    end

    aud_final = audit(D_cur)
    RepairReport(aud_init.status, aud_final.status, rounds_run, steps, D_cur, aud_final)
end

##########################################################################
## Verification Profiles & Unified Entrypoint
##########################################################################

function _profile_settings(level::Symbol)
    if level === :standard
        return (;
            max_rounds = 2, upgrade_weak = false,
            checks = (:overdetermined_dd, :degree_slice),
        )
    elseif level === :thorough
        return (;
            max_rounds = 3, upgrade_weak = true,
            checks = (:overdetermined_dd, :degree_slice, :component_groups, :fresh_slice_count),
        )
    elseif level === :paranoid
        return (;
            max_rounds = 4, upgrade_weak = true,
            checks = (:overdetermined_dd, :degree_slice, :component_groups, :alternate_method),
        )
    end
    throw(ArgumentError("unknown verification level :$level; expected :standard, :thorough, or :paranoid"))
end

"""
    verify_decomposition(D; options...)

Checks the numerical irreducible decomposition `D` with `audit`, repairs it with `repair_decomposition` if necessary, and performs further tests with `cross_check`.
If one of the tests fails, it is tried to repair the decomposition again. Returns a `VerificationReport`.

### Options

* `level = :thorough`: determines which tests are performed. Possible values are
  - `:standard`: the tests `:overdetermined_dd` and `:degree_slice`.
  - `:thorough`: also the tests `:component_groups` and `:fresh_slice_count`. Moreover, `upgrade_weak = true` is used in the repair.
  - `:paranoid`: as `:thorough`, but with the test `:alternate_method` instead of `:fresh_slice_count`. This computes a second decomposition.
* `max_rounds = nothing`: the maximal number of rounds in the repair. By default, this is 2, 3 or 4, depending on the level.
* `max_slice_paths = 512`, `max_alt_paths = typemax(Int)`, `alt_method = nothing`, `nloops = 15` and `trace_tol = 1e-6`: see `cross_check`.
* `seed = nothing`: the random seed. By default, it is derived from the seed of `D`.
* `threading = true`: enable multi-threading.
* `checkpoints = nothing` and `checkpoint_revision = 1`: store intermediate results.
"""
Base.@nospecializeinfer function verify_decomposition(
        D::NumericalIrreducibleDecomposition;
        level::Symbol = :thorough,
        max_rounds::Union{Nothing, Int} = nothing,
        max_slice_paths::Int = 512,
        max_alt_paths::Integer = typemax(Int),
        nloops::Int = 15,
        trace_tol::Real = 1.0e-6,
        seed::Union{Nothing, Integer} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing),
        checkpoint_revision::Int = 1,
        @nospecialize(alt_method::Union{Nothing, Symbol} = nothing)
    )
    mr = isnothing(max_rounds) ? -1 : max_rounds
    base_seed = isnothing(seed) ? xor(D.seed, 0x12835b0145706fbe) : UInt64(seed)
    _verify_decomposition_impl(
        D, level, mr, max_slice_paths, Int(max_alt_paths), nloops,
        Float64(trace_tol), base_seed, workers, checkpoints, checkpoint_revision, alt_method
    )
end

Base.@nospecializeinfer @noinline function _verify_decomposition_impl(
        D::NumericalIrreducibleDecomposition,
        level::Symbol, max_rounds_raw::Int, max_slice_paths::Int, max_alt_paths::Int,
        nloops::Int, trace_tol::Float64, base_seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int,
        @nospecialize(alt_method::Union{Nothing, Symbol})
    )
    prof = _profile_settings(level)
    rounds = max_rounds_raw < 0 ? prof.max_rounds : max_rounds_raw

    D_cur = D
    all_steps = RepairStep[]
    extra_paths = 0

    # Phase A: Pre-check audit & surgical repair
    aud0 = audit(D_cur)
    need_pre = aud0.status !== :clean ||
        (prof.upgrade_weak && any(f -> f.severity === :weak_evidence, aud0.findings))
    if need_pre
        rep1 = repair_decomposition(
            D_cur; max_rounds = rounds, upgrade_weak = prof.upgrade_weak,
            seed = xor(base_seed, 0x243185be4ee4b28c), workers, checkpoints,
            checkpoint_revision, trace_tol
        )
        D_cur = rep1.decomposition
        append!(all_steps, rep1.steps)
    end

    # Phase B: Independent cross-checks
    xc1 = cross_check(
        D_cur; checks = prof.checks, seed = xor(base_seed, 0x550c7dc3d5ffb4e2),
        workers, trace_tol, nloops, max_slice_paths, max_alt_paths, alt_method,
        checkpoints, checkpoint_revision
    )
    D_cur = xc1.decomposition
    extra_paths += xc1.extra_paths
    final_xc = copy(xc1.results)

    # Phase C: If any non-skipped cross-check failed, attempt targeted reconciliation + re-verify
    failed_xc = CrossCheckResult[c for c in xc1.results if !c.passed && c.severity !== :skipped]
    if !isempty(failed_xc)
        rep2 = repair_decomposition(
            D_cur; max_rounds = max(1, rounds - 1),
            upgrade_weak = prof.upgrade_weak, cross_checks = failed_xc,
            seed = xor(base_seed, 0x72be5d74f27b896f), workers, checkpoints,
            checkpoint_revision, trace_tol
        )
        append!(all_steps, rep2.steps)
        if any(s -> s.improved, rep2.steps)
            D_cur = rep2.decomposition
            recheck_kinds = Tuple(unique(c.kind for c in failed_xc))
            xc2 = cross_check(
                D_cur; checks = recheck_kinds,
                seed = xor(base_seed, 0x80deb1fe3b1696b1), workers, trace_tol, nloops,
                max_slice_paths, max_alt_paths, alt_method, checkpoints, checkpoint_revision
            )
            D_cur = xc2.decomposition
            extra_paths += xc2.extra_paths
            # Replace superseded check entries for the re-checked kinds
            rechecked_set = Set(recheck_kinds)
            final_xc = CrossCheckResult[c for c in final_xc if !(c.kind in rechecked_set)]
            append!(final_xc, xc2.results)
        end
    end

    final_aud = audit(D_cur)
    has_contradiction = final_aud.status === :contradiction ||
        any(c -> !c.passed && c.severity === :contradiction, final_xc)
    has_unresolved = final_aud.status !== :clean ||
        any(c -> !c.passed && c.severity !== :skipped, final_xc)
    repaired = any(s -> s.improved, all_steps)

    status = has_contradiction ? :contradiction :
        has_unresolved ? :needs_resolution :
        repaired ? :repaired_and_verified : :verified

    VerificationReport(
        status, final_aud.evidence_level, level, D_cur, final_aud,
        all_steps, final_xc, extra_paths
    )
end
