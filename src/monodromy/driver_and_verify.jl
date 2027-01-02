##########################################################################
## High-Level `monodromy_solve` Driver & Downstream `solve` / `Solver` / `certify` Hooks
##########################################################################

function _to_monodromy_system(F)
    F isa ModelKit.System && return ModelKit.InterpretedSystem(F)
    return F
end

function _validate_monodromy_system(F)
    m, n = size(F)
    if m < n
        k = n - m
        throw(
            ArgumentError(
                "the system has $m equations and $n variables, thus its fibers are " *
                    "not finite. To intersect with linear subspaces, pass `dim = $k` or `codim = $m`"
            )
        )
    end
    k = ModelKit.nparameters(F)
    k > 0 || throw(
        ArgumentError(
            "monodromy_solve requires a parameterized system (nparameters(F) > 0), or pass `dim` / `codim` for LinearSubspace slicing"
        )
    )
    return (m, n, k)
end

# Expand orbit representatives into full fiber points at `p` under `G::SymmetryGroup`.
function _expand_orbits_at(
        F_sys,
        reps::Vector{Vector{ComplexF64}},
        p::Vector{ComplexF64},
        G::SymmetryGroup,
    )
    n = length(first(reps))
    csys = certifiable(F_sys)
    mode = csys !== nothing ? :certified : :kantorovich
    real_sys = csys !== nothing && is_real_cert_system(csys, p)
    pool = FiberPool(n, p; mode, cert_level = :mild, auto_escalate_arb = true, real_system = real_sys)
    cc = csys === nothing ? nothing : certify_cache(csys)
    dc = DuplicateCache(F_sys)
    cand_buf = Int[]
    for x in reps
        _ensure_scale!(pool, x)
        hit = _fast_match_orbit(pool, x, 1.0e-12)
        hit > 0 && continue
        prep = _prepare_candidate(
            pool.mode, pool.cert_level, pool.auto_escalate_arb, pool.real_system,
            pool.scale, pool.scale_init, cc, dc, x, nothing, p; pre_refined = false,
        )
        verdict, oid, _ = _commit_candidate!(pool, prep, 0, cc, cand_buf)
        if verdict === :new
            _close_orbit!(pool, oid, G, F_sys, cc, dc, cand_buf, nothing)
        end
    end
    return pool.points
end

function _result_starts_for_solve(R::MonodromyResult, expand_orbits::Bool)
    R.symmetry === nothing && return R.solutions
    expand_orbits || return R.orbit_representatives
    R.expand_orbits && return R.solutions
    isempty(R.orbit_representatives) && return Vector{ComplexF64}[]
    return _expand_orbits_at(
        R.system, R.orbit_representatives, Vector{ComplexF64}(R.parameters),
        R.symmetry
    )
end

# Validate and refine one user-supplied start at `p0`.
@inline function _validate_one_start(cc, dc::DuplicateCache, s, p0::Vector{ComplexF64})
    x = Vector{ComplexF64}(s)
    all(isfinite, x) || return nothing
    # A coordinate that is zero up to the accuracy of the start is not a scale.
    floor_w = 1.0e-4 * maximum(abs, x; init = 0.0)
    w = Float64[(abs(xi) > 1.0e-12 ? max(abs(xi), floor_w) : 1.0) for xi in x]
    # Reject points that are far from a zero or off-variety before Newton can jump elsewhere
    jacobian_lu!(dc, x, p0) || return nothing
    LinearAlgebra.ldiv!(dc.Δ, dc.LU, dc.u)
    nrm0 = wnorm(dc.Δ, w)
    (all(isfinite, dc.Δ) && nrm0 < 1.0e-2) || return nothing
    if size(dc.U, 1) > size(dc.U, 2) &&
            !LA.overdet_consistent_step(dc.U, dc.u, dc.LU, w, nrm0, 1.0e-2; endpoint = false)
        return nothing
    end
    if cc !== nothing
        x_ref = copy(x)
        if refine!(cc, x_ref, p0)
            dd_residual!(cc, x_ref, p0)
            LinearAlgebra.ldiv!(cc.Δ, cc.LU, cc.u)
            nrm_r = wnorm(cc.Δ, w)
            if all(isfinite, cc.Δ) && nrm_r < 1.0e-8 &&
                    (
                    size(cc.U, 1) == size(cc.U, 2) ||
                        LA.overdet_consistent_step(cc.U, cc.u, cc.LU, w, nrm_r, 1.0e-8; endpoint = true)
                )
                return x_ref
            end
        end
    end
    x_ref = copy(x)
    est = newton_estimate!(dc, x_ref, p0, w; refine = 4)
    return is_converged(est) ? x_ref : nothing
end

@noinline function _validate_starts_parallel(
        F_sys,
        csys,
        starts::AbstractVector{<:AbstractVector{<:Number}},
        p0::Vector{ComplexF64},
        nw::Int,
        ns::Int,
    )::Vector{Vector{ComplexF64}}
    Fs = [k == 1 ? F_sys : worker_system(F_sys) for k in 1:nw]
    ccs = csys === nothing ? fill(nothing, nw) :
        make_certify_caches([certifiable(Fw) for Fw in Fs], nw)
    dcs = [DuplicateCache(Fw) for Fw in Fs]
    work = [(ccs[k], dcs[k]) for k in 1:nw]
    slots = Vector{Union{Nothing, Vector{ComplexF64}}}(nothing, ns)
    each_path(work, ns) do wd, i
        slots[i] = _validate_one_start(wd[1], wd[2], starts[i], p0)
    end
    valid = Vector{ComplexF64}[]
    sizehint!(valid, ns)
    for v in slots
        v === nothing || push!(valid, v)
    end
    return valid
end

# Validate and refine user-supplied starts at `p0` before entering monodromy.
function _validate_and_refine_starts(
        F_sys,
        starts::AbstractVector{<:AbstractVector{<:Number}},
        p0::Vector{ComplexF64},
        check_starts::Bool,
        workers::Int = 1,
    )
    _, n = size(F_sys)
    ns = length(starts)
    if !check_starts
        valid = Vector{ComplexF64}[]
        sizehint!(valid, ns)
        for s in starts
            length(s) == n || throw(
                DimensionMismatch(
                    "expected start solution of length $n, got $(length(s))"
                )
            )
            v = Vector{ComplexF64}(s)
            all(isfinite, v) && push!(valid, v)
        end
        return valid
    end
    for s in starts
        length(s) == n || throw(
            DimensionMismatch(
                "expected start solution of length $n, got $(length(s))"
            )
        )
    end
    csys = certifiable(F_sys)
    nw = max(1, min(workers, Threads.nthreads(:default), ns))
    if nw > 1 && ns >= 256
        return Base.inferencebarrier(_validate_starts_parallel)(
            F_sys, csys, starts, p0, nw, ns
        )::Vector{Vector{ComplexF64}}
    end
    cc = csys === nothing ? nothing : certify_cache(csys)
    dc = DuplicateCache(F_sys)
    valid = Vector{ComplexF64}[]
    sizehint!(valid, ns)
    for s in starts
        v = _validate_one_start(cc, dc, s, p0)
        v === nothing || push!(valid, v)
    end
    return valid
end

# Seed node 1's `FiberPool` with initial core start points (and close symmetry orbits if active).
function _seed_initial_pool!(
        G::MonodromyGraph,
        starts_core::Vector{Vector{ComplexF64}},
        F_core,
        opts::MonodromyOptions,
        stats::MonodromyStatistics,
        lift_ctx::Union{Nothing, _SymmetryLiftCtx, _ClassLift},
    )
    pool = G.nodes[1].pool
    stats.duplicate_check = opts.comparison isa _ClassComparison ? :class :
        !isnothing(opts.comparison) ? :distance :
        pool.mode !== :certified ? :kantorovich :
        pool.auto_escalate_arb ? :certified : :hybrid
    csys = certifiable(F_core)
    cc = (pool.mode === :certified && csys !== nothing) ? certify_cache(csys) : nothing
    dc = DuplicateCache(F_core)
    cand_buf = Int[]
    for x in starts_core
        _ensure_scale!(pool, x)
        hit = _fast_match_orbit(pool, x, 1.0e-12)
        hit > 0 && continue
        prep = _prepare_candidate(
            pool.mode, pool.cert_level, pool.auto_escalate_arb, pool.real_system,
            pool.scale, pool.scale_init, cc, dc, x, nothing, pool.p; pre_refined = false,
        )
        stats.krawczyk_certifications += prep.krawczyk_calls
        stats.arb_escalations += prep.arb_calls
        verdict, oid, extra_arb = _commit_candidate!(pool, prep, 0, cc, cand_buf, opts.comparison, lift_ctx)
        verdict === :rejected && prep.krawczyk_calls > 0 && (stats.discarded_uncertified += 1)
        stats.arb_escalations += extra_arb
        if verdict === :new
            pool.arrivals[pool.orbit_rep_point[oid]] = (copy(x), nothing)
            if opts.symmetry !== nothing
                _, kc_sym, ac_sym = Base.inferencebarrier(_close_orbit!)(
                    pool, oid, opts.symmetry,
                    F_core, cc, dc, cand_buf, lift_ctx
                )::Tuple{Int, Int, Int}
                stats.krawczyk_certifications += kc_sym
                stats.arb_escalations += ac_sym
            end
            _notify_new_orbit!(G, 1, oid, 0)
        end
    end
    if opts.conjugation && pool.real_system && _target_reached(G, opts) == 0
        # Insert all supplied starts first. Count only genuinely new images.
        for oid in 1:_pool_norbits(pool)
            Base.inferencebarrier(_insert_conjugate!)(G, 1, oid, 0, F_core, opts, stats, cc, dc, cand_buf, lift_ctx)
        end
    end
    return _pool_norbits(pool)
end

# Pool insertion can decide a pair with temporary, tighter enclosures. The
# returned certificates must themselves prove distinctness. Refine only the
# overlapping pairs and require proof that each new box refers to the same root.
function _tighten_monodromy_pairs(C::CertificationResult, F, p, stats)
    distinctness_proven(C) && return C
    csys = certifiable(F)
    cc = certify_cache(csys)
    real_system = is_real_cert_system(csys, p)
    cs = copy(C.certificates)
    ids = BitSet(i for pair in C.undecided for i in pair)
    for i in ids
        old = cs[i]
        refined = _refine_monodromy_certificate(
            cc, old, p, i,
            max(512, old.precision + 64), real_system
        )
        stats.arb_escalations += 1
        if is_certified(refined) && certificate_relation(refined, old) === :same
            cs[i] = refined
        end
    end
    return CertificationResult(cs, distinct_classes(cs)...)
end

Base.@nospecializeinfer @noinline function _lift_monodromy_sols_and_cert(
        @nospecialize(F_orig),
        plan::TornPlan, G::MonodromyGraph, sols::Vector{Vector{ComplexF64}},
        cert::Union{Nothing, CertificationResult}, p_win::Vector{ComplexF64},
        stats::MonodromyStatistics
    )
    t_l0 = time()
    torn = plan.torn
    core_idx = torn.core_var_indices
    n_full = length(torn.original.variables)
    ev_dd = ModelKit.tapes(plan.F_lift.cache, Vector{ComplexDF64}).eval
    q_dd = ComplexDF64.(p_win)
    x_dd_buf = zeros(ComplexDF64, length(core_idx))
    out_dd_buf = zeros(ComplexDF64, n_full)
    sols_out = Vector{ComplexF64}[
        lift_point_dd(ev_dd, xc, core_idx, n_full, q_dd, x_dd_buf, out_dd_buf)
            for xc in sols
    ]
    cert_out = cert
    if cert_out !== nothing
        cert_lvl = G.auto_escalate_arb ? :full : G.cert_level
        cert_out = lift_certificates(
            cert_out, F_orig, plan.F_lift, torn, p_win,
            cert_lvl, ev_dd, q_dd, x_dd_buf, out_dd_buf
        )
        for (k, ck) in enumerate(cert_out.certificates)
            ck.certified && (sols_out[k] = copy(ck.solution))
        end
    end
    stats.seconds[:lift] += time() - t_l0
    sols_out, cert_out
end

Base.@nospecializeinfer @noinline function _transport_monodromy_return(
        @nospecialize(F_orig),
        G::MonodromyGraph, sols::Vector{Vector{ComplexF64}}, groups::Vector{Vector{Int}},
        p_win::Vector{ComplexF64}, p0_target::Vector{ComplexF64},
        stats::MonodromyStatistics, eff_workers::Int
    )
    p_out = copy(p0_target)
    t_tr = time()
    cert_mode = G.pool_mode === :certified ? (G.auto_escalate_arb ? :full : G.cert_level) : :none
    nstarts = length(sols)
    H_back = ParameterHomotopy(F_orig, p_win, p_out)
    R_back = solve(
        H_back, sols;
        targets = :regular, profile = :default, expected = nstarts,
        certify = cert_mode, verify = :none, endgame = nothing,
        workers = eff_workers, tearing = :none
    )
    stats.seconds[:track] += time() - t_tr
    stats.tracked_paths += nstarts
    stats.tracking_failures += count(!is_nonsingular, R_back.records)

    # A complete generic fiber can still lose paths or coalesce at the
    # requested parameters. Keep partial results, with consistent indices.
    records = nonsingular(R_back)
    sols_out = solution.(records)
    cert_out = R_back.certification
    groups_out = groups
    if length(sols_out) != nstarts
        accepted = BitSet(r.start for r in records)
        old_to_new = zeros(Int, nstarts)
        kept = Int[]
        ok_pos = 0
        for rec in R_back.records
            is_nonsingular(rec) || continue
            ok_pos += 1
            rec.start in accepted || continue
            push!(kept, ok_pos)
            old_to_new[rec.start] = length(kept)
        end
        groups_out = [Int[old_to_new[i] for i in grp if old_to_new[i] != 0] for grp in groups]
        filter!(!isempty, groups_out)
        if cert_out !== nothing && length(kept) != length(cert_out.certificates)
            cs = SolutionCertificate[
                reindex_certificate(cert_out.certificates[i], k)
                    for (k, i) in enumerate(kept)
            ]
            cert_out = CertificationResult(cs, distinct_classes(cs)...)
        end
    end
    p_out, sols_out, groups_out, cert_out, is_complete(R_back), records
end

# Assemble final solutions, orbits, and lifted certification from the winning node `win_nid`
# (transporting back to `p0` if seeded and recentered / completed at another vertex).
Base.@nospecializeinfer @noinline function _finalize_monodromy_result(
        @nospecialize(F_orig),
        plan::Union{Nothing, TornPlan},
        G::MonodromyGraph,
        win_nid::Int,
        status::Symbol,
        @nospecialize(opts::MonodromyOptions),
        stats::MonodromyStatistics,
        eff_workers::Int;
        seeded::Bool,
        p0_target::Union{Nothing, Vector{ComplexF64}},
        trace_err::Float64 = NaN,
    )::MonodromyResult
    win_pool = G.nodes[win_nid].pool
    p_win = copy(win_pool.p)
    need_transport = seeded && p0_target !== nothing && p_win != p0_target

    # Work in the same order as the pool, so path starts index the orbit groups.
    expand_here = opts.expand_orbits && opts.symmetry !== nothing
    ids = expand_here ? eachindex(win_pool.points) : win_pool.orbit_rep_point
    sols = Vector{ComplexF64}[copy(win_pool.points[i]) for i in ids]
    groups = expand_here ? copy.(win_pool.orbit_members) : [Int[i] for i in eachindex(sols)]
    cert = need_transport ? nothing :
        _pool_certification_result(win_pool, expand_here || opts.symmetry === nothing)

    # Reconstruct the original variables at the winning vertex. Even a safe linear
    # elimination can make the return path ill-conditioned in reduced coordinates.
    if plan !== nothing
        sols, cert = Base.inferencebarrier(_lift_monodromy_sols_and_cert)(
            F_orig, plan, G, sols, cert, p_win, stats
        )::Tuple{Vector{Vector{ComplexF64}}, Union{Nothing, CertificationResult}}
    end

    p_out = p_win
    return_ok = true
    if need_transport
        p_out, sols, groups, cert, return_ok, records = Base.inferencebarrier(_transport_monodromy_return)(
            F_orig, G, sols, groups, p_win, p0_target::Vector{ComplexF64}, stats, eff_workers
        )::Tuple{
            Vector{ComplexF64}, Vector{Vector{ComplexF64}}, Vector{Vector{Int}},
            Union{Nothing, CertificationResult}, Bool, Vector{PathResult},
        }
    else
        records = _monodromy_records(sols, ids, win_pool.arrivals)
    end
    # Lifting and transport can identify points that were distinct in the
    # discovery fiber. Apply the requested comparison at the returned points.
    comparison = opts.comparison
    if comparison !== nothing && (need_transport || plan !== nothing)
        kept = if comparison isa _ClassComparison
            _class_representatives(sols, p_out, comparison.same_class)
        else
            first.(
                point_groups(
                    sols; distance = comparison.distance,
                    triangle_inequality = comparison.triangle_inequality,
                    atol = comparison.atol, rtol = comparison.rtol
                )
            )
        end
        if length(kept) != length(sols)
            return_ok = false
            sols = sols[kept]
            records = records[kept]
            groups = [Int[i] for i in eachindex(sols)]
            if cert !== nothing
                cs = SolutionCertificate[
                    reindex_certificate(cert.certificates[i], k)
                        for (k, i) in enumerate(kept)
                ]
                cert = CertificationResult(cs, distinct_classes(cs)...)
            end
        end
    end
    if cert !== nothing && G.auto_escalate_arb && !distinctness_proven(cert)
        cert = Base.inferencebarrier(_tighten_monodromy_pairs)(cert, F_orig, p_out, stats)::CertificationResult
    end
    if G.pool_mode === :certified && (need_transport || G.auto_escalate_arb)
        return_ok &= cert !== nothing && distinctness_proven(cert) &&
            ndistinct_certified(cert) == length(sols)
    end
    if !return_ok && (
            status === :complete ||
                (opts.stopping in (:connected, :rounds) && status === :heuristic_stop)
        )
        status = need_transport ? :incomplete_return : :incomplete_certification
    end

    reps = Vector{ComplexF64}[sols[first(grp)] for grp in groups]
    perms = opts.record_permutations && return_ok ? _extract_permutations(G, win_nid) : Vector{Int}[]
    stats.trace_error = trace_err
    # With unequal orbit sizes, the target can be reached at a different
    # node from the one with the most orbits. Preserve NaN if unavailable.
    stats.estimated_solutions = max(stats.estimated_solutions, Float64(length(sols)))

    MonodromyResult(
        F_orig,
        sols,
        p_out,
        status,
        reps,
        groups,
        opts.symmetry,
        opts.expand_orbits,
        cert,
        perms,
        trace_err,
        stats,
        eff_workers,
        opts.seed,
        opts.tearing,
        records,
    )
end

# Eliminating only some of the coordinates in a permutation cycle turns a
# coordinate swap into an evaluated substitution. Cancellation can then split
# one orbit into multiple apparent representatives during discovery.
function _preserves_block_action(core_indices, symmetry)
    symmetry === nothing && return true
    kept = BitSet(core_indices)
    for g in symmetry.generators
        b = g isa _ChartSymmetryAction ? g.gen : g
        b isa BlockPermAction || continue
        for (src, dst) in zip(b.src, b.dst)
            (src in kept) == (dst in kept) || return false
        end
    end
    return true
end

Base.@nospecializeinfer function _monodromy_solve_impl(
        @nospecialize(F_in),
        @nospecialize(starts_in::Union{Nothing, AbstractVector{<:AbstractVector{<:Number}}}),
        @nospecialize(p0_in::Union{Nothing, AbstractVector});
        @nospecialize(opts::MonodromyOptions),
    )
    _monodromy_solve_core(F_in, starts_in, p0_in, opts)
end

Base.@nospecializeinfer @noinline function _recenter_monodromy_starts(
        @nospecialize(F_core),
        starts_core::Vector{Vector{ComplexF64}}, p0_vec::Vector{ComplexF64},
        @nospecialize(opts::MonodromyOptions), rng::Random.AbstractRNG,
        stats::MonodromyStatistics, eff_workers::Int
    )
    p_cand = _call_param_sampler(opts.parameter_sampler, rng, p0_vec)
    H_rec = ParameterHomotopy(F_core, p0_vec, p_cand)
    R_rec = solve(
        H_rec, starts_core;
        targets = :regular, profile = :default,
        certify = :none, verify = :none, endgame = nothing,
        workers = eff_workers, tearing = :none
    )
    moved = Vector{ComplexF64}[r.x for r in R_rec.records if is_nonsingular(r)]
    stats.tracked_paths += length(starts_core)
    if !isempty(moved)
        return p_cand, moved, true
    end
    copy(p0_vec), starts_core, false
end

Base.@nospecializeinfer @noinline function _prepare_seeded_monodromy_starts(
        @nospecialize(F_sys),
        @nospecialize(F_core),
        @nospecialize(csys_core),
        plan::Union{Nothing, TornPlan},
        @nospecialize(starts_in),
        @nospecialize(p0_in),
        k::Int,
        @nospecialize(opts::MonodromyOptions),
        rng::Random.AbstractRNG,
        stats::MonodromyStatistics,
        eff_workers::Int,
    )::Tuple{Bool, Vector{ComplexF64}, Vector{ComplexF64}, Vector{Vector{ComplexF64}}, Bool}
    p0_in === nothing && throw(ArgumentError("seeded monodromy_solve requires p₀"))
    length(p0_in) == k || throw(
        DimensionMismatch(
            "expected $k parameters, got $(length(p0_in))"
        )
    )
    p0_vec = Vector{ComplexF64}(p0_in)
    valid_full = _validate_and_refine_starts(F_sys, starts_in, p0_vec, opts.check_starts, eff_workers)
    isempty(valid_full) && return (false, p0_vec, ComplexF64[], Vector{ComplexF64}[], false)
    starts_core = if plan === nothing
        valid_full
    else
        core_idx = plan.torn.core_var_indices
        Vector{ComplexF64}[ComplexF64[s[j] for j in core_idx] for s in valid_full]
    end
    cc_core = csys_core === nothing ? nothing : certify_cache(csys_core)
    if _needs_base_recentering(csys_core, starts_core, p0_vec, cc_core; conjugation = opts.conjugation)
        p_base, starts_core, recentered = _recenter_monodromy_starts(
            F_core, starts_core, p0_vec, opts, rng, stats, eff_workers
        )
    else
        p_base = copy(p0_vec)
        recentered = false
    end
    (true, p0_vec, p_base, starts_core, recentered)
end

Base.@nospecializeinfer @noinline function _monodromy_solve_core(
        @nospecialize(F_in),
        @nospecialize(starts_in),
        @nospecialize(p0_in),
        @nospecialize(opts::MonodromyOptions),
    )
    t_total0 = time()
    F_sys = _to_monodromy_system(F_in)
    _, n, k = _validate_monodromy_system(F_sys)
    opts.comparison isa _ClassComparison &&
        Base.inferencebarrier(_check_class_dimension)(opts.comparison.same_class, n)

    if opts.trace_test === :always
        throw(
            ArgumentError(
                "in-loop trace_test = :always is only mathematically valid on generic LinearSubspace slices; " *
                    "for Vector parameter systems, leave trace_test = :auto / :never and call verify_completeness(R) post-hoc."
            )
        )
    end

    # Resolve certification mode
    csys_orig = certifiable(F_sys)
    if opts.certify in (:mild, :full) && csys_orig === nothing
        throw(
            ArgumentError(
                "certify = :$(opts.certify) needs an InterpretedSystem; pass certify = :none or :auto"
            )
        )
    end
    pool_mode, cert_level, auto_escalate_arb = _monodromy_pool_config(opts, csys_orig !== nothing)

    eff_workers = min(opts.workers, Threads.nthreads(:default))

    stats = MonodromyStatistics()
    rng = Random.Xoshiro(opts.seed)

    # Automatic Tier-1 DAG tearing (non-expanding constant-pivot linear eliminations)
    plan = nothing
    F_core = F_sys
    if opts.tearing !== :none && F_sys isa ModelKit.InterpretedSystem
        torn = maybe_tear_system(F_sys.system; mode = opts.tearing)
        if torn !== nothing && _preserves_block_action(torn.core_var_indices, opts.symmetry)
            plan = Base.inferencebarrier(torn_plan)(F_sys, torn)::TornPlan
            F_core = plan.F_core
        end
    end
    _, n_core = size(F_core)
    lift_ctx = _make_lift_ctx(plan, opts.symmetry !== nothing, opts.comparison)
    csys_core = certifiable(F_core)
    if opts.conjugation
        (
            Base.inferencebarrier(is_real_cert_system)(csys_orig, nothing)::Bool &&
                Base.inferencebarrier(is_real_cert_system)(csys_core, nothing)::Bool
        ) ||
            throw(ArgumentError("conjugation requires equations with verified real coefficients and operations"))
    end

    seeded = starts_in !== nothing
    p0_vec = nothing
    p_base = ComplexF64[]
    starts_core = Vector{ComplexF64}[]
    recentered = false

    t_seed0 = time()
    if !seeded
        sp = start_pair(F_core; rng)
        if sp === nothing && plan !== nothing
            plan = nothing
            F_core = F_sys
            _, n_core = size(F_core)
            lift_ctx = _make_lift_ctx(nothing, opts.symmetry !== nothing, opts.comparison)
            csys_core = csys_orig
            sp = start_pair(F_core; rng)
        end
        if sp === nothing
            stats.seconds[:seed] = time() - t_seed0
            stats.seconds[:total] = time() - t_total0
            return _empty_monodromy_result(F_sys, ComplexF64[], :invalid_start, opts, stats, eff_workers)
        end
        x0_core, p_base = sp
        starts_core = Vector{ComplexF64}[x0_core]
    else
        ok_seed, p0_vec, p_base, starts_core, recentered =
            Base.inferencebarrier(_prepare_seeded_monodromy_starts)(
            F_sys, F_core, csys_core, plan, starts_in, p0_in, k, opts, rng, stats,
            eff_workers
        )::Tuple{Bool, Vector{ComplexF64}, Vector{ComplexF64}, Vector{Vector{ComplexF64}}, Bool}
        if !ok_seed
            @warn "None of the provided solutions is a valid start solution (Newton's method did not converge)."
            stats.seconds[:seed] = time() - t_seed0
            stats.seconds[:total] = time() - t_total0
            return _empty_monodromy_result(F_sys, p0_vec, :invalid_start, opts, stats, eff_workers)
        end
    end
    stats.seconds[:seed] = time() - t_seed0

    hom_p = _is_homogeneous_in_parameters(F_core, rng)
    graph_kind = opts.graph
    protected_node = (seeded && !recentered) ? 1 : 0

    G = _build_initial_graph(
        n_core, p_base, opts, rng;
        pool_mode, cert_level, auto_escalate_arb,
        F_cert = csys_core, homogeneous_p = hom_p,
        graph_kind, protected_node,
    )

    n_seeded_orbs = _seed_initial_pool!(G, starts_core, F_core, opts, stats, lift_ctx)
    if n_seeded_orbs == 0
        seeded && @warn "None of the provided solutions is a valid start solution (Newton's method did not converge)."
        stats.seconds[:total] = time() - t_total0
        return _empty_monodromy_result(
            F_sys, seeded ? p0_vec : p_base, :invalid_start,
            opts, stats, eff_workers
        )
    end

    win_nid, status, trace_err = _run_monodromy_loop!(
        G, F_core, opts, rng, p_base, stats, t_total0;
        eff_workers, plan, checkpoint_system = F_sys, checkpoint_context = (:parameters, p0_vec),
    )

    R = _finalize_monodromy_result(
        F_sys, plan, G, win_nid, status, opts, stats, eff_workers;
        seeded, p0_target = p0_vec, trace_err,
    )
    stats.seconds[:total] = time() - t_total0
    R
end

##########################################################################
## Public `monodromy_solve` Entrypoints
##########################################################################

Base.@nospecializeinfer function _monodromy_input(
        @nospecialize(F), mode::Symbol = :parameters;
        @nospecialize(variables = nothing), @nospecialize(parameters = nothing),
        @nospecialize(options = nothing), kwargs...
    )
    if F isa AbstractVector{<:Symbolic} || F isa AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}
        F = System(F; variables, parameters)
    elseif !isnothing(variables) || !isnothing(parameters)
        throw(ArgumentError("specify variables and parameters when constructing the system"))
    end
    mode !== :slice && (F = _to_monodromy_system(F))
    # As in v2, `options` can also contain the options of the search.
    isnothing(options) && return F, _monodromy_options(F, mode; solve_options(; kwargs...)...)
    options isa NamedTuple && return F, _monodromy_options(F, mode; solve_options(; options..., kwargs...)...)
    options isa MonodromyOptions || return F, _monodromy_options(F, mode; solve_options(; options, kwargs...)...)
    changes = solve_options(; kwargs...)
    for name in keys(changes)
        name in fieldnames(MonodromyOptions) ||
            throw(ArgumentError("pass `$name` to MonodromyOptions"))
    end
    F, _replace_options(options; changes...)
end

# As in v2, homogeneous equations define solutions in projective space. Compute them on a random
# affine chart. The starts and the images of the group actions are moved to the chart.
Base.@nospecializeinfer function _monodromy_projective_input(
        @nospecialize(F),
        @nospecialize(starts), @nospecialize(opts::MonodromyOptions), @nospecialize(projective)
    )
    projective === :auto || projective isa Bool ||
        throw(ArgumentError("projective must be true, false or :auto"))
    projective === false && return F, starts, opts, nothing
    F isa StartSystemInput || F isa ModelKit.InterpretedSystem || return F, starts, opts, nothing
    sys = unwrap_modelkit_system(F)
    patched, _, groups = projective_patch_info(sys, nothing, opts.seed, projective)
    isnothing(groups) && return F, starts, opts, nothing
    scaling = chart_scaling(sys, patched)
    isnothing(starts) || (starts = chart_starts(scaling, starts))
    S = opts.symmetry
    if !isnothing(S)
        generators = [
            _ChartSymmetryAction(S.generators[j], S.is_param_dependent[j], scaling)
                for j in eachindex(S.generators)
        ]
        opts = _replace_options(opts; symmetry = SymmetryGroup(generators...; max_orbit = S.max_orbit))
    end
    _to_monodromy_system(patched), starts, opts, groups
end
_replace_options(opts::MonodromyOptions; changes...) = MonodromyOptions(
    (get(changes, name, getfield(opts, name)) for name in fieldnames(MonodromyOptions))...
)

Base.@nospecializeinfer @noinline _monodromy_slice_dispatch(
    @nospecialize(F),
    @nospecialize(dim), @nospecialize(codim), @nospecialize(intrinsic),
    @nospecialize(projective), @nospecialize(opts::MonodromyOptions)
) =
    _monodromy_solve_subspace_unseeded(F; dim, codim, intrinsic, projective, opts)

Base.@nospecializeinfer @noinline function _monodromy_solve_entry(
        @nospecialize(F), @nospecialize(starts),
        @nospecialize(p₀), @nospecialize(opts::MonodromyOptions), @nospecialize(progress),
        slice::Bool, @nospecialize(dim), @nospecialize(codim),
        @nospecialize(intrinsic), @nospecialize(projective)
    )
    with_single_blas_thread() do
        Progress.with(progress, :monodromy, F, opts.seed, :monodromy) do
            if slice
                return Base.inferencebarrier(_monodromy_slice_dispatch)(F, dim, codim, intrinsic, projective, opts)
            end
            _monodromy_solve_core(F, starts, p₀, opts)
        end
    end
end

function monodromy_solve(
        F::Union{ModelKit.System, ModelKit.InterpretedSystem},
        opts::MonodromyOptions;
        progress = :auto,
        show_progress = nothing,
        projective = :auto,
    )::MonodromyResult
    F_sys = _to_monodromy_system(F)
    F_eff, _, opts_eff, groups = _monodromy_projective_input(F_sys, nothing, opts, projective)
    prog = Progress.option(progress, show_progress)
    R = with_single_blas_thread() do
        Progress.with(prog, :monodromy, F_eff, opts_eff.seed, :monodromy) do
            _monodromy_solve_core(F_eff, nothing, nothing, opts_eff)
        end
    end::MonodromyResult
    return isnothing(groups) ? R : _with_projective_groups(R, groups)
end

function monodromy_solve(
        F::Union{ModelKit.System, ModelKit.InterpretedSystem},
        starts::AbstractVector{<:AbstractVector{<:Number}},
        p0::AbstractVector,
        opts::MonodromyOptions;
        progress = :auto,
        show_progress = nothing,
        projective = :auto,
    )::MonodromyResult
    F_sys = _to_monodromy_system(F)
    F_eff, starts_eff, opts_eff, groups = _monodromy_projective_input(F_sys, starts, opts, projective)
    prog = Progress.option(progress, show_progress)
    R = with_single_blas_thread() do
        Progress.with(prog, :monodromy, F_eff, opts_eff.seed, :monodromy) do
            _monodromy_solve_core(F_eff, starts_eff, p0, opts_eff)
        end
    end::MonodromyResult
    return isnothing(groups) ? R : _with_projective_groups(R, groups)
end

"""
    monodromy_solve(F, [sols, p]; options...)

Solve a polynomial system `F(x;p)` with specified parameters and initial solutions `sols`
by monodromy techniques. This makes loops in the parameter space of `F` to find new solutions.
If the parameters `p` only occur *linearly* in `F` it is eventually possible to compute
a *start pair* ``(x₀, p₀)`` automatically. In this case `sols` and `p` can be omitted and
the automatically generated parameters can be obtained with the [`parameters`](@ref) function
from the [`MonodromyResult`](@ref).

    monodromy_solve(F, [sols, L]; dim, codim, intrinsic = nothing, options...)

Solve the polynomial system `[F(x); L(x)] = 0` where `L` is a [`LinearSubspace`](@ref).
If `sols` and `L` are not provided it is necessary to provide `dim` or `codim` where `(co)dim`
is the expected (co)dimension of a component of `V(F)`.
See also [`linear_subspace_homotopy`](@ref) for the `intrinsic` option.

If `F` is a *homogeneous* polynomial system, solutions on a random affine chart of
projective space are computed, and `dim` and `codim` are projective.

### Example

```julia-repl
julia> @var x a b;

julia> F = System([x^4 - a * x + b]; parameters = [a, b]);

julia> M = monodromy_solve(F; target_solutions_count = 4);

julia> R = solve(M, [1, -2]); # the solutions for a = 1 and b = -2
```

## Options

The most important options are the following. See [`MonodromyOptions`](@ref) for all options.

* `target_solutions_count`: The computation is stopped if this number of solutions is
  reached.
* `max_loops_no_progress`: The maximal number of iterations (i.e. rounds of loops)
  without any progress.
* `timeout`: The maximal number of *seconds* the computation is allowed to run.
* `group_action = nothing`: A function taking one solution and returning other solutions if
  there is a constructive way to obtain them, e.g. by symmetry. By default, only one solution per orbit is returned. Use
  `equivalence_classes = false` to get all of them.
* `permutations = false`: Whether to keep track of the permutations induced by the loops.
* `show_progress`: Indicate whether a progress bar should be displayed. By default, it is displayed on an interactive terminal.
* `threading = true`: Enable multithreading of the path tracking.
* `seed`: The random seed.
"""
Base.@nospecializeinfer function monodromy_solve(
        @nospecialize(F);
        @nospecialize(dim::Union{Nothing, Int} = nothing),
        @nospecialize(codim::Union{Nothing, Int} = nothing),
        @nospecialize(intrinsic::Union{Bool, Symbol} = :auto),
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing), kwargs...,
    )
    progress = Progress.option(progress, show_progress)
    slice = dim !== nothing || codim !== nothing
    F_in, opts = _monodromy_input(F, slice ? :slice : :unseeded; kwargs...)
    groups = nothing
    if slice
        F_in = HCCore.projective_system(F_in, projective, opts.seed)
        if HCCore.is_charted(F_in)
            groups = [collect(1:nvariables(F_in))]
            isnothing(codim) || (codim += 1)
        end
        projective = false
    else
        F_in, _, opts, groups = _monodromy_projective_input(F_in, nothing, opts, projective)
    end
    R = _monodromy_solve_entry(
        F_in, nothing, nothing, opts, progress, slice, dim, codim,
        intrinsic, projective
    )
    with_projective_groups(R, groups)
end

Base.@nospecializeinfer function monodromy_solve(
        @nospecialize(F), x₀::AbstractVector{<:Number},
        @nospecialize(p₀::AbstractVector); kwargs...
    )
    monodromy_solve(F, Vector{ComplexF64}[Vector{ComplexF64}(x₀)], p₀; kwargs...)
end

Base.@nospecializeinfer function monodromy_solve(
        @nospecialize(F),
        @nospecialize(starts::AbstractVector{<:AbstractVector{<:Number}}),
        @nospecialize(p₀::AbstractVector);
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing), kwargs...
    )
    progress = Progress.option(progress, show_progress)
    F_in, opts = _monodromy_input(F; kwargs...)
    F_in, starts, opts, groups = _monodromy_projective_input(F_in, starts, opts, projective)
    R = _monodromy_solve_entry(F_in, starts, p₀, opts, progress, false, nothing, nothing, :auto, :auto)
    with_projective_groups(R, groups)
end

function with_projective_groups(R::MonodromyResult, groups)
    isnothing(groups) && return R
    for r in results(R)
        r.projective_groups = groups
    end
    return R
end

##########################################################################
## Downstream `solve`, `Solver` & `certify` Hooks on `MonodromyResult`
##########################################################################

function solve(
        R::MonodromyResult, target_parameters::AbstractVector;
        expand_orbits::Bool = true, workers = nothing, threading = nothing,
        tearing::Symbol = R.tearing, kwargs...
    )
    workers = worker_count(workers, threading, R.workers)
    R.parameters isa LinearSubspace && throw(
        ArgumentError(
            "MonodromyResult is on a LinearSubspace; pass a target LinearSubspace to solve(R, L_target)"
        )
    )
    starts = _result_starts_for_solve(R, expand_orbits)
    length(target_parameters) == length(R.parameters) || throw(DimensionMismatch("invalid target_parameters"))
    H = ParameterHomotopy(R.system, Vector{ComplexF64}(R.parameters), target_parameters)
    return solve(H, starts; workers, tearing, kwargs...)
end

function solve(
        R::MonodromyResult, target_subspace::LinearSubspace;
        expand_orbits::Bool = true, workers = nothing, threading = nothing,
        intrinsic::Union{Bool, Symbol} = :auto, projective::Union{Bool, Symbol} = :auto,
        kwargs...
    )
    workers = worker_count(workers, threading, R.workers)
    R.parameters isa LinearSubspace || throw(
        ArgumentError(
            "MonodromyResult has Vector parameters; pass a target parameter vector to solve(R, q)"
        )
    )
    L_start = R.parameters::LinearSubspace
    starts = _result_starts_for_solve(R, expand_orbits)
    csys = certifiable(R.system)
    if csys !== nothing && size(csys, 1) > codim(L_start)
        sys_sl = csys.system
        m_orig = length(sys_sl.expressions) - codim(L_start)
        F_base = ModelKit.InterpretedSystem(
            ModelKit.System(
                sys_sl.expressions[1:m_orig], sys_sl.variables, ModelKit.Variable[],
                nothing, sys_sl.defs,
            )
        )
        return solve(
            F_base, starts;
            start_subspace = L_start, target_subspace,
            intrinsic, projective, workers,
            rng = Random.Xoshiro(R.seed), kwargs...
        )
    end
    H = ParameterHomotopy(
        R.system, HCCore.subspace_to_params(L_start),
        HCCore.subspace_to_params(target_subspace)
    )
    return solve(H, starts; workers, tearing = :none, kwargs...)
end

function solve(
        R::MonodromyResult;
        target_parameters,
        expand_orbits::Bool = true, workers = nothing, threading = nothing,
        tearing::Symbol = R.tearing, kwargs...
    )
    workers = worker_count(workers, threading, R.workers)
    if target_parameters isa LinearSubspace
        return solve(R, target_parameters; expand_orbits, workers, kwargs...)
    end
    return solve(R, target_parameters; expand_orbits, workers, tearing, kwargs...)
end

function Solver(
        R::MonodromyResult;
        targets::Symbol = :isolated, profile::Symbol = :default,
        workers = nothing, threading = nothing, tearing::Symbol = R.tearing, kwargs...
    )
    workers = worker_count(workers, threading, R.workers)
    p = R.parameters isa LinearSubspace ? HCCore.subspace_to_params(R.parameters) :
        Vector{ComplexF64}(R.parameters)
    tear_eff = R.parameters isa LinearSubspace ? :none : tearing
    return Solver(
        R.system; start_parameters = p, target_parameters = p,
        targets, profile, workers, tearing = tear_eff, kwargs...
    )
end

function solve(
        S::Solver, R::MonodromyResult, target_parameters::AbstractVector;
        expand_orbits::Bool = true, kwargs...
    )
    p = R.parameters isa LinearSubspace ? HCCore.subspace_to_params(R.parameters) :
        Vector{ComplexF64}(R.parameters)
    starts = _result_starts_for_solve(R, expand_orbits)
    return solve(S, starts; start_parameters = p, target_parameters, kwargs...)
end

function solve(
        S::Solver, R::MonodromyResult, target_subspace::LinearSubspace;
        expand_orbits::Bool = true, kwargs...
    )
    p = HCCore.subspace_to_params(R.parameters::LinearSubspace)
    starts = _result_starts_for_solve(R, expand_orbits)
    return solve(
        S, starts; start_parameters = p,
        target_parameters = HCCore.subspace_to_params(target_subspace), kwargs...
    )
end

function certify(
        R::MonodromyResult;
        level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        progress = :auto, show_progress = nothing, summary::Bool = false, kwargs...
    )
    option = Progress.option(progress, show_progress)
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    csys = certifiable(R.system)
    csys === nothing && throw(
        ArgumentError(
            "certify requires an InterpretedSystem, got $(typeof(R.system))"
        )
    )
    sols = R.solutions
    N = length(sols)
    p = R.parameters isa LinearSubspace ? HCCore.subspace_to_params(R.parameters) : R.parameters
    C = R.certification
    # A failed start can leave the parameter vector empty. There are no
    # endpoints to evaluate in that case. Forward custom certification
    # options to the regular entry point so it can validate and apply them.
    if N > 0 && (isnothing(C) || length(C.certificates) != N || summary || !isempty(kwargs))
        return certify(csys, sols, p; level, max_precision, progress = option, summary, kwargs...)
    end
    return Progress.with(option, :certification, csys, nothing, :solve) do
        Progress.solve_stage(:certification, N)
        if N == 0
            summary && return CertificationSummary(0, 0, 0, 0, 0, 0, 0, false, 0, 0)
            return CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
        end
        # Reuse a complete certificate set without recomputing the roots.
        ncertified(C) == N && distinctness_proven(C) && return C
        cc = certify_cache(csys)
        real_sys = is_real_cert_system(csys, p)
        undec_set = Set{Int}()
        for (a, b) in C.undecided
            push!(undec_set, a); push!(undec_set, b)
        end
        certs = Vector{SolutionCertificate}(undef, N)
        counter = Progress.path_progress(:certification, N)
        for i in 1:N
            ci = C.certificates[i]
            if ci.certified && !(i in undec_set)
                certs[i] = ci
            else
                certs[i] = certify_endpoint!(
                    cc, sols[i], p, i;
                    level, max_precision, real_system = real_sys
                )
            end
            if !isnothing(counter)
                Progress.advance_paths!(
                    counter; certified = is_certified(certs[i]),
                    real_certified = is_real(certs[i]), failed = !is_certified(certs[i])
                )
            end
        end
        Progress.finish_paths!(counter)
        classes, undecided = distinct_classes(certs)
        CertificationResult(certs, classes, undecided)
    end
end

##########################################################################
## Standalone Post-Hoc `verify_completeness(R::MonodromyResult)`
##
## - On `LinearSubspace` slices: direct asymmetric parallel-slice trace test.
## - On `Vector` parameter systems: bilinear multihomogeneous trace test (`2005.00327` §4,
##   Leykin–Rodriguez–Sottile 2018) solving the `(n+1) × (n+1)` system
##       G(x, λ; a, t) = [ F(x; p₀ + λ v);  (aᵀ x - 1) λ + t ] = 0,
##   discovering the complete bilinear fiber `W(t₁)` (certified by exact midpoint trace
##   linearity in `t`), tracking `W(t₁) → W(0)`, and comparing the `λ = 0` count with `|S|`.
##########################################################################

"""
    verify_completeness(R::MonodromyResult; trace_tol = 1e-12, workers = R.workers, certified_tracking = false)

Verify that all solutions were found by [`monodromy_solve`](@ref) using a trace test. Returns `true` if the
trace is smaller than `trace_tol`, `false` if it is not, and `nothing` if some computation couldn't be carried out.

If the monodromy was performed with a [`LinearSubspace`](@ref), the subspace is moved in a parallel family and it is checked whether
the sum of the solutions is an affine linear function. For a system ``F(x;p)`` with parameters we use the trace test for the system
``[F(x; p₀ + λv); (aᵀx - 1)λ + t] = 0`` from [^LRS18], see also arXiv:2005.00327. This requires the computation of
additional solutions using monodromy.

Note that the trace test does not detect if all solutions on an irreducible component are missing.

With `certified_tracking = true` the paths in the trace test are certified and a [`CertifiedTraceResult`](@ref) is returned.

[^LRS18]: Leykin, Anton, Jose Israel Rodriguez, and Frank Sottile. "Trace test." Arnold Mathematical Journal 4.1 (2018): 113-125.
"""
Base.@nospecializeinfer function verify_completeness(
        R::MonodromyResult;
        trace_tol::Real = 1.0e-12,
        workers::Int = R.workers,
        certified_tracking::Bool = false,
    )
    _verify_completeness_impl(R, Float64(trace_tol), workers, certified_tracking)
end

Base.@nospecializeinfer @noinline function _verify_completeness_impl(
        R::MonodromyResult, trace_tol::Float64, workers::Int, certified_tracking::Bool,
    )
    trace_tol > 0 || throw(ArgumentError("trace_tol must be positive, got $trace_tol"))
    R.duplicate_check === :class &&
        throw(ArgumentError("the trace test requires a full fiber, not class representatives"))
    sols = R.solutions
    eff_workers = max(1, min(workers, Threads.nthreads(:default)))
    rng = Random.Xoshiro(R.seed ⊻ 0x9e3779b97f4a7c15)

    if certified_tracking
        return _verify_completeness_certified(R, rng, eff_workers)
    end
    _numerical_completeness(R.system, sols, R.parameters, R.tearing, R.seed, rng, eff_workers, trace_tol)
end

# Shared bilinear multihomogeneous trace setup (Leykin–Rodriguez–Sottile 2018 / `2005.00327` §4):
# builds `G_aux` and `G_bilin` on the torn core system, seeds auxiliary witnesses at `λ = 1`,
# discovers `Y_aux` via `(p, v, a)` monodromy, and forms `S_all = (S_core × {0}) ∪ Y_aux`.
Base.@nospecializeinfer @noinline function _build_bilinear_trace_fiber(
        F_sys::ModelKit.InterpretedSystem,
        sols::Vector{Vector{ComplexF64}}, p0::Vector{ComplexF64}, tearing::Symbol,
        seed::UInt64, @nospecialize(rng::Random.AbstractRNG), eff_workers::Int
    )
    k = length(p0)
    F_core = F_sys
    S_core = sols
    plan_tear = nothing
    if tearing !== :none
        torn = maybe_tear_system(F_sys.system; mode = tearing)
        if torn !== nothing
            plan_tear = torn_plan(F_sys, torn)
            F_core = plan_tear.F_core
            cidx = torn.core_var_indices
            S_core = Vector{ComplexF64}[ComplexF64[s[j] for j in cidx] for s in sols]
        end
    end
    _, n = size(F_core)
    d_cand = length(S_core)
    sys = F_core.system
    λ_var = ModelKit.unique_variable(:_λ_tr)
    p0_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_p0_tr_, j)) for j in 1:k]
    v_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_v_tr_, j)) for j in 1:k]
    a_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_a_tr_, i)) for i in 1:n]
    t_var = ModelKit.unique_variable(:_t_tr)
    new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[]
    for j in 1:k
        push!(new_defs, sys.parameters[j] => p0_vars[j] + λ_var * v_vars[j])
    end
    append!(new_defs, sys.defs)

    ax_minus_1 = -one(ModelKit.Expression)
    for i in 1:n
        ax_minus_1 += a_vars[i] * sys.variables[i]
    end
    g_bilin = ax_minus_1 * λ_var + t_var
    G_aux = ModelKit.InterpretedSystem(
        ModelKit.System(
            vcat(sys.expressions, ModelKit.Expression[ax_minus_1]),
            vcat(sys.variables, ModelKit.Variable[λ_var]),
            vcat(p0_vars, v_vars, a_vars), nothing, new_defs
        )
    )
    G_bilin = ModelKit.InterpretedSystem(
        ModelKit.System(
            vcat(sys.expressions, ModelKit.Expression[g_bilin]),
            vcat(sys.variables, ModelKit.Variable[λ_var]),
            vcat(p0_vars, v_vars, a_vars, ModelKit.Variable[t_var]), nothing, new_defs
        )
    )

    Y_aux0 = Vector{ComplexF64}[]
    base_aux_p = ComplexF64[]
    for _ in 1:5
        qq = _default_param_sampler(rng, p0)
        seed_pts = S_core[1:min(n, d_cand)]
        R_qq = solve(
            ParameterHomotopy(F_core, p0, qq), seed_pts;
            targets = :regular, profile = :default,
            certify = :none, verify = :none, endgame = nothing,
            workers = eff_workers, tearing = :none, normalize = Inf
        )
        Y_qq = Vector{ComplexF64}[r.x for r in R_qq.records if is_nonsingular(r)]
        isempty(Y_qq) && continue
        M_t = Matrix{ComplexF64}(undef, n, length(Y_qq))
        @inbounds for (c_i, y) in enumerate(Y_qq), r_i in 1:n
            M_t[r_i, c_i] = y[r_i]
        end
        Fqr = LA.dense_qr(M_t, LinearAlgebra.ColumnNorm())
        R_qr = Fqr.R
        rmax = isempty(R_qr) ? 0.0 : abs(R_qr[1, 1])
        rmax > 0.0 || continue
        rk = 0
        for i in 1:min(size(R_qr, 1), size(R_qr, 2))
            abs(R_qr[i, i]) > 1.0e-8 * rmax ? (rk += 1) : break
        end
        rk >= 1 || continue
        piv = Fqr.p
        k_try_list = rk > 2 ? (min(rk - 1, max(1, n ÷ 2)), 1) : (1,)
        found_seed = false
        for k_sub in k_try_list
            Y_sub = Vector{ComplexF64}[Y_qq[piv[i]] for i in 1:k_sub]
            M_a = reduce(vcat, transpose.(Y_sub))
            a_rand = ComplexF64[_rand_shell_scalar(rng) for _ in 1:n]
            rhs_a = M_a * a_rand .- ones(ComplexF64, k_sub)
            Δa, ok_a, _, _ = LA.damped_svd_solve(M_a, rhs_a; tol = 1.0e-11)
            a_init = ok_a ? (a_rand .- Δa) : ComplexF64[]
            if length(a_init) == n && all(isfinite, a_init) &&
                    maximum(y -> abs(sum(a_init[i] * y[i] for i in 1:n) - 1.0), Y_sub) < 1.0e-8
                min_gap = minimum(x -> abs(sum(a_init[i] * x[i] for i in 1:n) - 1.0), S_core)
                if min_gap > 1.0e-4
                    Y_aux0 = Vector{ComplexF64}[vcat(y, one(ComplexF64)) for y in Y_sub]
                    base_aux_p = vcat(p0, qq .- p0, a_init)
                    found_seed = true
                    break
                end
            end
        end
        found_seed && break
    end
    isempty(Y_aux0) && return nothing

    p_sc = Float64[max(abs(p0[j]), 1.0) for j in 1:k]
    a_sc = max(1.0e-6, LinearAlgebra.norm(view(base_aux_p, (2k + 1):(2k + n))) / sqrt(Float64(n)))
    aux_sampler = (r, _) -> begin
        q = Vector{ComplexF64}(undef, 2k + n)
        @inbounds for j in 1:k
            q[j] = p_sc[j] * randn(r, ComplexF64)
            q[k + j] = p_sc[j] * randn(r, ComplexF64)
        end
        @inbounds for i in 1:n
            q[2k + i] = a_sc * randn(r, ComplexF64)
        end
        q
    end
    R_aux = monodromy_solve(
        G_aux, Y_aux0, base_aux_p; projective = false,
        parameter_sampler = aux_sampler, max_loops_no_progress = 6,
        certify = :auto, profile = :fast, tearing = :none,
        workers = eff_workers, seed = seed ⊻ 0x517cc1b727220a95
    )
    R_aux.status in (
        :invalid_start, :timeout, :interrupted, :incomplete_return,
        :incomplete_certification,
    ) && return nothing
    Y_aux = Vector{ComplexF64}[y for y in solutions(R_aux) if abs(y[end]) > 1.0e-8]
    isempty(Y_aux) && return nothing
    S_all = vcat(Vector{ComplexF64}[vcat(x, zero(ComplexF64)) for x in S_core], Y_aux)
    p_0 = vcat(base_aux_p, zero(ComplexF64))
    (; F_core, S_core, plan_tear, n, G_bilin, Y_aux, S_all, p_0, p_sc, a_sc)
end

# Use the same numerical test for a supplied fiber and a monodromy result.
Base.@nospecializeinfer @noinline function _numerical_completeness(
        @nospecialize(system),
        sols::Vector{Vector{ComplexF64}}, @nospecialize(params), tearing::Symbol, seed::UInt64,
        @nospecialize(rng), eff_workers::Int, trace_tol::Float64
    )
    isempty(sols) && return false

    # Case 1: LinearSubspace slice — direct asymmetric parallel-slice trace test
    if params isa LinearSubspace
        L0 = params::LinearSubspace
        F_slice = certifiable(system)
        F_slice === nothing && return nothing
        c = codim(L0)
        n = ambient_dim(L0)
        p0 = HCCore.subspace_to_params(L0)
        b_indices = (c * n + 1):(c * (n + 1))
        err = _parallel_trace_error(
            F_slice, sols, p0, b_indices, rng;
            workers = eff_workers, polish = true
        )
        isfinite(err) || return nothing
        return err < trace_tol
    end

    # Case 2: Vector parameter system — bilinear multihomogeneous trace test
    F_sys = certifiable(system)
    F_sys === nothing && return nothing
    p0 = Vector{ComplexF64}(params)
    bf = _build_bilinear_trace_fiber(F_sys, sols, p0, tearing, seed, rng, eff_workers)
    bf === nothing && return nothing
    (; n, G_bilin, S_all, p_0) = bf
    N_all = length(S_all)

    # Step B: Track `S_all` along `t = 0 → 0.5γ → γ` at fixed `(p0, v, a_init)` and verify
    # affine linearity `T(γ) - 2 T(0.5γ) + T(0) = 0` in `ComplexDF64` (~1e-30 floor).
    X1_f64 = Vector{ComplexF64}[]
    X2_f64 = Vector{ComplexF64}[]
    γ_used = zero(ComplexF64)
    tracked_ok = false
    for γ_mag in (0.2, 0.05)
        γ = γ_mag * cis(2π * rand(rng))
        p_1 = copy(p_0); p_1[end] = 0.5 * γ
        p_2 = copy(p_0); p_2[end] = γ
        R1 = solve(
            ParameterHomotopy(G_bilin, p_0, p_1), S_all;
            targets = :regular, profile = :default,
            certify = :none, verify = :none, endgame = nothing,
            workers = eff_workers, tearing = :none, normalize = Inf
        )
        all(is_nonsingular, R1.records) || continue
        pts1 = Vector{ComplexF64}[r.x for r in R1.records]
        R2 = solve(
            ParameterHomotopy(G_bilin, p_1, p_2), pts1;
            targets = :regular, profile = :default,
            certify = :none, verify = :none, endgame = nothing,
            workers = eff_workers, tearing = :none, normalize = Inf
        )
        all(is_nonsingular, R2.records) || continue
        X1_f64 = pts1
        X2_f64 = Vector{ComplexF64}[r.x for r in R2.records]
        γ_used = γ
        tracked_ok = true
        break
    end
    tracked_ok || return nothing

    # Exact symmetric `ComplexDF64` parameters (`p_2 - 2 p_1 + p_0 == 0` to 32 digits)
    p0_dd = ComplexDF64.(p_0)
    γ_dd = ComplexDF64(γ_used)
    p1_dd = copy(p0_dd); p1_dd[end] = ComplexDF64(0.5) * γ_dd
    p2_dd = copy(p0_dd); p2_dd[end] = γ_dd
    X0_dd = refine_dd_batch(G_bilin, S_all, p0_dd, eff_workers)
    X1_dd = refine_dd_batch(G_bilin, X1_f64, p1_dd, eff_workers)
    X2_dd = refine_dd_batch(G_bilin, X2_f64, p2_dd, eff_workers)

    T0 = zeros(ComplexDF64, n + 1)
    T1 = zeros(ComplexDF64, n + 1)
    T2 = zeros(ComplexDF64, n + 1)
    @inbounds for idx in 1:N_all
        x0 = X0_dd[idx]; x1 = X1_dd[idx]; x2 = X2_dd[idx]
        for i in 1:(n + 1)
            T0[i] += x0[i]
            T1[i] += x1[i]
            T2[i] += x2[i]
        end
    end
    # Coordinate-wise relative midpoint trace error so a single large `|x_i|` never masks
    # a missing `O(1)` root in `λ` or other coordinates!
    err = 0.0
    @inbounds for i in 1:(n + 1)
        di = Float64(abs(T2[i] - (T1[i] + T1[i]) + T0[i]))
        si = max(1.0, Float64(abs(T0[i])), Float64(abs(T1[i])), Float64(abs(T2[i])))
        ri = di / si
        ri > err && (err = ri)
    end
    isfinite(err) || return nothing
    err < trace_tol
end

# Certified honest completeness check returning `CertifiedTraceResult`:
# - `:certified_complete` ONLY when deterministic Bézout bound is saturated by disjoint
#   certified base solutions.
# - `:certified_incomplete` when asymmetric complex parallel-slice trace proves `0 ∉ □Δ_slope`.
# - `:heuristic_complete` when `0 ∈ □Δ_slope` (never overclaims proof of completeness).
Base.@nospecializeinfer @noinline function _verify_completeness_certified(
        R::MonodromyResult,
        @nospecialize(rng::Random.AbstractRNG), eff_workers::Int
    )
    sols = R.solutions
    isempty(sols) && return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, 0, 0, nothing)

    # Case 1: LinearSubspace slice
    if R.parameters isa LinearSubspace
        L0 = R.parameters::LinearSubspace
        F_slice = certifiable(R.system)
        F_slice === nothing && return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, 0, 0, nothing)
        c = codim(L0)
        n = ambient_dim(L0)
        p0 = HCCore.subspace_to_params(L0)
        b_indices = (c * n + 1):(c * (n + 1))
        b_norm = max(1.0, LinearAlgebra.norm(L0.b))
        full_dir = zeros(ComplexF64, length(p0))
        @inbounds for idx in b_indices
            full_dir[idx] = b_norm * cis(2π * rand(rng))
        end
        return certify_parallel_trace(F_slice, sols, p0, full_dir; workers = eff_workers)
    end

    # Case 2: Vector parameters
    F_sys = certifiable(R.system)
    F_sys === nothing && return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, 0, 0, nothing)
    p0 = Vector{ComplexF64}(R.parameters)
    k = length(p0)

    # Fast deterministic Bézout saturation check (ONLY valid proof of `:certified_complete`!)
    F_raw = HCCore.extract_modelkit_system(F_sys)
    bez = CertifiedPathTracking.bezout_bound(F_raw)
    if bez !== nothing && BigInt(length(sols)) == bez
        prob0 = CertifiedPathTracking.prepare_certified_problem(F_sys; projective = false)
        ok_b, _, _ = CertifiedPathTracking.certify_disjoint_base_fiber(prob0, sols, p0; workers = eff_workers)
        if ok_b
            return CertifiedTraceResult(
                :certified_complete, zeros(CDisk, prob0.n), nothing,
                0.0, 0.0, 0, 0, bez
            )
        end
    end

    # Bilinear multihomogeneous trace construction (Leykin–Rodriguez–Sottile 2018) with
    # asymmetric complex `{0, δ1, δ2}` certified tracking in `t`.
    bf = _build_bilinear_trace_fiber(F_sys, sols, p0, R.tearing, R.seed, rng, eff_workers)
    bf === nothing && return CertifiedTraceResult(:inconclusive, CDisk[], nothing, 0.0, Inf, 0, 0, bez)
    (; S_core, plan_tear, n, G_bilin, Y_aux, S_all, p_0, p_sc, a_sc) = bf
    dir_t = zeros(ComplexF64, length(p_0))
    dir_t[end] = one(ComplexF64)
    res = certify_parallel_trace(G_bilin, S_all, p_0, dir_t; workers = eff_workers, assume_valid_pencil = true)

    # Soundness guard for bilinear trace test:
    # A nonzero trace defect on `G_bilin` proves `S_all = (S_core × {0}) ∪ Y_aux` is missing a
    # root of `G_bilin`, NOT necessarily of `F_sys(x; p0)` (it may only be a missed auxiliary
    # root in `Y_aux`!). Therefore we ONLY return `:certified_incomplete` when we mathematically
    # exhibit & certify a root of `F_sys(x; p0) = 0` strictly `boxes_disjoint` from every base
    # box of `sols`; otherwise we refine `Y_aux` or honestly downgrade to `:inconclusive`!
    exhibited_missing_orig = false
    if res.status === :certified_incomplete
        prob_orig = CertifiedPathTracking.prepare_certified_problem(F_sys; projective = false)
        ok_orig, _, base_boxes_orig = CertifiedPathTracking.certify_disjoint_base_fiber(
            prob_orig, sols, p0; workers = eff_workers
        )
        if ok_orig
            ws_orig = CertifiedTrackerWorkspace(prob_orig)
            bilin_sampler = (r, _) -> begin
                q = Vector{ComplexF64}(undef, 2k + n + 1)
                @inbounds for j in 1:k
                    q[j] = p_sc[j] * randn(r, ComplexF64)
                    q[k + j] = p_sc[j] * randn(r, ComplexF64)
                end
                @inbounds for i in 1:n
                    q[2k + i] = a_sc * randn(r, ComplexF64)
                end
                q[2k + n + 1] = randn(r, ComplexF64)
                q
            end
            t_shifts = (0.13 + 0.17im, -0.19 + 0.11im)
            for round in 1:2
                p_d = copy(p_0)
                p_d[end] = t_shifts[round]
                R_d = solve(
                    ParameterHomotopy(G_bilin, p_0, p_d), S_all;
                    targets = :regular, profile = :default,
                    certify = :none, verify = :none, endgame = nothing,
                    workers = eff_workers, tearing = :none, normalize = Inf
                )
                starts_d = Vector{ComplexF64}[r.x for r in R_d.records if is_nonsingular(r)]
                isempty(starts_d) && break
                R_bilin = monodromy_solve(
                    G_bilin, starts_d, p_d; projective = false,
                    parameter_sampler = bilin_sampler, max_loops_no_progress = 6,
                    certify = :auto, profile = :fast, tearing = :none,
                    workers = eff_workers, seed = R.seed ⊻ (0x9e3779b97f4a7c15 * UInt64(round))
                )
                sols_d = solutions(R_bilin)
                isempty(sols_d) && break
                R_back = solve(
                    ParameterHomotopy(G_bilin, p_d, p_0), sols_d;
                    targets = :regular, profile = :default,
                    certify = :none, verify = :none, endgame = nothing,
                    workers = eff_workers, tearing = :none, normalize = Inf
                )
                added_aux = false
                for rec in R_back.records
                    is_nonsingular(rec) || continue
                    yb = rec.x
                    if abs(yb[end]) < 1.0e-4
                        x_cand = ComplexF64[yb[i] for i in 1:n]
                        x_full = if plan_tear === nothing
                            x_cand
                        else
                            torn_t = plan_tear.torn
                            ev_dd = ModelKit.tapes(plan_tear.F_lift.cache, Vector{ComplexDF64}).eval
                            lift_point_dd(
                                ev_dd, x_cand, torn_t.core_var_indices,
                                length(torn_t.original.variables), ComplexDF64.(p0),
                                zeros(ComplexDF64, n),
                                zeros(ComplexDF64, length(torn_t.original.variables))
                            )
                        end
                        all(isfinite, x_full) || continue
                        ok_new, box_new, _, _ = CertifiedPathTracking.certify_point_box!(
                            ws_orig, 0, x_full, p0;
                            max_precision = 1024
                        )
                        if ok_new && all(b0 -> boxes_disjoint(box_new, b0), base_boxes_orig)
                            exhibited_missing_orig = true
                            break
                        end
                    elseif abs(yb[end]) > 1.0e-8
                        y_norm = max(1.0, LinearAlgebra.norm(yb))
                        is_dup = any(ya -> LinearAlgebra.norm(yb .- ya) <= 1.0e-5 * y_norm, Y_aux)
                        if !is_dup
                            push!(Y_aux, copy(yb))
                            added_aux = true
                        end
                    end
                end
                exhibited_missing_orig && break
                added_aux || break
                S_all = vcat(Vector{ComplexF64}[vcat(x, zero(ComplexF64)) for x in S_core], Y_aux)
                res = certify_parallel_trace(G_bilin, S_all, p_0, dir_t; workers = eff_workers, assume_valid_pencil = true)
                res.status !== :certified_incomplete && break
            end
        end
    end

    # Preserve original system's Bézout bound in returned result:
    # - NEVER claim `:certified_complete` from `G_bilin`'s Bézout bound!
    # - NEVER claim `:certified_incomplete` without an exhibited certified missing root of `F_sys(x; p0)`!
    status_clean = if res.status === :certified_complete
        :heuristic_complete
    elseif res.status === :certified_incomplete
        exhibited_missing_orig ? :certified_incomplete : :inconclusive
    else
        res.status
    end
    CertifiedTraceResult(
        status_clean, res.defect_enclosure, res.defect_arb,
        res.defect_lower_bound, res.defect_upper_bound, res.certified_paths, res.total_paths, bez
    )
end

export find_start_pair, verify_solution_completeness
"""
    find_start_pair(F; options...)

Try to find a pair `(x, p)` for the system `F` such that `F(x, p) = 0`. Returns `nothing` if no pair was found.
The same as [`start_pair`](@ref), where the options are explained.
"""
const find_start_pair = start_pair

"""
    verify_solution_completeness(F, solutions, parameters; trace_tol = 1e-12, seed = 0, threading, workers, show_progress = false)

Verify that `solutions` are all solutions of `F` for the given `parameters`.
This uses the trace test described in [^dCR17] and [^LRS18]. The trace is a numerical value which is 0 if all solutions are found, for this the
`trace_tol` keyword argument is used. The function returns `nothing` if some computation
couldn't be carried out. Otherwise returns a boolean. Note that this function requires the
computation of solutions to another polynomial system using monodromy. This routine can
return `false` although all solutions are found if this additional solution set is not
complete.

The given solutions are certified first. If not all of them can be certified `nothing` is returned, and if
some of them coincide `false` is returned. See also [`verify_completeness`](@ref).

### Example
```julia
@var x y a b c;
f = x^2+y^2-1;
l = a*x+b*y+c;
sys = System([f, l]; parameters = [a, b, c]);
mres = monodromy_solve(sys, [-0.6-0.8im, -1.2+0.4im], [1,2,3]);
verify_solution_completeness(sys, mres)
```

[^dCR17]: del Campo, Abraham Martín, and Jose Israel Rodriguez. "Critical points via monodromy and local methods." Journal of Symbolic Computation 79 (2017): 559-574.
"""
function verify_solution_completeness(
        F, points, p; trace_tol = 1.0e-12, seed = 0,
        threading = nothing, workers = nothing, show_progress = false,
        monodromy_options = (;), parameter_homotopy_options = (;)
    )
    trace_tol > 0 || throw(ArgumentError("trace tolerance must be positive"))
    sys = unwrap_interpreted_system(F)
    length(p) == nparameters(sys) || throw(DimensionMismatch("invalid parameter count"))
    for opts in (monodromy_options, parameter_homotopy_options)
        no_more_keywords(:verify_solution_completeness, (), opts)
    end
    xs = Vector{ComplexF64}[check_start(x, nvariables(sys)) for x in points]
    isempty(xs) && return false
    original = unwrap_modelkit_system(sys)
    patched = projective_input(original, nothing, seed)
    if patched !== original
        xs = chart_starts(original, patched, xs)
        sys = InterpretedSystem(patched)
    end
    nw = worker_count(workers, threading)
    C = certify(sys, xs, p; workers = nw, show_progress)
    ncertified(C) == length(xs) && distinctness_proven(C) || return nothing
    ndistinct_certified(C) == length(xs) || return false
    return _numerical_completeness(
        sys, xs, p, :safe, UInt64(seed), Random.Xoshiro(seed),
        min(nw, Threads.nthreads(:default)), trace_tol
    )
end

"""
    verify_solution_completeness(F, M::MonodromyResult; options...)
    verify_solution_completeness(M::MonodromyResult; options...)

Verify that a monodromy computation found all solutions. The solutions and the parameters are taken from `M`.
"""
verify_solution_completeness(F, M::MonodromyResult; kwargs...) =
    verify_solution_completeness(F, solutions(M), parameters(M); kwargs...)
verify_solution_completeness(M::MonodromyResult; kwargs...) =
    verify_solution_completeness(M.system, M; kwargs...)

function certify_monodromy_group(
        R::MonodromyResult;
        checkpoints::Union{Nothing, Checkpoints.Destination} = nothing,
        checkpoint_revision::Int = 1,
        nloops::Int = 5,
        seed::Integer = R.seed,
        complete_proper_fiber::Bool = false,
        workers::Int = R.workers,
        projective::Bool = false,
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        progress = :auto, show_progress = nothing,
    )
    fiber = solutions(R)
    isempty(fiber) && throw(ArgumentError("MonodromyResult has no solutions"))
    rng = Random.Xoshiro(UInt64(seed) ⊻ 0x243f6a8885a308d3)
    if R.parameters isa LinearSubspace
        L0 = R.parameters::LinearSubspace
        F_slice = HCCore.build_slice_system(R.system, codim(L0), rng)
        p0 = HCCore.subspace_to_params(L0)
        n = ambient_dim(L0)
        c = codim(L0)
        b_scale = max(1.0, LinearAlgebra.norm(L0.b), maximum(LinearAlgebra.norm, fiber))
        loops = [
            Any[
                p0,
                HCCore.subspace_to_params(HCCore.sample_scaled_subspace(n, c, b_scale, rng)),
                HCCore.subspace_to_params(HCCore.sample_scaled_subspace(n, c, b_scale, rng)),
                p0,
            ]
                for _ in 1:nloops
        ]
        return certify_monodromy_group(
            F_slice, fiber, loops;
            checkpoints, checkpoint_revision, complete_proper_fiber, workers, projective,
            preconditioner, max_steps, max_precision, progress, show_progress
        )
    end
    p0 = Vector{ComplexF64}(R.parameters)
    loops = [
        Any[p0, _default_param_sampler(rng, p0), _default_param_sampler(rng, p0), p0]
            for _ in 1:nloops
    ]
    return certify_monodromy_group(
        R.system, fiber, loops;
        checkpoints, checkpoint_revision, complete_proper_fiber, workers, projective,
        preconditioner, max_steps, max_precision, progress, show_progress
    )
end
