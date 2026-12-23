export regenerate, regeneration, intersect_hypersurface

# Use a reproducible name outside the user's variables. A global gensym
# counter would make identical homotopies miss their checkpoints.
_aux(name, vars) = unique_variable(name, vars, Variable[])

function _cut_equations(W, rng)
    vars = variables(W.support)
    fixed = _square_rows(W.support, codim(W), rng)
    slices = _slice_rows(W.slice, vars)
    [fixed; slices[1:end-1]], last(slices)
end

const _U_HOM2_PROBE_FRAC = 0.01

# Probe whether Leg-1 endpoints on `p_start` launch cleanly into Leg 2
# (`p_start -> (1 - frac)*p_start + frac*p_end`). Returns `0` when every start
# tracks cleanly, or the original start index of the first failing start (fail-fast).
function _probe_u_starts(sys::InterpretedSystem, p_start::_Point, p_end::_Point,
        xs::Vector{_Point}, ids::Vector{Int}; frac::Float64 = _U_HOM2_PROBE_FRAC,
        workers::Int = 1)
    isempty(xs) && return 0
    q_probe = (1.0 - frac) .* p_start .+ frac .* p_end
    opts_p = with_options(_regular_tracking_options(first_pass_options(:fast)); max_steps = 200)
    nw = max(1, min(workers, Threads.nthreads(:default), length(xs)))
    if nw == 1 || length(xs) < 8
        H_p = ParameterHomotopy(sys, p_start, q_probe)
        T_p = set_scale!(Tracker(H_p; options = opts_p), xs)
        for (k, x) in enumerate(xs)
            r = track(T_p, x)
            is_success(r) || return ids[k]
        end
        return 0
    end
    failed_pos = Threads.Atomic{Int}(0)
    next_k = Threads.Atomic{Int}(1)
    with_single_blas_thread() do
        @sync for _ in 1:nw
            H_w = ParameterHomotopy(worker_system(sys), p_start, q_probe)
            T_w = set_scale!(Tracker(H_w; options = opts_p), xs)
            Threads.@spawn :default while failed_pos[] == 0
                k = Threads.atomic_add!(next_k, 1)
                k > length(xs) && break
                r = track(T_w, xs[k])
                if !is_success(r)
                    Threads.atomic_cas!(failed_pos, 0, k)
                    break
                end
            end
        end
    end
    pos = failed_pos[]
    pos == 0 ? 0 : ids[pos]
end

function _track_cut!(reports, F, starts, route, stage, d, opts; preparation = false,
        fail_fast_probe::Bool = false)
    isempty(starts) && return _Point[]
    _progress(:paths; stage, dimension = d, total = length(starts))
    if opts.certified_tracking
        store = isnothing(opts.checkpoints) ? MemoryCheckpoints() : opts.checkpoints
        result = try
            checkpointed_certify_paths(store, F, starts, route; retry = opts.retry,
                workers = opts.workers, revision = opts.checkpoint_revision, batch_size = opts.batch_size)
        catch err
            err isa CheckpointRejected && err.stage === :certified_paths || rethrow()
            throw(CheckpointRejected(stage, err.key, merge(err.value, (; dimension = d))))
        end
        push!(reports, (; stage, dimension = d, system = F, route, paths = length(starts),
            coverage = :numerical, result))
        return _Point[copy(b.center) for b in result.boxes]
    end
    sys = InterpretedSystem(F)
    points = starts
    for leg in 1:(length(route) - 1)
        p, q = route[leg], route[leg+1]
        final = !preparation && leg == length(route) - 1
        H = ParameterHomotopy(sys, p, q)
        results = SolveResult[]
        retries = NamedTuple[]
        collisions = Int[]
        probe_failed = Int[]
        aborted_early = false
        terminal = 0
        next = _Point[]
        next_starts = Int[]
        probe_leg2 = fail_fast_probe && stage === :u_generation && leg == 1 && length(route) >= 3
        _progress_batch(stage, 0, length(points); leg, legs = length(route)-1)
        for indices in Iterators.partition(1:length(points), opts.batch_size)
            chunk = points[indices]
            inputs = (_checkpoint_hash(F), p, q, chunk, final)
            R = _geometry_stage(opts.checkpoints, stage, inputs,
                r -> length(r.records) == length(chunk) &&
                    nregular(r) == length(certificates(r.certification));
                revision = opts.checkpoint_revision) do
                solve(H, chunk; workers = opts.workers, targets = :all, tearing = :none,
                    normalize = Inf, certify = :full, verify = :all)
            end
            push!(results, R)
            chunk_next = _Point[]
            chunk_ids = Int[]
            j = 0
            for r in R.records
                id = indices[r.start]
                unconfirmed_inf = _is_unconfirmed_infinity(r)
                if is_success(r)
                    j += 1
                    cert = certificates(R.certification)[j]
                    if is_certified(cert) && r.reverse ∉ (:mismatch, :failed)
                        pt = copy(cert.solution)
                        push!(next, pt)
                        push!(next_starts, id)
                        push!(chunk_next, pt)
                        push!(chunk_ids, id)
                        continue
                    end
                elseif r.kind in (:singular, :at_infinity) && !unconfirmed_inf
                    if r.reverse ∉ (:mismatch, :failed)
                        terminal += 1
                        continue
                    end
                end
                # A near-zero coordinate can invalidate a relative reverse
                # check. Keep its verdict and independently prove the forward
                # path from its original start before accepting a new endpoint.
                if !opts.retry
                    r.kind in (:singular, :at_infinity) && !unconfirmed_inf && (terminal += 1)
                    continue
                end
                _progress(:retry; action = :certify_path)
                retry = _geometry_stage(opts.checkpoints, :retry_cut,
                    (_checkpoint_hash(F), p, q, points[id]),
                    result -> result.certified == (result.return_code === :certified);
                    revision = opts.checkpoint_revision) do
                    only(certify_paths(F, [points[id]], p, q; workers = 1))
                end
                reason = unconfirmed_inf ? :unconfirmed_infinity :
                    r.reverse in (:mismatch, :failed) ? :reverse_check :
                    is_success(r) ? :endpoint_uncertified : r.status
                push!(retries, (; index = id, reason, result = retry))
                if retry.certified
                    pt = copy(retry.end_box.center)
                    push!(next, pt)
                    push!(next_starts, id)
                    push!(chunk_next, pt)
                    push!(chunk_ids, id)
                elseif r.kind in (:singular, :at_infinity) && !unconfirmed_inf
                    # Preserve the numerical endgame verdict as unresolved.
                    # No path from this endpoint can enter the next leg.
                    terminal += 1
                end
            end
            _progress_batch(stage, last(indices), length(points); leg, legs = length(route)-1)
            # Fail-fast paired Leg-1 + Leg-2 start probe: if any path failed Leg 1 or
            # cannot launch cleanly into Leg 2 (t: 0 -> 0.01), abort immediately so `_cut!`
            # resamples a fresh auxiliary slice before tracking remaining chunks.
            if probe_leg2
                if length(chunk_next) < length(chunk)
                    aborted_early = true
                    break
                end
                bad_id = _probe_u_starts(sys, route[2], route[3], chunk_next, chunk_ids;
                    workers = opts.workers)
                if bad_id != 0
                    push!(probe_failed, bad_id)
                    aborted_early = true
                    break
                end
            end
        end
        # Detect regular path-jump collisions on the final leg and retrack colliding starts.
        if final && length(next) > 1
            C_fin = certify(sys, next, q; workers = opts.workers)
            class_hits = Dict{Int,Vector{Int}}()
            for (pos, cls) in enumerate(C_fin.classes)
                cls > 0 && push!(get!(class_hits, cls, Int[]), pos)
            end
            collided_pos = Int[]
            for group in values(class_hits)
                length(group) > 1 && append!(collided_pos, group)
            end
            sort!(collided_pos)
            if !isempty(collided_pos)
                if opts.retry
                    repaired_map = Dict{Int,_Point}()
                    for pos in collided_pos
                        id = next_starts[pos]
                        _progress(:retry; action = :certify_path)
                        retry = _geometry_stage(opts.checkpoints, :retry_cut,
                            (_checkpoint_hash(F), p, q, points[id]),
                            result -> result.certified == (result.return_code === :certified);
                            revision = opts.checkpoint_revision) do
                            only(certify_paths(F, [points[id]], p, q; workers = 1))
                        end
                        push!(retries, (; index = id, reason = :duplicate_collision, result = retry))
                        if retry.certified
                            repaired_map[pos] = copy(retry.end_box.center)
                        end
                    end
                    for (pos, pt) in repaired_map
                        next[pos] = pt
                    end
                    # Re-verify distinctness after certified collision retrack.
                    C_after = certify(sys, next, q; workers = opts.workers)
                    after_hits = Dict{Int,Vector{Int}}()
                    for (pos, cls) in enumerate(C_after.classes)
                        cls > 0 && push!(get!(after_hits, cls, Int[]), pos)
                    end
                    for group in values(after_hits)
                        if length(group) > 1
                            for pos in group
                                push!(collisions, next_starts[pos])
                            end
                        end
                    end
                else
                    for pos in collided_pos
                        push!(collisions, next_starts[pos])
                    end
                end
                sort!(unique!(collisions))
            end
        end
        complete = !aborted_early && length(next) == length(points) && isempty(collisions)
        ready = complete
        if !final && !aborted_early
            C = certify(sys, next, q; workers = opts.workers)
            # At the hypersurface, some paths can end on the singular locus
            # of a contained component. Only the regular lifts have a next leg.
            if stage === :u_generation && leg == 2
                ready = length(next) + terminal == length(points)
            end
            ready &= distinctness_proven(C) && ndistinct_certified(C) == length(next)
        end
        coverage = complete ? :numerical : :partial
        report = (; stage, dimension = d, leg, system = F, p, q, paths = length(points),
            starts = points, coverage, result = results, retries, ready, collisions,
            probe_failed, aborted_early)
        push!(reports, report)
        # Losing even one preparation path invalidates the next start system.
        !final && !ready && throw(CheckpointRejected(stage, _checkpoint_hash(F), report))
        isempty(next) && return next
        points = next
    end
    points
end

# A factor that excludes zero on every certified start cannot define any
# branch being cut. Removing it keeps the local equations regular where
# those branches meet a retained component. Only change the tracking
# system. _collect_cut! still checks the full intersection.
function _cofactor_cut(W, points, h)
    0 < length(points) < degree(W) || return nothing
    vars = variables(W.support)
    rows = expressions(W.support)
    nodes = [ModelKit._node(f.id) for f in rows]
    ids = unique([i for n in nodes if n.kind === ModelKit.NK_MUL for (i, _) in n.mul_factors])
    isempty(ids) && return nothing
    starts = certify(_sliced_system(W.support, W.slice), points; workers = 1)
    distinctness_proven(starts) && ndistinct_certified(starts) == length(points) || return nothing
    factors = System(ModelKit._expr_from_id.(ids), vars)
    evaluator = ModelKit.interpreter(Vector{CDisk}, factors)
    values = zeros(CDisk, length(ids))
    nonzero = Set(ids)
    for c in certificates(starts)
        ModelKit.execute!(values, evaluator, c.enclosure, nothing)
        for (i, b) in zip(ids, values)
            _box_excludes_zero(b) || delete!(nonzero, i)
        end
    end
    isempty(nonzero) && return nothing
    reduced = copy(rows)
    for (j, n) in enumerate(nodes)
        n.kind === ModelKit.NK_MUL || continue
        keep = [ModelKit._expr_from_id(i)^e for (i,e) in n.mul_factors if i ∉ nonzero]
        isempty(keep) && return nothing
        reduced[j] = prod(keep)
    end
    # V(a*f, a*g) = V(a) ∪ V(f, g). Skip the already retained factor
    # of the new equation only for a complete hypersurface slice.
    g = h
    if length(rows) == 1
        degree(W) == degree(only(rows), vars) || return nothing
        length(points) == degree(only(reduced), vars) || return nothing
        residual = _cofactor_system(System([only(rows), h], vars))
        isnothing(residual) && return nothing
        first(expressions(residual)) == only(reduced) || return nothing
        g = last(expressions(residual))
    end
    support = reduced_support(System(reduced, vars))
    length(support) >= codim(W) || return nothing
    full = _sliced_system(support, W.slice)
    all(x -> _on_system(full, x), points) || return nothing
    C = certify(full, points; workers = 1)
    distinctness_proven(C) && ndistinct_certified(C) == length(points) || return nothing
    WitnessSet(W.system, support, W.slice, points, C, W.coverage, :untested), g
end

function _cut!(reports, W, points, h, method, rng, opts; retry_slice = 4)
    attempts_left = retry_slice === true ? 4 : retry_slice === false ? 0 : Int(retry_slice)
    vars = variables(W.support)
    e = degree(h, vars)
    isempty(points) && return _Point[]
    e > 0 && dim(W) > 0 || return _Point[]
    e <= opts.max_paths ÷ length(points) || throw(ArgumentError("cut exceeds max_paths"))
    fixed, old = _cut_equations(W, rng)
    t = _aux(:cut_t, vars)
    γ = cispi(2rand(rng))
    linear() = sum(randn(rng, ComplexF64)*x for x in vars) - randn(rng, ComplexF64)
    if method === :u_generation
        u = _aux(:cut_u, [vars; t])
        a = _aux(:cut_a, [vars; t; u])
        b = _aux(:cut_b, [vars; t; u; a])
        aux = linear() + randn(rng, ComplexF64)*u
        F = System([fixed; (1-t)*(u^e-1) + γ*t*h; (1-a-b)*old + a*aux + b*u],
            [vars; u], [t, a, b])
        starts = _Point[[x; cispi(2j/e)] for x in points for j in 0:(e-1)]
        route = [_Point(p) for p in ([0,0,0], [0,1,0], [1,1,0], [1,0,1])]
        ends = try
            _track_cut!(reports, F, starts, route, method, dim(W)-1, opts;
                fail_fast_probe = opts.retry && attempts_left > 0 && !opts.certified_tracking)
        catch err
            # Keep the failing leg in the report. Restart the entire cut from
            # its checked parent with a fresh auxiliary slice. Never propagate
            # the incomplete batch or downgrade a certified calculation.
            opts.retry && attempts_left > 0 && !opts.certified_tracking && err isa CheckpointRejected &&
                err.stage === :u_generation || rethrow()
            residual = err.value.leg == 2 ? _cofactor_cut(W, points, h) : nothing
            parent, equation = something(residual, (W, h))
            action = isnothing(residual) ? :new_slice : :cofactor_cut
            reason = !isempty(get(err.value, :probe_failed, Int[])) ? :hom2_start_probe : :incomplete_move
            _progress(:retry; action)
            push!(reports, (; stage = :retry_slice, action, reason, dimension = dim(W)-1,
                leg = err.value.leg, failed_report = length(reports)))
            return _cut!(reports, parent, points, equation, method, rng, opts;
                retry_slice = attempts_left - 1)
        end
        return _Point[x[1:end-1] for x in ends]
    elseif method === :regeneration
        factors = [linear() for _ in 1:e]
        route = [ComplexF64[0], ComplexF64[1]]
        starts = _Point[]
        try
            for factor in factors
                move = System([fixed; (1-t)*old + t*factor], vars, [t])
                append!(starts, _track_cut!(reports, move, points, route, :prepare, dim(W), opts;
                    preparation = true))
            end
        catch err
            opts.retry && attempts_left > 0 && !opts.certified_tracking && err isa CheckpointRejected &&
                err.stage === :prepare || rethrow()
            _progress(:retry; action = :new_factors)
            push!(reports, (; stage = :retry_slice, action = :new_factors, dimension = dim(W),
                leg = err.value.leg, failed_report = length(reports)))
            return _cut!(reports, W, points, h, method, rng, opts; retry_slice = attempts_left - 1)
        end
        F = System([fixed; (1-t)*prod(factors) + γ*t*h], vars, [t])
        return _track_cut!(reports, F, starts, route, method, dim(W)-1, opts)
    end
    throw(ArgumentError("unknown intersection method $method"))
end

function _collect_cut!(reports, sys, support, L, points, partial; workers = 1,
        certify_overdetermined = true, seed::UInt64 = UInt64(0))
    full = _sliced_system(support, L)
    if size(full, 1) < size(full, 2)
        coverage = partial ? :partial : :numerical
        push!(reports, (; stage = :merge, dimension = codim(L), slice = L,
            candidates = points, excluded = length(points),
            proved_excess = 0, excess_dd = 0, duplicates = Int[], unresolved = _Point[],
            overdet_confirmation = nothing, coverage))
        empty_cert = CertificationResult(Certificate[], Int[], Tuple{Int,Int}[])
        return _witness_with_proof(sys, support, L, _Point[], empty_cert, coverage, :untested, nothing)
    end
    eligible = _Point[x for x in points if _on_system(full, x)]
    square = _witness_square(support, L, certify_overdetermined)
    overdet_confirmation = nothing
    excess_dd_count = 0
    if !isnothing(square) && !isempty(eligible)
        od_conf = _confirm_overdetermined_roots(support, L, eligible; seed, workers)
        overdet_confirmation = (; od_conf.verdicts, od_conf.residuals, od_conf.steps)
        keep_e = [j for j in eachindex(eligible) if od_conf.verdicts[j] !== :excess_dd]
        excess_dd_count = length(eligible) - length(keep_e)
        excess_dd_count > 0 && (eligible = eligible[keep_e])
    end
    C = certify(something(square, full), eligible; workers)
    # Also rigorously reject any certified point whose root enclosure excludes zero on full.
    proved_excess = 0
    if !isnothing(square) && !isempty(eligible)
        excl = _interval_excludes_zero(support, certificates(C))
        proved_excess = count(excl)
    else
        excl = falses(length(eligible))
    end
    seen = Set{Int}()
    keep = Int[]
    duplicates = Int[]
    unresolved = _Point[]
    for (j, cls) in enumerate(C.classes)
        excl[j] && continue
        if cls == 0 || any(pair -> j in pair, C.undecided)
            push!(unresolved, eligible[j])
        elseif !(cls in seen)
            push!(seen, cls)
            push!(keep, j)
        else
            push!(duplicates, j)
        end
    end
    coverage = partial || !isempty(unresolved) ? :partial : :numerical
    push!(reports, (; stage = :merge, dimension = codim(L), slice = L,
        candidates = points, excluded = length(points) - length(eligible) + proved_excess,
        proved_excess, excess_dd = excess_dd_count, duplicates, unresolved,
        overdet_confirmation, coverage))
    _witness_subset(sys, support, L, eligible, C, keep, coverage; square)
end

struct _RegenOpts
    workers::Int
    checkpoints::Union{Nothing,_CheckpointDestination}
    checkpoint_revision::Int
    retry::Bool
    certified_tracking::Bool
    max_paths::Int
    batch_size::Int
    max_codim::Int
    trace_tol::Float64
    certify_overdetermined::Bool
end

Base.@nospecializeinfer @noinline function _intersect_level!(reports::Vector{NamedTuple},
    sets::Vector{WitnessSet}, sys::System, support::System, h::Expression, method::Symbol,
    rng::Random.Xoshiro, opts::_RegenOpts)
    candidates = Dict{Int,Vector{_Point}}()
    slices = Dict{Int,LinearSubspace}()
    start = length(reports)
    equation = System([h], variables(sys))
    trace_tol = opts.trace_tol
    containment_partial = false
    for W in sets
        d = dim(W)
        slices[d] = W.slice
        cls = _classify_on_equations(W.support, W.slice, equation, W.points;
            certs = certificates(_witness_certificates(W)),
            resample = !opts.certified_tracking, rng, workers = opts.workers)
        keep_ids, cut_ids = cls.on, cls.off
        trace_info = nothing
        torn = false
        # Live containment trace checksum: if W passes trace and splits into both
        # keep and cut, BOTH subsets must be unions of complete components.
        if 0 < d < ambient_dim(W) && !isempty(keep_ids) && !isempty(cut_ids) && !opts.certified_tracking
            tr = _parallel_trace_cache(W.support, W.points, W.slice;
                seed = rand(rng, UInt64), workers = opts.workers)
            if !isnothing(tr)
                err_all = _partition_trace_error(tr, collect(eachindex(W.points)))
                err_keep = _partition_trace_error(tr, keep_ids)
                err_cut = _partition_trace_error(tr, cut_ids)
                repaired = false
                if isfinite(err_all) && err_all < trace_tol &&
                        ((isfinite(err_keep) && err_keep >= trace_tol) ||
                         (isfinite(err_cut) && err_cut >= trace_tol))
                    # Suspect torn component: force perturbed-slice resample on all non-proved points.
                    cls2 = _classify_on_equations(W.support, W.slice, equation, W.points;
                        certs = certificates(_witness_certificates(W)),
                        dd_on_tol = 1e-28, dd_off_tol = 1e-2, resample = true, rng,
                        workers = opts.workers)
                    ek2 = isempty(cls2.on) ? 0.0 : _partition_trace_error(tr, cls2.on)
                    ec2 = isempty(cls2.off) ? 0.0 : _partition_trace_error(tr, cls2.off)
                    if isfinite(ek2) && ek2 < trace_tol && isfinite(ec2) && ec2 < trace_tol
                        cls = cls2
                        keep_ids, cut_ids = cls.on, cls.off
                        err_keep, err_cut = ek2, ec2
                        repaired = true
                    end
                end
                torn = isfinite(err_all) && err_all < trace_tol &&
                    ((isfinite(err_keep) && err_keep >= trace_tol) ||
                     (isfinite(err_cut) && err_cut >= trace_tol))
                trace_info = (; err_all, err_keep, err_cut, repaired)
            end
        end
        containment_partial |= torn || !isempty(cls.grey_zone)
        keep = W.points[keep_ids]
        cut = W.points[cut_ids]
        _progress(:containment; dimension = d, kept = length(keep), cut = length(cut))
        push!(reports, (; stage = :containment, dimension = d, equation,
            slice = W.slice, support = W.support, keep, cut,
            verdicts = cls.verdicts, grey_zone = cls.grey_zone, trace = trace_info, torn))
        isempty(keep) || append!(get!(candidates, d, _Point[]), keep)
        (isempty(cut) || d == 0 || degree(h, variables(sys)) == 0) && continue
        ambient_dim(W) - d >= opts.max_codim && continue
        slices[d-1] = LinearSubspace(W.slice.A[1:d-1,:], W.slice.b[1:d-1])
        new_points = _cut!(reports, W, cut, h, method, rng, opts)
        append!(get!(candidates, d-1, _Point[]), new_points)
    end
    partial = containment_partial || any(W -> W.coverage === :partial, sets) ||
        any(r -> get(r, :coverage, nothing) === :partial, @view reports[start+1:end])
    result = WitnessSet[]
    for d in sort!(collect(keys(candidates)); rev = true)
        W = _collect_cut!(reports, sys, support, slices[d], candidates[d], partial;
            workers = opts.workers, certify_overdetermined = opts.certify_overdetermined,
            seed = rand(rng, UInt64))
        _progress(:witnesses; dimension = d, count = degree(W), W.coverage, remaining = nothing)
        isempty(W.points) || push!(result, W)
    end
    result
end

"""
    regenerate(F; method=:u_generation, seed=0, certified_tracking=false, ...)

Intersect one equation at a time. Use a single flag of nested affine slices.
Keep the input sets until all output sets for that equation have been checked.
The result is a collection of witness candidates. Call `decompose` to split it.
"""
Base.@nospecializeinfer function regenerate(@nospecialize(F); method::Symbol = :u_generation,
    seed::Integer = 0, @nospecialize(progress = nothing),
    @nospecialize(target_parameters = nothing),
    threading::Bool = true, workers::Int = _default_workers(threading),
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
    certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
    @nospecialize(order = nothing), certify_overdetermined::Bool = false,
    max_codim::Integer = typemax(Int), recover::Bool = retry, trace_tol::Real = 1e-6,
    max_loops_no_progress::Union{Nothing,Int} = nothing)
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _regenerate_entry(F, progress, method, UInt64(seed), target_parameters, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size, order,
        certify_overdetermined, Int(max_codim), recover, Float64(trace_tol), mlnp)
end

Base.@nospecializeinfer @noinline function _regenerate_entry(@nospecialize(F),
    @nospecialize(progress), method::Symbol, seed::UInt64, @nospecialize(target_parameters),
    workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int,
    certified_tracking::Bool, retry::Bool, batch_size::Int, @nospecialize(order),
    certify_overdetermined::Bool, max_codim::Int, recover::Bool, trace_tol::Float64,
    max_loops_no_progress::Int)
    with_single_blas_thread() do
        _with_progress(progress, method, F, seed) do
            _regenerate_impl(F, method, seed, target_parameters, workers, checkpoints,
                checkpoint_revision, max_paths, certified_tracking, retry, batch_size, order,
                certify_overdetermined, max_codim, recover, trace_tol, max_loops_no_progress)
        end
    end
end

"""Return a vector of affine witness sets. Use `regenerate` to retain the path reports."""
Base.@nospecializeinfer function regeneration(@nospecialize(F); @nospecialize(sorted = true),
        @nospecialize(threading = nothing), @nospecialize(workers = nothing),
        @nospecialize(show_progress = false), method::Symbol = :u_generation,
        seed::Integer = 0, @nospecialize(target_parameters = nothing),
        @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
        certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
        recover::Bool = retry, trace_tol::Real = 1e-6,
        max_loops_no_progress::Union{Nothing,Int} = nothing)
    order = sorted === true ? nothing : sorted === false ? :input :
        sorted === :randomized ? sorted : throw(ArgumentError("invalid equation order"))
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    D = _regenerate_entry(_slice_system(F), show_progress, method, UInt64(seed),
        target_parameters, _worker_count(workers, threading), checkpoints, checkpoint_revision,
        Int(max_paths), certified_tracking, retry, batch_size, order, certify_overdetermined,
        Int(max_codim), recover, Float64(trace_tol), mlnp)
    witness_sets(D)
end

# Check every positive-dimensional intermediate layer before it supplies starts
# for the next equation (not only :partial layers, so silent losses are caught early).
# Require a two-orientation trace pass before accepting recovered witnesses.
Base.@nospecializeinfer function _recover_layer!(reports::Vector{NamedTuple},
    sets::Vector{WitnessSet}; seed::Integer, workers::Int, trace_tol::Real,
    recover::Bool = true, @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
    max_loops_no_progress::Int = 15)
    _recover_layer_impl!(reports, sets, UInt64(seed), workers, Float64(trace_tol), recover,
        checkpoints, checkpoint_revision, max_loops_no_progress)
end

Base.@nospecializeinfer @noinline function _recover_layer_impl!(reports::Vector{NamedTuple},
    sets::Vector{WitnessSet}, seed::UInt64, workers::Int, trace_tol::Float64, recover::Bool,
    @nospecialize(checkpoints), checkpoint_revision::Int, max_loops_no_progress::Int)
    for (i, W) in pairs(sets)
        0 < dim(W) < ambient_dim(W) || continue
        err = trace_test(W; seed, workers, polish = true)
        isfinite(err) && err >= trace_tol || continue
        if !recover
            sets[i] = WitnessSet(W.system, W.support, W.slice, W.points, W.certification,
                :partial, W.trace_status, W.square)
            push!(reports, (; stage = :recovery, dimension = dim(W), initial = degree(W),
                seeded = degree(W), found = degree(W), status = :skipped, trace_error = err,
                paths = 0, cycles = 0, accepted = false))
            continue
        end
        V, search = _search_witnesses_impl(W, err, workers, max_loops_no_progress, W.support,
            nothing, seed, trace_tol, checkpoints, checkpoint_revision)
        accepted = !isnothing(V) &&
            _two_orientation_trace_error(V.support, V.points, V.slice; seed, workers, trace_tol) < trace_tol
        if accepted
            sets[i] = V
        elseif W.coverage !== :partial
            sets[i] = WitnessSet(W.system, W.support, W.slice, W.points, W.certification,
                :partial, W.trace_status, W.square)
        end
        push!(reports, (; stage = :recovery, dimension = dim(W), search..., accepted))
    end
end

Base.@nospecializeinfer function _regenerate(@nospecialize(F); method::Symbol, seed::Integer,
    @nospecialize(target_parameters = nothing), workers::Int = 1,
    @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
    max_paths::Integer = typemax(Int), certified_tracking::Bool = false, retry::Bool = true,
    batch_size::Int = 64, @nospecialize(order = nothing),
    certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
    recover::Bool = retry, trace_tol::Real = 1e-6,
    max_loops_no_progress::Union{Nothing,Int} = nothing)
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _regenerate_impl(F, method, UInt64(seed), target_parameters, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size, order,
        certify_overdetermined, Int(max_codim), recover, Float64(trace_tol), mlnp)
end

Base.@nospecializeinfer @noinline function _regenerate_impl(@nospecialize(F), method::Symbol,
    seed::UInt64, @nospecialize(target_parameters), workers::Int, @nospecialize(checkpoints),
    checkpoint_revision::Int, max_paths::Int, certified_tracking::Bool, retry::Bool,
    batch_size::Int, @nospecialize(order), certify_overdetermined::Bool, max_codim::Int,
    recover::Bool, trace_tol::Float64, max_loops_no_progress::Int)
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    sys = _geometry_system(F, target_parameters)
    support = reduced_support(sys)
    m, n = size(support)
    method in (:u_generation, :regeneration) || throw(ArgumentError("unknown regeneration method"))
    batch_size > 0 && workers > 0 || throw(ArgumentError("expected positive batch size and workers"))
    opts = _RegenOpts(workers, checkpoints, checkpoint_revision, retry, certified_tracking,
        max_paths, batch_size, max_codim, trace_tol, certified_tracking || certify_overdetermined)
    vars = variables(sys)
    rng = Random.Xoshiro(seed)
    L = rand_subspace(n; dim = 0, rng)
    empty_sys = System(Expression[], vars)
    sets = [_checked_set(sys, empty_sys, L, [L.u0]; coverage = :degree_bound)]
    reports = NamedTuple[]
    perm = isnothing(order) ? sortperm(degrees(support)) :
        order === :input ? collect(1:m) :
        order === :randomized ? Random.randperm(rng, m) : collect(order)
    sort(perm) == collect(1:m) || throw(ArgumentError("invalid equation order"))
    rows = Expression[]
    limit = max_loops_no_progress < 0 ? 15 : max_loops_no_progress
    for (step, index) in enumerate(perm)
        h = expressions(support)[index]
        _progress(:layer; stage = :equation, step, total = m, index, degree = degree(h, vars))
        push!(rows, h)
        current = System(copy(rows), vars)
        sets = _intersect_level!(reports, sets, sys, current, h, method, rng, opts)
        isempty(sets) && break
        if step < m && !certified_tracking
            _recover_layer_impl!(reports, sets, seed + UInt64(step), workers, trace_tol,
                recover && limit > 0, checkpoints, checkpoint_revision, max(limit, 1))
        end
    end
    NumericalDecomposition(sys, sets, WitnessSet[], reports, seed)
end

"""Intersect with a polynomial or rational equation. Exclude poles of all original rows."""
Base.@nospecializeinfer function intersect_hypersurface(W::WitnessSet, h; seed::Integer = 0,
    method::Symbol = :u_generation,
    threading::Bool = true, workers::Int = _default_workers(threading),
    @nospecialize(checkpoints = nothing),
    checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
    certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
    certify_overdetermined::Bool = false, trace_tol::Real = 1e-6)
    _intersect_hypersurface_impl(W, Expression(h), UInt64(seed), method, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size,
        certify_overdetermined, Float64(trace_tol))
end

Base.@nospecializeinfer @noinline function _intersect_hypersurface_impl(W::WitnessSet,
    h::Expression, seed::UInt64, method::Symbol, workers::Int, @nospecialize(checkpoints),
    checkpoint_revision::Int, max_paths::Int, certified_tracking::Bool, retry::Bool,
    batch_size::Int, certify_overdetermined::Bool, trace_tol::Float64)
    vars = variables(W.system)
    sys = System([ModelKit.inline_defs(W.system); h], vars)
    polynomial = _numerator_system(sys)
    rational = polynomial !== sys
    reports = NamedTuple[]
    opts = _RegenOpts(workers, checkpoints, checkpoint_revision, retry, certified_tracking,
        max_paths, batch_size, typemax(Int), trace_tol,
        certified_tracking || certify_overdetermined || rational)
    h_red = _remove_powers(last(expressions(polynomial)))
    sets = _intersect_level!(reports, [W], polynomial, reduced_support(polynomial),
        h_red, method, Random.Xoshiro(seed), opts)
    D = NumericalDecomposition(polynomial, sets, WitnessSet[], reports, seed)
    rational ? _restrict_rational_domain(D, sys) : D
end
