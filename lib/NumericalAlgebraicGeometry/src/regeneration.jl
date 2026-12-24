export regenerate, regeneration, intersect_hypersurface

# Use a reproducible name outside the user's variables. A global gensym
# counter would make identical homotopies miss their checkpoints.
_aux(name, vars) = unique_variable(name, vars, Variable[])

##########################################################################
## Intersection with a hypersurface
##
## `intersect_with_hypersurface!` moves the points of a witness set for V(f), on the slice
## L, to a witness superset for V(f, h). The slice L′ is L without its last row. It needs a
## start equation h₀ of degree d = deg h whose zeros on V(f) are known:
##
##   :u_regeneration   h₀ = uᵈ - 1 with one more variable u,
##   :regeneration     h₀ = ℓ₁⋯ℓ_d with random linear equations ℓⱼ.
##
## Hom1 moves the slice of the given points until they are zeros of (f, h₀) on K.
## Hom2 moves h₀ to h on the fixed slice K.
## Hom3 moves K to L′ ∩ {u = c}. It is not necessary for :regeneration, where K = L′.
##
## Hom1 is run first. If Hom2 cannot start from its endpoints, K or the ℓⱼ are sampled again.
##########################################################################

const HOM2_START_CHECK_TARGET = 0.99
const MAX_TRIALS_U_HOMOTOPY = 5

# The systems of one regeneration step. They do not depend on the slices, so all witness
# sets of the step share them.
#   f   the equations of the witness sets
#   E   [f; s₀h₀ + s₁h] with the parameters s = (s₀, s₁)
struct _StepSystems
    method::Symbol
    vars::Vector{Variable}
    u::Union{Nothing, Variable}
    f::System
    h::Expression
    d::Int
    E::Base.RefValue{Union{Nothing, InterpretedSystem}}
end

function _StepSystems(method::Symbol, f::System, h::Expression)
    method in (:u_regeneration, :regeneration) ||
        throw(ArgumentError("unknown intersection method $method"))
    vars = variables(f)
    u = method === :u_regeneration ? _aux(:cut_u, vars) : nothing
    return _StepSystems(
        method, vars, u, f, h, degree(h, vars),
        Ref{Union{Nothing, InterpretedSystem}}(nothing)
    )
end

# [f; s₀h₀ + s₁h]. The coefficients of the ℓⱼ are parameters as well.
function set_up_homotopy_system(S::_StepSystems)
    isnothing(S.E[]) || return S.E[]
    n = length(S.vars)
    x = isnothing(S.u) ? S.vars : [S.vars; S.u]
    s = [_aux(:cut_s0, x), _aux(:cut_s1, x)]
    if isnothing(S.u)
        c = [_aux(Symbol(:cut_l, i, :_, j), x) for i in 1:(n + 1), j in 1:S.d]
        h0 = prod(sum(c[i, j] * x[i] for i in 1:n) - c[n + 1, j] for j in 1:S.d)
        s = [s; vec(c)]
    else
        h0 = S.u^S.d - 1
    end
    return S.E[] = _quick_evaluator(System([expressions(S.f); s[1] * h0 + s[2] * S.h], x, s))
end

# Hom2 in the coordinates v of the slice {Yv + x₀}. The parameters are (Y, x₀, s).
# The trackers of Hom1 and Hom3 check their endpoints with the same evaluator.
_on_slice(S::_StepSystems, k::Int) = _intrinsic_target_system(set_up_homotopy_system(S), k, nothing)

# One leg. `workers` contains an `Endgame` for each thread. The start and target
# coordinates are those of the homotopy.
struct _LegTracker{E <: Endgame}
    workers::Vector{E}
end
function _LegTracker(H::AbstractSolverHomotopy, workers::Int; profile::Symbol = :default)
    options, _, _, endgame, _, _ = _resolve_solve_options(
        H, SolveTargets.All, _as_solve_profile(profile), nothing, nothing,
        CertifyMode.None, EndgameMode.Auto, nothing, DetourMode.Default
    )
    s = ones(size(H, 2))
    E = Endgame(H, _Point[]; options, endgame, scale = s)
    ET = typeof(E)
    return _LegTracker(
        ET[
            k == 1 ? E : Endgame(worker_homotopy(H), _Point[]; options, endgame, scale = s)
                for k in 1:max(1, min(workers, Threads.nthreads(:default)))
        ]
    )
end

_leg_homotopy(E::Endgame) = unwrap_homotopy(E.homotopy)
_leg_homotopy(T::_LegTracker) = _leg_homotopy(first(T.workers))
function _set_leg_target!(retarget!, T::_LegTracker)
    foreach(E -> retarget!(_leg_homotopy(E)), T.workers)
    return T
end

# The trackers scale each variable by the size of its start values.
function _set_leg_scale!(T::_LegTracker, starts)
    n = length(first(starts))
    s = Float64[maximum(x -> abs(x[i]), starts) for i in 1:n]
    iszero(maximum(s)) ? fill!(s, 1.0) : _replace_noise_scales!(s, 1.0e-8)
    for E in T.workers
        _refresh_endgame_worker!(E, s, last(target_system_and_params(E.homotopy)))
    end
    return
end

# A verdict that is accepted, as in `is_success(code) && !singular`.
is_accepted(r::PathRecord) = r.kind === :regular

function _track_leg_path(E::Endgame, x, id::Int, to_ambient)
    path, res = track_endgame(E, x)
    y = to_ambient(_leg_homotopy(E), isnothing(res) ? path.x : res.x)
    rec = PathRecord(id, path.status, y, 1, PathResult[], :none, :failed, 0, 0, nothing)
    isnothing(res) || set_verdict!(rec, with_fields(res; x = y, x_ext = nothing))
    return rec
end

# Track `starts` (ambient coordinates) along one leg and append a report. `check(E, x)` is a
# further test of a regular endpoint. With `fail_fast` stop at the first path that fails.
function track_leg!(
        reports, T::_LegTracker, starts::Vector{_Point}, opts; info, key,
        to_start, to_ambient, check = nothing, fail_fast::Bool = false
    )
    n = length(starts)
    accepted = fill(false, n)
    failed = Threads.Atomic{Bool}(false)
    coordinates = _Point[to_start(_leg_homotopy(T), x) for x in starts]
    _set_leg_scale!(T, coordinates)
    results = SolveResult[]
    rejected = Int[]
    legs = info.stage === :u_regeneration ? 3 : 1
    _progress_batch(info.stage, 0, n; info.leg, legs)
    for ids in Iterators.partition(1:n, opts.batch_size)
        R = _geometry_stage(
            opts.checkpoints, info.stage, (key, info.leg, starts[ids]),
            r -> length(r.records) == length(ids); revision = opts.checkpoint_revision
        ) do
            records = Vector{PathRecord}(undef, length(ids))
            each_path(view(T.workers, 1:min(length(T.workers), length(ids))), length(ids)) do E, k
                if fail_fast && failed[]
                    records[k] = PathRecord(k, :interrupted, starts[ids[k]], 1, PathResult[], :none)
                    return
                end
                r = _track_leg_path(E, coordinates[ids[k]], k, to_ambient)
                records[k] = r
                is_accepted(r) || (failed[] = true)
            end
            _leg_result(records)
        end
        push!(results, R)
        for (k, i) in enumerate(ids)
            accepted[i] = is_accepted(R.records[k])
        end
        if !isnothing(check)
            good = [i for i in ids if accepted[i]]
            each_path(
                view(1:length(T.workers), 1:min(length(T.workers), max(1, length(good)))),
                length(good)
            ) do w, k
                fail_fast && failed[] && return
                i = good[k]
                check(w, R.records[i - first(ids) + 1].x) && return
                accepted[i] = false
                failed[] = true
            end
            append!(rejected, (i for i in good if !accepted[i]))
        end
        _progress_batch(info.stage, last(ids), n; info.leg, legs)
        fail_fast && failed[] && break
    end
    records = PathRecord[r for R in results for r in R.records]
    retries, collisions = fail_fast && failed[] ? (NamedTuple[], Int[]) :
        _separate_endpoints!(records, accepted, T, coordinates, to_ambient)
    lost = count(r -> r.kind === :failed || r.kind === :none, records) + n - length(records) + length(rejected)
    singular = any(r -> r.kind === :singular, records)
    push!(
        reports, (;
            info..., paths = n, starts, result = results, retries,
            coverage = lost == 0 && !singular && isempty(collisions) ? :numerical : :partial,
            ready = lost == 0, collisions, probe_failed = rejected,
            aborted_early = fail_fast && failed[],
        )
    )
    return _Point[records[i].x for i in eachindex(records) if accepted[i]], all(accepted)
end

# Different paths have different regular endpoints. If two of them agree, one path jumped.
# Track these paths again with strict settings. Return the retries and the paths that still
# agree. A lost point can lie on a line. Then the trace test does not see that it is missing.
function _separate_endpoints!(records, accepted, T::_LegTracker, coordinates, to_ambient)
    colliding() = sort!(
        reduce(
            vcat, clusters([r.x for r in records], findall(accepted); rtol = 1.0e-8);
            init = Int[]
        )
    )
    ids = colliding()
    retries = NamedTuple[]
    isempty(ids) && return retries, ids
    strict = _LegTracker(worker_homotopy(first(T.workers).homotopy), 1; profile = :thorough)
    _set_leg_scale!(strict, coordinates)
    for i in ids
        r = _track_leg_path(only(strict.workers), coordinates[i], records[i].start, to_ambient)
        is_accepted(r) || continue
        records[i] = r
        push!(
            retries, (;
                index = i, reason = :collision,
                result = (; certified = true, return_code = :retracked, x = r.x),
            )
        )
    end
    return retries, colliding()
end

_leg_result(records) = SolveResult(
    records, Vector{Int}[], Int[], nothing, Int[],
    Dict{Symbol, Float64}(), nothing, nothing, singular_clusters!(records, 1.0e-6), :none, :all, false
)

# A singular endpoint is not a witness point. It either lies on a component of larger
# dimension or on a component that is not reduced, which regeneration cannot represent.
# `candidates[e]` are the witness points of dimension e on `slices[e]`. Move them to a slice
# through the endpoint. If one path ends there, the endpoint is explained.
function _explain_singular_endpoints!(reports, range, support, slices, candidates, rng, opts)
    n = nvariables(support)
    trackers = Dict{Int, _LegTracker}()
    for i in range
        r = reports[i]
        get(r, :coverage, :none) === :partial && haskey(r, :probe_failed) && !r.aborted_early || continue
        records = PathRecord[q for R in r.result for q in R.records]
        singular = findall(q -> q.kind === :singular, records)
        isempty(singular) && continue
        dims = sort!([e for e in keys(candidates) if r.dimension < e < n && !isempty(candidates[e])])
        decisions = NamedTuple[]
        for ids in _endpoint_groups(records, singular)
            x = _Point(records[first(ids)].x[1:n])
            _on_system(support, x; tol = 1.0e-8) || continue
            j = findfirst(dims) do e
                _ends_at(trackers, support, slices[e], candidates[e], x, rng, opts.workers)
            end
            isnothing(j) || push!(decisions, (; indices = ids, action = :membership, higher = dims[j]))
        end
        explained = sum(t -> length(t.indices), decisions; init = 0)
        done = explained == length(singular) && r.ready && isempty(r.collisions)
        reports[i] = merge(
            r, (;
                decisions, nonreduced = length(singular) - explained,
                coverage = done ? :numerical : :partial,
            )
        )
    end
    return
end

function _endpoint_groups(records, ids)
    groups = clusters([q.x for q in records], ids; rtol = 1.0e-6)
    grouped = Set{Int}(i for g in groups for i in g)
    return [groups; [[i] for i in ids if !(i in grouped)]]
end

function _ends_at(trackers, support, L::LinearSubspace, points, x, rng, workers)
    V = rand_subspace(x; codim = codim(L), real = false, rng)
    seed = rand(rng, UInt64)
    T = get!(trackers, codim(L)) do
        _LegTracker(_leg_geodesic(_evaluator(support), L, V, seed), workers)
    end
    _set_leg_target!(H -> retarget_subspaces!(H, L, V; rng = Random.Xoshiro(seed)), T)
    starts = _Point[start_coordinates(_leg_homotopy(T), p) for p in points]
    _set_leg_scale!(T, starts)
    found = Threads.Atomic{Bool}(false)
    each_path(view(T.workers, 1:min(length(T.workers), length(points))), length(points)) do E, k
        found[] && return
        r = _track_leg_path(E, starts[k], k, target_extrinsic)
        r.kind in (:regular, :singular) || return
        LinearAlgebra.norm(r.x - x, Inf) <= 1.0e-6 * max(1, LinearAlgebra.norm(x, Inf)) && (found[] = true)
    end
    return found[]
end

# Hom1 and Hom3 follow geodesics in the space of slices.
_leg_geodesic(F, V, W, seed; p = nothing) = IntrinsicSubspaceHomotopy(
    F, V, W; p,
    rng = Random.Xoshiro(seed)
)

"""
    intersect_with_hypersurface!(reports, S, L, points, rng, opts)

Move the witness `points` of `V(S.f)` on the slice `L` to `V(S.f, S.h)`. No point may lie on
`h = 0`. Return points on the slice given by all rows of `L` but the last one.
"""
function intersect_with_hypersurface!(reports, S::_StepSystems, L::LinearSubspace, points, rng, opts)
    n, k, d = length(S.vars), dim(L) + 1, S.d
    dimension = codim(L) - 1
    use_u = !isnothing(S.u)
    E = set_up_homotopy_system(S)
    A, b = ComplexF64.(L.A), ComplexF64.(L.b)
    keep = 1:dimension
    # `start`: the slice of the given points, `target`: the slice of the result.
    if use_u
        start = LinearSubspace([A zeros(dimension + 1)], b)
        target = LinearSubspace(
            [A[keep, :] zeros(dimension); zeros(1, n) 1],
            [b[keep]; randn(rng, ComplexF64)]
        )
        starts = _Point[[x; cispi(2j / d)] for j in 0:(d - 1) for x in points]
    else
        start, target = L, LinearSubspace(A[keep, :], b[keep])
        starts = _Point[copy(x) for x in points]
    end
    total = d * length(points)
    _progress(:paths; stage = S.method, dimension, total)

    random_slice() = use_u ? rand_subspace(n + 1; dim = k, rng) : target
    # The random data of one trial
    sample() = (;
        K = random_slice(), γ = cispi(2rand(rng)), seeds = (rand(rng, UInt64), rand(rng, UInt64)),
        ℓ = use_u ? zeros(ComplexF64, 0, 0) : randn(rng, ComplexF64, n + 1, d),
    )
    s_start(t) = [ComplexF64[1, 0]; vec(t.ℓ)]
    s_target(t) = [ComplexF64[0, t.γ]; vec(t.ℓ)]

    # The trackers are built once. Later trials only change their parameters.
    hom1 = hom2 = nothing
    in_K(t) = [vec(ComplexF64.(t.K.Y)); ComplexF64.(t.K.u0)]
    to_K(t) = (_, x) -> t.K.Y' * (x - t.K.u0)
    from_K(t) = (_, v) -> t.K.Y * v + t.K.u0
    geodesic_start(H, x) = start_coordinates(H, x)
    geodesic_end(H, v) = target_extrinsic(H, v)

    x1 = _Point[]
    complete = false
    first_report = length(reports) + 1
    trials = max(1, opts.retry ? opts.max_trials : 1)
    t = sample()
    key = (_checkpoint_hash(E.system), start.A, start.b, target.A, target.b, t)
    for trial in 1:trials
        if trial > 1
            t = sample()
            key = (_checkpoint_hash(E.system), start.A, start.b, target.A, target.b, t)
        end
        fail_fast = trial < trials
        q, r = [in_K(t); s_start(t)], [in_K(t); s_target(t)]
        if isnothing(hom2)
            hom2 = _LegTracker(ParameterHomotopy(_on_slice(S, k), q, r), opts.workers)
        else
            _set_leg_target!(H -> retarget_homotopy!(H, q, r), hom2)
        end
        check(w, x) = is_success(
            track(
                hom2.workers[w].tracker, t.K.Y' * (x - t.K.u0);
                to = HOM2_START_CHECK_TARGET
            )
        )
        x1 = _Point[]
        complete = true
        # One slice for u-regeneration, one for each linear factor for regeneration
        for j in 1:(use_u ? 1 : d)
            V, W = start, use_u ? t.K :
                LinearSubspace([A[keep, :]; transpose(t.ℓ[1:n, j])], [b[keep]; t.ℓ[n + 1, j]])
            if isnothing(hom1)
                F, p = use_u ? (E, s_start(t)) : (_evaluator(S.f), nothing)
                hom1 = _LegTracker(_leg_geodesic(F, V, W, t.seeds[1]; p), opts.workers)
            else
                _set_leg_target!(H -> retarget_subspaces!(H, V, W; rng = Random.Xoshiro(t.seeds[1])), hom1)
            end
            info = (;
                stage = use_u ? S.method : :prepare, dimension, leg = use_u ? 1 : j,
                system = use_u ? E.system : S.f, p = use_u ? s_start(t) : ComplexF64[],
                q = use_u ? s_start(t) : ComplexF64[], subspaces = (V, W, t.seeds[1]),
            )
            ends, ok = track_leg!(
                reports, hom1, starts, opts; info, key, to_start = geodesic_start,
                to_ambient = geodesic_end, check, fail_fast
            )
            append!(x1, ends)
            complete &= ok
            complete || !fail_fast || break
        end
        complete && break
        fail_fast || break
        _progress(:retry; action = use_u ? :new_slice : :new_factors)
        for i in first_report:length(reports)
            reports[i].stage === :retry_slice && continue
            push!(
                reports, (;
                    stage = :retry_slice, action = use_u ? :new_slice : :new_factors,
                    dimension, leg = reports[i].leg, failed_report = i,
                )
            )
        end
        first_report = length(reports) + 1
    end
    complete || !opts.warning || @warn string(
        "Some homotopy paths of the intersection step failed. The witness set for dimension ",
        dimension, " can be incomplete."
    )
    isempty(x1) && return x1

    x = isnothing(S.u) ? S.vars : [S.vars; S.u]
    info = (;
        stage = S.method, dimension, leg = use_u ? 2 : 1,
        system = System([expressions(E.system); _slice_rows(t.K, x)], x, E.system.parameters),
        p = s_start(t), q = s_target(t), subspaces = nothing,
    )
    x2, _ = track_leg!(reports, hom2, x1, opts; info, key, to_start = to_K(t), to_ambient = from_K(t))
    (use_u && !isempty(x2)) || return x2
    hom3 = _LegTracker(_leg_geodesic(E, t.K, target, t.seeds[2]; p = s_target(t)), opts.workers)
    info = (;
        stage = S.method, dimension, leg = 3, system = E.system, p = s_target(t), q = s_target(t),
        subspaces = (t.K, target, t.seeds[2]),
    )
    x3, _ = track_leg!(reports, hom3, x2, opts; info, key, to_start = geodesic_start, to_ambient = geodesic_end)
    return _Point[y[1:n] for y in x3]
end

# Track one path of a leg again. Used by `retrack`.
function _retrack_leg(r, x)
    V, W, seed = r.subspaces
    H = _leg_geodesic(_evaluator(r.system), V, W, seed; p = isempty(r.p) ? nothing : r.p)
    R = solve(H, [start_coordinates(H, x)]; profile = :thorough, targets = :all, certify = :none)
    return only(_ambient_result(R, H, W, :none, :thorough).records)
end

# The certified tracker moves all data on segments of parameters.
function _certified_intersection!(reports, W, points, h, method, rng, opts)
    vars = variables(W.support)
    e, d = degree(h, vars), dim(W) - 1
    fixed = _square_rows(W.support, codim(W), rng)
    slices = _slice_rows(W.slice, vars)
    fixed, old = [fixed; slices[1:(end - 1)]], last(slices)
    t = _aux(:cut_t, vars)
    γ = cispi(2rand(rng))
    linear() = sum(randn(rng, ComplexF64) * x for x in vars) - randn(rng, ComplexF64)
    if method === :u_regeneration
        u = _aux(:cut_u, [vars; t])
        a = _aux(:cut_a, [vars; t; u])
        b = _aux(:cut_b, [vars; t; u; a])
        aux = linear() + randn(rng, ComplexF64) * u
        F = System(
            [fixed; (1 - t) * (u^e - 1) + γ * t * h; (1 - a - b) * old + a * aux + b * u],
            [vars; u], [t, a, b]
        )
        starts = _Point[[x; cispi(2j / e)] for x in points for j in 0:(e - 1)]
        route = [_Point(p) for p in ([0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 0, 1])]
        ends = _certified_route!(reports, F, starts, route, method, d, opts)
        return _Point[x[1:(end - 1)] for x in ends]
    end
    factors = [linear() for _ in 1:e]
    route = [ComplexF64[0], ComplexF64[1]]
    starts = _Point[]
    for factor in factors
        move = System([fixed; (1 - t) * old + t * factor], vars, [t])
        append!(starts, _certified_route!(reports, move, points, route, :prepare, d + 1, opts))
    end
    F = System([fixed; (1 - t) * prod(factors) + γ * t * h], vars, [t])
    return _certified_route!(reports, F, starts, route, method, d, opts)
end

function _certified_route!(reports, F, starts, route, stage, d, opts)
    isempty(starts) && return _Point[]
    _progress(:paths; stage, dimension = d, total = length(starts))
    store = isnothing(opts.checkpoints) ? MemoryCheckpoints() : opts.checkpoints
    result = try
        checkpointed_certify_paths(
            store, F, starts, route; retry = opts.retry,
            workers = opts.workers, revision = opts.checkpoint_revision, batch_size = opts.batch_size
        )
    catch err
        err isa CheckpointRejected && err.stage === :certified_paths || rethrow()
        throw(CheckpointRejected(stage, err.key, merge(err.value, (; dimension = d))))
    end
    push!(
        reports, (;
            stage, dimension = d, system = F, route, paths = length(starts),
            coverage = :numerical, result,
        )
    )
    return _Point[copy(b.center) for b in result.boxes]
end

function _collect_cut!(
        reports, sys, support, L, points, partial; workers = 1,
        certify_overdetermined = true, seed::UInt64 = UInt64(0)
    )
    if length(support) < dim(L)
        coverage = partial ? :partial : :numerical
        push!(
            reports, (;
                stage = :merge, dimension = codim(L), slice = L,
                candidates = points, excluded = length(points),
                proved_excess = 0, excess_dd = 0, duplicates = Int[], unresolved = _Point[],
                overdet_confirmation = nothing, coverage,
            )
        )
        empty_cert = CertificationResult(Certificate[], Int[], Tuple{Int, Int}[])
        return _witness_with_proof(sys, support, L, _Point[], empty_cert, coverage, :untested, nothing)
    end
    checker = _OnSystemChecker(support, L)
    eligible = _Point[x for x in points if _on_system(checker, x)]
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
    C = _certify_witnesses(checker.spec, square, eligible; workers)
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
    push!(
        reports, (;
            stage = :merge, dimension = codim(L), slice = L,
            candidates = points, excluded = length(points) - length(eligible) + proved_excess,
            proved_excess, excess_dd = excess_dd_count, duplicates, unresolved,
            overdet_confirmation, coverage,
        )
    )
    return _witness_subset(sys, support, L, eligible, C, keep, coverage; square)
end

struct _RegenOpts{C}
    workers::Int
    checkpoints::C
    checkpoint_revision::Int
    retry::Bool
    certified_tracking::Bool
    max_paths::Int
    batch_size::Int
    max_codim::Int
    trace_tol::Float64
    certify_overdetermined::Bool
    max_trials::Int
    warning::Bool
end

Base.@nospecializeinfer @noinline function _intersect_level!(
        reports::Vector{NamedTuple},
        sets::Vector{WitnessSet}, sys::System, support::System, h::Expression, method::Symbol,
        rng::Random.Xoshiro, opts::_RegenOpts
    )
    candidates = Dict{Int, Vector{_Point}}()
    slices = Dict{Int, LinearSubspace}()
    start = length(reports)
    equation = length(support) == 1 ? support : System([h], variables(sys))
    trace_tol = opts.trace_tol
    containment_partial = false
    step_systems = nothing
    for W in sets
        d = dim(W)
        slices[d] = W.slice
        cls = _classify_on_equations(
            W.support, W.slice, equation, W.points;
            certs = certificates(_witness_certificates(W)),
            resample = !opts.certified_tracking, rng, workers = opts.workers
        )
        keep_ids, cut_ids = cls.on, cls.off
        trace_info = nothing
        torn = false
        # Live containment trace checksum: if W passes trace and splits into both
        # keep and cut, BOTH subsets must be unions of complete components.
        if 0 < d < ambient_dim(W) && !isempty(keep_ids) && !isempty(cut_ids) && !opts.certified_tracking
            tr = _parallel_trace_cache(
                W.support, W.points, W.slice;
                seed = rand(rng, UInt64), workers = opts.workers
            )
            if !isnothing(tr)
                err_all = _partition_trace_error(tr, collect(eachindex(W.points)))
                err_keep = _partition_trace_error(tr, keep_ids)
                err_cut = _partition_trace_error(tr, cut_ids)
                repaired = false
                if isfinite(err_all) && err_all < trace_tol &&
                        (
                        (isfinite(err_keep) && err_keep >= trace_tol) ||
                            (isfinite(err_cut) && err_cut >= trace_tol)
                    )
                    # Suspect torn component: force perturbed-slice resample on all non-proved points.
                    cls2 = _classify_on_equations(
                        W.support, W.slice, equation, W.points;
                        certs = certificates(_witness_certificates(W)),
                        dd_on_tol = 1.0e-28, dd_off_tol = 1.0e-2, resample = true, rng,
                        workers = opts.workers
                    )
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
                    (
                    (isfinite(err_keep) && err_keep >= trace_tol) ||
                        (isfinite(err_cut) && err_cut >= trace_tol)
                )
                trace_info = (; err_all, err_keep, err_cut, repaired)
            end
        end
        containment_partial |= torn || !isempty(cls.grey_zone)
        keep = W.points[keep_ids]
        cut = W.points[cut_ids]
        _progress(:containment; dimension = d, kept = length(keep), cut = length(cut))
        push!(
            reports, (;
                stage = :containment, dimension = d, equation,
                slice = W.slice, support = W.support, keep, cut,
                verdicts = cls.verdicts, grey_zone = cls.grey_zone, trace = trace_info, torn,
            )
        )
        isempty(keep) || append!(get!(candidates, d, _Point[]), keep)
        (isempty(cut) || d == 0 || degree(h, variables(sys)) == 0) && continue
        ambient_dim(W) - d >= opts.max_codim && continue
        slices[d - 1] = LinearSubspace(W.slice.A[1:(d - 1), :], W.slice.b[1:(d - 1)])
        # The first hypersurface is sliced directly by solving h on a line.
        first_cut = d == ambient_dim(W) && !opts.certified_tracking ?
            _try_hypersurface_line_slice(
                sys, equation, slices[d - 1], TotalDegree(), opts.workers,
                opts.max_paths
            ) : nothing
        new_points = if isnothing(first_cut)
            degree(h, variables(sys)) <= opts.max_paths ÷ length(cut) ||
                throw(ArgumentError("cut exceeds max_paths"))
            if opts.certified_tracking
                _certified_intersection!(reports, W, cut, h, method, rng, opts)
            else
                if isnothing(step_systems) || step_systems.f !== W.support
                    # Without a line there is no slice to move for :regeneration.
                    step_systems = _StepSystems(d == ambient_dim(W) ? :u_regeneration : method, W.support, h)
                end
                intersect_with_hypersurface!(reports, step_systems, W.slice, cut, rng, opts)
            end
        else
            push!(reports, last(first_cut))
            first(first_cut).points
        end
        append!(get!(candidates, d - 1, _Point[]), new_points)
    end
    opts.certified_tracking ||
        _explain_singular_endpoints!(reports, (start + 1):length(reports), support, slices, candidates, rng, opts)
    superseded = Set{Int}(r.failed_report for r in @view(reports[(start + 1):end]) if r.stage === :retry_slice)
    partial = containment_partial || any(W -> W.coverage === :partial, sets) ||
        any(
        i -> !(i in superseded) && get(reports[i], :coverage, nothing) === :partial,
        (start + 1):length(reports)
    )
    result = WitnessSet[]
    for d in sort!(collect(keys(candidates)); rev = true)
        W = _collect_cut!(
            reports, sys, support, slices[d], candidates[d], partial;
            workers = opts.workers, certify_overdetermined = opts.certify_overdetermined,
            seed = rand(rng, UInt64)
        )
        _progress(:witnesses; dimension = d, count = degree(W), W.coverage, remaining = nothing)
        isempty(W.points) || push!(result, W)
    end
    result
end

"""
    regenerate(F; method=:u_regeneration, seed=0, certified_tracking=false, ...)

Intersect one equation at a time. Use a single flag of nested affine slices.
Keep the input sets until all output sets for that equation have been checked.
The result is a collection of witness candidates. Call `decompose` to split it.

Every step starts paths at witness points. Therefore only components are found on which
the Jacobian has full rank, and the components of the first equations from which they arise
must have this property, too. The result is marked as partial if singular endpoints were
discarded that do not lie on a component of larger dimension. `order = :randomized`
replaces the equations by a random triangular system of the same degrees. This removes
the condition on the first equations, but it starts with the equations of largest degree.
Use `nid(F; method = :slices)` for components with multiplicities.

If the first part of an intersection step fails, a new random slice is used, at most
`max_trials_u_homotopy` times. `warning = false` hides the warning after the last attempt.
See Remark 2.5 and Theorem 5.1 in [arXiv:2608.01966](https://arxiv.org/abs/2608.01966).
"""
Base.@nospecializeinfer function regenerate(
        @nospecialize(F); method::Symbol = :u_regeneration,
        seed::Integer = 0, @nospecialize(progress = nothing),
        @nospecialize(target_parameters = nothing),
        threading::Bool = true, workers::Int = _default_workers(threading),
        @nospecialize(checkpoints::Union{Nothing, _CheckpointDestination} = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
        @nospecialize(order = nothing), certify_overdetermined::Bool = false,
        max_codim::Integer = typemax(Int), recover::Bool = retry, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing, fixed_rows::Int = 0,
        max_trials_u_homotopy::Int = MAX_TRIALS_U_HOMOTOPY, warning::Bool = true
    )
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _regenerate_entry(
        F, progress, method, UInt64(seed), target_parameters, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size, order,
        certify_overdetermined, Int(max_codim), recover, Float64(trace_tol), mlnp, fixed_rows,
        max_trials_u_homotopy, warning
    )
end

Base.@nospecializeinfer @noinline function _regenerate_entry(
        @nospecialize(F),
        @nospecialize(progress), method::Symbol, seed::UInt64, @nospecialize(target_parameters),
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, max_paths::Int,
        certified_tracking::Bool, retry::Bool, batch_size::Int, @nospecialize(order),
        certify_overdetermined::Bool, max_codim::Int, recover::Bool, trace_tol::Float64,
        max_loops_no_progress::Int, fixed_rows::Int, max_trials::Int, warning::Bool
    )
    with_single_blas_thread() do
        _with_progress(progress, method, F, seed) do
            _regenerate_impl(
                F, method, seed, target_parameters, workers, checkpoints,
                checkpoint_revision, max_paths, certified_tracking, retry, batch_size, order,
                certify_overdetermined, max_codim, recover, trace_tol, max_loops_no_progress, fixed_rows,
                max_trials, warning
            )
        end
    end
end

"""Return a vector of affine witness sets. Use `regenerate` to retain the path reports."""
Base.@nospecializeinfer function regeneration(
        @nospecialize(F); @nospecialize(sorted = true),
        @nospecialize(threading = nothing), @nospecialize(workers = nothing),
        @nospecialize(show_progress = false), method::Symbol = :u_regeneration,
        seed::Integer = 0, @nospecialize(target_parameters = nothing),
        @nospecialize(checkpoints::Union{Nothing, _CheckpointDestination} = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
        certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
        recover::Bool = retry, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing, fixed_rows::Int = 0,
        max_trials_u_homotopy::Int = MAX_TRIALS_U_HOMOTOPY, warning::Bool = true
    )
    order = sorted === true ? nothing : sorted === false ? :input :
        sorted === :randomized ? sorted : throw(ArgumentError("invalid equation order"))
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    D = _regenerate_entry(
        _slice_system(F), show_progress, method, UInt64(seed),
        target_parameters, _worker_count(workers, threading), checkpoints, checkpoint_revision,
        Int(max_paths), certified_tracking, retry, batch_size, order, certify_overdetermined,
        Int(max_codim), recover, Float64(trace_tol), mlnp, fixed_rows,
        max_trials_u_homotopy, warning
    )
    witness_supersets(D)
end

# Check every positive-dimensional intermediate layer before it supplies starts
# for the next equation (not only :partial layers, so silent losses are caught early).
# Require a two-orientation trace pass before accepting recovered witnesses.
Base.@nospecializeinfer function _recover_layer!(
        reports::Vector{NamedTuple},
        sets::Vector{WitnessSet}; seed::Integer, workers::Int, trace_tol::Real,
        recover::Bool = true, @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        max_loops_no_progress::Int = 15
    )
    _recover_layer_impl!(
        reports, sets, UInt64(seed), workers, Float64(trace_tol), recover,
        checkpoints, checkpoint_revision, max_loops_no_progress
    )
end

Base.@nospecializeinfer @noinline function _recover_layer_impl!(
        reports::Vector{NamedTuple},
        sets::Vector{WitnessSet}, seed::UInt64, workers::Int, trace_tol::Float64, recover::Bool,
        @nospecialize(checkpoints), checkpoint_revision::Int, max_loops_no_progress::Int
    )
    for (i, W) in pairs(sets)
        0 < dim(W) < ambient_dim(W) || continue
        err = trace_test(W; seed, workers, polish = true)
        isfinite(err) && err >= trace_tol || continue
        if !recover
            sets[i] = WitnessSet(
                W.system, W.support, W.slice, W.points, W.certification,
                :partial, W.trace_status, W.square
            )
            push!(
                reports, (;
                    stage = :recovery, dimension = dim(W), initial = degree(W),
                    seeded = degree(W), found = degree(W), status = :skipped, trace_error = err,
                    paths = 0, cycles = 0, accepted = false,
                )
            )
            continue
        end
        V, search = _search_witnesses_impl(
            W, err, workers, max_loops_no_progress, W.support,
            nothing, seed, trace_tol, checkpoints, checkpoint_revision
        )
        accepted = !isnothing(V) &&
            _two_orientation_trace_error(V.support, V.points, V.slice; seed, workers, trace_tol) < trace_tol
        if accepted
            sets[i] = V
        elseif W.coverage !== :partial
            sets[i] = WitnessSet(
                W.system, W.support, W.slice, W.points, W.certification,
                :partial, W.trace_status, W.square
            )
        end
        push!(reports, (; stage = :recovery, dimension = dim(W), search..., accepted))
    end
end

Base.@nospecializeinfer function _regenerate(
        @nospecialize(F); method::Symbol, seed::Integer,
        @nospecialize(target_parameters = nothing),
        threading::Bool = true, workers::Int = _default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        max_paths::Integer = typemax(Int), certified_tracking::Bool = false, retry::Bool = true,
        batch_size::Int = 64, @nospecialize(order = nothing),
        certify_overdetermined::Bool = false, max_codim::Integer = typemax(Int),
        recover::Bool = retry, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing
    )
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _regenerate_impl(
        F, method, UInt64(seed), target_parameters, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size, order,
        certify_overdetermined, Int(max_codim), recover, Float64(trace_tol), mlnp
    )
end

Base.@nospecializeinfer @noinline function _regenerate_impl(
        @nospecialize(F), method::Symbol,
        seed::UInt64, @nospecialize(target_parameters), workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, max_paths::Int, certified_tracking::Bool, retry::Bool,
        batch_size::Int, @nospecialize(order), certify_overdetermined::Bool, max_codim::Int,
        recover::Bool, trace_tol::Float64, max_loops_no_progress::Int, fixed_rows::Int = 0,
        max_trials::Int = MAX_TRIALS_U_HOMOTOPY, warning::Bool = true
    )
    max_codim >= 0 || throw(ArgumentError("negative maximum codimension"))
    sys = _geometry_system(F, target_parameters)
    support = reduced_support(sys)
    m, n = size(support)
    method in (:u_regeneration, :regeneration) || throw(ArgumentError("unknown regeneration method"))
    batch_size > 0 && workers > 0 || throw(ArgumentError("expected positive batch size and workers"))
    opts = _RegenOpts(
        workers, checkpoints, checkpoint_revision, retry, certified_tracking,
        max_paths, batch_size, max_codim, trace_tol, certified_tracking || certify_overdetermined,
        max(max_trials, 1), warning
    )
    vars = variables(sys)
    rng = Random.Xoshiro(seed)
    L = rand_subspace(n; dim = 0, rng)
    empty_sys = System(Expression[], vars)
    sets = [_checked_set(sys, empty_sys, L, [L.u0]; coverage = :degree_bound)]
    reports = NamedTuple[]
    perm = isnothing(order) ? sortperm(degrees(support)) :
        order === :input ? collect(1:m) :
        order === :randomized ? sortperm(degrees(support); rev = true) : collect(order)
    # Chart equations come last in `F`. Intersect them first and keep them as they are.
    if fixed_rows > 0 && m == length(sys)
        chart = (m - fixed_rows + 1):m
        perm = [chart; filter(!in(chart), perm)]
    end
    sort(perm) == collect(1:m) || throw(ArgumentError("invalid equation order"))
    # A random triangular system gᵢ = Σ_{j≥i} cᵢⱼfⱼ with decreasing degrees. The first i of
    # the gⱼ generate the same ideal as i general combinations of all fⱼ (Proposition 5.3 in
    # arXiv:2608.01966), but gᵢ has the degree of fᵢ.
    equations = copy(expressions(support))
    if order === :randomized
        body = fixed_rows > 0 && m == length(sys) ? filter(<=(m - fixed_rows), perm) : perm
        for i in eachindex(body)
            equations[body[i]] = sum(randn(rng, ComplexF64) * equations[body[j]] for j in i:length(body))
        end
    end
    rows = Expression[]
    limit = max_loops_no_progress < 0 ? 15 : max_loops_no_progress
    for (step, index) in enumerate(perm)
        h = equations[index]
        _progress(:layer; stage = :equation, step, total = m, index, degree = degree(h, vars))
        push!(rows, h)
        # All combinations together have the same zeros as F.
        current = order === :randomized && step == m ? support : System(copy(rows), vars)
        sets = _intersect_level!(reports, sets, sys, current, h, method, rng, opts)
        isempty(sets) && break
        if step < m && !certified_tracking
            _recover_layer_impl!(
                reports, sets, seed + UInt64(step), workers, trace_tol,
                recover && limit > 0, checkpoints, checkpoint_revision, max(limit, 1)
            )
        end
    end
    NumericalDecomposition(sys, sets, WitnessSet[], reports, seed)
end

"""Intersect with a polynomial or rational equation. Exclude poles of all original rows."""
Base.@nospecializeinfer function intersect_hypersurface(
        W::WitnessSet, h; seed::Integer = 0,
        method::Symbol = :u_regeneration,
        threading::Bool = true, workers::Int = _default_workers(threading),
        @nospecialize(checkpoints = nothing),
        checkpoint_revision::Int = 1, max_paths::Integer = typemax(Int),
        certified_tracking::Bool = false, retry::Bool = true, batch_size::Int = 64,
        certify_overdetermined::Bool = false, trace_tol::Real = 1.0e-6,
        max_trials_u_homotopy::Int = MAX_TRIALS_U_HOMOTOPY, warning::Bool = true
    )
    _intersect_hypersurface_impl(
        W, Expression(h), UInt64(seed), method, workers, checkpoints,
        checkpoint_revision, Int(max_paths), certified_tracking, retry, batch_size,
        certify_overdetermined, Float64(trace_tol), max_trials_u_homotopy, warning
    )
end

Base.@nospecializeinfer @noinline function _intersect_hypersurface_impl(
        W::WitnessSet,
        h::Expression, seed::UInt64, method::Symbol, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, max_paths::Int, certified_tracking::Bool, retry::Bool,
        batch_size::Int, certify_overdetermined::Bool, trace_tol::Float64, max_trials::Int, warning::Bool
    )
    W = _component_witness(W; workers)
    vars = variables(W.system)
    sys = System([ModelKit.inline_defs(W.system); h], vars)
    polynomial = _numerator_system(sys)
    rational = polynomial !== sys
    reports = NamedTuple[]
    opts = _RegenOpts(
        workers, checkpoints, checkpoint_revision, retry, certified_tracking,
        max_paths, batch_size, typemax(Int), trace_tol,
        certified_tracking || certify_overdetermined || rational, max(max_trials, 1), warning
    )
    h_red = _remove_powers(last(expressions(polynomial)))
    sets = _intersect_level!(
        reports, [W], polynomial, reduced_support(polynomial),
        h_red, method, Random.Xoshiro(seed), opts
    )
    # The trace test detects lost points. Fill them up with monodromy.
    certified_tracking || _recover_layer_impl!(
        reports, sets, seed, workers, trace_tol, retry,
        checkpoints, checkpoint_revision, 15
    )
    warning && any(r -> r.stage === :merge && r.coverage === :partial, reports) &&
        @warn "the intersection can be incomplete: singular or failed paths were left out. See the field `reports`"
    D = NumericalDecomposition(polynomial, sets, WitnessSet[], reports, seed)
    rational ? _restrict_rational_domain(D, sys) : D
end
