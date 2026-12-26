export real_solutions, nreal, results, failed, singular, statistics, ResultStatistics, is_positive,
    newton, NewtonResult, solution, solve_many

"""Build a system from expressions. Specify the variable order when it matters."""
function solve(
        rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variable_ordering = nothing, variables = variable_ordering, parameters = nothing,
        variable_groups = nothing, kwargs...
    )
    F = System(rows; variables, parameters, variable_groups)
    return solve(F, args...; kwargs...)
end

function solve(
        start::AbstractVector{<:ModelKit.Symbolic},
        target::AbstractVector{<:ModelKit.Symbolic}, starts::AbstractVector;
        variables = nothing, kwargs...
    )
    vars = isnothing(variables) ? ModelKit.variables([start; target]) : variables
    return solve(System(start, vars), System(target, vars), starts; kwargs...)
end

function certify(
        rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variables = nothing, parameters = nothing, kwargs...
    )
    return certify(System(rows; variables, parameters), args...; kwargs...)
end

function paths_to_track(
        rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variable_ordering = nothing, variables = variable_ordering, parameters = nothing,
        variable_groups = nothing, kwargs...
    )
    return paths_to_track(System(rows; variables, parameters, variable_groups), args...; kwargs...)
end

"""Track the supplied zeros of G to F. As in v2, `gamma = 1` preserves the supplied phase. Set `gamma = nothing` for a random phase."""
function solve(
        G::_StartSystemInput, F::_StartSystemInput, starts::AbstractVector;
        seed = nothing, γ = 1, gamma = γ, start_parameters = nothing, target_parameters = nothing,
        projective = :auto, kwargs...
    )
    seed = _solve_seed(seed, get(kwargs, :checkpoints, nothing))
    g = _specialize_parameters(_unwrap_modelkit_system(G), start_parameters)
    f = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    starts = _starts(starts)
    patched, n_fixed, proj_groups = _projective_patch_info(g, nothing, seed, projective)
    if patched !== g
        g.variables == f.variables && g.variable_groups == f.variable_groups ||
            throw(ArgumentError("projective coordinates must agree"))
        starts = _chart_starts(g, patched, starts)
        g = patched
        f = _projective_input(f, nothing, seed, true)
    end
    size(g) == size(f) || throw(DimensionMismatch("start and target sizes differ"))
    isempty(g.parameters) && isempty(f.parameters) ||
        throw(ArgumentError("provide systems with fixed parameters"))
    phase = isnothing(gamma) ? cis(2π * rand(Random.Xoshiro(seed))) : ComplexF64(gamma)
    isfinite(phase) && !iszero(phase) || throw(ArgumentError("expected a finite nonzero gamma"))
    g_rows = ModelKit.inline_defs(g)
    n_orig = length(g_rows) - n_fixed
    start_rows = Expression[i <= n_orig ? phase * g_rows[i] : g_rows[i] for i in eachindex(g_rows)]
    start = System(start_rows, g.variables)
    return _with_run_info(
        solve(CoefficientHomotopy(InterpretedSystem(f), InterpretedSystem(start)), starts; kwargs...),
        seed, proj_groups
    )
end

# The path parameter `t` is the first parameter of the system.
function _symbolic_path(H::ModelKit.Homotopy, parameters)
    length(parameters) == length(H.parameters) || throw(DimensionMismatch("invalid parameter count"))
    F = System(H.expressions, H.variables, [H.t; H.parameters]; defs = H.defs)
    return ParameterHomotopy(InterpretedSystem(F), [1; parameters], [0; parameters])
end

"""
    Tracker(H::Homotopy; parameters = ComplexF64[], options = TrackerOptions())

A tracker for single paths of the homotopy `H`. `options` can be a named tuple.

```julia-repl
julia> @var x t;

julia> T = Tracker(Homotopy([x^2 - (4 - 3t)], [x], t));

julia> solution(track(T, [1.0], 1, 0))
1-element Vector{ComplexF64}:
 2.0 + 0.0im
```
"""
Tracker(H::ModelKit.Homotopy; parameters = ComplexF64[], options = TrackerOptions()) =
    Tracker(
    _symbolic_path(H, parameters);
    options = options isa NamedTuple ? _tracker_options(; options...) : options
)

"""
    track(T::Tracker, x, t₁, t₀ = 0; options...)

Track the solution `x` from `t₁` to `t₀`. The same as `track(T, x; from = t₁, to = t₀)`.
"""
track(T::Tracker, x::AbstractVector, t₁::Number, t₀::Number = 0; kwargs...) =
    track(T, x; from = t₁, to = t₀, kwargs...)

"""Track a symbolic homotopy from t = 1 to t = 0 with fixed parameters."""
function solve(
        H::ModelKit.Homotopy, starts::AbstractVector;
        parameters = ComplexF64[], seed = nothing, kwargs...
    )
    path = _symbolic_path(H, parameters)
    R = solve(path, starts; kwargs...)
    return isnothing(seed) ? R : _with_seed(R, seed)
end

# Paths and results of one target, for the progress counter of v2.
_target_counts(r::Result) = (paths = length(r.records), results = length(solutions(r)))
_target_counts(r) = (paths = 0, results = 0)

function _target_results(f, targets, transform_result, flatten)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    counter = targets isa AbstractVector ? _parameter_progress(length(targets)) : nothing
    function run_target(q)
        r = f(q)
        counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
        isnothing(transform_result) || return transform_result(r, q)
        return r isa ResultIterator ? r : (r, q)
    end
    values = if isnothing(scope)
        map(run_target, targets)
    else
        prefix = Any[]
        try
            for q in targets
                push!(prefix, run_target(q))
                scope.stopped && break
            end
        catch err
            _catch_interrupt(err) || rethrow()
        end
        map(identity, prefix)
    end
    Progress.finish_paths!(counter)
    return flatten ? collect(Iterators.flatten(values)) : values
end

function _parameter_progress(n)
    counter = Progress.path_progress(:parameters, n)
    counter === nothing || Progress.batch(:parameters, 0, n)
    return counter
end

function _sweep_worker_count(kwargs)
    nw = _worker_count(get(kwargs, :workers, nothing), get(kwargs, :threading, nothing))
    return max(1, min(Int(nw), Threads.nthreads(:default)))
end

function _replace_workers_kw(kwargs, workers::Int)
    nt = (; kwargs...)
    ks = Tuple(k for k in keys(nt) if k !== :workers && k !== :threading)
    vs = Tuple(getfield(nt, k) for k in ks)
    return merge(NamedTuple{ks}(vs), (; workers))
end

function _format_sweep_results(results, targets, transform_result, flatten)
    values = if isnothing(transform_result)
        map((r, q) -> r isa ResultIterator ? r : (r, q), results, targets)
    else
        map((r, q) -> transform_result(r, q), results, targets)
    end
    return flatten ? collect(Iterators.flatten(values)) : values
end

function _solve_many_subspaces(
        F, starts, target_subspaces;
        start_subspace::LinearSubspace,
        parameters = nothing,
        intrinsic::Union{Bool, Symbol} = :auto,
        projective::Union{Bool, Symbol} = :auto,
        complex_twist::Symbol = :auto,
        rng::Random.AbstractRNG = Random.Xoshiro(),
        certify::Union{Nothing, Symbol, CertifyMode.T} = CertifyMode.Auto,
        profile::Union{Symbol, SolveProfile.T} = SolveProfile.Default,
        transform_result = nothing,
        flatten::Bool = false,
        seed = nothing,
        kwargs...,
    )
    cert_m = _as_certify_mode(certify)
    prof_m = _as_solve_profile(profile)
    if get(kwargs, :iterator_only, false) || !isnothing(get(kwargs, :stop_early_cb, nothing))
        opts = (;
            start_subspace, parameters, intrinsic, projective, complex_twist, rng,
            certify = cert_m, profile = prof_m, kwargs...,
        )
        return _target_results(target_subspaces, transform_result, flatten) do L
            _with_seed(_solve_subspace(F, starts; target_subspace = L, opts...), seed)
        end
    end
    ts_list = collect(target_subspaces)
    isempty(ts_list) && return _format_sweep_results(Any[], ts_list, transform_result, flatten)

    # Compile the subspace homotopy (and extrinsic target certification system when intrinsic)
    # ONCE, then retarget/clone across target workers.
    base_seed = isnothing(seed) ? UInt64(rand(rng, UInt64)) : UInt64(hash(seed))
    H1 = linear_subspace_homotopy(
        F, start_subspace, ts_list[1];
        intrinsic, projective, p = parameters, complex_twist,
        rng = Random.Xoshiro(base_seed ⊻ UInt64(1))
    )
    is_ext = H1 isa ExtrinsicSubspaceHomotopy
    cert_eff = _solve_certification(H1, prof_m, cert_m)
    rtol = get(kwargs, :rtol, 1.0e-6)
    F_ext_base = (!is_ext && cert_eff !== CertifyMode.None) ?
        _build_extrinsic_target_system(H1.F, codim(ts_list[1]), H1.p_fixed) : nothing

    nw = _sweep_worker_count(kwargs)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    n_targets = length(ts_list)
    use_parallel = isnothing(scope) && nw > 1 && n_targets > 1 &&
        (n_targets >= nw || length(starts) < 4 * nw)

    if use_parallel
        nt = min(nw, n_targets)
        inner_w = max(1, nw ÷ nt)
        kw_in = _replace_workers_kw(kwargs, inner_w)
        # Warm shared structural/certification sequences serially before forking workers
        homotopy_lu(H1, size(H1)...)
        F_ext_base !== nothing && certification_system(F_ext_base)
        Hs = [k == 1 ? H1 : worker_homotopy(H1) for k in 1:nt]
        F_exts = F_ext_base === nothing ? nothing :
            [k == 1 ? F_ext_base : worker_system(F_ext_base) for k in 1:nt]
        cc_exts = F_exts === nothing ? nothing :
            _make_certify_caches(F_exts, nt)
        workers_data = [
            (
                Hs[k], F_exts === nothing ? nothing : F_exts[k],
                cc_exts === nothing ? nothing : cc_exts[k],
            ) for k in 1:nt
        ]
        raw_results = Vector{Any}(undef, n_targets)
        each_path(workers_data, n_targets) do wd, idx
            Hw, Fw, ccw = wd
            L = ts_list[idx]
            retarget_subspaces!(
                Hw, start_subspace, L;
                rng = Random.Xoshiro(base_seed ⊻ UInt64(idx))
            )
            R = if is_ext
                solve(Hw, starts; certify = cert_m, profile = prof_m, kw_in..., progress = false)
            else
                starts_H = Vector{ComplexF64}[start_coordinates(Hw, s) for s in starts]
                R_in = solve(Hw, starts_H; certify = cert_m, profile = prof_m, kw_in..., progress = false)
                _ambient_result(R_in, Hw, L, cert_m, prof_m; starts, rtol, F_ext_target = Fw, cert_cache = ccw)
            end
            raw_results[idx] = _with_seed(R, seed)
        end
        return _format_sweep_results(raw_results, ts_list, transform_result, flatten)
    end

    cc_ext1 = F_ext_base === nothing ? nothing : certify_cache(F_ext_base)
    idx_ref = Ref(0)
    return _target_results(ts_list, transform_result, flatten) do L
        idx = (idx_ref[] += 1)
        idx > 1 && retarget_subspaces!(
            H1, start_subspace, L;
            rng = Random.Xoshiro(base_seed ⊻ UInt64(idx))
        )
        if is_ext
            return _with_seed(solve(H1, starts; certify = cert_m, profile = prof_m, kwargs..., progress = false), seed)
        end
        starts_H = Vector{ComplexF64}[start_coordinates(H1, s) for s in starts]
        R_in = solve(H1, starts_H; certify = cert_m, profile = prof_m, kwargs..., progress = false)
        _with_seed(
            _ambient_result(
                R_in, H1, L, cert_m, prof_m; starts, rtol, F_ext_target = F_ext_base,
                cert_cache = cc_ext1
            ), seed
        )
    end
end

function _solve_from_starts(
        F, starts; p₁ = nothing, p₀ = nothing,
        start_parameters = p₁, target_parameters = p₀, projective = :auto,
        target_subspaces = nothing, transform_parameters = identity, transform_result = nothing,
        flatten = false, seed = nothing, kwargs...
    )
    if isnothing(start_parameters) && isnothing(target_parameters)
        haskey(kwargs, :start_subspace) || throw(
            ArgumentError(
                "to track start solutions, supply `start_parameters` and `target_parameters`, or " *
                    "`start_subspace` and `target_subspace`. To solve for fixed parameters `p`, use " *
                    "`solve(F; target_parameters = p)`"
            )
        )
        opts = (; kwargs..., projective)
        if !haskey(kwargs, :rng)
            seed = _solve_seed(seed, get(kwargs, :checkpoints, nothing))
            opts = (; opts..., rng = Random.Xoshiro(seed))
        end
        # Homogeneous equations on linear subspaces define points in projective space.
        if projective !== false && is_linear(kwargs[:start_subspace]) &&
                F isa Union{ModelKit.System, ModelKit.InterpretedSystem} && isnothing(get(kwargs, :parameters, nothing)) &&
                all(is_linear, something(target_subspaces, (get(kwargs, :target_subspace, kwargs[:start_subspace]),)))
            sys = Slices.projective_system(F, projective === true ? true : :auto, something(seed, 0))
            if Slices.is_charted(sys)
                starts = [Slices.check_on_chart(sys, x) for x in _starts(starts)]
                F, opts = sys, (; opts..., projective = :auto)
            end
        end
        isnothing(target_subspaces) && return _with_seed(_solve_subspace(F, starts; opts...), seed)
        return _solve_many_subspaces(
            F, starts, target_subspaces;
            transform_result, flatten, seed, opts...
        )
    end
    !isnothing(start_parameters) && !isnothing(target_parameters) && isnothing(target_subspaces) ||
        throw(ArgumentError("supply start_parameters and target_parameters together"))
    seed = _solve_seed(seed, get(kwargs, :checkpoints, nothing))
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || _throw_underdetermined(size(F)...)
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    if transform_parameters === identity && target_parameters isa AbstractVector{<:Number}
        length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
        return _with_run_info(
            solve(
                ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters),
                starts; kwargs...
            ),
            seed, proj_groups
        )
    end
    return _solve_many_parameters(
        F, starts, start_parameters, target_parameters;
        transform_parameters, transform_result, flatten, seed, proj_groups, kwargs...
    )
end

function _solve_many_parameters(
        F, starts, p, targets;
        transform_parameters, transform_result, flatten, seed, expected = nothing,
        iterator_only = false, bitmask = nothing, stop_early_cb = nothing,
        proj_groups = nothing, kwargs...
    )
    nw = _sweep_worker_count(kwargs)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    if !iterator_only && targets isa AbstractVector && Progress.observing(:solve)
        Progress.emit(
            :plan; homotopy = "Parameter Homotopy", paths = length(starts) * length(targets),
            workers = nw
        )
    end
    if !iterator_only && isnothing(scope) && nw > 1
        target_list = collect(targets)
        n_targets = length(target_list)
        if n_targets > 1 && (n_targets >= nw || length(starts) < 4 * nw)
            qs = Vector{Vector{ComplexF64}}(undef, n_targets)
            for idx in 1:n_targets
                q = transform_parameters(target_list[idx])
                length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
                qs[idx] = Vector{ComplexF64}(q)
            end
            nt = min(nw, n_targets)
            inner_w = max(1, nw ÷ nt)
            kw_in = _replace_workers_kw(kwargs, inner_w)
            S1 = Solver(F, AutoStartSystem(); start_parameters = p, seed, kw_in...)
            Ss = Vector{typeof(S1)}(undef, nt)
            Ss[1] = S1
            with_single_blas_thread() do
                @sync for k in 2:nt
                    Threads.@spawn :default begin
                        Ss[k] = Solver(worker_system(S1.base_H.F), AutoStartSystem(); start_parameters = p, seed, kw_in...)
                    end
                end
            end
            raw_results = Vector{Result}(undef, n_targets)
            counter = _parameter_progress(n_targets)
            each_path(Ss, n_targets) do Sw, idx
                raw_results[idx] = _with_run_info(
                    solve(
                        Sw, starts; start_parameters = p, target_parameters = qs[idx], expected,
                        stop_early_cb, progress = false
                    ),
                    seed, proj_groups
                )
                counter === nothing || Progress.advance_paths!(counter; _target_counts(raw_results[idx])...)
            end
            Progress.finish_paths!(counter)
            return _format_sweep_results(raw_results, target_list, transform_result, flatten)
        end
    end
    # Iterators can be consumed in any order. Never share a mutable target.
    S = iterator_only ? nothing : Solver(F, AutoStartSystem(); start_parameters = p, seed, kwargs...)
    return _target_results(targets, transform_result, flatten) do target
        q = transform_parameters(target)
        length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
        if iterator_only
            T = Solver(F, AutoStartSystem(); start_parameters = p, target_parameters = q, seed, kwargs...)
            return _with_run_info(
                solve(T, starts; iterator_only, bitmask, expected, progress = false),
                seed, proj_groups
            )
        end
        _with_run_info(
            solve(
                S, starts; start_parameters = p, target_parameters = q, expected,
                stop_early_cb, progress = false
            ),
            seed, proj_groups
        )
    end
end

function _solve_many_parameters_core(
        F, starts::AbstractVector, p::AbstractVector, target_list::AbstractVector,
        opts::SolveOptions;
        seed = nothing,
        proj_groups::Union{Nothing, Vector{Vector{Int}}} = nothing,
    )::Vector{Result}
    Base.require_one_based_indexing(target_list)
    n_targets = length(target_list)
    n_targets == 0 && return Result[]
    np = length(p)
    qs = Vector{Vector{ComplexF64}}(undef, n_targets)
    for idx in 1:n_targets
        q = target_list[idx]
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
        qs[idx] = Vector{ComplexF64}(q)
    end
    nw = max(1, min(opts.workers, Threads.nthreads(:default)))
    scope = get(task_local_storage(), _InterruptScope, nothing)
    if Progress.observing(:solve)
        Progress.emit(
            :plan; homotopy = "Parameter Homotopy", paths = length(starts) * n_targets,
            workers = nw
        )
    end
    exp_val = _resolve_expected(opts, opts.endgame_mode === EndgameMode.Disabled ? length(starts) : nothing)
    sopt_s = StartSystemOptions(; seed)
    if isnothing(scope) && nw > 1 && n_targets > 1 && (n_targets >= nw || length(starts) < 4 * nw)
        nt = min(nw, n_targets)
        inner_w = max(1, nw ÷ nt)
        opts_in = _merge_solve_options(opts; workers = inner_w)
        S1 = Solver(
            F, AutoStartSystem(), opts_in;
            eager_bootstrap = false, start_parameters = p, start_options = sopt_s
        )
        Ss = Vector{typeof(S1)}(undef, nt)
        Ss[1] = S1
        with_single_blas_thread() do
            @sync for k in 2:nt
                Threads.@spawn :default begin
                    Ss[k] = Solver(
                        worker_system(S1.base_H.F), AutoStartSystem(), opts_in;
                        eager_bootstrap = false, start_parameters = p, start_options = sopt_s
                    )
                end
            end
        end
        out = Vector{Result}(undef, n_targets)
        counter = _parameter_progress(n_targets)
        each_path(Ss, n_targets) do Sw, idx
            r = Progress.with(false, :solve, Sw.base_H, nothing; mode = :solve) do
                _with_run_info(
                    _with_checked_starts(Sw.base_H, starts, p) do valid
                        _solve_reusing_starts_impl(Sw, valid, p, qs[idx], exp_val, opts.rtol)
                    end,
                    seed, proj_groups
                )
            end::Result
            out[idx] = r
            counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
        end
        Progress.finish_paths!(counter)
        return out
    end
    S = Solver(
        F, AutoStartSystem(), opts;
        eager_bootstrap = false, start_parameters = p, start_options = sopt_s
    )
    out = Result[]
    sizehint!(out, n_targets)
    counter = _parameter_progress(n_targets)
    try
        for idx in 1:n_targets
            r = Progress.with(false, :solve, S.base_H, nothing; mode = :solve) do
                _with_run_info(
                    _with_checked_starts(S.base_H, starts, p) do valid
                        _solve_reusing_starts_impl(S, valid, p, qs[idx], exp_val, opts.rtol)
                    end,
                    seed, proj_groups
                )
            end::Result
            !isnothing(scope) && scope.stopped && (r = _stopped(r))
            push!(out, r)
            counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
            !isnothing(scope) && scope.stopped && break
        end
    catch err
        (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
    end
    Progress.finish_paths!(counter)
    return out
end

function _solve_many_subspaces_core(
        F, starts::AbstractVector, ts_list::AbstractVector{<:LinearSubspace},
        opts::SolveOptions;
        start_subspace::LinearSubspace,
        parameters = nothing,
        intrinsic::Union{Bool, Symbol} = :auto,
        projective::Union{Bool, Symbol} = :auto,
        complex_twist::Symbol = :auto,
        rng::Random.AbstractRNG = Random.Xoshiro(),
        seed = nothing,
    )::Vector{Result}
    Base.require_one_based_indexing(ts_list)
    n_targets = length(ts_list)
    n_targets == 0 && return Result[]
    base_seed = isnothing(seed) ? UInt64(rand(rng, UInt64)) : UInt64(hash(seed))
    H1 = linear_subspace_homotopy(
        F, start_subspace, ts_list[1];
        intrinsic, projective, p = parameters, complex_twist,
        rng = Random.Xoshiro(base_seed ⊻ UInt64(1))
    )
    is_ext = H1 isa ExtrinsicSubspaceHomotopy
    cert_eff = _solve_certification(H1, opts.profile, opts.certify)
    F_ext_base = (!is_ext && cert_eff !== CertifyMode.None) ?
        _build_extrinsic_target_system(H1.F, codim(ts_list[1]), H1.p_fixed) : nothing
    nw = max(1, min(opts.workers, Threads.nthreads(:default)))
    scope = get(task_local_storage(), _InterruptScope, nothing)
    if isnothing(scope) && nw > 1 && n_targets > 1 && (n_targets >= nw || length(starts) < 4 * nw)
        nt = min(nw, n_targets)
        inner_w = max(1, nw ÷ nt)
        opts_in = _merge_solve_options(opts; workers = inner_w)
        homotopy_lu(H1, size(H1)...)
        F_ext_base !== nothing && certification_system(F_ext_base)
        Hs = [k == 1 ? H1 : worker_homotopy(H1) for k in 1:nt]
        F_exts = F_ext_base === nothing ? nothing :
            [k == 1 ? F_ext_base : worker_system(F_ext_base) for k in 1:nt]
        cc_exts = F_exts === nothing ? nothing : _make_certify_caches(F_exts, nt)
        workers_data = [
            (
                Hs[k], F_exts === nothing ? nothing : F_exts[k],
                cc_exts === nothing ? nothing : cc_exts[k],
            ) for k in 1:nt
        ]
        out = Vector{Result}(undef, n_targets)
        counter = _parameter_progress(n_targets)
        each_path(workers_data, n_targets) do wd, idx
            Hw, Fw, ccw = wd
            L = ts_list[idx]
            retarget_subspaces!(
                Hw, start_subspace, L;
                rng = Random.Xoshiro(base_seed ⊻ UInt64(idx))
            )
            r = if is_ext
                solve(Hw, starts, opts_in; progress = false)
            else
                starts_H = Vector{ComplexF64}[start_coordinates(Hw, s) for s in starts]
                R_in = solve(Hw, starts_H, opts_in; progress = false)
                _ambient_result(
                    R_in, Hw, L, opts.certify, opts.profile;
                    starts, rtol = opts.rtol, F_ext_target = Fw, cert_cache = ccw
                )
            end
            out[idx] = r
            counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
        end
        Progress.finish_paths!(counter)
        return out
    end
    cc_ext1 = F_ext_base === nothing ? nothing : certify_cache(F_ext_base)
    out = Result[]
    sizehint!(out, n_targets)
    counter = _parameter_progress(n_targets)
    try
        for idx in 1:n_targets
            L = ts_list[idx]
            idx > 1 && retarget_subspaces!(
                H1, start_subspace, L;
                rng = Random.Xoshiro(base_seed ⊻ UInt64(idx))
            )
            r = if is_ext
                solve(H1, starts, opts; progress = false)
            else
                starts_H = Vector{ComplexF64}[start_coordinates(H1, s) for s in starts]
                R_in = solve(H1, starts_H, opts; progress = false)
                _ambient_result(
                    R_in, H1, L, opts.certify, opts.profile;
                    starts, rtol = opts.rtol, F_ext_target = F_ext_base, cert_cache = cc_ext1
                )
            end
            push!(out, r)
            counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
            !isnothing(scope) && scope.stopped && break
        end
    catch err
        (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
    end
    Progress.finish_paths!(counter)
    return out
end

"""
    solve_many(F, starts, target_parameters, opts = SolveOptions(); start_parameters, ...) -> Vector{Result}
    solve_many(F, starts, target_subspaces, opts = SolveOptions(); start_subspace, ...) -> Vector{Result}
    solve_many(F, alg::AbstractStartSystemAlgorithm, target_parameters, opts = SolveOptions();
               start_options = StartSystemOptions(), projective = :auto, ...) -> Vector{Result}
    solve_many(S::Solver, starts, target_parameters; ...) -> Vector{Result}
    solve_many(S::Solver, target_parameters; ...) -> Vector{Result}

Solve for a batch of target parameter vectors or linear subspaces, returning a
concretely typed `Vector{Result}` in target order. With `catch_interrupt = true`,
an interrupt returns the completed prefix of results.
"""
function solve_many(
        F::_StartSystemInput,
        starts_in::AbstractVector,
        target_parameters::AbstractVector,
        opts::SolveOptions = SolveOptions();
        start_parameters::AbstractVector,
        projective = :auto,
        seed = nothing,
        progress = :auto,
        show_progress = nothing,
        catch_interrupt::Bool = false,
    )::Vector{Result}
    starts = _starts(starts_in)
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || throw(ArgumentError("too few equations for parameter tracking"))
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    prog = Progress.option(progress, show_progress)
    return Progress.with(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> Result[], catch_interrupt) do
            _solve_many_parameters_core(
                F, starts, start_parameters, target_parameters, opts; seed, proj_groups
            )
        end
    end
end

function solve_many(
        F::_StartSystemInput,
        starts_in::AbstractVector,
        target_subspaces::AbstractVector{<:LinearSubspace},
        opts::SolveOptions = SolveOptions();
        start_subspace::LinearSubspace,
        parameters = nothing,
        intrinsic::Union{Bool, Symbol} = :auto,
        projective::Union{Bool, Symbol} = :auto,
        complex_twist::Symbol = :auto,
        rng::Random.AbstractRNG = Random.Xoshiro(),
        seed = nothing,
        progress = :auto,
        show_progress = nothing,
        catch_interrupt::Bool = false,
    )::Vector{Result}
    starts = _starts(starts_in)
    prog = Progress.option(progress, show_progress)
    return Progress.with(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> Result[], catch_interrupt) do
            _solve_many_subspaces_core(
                F, starts, target_subspaces, opts;
                start_subspace, parameters, intrinsic, projective,
                complex_twist, rng, seed
            )
        end
    end
end

function solve_many(
        F::_StartSystemInput,
        alg::AbstractStartSystemAlgorithm,
        target_parameters::AbstractVector,
        opts::SolveOptions = SolveOptions();
        start_options::StartSystemOptions = StartSystemOptions(),
        projective = :auto,
        progress = :auto,
        show_progress = nothing,
        catch_interrupt::Bool = false,
    )::Vector{Result}
    F isa Union{ModelKit.System, ModelKit.InterpretedSystem} || throw(
        ArgumentError("solving for many parameters needs a System or an InterpretedSystem")
    )
    Base.require_one_based_indexing(target_parameters)
    np = ModelKit.nparameters(F)
    for q in target_parameters
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
    end
    isempty(target_parameters) && return Result[]
    seed = start_options.seed
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    p0 = randn(rng, ComplexF64, np)
    sopt1 = StartSystemOptions(
        start_options.only_torus, start_options.balance, start_options.variable_groups,
        start_options.scaling, p0, seed, start_options.fixed_rows
    )
    prog = Progress.option(progress, show_progress)
    return Progress.with(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> Result[], catch_interrupt) do
            R0 = solve(F, alg, opts; start_options = sopt1, projective, progress = nothing)
            R0.stopped && return Result[]
            vg = start_options.variable_groups
            patched, _, proj_groups = _projective_patch_info(F, vg, seed, projective)
            starts = solutions(R0)
            F_eff = F
            if patched !== F
                starts = _chart_starts(_chart_scaling(_unwrap_modelkit_system(F), patched, vg), starts)
                F_eff = patched
            end
            res = _solve_many_parameters_core(
                F_eff, starts, p0, target_parameters, opts; seed, proj_groups
            )
            if start_options.only_torus
                F_cert = _unwrap_interpreted_system(F_eff)
                for idx in eachindex(res)
                    res[idx] = _filter_torus_boundary!(
                        res[idx]; F_cert, q_cert = ComplexF64.(target_parameters[idx])
                    )
                end
            end
            res
        end
    end
end

function solve_many(
        S::Solver,
        starts_in::AbstractVector,
        target_parameters::AbstractVector;
        start_parameters = nothing,
        expected = _UNSET,
        rtol::Real = S.rtol,
        progress = :auto,
        show_progress = nothing,
        catch_interrupt::Bool = false,
    )::Vector{Result}
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    Base.require_one_based_indexing(target_parameters)
    starts = _prepare_reusing_starts(S, starts_in)
    p = start_parameters === nothing ? copy(S.base_H.p) : Vector{ComplexF64}(start_parameters)
    np = length(S.base_H.p)
    length(p) == np || throw(DimensionMismatch("invalid start_parameters"))
    for q in target_parameters
        !(q isa Number) && length(q) == np ||
            throw(DimensionMismatch("invalid target_parameters"))
    end
    n_targets = length(target_parameters)
    rtol_f = Float64(rtol)
    exp_val = expected === _UNSET ? (S.endgame === nothing ? length(starts) : nothing) : expected
    own_starts = starts === S.base_starts && p == S.base_p0
    ss_name = own_starts ? S.start_system : :none
    prog = Progress.option(progress, show_progress)
    return Progress.with(prog, :solve, S.base_H, S.construction_seed; mode = :solve) do
        _with_interrupt_scope(() -> Result[], catch_interrupt) do
            scope = get(task_local_storage(), _InterruptScope, nothing)
            Progress.observing(:solve) && Progress.emit(
                :plan; homotopy = "Parameter Homotopy",
                paths = length(starts) * n_targets, workers = S.workers
            )
            out = Result[]
            sizehint!(out, n_targets)
            counter = _parameter_progress(n_targets)
            try
                for q in target_parameters
                    r = Progress.with(false, :solve, S.base_H, nothing; mode = :solve) do
                        _with_solver_info(
                            _with_checked_starts(S.base_H, starts, p) do valid
                                _solve_reusing_starts_impl(S, valid, p, q, exp_val, rtol_f)
                            end,
                            S, ss_name
                        )
                    end::Result
                    !isnothing(scope) && scope.stopped && (r = _stopped(r))
                    push!(out, r)
                    counter === nothing || Progress.advance_paths!(counter; _target_counts(r)...)
                    !isnothing(scope) && scope.stopped && break
                end
            catch err
                (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
            end
            Progress.finish_paths!(counter)
            out
        end
    end
end

function solve_many(
        S::Solver,
        target_parameters::AbstractVector;
        expected = nothing,
        rtol::Real = S.rtol,
        progress = :auto,
        show_progress = nothing,
        catch_interrupt::Bool = false,
    )::Vector{Result}
    isnothing(S.ab_initio) || throw(
        ArgumentError("Nonparametric Solver has 0 parameters; do not pass `target_parameters`.")
    )
    Base.require_one_based_indexing(target_parameters)
    np = length(S.base_H.p)
    for q in target_parameters
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
    end
    isempty(target_parameters) && return Result[]
    prog = Progress.option(progress, show_progress)
    rtol_f = Float64(rtol)
    return Progress.with(prog, :solve, S.base_H, S.construction_seed; mode = :solve) do
        _with_interrupt_scope(() -> Result[], catch_interrupt) do
            _ensure_bootstrapped!(S) && return Result[]
            bo = S.bootstrap_opts
            bo_torus = bo !== nothing && bo.only_torus
            res = solve_many(
                S, S.base_starts::Vector{Vector{ComplexF64}}, target_parameters;
                start_parameters = S.base_p0, expected, rtol = rtol_f,
                progress = nothing, catch_interrupt = false
            )
            if bo_torus
                for idx in eachindex(res)
                    res[idx] = _filter_torus_boundary!(
                        res[idx]; F_cert = S.base_H.F, q_cert = ComplexF64.(target_parameters[idx])
                    )
                end
            end
            res
        end
    end
end

"""
    certification(R)

The [`CertificationResult`](@ref) for the solutions of `R`, or `nothing` if they were not certified.
"""
certification(R::Result) = R.certification
"""
    is_positive(x; tol = 1e-8)
    is_positive(r; tol = 1e-8)

Returns `true` if all coordinates of the point `x`, or of the solution of the path result `r`, are
real and positive. For a certificate the answer is a proof.
"""
is_positive(x::AbstractVector; tol::Real = 1.0e-8) = all(z -> abs(imag(z)) <= tol && real(z) > 0, x)
is_positive(r::PathResult; kwargs...) = is_success(r) && is_positive(r.x; kwargs...)
"""
    ResultStatistics

Path and solution counts for a [`Result`](@ref). As in v2, `singular`
counts distinct singular endpoints and `singular_with_multiplicity` counts
paths to them. The properties `paths`, `regular` and `excess` are aliases
of `total`, `nonsingular` and `excess_solution`.
"""
Base.@kwdef struct ResultStatistics
    total::Int
    nonsingular::Int
    singular::Int
    singular_with_multiplicity::Int = singular
    real::Int
    real_nonsingular::Int
    real_singular::Int
    real_singular_with_multiplicity::Int = real_singular
    at_infinity::Int
    excess_solution::Int = 0
    failed::Int = 0
    unsure::Int = 0
    solutions::Int = nonsingular
    stopped::Bool = false
end

function Base.getproperty(s::ResultStatistics, name::Symbol)
    name === :paths && return s.total
    name === :regular && return s.nonsingular
    name === :excess && return s.excess_solution
    return getfield(s, name)
end
Base.propertynames(::ResultStatistics, private::Bool = false) =
    (fieldnames(ResultStatistics)..., :paths, :regular, :excess)
Base.show(io::IO, ::MIME"text/plain", s::ResultStatistics) = Printing.block(io) do io
    Printing.header(io, "ResultStatistics")
    println(io, "• paths tracked: ", s.total)
    println(io, "• nonsingular solutions: ", s.nonsingular, " (", s.real_nonsingular, " real)")
    if s.singular > 0
        println(io, "• singular solutions: ", s.singular, " (", s.real_singular, " real)")
        if s.singular_with_multiplicity != s.singular
            println(
                io, "• singular solutions with multiplicity: ", s.singular_with_multiplicity,
                " (", s.real_singular_with_multiplicity, " real)"
            )
        end
    end
    s.unsure > 0 && Printing.warnln(io, "• unsure endpoints: $(s.unsure)")
    s.failed > 0 && Printing.warnln(io, "• failed paths: $(s.failed)")
    s.at_infinity > 0 && println(io, "• at infinity: ", s.at_infinity)
    s.excess_solution > 0 && println(io, "• excess solutions: ", s.excess_solution)
    s.stopped && Printing.warnln(io, "• stopped early")
end

"""
    statistics(R::Result; real_atol = 1e-6, real_rtol = 0.0)

Count paths by outcome, distinct solutions and real solutions. Pass
`real_atol` and `real_rtol` to adjust the tolerances of [`is_real`](@ref).
For a `MonodromyResult` see `MonodromyStatistics`.
"""
statistics(R::Result; kwargs...) = ResultStatistics(R; kwargs...)
function ResultStatistics(R::Result; real_atol = 1.0e-6, real_rtol = 0.0, real_tol = nothing)
    atol = something(real_tol, real_atol)
    regular = singular_count = real_regular = real_singular = 0
    singular_paths = real_singular_paths = 0
    for r in _selected_paths(R)
        real_root = is_real(r, atol, real_rtol)
        if is_singular(r)
            m = something(multiplicity(r), 1)
            singular_count += 1
            singular_paths += m
            real_singular += real_root
            real_singular_paths += real_root ? m : 0
        else
            regular += 1
            real_regular += real_root
        end
    end
    return ResultStatistics(;
        total = ntracked(R), nonsingular = regular, singular = singular_count,
        singular_with_multiplicity = singular_paths, real = real_regular + real_singular,
        real_nonsingular = real_regular, real_singular,
        real_singular_with_multiplicity = real_singular_paths, at_infinity = nat_infinity(R),
        excess_solution = nexcess_solutions(R), failed = nfailed(R), unsure = length(R.unsure), stopped = R.stopped
    )
end

"""
    NewtonResult

The result of [`newton`](@ref) with the fields `return_code`, `x`, `iterations` (also `iters`),
`residual`, `accuracy` (the norm of the last correction), and `contraction_ratio`. Use
`is_success(r)` and `solution(r)`.
"""
struct NewtonResult
    return_code::Symbol
    x::Vector{ComplexF64}
    iterations::Int
    residual::Float64
    accuracy::Float64
    contraction_ratio::Float64
end
NewtonResult(code, x, k, residual) = NewtonResult(code, x, k, residual, NaN, NaN)
Base.getproperty(r::NewtonResult, s::Symbol) = s === :iters ? r.iterations : getfield(r, s)
Base.propertynames(::NewtonResult, private::Bool = false) = (fieldnames(NewtonResult)..., :iters)
accuracy(r::NewtonResult) = r.accuracy
residual(r::NewtonResult) = r.residual
is_success(r::NewtonResult) = r.return_code === :success
Base.show(io::IO, ::MIME"text/plain", r::NewtonResult) = Printing.block(io -> Printing.fieldnames_block(io, r), io)
"""
    solution(r)

The solution of the path result `r`, or of a [`NewtonResult`](@ref), as a `Vector{ComplexF64}`.
"""
solution(r::Union{NewtonResult, PathResult, TrackerResult}) = r.x

function _newton_nonzero_probe(G::InterpretedSystem, y::Vector{ComplexF64}, p)
    n = length(y)
    m = size(G, 1)
    nx = maximum(abs, y; init = 0.0)
    h = 0.05 * max(1.0, nx) / sqrt(Float64(max(1, n)))
    yp = Vector{ComplexF64}(undef, n)
    @inbounds for j in 1:n
        yp[j] = y[j] + h * cis(1.37 * j + 0.41)
    end
    up = Vector{ComplexF64}(undef, m)
    ModelKit.evaluate!(up, G, yp, p)
    return any(z -> isfinite(z) && !iszero(z), up)
end

export NewtonCache

"""
    NewtonCache(F)

Preallocate storage for repeated calls to [`newton`](@ref) on one system.
Use a separate cache for each concurrent call.
"""
struct NewtonCache
    work::CertifyCache
end
NewtonCache(F::System) = NewtonCache(CertifyCache(F))
# An interpreted input already has writable tapes and a shared certification cache.
# Each Newton workspace needs its own tapes as well as its own correction vector.
NewtonCache(F::Union{InterpretedSystem, SquaredSystem}) =
    NewtonCache(CertifyCache(worker_system(_unwrap_interpreted_system(F))))
Base.show(io::IO, c::NewtonCache) = print(io, "NewtonCache(", join(size(c.work.F), "×"), ")")

"""
    newton(F, x, p = nothing, norm = InfNorm(), cache = NewtonCache(F); options...)

Refine a point by Newton or least squares steps. Require both a small
coordinate correction and a small residual. This is a numerical test.

The residual must be at most `atol` in the infinity norm. Each correction
must be at most `max(atol, rtol * abs(x[i]))` in its coordinate. The same
bound applies to the norm of the correction with `norm(x)` as the scale.
If `atol = 0`, use `rtol` as the residual limit.
Use `max_iters` for the iteration limit and
`max_abs_norm_first_update` or `max_rel_norm_first_update` to reject a
large initial step. `contraction_factor` sets the required decrease between
successive steps for the first `min_contraction_iters` iterations.
"""
function newton(
        F::_StartSystemInput, x::AbstractVector, p = nothing,
        N::AbstractNorm = InfNorm(), cache::NewtonCache = NewtonCache(F);
        max_iters::Integer = 20, tol::Real = 1.0e-12, atol::Real = tol, rtol::Real = atol,
        extended_precision::Bool = true, contraction_factor::Real = 1.0,
        min_contraction_iters::Integer = typemax(Int), max_abs_norm_first_update::Real = Inf,
        max_rel_norm_first_update::Real = max_abs_norm_first_update
    )
    c = cache.work
    G = Certification.checked_cache_system(F, c)
    length(x) == size(G, 2) || throw(DimensionMismatch("invalid point dimension"))
    ModelKit.nparameters(G) == (isnothing(p) ? 0 : length(p)) || throw(DimensionMismatch("invalid parameters"))
    max_iters >= 0 && isfinite(atol) && isfinite(rtol) && atol >= 0 && rtol >= 0 &&
        max(atol, rtol) > 0 || throw(ArgumentError("invalid iteration limit or tolerance"))
    y = Vector{ComplexF64}(x)
    isnothing(p) || (c.pd .= p)
    scale = N(y)
    residual_limit = iszero(atol) ? rtol : atol
    previous = ratio = NaN
    a = contraction_factor
    for k in 0:max_iters
        all(isfinite, y) || return NewtonResult(:nonfinite, y, k, Inf)
        ok = jacobian_lu!(c, y, p)
        extended_precision && dd_residual!(c, y, p)
        residual = LinearAlgebra.norm(c.u, Inf)
        isfinite(residual) || return NewtonResult(:nonfinite, y, k, Inf)
        if iszero(residual)
            code = ok || _newton_nonzero_probe(G, y, p) ? :success : :singular
            return NewtonResult(code, y, k, 0.0, 0.0, k > 0 ? 0.0 : NaN)
        end
        ok || return NewtonResult(:singular, y, k, residual)
        LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
        all(isfinite, c.Δ) || return NewtonResult(:nonfinite, y, k, residual)
        step = N(c.Δ)
        ratio = step / previous
        if k == 0 && (step > max_abs_norm_first_update || step > max_rel_norm_first_update * scale)
            return NewtonResult(:rejected, y, k, residual, step, ratio)
        end
        # A large starting value or one large coordinate must not hide a
        # bad residual or a large correction in another coordinate.
        if residual <= residual_limit && step <= max(atol, rtol * N(y)) &&
                all(i -> abs(c.Δ[i]) <= max(atol, rtol * abs(y[i])), eachindex(y))
            return NewtonResult(:success, y, k, residual, step, ratio)
        end
        k == max_iters && return NewtonResult(:max_iters, y, k, residual, step, ratio)
        if k > 0 && k < min_contraction_iters && step >= a * previous
            return NewtonResult(:rejected, y, k, residual, step, ratio)
        end
        k > 0 && (a *= a)
        previous = step
        y .-= c.Δ
    end
    return
end

export fix_parameters, FixedParameterSystem

"""
    FixedParameterSystem(F, p)

The system `F` with the parameters `p`. The same as [`fix_parameters`](@ref).
"""
FixedParameterSystem(F::_StartSystemInput, p::AbstractVector) = fix_parameters(F, p)

function _polynomial_system(rows; parameters = nothing, variables = nothing, variable_groups = nothing)
    return System(rows; parameters, variables, variable_groups)
end
function solve(
        start::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike},
        target::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, starts::AbstractVector;
        variable_ordering = nothing, variables = variable_ordering, kwargs...
    )
    vars = isnothing(variables) ? ModelKit.mp_variables([collect(start); collect(target)]) : variables
    return solve(System(start; variables = vars), System(target; variables = vars), starts; kwargs...)
end
for op in (:solve, :certify, :paths_to_track)
    @eval function $op(
            rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, args...;
            parameters = nothing, variable_ordering = nothing,
            variables = variable_ordering, variable_groups = nothing, kwargs...
        )
        F = _polynomial_system(rows; parameters, variables, variable_groups)
        return $op(F, args...; kwargs...)
    end
end

function ModelKit.compose(outer::SquaredSystem, inner::_StartSystemInput)
    return ModelKit.compose(_unwrap_modelkit_system(outer), _unwrap_modelkit_system(inner))
end
function ModelKit.compose(outer::Union{System, InterpretedSystem}, inner::SquaredSystem)
    return ModelKit.compose(_unwrap_modelkit_system(outer), _unwrap_modelkit_system(inner))
end

"""Set all parameters in a system. Retain the exact binary value of each floating point input."""
function fix_parameters(F::_StartSystemInput, p::AbstractVector)
    sys = ModelKit.exact_system(_unwrap_modelkit_system(F))
    length(sys.parameters) == length(p) || throw(DimensionMismatch("invalid parameter count"))
    rows = ModelKit.subs(ModelKit.inline_defs(sys), sys.parameters => ModelKit.exactify_lit.(p))
    return System(rows, sys.variables; variable_groups = sys.variable_groups)
end

export semialgebraic_solver
"""
    semialgebraic_solver(; real_tol = 1e-8, kwargs...)

Load SemialgebraicSets to use HomotopyContinuation as an algebraic solver. It returns
numerical real regular solutions. It returns nothing if a finite set of
regular solutions could not be established.
"""
function semialgebraic_solver end

"""
    solve(f; options...)

Solve one equation `f = 0` in one variable.
"""
solve(f::ModelKit.Symbolic, args...; kwargs...) = solve([f], args...; kwargs...)

"""
    solve(F, L::LinearSubspace; options...)

Compute the isolated points of `F = 0` on the linear subspace `L`. The same as
`solve(F; target_subspace = L)`.
"""
solve(F::_StartSystemInput, L::LinearSubspace; kwargs...) = solve(F; target_subspace = L, kwargs...)
solve(F::_StartSystemInput, L::LinearSubspace, alg::AbstractStartSystemAlgorithm; kwargs...) =
    solve(F, alg; target_subspace = L, kwargs...)
