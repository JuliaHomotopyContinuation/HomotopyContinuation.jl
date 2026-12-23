export real_solutions, nreal, results, failed, singular, statistics, ResultStatistics, is_positive,
    newton, NewtonResult, solution, solve_many

"""Build a system from expressions. Specify the variable order when it matters."""
function solve(
        rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...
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
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...
    )
    return paths_to_track(System(rows; variables, parameters, variable_groups), args...; kwargs...)
end

"""Track the supplied zeros of G to F. A seed selects a phase for the start equations."""
function solve(
        G::_StartSystemInput, F::_StartSystemInput, starts::AbstractVector;
        seed = nothing, gamma = nothing, start_parameters = nothing, target_parameters = nothing,
        projective = :auto, kwargs...
    )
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
    return _with_projective_groups(
        solve(CoefficientHomotopy(InterpretedSystem(f), InterpretedSystem(start)), starts; kwargs...),
        proj_groups
    )
end

"""Track a symbolic homotopy from t = 1 to t = 0 with fixed parameters."""
function solve(
        H::ModelKit.Homotopy, starts::AbstractVector;
        parameters = ComplexF64[], seed = nothing, kwargs...
    )
    length(parameters) == length(H.parameters) || throw(DimensionMismatch("invalid parameter count"))
    F = System(H.expressions, H.variables, [H.t; H.parameters]; defs = H.defs)
    path = ParameterHomotopy(InterpretedSystem(F), [1; parameters], [0; parameters])
    return solve(path, starts; kwargs...)
end

# Paths and results of one target, for the progress counter of v2.
_target_counts(r::SolveResult) = (paths = length(r.records), results = length(solutions(r)))
_target_counts(r) = (paths = 0, results = 0)

function _target_results(f, targets, transform_result, flatten)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    counter = targets isa AbstractVector ? _parameter_progress(length(targets)) : nothing
    function run_target(q)
        r = f(q)
        counter === nothing || _advance_paths!(counter; _target_counts(r)...)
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
    _finish_paths!(counter)
    return flatten ? collect(Iterators.flatten(values)) : values
end

function _parameter_progress(n)
    counter = _path_progress(:parameters, n)
    counter === nothing || _progress_batch(:parameters, 0, n)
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
            _solve_subspace(F, starts; target_subspace = L, opts...)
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
            raw_results[idx] = if is_ext
                solve(Hw, starts; certify = cert_m, profile = prof_m, kw_in..., progress = false)
            else
                starts_H = Vector{ComplexF64}[start_coordinates(Hw, s) for s in starts]
                R_in = solve(Hw, starts_H; certify = cert_m, profile = prof_m, kw_in..., progress = false)
                _ambient_result(R_in, Hw, L, cert_m, prof_m; F_ext_target = Fw, cert_cache = ccw)
            end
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
            return solve(H1, starts; certify = cert_m, profile = prof_m, kwargs..., progress = false)
        end
        starts_H = Vector{ComplexF64}[start_coordinates(H1, s) for s in starts]
        R_in = solve(H1, starts_H; certify = cert_m, profile = prof_m, kwargs..., progress = false)
        _ambient_result(R_in, H1, L, cert_m, prof_m; F_ext_target = F_ext_base, cert_cache = cc_ext1)
    end
end

function _solve_from_starts(
        F, starts; p₁ = nothing, p₀ = nothing,
        start_parameters = p₁, target_parameters = p₀, projective = :auto,
        target_subspaces = nothing, transform_parameters = identity, transform_result = nothing,
        flatten = false, seed = nothing, kwargs...
    )
    if isnothing(start_parameters) && isnothing(target_parameters)
        opts = (; kwargs..., projective)
        isnothing(seed) || haskey(kwargs, :rng) || (opts = (; opts..., rng = Random.Xoshiro(seed)))
        isnothing(target_subspaces) && return _solve_subspace(F, starts; opts...)
        return _solve_many_subspaces(
            F, starts, target_subspaces;
            transform_result, flatten, seed, opts...
        )
    end
    !isnothing(start_parameters) && !isnothing(target_parameters) && isnothing(target_subspaces) ||
        throw(ArgumentError("supply start_parameters and target_parameters together"))
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || throw(ArgumentError("too few equations for parameter tracking"))
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    if transform_parameters === identity && target_parameters isa AbstractVector{<:Number}
        length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
        return _with_projective_groups(
            solve(
                ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters),
                starts; kwargs...
            ),
            proj_groups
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
    if !iterator_only && targets isa AbstractVector && _observing(:solve)
        _progress(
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
            S1 = Solver(F, AutoStartSystem(); eager_bootstrap = false, start_parameters = p, seed, kw_in...)
            Ss = Vector{typeof(S1)}(undef, nt)
            Ss[1] = S1
            with_single_blas_thread() do
                @sync for k in 2:nt
                    Threads.@spawn :default begin
                        Ss[k] = Solver(worker_system(S1.base_H.F), AutoStartSystem(); eager_bootstrap = false, start_parameters = p, seed, kw_in...)
                    end
                end
            end
            raw_results = Vector{SolveResult}(undef, n_targets)
            counter = _parameter_progress(n_targets)
            each_path(Ss, n_targets) do Sw, idx
                raw_results[idx] = _with_projective_groups(
                    solve(
                        Sw, starts; start_parameters = p, target_parameters = qs[idx], expected,
                        stop_early_cb, progress = false
                    ),
                    proj_groups
                )
                counter === nothing || _advance_paths!(counter; _target_counts(raw_results[idx])...)
            end
            _finish_paths!(counter)
            return _format_sweep_results(raw_results, target_list, transform_result, flatten)
        end
    end
    # Iterators can be consumed in any order. Never share a mutable target.
    S = iterator_only ? nothing : Solver(F, AutoStartSystem(); eager_bootstrap = false, start_parameters = p, seed, kwargs...)
    return _target_results(targets, transform_result, flatten) do target
        q = transform_parameters(target)
        length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
        if iterator_only
            T = Solver(F, AutoStartSystem(); eager_bootstrap = false, start_parameters = p, target_parameters = q, seed, kwargs...)
            return _with_projective_groups(
                solve(T, starts; iterator_only, bitmask, expected, progress = false),
                proj_groups
            )
        end
        _with_projective_groups(
            solve(
                S, starts; start_parameters = p, target_parameters = q, expected,
                stop_early_cb, progress = false
            ),
            proj_groups
        )
    end
end

function _solve_many_parameters_core(
        F, starts::AbstractVector, p::AbstractVector, target_list::AbstractVector,
        opts::SolveOptions;
        seed = nothing,
        proj_groups::Union{Nothing, Vector{Vector{Int}}} = nothing,
    )::Vector{SolveResult}
    Base.require_one_based_indexing(target_list)
    n_targets = length(target_list)
    n_targets == 0 && return SolveResult[]
    np = length(p)
    qs = Vector{Vector{ComplexF64}}(undef, n_targets)
    for idx in 1:n_targets
        q = target_list[idx]
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
        qs[idx] = Vector{ComplexF64}(q)
    end
    nw = max(1, min(opts.workers, Threads.nthreads(:default)))
    scope = get(task_local_storage(), _InterruptScope, nothing)
    if _observing(:solve)
        _progress(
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
        out = Vector{SolveResult}(undef, n_targets)
        counter = _parameter_progress(n_targets)
        each_path(Ss, n_targets) do Sw, idx
            r = _with_progress(false, :solve, Sw.base_H, nothing; mode = :solve) do
                _with_projective_groups(
                    _solve_reusing_starts_impl(Sw, starts, p, qs[idx], exp_val, opts.rtol),
                    proj_groups
                )
            end::SolveResult
            out[idx] = r
            counter === nothing || _advance_paths!(counter; _target_counts(r)...)
        end
        _finish_paths!(counter)
        return out
    end
    S = Solver(
        F, AutoStartSystem(), opts;
        eager_bootstrap = false, start_parameters = p, start_options = sopt_s
    )
    out = SolveResult[]
    sizehint!(out, n_targets)
    counter = _parameter_progress(n_targets)
    try
        for idx in 1:n_targets
            r = _with_progress(false, :solve, S.base_H, nothing; mode = :solve) do
                _with_projective_groups(
                    _solve_reusing_starts_impl(S, starts, p, qs[idx], exp_val, opts.rtol),
                    proj_groups
                )
            end::SolveResult
            !isnothing(scope) && scope.stopped && (r = _stopped(r))
            push!(out, r)
            counter === nothing || _advance_paths!(counter; _target_counts(r)...)
            !isnothing(scope) && scope.stopped && break
        end
    catch err
        (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
    end
    _finish_paths!(counter)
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
    )::Vector{SolveResult}
    Base.require_one_based_indexing(ts_list)
    n_targets = length(ts_list)
    n_targets == 0 && return SolveResult[]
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
        out = Vector{SolveResult}(undef, n_targets)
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
                _ambient_result(R_in, Hw, L, opts.certify, opts.profile; F_ext_target = Fw, cert_cache = ccw)
            end
            out[idx] = r
            counter === nothing || _advance_paths!(counter; _target_counts(r)...)
        end
        _finish_paths!(counter)
        return out
    end
    cc_ext1 = F_ext_base === nothing ? nothing : certify_cache(F_ext_base)
    out = SolveResult[]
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
                    F_ext_target = F_ext_base, cert_cache = cc_ext1
                )
            end
            push!(out, r)
            counter === nothing || _advance_paths!(counter; _target_counts(r)...)
            !isnothing(scope) && scope.stopped && break
        end
    catch err
        (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
    end
    _finish_paths!(counter)
    return out
end

"""
    solve_many(F, starts, target_parameters, opts = SolveOptions(); start_parameters, ...) -> Vector{SolveResult}
    solve_many(F, starts, target_subspaces, opts = SolveOptions(); start_subspace, ...) -> Vector{SolveResult}
    solve_many(F, alg::AbstractStartSystemAlgorithm, target_parameters, opts = SolveOptions();
               start_options = StartSystemOptions(), projective = :auto, ...) -> Vector{SolveResult}
    solve_many(S::Solver, starts, target_parameters; ...) -> Vector{SolveResult}
    solve_many(S::Solver, target_parameters; ...) -> Vector{SolveResult}

Solve for a batch of target parameter vectors or linear subspaces, returning a
concretely typed `Vector{SolveResult}` in target order. With `catch_interrupt = true`,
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
    )::Vector{SolveResult}
    starts = _starts(starts_in)
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || throw(ArgumentError("too few equations for parameter tracking"))
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    prog = _progress_option(progress, show_progress)
    return _with_progress(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> SolveResult[], catch_interrupt) do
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
    )::Vector{SolveResult}
    starts = _starts(starts_in)
    prog = _progress_option(progress, show_progress)
    return _with_progress(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> SolveResult[], catch_interrupt) do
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
    )::Vector{SolveResult}
    F isa Union{ModelKit.System, ModelKit.InterpretedSystem} || throw(
        ArgumentError("solving for many parameters needs a System or an InterpretedSystem")
    )
    Base.require_one_based_indexing(target_parameters)
    np = ModelKit.nparameters(F)
    for q in target_parameters
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
    end
    isempty(target_parameters) && return SolveResult[]
    seed = start_options.seed
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    p0 = randn(rng, ComplexF64, np)
    sopt1 = StartSystemOptions(
        start_options.only_torus, start_options.balance, start_options.variable_groups,
        start_options.scaling, p0, seed, start_options.fixed_rows
    )
    prog = _progress_option(progress, show_progress)
    return _with_progress(prog, :solve, F, seed; mode = :solve) do
        _with_interrupt_scope(() -> SolveResult[], catch_interrupt) do
            R0 = solve(F, alg, opts; start_options = sopt1, projective, progress = nothing)
            R0.stopped && return SolveResult[]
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
    )::Vector{SolveResult}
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
    proj_groups = _solver_projective_groups(S)
    prog = _progress_option(progress, show_progress)
    return _with_progress(prog, :solve, S.base_H, nothing; mode = :solve) do
        _with_interrupt_scope(() -> SolveResult[], catch_interrupt) do
            scope = get(task_local_storage(), _InterruptScope, nothing)
            _observing(:solve) && _progress(
                :plan; homotopy = "Parameter Homotopy",
                paths = length(starts) * n_targets, workers = length(S.trackers)
            )
            out = SolveResult[]
            sizehint!(out, n_targets)
            counter = _parameter_progress(n_targets)
            try
                for q in target_parameters
                    r = _with_progress(false, :solve, S.base_H, nothing; mode = :solve) do
                        _with_projective_groups(
                            _solve_reusing_starts_impl(S, starts, p, q, exp_val, rtol_f),
                            proj_groups
                        )
                    end::SolveResult
                    !isnothing(scope) && scope.stopped && (r = _stopped(r))
                    push!(out, r)
                    counter === nothing || _advance_paths!(counter; _target_counts(r)...)
                    !isnothing(scope) && scope.stopped && break
                end
            catch err
                (!isnothing(scope) && _catch_interrupt(err)) || rethrow()
            end
            _finish_paths!(counter)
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
    )::Vector{SolveResult}
    isnothing(S.ab_initio) || throw(
        ArgumentError("Nonparametric Solver has 0 parameters; do not pass `target_parameters`.")
    )
    Base.require_one_based_indexing(target_parameters)
    np = length(S.base_H.p)
    for q in target_parameters
        length(q) == np || throw(DimensionMismatch("invalid target_parameters"))
    end
    isempty(target_parameters) && return SolveResult[]
    prog = _progress_option(progress, show_progress)
    rtol_f = Float64(rtol)
    return _with_progress(prog, :solve, S.base_H, nothing; mode = :solve) do
        _with_interrupt_scope(() -> SolveResult[], catch_interrupt) do
            _ensure_bootstrapped!(S) && return SolveResult[]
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

certification(R::SolveResult) = R.certification
is_positive(x::AbstractVector; tol::Real = 1.0e-8) = all(z -> abs(imag(z)) <= tol && real(z) > 0, x)
is_positive(r::PathRecord; kwargs...) = is_success(r) && is_positive(r.x; kwargs...)
"""
    ResultStatistics

Path counts of a [`SolveResult`](@ref), see [`statistics`](@ref).
"""
struct ResultStatistics
    paths::Int
    regular::Int
    singular::Int
    failed::Int
    at_infinity::Int
    excess::Int
    solutions::Int
    real::Int
    stopped::Bool
end
Base.show(io::IO, ::MIME"text/plain", s::ResultStatistics) = _print_block(io -> _print_fieldnames(io, s), io)

statistics(R::SolveResult) = ResultStatistics(
    length(R.records), nregular(R), nsingular(R),
    nfailed(R), nat_infinity(R), nexcess_solutions(R), nsolutions(R), nreal(R), R.stopped
)

struct NewtonResult
    return_code::Symbol
    x::Vector{ComplexF64}
    iterations::Int
    residual::Float64
end
is_success(r::NewtonResult) = r.return_code === :success
Base.show(io::IO, ::MIME"text/plain", r::NewtonResult) = _print_block(io -> _print_fieldnames(io, r), io)
solution(r::Union{NewtonResult, PathRecord, PathResult}) = r.x

"""
    newton(F, x, p = nothing; max_iters = 10, tol = 1e-12)

Refine a point with Newton or least squares steps. Require both a small
coordinate correction and a small residual. This is a numerical test.
"""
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

function newton(
        F::_StartSystemInput, x::AbstractVector, p = nothing;
        max_iters::Integer = 10, tol::Real = 1.0e-12
    )
    G = _unwrap_interpreted_system(F)
    length(x) == size(G, 2) || throw(DimensionMismatch("invalid point dimension"))
    ModelKit.nparameters(G) == (isnothing(p) ? 0 : length(p)) || throw(DimensionMismatch("invalid parameters"))
    max_iters >= 0 && isfinite(tol) && tol > 0 || throw(ArgumentError("invalid iteration limit or tolerance"))
    y = Vector{ComplexF64}(x)
    c = certify_cache(G)
    isnothing(p) || (c.pd .= p)
    for k in 0:max_iters
        all(isfinite, y) || return NewtonResult(:nonfinite, y, k, Inf)
        ok = jacobian_lu!(c, y, p)
        dd_residual!(c, y, p)
        residual = LinearAlgebra.norm(c.u, Inf)
        isfinite(residual) || return NewtonResult(:nonfinite, y, k, Inf)
        if iszero(residual)
            if ok || _newton_nonzero_probe(G, y, p)
                return NewtonResult(:success, y, k, 0.0)
            end
            return NewtonResult(:singular, y, k, 0.0)
        end
        ok || return NewtonResult(:singular, y, k, residual)
        LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
        all(isfinite, c.Δ) || return NewtonResult(:nonfinite, y, k, residual)
        if residual <= tol && all(i -> abs(c.Δ[i]) <= tol * max(1, abs(y[i])), eachindex(y))
            return NewtonResult(:success, y, k, residual)
        end
        k == max_iters && return NewtonResult(:max_iters, y, k, residual)
        y .-= c.Δ
    end
    return
end

export fix_parameters, FixedParameterSystem, Result

const Result = SolveResult
FixedParameterSystem(F::_StartSystemInput, p::AbstractVector) = fix_parameters(F, p)

function _polynomial_system(rows; parameters = nothing, variables = nothing, variable_groups = nothing)
    return System(rows; parameters, variables, variable_groups)
end
function solve(
        start::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike},
        target::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, starts::AbstractVector;
        variable_ordering = nothing, variables = variable_ordering, kwargs...
    )
    vars = isnothing(variables) ? ModelKit._mp_variables([collect(start); collect(target)]) : variables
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
