export real_solutions, nreal, results, failed, singular, statistics, ResultStatistics, is_positive,
    newton, NewtonResult, solution

"""
    solve(f::AbstractVector{<:Expression}; variables, parameters, variable_groups, options...)

Solve the system given by a list of expressions. The same as `solve(System(f; variables, parameters, variable_groups); options...)`.
"""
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

"""
    solve(G, F, start_solutions; gamma = 1, options...)

Track the given solutions of the system `G` to solutions of the system `F` with the homotopy ``\\gamma t G(x) + (1 - t) F(x)``.
With `gamma = nothing` a random number is used for ``\\gamma``.
"""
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

Construct a tracker for the given homotopy `H`. If `H` has parameters, their values are given by `parameters`.
For `options` see also [`TrackerOptions`](@ref). It is also possible to pass the options as a named tuple.

### Example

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
    track(tracker::Tracker, x::AbstractVector, t₁, t₀ = 0; options...)

Track the given solution `x` at `t₁` using `tracker` to a solution at `t₀`. This is the same as `track(tracker, x; from = t₁, to = t₀)`.
"""
track(T::Tracker, x::AbstractVector, t₁::Number, t₀::Number = 0; kwargs...) =
    track(T, x; from = t₁, to = t₀, kwargs...)

"""
    solve(H::Homotopy, start_solutions; parameters = ComplexF64[], options...)

Track the given solutions of ``H(x, 1) = 0`` to solutions of ``H(x, 0) = 0``.
"""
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
        certify::Union{Nothing, Symbol} = nothing,
        profile::Symbol = :default,
        transform_result = nothing,
        flatten::Bool = false,
        seed = nothing,
        kwargs...,
    )
    if get(kwargs, :iterator_only, false) || !isnothing(get(kwargs, :stop_early_cb, nothing))
        opts = (;
            start_subspace, parameters, intrinsic, projective, complex_twist, rng,
            certify, profile, kwargs...,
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
    cert_eff = _solve_certification(H1, profile, certify)
    rtol = get(kwargs, :rtol, 1.0e-6)
    F_ext_base = (!is_ext && cert_eff !== :none) ?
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
                solve(Hw, starts; certify, profile, kw_in..., progress = false)
            else
                starts_H = Vector{ComplexF64}[start_coordinates(Hw, s) for s in starts]
                R_in = solve(Hw, starts_H; certify, profile, kw_in..., progress = false)
                _ambient_result(R_in, Hw, L, certify, profile; starts, rtol, F_ext_target = Fw, cert_cache = ccw)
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
            return _with_seed(solve(H1, starts; certify, profile, kwargs..., progress = false), seed)
        end
        starts_H = Vector{ComplexF64}[start_coordinates(H1, s) for s in starts]
        R_in = solve(H1, starts_H; certify, profile, kwargs..., progress = false)
        _with_seed(
            _ambient_result(
                R_in, H1, L, certify, profile; starts, rtol, F_ext_target = F_ext_base,
                cert_cache = cc_ext1
            ), seed
        )
    end
end

const _SOLVE_FROM_STARTS_KEYS = (
    :p₁, :p₀, :start_parameters, :target_parameters, :projective,
    :target_subspaces, :transform_parameters, :transform_result, :flatten, :seed,
)

ModelKit.@native_nospecializeinfer @noinline function _solve_subspace_from_dict(
        @nospecialize(F), @nospecialize(starts), d::Dict{Symbol, Any}
    )
    haskey(d, :start_subspace) || throw(
        ArgumentError(
            "to track start solutions, supply `start_parameters` and `target_parameters`, or " *
                "`start_subspace` and `target_subspace`. To solve for fixed parameters `p`, use " *
                "`solve(F; target_parameters = p)`"
        )
    )
    projective = get(d, :projective, :auto)
    target_subspaces = get(d, :target_subspaces, nothing)
    transform_result = get(d, :transform_result, nothing)
    flatten = Bool(get(d, :flatten, false))
    seed = get(d, :seed, nothing)
    d_sub = copy(d)
    for k in _SOLVE_FROM_STARTS_KEYS
        delete!(d_sub, k)
    end
    opts = (; pairs(d_sub)..., projective)
    if !haskey(d_sub, :rng)
        seed = _solve_seed(seed, get(d_sub, :checkpoints, nothing))
        opts = (; opts..., rng = Random.Xoshiro(seed))
    end
    # Homogeneous equations on linear subspaces define points in projective space.
    if projective !== false && is_linear(d_sub[:start_subspace]) &&
            F isa Union{ModelKit.System, ModelKit.InterpretedSystem} &&
            isnothing(get(d_sub, :parameters, nothing)) &&
            all(is_linear, something(target_subspaces, (get(d_sub, :target_subspace, d_sub[:start_subspace]),)))
        sys = _projective_system(F, projective === true ? true : :auto, something(seed, 0))
        if _is_charted(sys)
            starts = [_check_on_chart(sys, x) for x in _starts(starts)]
            F, opts = sys, (; opts..., projective = :auto)
        end
    end
    isnothing(target_subspaces) && return _with_seed(_solve_subspace(F, starts; opts...), seed)
    return _solve_many_subspaces(
        F, starts, target_subspaces;
        transform_result, flatten, seed, opts...
    )
end

ModelKit.@native_nospecializeinfer @noinline function _solve_many_parameters_cold(
        @nospecialize(F), @nospecialize(starts),
        @nospecialize(start_parameters), @nospecialize(target_parameters),
        d::Dict{Symbol, Any}, @nospecialize(seed), @nospecialize(proj_groups)
    )
    transform_parameters = get(d, :transform_parameters, identity)
    transform_result = get(d, :transform_result, nothing)
    flatten = Bool(get(d, :flatten, false))
    d_h = copy(d)
    for k in _SOLVE_FROM_STARTS_KEYS
        delete!(d_h, k)
    end
    return _solve_many_parameters(
        F, starts, start_parameters, target_parameters;
        transform_parameters, transform_result, flatten, seed, proj_groups, pairs(d_h)...
    )
end

ModelKit.@native_nospecializeinfer @noinline function _solve_from_starts_dict(
        @nospecialize(F), @nospecialize(starts), d::Dict{Symbol, Any}
    )
    p₁ = get(d, :p₁, nothing)
    p₀ = get(d, :p₀, nothing)
    start_parameters = get(d, :start_parameters, p₁)
    target_parameters = get(d, :target_parameters, p₀)
    target_subspaces = get(d, :target_subspaces, nothing)
    if isnothing(start_parameters) && isnothing(target_parameters)
        return ModelKit.@cold(_solve_subspace_from_dict(F, starts, d))
    end
    !isnothing(start_parameters) && !isnothing(target_parameters) && isnothing(target_subspaces) ||
        throw(ArgumentError("supply start_parameters and target_parameters together"))
    projective = get(d, :projective, :auto)
    seed = _solve_seed(get(d, :seed, nothing), get(d, :checkpoints, nothing))
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || _throw_underdetermined(size(F)...)
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    transform_parameters = get(d, :transform_parameters, identity)
    if transform_parameters === identity && target_parameters isa AbstractVector{<:Number}
        length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
        d_h = copy(d)
        for k in _SOLVE_FROM_STARTS_KEYS
            delete!(d_h, k)
        end
        iterator_only = Bool(pop!(d_h, :iterator_only, false))
        bitmask = pop!(d_h, :bitmask, nothing)
        stop_early_cb = pop!(d_h, :stop_early_cb, nothing)
        H = ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters)
        R = _solve_homotopy_from_dict(H, starts, d_h, iterator_only, bitmask, stop_early_cb)
        return _with_run_info(R, seed, proj_groups)
    end
    if transform_parameters === identity &&
            F isa Union{ModelKit.System, ModelKit.InterpretedSystem} &&
            start_parameters isa AbstractVector{<:Number} &&
            target_parameters isa AbstractVector{<:AbstractVector{<:Number}} &&
            !Bool(get(d, :iterator_only, false)) &&
            isnothing(get(d, :bitmask, nothing)) &&
            isnothing(get(d, :stop_early_cb, nothing)) &&
            isnothing(get(d, :checkpoints, nothing)) &&
            isnothing(get(task_local_storage(), _InterruptScope, nothing)) &&
            _can_solve_many_from_dict(d)
        for i in eachindex(target_parameters)
            length(target_parameters[i]) == np || throw(DimensionMismatch("invalid target_parameters"))
        end
        opts = _dict_to_param_sweep_options(d)
        results_out = _solve_many_run(
            F, _starts(starts), target_parameters, opts, start_parameters, seed % UInt64, proj_groups
        )
        if typeof(seed) !== UInt64
            for i in eachindex(results_out)
                results_out[i] = _with_seed(results_out[i], seed)
            end
        end
        transform_result = get(d, :transform_result, nothing)
        flatten = Bool(get(d, :flatten, false))
        if isnothing(transform_result) && !flatten
            return [(results_out[i], target_parameters[i]) for i in eachindex(results_out)]
        end
        return _format_sweep_results(results_out, target_parameters, transform_result, flatten)
    end
    return ModelKit.@cold(
        _solve_many_parameters_cold(F, starts, start_parameters, target_parameters, d, seed, proj_groups)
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
            qs = Vector{Any}(undef, n_targets)
            for idx in 1:n_targets
                q = transform_parameters(target_list[idx])
                length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
                qs[idx] = q
            end
            nt = min(nw, n_targets)
            inner_w = max(1, nw ÷ nt)
            kw_in = _replace_workers_kw(kwargs, inner_w)
            S1 = Solver(F; start_parameters = p, seed, kw_in...)
            Ss = Vector{typeof(S1)}(undef, nt)
            Ss[1] = S1
            with_single_blas_thread() do
                @sync for k in 2:nt
                    Threads.@spawn :default begin
                        Ss[k] = Solver(worker_system(S1.base_H.F); start_parameters = p, seed, kw_in...)
                    end
                end
            end
            raw_results = Vector{Any}(undef, n_targets)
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
    S = iterator_only ? nothing : Solver(F; start_parameters = p, seed, kwargs...)
    return _target_results(targets, transform_result, flatten) do target
        q = transform_parameters(target)
        length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
        if iterator_only
            T = Solver(F; start_parameters = p, target_parameters = q, seed, kwargs...)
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

"""
    certification(R)

Returns the [`CertificationResult`](@ref) for the solutions of `R`, or `nothing` if they were not certified.
"""
certification(R::Result) = R.certification
"""
    is_positive(x; tol = 1e-8)
    is_positive(r::PathResult; tol = 1e-8)

Checks whether all coordinates of the point `x`, or of the solution of the path result `r`, are real and positive.
Here, a coordinate is considered as real if the absolute value of its imaginary part is at most `tol`.

    is_positive(C::SolutionCertificate)

Checks whether it is certified that the solution is real and positive.
"""
is_positive(x::AbstractVector; tol::Real = 1.0e-8) = all(z -> abs(imag(z)) <= tol && real(z) > 0, x)
is_positive(r::PathResult; kwargs...) = is_success(r) && is_positive(r.x; kwargs...)
"""
    ResultStatistics

The numbers of solutions and paths returned by [`statistics`](@ref).

## Fields

* `total` (or `paths`): The number of tracked paths.
* `nonsingular` (or `regular`), `singular` and `real`: The number of non-singular, singular and real solutions.
  Here, every solution is counted once.
* `real_nonsingular` and `real_singular`: The number of real non-singular and real singular solutions.
* `singular_with_multiplicity` and `real_singular_with_multiplicity`: The number of singular solutions counted with multiplicities.
* `at_infinity`: The number of paths going to infinity.
* `excess_solution` (or `excess`): The number of excess solutions.
* `failed`: The number of failed paths.
* `unsure`: The number of uncertain endpoints.
* `stopped`: Whether the computation was stopped early.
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

Statistic about the number of (real) singular and non-singular solutions etc. Returns a [`ResultStatistics`](@ref).
The tolerances `real_atol` and `real_rtol` are those of [`is_real`](@ref).

For a [`MonodromyResult`](@ref HomotopyContinuation.Monodromy.MonodromyResult) see [`MonodromyStatistics`](@ref HomotopyContinuation.Monodromy.MonodromyStatistics).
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

Result returned by [`newton`](@ref).

## Fields

* `return_code::Symbol`: Can be `:success`, `:rejected`, `:max_iters`, `:singular` or `:nonfinite`.
* `x::Vector{ComplexF64}`: The last value obtained.
* `accuracy::Float64`: Estimate of the absolute distance of `x` to a true zero. This is the norm of the last Newton update.
* `residual::Float64`: The infinity norm of the system at `x`.
* `iterations::Int` (or `iters`): Number of iterations performed.
* `contraction_ratio::Float64`: The ratio of the norms of the last two Newton updates.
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
    solution(r::PathResult)
    solution(r::TrackerResult)
    solution(r::NewtonResult)

Get the solution of the path, or the point computed by [`newton`](@ref).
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

Pre-allocates the necessary memory for [`newton`](@ref). Note that a cache must not be used by several tasks at the same time.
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
    newton(
        F,
        x₀::AbstractVector,
        p = nothing,
        norm::AbstractNorm = InfNorm(),
        cache::NewtonCache = NewtonCache(F);
        options...
    )

An implementation of a local Newton's method with various options to specify
convergence criteria. If `F` is overdetermined, the Gauss-Newton method is used.
Returns a [`NewtonResult`](@ref).
The computations are always performed in complex arithmetic with
double precision, i.e., using `Complex{Float64}`.
The optional `cache` argument pre-allocates the necessary memory.
This is useful if the method is called repeatedly.

### Options

* `atol = 1e-12`: The method is declared converged if the infinity norm of ``F(xᵢ)`` is at most `atol` and if the next Newton update ``Δxᵢ`` satisfies
  `norm(Δxᵢ) ≤ max(atol, rtol * norm(xᵢ))`. The second condition must also hold for the absolute value of every coordinate.
* `rtol = atol`: The relative tolerance for the Newton update. If `atol = 0`, then `rtol` is also used for the norm of ``F(xᵢ)``.
* `max_iters = 20`: The maximal number of iterations.
* `extended_precision = true`: Whether to use extended precision for the evaluation
  of ``F(x)``. This can increase the achievable accuracy.
* `contraction_factor = 1.0`: The Newton updates have to satisfy
  ``|xᵢ₊₁ - xᵢ| < a^{2^{i-1}}|xᵢ - xᵢ₋₁|`` for ``i ≥ 1`` where ``a`` is `contraction_factor`.
* `min_contraction_iters = typemax(Int)`: The minimal number of iterations the
  `contraction_factor` has to be satisfied. If after `min_contraction_iters` many
  iterations the contraction factor is not satisfied the step is accepted anyway.
* `max_abs_norm_first_update = Inf`: The initial guess `x₀` is rejected if
  `norm(x₁ - x₀) > max_abs_norm_first_update`.
* `max_rel_norm_first_update = max_abs_norm_first_update`: The initial guess `x₀`
  is rejected if `norm(x₁ - x₀) > max_rel_norm_first_update * norm(x₀)`.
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
    return NewtonResult(:max_iters, y, max_iters, Inf)
end

export compose, fix_parameters, FixedParameterSystem

Base.:∘(outer::System, inner::System) = compose(outer, inner)
"""
    FixedParameterSystem(F, p)

Construct a system from the given system `F` with the given parameters `p` fixed. The same as [`fix_parameters`](@ref).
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
for op in (:solve, :certify)
    @eval function $op(
            rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, args...;
            parameters = nothing, variable_ordering = nothing,
            variables = variable_ordering, variable_groups = nothing, kwargs...
        )
        F = _polynomial_system(rows; parameters, variables, variable_groups)
        return $op(F, args...; kwargs...)
    end
end

"""
    compose(G, F)

Construct the composition ``G(F(x))``. You can also use the infix operator `∘` (written by \\circ).
The parameters of the composition are the parameters of `F` and `G`. Parameters which appear in both systems are identified.

### Example
```julia
@var a b c x y z
g = System([a * b * c])
f = System([x + y, y + z, x + z])
compose(g, f)
(g ∘ f)([x, y, z])
```
"""
function compose(outer::_StartSystemInput, inner::_StartSystemInput)
    g, f = _unwrap_modelkit_system(outer), _unwrap_modelkit_system(inner)
    nvariables(g) == length(f) || throw(DimensionMismatch("outer input and inner output sizes differ"))
    params = union(f.parameters, g.parameters)
    isempty(intersect(f.variables, params)) ||
        throw(ArgumentError("a parameter cannot also be an input variable"))
    rows = ModelKit.subs(ModelKit.inline_defs(g), g.variables => ModelKit.inline_defs(f))
    return System(rows, f.variables, params; variable_groups = f.variable_groups)
end

"""
    fix_parameters(F, p)

Fix the parameters of the given system `F`. Returns a [`System`](@ref) without parameters.

    fix_parameters(H::Homotopy, p)

Fix the parameters of the given homotopy `H`.
"""
function fix_parameters(F::_StartSystemInput, p::AbstractVector)
    sys = ModelKit.exact_system(_unwrap_modelkit_system(F))
    length(sys.parameters) == length(p) || throw(DimensionMismatch("invalid parameter count"))
    rows = ModelKit.subs(ModelKit.inline_defs(sys), sys.parameters => ModelKit.exactify_lit.(p))
    return System(rows, sys.variables; variable_groups = sys.variable_groups)
end

export semialgebraic_solver
"""
    semialgebraic_solver(; real_tol = 1e-8, real_rtol = 0, excess_residual_tol = nothing, options...)

Construct a solver for SemialgebraicSets. This requires to load `SemialgebraicSets`. The other options are passed to [`solve`](@ref).

The solver returns the real solutions. It returns `nothing` if there are singular solutions or failed paths, or if the result of `solve` is not
complete. See also [`SemialgebraicSetsHCSolver`](@ref).
"""
function semialgebraic_solver end

"""
    solve(f::Expression; options...)

Solve the equation ``f = 0`` in one variable.
"""
solve(f::ModelKit.Symbolic, args...; kwargs...) = solve([f], args...; kwargs...)

"""
    solve(F, L::LinearSubspace; options...)

Compute the isolated points in the intersection of the variety ``F = 0`` and the linear subspace `L`. The same as
`solve(F; target_subspace = L)`.
"""
solve(F::_StartSystemInput, L::LinearSubspace; kwargs...) = solve(F; target_subspace = L, kwargs...)
