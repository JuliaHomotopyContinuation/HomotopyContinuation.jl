"""
    solve(f; options...)
    solve(f, start_solutions; start_parameters, target_parameters, options...)
    solve(f, start_solutions; start_subspace, target_subspace, options...)
    solve(g, f, start_solutions; options...)
    solve(homotopy, start_solutions; options...)

Solve the given problem. If only a single polynomial system `f` is given, then all
(complex) isolated solutions are computed.
If a system `f` depending on parameters together with start and target parameters is given
then a parameter homotopy is performed.
If two systems `g` and `f` with solutions of `g` are given then the solutions are tracked
during the deformation of `g` to `f`.
Similarly, for a given homotopy `homotopy` ``H(x,t)`` with solutions at ``t=1`` the solutions
at ``t=0`` are computed.
See the documentation for examples.
If the input is a *homogeneous* polynomial system, solutions on a random affine chart of
projective space are computed.

## Basic example

```julia-repl
julia> @var x y;

julia> R = solve([x^2 + y^2 - 5, x * y - 2])
Result with 4 solutions
=======================
• 4 paths tracked
• 4 non-singular solutions (4 real)
• start_system: :polyhedral
• 4 solutions certified (4 distinct)

julia> real_solutions(R)
4-element Vector{Vector{Float64}}:
 [1.0, 2.0]
 [2.0, 1.0]
 [-1.0, -2.0]
 [-2.0, -1.0]
```

The solutions are returned by [`solutions`](@ref), [`real_solutions`](@ref) and [`results`](@ref).

## Options depending on input

* `target_parameters`: If only `f` and `target_parameters = p` are given, the system `f(x; p) = 0` is solved. It is also possible to give a list
  of *multiple* target parameters. In this case, the system is solved once for random parameters, and then the solutions are tracked to each of
  the target parameters. Note that start solutions are ignored, if `start_parameters` is not given.
* `target_subspace`: Solve `f` on a [`LinearSubspace`](@ref) `L`. The same as `solve(f, L)`.
* `gamma = 1`: The homotopy for start system `g` and target system `f` is `gamma * t * g + (1 - t) * f`. Use `gamma = nothing` for a random number.

## General Options
The `solve` routines takes the following options:
* `catch_interrupt = false`: If this is `true`, the computation is gracefully stopped and a
  partial result is returned when the computation is interrupted. In a Julia script, `Base.exit_on_sigint(false)` must be called before.
* `checkpoints`: Store intermediate results, so that the computation can be continued later. See [Checkpoints](@ref).
* `endgame_options`: The options and parameters for the endgame.
  See [`EndgameOptions`](@ref).
* `iterator_only = false`: If `true`, a [`ResultIterator`](@ref) is returned. The option `bitmask` selects some of the paths.
* `seed`: The random seed used during the computations. The seed is also reported in the
  result.
* `show_progress`: Indicate whether a progress bar should be displayed. By default, it is displayed on an interactive terminal. See also [progress controls](@ref progress-controls).
* `stop_early_cb`: Here it is possible to provide a function (or any callable struct) which
  accepts a `PathResult` `r` as input and returns a `Bool`. If `stop_early_cb(r)` is `true`
  then no further paths are tracked and the computation is finished. This is only called
  for successful paths. This is for example useful if you only want to compute one solution
  of a polynomial system. For this `stop_early_cb = _ -> true` would be sufficient.
* `threading = true`: Enable multi-threading for the computation. The number of available threads is controlled by the environment variable `JULIA_NUM_THREADS`. You can run `Julia` with `n` threads using the command `julia -t n`; e.g., `julia -t 8` for `n=8`. The number of threads can also be limited with `workers`.
* `tracker_options`: The options and parameters for the path tracker.
  See [`TrackerOptions`](@ref).

## Start system

* `start_system = :auto`: The start system. This is `:total_degree`, `:multihomogeneous` or `:polyhedral`. By default, one of the first two is used if
  it does not need more paths than the polyhedral start system.
* `only_torus = false` (or `only_non_zero`): If `true`, only solutions with non-zero coordinates are computed.
* `variable_groups`: The partition of the variables for `start_system = :multihomogeneous`.
* `balance = false`: Whether to lower the lifting of the polyhedral start system.
* `projective = :auto`: By default, the solutions of a homogeneous system are points in projective space, or in a product of projective spaces if there are `variable_groups`.
  Use `projective = false` to compute the solutions in affine space.

## Further options

* `targets = :isolated`: The solutions to compute. This is `:isolated` for all isolated solutions, `:regular` for non-singular solutions only, or `:all` for also including points
  on positive dimensional components.
* `profile = :default`: Use `:thorough` for difficult systems. It is also possible to use `:fast`.
* `certify`: This is `:mild`, `:full` or `:none`. By default, the solutions of square systems are certified.
  For an overdetermined system and `:mild` or `:full`, a solution has the status `:unverified` if it could not be certified that it satisfies all equations.
* `verify = :retracked`: The paths which are checked by tracking them back. This is `:none`, `:retracked` for the paths that were tracked more than once, or `:all`.
* `expected`: The expected number of solutions, see [`is_complete`](@ref).
* `rtol = 1e-6`: The relative distance below which two solutions can be equal.
* `scaling = :auto`: Scale the equations. Use `:none` to disable this.
* `tearing = :safe`: Eliminate variables that appear linearly. Use `:none` to disable this. The solutions always refer to the original system.
* `deflation`: The [`DeflationOptions`](@ref) for singular solutions.
* `detours`: The [`DetourOptions`](@ref) for paths which can't be continued.
* `retrack`: A list of [`TrackerOptions`](@ref) for paths which are tracked again.
* `batch_size` and `checkpoint_revision`: Options for `checkpoints`.
"""
function solve end

# Normalize alternative spellings at public entry points. Keep the native
# options for nested solves (including custom observers and worker limits).
# `Progress.option` moved to `Progress.option` in `src/progress.jl`.

# Use every thread unless `threading = false`.
_default_workers(threading::Bool = true) = threading ? Threads.nthreads(:default) : 1
# A homotopy that cannot be copied runs on one thread.
_default_workers(H::AbstractHomotopy) = has_worker_homotopy(H) ? _default_workers() : 1

function _worker_count(workers, threading, default = _default_workers())
    isnothing(threading) && return something(workers, default)
    isnothing(workers) || throw(ArgumentError("use either workers or threading"))
    return (threading::Bool) ? Threads.nthreads(:default) : 1
end

function _tracker_options(; parameters = :default, automatic_differentiation = 3, kwargs...)
    automatic_differentiation == 3 ||
        throw(ArgumentError("only third-order automatic differentiation is supported"))
    defaults = if parameters === :conservative
        (; initial_step = 0.025, β_τ = 0.2, successes_to_grow = 5)
    elseif parameters === :default
        (;)
    else
        throw(ArgumentError("unsupported tracker parameters $parameters"))
    end
    for k in keys(kwargs)
        k in fieldnames(TrackerOptions) || _unknown_keyword(:tracker_options, k, fieldnames(TrackerOptions))
    end
    return TrackerOptions(; defaults..., kwargs...)
end

# `endgame_options` as a named tuple. `only_nonsingular` and `endgame_start` are alternative names.
function _endgame_options(
        targets::Symbol, profile::Symbol; only_nonsingular::Bool = false,
        endgame_start::Union{Nothing, Real} = nothing, kwargs...
    )
    only_nonsingular && (targets = :regular)
    for k in keys(kwargs)
        k in fieldnames(EndgameOptions) || _unknown_keyword(
            :endgame_options, k,
            (fieldnames(EndgameOptions)..., :only_nonsingular, :endgame_start)
        )
    end
    opts = isnothing(endgame_start) ? (; kwargs...) : (; boundary = endgame_start, kwargs...)
    return targets, EndgameOptions(targets, profile; opts...)
end

# Systems are always interpreted, so that the keyword `compile` has no effect.
function _legacy_compile(mode, caller)
    mode isa Bool || mode === :all || mode === :none || mode === :mixed ||
        throw(ArgumentError("compile must be true, false, :all, :none or :mixed"))
    return Base.depwarn("Remove the compile keyword. Systems are always interpreted.", caller)
end

function _solve_options(;
        threading = nothing, tracker_options = nothing,
        endgame_options = nothing, compile = nothing, kwargs...
    )
    isnothing(compile) || _legacy_compile(compile, :solve)
    opts = (; kwargs...)
    if !isnothing(threading)
        opts = (; opts..., workers = _worker_count(get(opts, :workers, nothing), threading))
    end
    if !isnothing(tracker_options)
        haskey(opts, :options) && throw(ArgumentError("use either options or tracker_options"))
        options = tracker_options isa NamedTuple ? _tracker_options(; tracker_options...) : tracker_options
        opts = (; opts..., options)
    end
    if !isnothing(endgame_options)
        haskey(opts, :endgame) && throw(ArgumentError("use either endgame or endgame_options"))
        if endgame_options isa NamedTuple
            targets, endgame = _endgame_options(
                get(opts, :targets, :isolated),
                get(opts, :profile, :default); endgame_options...
            )
            opts = (; opts..., targets, endgame)
        else
            opts = (; opts..., endgame = endgame_options)
        end
    end
    if haskey(opts, :endgame) && opts.endgame isa Bool
        opts = (; opts..., endgame = opts.endgame ? :auto : nothing)
    end
    return opts
end

@noinline function _solve_options_dict(@nospecialize(kw::Base.Pairs))::Dict{Symbol, Any}
    d = Dict{Symbol, Any}()
    for (k, v) in pairs(kw)
        if k === :compile
            _legacy_compile(v, :solve)
        else
            d[k] = v
        end
    end
    if haskey(d, :only_non_zero)
        haskey(d, :only_torus) && throw(ArgumentError("use either only_non_zero or only_torus"))
        d[:only_torus] = pop!(d, :only_non_zero)
    end
    threading = pop!(d, :threading, nothing)
    if !isnothing(threading)
        d[:workers] = _worker_count(get(d, :workers, nothing), threading)
    end
    tracker_options = pop!(d, :tracker_options, nothing)
    if !isnothing(tracker_options)
        haskey(d, :options) && throw(ArgumentError("use either options or tracker_options"))
        d[:options] = tracker_options isa NamedTuple ? _tracker_options(; tracker_options...) : tracker_options
    end
    endgame_options = pop!(d, :endgame_options, nothing)
    if !isnothing(endgame_options)
        haskey(d, :endgame) && throw(ArgumentError("use either endgame or endgame_options"))
        if endgame_options isa NamedTuple
            d[:targets], d[:endgame] = _endgame_options(
                get(d, :targets, :isolated),
                get(d, :profile, :default); endgame_options...
            )
        else
            d[:endgame] = endgame_options
        end
    end
    if haskey(d, :endgame) && d[:endgame] isa Bool
        d[:endgame] = d[:endgame] ? :auto : nothing
    end
    return d
end

# Keywords that the entry points of `solve` handle themselves.
const _SOLVE_ENTRY_KWS = (
    :show_progress, :progress, :threading, :tracker_options, :endgame_options,
    :iterator_only, :bitmask, :stop_early_cb, :catch_interrupt, :target_subspace, :start_subspace,
    :projective, :intrinsic, :start_parameters, :target_parameters, :seed,
)

# The number of edits (insert, delete, replace) between two words.
function _edit_distance(a::AbstractString, b::AbstractString)
    x, y = collect(a), collect(b)
    d = collect(0:length(y))
    for i in eachindex(x)
        diag, d[1] = d[1], i
        for j in eachindex(y)
            diag, d[j + 1] = d[j + 1], min(d[j] + 1, d[j + 1] + 1, diag + (x[i] != y[j]))
        end
    end
    return d[end]
end

# A clear error for a misspelled or unsupported keyword.
@noinline function _unknown_keyword(fname::Symbol, k::Symbol, allowed)
    msg = "`$fname` does not accept the keyword `$k` for these arguments."
    if k === :compile
        msg *= " Systems are always interpreted. Remove this keyword."
    elseif !isempty(allowed)
        names = unique(string.(collect(allowed)))
        ds = [_edit_distance(string(k), n) for n in names]
        i = argmin(ds)
        ds[i] <= max(1, length(string(k)) ÷ 3) && (msg *= " Did you mean `$(names[i])`?")
    end
    throw(ArgumentError(msg))
end
function _no_more_keywords(fname::Symbol, f, kwargs)
    for (k, v) in pairs(kwargs)
        if k === :compile
            _legacy_compile(v, fname)
        else
            Base.inferencebarrier(_unknown_keyword)(fname, k, _keyword_names(f))
        end
    end
    return nothing
end
# Only for error messages.
_keyword_names(f) = [k for m in methods(f) for k in Base.kwarg_decl(m) if !endswith(string(k), "...")]
_keyword_names(names::Tuple) = names

@noinline function _check_known_kwargs(
        @nospecialize(fn), d::Dict{Symbol, Any},
        allowed::Tuple{Vararg{Symbol}}
    )
    for k in keys(d)
        k in allowed || _unknown_keyword(:solve, k, (allowed..., _SOLVE_ENTRY_KWS...))
    end
    return nothing
end

_starts(x::AbstractVector{<:Number}) = [x]
_starts(xs::AbstractVector) = xs

export FiniteException

"""
    FiniteException

The exception thrown by [`solve`](@ref) if the system has fewer equations than variables. In this case, there are no isolated solutions. The field `dim` is the
difference of the two numbers. If there is a solution, the dimension of the solution set is at least `dim`.
"""
struct FiniteException <: Exception
    dim::Int
end
Base.showerror(io::IO, err::FiniteException) = print(
    io,
    "There are too few equations for isolated solutions. Add ", Printing.count_string(err.dim, "equation"),
    " or intersect with a linear subspace of codimension ", err.dim, "."
)
Base.show(io::IO, e::FiniteException) = print(io, "FiniteException(", e.dim, ")")
_throw_underdetermined(m, n) = throw(FiniteException(n - m))

# Check supplied points before the tracking kernels use unchecked indexing.
# Do not enumerate a lazy start collection when constructing its iterator.
function _check_start(x, n)
    x isa AbstractVector && length(x) == n ||
        throw(DimensionMismatch("expected a start solution with $n coordinates"))
    Base.require_one_based_indexing(x)
    return x
end
# Lazy collections are checked path by path.
_check_starts(xs, n) = nothing
_check_starts(xs::Vector, n) = foreach(x -> _check_start(x, n), xs)

function _stream_requested(iterator_only, bitmask, callback, catch_interrupt)
    if iterator_only
        isnothing(callback) || throw(ArgumentError("use break to stop a result iterator"))
        !catch_interrupt || throw(ArgumentError("for an iterator, handle interrupts in the consuming loop"))
    else
        isnothing(bitmask) || throw(ArgumentError("bitmask requires iterator_only"))
    end
    return iterator_only || !isnothing(callback)
end
