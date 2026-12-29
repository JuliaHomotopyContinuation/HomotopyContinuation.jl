"""
    solve(F; options...) -> Result

Compute all isolated solutions of the polynomial system `F(x) = 0`. `F` is a [`System`](@ref), a
vector of expressions or a single equation in one variable.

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

See [`solutions`](@ref), [`real_solutions`](@ref) and [`results`](@ref) for the access to the result.

# Other calls

- `solve(F; target_parameters = p)`: solve `F(x; p) = 0`.
- `solve(F; target_parameters = [p₁, p₂, …])`: solve for many parameters. The system is solved once
  for random parameters. Then the solutions are tracked to each `pᵢ`.
- `solve(F, starts; start_parameters = p, target_parameters = q)`: track the solutions `starts` of
  `F(x; p) = 0` to solutions of `F(x; q) = 0`.
- `solve(F, starts; target_parameters = q)`: without start parameters, v2 and v3 ignore
  the vector and solve the parameterized system at `q` from scratch. Supply both parameter
  vectors to track the given starts.
- `solve(F, L)` or `solve(F; target_subspace = L)`: solve `F = 0` on the [`LinearSubspace`](@ref) `L`.
- `solve(G, F, starts)`: track the solutions `starts` of `G = 0` to solutions of `F = 0`.
  This uses `gamma = 1`. Set `gamma = nothing` for a random phase.
- `solve(H, starts)`: track along the [`Homotopy`](@ref) `H` from `t = 1` to `t = 0`.

# General options

- `progress = :auto`: show progress on a live terminal. Use `true`, `false`,
  an IO stream, a [`TerminalProgress`](@ref HomotopyContinuationCore.Progress.TerminalProgress) panel or a function that receives
  progress events. The v2 keyword `show_progress` is also supported.
- `threading = true`: use all Julia threads. `workers = n` sets a limit.
- `seed`: an integer for the random choices. By default `solve(F)` draws a new seed.
  The result shows it, and `seed(R)` returns it. For a reusable [`Solver`](@ref),
  set the seed during construction. The result labels this seed as `construction_seed`.
- `catch_interrupt = false`: if `true`, Ctrl+C returns the partial result. Check `is_complete(R)`.
  Unfinished paths have the status `:interrupted`. In a Julia script, call
  `Base.exit_on_sigint(false)` before.
- `stop_early_cb`: a function of a path result. The computation stops when it returns `true`.
- `iterator_only = false`: if `true`, return a [`ResultIterator`](@ref) that tracks the paths on
  demand. The option `bitmask` selects single paths.
- `compile` (deprecated): v2 settings are accepted. Evaluation always uses the interpreter.
- `tracker_options`, `endgame_options`: a named tuple, or a [`TrackerOptions`](@ref) and an
  [`EndgameOptions`](@ref).
- `checkpoints`: save the finished paths in batches. Repeat the same call to continue. See
  [`DirectoryCheckpoints`](@ref HomotopyContinuationCore.Checkpoints.DirectoryCheckpoints).

# Start system

- `start_system = :auto`: `:total_degree`, `:multihomogeneous` or `:polyhedral`. The default takes
  the first or second one if it needs no more paths than the polyhedral start system.
- `only_torus = false`: if `true`, compute only solutions without zero coordinates.
  `only_non_zero` is the same option.
- `variable_groups`: a partition of the variables for `:multihomogeneous`.
- `balance = false`: lower the lifting of the polyhedral start system.
- `projective = :auto`: if all equations are homogeneous, the solutions are points in projective
  space. The result contains representatives on a random affine chart. With `variable_groups` it is
  a product of projective spaces. Use `false` for the solutions in affine space.

# Selection and checks

- `targets = :isolated`: `:regular` for nonsingular solutions only, `:all` for points on
  positive-dimensional components too.
- `profile = :default`: `:fast`, or `:thorough` for difficult systems.
- `certify`: `:mild`, `:full` or `:none`. By default the solutions of square systems are
  certified. For an overdetermined system `:mild` and `:full` require a proof for all equations.
  Solutions without this proof get the status `:unverified`.
- `verify = :retracked`: which paths are checked by tracking them back (`:none`, `:retracked`, `:all`).
- `expected`: the expected number of solutions.
- `rtol = 1e-6`: the relative distance below which two solutions can be equal.
- `scaling = :auto`, `tearing = :safe`: scale the equations and eliminate variables that appear
  linearly. Use `:none` to disable a step. The solutions always refer to `F`.
- `retrack`, `deflation`, `detours`, `batch_size`, `checkpoint_revision`: options for experts.
"""
function solve end

# Normalize the common v2 spellings at public entry points. Keep the native
# options for nested solves (including custom observers and worker limits).
# `Progress.option` moved to `Progress.option` in `src/progress.jl`.

# As in v2: use every thread unless `threading = false`.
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

# `endgame_options` as a named tuple. `only_nonsingular` and `endgame_start` are the v2 names.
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

# v2 selected a system evaluator with this keyword. v3 only interprets.
function _legacy_compile(mode, caller)
    mode isa Bool || mode === :all || mode === :none || mode === :mixed ||
        throw(ArgumentError("compile must be true, false, :all, :none or :mixed"))
    return Base.depwarn("Remove the compile keyword. HomotopyContinuation v3 always interprets systems.", caller)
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
        msg *= " HomotopyContinuation v3 does not compile systems. Remove this keyword."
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

"""The system has fewer equations than unknowns. `dim` is the minimum dimension if solutions exist."""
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
