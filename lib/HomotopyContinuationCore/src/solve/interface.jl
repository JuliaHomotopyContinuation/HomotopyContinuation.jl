# Normalize the common v2 spellings at public entry points. Keep the native
# options for nested solves (including custom observers and worker limits).
function _progress_option(progress, show_progress)
    isnothing(show_progress) && return progress
    progress === :auto || throw(ArgumentError("use either progress or show_progress"))
    return show_progress::Bool
end

# As in v2: use every thread unless `threading = false`.
_default_workers(threading::Bool = true) = threading ? Threads.nthreads(:default) : 1
# A homotopy that cannot be copied runs on one thread.
_default_workers(H::AbstractSolverHomotopy) = has_worker_homotopy(H) ? _default_workers() : 1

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
    return TrackerOptions(; defaults..., kwargs...)
end

function _solve_options(;
        threading = nothing, tracker_options = nothing,
        endgame_options = nothing, kwargs...
    )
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
        opts = (; opts..., endgame = endgame_options)
    end
    if haskey(opts, :endgame) && opts.endgame isa Bool
        opts = (; opts..., endgame = opts.endgame ? :auto : nothing)
    end
    return opts
end

@noinline function _solve_options_dict(@nospecialize(kw::Base.Pairs))::Dict{Symbol, Any}
    d = Dict{Symbol, Any}()
    for (k, v) in pairs(kw)
        d[k] = v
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
        d[:endgame] = endgame_options
    end
    if haskey(d, :endgame) && d[:endgame] isa Bool
        d[:endgame] = d[:endgame] ? :auto : nothing
    end
    return d
end

@noinline function _check_known_kwargs(
        @nospecialize(fn), d::Dict{Symbol, Any},
        allowed::Tuple{Vararg{Symbol}}
    )
    for k in keys(d)
        k in allowed || throw(MethodError(fn, ()))
    end
    return nothing
end

_starts(x::AbstractVector{<:Number}) = [x]
_starts(xs::AbstractVector) = xs

_throw_underdetermined(m, n) = throw(
    ArgumentError(
        "the system has $m equations and $n variables, thus its solution set is not finite. " *
            "Add $(n - m) equations, or intersect with a linear subspace of codimension $(n - m)"
    )
)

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
