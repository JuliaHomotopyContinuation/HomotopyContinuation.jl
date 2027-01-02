export monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult,
    block_permutation_classes, nclasses,
    nsolutions, norbits, orbit_representatives, certification,
    permutations, trace_error,
    verify_completeness, monodromy_decompose!

struct _ChartSymmetryAction{G, C}
    gen::G
    is_param_dep::Bool
    chart::C
end
function (act::_ChartSymmetryAction)(x::AbstractVector, p)
    images = Vector{ComplexF64}[]
    _apply_symmetry_gen!(images, act.gen, act.is_param_dep, x, p, length(x))
    return chart_starts(act.chart, images)
end

##########################################################################
## MonodromyOptions, MonodromyStatistics & MonodromyResult
##########################################################################

_arc_mesh(g) = g === :arc_grid
_arc_mode(g) = g === :arc_grid
const _ARC_BENDS = (0.0, -2.0, 2.0, -5.0, 5.0)

# Slices use subspace homotopies. Only vector parameters support curved paths.
function _monodromy_graph(graph, reuse_loops, slice)
    graph !== :auto && return graph
    reuse_loops === :none && return :petal
    return slice || reuse_loops === :random ? :K4 : :arc_grid
end

# The wrapper also needs the rule to select its default round limit.
# It receives the original count keywords, before aliases are resolved.
function _monodromy_stopping(
        fixed_limit, slice = false; stopping = :auto, graph = :auto, reuse_loops = :all, edges_per_pair = 3,
        expected = nothing, expected_orbits = nothing, target_solutions_count = nothing,
        expected_classes = nothing, kwargs...
    )
    # A repair resets the clean run. Leave room for another 20 checks.
    stopping === :connected && return :connected, 40
    stopping === :auto || return stopping, fixed_limit
    graph = _monodromy_graph(graph, reuse_loops, slice)
    unknown = all(isnothing, (expected, expected_orbits, target_solutions_count, expected_classes))
    if _arc_mesh(graph) && edges_per_pair >= 3
        # A small product system can need several draws to reach another
        # factor. Stop immediately at the target, but allow a longer gap.
        return unknown ? (:connected, 40) : (:rounds, 20)
    end
    # Unknown-count linear-slice monodromy uses :K4 with an in-loop trace test;
    # match `monodromy_decompose!`'s 15-round budget so hard slice loops do not
    # stop prematurely while the trace test still shows missing points.
    slice && unknown && return :rounds, 15
    return :rounds, fixed_limit
end

struct _PointComparison{D}
    distance::D
    atol::Float64
    rtol::Float64
    triangle_inequality::Union{Nothing, Bool}
end

struct _ClassComparison{C}
    same_class::C
end

"""
    MonodromyOptions(; options...)

Options for [`monodromy_solve`](@ref).

## Stopping criteria

* `target_solutions_count` (or `expected`): The computation is stopped if this number of solutions is
  reached. Similarly, `expected_orbits` and `expected_classes` are the number of orbits under a group action and the number of equivalence classes.
* `max_loops_no_progress`: The maximal number of iterations (i.e. rounds of loops)
  without any progress. The default is 5 for `stopping = :rounds`, 40 for `stopping = :connected`, 20 if the number of solutions is given and `graph = :arc_grid`, and 15 for linear subspaces.
* `min_solutions = 1`: The minimal number of solutions before a stopping heuristic is applied.
* `stopping = :auto`: The stopping heuristic. For `:rounds` the computation is stopped after `max_loops_no_progress` rounds without
  progress. For `:connected` it is also checked whether the permutations of random loops act transitively on the solutions. This is the default for systems with
  parameters, if the number of solutions is not given. Both are heuristics and do not prove that all solutions are found.
* `timeout = Inf`: The maximal number of *seconds* the computation is allowed to run.
* `stop_callback = nothing`: A function `(nsolutions, norbits, statistics) -> Bool` to end the computation. Return `true` if the computation should be stopped.
* `catch_interrupt = false`: If true catches interruptions (e.g. issued by pressing Ctrl-C)
  and returns the partial result.
* `trace_test = :auto`: Whether a trace test is performed to check whether all solutions
  are found. This is only applicable if monodromy is performed with a linear subspace.
  See also [`trace_test`](@ref HomotopyContinuation.NumericalAlgebraicGeometry.trace_test).
* `trace_test_tol = 1e-6`: The tolerance for the trace test to be successful.

## Start solutions and path tracking

* `check_starts = true`: If `true`, we do a Newton step for each start solution for
  checking if it is valid. Solutions which are not valid are sorted out.
* `options = nothing`: The [`TrackerOptions`](@ref) for the path tracker. By default they are given by `profile = :fast`. Note that no endgame is used.
* `tearing = :safe`: Eliminate variables that appear linearly. Use `:none` to disable this.
* `threading = true`: Enable multithreading of the path tracking. The number of threads can be limited with `workers`.
* `seed`: The random seed.

## Loops in the parameter space

* `graph = :auto`: The loops are formed by the edges of a graph, whose vertices are random parameters. Possible values are `:arc_grid`, `:petal` and `:K4`. The default is
  `:arc_grid` for systems with parameters and `:K4` for linear subspaces.
* `max_active_nodes`: The number of vertices of the graph. The default is three for `:arc_grid` and six otherwise.
* `edges_per_pair = 3`: The number of edges (1 to 5) between two vertices for `:arc_grid`. The first edge is a straight line, and the others are arcs.
* `reuse_loops = :all`: Strategy to reuse other loops for new found solutions. `:all`
  propagates a new solution through all other loops, `:random` picks a random loop, `:none`
  doesn't reuse a loop.
* `parameter_sampler = nothing`: A function taking the parameter `p` and
  returning a new random parameter `q`. By default, the new parameters have the same scale as `p`.
* `conjugation`: If the system is real, the complex conjugate of a solution for real parameters is also a solution. By default, this is used
  to find new solutions for systems with parameters, unless there is a group action, a `parameter_sampler`, a `distance` or `permutations = true`. Note that the complex conjugate can lie on a different component than the start solutions. Use `false` to only compute solutions
  which are connected to the start solutions by monodromy.
* `permutations = false`: Whether to keep track of the permutations induced by the loops. See [`permutations`](@ref).

## Comparing solutions

* `group_action = nothing`: A function taking one solution and returning other solutions if
  there is a constructive way to obtain them, e.g. by symmetry.
* `group_actions = nothing`: If there is more than one group action you can use this to chain
  the application of them. For example if you have two group actions `foo` and `bar` you can
  set `group_actions=[foo, bar]`. See [`GroupActions`](@ref HomotopyContinuation.HCCore.GroupActions) for details regarding the
  application rules.
* `equivalence_classes = true`: This only applies if there is at least one group action
  supplied. We then consider two solutions in the same equivalence class if we can transform
  one to the other by the supplied group actions. We only track one solution per equivalence
  class.
* `symmetry = nothing`: A [`SymmetryGroup`](@ref). This is an alternative to `group_actions`. Here, all solutions in an orbit are returned, unless `expand_orbits = false`.
* `same_class = nothing`: A function `(x, y) -> Bool` or `(x, y, p) -> Bool` which decides whether two solutions are in the same equivalence class. Only
  one solution per equivalence class is tracked. This requires that the equivalence relation is preserved along the paths. See also [`block_permutation_classes`](@ref).
* `certify = :auto`: Whether the solutions are certified (`:auto`, `:mild`, `:full` or `:none`).
* `duplicate_check = nothing`: Use `:certified` to only accept solutions that certify as distinct.
* `distance`: The distance function used for [`UniquePoints`](@ref). If it does not satisfy the triangle inequality, use `triangle_inequality = false`.
* `unique_points_rtol`: the relative tolerance for [`unique_points`](@ref HomotopyContinuation.HCCore.unique_points).
* `unique_points_atol`: the absolute tolerance for [`unique_points`](@ref HomotopyContinuation.HCCore.unique_points).

## Storing intermediate results

* `checkpoints = nothing`: Store intermediate results, so that the computation can be continued later. See [Checkpoints](@ref). The default seed is then zero.
* `checkpoint_interval = 120`: The number of seconds between two checkpoints.
* `checkpoint_revision = 1`: Increase this number when the code for, e.g., `parameter_sampler` has changed.
* `failure_log = nothing`: The name of a file to which information about failed paths is written.
"""
struct MonodromyOptions{O <: Union{Nothing, TrackerOptions}}
    expected::Union{Nothing, Int}
    expected_orbits::Union{Nothing, Int}
    stopping::Symbol
    conjugation::Bool
    max_loops_no_progress::Int
    min_solutions::Int
    timeout::Float64
    trace_test::Symbol
    trace_tol::Float64
    stop_callback::Any
    certify::Symbol
    profile::Symbol
    options::O
    tearing::Symbol
    workers::Int
    symmetry::Union{Nothing, SymmetryGroup}
    expand_orbits::Bool
    graph::Symbol
    max_active_nodes::Int
    edges_per_pair::Int
    parameter_sampler::Any
    record_permutations::Bool
    check_starts::Bool
    seed::UInt64
    checkpoints::Union{Nothing, CheckpointStore}
    checkpoint_interval::Float64
    checkpoint_revision::Int
    failure_log::Union{Nothing, String}
    comparison::Union{Nothing, _PointComparison, _ClassComparison}
    catch_interrupt::Bool
end

MonodromyOptions(; kwargs...) = _monodromy_options(nothing, :parameters; kwargs...)

function _monodromy_options(
        system, mode::Symbol;
        expected::Union{Nothing, Int} = nothing,
        target_solutions_count::Union{Nothing, Int} = nothing,
        expected_orbits::Union{Nothing, Int} = nothing,
        expected_classes::Union{Nothing, Int} = nothing,
        stopping::Symbol = :auto,
        conjugation::Union{Nothing, Bool} = nothing,
        max_loops_no_progress::Union{Nothing, Int} = nothing,
        min_solutions::Int = 1,
        timeout::Real = Inf,
        trace_test::Union{Bool, Symbol} = :auto,
        trace_test_tol::Real = 1.0e-6,
        trace_tol::Real = trace_test_tol,
        stop_callback = nothing,
        catch_interrupt::Bool = false,
        endgame = nothing,
        certify::Symbol = :auto,
        profile::Symbol = :fast,
        options::Union{Nothing, TrackerOptions} = nothing,
        tearing::Symbol = :safe,
        workers::Int = Threads.nthreads(:default),
        symmetry = nothing,
        group_action = nothing,
        group_actions = group_action,
        same_class = nothing,
        equivalence_classes::Bool = !isnothing(group_actions) || !isnothing(same_class),
        expand_orbits::Bool = !equivalence_classes,
        duplicate_check = nothing,
        reuse_loops::Symbol = :all,
        triangle_inequality::Union{Nothing, Bool} = nothing,
        graph::Symbol = :auto,
        max_active_nodes::Union{Nothing, Int} = nothing,
        edges_per_pair::Int = 3,
        parameter_sampler = nothing,
        permutations::Bool = false,
        record_permutations::Bool = permutations,
        check_starts::Bool = true,
        checkpoints::Union{Nothing, Checkpoints.Destination} = nothing,
        checkpoint_interval::Real = 120,
        checkpoint_revision::Int = 1,
        failure_log::Union{Nothing, AbstractString} = nothing,
        distance = nothing,
        unique_points_atol = nothing,
        unique_points_rtol = nothing,
        seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
        kwargs...,
    )
    no_more_keywords(:monodromy_solve, _monodromy_options, kwargs)
    trace_test isa Bool && (trace_test = trace_test ? :always : :never)
    endgame === nothing || endgame === false || throw(
        ArgumentError(
            "monodromy tracks regular fibers without an endgame. Use solve for singular targets."
        )
    )
    !isnothing(options) && options.mode !== :main &&
        throw(ArgumentError("monodromy requires TrackerOptions(mode = :main)"))
    if !isnothing(group_actions)
        isnothing(symmetry) || throw(ArgumentError("use either group_actions or symmetry"))
        symmetry = group_actions
    end
    if !isnothing(same_class)
        isnothing(symmetry) || throw(ArgumentError("use either same_class or symmetry"))
        equivalence_classes && !expand_orbits ||
            throw(ArgumentError("same_class provides representatives only"))
        all(isnothing, (distance, unique_points_atol, unique_points_rtol, duplicate_check)) ||
            throw(ArgumentError("same_class replaces the numerical or certified duplicate check"))
        v = ComplexF64[]
        applicable(same_class, v, v, v) || applicable(same_class, v, v) ||
            throw(ArgumentError("same_class must accept (x, y, p) or (x, y)"))
        if !isnothing(expected_classes)
            isnothing(expected_orbits) || throw(ArgumentError("specify only one class count"))
            expected_orbits = expected_classes
        end
        !isnothing(expected) && !isnothing(expected_orbits) &&
            throw(ArgumentError("specify only one target count for same_class"))
    elseif !isnothing(expected_classes)
        throw(ArgumentError("expected_classes requires same_class"))
    end
    if !isnothing(duplicate_check)
        duplicate_check === :certified || throw(ArgumentError("unsupported duplicate check"))
        certify in (:auto, :full) || throw(ArgumentError("certified duplicate checks require certification"))
        all(isnothing, (distance, unique_points_atol, unique_points_rtol)) ||
            throw(ArgumentError("a custom distance cannot certify equality"))
    end
    # Custom distance searches scan all representatives for either metric hint.
    reuse_loops in (:all, :none, :random) || throw(ArgumentError("invalid loop reuse policy"))
    automatic = graph === :auto
    graph = _monodromy_graph(graph, reuse_loops, mode === :slice)
    if isnothing(max_active_nodes)
        max_active_nodes = graph === :arc_grid ? 3 : 6
    end
    if !isnothing(target_solutions_count)
        isnothing(expected) && isnothing(expected_orbits) ||
            throw(ArgumentError("specify only one target count"))
        if equivalence_classes
            expected_orbits = target_solutions_count
        else
            expected = target_solutions_count
        end
    end
    checkpoint_interval >= 0 || throw(ArgumentError("negative checkpoint interval"))
    expected !== nothing && expected < 1 &&
        throw(ArgumentError("expected must be positive, got $expected"))
    expected_orbits !== nothing && expected_orbits < 1 &&
        throw(ArgumentError("expected_orbits must be positive, got $expected_orbits"))
    sym = normalize_symmetry(symmetry)
    expected_orbits !== nothing && sym === nothing && same_class === nothing &&
        throw(ArgumentError("expected_orbits requires symmetry or same_class"))
    stopping, default_limit = _monodromy_stopping(
        5, mode === :slice;
        stopping, graph, edges_per_pair, expected, expected_orbits
    )
    max_loops_no_progress = something(max_loops_no_progress, default_limit)
    max_loops_no_progress >= 1 ||
        throw(ArgumentError("max_loops_no_progress must be >= 1, got $max_loops_no_progress"))
    min_solutions >= 1 ||
        throw(ArgumentError("min_solutions must be >= 1, got $min_solutions"))
    timeout > 0 || throw(ArgumentError("timeout must be positive, got $timeout"))
    trace_test in (:auto, :always, :never) ||
        throw(ArgumentError("trace_test must be :auto, :always, or :never, got :$trace_test"))
    trace_tol > 0 || throw(ArgumentError("trace_tol must be positive, got $trace_tol"))
    certify in (:auto, :mild, :full, :none) ||
        throw(ArgumentError("certify must be :auto, :mild, :full, or :none, got :$certify"))
    profile in (:fast, :default, :thorough) ||
        throw(ArgumentError("profile must be :fast, :default, or :thorough, got :$profile"))
    tearing in (:safe, :aggressive, :none, :auto) ||
        throw(ArgumentError("tearing must be :safe, :aggressive, :none, or :auto, got :$tearing"))
    workers >= 1 || throw(ArgumentError("workers must be positive, got $workers"))
    !isnothing(failure_log) && isempty(strip(failure_log)) &&
        throw(ArgumentError("failure_log requires a file path"))
    graph in (:auto, :K4, :petal, :arc_grid) ||
        throw(ArgumentError("graph must be :auto, :K4, :petal or :arc_grid, got :$graph"))
    max_active_nodes >= 2 ||
        throw(ArgumentError("max_active_nodes must be >= 2, got $max_active_nodes"))
    stopping in (:rounds, :connected) || throw(ArgumentError("unknown stopping rule"))
    conjugation === true && !_arc_mesh(graph) && throw(
        ArgumentError(
            "conjugation requires graph = :arc_grid"
        )
    )
    if stopping === :connected
        _arc_mesh(graph) && edges_per_pair >= 3 ||
            throw(ArgumentError("stopping = :connected requires :arc_grid with at least 3 edges per pair"))
        isnothing(expected) && isnothing(expected_orbits) ||
            throw(ArgumentError("stopping = :connected is for unknown solution counts"))
    end
    if _arc_mesh(graph)
        1 <= edges_per_pair <= length(_ARC_BENDS) ||
            throw(ArgumentError("edges_per_pair must be between 1 and 5"))
        max_active_nodes == 2 && edges_per_pair == 1 &&
            throw(ArgumentError("a single path between two nodes cannot close a loop"))
    elseif edges_per_pair != 3
        throw(ArgumentError("edges_per_pair requires :arc_grid"))
    end
    comparison = isnothing(same_class) ? nothing : _ClassComparison(same_class)
    if !isnothing(distance) || !isnothing(unique_points_atol) || !isnothing(unique_points_rtol)
        atol = Float64(something(unique_points_atol, 1.0e-14))
        rtol = Float64(something(unique_points_rtol, 1.0e-8))
        isfinite(atol) && isfinite(rtol) && min(atol, rtol) >= 0 ||
            throw(ArgumentError("invalid point tolerance"))
        isnothing(sym) || throw(ArgumentError("use either a custom distance or a symmetry group"))
        comparison = _PointComparison(
            something(distance, point_distance), atol, rtol,
            triangle_inequality
        )
        tearing = :none
    end
    # A start or a target can describe the full fiber. Component searches
    # must opt out. Reflection itself supplies no loop permutation.
    if isnothing(conjugation)
        # For an unseeded projective family, keep a generic complex base.
        # A forced real node can make a later real parameter path singular.
        projective_search = mode === :unseeded && size(system, 1) < size(system, 2)
        conjugation = automatic && mode !== :slice && !projective_search && _arc_mesh(graph) &&
            isnothing(sym) && isnothing(comparison) &&
            isnothing(parameter_sampler) && !record_permutations &&
            is_real_cert_system(certifiable(system), nothing)
    end
    return MonodromyOptions(
        expected,
        expected_orbits,
        stopping,
        conjugation,
        max_loops_no_progress,
        min_solutions,
        Float64(timeout),
        trace_test,
        Float64(trace_tol),
        stop_callback,
        certify,
        profile,
        options,
        tearing === :auto ? :safe : tearing,
        workers,
        sym,
        expand_orbits,
        graph,
        max_active_nodes,
        edges_per_pair,
        parameter_sampler,
        record_permutations,
        check_starts,
        UInt64(seed),
        Checkpoints.store(checkpoints),
        Float64(checkpoint_interval),
        checkpoint_revision,
        isnothing(failure_log) ? nothing : abspath(failure_log),
        comparison,
        catch_interrupt,
    )
end

"""
    MonodromyStatistics

Statistics about a [`monodromy_solve`](@ref) computation. They are stored in the field `statistics` of a [`MonodromyResult`](@ref).

* `tracked_paths`: The number of tracked paths. Every edge of a loop is counted separately.
* `completed_cycles`: The number of loops.
* `stagnant_cycles`: The number of consecutive rounds without new solutions at the end.
* `tracking_failures`: The number of paths that failed or whose endpoint was rejected.
* `discarded_uncertified`: The number of solutions that were discarded because they could not be certified.
* `jump_collisions_repaired`: The number of times two paths had the same endpoint and were tracked again with stricter options.
* `duplicate_fast_hits`: The number of endpoints that were identified with a known solution without a certification.
* `krawczyk_certifications`: The number of certifications.
* `arb_escalations`: The number of certifications that needed arbitrary precision.
* `estimated_solutions`: An estimate for the total number of solutions. It is `NaN` if there is not enough data.
* `trace_error`: The error of the trace test, or `NaN` if there was no trace test.
* `seconds`: The time in seconds for the different parts of the computation (`:seed`, `:track`, `:dedup`, `:lift` and `:total`).
* `solutions`: The number of solutions after each loop. With a group action these are the numbers of orbits.
"""
mutable struct MonodromyStatistics
    tracked_paths::Int
    completed_cycles::Int
    stagnant_cycles::Int
    tracking_failures::Int
    discarded_uncertified::Int
    duplicate_check::Symbol
    jump_collisions_repaired::Int
    duplicate_fast_hits::Int
    krawczyk_certifications::Int
    arb_escalations::Int
    estimated_solutions::Float64
    trace_error::Float64
    seconds::Dict{Symbol, Float64}
    solutions::Vector{Int}
end

function MonodromyStatistics()
    return MonodromyStatistics(
        0, 0, 0, 0, 0, :none, 0, 0, 0, 0, NaN, NaN,
        Dict{Symbol, Float64}(
            :seed => 0.0, :track => 0.0, :dedup => 0.0, :lift => 0.0, :total => 0.0,
        ),
        Int[],
    )
end

# The counters of the progress display: new solutions in the current and in
# the last loop, and the number of loops at the end without a new solution.
_solutions_current_loop(s::MonodromyStatistics, n::Int) =
    isempty(s.solutions) ? n : n - s.solutions[end]
_solutions_last_loop(s::MonodromyStatistics) = length(s.solutions) > 1 ?
    s.solutions[end] - s.solutions[end - 1] : 0
function _loops_no_change(s::MonodromyStatistics, n::Int)
    k = 0
    for i in length(s.solutions):-1:1
        s.solutions[i] == n || break
        k += 1
    end
    return max(k - 1, 0)
end

function Base.getproperty(s::MonodromyStatistics, name::Symbol)
    name === :tracked_loops && return Ref(getfield(s, :completed_cycles))
    return getfield(s, name)
end
Base.propertynames(::MonodromyStatistics, private::Bool = false) =
    (fieldnames(MonodromyStatistics)..., :tracked_loops)

"""
    MonodromyResult

The monodromy result contains the result of the [`monodromy_solve`](@ref) computation.
The solutions are returned by [`solutions`](@ref), the parameters by [`parameters`](@ref) and the
[`PathResult`](@ref)s by [`results`](@ref). If the solutions were certified, [`certification`](@ref) returns the certificates.

It is possible to pass a `MonodromyResult` directly to [`solve`](@ref), [`certify`](@ref) and [`verify_completeness`](@ref). For example, `solve(M, q)`
computes the solutions for the parameters `q`.

If new parameters were used during the computation, the solutions are tracked back to the given parameters. If this fails for some of the
solutions, the status is `:incomplete_return`. If the solutions could not be certified, the status is `:incomplete_certification`.
"""
struct MonodromyResult
    system::Any
    solutions::Vector{Vector{ComplexF64}}
    parameters::Any
    status::Symbol
    orbit_representatives::Vector{Vector{ComplexF64}}
    orbits::Vector{Vector{Int}}
    symmetry::Union{Nothing, SymmetryGroup}
    expand_orbits::Bool
    certification::Union{Nothing, CertificationResult}
    permutations::Vector{Vector{Int}}
    trace_error::Float64
    statistics::MonodromyStatistics
    workers::Int
    seed::UInt64
    tearing::Symbol
    results::Vector{PathResult}
end

function _monodromy_records(sols, ids = eachindex(sols), arrivals = nothing)
    return map(eachindex(sols)) do i
        rec = PathResult(i, :success, sols[i], 0, TrackerResult[], :none)
        rec.multiplicity = 1
        arrival = isnothing(arrivals) ? nothing : get(arrivals, ids[i], nothing)
        if !isnothing(arrival)
            rec.start_solution = first(arrival)
            isnothing(last(arrival)) || push!(rec.attempts, last(arrival))
        end
        rec
    end
end

# Preserve the constructor for a fiber supplied without tracking data.
function MonodromyResult(
        system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing
    )
    return MonodromyResult(
        system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing, _monodromy_records(solutions)
    )
end

function with_fields(
        R::MonodromyResult;
        system = R.system, solutions = R.solutions, parameters = R.parameters,
        status = R.status, orbit_representatives = R.orbit_representatives,
        orbits = R.orbits, symmetry = R.symmetry, expand_orbits = R.expand_orbits,
        certification = R.certification, permutations = R.permutations,
        trace_error = R.trace_error, statistics = R.statistics,
        workers = R.workers, seed = R.seed, tearing = R.tearing,
        results = nothing
    )
    res = isnothing(results) ?
        (solutions === R.solutions ? R.results : _monodromy_records(solutions)) :
        results
    return MonodromyResult(
        system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing, res
    )
end

_empty_monodromy_result(
    F_sys, params, status::Symbol, opts::MonodromyOptions,
    stats::MonodromyStatistics, eff_workers::Int; tearing::Symbol = opts.tearing
) =
    MonodromyResult(
    F_sys, Vector{ComplexF64}[], params, status,
    Vector{ComplexF64}[], Vector{Int}[], opts.symmetry, opts.expand_orbits,
    nothing, Vector{Int}[], NaN, stats, eff_workers, opts.seed, tearing
)

function Base.getproperty(R::MonodromyResult, name::Symbol)
    name === :duplicate_check && return getfield(R, :statistics).duplicate_check
    return getfield(R, name)
end
Base.propertynames(::MonodromyResult, private::Bool = false) =
    (fieldnames(MonodromyResult)..., :duplicate_check)
Certification.solutions(R::MonodromyResult) = R.solutions
nsolutions(R::MonodromyResult) = length(R.solutions)
ModelKit.parameters(R::MonodromyResult) = R.parameters
is_complete(R::MonodromyResult) = R.status === :complete
"""
    orbits(M::MonodromyResult)

Return the orbits of the solutions under the group action. Each orbit is a vector of indices of `solutions(M)`.
"""
orbits(R::MonodromyResult) = R.orbits
"""
    norbits(M::MonodromyResult)

Returns the number of orbits of solutions under the group action.
"""
norbits(R::MonodromyResult) = length(R.orbit_representatives)
"""The number of equivalence classes of solutions. The same as [`norbits`](@ref)."""
nclasses(R::MonodromyResult) = norbits(R)
"""
    orbit_representatives(M::MonodromyResult)

Returns one solution for each orbit of the group action.
"""
orbit_representatives(R::MonodromyResult) = R.orbit_representatives
certification(R::MonodromyResult) = R.certification
"""
    trace_error(M::MonodromyResult)

Return the error of the trace test, or `NaN` if there was no trace test. This is a numerical value which is close to zero if all
solutions were found.
"""
trace_error(R::MonodromyResult) = R.trace_error

"""
    permutations(r::MonodromyResult; reduced = true)

Return the permutations of the solutions that are induced by tracking over the loops. The `j`-th column of the returned matrix
is the permutation for the `j`-th loop.
If `reduced = false`, then all permutations are returned.
If `reduced = true` then permutations without repetitions are returned.
The option `permutations = true` is required in [`monodromy_solve`](@ref).

Example: monodromy loop for a varying line that intersects two circles.
```julia
@var x[1:2] a b c
c1 = (x[1] - 2)^2 + x[2]^2 - 1
c2 = (x[1] + 2)^2 + x[2]^2 - 1
F = [c1 * c2; a * x[1] + b * x[2] - c]
S = monodromy_solve(F, [[1, 0]], [1, 1, 1]; parameters = [a, b, c], permutations = true)

permutations(S)
```

Here, only the two points on the first circle are permuted, because the start solution lies on this circle.
"""
function permutations(R::MonodromyResult; reduced::Bool = true)
    ps = reduced ? unique(R.permutations) : R.permutations
    return isempty(ps) ? zeros(Int, norbits(R), 0) : stack(ps)
end

# With symmetry or `duplicate_check = :class` classes of solutions are counted.
_counts_classes(R::MonodromyResult) = R.duplicate_check === :class || R.symmetry !== nothing

function Base.show(io::IO, R::MonodromyResult)
    return if _counts_classes(R)
        print(io, "MonodromyResult(", nclasses(R), nclasses(R) == 1 ? " class" : " classes", " of solutions)")
    else
        print(io, "MonodromyResult(", nsolutions(R), " ", Printing.plural("solution", nsolutions(R)), ")")
    end
end

Base.show(io::IO, ::MIME"text/plain", R::MonodromyResult) =
    Printing.block(io -> _show_monodromy_result(io, R), io)

function _show_monodromy_result(io::IO, R::MonodromyResult)
    Printing.header(io, "MonodromyResult")
    println(io, "• return_code → :", R.status)
    st = R.statistics
    if _counts_classes(R)
        println(io, "• ", nclasses(R), nclasses(R) == 1 ? " class" : " classes", " of solutions (modulo group action)")
    else
        println(io, "• ", nsolutions(R), " ", Printing.plural("solution", nsolutions(R)))
    end
    println(io, "• ", st.completed_cycles, " tracked ", Printing.plural("loop", st.completed_cycles))
    if !isempty(st.solutions)
        # The history counts orbits, even when the result expands each orbit.
        extra = norbits(R) - last(st.solutions)
        if extra > 0
            unit = _counts_classes(R) ? (extra == 1 ? "class" : "classes") : Printing.plural("solution", extra)
            println(io, "• ", extra, " additional ", unit, " since the last recorded loop")
        end
    end
    println(io, "• random_seed → ", sprint(show, R.seed))
    isnan(R.trace_error) || println(io, "• trace → ", round(R.trace_error; sigdigits = 5))
    # Further information.
    if _counts_classes(R) && nsolutions(R) != nclasses(R)
        println(io, "• ", nsolutions(R), " solutions in total")
    end
    C = R.certification
    C === nothing || println(
        io, "• ", ncertified(C), " certified ",
        Printing.plural("solution", ncertified(C)), " (", ndistinct_certified(C), " distinct)"
    )
    isnan(st.estimated_solutions) ||
        println(io, "• estimated number of solutions → ", round(st.estimated_solutions; digits = 1))
    return st.tracking_failures > 0 && Printing.warnln(
        io,
        "• $(st.tracking_failures) failed path $(Printing.plural("leg", st.tracking_failures))"
    )
end

function Base.show(io::IO, S::MonodromyStatistics)
    return print(io, "MonodromyStatistics(", S.completed_cycles, " tracked loops)")
end
Base.show(io::IO, ::MIME"text/plain", S::MonodromyStatistics) = Printing.block(io) do io
    println(io, "MonodromyStatistics")
    Printing.fieldname(io, :tracked_loops, S.completed_cycles)
    Printing.fieldname(io, :tracking_failures, S.tracking_failures)
    if !isempty(S.solutions)
        println(io, " • solutions after each completed loop (orbits with symmetry)")
        col = 3
        print(io, "   ")
        for (i, n) in enumerate(S.solutions)
            text = i == length(S.solutions) ? string(n) : string(n, ',')
            if col > 3 && col + 1 + textwidth(text) > displaysize(io)[2]
                print(io, "\n   ")
                col = 3
            end
            col > 3 && print(io, ' ')
            print(io, text)
            col += textwidth(text) + (col > 3)
        end
        println(io)
    end
    # Further information.
    Printing.fieldname(io, :tracked_paths, S.tracked_paths)
    Printing.fieldname(io, :loops_without_new_solutions, S.stagnant_cycles)
    isnan(S.estimated_solutions) || Printing.fieldname(io, :estimated_solutions, S.estimated_solutions)
end

export is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct

seed(R::MonodromyResult) = R.seed
is_success(R::MonodromyResult) = is_complete(R)
"""
    is_heuristic_stop(M::MonodromyResult)

Returns `true` if the monodromy computation stopped due to the heuristic, i.e. because no new solutions were found for some time.
"""
is_heuristic_stop(R::MonodromyResult) = R.status === :heuristic_stop
trace(R::MonodromyResult) = trace_error(R)
nresults(R::MonodromyResult) = length(R.results)
# A monodromy result is a list of its solutions.
Base.length(R::MonodromyResult) = nsolutions(R)
Base.eltype(::Type{MonodromyResult}) = Vector{ComplexF64}
Base.iterate(R::MonodromyResult, state...) = iterate(solutions(R), state...)
Base.getindex(R::MonodromyResult, i) = solutions(R)[i]
Base.firstindex(R::MonodromyResult) = 1
Base.lastindex(R::MonodromyResult) = length(R)
"""
    results(result::MonodromyResult)

Returns the computed [`PathResult`](@ref)s in the same order as [`solutions`](@ref). Each of them contains the information about the last path
that was tracked for the solution. Start solutions, and solutions that were obtained by a group action or by complex conjugation, have a
[`PathResult`](@ref) with zero steps.
"""
results(R::MonodromyResult) = R.results
"""
    ndiscarded_uncertified(M::MonodromyResult)

Return the number of tracked endpoints discarded because they failed certification.
"""
ndiscarded_uncertified(R::MonodromyResult) = R.statistics.discarded_uncertified
function ncertified_distinct(R::MonodromyResult)
    C = certification(R)
    return isnothing(C) ? 0 : ndistinct_certified(C)
end

export SymmetricGroup

"""
    SymmetricGroup(n)

The symmetric group S(n). Iterating over it gives all permutations of `1:n` as vectors. This is useful for defining group actions.

```julia
relabeling(v) = map(p -> v[p], SymmetricGroup(3))
```
"""
struct SymmetricGroup
    n::Int
    function SymmetricGroup(n::Integer)
        n >= 0 || throw(ArgumentError("negative permutation size"))
        return new(n)
    end
end
Base.length(G::SymmetricGroup) = factorial(G.n)
Base.eltype(::Type{SymmetricGroup}) = Vector{Int}
Base.show(io::IO, G::SymmetricGroup) = print(io, "SymmetricGroup(", G.n, ")")
# Factoradic unranking lists the permutations without storing the group.
function Base.iterate(G::SymmetricGroup, k::Int = 0)
    k < length(G) || return nothing
    remaining = collect(1:G.n)
    perm = similar(remaining)
    r = k
    for i in eachindex(perm)
        j, r = divrem(r, factorial(G.n - i))
        perm[i] = popat!(remaining, j + 1)
    end
    return perm, k + 1
end

export independent_normal, weighted_normal

"""
    independent_normal(p::AbstractVector)

Sample a vector where each entry is drawn independently from the complex Normal distribution.

    independent_normal(L::LinearSubspace)

Creates a random linear subspace of the same dimension as `L`.
"""
independent_normal(p) = independent_normal(Random.default_rng(), p)
independent_normal(rng::Random.AbstractRNG, p::AbstractVector) = randn(rng, ComplexF64, length(p))
independent_normal(rng::Random.AbstractRNG, L::LinearSubspace) =
    rand_subspace(ambient_dim(L); dim = dim(L), rng)

"""
    weighted_normal(p::AbstractVector)

Sample a vector `q` where each entry `q[i]` is drawn independently from the complex Normal distribution with variance `|p[i]|^2`.

    weighted_normal(L::LinearSubspace)

Creates a random linear subspace `Ax = a` by sampling the entries `A[i,j]` from the complex Normal distribution with variance `|B[i,j]|^2`
and `a[i]` from the complex Normal distribution with variance `|b[i]|^2`, where `L = {Bx = b}`.
"""
weighted_normal(p) = weighted_normal(Random.default_rng(), p)
weighted_normal(rng::Random.AbstractRNG, p::AbstractVector) = independent_normal(rng, p) .* abs.(p)
function weighted_normal(rng::Random.AbstractRNG, L::LinearSubspace)
    A, b = extrinsic(L)
    return LinearSubspace(randn(rng, ComplexF64, size(A)) .* abs.(A), weighted_normal(rng, b))
end

function solve(
        F::StartSystemInput, R::MonodromyResult; target_parameters = nothing,
        target_subspace = nothing, kwargs...
    )
    isnothing(target_parameters) && isnothing(target_subspace) &&
        throw(ArgumentError("supply target_parameters or target_subspace"))
    if parameters(R) isa LinearSubspace
        return solve(
            F, solutions(R); start_subspace = parameters(R),
            target_subspace = something(target_subspace, target_parameters), kwargs...
        )
    end
    return solve(F, solutions(R); start_parameters = parameters(R), target_parameters, kwargs...)
end

function real_solutions(R::MonodromyResult; atol::Real = 1.0e-6, tol::Real = atol, rtol::Real = 0.0)
    return [real_representative(r) for r in results(R) if is_real(r; tol, rtol)]
end
nreal(R::MonodromyResult; kwargs...) = count(r -> is_real(r; kwargs...), results(R))

certify(F::InterpretedSystem, R::MonodromyResult, ::Nothing = nothing; kwargs...) =
    certify(F, solutions(R), parameters(R); kwargs...)
certify(F::InterpretedSystem, R::MonodromyResult, cache::CertifyCache; kwargs...) =
    certify(F, solutions(R), parameters(R); cache, kwargs...)
certify(F::System, R::MonodromyResult, cache::CertifyCache; kwargs...) =
    certify(Certification.checked_cache_system(F, cache), R, cache; kwargs...)

function _monodromy_cert_params(R::MonodromyResult)::Union{Nothing, AbstractVector}
    p = parameters(R)
    return p isa AbstractVector ? p : nothing
end

function _monodromy_cert_groups(
        R::MonodromyResult, variable_groups::Union{Nothing, AbstractVector}
    )::Union{Nothing, AbstractVector}
    isnothing(variable_groups) || return variable_groups
    return isempty(R.results) ? nothing : first(R.results).projective_groups
end

function certify(
        F::Union{System, InterpretedSystem},
        R::MonodromyResult,
        opts::CertifyOptions;
        target_parameters::Union{Nothing, AbstractVector} = _monodromy_cert_params(R),
        cache::Union{Nothing, CertifyCache} = nothing,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::CertificationResult
    return certify(
        F, solutions(R), opts;
        target_parameters, cache,
        variable_groups = _monodromy_cert_groups(R, variable_groups),
    )
end

function certify_summary(
        F::Union{System, InterpretedSystem},
        R::MonodromyResult,
        opts::CertifyOptions = CertifyOptions();
        target_parameters::Union{Nothing, AbstractVector} = _monodromy_cert_params(R),
        cache::Union{Nothing, CertifyCache} = nothing,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::CertificationSummary
    return certify_summary(
        F, solutions(R), opts;
        target_parameters, cache,
        variable_groups = _monodromy_cert_groups(R, variable_groups),
    )
end
