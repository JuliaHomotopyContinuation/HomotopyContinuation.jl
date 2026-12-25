export monodromy_solve, start_pair,
    MonodromyOptions, MonodromyStatistics, MonodromyResult,
    SymmetryGroup, block_symmetric_group, block_permutation_classes, nclasses,
    nsolutions, orbits, norbits, orbit_representatives, certification,
    permutations, trace_error,
    verify_completeness, monodromy_decompose!

##########################################################################
## First-Class Symmetry & Deck Transformations (`SymmetryGroup`)
##########################################################################

"""
    SymmetryGroup(generators...; max_orbit = 1024)

Finite group of fiber symmetries or deck transformations defined by generator callables.
Each generator `g` may have signature `g(x)` or `g(x, p)` and return either a single
point (`AbstractVector{<:Number}`) or an iterable of points.

During [`monodromy_solve`](@ref), `FiberPool` closes orbits via BFS over `generators`
(capped at `max_orbit`), tracking only one canonical representative per orbit. By default
(`expand_orbits = true`), full orbits are materialized in `solutions(R)` and tracked in
`solve(R, q)` so symmetry-breaking target parameters `q` never silently drop solutions.
"""
struct SymmetryGroup
    generators::Vector{Any}
    is_param_dependent::Vector{Bool}
    max_orbit::Int
end

function _detect_generator_arity(g)
    has_2 = applicable(g, ComplexF64[], ComplexF64[])
    has_1 = applicable(g, ComplexF64[])
    if has_2
        return true
    elseif has_1
        return false
    else
        throw(ArgumentError(
            "SymmetryGroup generator $(typeof(g)) must be callable as g(x) or g(x, p)"))
    end
end

function SymmetryGroup(generators...; max_orbit::Int = 1024)
    max_orbit >= 1 || throw(ArgumentError("max_orbit must be positive, got $max_orbit"))
    if length(generators) == 1 && generators[1] isa SymmetryGroup
        G = generators[1]::SymmetryGroup
        return G.max_orbit == max_orbit ? G :
            SymmetryGroup(copy(G.generators), copy(G.is_param_dependent), max_orbit)
    end
    gens = Any[]
    pdeps = Bool[]
    for g in generators
        if g isa SymmetryGroup
            append!(gens, g.generators)
            append!(pdeps, g.is_param_dependent)
        else
            push!(gens, g)
            push!(pdeps, _detect_generator_arity(g))
        end
    end
    SymmetryGroup(gens, pdeps, max_orbit)
end

"""
    GroupActions(actions::Function...)

Store a bunch of group actions `(f1, f2, f3, ...)`. An action returns one point, or a tuple or
vector of points. The actions are applied in the following sense:
1. `f1` is applied on the original solution `s`
2. `f2` is applied on `s` and the results of 1
3. `f3` is applied on `s` and the results of 1 and 2
and so on. `GroupActions(f1, f2)(s)` returns all these points, starting with `s`.

[`monodromy_solve`](@ref) and [`unique_points`](@ref) accept it as `group_actions`. They use the
whole group that the actions generate.

```julia-repl
julia> GroupActions(s -> (s * s,), s -> (2s, -s, 5s))(3)
8-element Vector{Int64}:
  3
  9
 18
 -9
 45
  6
 -3
 15
```
"""
struct GroupActions{T<:Tuple}
    actions::T
end
GroupActions(::Nothing) = GroupActions(())
GroupActions(actions::GroupActions) = actions
GroupActions(actions::Function...) = GroupActions(actions)
GroupActions(actions::AbstractVector) = GroupActions(Tuple(actions))
function (G::GroupActions)(s::T) where {T}
    S = T[s]
    _apply_actions(y -> y != s && push!(S, convert(T, y)), G.actions, s)
    S
end
function _apply_actions(f, actions::Tuple, x)
    y = first(actions)(x)
    rest = Base.tail(actions)
    for z in (y isa AbstractVector{<:Number} || y isa Number ? (y,) : y)
        f(z)
        _apply_actions(f, rest, z)
    end
    _apply_actions(f, rest, x)
end
_apply_actions(f, ::Tuple{}, x) = nothing
Base.show(io::IO, G::GroupActions) =
    print(io, "GroupActions(", _count_string(length(G.actions), "action"), ")")

function _normalize_symmetry(sym)
    sym === nothing && return nothing
    sym isa SymmetryGroup && return sym
    sym isa GroupActions && return SymmetryGroup(sym.actions...)
    if sym isa Tuple || sym isa AbstractVector
        return SymmetryGroup(sym...)
    end
    SymmetryGroup(sym)
end

struct _ChartSymmetryAction{G,C}
    gen::G
    is_param_dep::Bool
    chart::C
end
function (act::_ChartSymmetryAction)(x::AbstractVector, p)
    images = Vector{ComplexF64}[]
    _apply_symmetry_gen!(images, act.gen, act.is_param_dep, x, p, length(x))
    _chart_starts(act.chart, images)
end

struct _BlockPermAction
    src::Vector{Int}
    dst::Vector{Int}
end

function (act::_BlockPermAction)(x::AbstractVector)
    y = Vector{ComplexF64}(x)
    src, dst = act.src, act.dst
    @inbounds for k in eachindex(src)
        y[dst[k]] = x[src[k]]
    end
    y
end

"""
    block_symmetric_group(blocks::AbstractVector{<:AbstractVector{<:Integer}}; max_orbit = 1024)

Construct the symmetric group `S_k` permuting `k = length(blocks)` equal-sized variable
blocks while leaving all other coordinates fixed. Generated by the adjacent transposition
`(1 2)` and the `k`-cycle `(1 2 … k)`.
"""
function block_symmetric_group(
    blocks::AbstractVector{<:AbstractVector{<:Integer}};
    max_orbit::Int = 1024,
)
    k = length(blocks)
    k == 0 && return SymmetryGroup(; max_orbit)
    L = length(blocks[1])
    L >= 1 || throw(ArgumentError("blocks must be non-empty"))
    seen = Set{Int}()
    bvecs = Vector{Vector{Int}}(undef, k)
    for (bi, blk) in enumerate(blocks)
        length(blk) == L || throw(ArgumentError("all blocks must have equal length $L"))
        bv = Int[Int(i) for i in blk]
        for idx in bv
            idx >= 1 || throw(ArgumentError("block indices must be positive, got $idx"))
            idx in seen && throw(ArgumentError("block indices must be disjoint; duplicate $idx"))
            push!(seen, idx)
        end
        bvecs[bi] = bv
    end
    eff_max = k <= 12 ? max(max_orbit, factorial(k)) : max_orbit
    k == 1 && return SymmetryGroup(; max_orbit = eff_max)
    # Generator 1: swap block 1 and block 2
    src1 = vcat(bvecs[1], bvecs[2])
    dst1 = vcat(bvecs[2], bvecs[1])
    g1 = _BlockPermAction(src1, dst1)
    k == 2 && return SymmetryGroup(g1; max_orbit = eff_max)
    # Generator 2: k-cycle 1 -> 2 -> ... -> k -> 1
    src2 = reduce(vcat, bvecs)
    dst2 = reduce(vcat, [bvecs[mod1(i + 1, k)] for i = 1:k])
    g2 = _BlockPermAction(src2, dst2)
    SymmetryGroup(g1, g2; max_orbit = eff_max)
end

function Base.show(io::IO, G::SymmetryGroup)
    print(io, "SymmetryGroup(", length(G.generators), " generator",
        length(G.generators) == 1 ? "" : "s", ", max_orbit=", G.max_orbit, ")")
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
    slice || reuse_loops === :random ? :K4 : :arc_grid
end

# The v2 wrapper also needs the rule to select its default round limit.
# It receives the original count keywords, before aliases are resolved.
function _monodromy_stopping(fixed_limit, slice=false; stopping=:auto, graph=:auto, reuse_loops=:all, edges_per_pair=3,
        expected=nothing, expected_orbits=nothing, target_solutions_count=nothing,
        expected_classes=nothing, kwargs...)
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
    :rounds, fixed_limit
end

struct _PointComparison{D}
    distance::D
    atol::Float64
    rtol::Float64
    triangle_inequality::Union{Nothing,Bool}
end

struct _ClassComparison{C}
    same_class::C
end

"""
    MonodromyOptions(; kwargs...)

Configuration for [`monodromy_solve`](@ref), aligned with [`solve`](@ref) and [`Solver`](@ref).

- **Stopping**: `expected`, `expected_orbits`, `stopping = :auto`, `max_loops_no_progress`,
  `min_solutions = 1`, `timeout = Inf`, `trace_test = :auto`, `trace_tol = 1e-6`,
  `stop_callback = nothing`. If both counts are given, the same fiber must
  reach both targets. The point count includes expanded symmetry images.
- Set `catch_interrupt = true` to keep the solutions found so far on Ctrl+C. The running
  batches are completed first, and the result has the status `:interrupted`. A second Ctrl+C
  stops immediately.
- With `permutations = true`, the search completes the current round after it reaches the
  target count. Otherwise the permutations would not be known for all solutions.
- **Tracking & Certification**: `certify = :auto` (`:auto | :mild | :full | :none`),
  `profile = :fast`, `options = nothing`, `tearing = :safe`,
  `workers = Threads.nthreads(:default)`.
- For parameter vectors, the automatic graph uses complex conjugation
  when HomotopyContinuation verifies that the equations respect it. This applies with or
  without supplied starts and target counts. It requires the default
  sampler, standard duplicate checks, and no symmetry or permutation request.
  At a real parameter node, HomotopyContinuation also considers the conjugate of each new
  solution. This operation supplies no loop permutation or stopping check.
  A conjugate can belong to a different component. Set `conjugation = false`
  to restrict the search to components selected by the starts.
  For an explicit `:arc_grid`, set `conjugation = true` to
  enable this step. A custom sampler controls all additional nodes.
- By default, `stopping = :auto` selects `:connected` for `:arc_grid`
  with at least three edges per pair and no target count. With
  a target, `:arc_grid` stops at the target or after 20 rounds without
  progress. Other graphs and explicit `stopping = :rounds` use five rounds.
- `:connected` combines loop permutations from fresh parameter values. It
  requires two disjoint groups of checks for at least 1,000 orbits, or three
  for 100 to 999 orbits. Each group must connect all known orbits. A late
  discovery requires another group and a longer period without progress.
  Validation can also stop after 20 clean checks, returning
  `:heuristic_stop` on agreement or `:inconclusive` if the limit expires.
  Neither status proves completeness. The default limit is 40 rounds without
  progress. Tracking failures or an
  open mesh reset validation, while repaired collisions that still close
  cleanly are treated as neutral. Set `max_loops_no_progress` to
  override the limit.
- New parameters are drawn at the scale of the given parameters. If one of them is much
  smaller than the others or than 1, the search changes to a common scale after five rounds
  without progress. It does not stop before it has used this scale in five rounds.
- Monodromy tracks regular fibers in `mode = :main` without an endgame.
  Both `endgame = nothing` and `endgame = false` select this behavior.
  Each fast leg allows 10,000 steps, 3,000 double-double steps, 400
  quad-double steps and 60,000 cost units. An explicit `options` argument
  replaces the profile settings for discovery. If a parameter segment stops
  with `:step_size_too_small`, the tracker retries the same segment once
  from its original start in double-double precision when permitted. Only
  unresolved failures enter the failure log and failure count.
- **Symmetry, Graph & Reproducibility**: `symmetry = nothing`, `expand_orbits = true`,
  `graph = :auto` (`:auto | :K4 | :petal | :arc_grid`), `max_active_nodes`,
  `parameter_sampler = nothing`, `record_permutations = false`, `check_starts = true`,
  `seed = rand(Random.RandomDevice(), UInt64)`.
- For parameter vectors, `:auto` uses `:arc_grid` with two nodes and three
  paths per pair. One path per pair requires at least three nodes. Other
  graph types use a default limit of six nodes. Slices use `:K4`.
  The parameter graphs use the original parameter vectors.
  `:arc_grid` connects `max_active_nodes` parameter values with `edges_per_pair`
  paths per pair (1 through 5, default 3), replacing one node at a time at
  saturation. The first path is straight. Additional paths use bends of -2, +2,
  -5 and +5 in that order.
- Pass `checkpoints = DirectoryCheckpoints(path)` to resume a search. The
  default seed is then zero. Save at saturation and after approximately
  `checkpoint_interval = 120` seconds, once running batches have finished.
  Increase `checkpoint_revision` when changing custom samplers or code.
- Set `failure_log = "failures.tsv"` to append failed discovery segments and
  rejected endpoints to disk. Each row includes the segment start, parameters,
  tracker exit, and diagnostics in tracking coordinates. A restart can change
  this path. Work repeated since the last checkpoint can produce repeated rows.
- Set `distance`, `unique_points_atol` or `unique_points_rtol` to group
  solutions numerically in full coordinates. This can merge distinct roots.
  A custom distance is tested for the triangle inequality on a few points. Set
  `triangle_inequality = false` if it does not hold for all points.
- Set `same_class = (x, y, p) -> ...` or `same_class = (x, y) -> ...` to
  retain one representative per class. The Boolean relation must be preserved
  in both directions along every tracking path. HomotopyContinuation supplies read-only full
  coordinates, even after tearing, and the current node parameters. Do not
  retain these buffers. Use `expected_classes` for the target count.
  Certificates apply to the representatives. The caller supplies the class
  relation. See [`block_permutation_classes`](@ref) for permuted factors.
"""
struct MonodromyOptions{O<:Union{Nothing,TrackerOptions}}
    expected::Union{Nothing,Int}
    expected_orbits::Union{Nothing,Int}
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
    symmetry::Union{Nothing,SymmetryGroup}
    expand_orbits::Bool
    graph::Symbol
    max_active_nodes::Int
    edges_per_pair::Int
    parameter_sampler::Any
    record_permutations::Bool
    check_starts::Bool
    seed::UInt64
    checkpoints::Union{Nothing,CheckpointStore}
    checkpoint_interval::Float64
    checkpoint_revision::Int
    failure_log::Union{Nothing,String}
    comparison::Union{Nothing,_PointComparison,_ClassComparison}
    catch_interrupt::Bool
end

MonodromyOptions(; kwargs...) = _monodromy_options(nothing, :parameters; kwargs...)

function _monodromy_options(system, mode::Symbol;
    expected::Union{Nothing,Int} = nothing,
    target_solutions_count::Union{Nothing,Int} = nothing,
    expected_orbits::Union{Nothing,Int} = nothing,
    expected_classes::Union{Nothing,Int} = nothing,
    stopping::Symbol = :auto,
    conjugation::Union{Nothing,Bool} = nothing,
    max_loops_no_progress::Union{Nothing,Int} = nothing,
    min_solutions::Int = 1,
    timeout::Real = Inf,
    trace_test::Union{Bool,Symbol} = :auto,
    trace_test_tol::Real = 1e-6,
    trace_tol::Real = trace_test_tol,
    stop_callback = nothing,
    catch_interrupt::Bool = false,
    endgame = nothing,
    certify::Symbol = :auto,
    profile::Symbol = :fast,
    options::Union{Nothing,TrackerOptions} = nothing,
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
    triangle_inequality::Union{Nothing,Bool} = nothing,
    graph::Symbol = :auto,
    max_active_nodes::Union{Nothing,Int} = nothing,
    edges_per_pair::Int = 3,
    parameter_sampler = nothing,
    permutations::Bool = false,
    record_permutations::Bool = permutations,
    check_starts::Bool = true,
    checkpoints::Union{Nothing,_CheckpointDestination} = nothing,
    checkpoint_interval::Real = 120,
    checkpoint_revision::Int = 1,
    failure_log::Union{Nothing,AbstractString} = nothing,
    distance = nothing,
    unique_points_atol = nothing,
    unique_points_rtol = nothing,
    seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
    kwargs...,
)
    _no_more_keywords(:monodromy_solve, _monodromy_options, kwargs)
    trace_test isa Bool && (trace_test = trace_test ? :always : :never)
    endgame === nothing || endgame === false || throw(ArgumentError(
        "monodromy tracks regular fibers without an endgame. Use solve for singular targets."))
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
        max_active_nodes = graph === :arc_grid ? (edges_per_pair == 1 ? 3 : 2) : 6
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
    sym = _normalize_symmetry(symmetry)
    expected_orbits !== nothing && sym === nothing && same_class === nothing &&
        throw(ArgumentError("expected_orbits requires symmetry or same_class"))
    stopping, default_limit = _monodromy_stopping(5;
        stopping, graph, edges_per_pair, expected, expected_orbits)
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
    conjugation === true && !_arc_mesh(graph) && throw(ArgumentError(
        "conjugation requires graph = :arc_grid"))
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
        atol = Float64(something(unique_points_atol, 1e-14))
        rtol = Float64(something(unique_points_rtol, 1e-8))
        isfinite(atol) && isfinite(rtol) && min(atol, rtol) >= 0 ||
            throw(ArgumentError("invalid point tolerance"))
        isnothing(sym) || throw(ArgumentError("use either a custom distance or a symmetry group"))
        comparison = _PointComparison(something(distance, _point_distance), atol, rtol,
            triangle_inequality)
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
    MonodromyOptions(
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
        _checkpoint_store(checkpoints),
        Float64(checkpoint_interval),
        checkpoint_revision,
        isnothing(failure_log) ? nothing : abspath(failure_log),
        comparison,
        catch_interrupt,
    )
end

"""
    MonodromyStatistics

Telemetry collected during [`monodromy_solve`](@ref):
- `tracked_paths`: honest single-leg path segments tracked
- `completed_cycles`: total independent fundamental cycles saturated
- `stagnant_cycles`: consecutive cycles with zero new solutions
- `tracking_failures`: failed tracking segments and rejected discovery endpoints
- `discarded_uncertified`: rejected candidates after an unsuccessful certification
- `jump_collisions_repaired`: 2-to-1 bijection collisions repaired by strict retracking
- `duplicate_fast_hits`: endpoints resolved by the `O(n)` contraction-basin short-circuit
- `krawczyk_certifications`: Krawczyk certifications executed
- `arb_escalations`: Arb `:full` escalations triggered
- `estimated_solutions`: Schnabel estimate of the total solution count. A finite
  estimate is at least the number already found. It is `NaN` when the current
  sample has fewer than three recaptures. Use the certification result for a proved count.
- `trace_error`: affine trace test residual (`NaN` if not run)
- `seconds`: wall-time breakdown (`:seed`, `:track`, `:dedup`, `:lift`, `:total`)
- `solutions`: cumulative solution counts (orbit counts with symmetry) after each
  completed loop. Loops completed in the same round share a count. The search
  can reach its target before recording another round. The result then shows
  how many additional solutions or classes it returned.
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
    seconds::Dict{Symbol,Float64}
    solutions::Vector{Int}
end

function MonodromyStatistics()
    MonodromyStatistics(
        0, 0, 0, 0, 0, :none, 0, 0, 0, 0, NaN, NaN,
        Dict{Symbol,Float64}(
            :seed => 0.0, :track => 0.0, :dedup => 0.0, :lift => 0.0, :total => 0.0,
        ),
        Int[],
    )
end

# The counters of v2's progress display: new solutions in the current and in
# the last loop, and the number of loops at the end without a new solution.
_solutions_current_loop(s::MonodromyStatistics, n::Int) =
    isempty(s.solutions) ? n : n - s.solutions[end]
_solutions_last_loop(s::MonodromyStatistics) = length(s.solutions) > 1 ?
    s.solutions[end] - s.solutions[end-1] : 0
function _loops_no_change(s::MonodromyStatistics, n::Int)
    k = 0
    for i in length(s.solutions):-1:1
        s.solutions[i] == n || break
        k += 1
    end
    max(k - 1, 0)
end

function Base.getproperty(s::MonodromyStatistics, name::Symbol)
    name === :tracked_loops && return Ref(getfield(s, :completed_cycles))
    getfield(s, name)
end
Base.propertynames(::MonodromyStatistics, private::Bool = false) =
    (fieldnames(MonodromyStatistics)..., :tracked_loops)

"""
    MonodromyResult

Self-contained result of [`monodromy_solve`](@ref). Owns the original system `system`,
the discovered fiber `solutions` at `parameters`, the [`results`](@ref) for those
solutions, any already-proven `certification`,
orbit decomposition (`orbit_representatives`, `orbits`), recorded `permutations`,
and [`MonodromyStatistics`](@ref).

For a seeded solve, `:incomplete_return` means discovery completed at another
parameter value but the return to the requested parameters failed to preserve
all distinct solutions or their requested certificates. Inspect `solutions(R)`
and `certification(R)` for the available results. Without a return path,
`:incomplete_certification` indicates that the final certificates could
not prove one distinct root per solution in automatic or full mode.

Composes directly with `solve(R, q)`, `Solver(R)`, `certify(R)`, and `verify_completeness(R)`.
"""
struct MonodromyResult
    system::Any
    solutions::Vector{Vector{ComplexF64}}
    parameters::Any
    status::Symbol
    orbit_representatives::Vector{Vector{ComplexF64}}
    orbits::Vector{Vector{Int}}
    symmetry::Union{Nothing,SymmetryGroup}
    expand_orbits::Bool
    certification::Union{Nothing,CertificationResult}
    permutations::Vector{Vector{Int}}
    trace_error::Float64
    statistics::MonodromyStatistics
    workers::Int
    seed::UInt64
    tearing::Symbol
    results::Vector{PathResult}
end

function _monodromy_records(sols, ids = eachindex(sols), arrivals = nothing)
    map(eachindex(sols)) do i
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
function MonodromyResult(system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing)
    MonodromyResult(system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing, _monodromy_records(solutions))
end

function with_fields(R::MonodromyResult;
        system = R.system, solutions = R.solutions, parameters = R.parameters,
        status = R.status, orbit_representatives = R.orbit_representatives,
        orbits = R.orbits, symmetry = R.symmetry, expand_orbits = R.expand_orbits,
        certification = R.certification, permutations = R.permutations,
        trace_error = R.trace_error, statistics = R.statistics,
        workers = R.workers, seed = R.seed, tearing = R.tearing,
        results = solutions === R.solutions ? R.results : _monodromy_records(solutions))
    MonodromyResult(system, solutions, parameters, status, orbit_representatives, orbits,
        symmetry, expand_orbits, certification, permutations, trace_error, statistics,
        workers, seed, tearing, results)
end

_empty_monodromy_result(F_sys, params, status::Symbol, opts::MonodromyOptions,
        stats::MonodromyStatistics, eff_workers::Int; tearing::Symbol = opts.tearing) =
    MonodromyResult(F_sys, Vector{ComplexF64}[], params, status,
        Vector{ComplexF64}[], Vector{Int}[], opts.symmetry, opts.expand_orbits,
        nothing, Vector{Int}[], NaN, stats, eff_workers, opts.seed, tearing)

function Base.getproperty(R::MonodromyResult, name::Symbol)
    name === :duplicate_check && return getfield(R, :statistics).duplicate_check
    getfield(R, name)
end
Base.propertynames(::MonodromyResult, private::Bool = false) =
    (fieldnames(MonodromyResult)..., :duplicate_check)
solutions(R::MonodromyResult) = R.solutions
nsolutions(R::MonodromyResult) = length(R.solutions)
ModelKit.parameters(R::MonodromyResult) = R.parameters
is_complete(R::MonodromyResult) = R.status === :complete
"""
    orbits(M::MonodromyResult)

The orbits of the solutions under the group action, as vectors of indices of `solutions(M)`.
"""
orbits(R::MonodromyResult) = R.orbits
"""
    norbits(M::MonodromyResult)

The number of orbits of solutions under the group action.
"""
norbits(R::MonodromyResult) = length(R.orbit_representatives)
"""Return the number of solution classes represented in a monodromy result."""
nclasses(R::MonodromyResult) = norbits(R)
"""
    orbit_representatives(M::MonodromyResult)

One solution for each orbit of the group action.
"""
orbit_representatives(R::MonodromyResult) = R.orbit_representatives
certification(R::MonodromyResult) = R.certification
"""
    trace_error(M::MonodromyResult)

The error of the trace test, or `NaN` if there was no trace test. A value close to zero indicates
that all solutions were found.
"""
trace_error(R::MonodromyResult) = R.trace_error

"""
    permutations(M::MonodromyResult; reduced = true)

The permutations of the solutions along the monodromy loops, as a matrix with one column per loop.
The loop `j` moves solution `i` to solution `permutations(M)[i, j]`. With `reduced = true` every
permutation occurs only once. Compute `M` with the option `permutations = true`.

```julia
@var x[1:2] a b c
c1 = (x[1] - 2)^2 + x[2]^2 - 1
c2 = (x[1] + 2)^2 + x[2]^2 - 1
F = [c1 * c2; a * x[1] + b * x[2] - c]
M = monodromy_solve(F, [[1, 0]], [1, 1, 1]; parameters = [a, b, c], permutations = true)
permutations(M)
```

The start solution lies on the circle `c1 = 0`. The loops permute its two intersection points with
the line and never reach the other circle.
"""
function permutations(R::MonodromyResult; reduced::Bool = true)
    ps = reduced ? unique(R.permutations) : R.permutations
    isempty(ps) ? zeros(Int, norbits(R), 0) : stack(ps)
end

# With symmetry or `duplicate_check = :class` v2 counted classes of solutions.
_counts_classes(R::MonodromyResult) = R.duplicate_check === :class || R.symmetry !== nothing

function Base.show(io::IO, R::MonodromyResult)
    if _counts_classes(R)
        print(io, "MonodromyResult(", nclasses(R), nclasses(R) == 1 ? " class" : " classes", " of solutions)")
    else
        print(io, "MonodromyResult(", nsolutions(R), " ", _plural("solution", nsolutions(R)), ")")
    end
end

Base.show(io::IO, ::MIME"text/plain", R::MonodromyResult) =
    _print_block(io -> _show_monodromy_result(io, R), io)

function _show_monodromy_result(io::IO, R::MonodromyResult)
    _print_header(io, "MonodromyResult")
    println(io, "• return_code → :", R.status)
    st = R.statistics
    if _counts_classes(R)
        println(io, "• ", nclasses(R), nclasses(R) == 1 ? " class" : " classes", " of solutions (modulo group action)")
    else
        println(io, "• ", nsolutions(R), " ", _plural("solution", nsolutions(R)))
    end
    println(io, "• ", st.completed_cycles, " tracked ", _plural("loop", st.completed_cycles))
    if !isempty(st.solutions)
        # The history counts orbits, even when the result expands each orbit.
        extra = norbits(R) - last(st.solutions)
        if extra > 0
            unit = _counts_classes(R) ? (extra == 1 ? "class" : "classes") : _plural("solution", extra)
            println(io, "• ", extra, " additional ", unit, " since the last recorded loop")
        end
    end
    println(io, "• random_seed → ", sprint(show, R.seed))
    isnan(R.trace_error) || println(io, "• trace → ", round(R.trace_error; sigdigits = 5))
    # Information that v2 did not have.
    if _counts_classes(R) && nsolutions(R) != nclasses(R)
        println(io, "• ", nsolutions(R), " solutions in total")
    end
    C = R.certification
    C === nothing || println(io, "• ", ncertified(C), " certified ",
        _plural("solution", ncertified(C)), " (", ndistinct_certified(C), " distinct)")
    isnan(st.estimated_solutions) ||
        println(io, "• estimated number of solutions → ", round(st.estimated_solutions; digits = 1))
    st.tracking_failures > 0 && _println_warning(io,
        "• $(st.tracking_failures) failed path $(_plural("leg", st.tracking_failures))")
end

function Base.show(io::IO, S::MonodromyStatistics)
    print(io, "MonodromyStatistics(", S.completed_cycles, " tracked loops)")
end
Base.show(io::IO, ::MIME"text/plain", S::MonodromyStatistics) = _print_block(io) do io
    println(io, "MonodromyStatistics")
    _print_fieldname(io, :tracked_loops, S.completed_cycles)
    _print_fieldname(io, :tracking_failures, S.tracking_failures)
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
    # Information that v2 did not have.
    _print_fieldname(io, :tracked_paths, S.tracked_paths)
    _print_fieldname(io, :loops_without_new_solutions, S.stagnant_cycles)
    isnan(S.estimated_solutions) || _print_fieldname(io, :estimated_solutions, S.estimated_solutions)
end

export is_heuristic_stop, ndiscarded_uncertified, ncertified_distinct

seed(R::MonodromyResult) = R.seed
is_success(R::MonodromyResult) = is_complete(R)
"""
    is_heuristic_stop(M::MonodromyResult)

Returns `true` if the search stopped because it found no new solutions for some time.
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
    results(M::MonodromyResult)

Return one [`PathResult`](@ref) for each accepted solution in the order of
`solutions(M)`. A record holds the last segment that first reached the solution.
With variable elimination, the saved start and attempt use the reduced coordinates.
The solution itself uses the original coordinates and can include refinement.
If the solver tracked back to the requested parameters, the records come from
that return solve, with its path numbers and attempts.

Seeds, symmetry images and other points without a recorded incoming path have
empty `attempts`, zero steps and `NaN` accuracy. A seed keeps its initial coordinates
after validation in `start_solution(r)`. A symmetry or conjugate image without
a tracked path has `start_solution(r) === nothing`.
The records exclude duplicates and failed paths. Iterating over `M` gives coordinates.
"""
results(R::MonodromyResult) = R.results
"""
    ndiscarded_uncertified(M::MonodromyResult)

The number of solutions that were discarded because they could not be certified.
"""
ndiscarded_uncertified(R::MonodromyResult) = R.statistics.discarded_uncertified
function ncertified_distinct(R::MonodromyResult)
    C = certification(R)
    isnothing(C) ? 0 : ndistinct_certified(C)
end

export SymmetricGroup, GroupActions

"""
    SymmetricGroup(n)

The symmetric group on `n` elements. Iterate it to get all permutations of `1:n` as vectors.

```julia
relabeling(v) = map(p -> v[p], SymmetricGroup(3))
```
"""
struct SymmetricGroup
    n::Int
    function SymmetricGroup(n::Integer)
        n >= 0 || throw(ArgumentError("negative permutation size"))
        new(n)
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
    perm, k + 1
end

export independent_normal, weighted_normal

"""Draw independent standard complex normal parameters or a random subspace of the same dimension."""
independent_normal(p) = independent_normal(Random.default_rng(), p)
independent_normal(rng::Random.AbstractRNG, p::AbstractVector) = randn(rng, ComplexF64, length(p))
independent_normal(rng::Random.AbstractRNG, L::LinearSubspace) =
    rand_subspace(ambient_dim(L); dim = dim(L), rng)

"""Draw complex normal parameters scaled by the absolute values of the original entries."""
weighted_normal(p) = weighted_normal(Random.default_rng(), p)
weighted_normal(rng::Random.AbstractRNG, p::AbstractVector) = independent_normal(rng, p) .* abs.(p)
function weighted_normal(rng::Random.AbstractRNG, L::LinearSubspace)
    A, b = extrinsic(L)
    LinearSubspace(randn(rng, ComplexF64, size(A)) .* abs.(A), weighted_normal(rng, b))
end
