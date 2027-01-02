export solve, Result, PathResult, SingularCluster, DetourOptions,
    solutions, is_complete, nregular, nsingular, nat_infinity, nfailed, nunconfirmed,
    nexcess_solutions

"""
    PathResult

A `PathResult` is the result of tracking of a path with [`track`](@ref) using an [`AbstractPathTracker`](@ref) (
e.g. [`EndgameTracker`](@ref)).

## Fields

General solution information:
* `status`: This is `:success`, `:singular`, `:at_infinity`, `:interrupted` or the reason for the failure.
* `kind`: This is `:regular`, `:singular`, `:at_infinity` or `:failed` (`:none` if no endgame was used).
* `return_code`: The same as `status`, but it is `:success` for both singular and non-singular solutions.
* `x` (or `solution`): The solution vector. If the path failed, this is the last point on the path.
* `residual`: The infinity norm of the target system at the solution (`NaN` if unknown).
* `cond`: This is the condition number of the Jacobian at the
  solution (`NaN` if unknown). A high condition number indicates a singular solution or a
  solution on a positive dimensional component.
* `winding`: The computed winding number (0 if unknown). This is a lower bound
  on the multiplicity of the solution.
* `multiplicity`: The number of paths that end at the same singular solution. It is 1 for a non-singular solution, and 0 if the path
  was not successful.
* `start`: The number of the path.
* `start_solution`: The start solution of the path (`nothing` if unknown).

Performance information:
* `attempts`: A path can be tracked several times. This contains the `TrackerResult`s of all attempts.
* `stage`: The attempt that gave the solution (0 for the first one).
* `reverse`: Whether the path returned to the start solution, when it was tracked back. This is `:ok`, `:mismatch`, `:failed`, or `:none` if this was
  not checked. If it is `:mismatch`, the path has returned to a different point.
* `endgame`: The [`EndgameResult`](@ref) (`nothing` if no endgame was used).

Additional path and solution informations:
* `valuation`: An approximation of the valuation of the
  Puiseux series expansion of ``x(t)``.
* `cluster`: The index of the [`SingularCluster`](@ref) in the [`Result`](@ref) (0 if the solution is not singular).
"""
mutable struct PathResult
    start::Int
    status::Symbol
    x::Vector{ComplexF64}
    stage::Int
    attempts::Vector{TrackerResult}
    reverse::Symbol
    kind::Symbol
    winding::Int
    cluster::Int
    endgame::Union{Nothing, EndgameResult}
    x_ext::ExtPoint
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
    residual::Float64
    multiplicity::Int
    cond::Float64
    start_solution::Union{Nothing, Vector{ComplexF64}}
    valuation::Union{Nothing, Vector{Float64}}
    boundary::Float64
end
PathResult(
    start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
    projective_groups, residual, multiplicity, cond
) =
    PathResult(
    start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
    projective_groups, residual, multiplicity, cond, nothing, nothing, NaN
)
PathResult(
    start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
    projective_groups
) =
    PathResult(
    start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
    projective_groups, NaN, 0, NaN
)
PathResult(start, status, x, stage, attempts, reverse) =
    PathResult(start, status, x, stage, attempts, reverse, :none, 0, 0, nothing, nothing, nothing)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, nothing, nothing)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext, nothing)

"""
    SingularCluster

A group of paths which end at the same singular solution.

## Fields

* `members`: The indices of the paths.
* `point`: The solution. This is the mean of the endpoints of the paths.
* `multiplicity`: The number of paths.
* `windings`: The winding numbers of the paths.
* `consistent`: Whether the winding numbers are consistent. This means that for every ``m`` the number of paths with winding number ``m`` is divisible by ``m``. If this is not
  the case, a path is missing or a winding number is wrong.
* `dim`: The dimension of the solution set at the solution (`nothing` if unknown).
* `isolated`: Whether the solution is isolated (`nothing` if unknown).
"""
struct SingularCluster
    members::Vector{Int}
    point::Vector{ComplexF64}
    multiplicity::Int
    windings::Vector{Int}
    consistent::Bool
    dim::Union{Nothing, Int}
    isolated::Union{Nothing, Bool}
end
function SingularCluster(
        members, point, multiplicity, windings, consistent;
        dim::Union{Nothing, Int} = nothing
    )
    iso = dim === nothing ? nothing : (dim == 0)
    return SingularCluster(members, point, multiplicity, windings, consistent, dim, iso)
end
function SingularCluster(
        members, point, multiplicity, windings, consistent,
        isolated::Union{Nothing, Bool}
    )
    d = isolated === true ? 0 : isolated === false ? 1 : nothing
    return SingularCluster(members, point, multiplicity, windings, consistent, d, isolated)
end
"""
    is_success(r::PathResult)

Checks whether the path is successful. This is the case for both singular and non-singular solutions. Use [`is_nonsingular`](@ref)
to check whether the solution is non-singular.
"""
is_success(r::PathResult) = is_finite(r)

# The multiplicity of a record is the size of its singular cluster.
function _set_multiplicities!(records::Vector{PathResult}, clusters::Vector{SingularCluster})
    for r in records
        r.multiplicity = if r.kind === :singular
            0 < r.cluster <= length(clusters) ? clusters[r.cluster].multiplicity : 1
        else
            Int(r.status === :success)
        end
    end
    return records
end

struct _ResidualWorker{L}
    F::ModelKit.InterpretedSystem
    u::Vector{ComplexF64}
    U::Matrix{ComplexF64}
    lu_ws::L
    c_v::Vector{ComplexF64}
    c_ξ::Vector{ComplexF64}
    c_x::Vector{ComplexF64}
end

const _RESIDUAL_CHUNK = 64

function _make_residual_worker(F::ModelKit.InterpretedSystem, m::Int, n::Int, is_sq::Bool)
    return _ResidualWorker(
        F,
        Vector{ComplexF64}(undef, m),
        Matrix{ComplexF64}(undef, m, n),
        is_sq ? solver_lu(F, n) : nothing,
        is_sq ? Vector{ComplexF64}(undef, n) : ComplexF64[],
        is_sq ? Vector{ComplexF64}(undef, n) : ComplexF64[],
        is_sq ? Vector{ComplexF64}(undef, n) : ComplexF64[],
    )
end

@inline function _needs_residual(r::PathResult, n::Int, reuse_filled::Bool)
    (r.status === :success || r.kind === :singular) || return false
    length(r.x) == n && all(isfinite, r.x) || return false
    reuse_filled && !isnan(r.residual) && !isnan(r.cond) && return false
    return true
end

@inline function _fill_one_residual!(
        wk::_ResidualWorker, r::PathResult, n::Int, @nospecialize(q),
        reuse_filled::Bool = false
    )
    _needs_residual(r, n, reuse_filled) || return nothing
    try
        ModelKit.evaluate_and_jacobian!(wk.u, wk.U, wk.F, r.x, q)
        r.residual = maximum(abs, wk.u; init = 0.0)
        if all(isfinite, wk.U)
            if wk.lu_ws !== nothing
                factorize!(wk.lu_ws, wk.U)
                r.cond = max(1.0, condest_1norm!(wk.lu_ws, wk.U, wk.c_v, wk.c_ξ, wk.c_x))
            else
                r.cond = max(1.0, LinearAlgebra.cond(wk.U, 2))
            end
        else
            r.cond = NaN
        end
    catch err
        err isa InterruptException && rethrow()
    end
    return nothing
end

function _make_residual_workers(F::ModelKit.InterpretedSystem, m::Int, n::Int, nw::Int, ::Val{true})
    return _ResidualWorker{SolverLU}[
        let Fw = w == 1 ? F : worker_system(F)
            _ResidualWorker{SolverLU}(
                Fw,
                Vector{ComplexF64}(undef, m),
                Matrix{ComplexF64}(undef, m, n),
                solver_lu(Fw, n),
                Vector{ComplexF64}(undef, n),
                Vector{ComplexF64}(undef, n),
                Vector{ComplexF64}(undef, n),
            )
        end for w in 1:nw
    ]
end

function _make_residual_workers(F::ModelKit.InterpretedSystem, m::Int, n::Int, nw::Int, ::Val{false})
    return _ResidualWorker{Nothing}[
        _ResidualWorker{Nothing}(
            w == 1 ? F : worker_system(F),
            Vector{ComplexF64}(undef, m),
            Matrix{ComplexF64}(undef, m, n),
            nothing,
            ComplexF64[],
            ComplexF64[],
            ComplexF64[],
        ) for w in 1:nw
    ]
end

@noinline function _fill_residuals_parallel!(
        records::AbstractVector{PathResult},
        work::Vector{_ResidualWorker{L}},
        n::Int,
        @nospecialize(q),
        reuse_filled::Bool = false
    ) where {L}
    N = length(records)
    nchunks = cld(N, _RESIDUAL_CHUNK)
    each_chunk(work, nchunks) do wk, ch
        lo = (ch - 1) * _RESIDUAL_CHUNK + 1
        hi = min(N, ch * _RESIDUAL_CHUNK)
        @inbounds for i in lo:hi
            _fill_one_residual!(wk, records[i], n, q, reuse_filled)
        end
    end
    return records
end

# Evaluate the target equations and their Jacobian once at every finite endpoint. Records of
# another dimension (for example before a lift) keep their residual.
function _fill_residuals!(
        records::AbstractVector{PathResult}, @nospecialize(F), @nospecialize(q),
        workers::Int = 1; reuse_filled::Bool = false
    )
    F isa ModelKit.InterpretedSystem || return records
    m, n = size(F)
    is_sq = m == n
    if reuse_filled
        any_todo = false
        for r in records
            if _needs_residual(r, n, true)
                any_todo = true
                break
            end
        end
        any_todo || return records
    end
    N = length(records)
    nw = min(max(1, workers), Threads.nthreads(:default), cld(N, _RESIDUAL_CHUNK))
    if nw <= 1 || N < _RESIDUAL_CHUNK || Base.has_offset_axes(records)
        wk = _make_residual_worker(F, m, n, is_sq)
        for r in records
            _fill_one_residual!(wk, r, n, q, reuse_filled)
        end
        return records
    end
    if is_sq
        _fill_residuals_parallel!(records, _make_residual_workers(F, m, n, nw, Val(true)), n, q, reuse_filled)
    else
        _fill_residuals_parallel!(records, _make_residual_workers(F, m, n, nw, Val(false)), n, q, reuse_filled)
    end
    return records
end

"""
    Result

The result of [`solve`](@ref). This is a wrapper around the results of each single path
([`PathResult`](@ref)) and it contains some additional information like a random seed to
replicate the result.

## Fields

* `records`: The [`PathResult`](@ref)s in the order of the start solutions.
* `expected`: The expected number of solutions (`nothing` if unknown).
* `conflicts`: Groups of paths which have the same endpoint.
* `unsure`: The paths for which it could not be decided whether they converged or whether they have the same endpoint as another path.
* `certification`: The [`CertificationResult`](@ref) for the solutions (`nothing` if they were not certified).
* `clusters`: The [`SingularCluster`](@ref)s. These are groups of paths which end at the same singular solution.
* `endgame`: The options of the endgame.
* `start_system`: The start system that was used (`:none` if unknown).
* `seed_from_solver`: Whether the seed was used for constructing a [`Solver`](@ref) instead of for the call of `solve`.
* `normalized`: How the path in parameter space was normalized (`:none`, `:two_stage` or `:geometric`).
* `retracked`: The number of paths that were tracked again in every stage.
* `seconds`: The computation time for the stages `:first`, `:retrack`, `:verify` and `:certify`. For `normalized = :two_stage` there is
  also the time `:normalize` for the first stage.
"""
struct Result
    records::Vector{PathResult}
    conflicts::Vector{Vector{Int}}
    unsure::Vector{Int}
    expected::Union{Nothing, Int}
    retracked::Vector{Int}
    seconds::Dict{Symbol, Float64}
    certification::Union{Nothing, CertificationResult}
    endgame::Union{Nothing, EndgameOptions}
    clusters::Vector{SingularCluster}
    normalized::Symbol
    targets::Symbol
    stopped::Bool
    seed::Union{Nothing, Integer}
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
    start_system::Symbol
    seed_from_solver::Bool
    Base.@nospecializeinfer function Result(
            records::Vector{PathResult}, conflicts::Vector{Vector{Int}},
            unsure::Vector{Int}, @nospecialize(expected), retracked::Vector{Int},
            seconds::Dict{Symbol, Float64}, @nospecialize(certification),
            @nospecialize(endgame), clusters::Vector{SingularCluster},
            normalized::Symbol, targets::Symbol, stopped::Bool, @nospecialize(seed),
            projective_groups::Union{Nothing, Vector{Vector{Int}}} = nothing,
            start_system::Symbol = :none, seed_from_solver::Bool = false
        )
        _set_multiplicities!(records, clusters)
        new(
            records, conflicts, unsure, expected, retracked, seconds, certification,
            endgame, clusters, normalized, targets, stopped, seed, projective_groups,
            start_system, seed_from_solver
        )
    end
end
Base.@nospecializeinfer Result(
    records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
    @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol, Float64},
    @nospecialize(certification), @nospecialize(endgame),
    clusters::Vector{SingularCluster}, normalized::Symbol, targets::Symbol,
    stopped::Bool
) =
    Result(
    records, conflicts, unsure, expected, retracked, seconds, certification,
    endgame, clusters, normalized, targets, stopped, nothing, nothing
)
Base.@nospecializeinfer function with_fields(
        R::Result;
        @nospecialize(records = R.records), @nospecialize(conflicts = R.conflicts),
        @nospecialize(unsure = R.unsure), @nospecialize(expected = R.expected),
        @nospecialize(retracked = R.retracked), @nospecialize(seconds = R.seconds),
        @nospecialize(certification = R.certification), @nospecialize(endgame = R.endgame),
        @nospecialize(clusters = R.clusters), normalized::Symbol = R.normalized,
        targets::Symbol = R.targets, stopped::Bool = R.stopped,
        @nospecialize(seed = R.seed), @nospecialize(projective_groups = R.projective_groups),
        start_system::Symbol = R.start_system, seed_from_solver::Bool = R.seed_from_solver
    )::Result
    return Result(
        records, conflicts, unsure, expected, retracked, seconds,
        certification, endgame, clusters, normalized, targets, stopped, seed, projective_groups,
        start_system, seed_from_solver
    )
end
_with_seed(R::Result, @nospecialize(seed))::Result = with_fields(R; seed, seed_from_solver = false)
function _with_projective_groups(R::Result, groups::Union{Nothing, Vector{Vector{Int}}})::Result
    isnothing(groups) && return R
    for r in R.records
        r.projective_groups = groups
    end
    return with_fields(R; projective_groups = groups)
end
Base.keys(R::Result) = keys(R.records)
Base.pairs(R::Result) = pairs(R.records)
Result(
    records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
    @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol, Float64},
    @nospecialize(certification), @nospecialize(endgame),
    clusters::Vector{SingularCluster}, normalized::Symbol, targets::Symbol
) =
    Result(
    records, conflicts, unsure, expected, retracked, seconds, certification,
    endgame, clusters, normalized, targets, false, nothing
)
Result(
    records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
    @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol, Float64},
    @nospecialize(certification), @nospecialize(endgame),
    clusters::Vector{SingularCluster}, normalized::Symbol
) =
    Result(
    records, conflicts, unsure, expected, retracked, seconds, certification,
    endgame, clusters, normalized, :all, false, nothing
)

"""
    nregular(result)

The number of paths which end at a non-singular solution. The same as [`nnonsingular`](@ref).
"""
nregular(R::Result) = nnonsingular(R)
"""
    nsingular(
        result;
        counting_multiplicities = false,
        kwargs...,
    )

The number of singular solutions.
If `counting_multiplicities = true` the number of singular solutions times their
multiplicities is returned.
"""
function nsingular(R::Result; counting_multiplicities::Bool = false, kwargs...)
    counting_multiplicities && isempty(kwargs) && return count(is_singular, R.records)
    return nresults(R; only_singular = true, multiple_results = counting_multiplicities, kwargs...)
end
"""
    nat_infinity(result)

The number of paths going to infinity.
"""
nat_infinity(R::Result) = count(r -> r.kind === :at_infinity, R.records)
"""
    nexcess_solutions(result)

The number of excess solutions. For an overdetermined system, these are solutions of the square system used for the computation which
are not solutions of the original system. See also [`excess_solution_check`](@ref).
"""
nexcess_solutions(R::Result) = count(r -> r.status === :excess_solution, R.records)
"""
    nfailed(result)

The number of failed paths.
"""
nfailed(R::Result) = count(is_failed, R.records)

"""
    nunconfirmed(R::Result)

The number of paths which do not end at a non-singular solution and for which the result of the endgame could not be confirmed. These paths can still lead to a finite
non-singular solution.
"""
nunconfirmed(R::Result) = count(
    r -> r.kind !== :regular && r.endgame !== nothing &&
        r.endgame.confirmation in (:max_steps, :unconfirmed_infinity), R.records
)

"""
    solutions(result; only_nonsingular = true, conditions...)

Returns all solutions for which the given conditions apply, see [`results`](@ref) for the
possible conditions.

Endpoints for which it is uncertain whether the path converged are not returned. They can be accessed with `path_results(R)[R.unsure]`.
"""
function solutions(R::Result; only_singular = false, only_nonsingular = !only_singular, kwargs...)
    return results(solution, R; only_singular, only_nonsingular, kwargs...)
end

"""
    is_complete(R::Result)

Checks whether the computation is complete. This means that
* the computation was not stopped early and all start solutions were valid,
* no path failed (this is not required for `targets = :regular`),
* there are no uncertain endpoints, and no two paths have the same non-singular endpoint,
* the winding numbers of the isolated singular solutions are consistent, see [`SingularCluster`](@ref) (this is not required for `targets = :regular`),
* the number of non-singular solutions is equal to `expected`, if this number is given.

If no endgame was used, then `expected` must be given, and failed paths are only noticed through the number of solutions.

Note that this is not a proof that all solutions were found. See also [`nunconfirmed`](@ref) and [`certification`](@ref).
"""
function is_complete(R::Result)
    (R.stopped || any(is_invalid_startvalue, R.records)) && return false
    ok = isempty(R.conflicts) && isempty(R.unsure)
    R.endgame === nothing && return ok && R.expected !== nothing && length(solutions(R)) == R.expected
    if R.targets === :regular
        return ok && (R.expected === nothing || length(solutions(R)) == R.expected)
    elseif R.targets === :isolated
        return ok && nfailed(R) == 0 &&
            all(c -> (c.dim !== nothing && c.dim ≥ 1) || c.consistent, R.clusters) &&
            (R.expected === nothing || length(solutions(R)) == R.expected)
    end
    return ok && nfailed(R) == 0 &&
        all(c -> (c.dim !== nothing && c.dim ≥ 1) || c.consistent, R.clusters) &&
        (R.expected === nothing || length(solutions(R)) == R.expected)
end

# The accuracy of the final endpoint: from the endgame if it ran, else from
# the last tracking attempt.
function _record_accuracy(r::PathResult)
    E = r.endgame
    from_track = isempty(r.attempts) ? NaN : last(r.attempts).accuracy
    # The endgame reports zero for an endpoint that it takes over from the tracker.
    E !== nothing && isfinite(E.accuracy) && !(iszero(E.accuracy) && isfinite(from_track)) &&
        return E.accuracy
    return from_track
end
_record_cond(r::PathResult) = !isnan(r.cond) || isnothing(r.endgame) ? r.cond : r.endgame.cond
_extended_precision(r::PathResult) =
    r.x_ext !== nothing || any(a -> a.x_ext !== nothing, r.attempts)

function Base.show(io::IO, r::PathResult)
    title = r.start > 0 ? "PathResult(path $(r.start), :$(r.status)" : "PathResult(:$(r.status)"
    return if is_finite(r) && textwidth(title) + 6 <= displaysize(io)[2]
        print(io, Printing.point_preview(io, r.x; prefix = title * ", ", suffix = ")", digits = 4))
    else
        print(io, title, ")")
    end
end

Base.show(io::IO, ::MIME"text/plain", r::PathResult) = Printing.block(io -> _show_record(io, r), io)

function _show_record(io::IO, r::PathResult)
    println(io, "PathResult:")
    r.start > 0 && Printing.fieldname(io, :path_number, r.start)
    println(io, " • return_code → :", r.return_code)
    isnan(r.residual) || Printing.fieldname(io, :residual, r.residual)
    acc = _record_accuracy(r)
    isnan(acc) || Printing.fieldname(io, "estimated accuracy", acc)
    Printing.steps(io, r.accepted_steps, r.rejected_steps)
    E = r.endgame
    κ = _record_cond(r)
    isnan(κ) || Printing.fieldname(io, :condition_jacobian, κ)
    if r.kind === :singular
        Printing.fieldname(io, :singular, true)
        r.multiplicity > 0 && Printing.fieldname(io, :multiplicity, r.multiplicity)
        Printing.fieldname(io, :winding_number, r.winding)
    end
    _print_tracking_precision(io, r)
    # Further information.
    r.reverse in (:mismatch, :failed) && Printing.warnln(io, " • reverse_check → :$(r.reverse)")
    length(r.attempts) > 1 && Printing.fieldname(io, :attempts, length(r.attempts))
    if E !== nothing && r.kind === :singular && E.confirmation !== :none
        println(io, " • endgame → :", E.confirmation)
    end
    Printing.print_coordinates(io, is_finite(r) ? "solution" : "last point", r.x, "solution(r)")
    isnothing(r.start_solution) || println(
        io, Printing.point_preview(
            io, r.start_solution;
            prefix = " • start_solution(r) → "
        )
    )
    return isnothing(r.valuation) || println(
        io, Printing.point_preview(
            io, r.valuation;
            prefix = " • valuation(r) → "
        )
    )
end

# Distinct solutions: one per conflict group and one per singular cluster.
function _result_counts(R::Result)
    nonsingular = nresults(R; only_nonsingular = true)
    # Without clusters it is not known which paths end at the same singular point.
    grouped = !isempty(R.clusters) || R.targets !== :regular
    singular = grouped ? nresults(R; only_singular = true) : 0
    return (;
        nonsingular, singular,
        real_nonsingular = nresults(R; only_nonsingular = true, only_real = true),
        real_singular = nresults(R; only_singular = true, only_real = true),
    )
end

_solutions_header(n) = "Result with $n $(Printing.plural("solution", n))"

function Base.show(io::IO, R::Result)
    c = _result_counts(R)
    print(io, _solutions_header(c.nonsingular + c.singular))
    return isempty(R.unsure) || print(io, " (", Printing.count_string(length(R.unsure), "unsure endpoint"), ")")
end

Base.show(io::IO, ::MIME"text/plain", R::Result) = Printing.block(io -> _show_result(io, R), io)

function _show_solve_settings(io, R)
    if R.seed !== nothing
        label = R.seed_from_solver ? "construction_seed" : "random_seed"
        println(io, "• ", label, ": ", sprint(show, R.seed))
    end
    return R.start_system === :none || println(io, "• start_system: :", R.start_system)
end

function _show_result(io::IO, R::Result)
    c = _result_counts(R)
    Printing.header(io, _solutions_header(c.nonsingular + c.singular))
    n = length(R.records)
    println(io, "• $n $(Printing.plural("path", n)) tracked")
    println(
        io, "• $(c.nonsingular) non-singular $(Printing.plural("solution", c.nonsingular)) ",
        "($(c.real_nonsingular) real)"
    )
    c.singular > 0 && println(
        io, "• $(c.singular) singular $(Printing.plural("solution", c.singular)) ",
        "($(c.real_singular) real)"
    )
    nsing = c.singular == 0 ? nsingular(R; counting_multiplicities = true) : 0
    nsing > 0 && println(io, "• $nsing $(Printing.plural("path", nsing)) to singular solutions (not examined)")
    nex = nexcess_solutions(R)
    nex > 0 && println(io, "• $nex excess $(Printing.plural("solution", nex))")
    _show_solve_settings(io, R)
    # Print further information only when it is relevant.
    C = R.certification
    C === nothing || isempty(certificates(C)) || println(
        io, "• $(ncertified(C)) $(Printing.plural("solution", ncertified(C))) ",
        "certified ($(ndistinct_certified(C)) distinct)"
    )
    if R.expected !== nothing && c.nonsingular != R.expected
        Printing.warnln(io, "• expected $(R.expected) $(Printing.plural("solution", R.expected))")
    end
    isnothing(R.projective_groups) || println(
        io, "• homogeneous equations: the solutions are points in ",
        "projective space. For affine solutions use `projective = false`"
    )
    nfail = nfailed(R)
    nfail > 0 && Printing.warnln(io, "• $nfail $(Printing.plural("path", nfail)) failed")
    ninf = nat_infinity(R)
    ninf > 0 && println(io, "• $ninf $(Printing.plural("solution", ninf)) at infinity")
    nconf, nunsure = length(R.conflicts), length(R.unsure)
    if nconf + nunsure > 0
        parts = String[]
        nconf > 0 && push!(parts, "$nconf $(Printing.plural("conflict", nconf))")
        nunsure > 0 && push!(parts, "$nunsure unsure $(Printing.plural("endpoint", nunsure))")
        Printing.warnln(io, "• " * join(parts, ", ") * " (see path_results)")
    end
    R.stopped && Printing.warnln(io, "• stopped early (incomplete)")
    return if c.singular > 0
        println(io, "• multiplicity table of singular solutions:")
        _singular_multiplicities_table(io, R)
    end
end

# One row per multiplicity: the number of distinct singular solutions with
# that many paths, and how many of them are real.
function _singular_multiplicities_table(io::IO, R::Result)
    total = Dict{Int, Int}()
    nreal = Dict{Int, Int}()
    for r in _selected_paths(R; only_singular = true)
        m = r.cluster > 0 ? R.clusters[r.cluster].multiplicity : 1
        total[m] = get(total, m, 0) + 1
        is_real(r) && (nreal[m] = get(nreal, m, 0) + 1)
    end
    rows = [
        [m, total[m], get(nreal, m, 0), total[m] - get(nreal, m, 0)]
            for m in sort!(collect(keys(total)))
    ]
    return Printing.box_table(io, ["mult.", "total", "# real", "# non-real"], rows)
end

# Clusters (size > 1) of the points xs[idx] that lie within relative distance rtol of each
# other (transitively): sort by a random real projection, compare inside the window the
# projection allows, union-find. O(N log N) for well separated points.
function clusters(xs, idx::Vector{Int}; rtol = 1.0e-6, σ::Union{Nothing, AbstractVector{<:Real}} = nothing)
    (isempty(idx) || !(rtol > 0)) && return Vector{Int}[]
    fin_idx = Int[i for i in idx if all(isfinite, xs[i])]
    length(fin_idx) <= 1 && return Vector{Int}[]
    n = length(xs[fin_idx[1]])
    v = [cis(2π * k / (n + 1) + 0.5) * (1 + k / n) for k in 1:n] # fixed generic direction
    inv_σ = σ === nothing ? nothing : Float64[(s > 0 && isfinite(s) ? inv(Float64(s)) : 1.0) for s in σ]
    pr = Vector{Float64}(undef, length(fin_idx))
    @inbounds for (pos, i) in enumerate(fin_idx)
        acc = 0.0
        if inv_σ === nothing
            for k in 1:n
                acc += real(v[k] * xs[i][k])
            end
        else
            for k in 1:n
                acc += real(v[k] * (xs[i][k] * inv_σ[k]))
            end
        end
        pr[pos] = acc
    end
    # Exclude any points whose projection overflowed to Inf/NaN from sorted sweeping.
    if !all(isfinite, pr)
        keep = findall(isfinite, pr)
        fin_idx = fin_idx[keep]
        pr = pr[keep]
        length(fin_idx) <= 1 && return Vector{Int}[]
    end
    o = sortperm(pr)
    s = sum(abs, v)
    rf = Float64(rtol)
    # Sound window for `sigma_reldist(x, y) < rtol || sigma_reldist(y, x) < rtol`:
    # if ‖x - y‖_σ < rtol * max(1, ‖y‖_σ) with rtol < 1, then
    # max(1, ‖y‖_σ) ≤ max(1, ‖x‖_σ) / (1 - rtol), so ‖x - y‖_σ < (rtol / (1 - rtol)) * max(1, ‖x‖_σ).
    # Add floating-point rounding margin for the projection sum; for rtol >= 1 compare all pairs.
    scale_r = rf < 1.0 ? rf / (1.0 - rf) : Inf
    round_c = (16 * n + 16) * eps() * s
    parent = collect(eachindex(fin_idx))
    find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
    for a in eachindex(o)
        i = o[a]
        w = if isfinite(scale_r)
            xi = xs[fin_idx[i]]
            mx = inv_σ === nothing ? maximum(abs, xi; init = 0.0) :
                maximum(k -> abs(xi[k]) * inv_σ[k], 1:n; init = 0.0)
            nextfloat((scale_r * s + round_c * (1.0 + scale_r)) * max(1.0, mx))
        else
            Inf
        end
        for b in (a + 1):length(o)
            j = o[b]
            isfinite(w) && (pr[j] - pr[i] > w) && break
            if sigma_reldist(xs[fin_idx[i]], xs[fin_idx[j]], σ) < rtol ||
                    sigma_reldist(xs[fin_idx[j]], xs[fin_idx[i]], σ) < rtol
                parent[find(i)] = find(j)
            end
        end
    end
    g = Dict{Int, Vector{Int}}()
    for i in eachindex(fin_idx)
        push!(get!(g, find(i), Int[]), fin_idx[i])
    end
    return sort!([sort!(c) for c in values(g) if length(c) > 1])
end

function _map_records_and_clusters(R::Result, map_endpoint, map_attempt, map_endgame, map_cluster)
    records = Vector{PathResult}(undef, length(R.records))
    for i in eachindex(R.records)
        r = R.records[i]
        x, x_ext = map_endpoint(r)
        atts = TrackerResult[map_attempt(a) for a in r.attempts]
        eg = r.endgame === nothing ? nothing : map_endgame(r.endgame, x, x_ext)
        records[i] = PathResult(
            r.start, r.status, x, r.stage, atts, r.reverse,
            r.kind, r.winding, r.cluster, eg, x_ext, r.projective_groups
        )
        records[i].start_solution = r.start_solution
        records[i].boundary = r.boundary
        # A change in the number of coordinates requires a new valuation.
        length(x) == length(r.x) && (records[i].valuation = r.valuation)
    end
    sclusters = SingularCluster[
        SingularCluster(
            cl.members, map_cluster(cl.point), cl.multiplicity,
            cl.windings, cl.consistent, cl.dim, cl.isolated
        )
            for cl in R.clusters
    ]
    return records, sclusters
end

function _prune_dropped_records!(
        records::Vector{PathResult}, conflicts::Vector{Vector{Int}},
        unsure::Vector{Int}, cert::Union{Nothing, CertificationResult},
        sclusters::Vector{SingularCluster}, removed::Set{Int},
        cert_map::Dict{Int, SolutionCertificate};
        extra_unsure::Vector{Int} = Int[], merge_cert_conflicts::Bool = false
    )
    new_conflicts = Vector{Int}[]
    for cl in conflicts
        kept = Int[i for i in cl if !(i in removed)]
        length(kept) > 1 && push!(new_conflicts, kept)
    end
    new_unsure = Int[i for i in unsure if !(i in removed)]
    isempty(extra_unsure) || append!(new_unsure, extra_unsure)

    new_sclusters = SingularCluster[]
    for cl in sclusters
        kept = Int[i for i in cl.members if !(i in removed)]
        isempty(kept) && continue
        ws = Int[records[i].winding for i in kept]
        cons = all(w -> w > 0 && count(==(w), ws) % w == 0, ws)
        push!(new_sclusters, SingularCluster(kept, cl.point, length(kept), ws, cons, cl.dim, cl.isolated))
    end
    for r in records
        r.kind === :singular || (r.cluster = 0)
    end
    for (cid, cl) in enumerate(new_sclusters)
        for m in cl.members
            records[m].cluster = cid
        end
    end

    new_cert = if cert === nothing
        nothing
    else
        ok_after = Int[r.start for r in records if is_nonsingular(r)]
        kept_certs = SolutionCertificate[Certification.reindex_certificate(cert_map[idx], k) for (k, idx) in enumerate(ok_after)]
        classes, undecided = distinct_classes(kept_certs)
        res = CertificationResult(kept_certs, classes, undecided)
        if merge_cert_conflicts
            for group in duplicate_groups(res)
                ids = ok_after[group]
                ids in new_conflicts || push!(new_conflicts, ids)
            end
            for (i, j) in undecided
                push!(new_unsure, ok_after[i], ok_after[j])
            end
            sort!(unique!(new_unsure))
        end
        res
    end
    return (new_conflicts, new_unsure, new_cert, new_sclusters)
end

function _merge_singular_clusters!(
        records::Vector{PathResult},
        sclusters::Vector{SingularCluster}, rtol::Float64, σ::AbstractVector{<:Real};
        reindex::Bool = true
    )
    out = sclusters
    if length(out) ≥ 2
        pts = [c.point for c in out]
        idx = collect(eachindex(out))
        groups = clusters(pts, idx; rtol, σ)
        if !isempty(groups)
            in_group = Set(reduce(vcat, groups; init = Int[]))
            merged = SingularCluster[]
            for g in groups
                members = sort!(reduce(vcat, [out[j].members for j in g]))
                windings = Int[records[i].winding for i in members]
                consistent = all(m -> m > 0 && count(==(m), windings) % m == 0, windings)
                iso = any(j -> out[j].isolated === true, g) ? true :
                    all(j -> out[j].isolated === false, g) ? false : nothing
                dim_m = if iso === true
                    0
                elseif iso === false
                    ds = Int[out[j].dim for j in g if out[j].dim !== nothing && out[j].dim ≥ 1]
                    isempty(ds) ? 1 : minimum(ds)
                else
                    nothing
                end
                pt = sum(out[j].point for j in g) ./ length(g)
                push!(
                    merged, SingularCluster(
                        members, pt, length(members), windings,
                        consistent, dim_m, iso
                    )
                )
            end
            for j in idx
                j in in_group || push!(merged, out[j])
            end
            out = merged
        end
    end
    sort!(out; by = c -> first(c.members))
    if reindex
        for rec in records
            rec.cluster = 0
        end
        for (cid, cl) in enumerate(out)
            for m in cl.members
                records[m].cluster = cid
            end
        end
    end
    return out
end

"""
    DetourOptions(; mode = :local, max_radii = 2, max_chords = 4)
    DetourOptions(profile; options...)

Options for paths which can't be continued. They are passed to [`solve`](@ref) as `detours`. Here, `profile` is `:fast`, `:default` or `:thorough`.

### Options

* `mode = :local`: With `:local` the tracker tries to get around the obstacle by using other complex parameters. Use `:none` to disable this.
* `max_radii = 2`: The maximal number of radii to try. This is 1 for `:fast` and 4 for `:thorough`.
* `max_chords = 4`: The maximal number of chords to try. This is 2 for `:fast` and 8 for `:thorough`.
"""
Base.@kwdef struct DetourOptions
    mode::Symbol = :local
    max_radii::Int = 2
    max_chords::Int = 4
end

with_options(o::DetourOptions; kw...) =
    DetourOptions(; (f => getfield(o, f) for f in fieldnames(DetourOptions))..., kw...)

function DetourOptions(profile::Symbol; mode::Union{Nothing, Symbol} = nothing, kw...)
    prof = if profile === :fast
        (mode = :local, max_radii = 1, max_chords = 2)
    elseif profile === :default
        (mode = :local, max_radii = 2, max_chords = 4)
    elseif profile === :thorough
        (mode = :local, max_radii = 4, max_chords = 8)
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
    m = mode === nothing ? prof.mode : mode
    m in (:none, :local) ||
        throw(ArgumentError("detours mode must be :none or :local, got :$m"))
    return DetourOptions(; merge(merge(prof, (mode = m,)), values(kw))...)
end

function resolve_detour_options(detours::Union{Symbol, DetourOptions}, profile::Symbol)
    detours isa DetourOptions && return detours
    detours === :default && return DetourOptions(profile)
    return DetourOptions(profile; mode = detours)
end

# Base first-pass settings for solve. Short DD/QD budgets let a stalled
# start-system path move on to detour retracking. Parameter paths and
# monodromy use the larger limits in _regular_tracking_options below.
# Work-saving regular path rules (`_REGULAR_DEFAULT`) apply only to first passes;
# `TrackerOptions()`, retracks, and reverse checks keep `_STRICT_RULES`.
const DEFAULT_FIRST_PASS = TrackerOptions(;
    β_τ = 0.8, max_steps = 2_500,
    max_dd_steps = 600, max_qd_steps = 100, max_cost_units = 25_000,
    regular = _REGULAR_DEFAULT
)
const DEFAULT_RETRACK = (TrackerOptions(), TrackerOptions(; β_τ = 0.1))
# Settings of the reverse checks: independent of the options that produced the path.
_reverse_options(factorization) = TrackerOptions(; factorization)

function first_pass_options(profile::Symbol)
    return if profile === :fast
        TrackerOptions(
            :fast; β_τ = 0.8, max_steps = 2_000, max_dd_steps = 300,
            max_qd_steps = 30, regular = _REGULAR_DEFAULT
        )
    elseif profile === :default
        DEFAULT_FIRST_PASS
    elseif profile === :thorough
        TrackerOptions(
            :thorough; β_τ = 0.6, max_steps = 5_000, max_dd_steps = 1_500,
            max_qd_steps = 250, regular = _REGULAR_DEFAULT
        )
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
end

# A regular parameter path can spend hundreds of steps in double-double
# precision and still be advancing. Raise the work limit with the step limits.
# Keep the predictor, tolerance and trust region selected by the profile.
function _regular_tracking_options(o::TrackerOptions)
    return with_options(
        o; mode = :main,
        max_steps = max(o.max_steps, 10_000),
        max_dd_steps = max(o.max_dd_steps, 3_000),
        max_qd_steps = max(o.max_qd_steps, 400),
        max_cost_units = max(o.max_cost_units, 60_000)
    )
end

function default_retrack(profile::Symbol)
    return if profile === :fast
        (TrackerOptions(:fast),)
    elseif profile === :default
        DEFAULT_RETRACK
    elseif profile === :thorough
        (TrackerOptions(:thorough), TrackerOptions(:thorough; β_τ = 0.1))
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
end

# Unconverged endpoints without a close neighbour are certified at this level and up to this
# Arb precision, whatever `certify` says: Float64 and double-double balls cannot certify
# them (#414: coordinates from 1e-11 to 1e21, 0 of 62 certify at :mild, 62 at :full), and
# #414 has a zero with condition number 2e16 that needs 512 bits.
const LONE_CERTIFY_LEVEL = :full
const LONE_CERTIFY_MAX_PRECISION = 1024

# An `:at_infinity` path whose affine confirmation ran out of `confirm_budget`
# is genuinely unconfirmed whenever it could still be a large finite regular
# zero (winding == 1) or its endgame divergence estimate did not converge.
# Converged higher-winding poles at infinity (winding > 1, accurate cycle at
# tiny radius) naturally hit `:max_steps` if chased to t = 0 in affine coordinates.
function _is_unconfirmed_infinity(r)
    r.kind === :at_infinity || return false
    eg = r.endgame
    isnothing(eg) && return false
    eg.confirmation === :unconfirmed_infinity && return true
    eg.confirmation === :max_steps || return false
    return eg.winding <= 1 || !isfinite(eg.accuracy) || eg.accuracy >= 1.0e-2 ||
        !isfinite(eg.radius) || eg.radius > 1.0e-3
end
