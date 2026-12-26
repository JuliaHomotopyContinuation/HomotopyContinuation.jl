export solve, Result, PathResult, SingularCluster, DetourOptions,
    solutions, is_complete, nregular, nsingular, nat_infinity, nfailed, nunconfirmed,
    nexcess_solutions

"""
    PathResult

The outcome for one start solution of [`solve`](@ref).

- `start`: index into the start solutions
- `start_solution`: a copy of the input coordinates when available
- `valuation`: coordinate orders estimated by the power series endgame, if available
- `status`: `:success`, the status of the last failed attempt, or `:interrupted` for an unfinished path
- `x`: the chosen endpoint (meaningful on success)
- `stage`: the tracking stage that produced `x` (0 = first pass, k = `retrack[k]`)
- `attempts`: the `TrackerResult` of every attempt, in stage order
- `reverse` records the check from the endgame boundary, or from the target if
  the endgame is off. The value is `:none` if the check was off, `:ok` if it
  returned to the start solution, `:mismatch` if it returned to
  a different point (evidence of a jump), `:failed` if the reverse track did not finish
  (no evidence either way)
- `reverse_interval` gives the interval checked in the original remaining time.
- `waypoints` stores any detour before the endgame.

With an endgame (`solve(...; endgame)`) the attempts end at the endgame boundary and:

- `kind`: `:regular`, `:singular`, `:at_infinity` or `:failed` (`:none` without endgame)
- `status`: `:success` for a regular endpoint, `:singular`, `:at_infinity`, or the failure
  (of the track to the boundary, or `:endgame_failed`)
- `x`: the endpoint (regular or singular; the last point tracked otherwise)
- `winding`: the winding number of the path at its endpoint (0 if unknown)
- `cluster`: index into `Result.clusters` for a singular endpoint (0 otherwise)
- `endgame`: the [`EndgameResult`](@ref) (`nothing` if the endgame did not run)

`residual` is the infinity norm of the target equations at `x` for a finite endpoint
(`NaN` if it was not evaluated). `multiplicity` is the number of paths that end at the
same singular point (the size of its cluster), 1 for a regular endpoint and 0 otherwise.
`cond` is the condition number of the Jacobian of the target system at `x` (`NaN` if it is
not known).

The v2 result properties are available for reading. For example, `r.solution`
is `r.x`, and `r.return_code` is `:success` for both regular and singular
solutions. Use `r.status` for the detailed v3 status.

Use the functions [`solution`](@ref), [`accuracy`](@ref), [`residual`](@ref), [`cond`](@ref),
[`multiplicity`](@ref), [`winding_number`](@ref), [`steps`](@ref) and [`path_number`](@ref)
to read these values.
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
    endgame::Union{Nothing,EndgameResult}
    x_ext::ExtPoint
    projective_groups::Union{Nothing,Vector{Vector{Int}}}
    residual::Float64
    multiplicity::Int
    cond::Float64
    start_solution::Union{Nothing,Vector{ComplexF64}}
    valuation::Union{Nothing,Vector{Float64}}
    boundary::Float64
    reverse_interval::Union{Nothing,Tuple{Float64,Float64}}
    waypoints::Union{Nothing,Vector{ComplexF64}}
end
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups, residual, multiplicity, cond, start_solution, valuation, boundary) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups, residual, multiplicity, cond, start_solution, valuation, boundary, nothing, nothing)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups, residual, multiplicity, cond) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups, residual, multiplicity, cond, nothing, nothing, NaN)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext,
        projective_groups, NaN, 0, NaN)
PathResult(start, status, x, stage, attempts, reverse) =
    PathResult(start, status, x, stage, attempts, reverse, :none, 0, 0, nothing, nothing, nothing)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, nothing, nothing)
PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext) =
    PathResult(start, status, x, stage, attempts, reverse, kind, winding, cluster, endgame, x_ext, nothing)

"""
    SingularCluster

Singular endpoints that are the same point: `members` (record indices), `point` (their
mean), `multiplicity` (the number of paths, `length(members)`), `windings` (winding number
per member) and `consistent`: the paths form complete cycles, i.e. for every winding number
`m` the number of members with winding `m` is divisible by `m` (a cycle of `m` paths
around a singular point has winding number `m`; an incomplete cycle means a path was lost,
jumped, or got a wrong winding number).
"""
struct SingularCluster
    members::Vector{Int}
    point::Vector{ComplexF64}
    multiplicity::Int
    windings::Vector{Int}
    consistent::Bool
    dim::Union{Nothing,Int}
    isolated::Union{Nothing,Bool}
end
function SingularCluster(members, point, multiplicity, windings, consistent;
        dim::Union{Nothing,Int} = nothing)
    iso = dim === nothing ? nothing : (dim == 0)
    SingularCluster(members, point, multiplicity, windings, consistent, dim, iso)
end
function SingularCluster(members, point, multiplicity, windings, consistent,
        isolated::Union{Nothing,Bool})
    d = isolated === true ? 0 : isolated === false ? 1 : nothing
    SingularCluster(members, point, multiplicity, windings, consistent, d, isolated)
end
"""
    is_success(r)

Returns `true` if the computation `r` was successful. For a path result of [`solve`](@ref) this
includes both regular and singular finite solutions. Use [`is_nonsingular`](@ref)
to require a regular solution.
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
    records
end

# Evaluate the target equations and their Jacobian once at every finite endpoint. Records of
# another dimension (for example before a lift) keep their residual.
function _fill_residuals!(records::AbstractVector{PathResult}, @nospecialize(F), @nospecialize(q))
    F isa ModelKit.InterpretedSystem || return records
    m, n = size(F)
    u = Vector{ComplexF64}(undef, m)
    U = Matrix{ComplexF64}(undef, m, n)
    for r in records
        (r.status === :success || r.kind === :singular) || continue
        length(r.x) == n && all(isfinite, r.x) || continue
        try
            ModelKit.evaluate_and_jacobian!(u, U, F, r.x, q)
            r.residual = maximum(abs, u; init = 0.0)
            r.cond = all(isfinite, U) ? max(1.0, LinearAlgebra.cond(U, m == n ? 1 : 2)) : NaN
        catch err
            err isa InterruptException && rethrow()
        end
    end
    records
end

"""
    Result

`records[i]` is the [`PathResult`](@ref) of start `i`. `conflicts` lists the clusters of
records whose endpoints still coincide after the last stage, `expected` the expected
number of distinct solutions (`nothing` if unknown). Counts and timings per stage are in
`retracked[k]` (records tracked again at stage k) and `seconds` (wall time of `:first`,
`:retrack`, `:verify` and `:certify`). `unsure` lists the records the duplicate
detector could not decide after the last stage (unconverged endpoints, or pairs it could not
separate; unconverged endpoints without a close neighbour are reported, not retracked:
another track ends at the same point); `certification` is the [`CertificationResult`](@ref) of the endpoints of the
successful records (in record order) if `certify` was requested, else `nothing`.

`start_system` gives the method that generated the starts, or `:none` if
unknown. [`seed`](@ref) returns the recorded seed. If `seed_from_solver` is
true, the seed belongs to the construction of the reusable solver.

With an endgame, `endgame` holds its options, `clusters` the [`SingularCluster`](@ref)s,
`conflicts`/`unsure` refer to the regular endpoints, and [`nregular`](@ref),
`nsingular(R; counting_multiplicities = true)`, [`nat_infinity`](@ref), [`nfailed`](@ref) count the paths by kind.

`normalized` is how `solve` normalized the parameter path (`:none`, `:two_stage` or
`:geometric`, see `normalize`). After `:two_stage`, `retracked[k]` counts the retracks of
stage k in both stages and `seconds[:normalize]` is the wall time of the first stage; the
other timings are those of the second.
"""
struct Result
    records::Vector{PathResult}
    conflicts::Vector{Vector{Int}}
    unsure::Vector{Int}
    expected::Union{Nothing,Int}
    retracked::Vector{Int}
    seconds::Dict{Symbol,Float64}
    certification::Union{Nothing,CertificationResult}
    endgame::Union{Nothing,EndgameOptions}
    clusters::Vector{SingularCluster}
    normalized::Symbol
    targets::Symbol
    stopped::Bool
    seed::Union{Nothing,Integer}
    projective_groups::Union{Nothing,Vector{Vector{Int}}}
    start_system::Symbol
    seed_from_solver::Bool
    Base.@nospecializeinfer function Result(records::Vector{PathResult}, conflicts::Vector{Vector{Int}},
            unsure::Vector{Int}, @nospecialize(expected), retracked::Vector{Int},
            seconds::Dict{Symbol,Float64}, @nospecialize(certification),
            @nospecialize(endgame), clusters::Vector{SingularCluster},
            normalized::Symbol, targets::Symbol, stopped::Bool, @nospecialize(seed),
            projective_groups::Union{Nothing,Vector{Vector{Int}}} = nothing,
            start_system::Symbol = :none, seed_from_solver::Bool = false)
        _set_multiplicities!(records, clusters)
        new(records, conflicts, unsure, expected, retracked, seconds, certification,
            endgame, clusters, normalized, targets, stopped, seed, projective_groups,
            start_system, seed_from_solver)
    end
end
Base.@nospecializeinfer Result(records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
        @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol,Float64},
        @nospecialize(certification), @nospecialize(endgame),
        clusters::Vector{SingularCluster}, normalized::Symbol, targets::Symbol,
        stopped::Bool) =
    Result(records, conflicts, unsure, expected, retracked, seconds, certification,
        endgame, clusters, normalized, targets, stopped, nothing, nothing)
function with_fields(R::Result;
        records = R.records, conflicts = R.conflicts, unsure = R.unsure,
        expected = R.expected, retracked = R.retracked, seconds = R.seconds,
        certification = R.certification, endgame = R.endgame, clusters = R.clusters,
        normalized = R.normalized, targets = R.targets, stopped = R.stopped, seed = R.seed,
        projective_groups = R.projective_groups, start_system = R.start_system,
        seed_from_solver = R.seed_from_solver)
    Result(records, conflicts, unsure, expected, retracked, seconds,
        certification, endgame, clusters, normalized, targets, stopped, seed, projective_groups,
        start_system, seed_from_solver)
end
_with_seed(R::Result, @nospecialize(seed)) = with_fields(R; seed, seed_from_solver = false)
function _with_projective_groups(R::Result, groups::Union{Nothing,Vector{Vector{Int}}})
    isnothing(groups) && return R
    for r in R.records
        r.projective_groups = groups
    end
    with_fields(R; projective_groups = groups)
end
Base.keys(R::Result) = keys(R.records)
Base.pairs(R::Result) = pairs(R.records)
Result(records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
        @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol,Float64},
        @nospecialize(certification), @nospecialize(endgame),
        clusters::Vector{SingularCluster}, normalized::Symbol, targets::Symbol) =
    Result(records, conflicts, unsure, expected, retracked, seconds, certification,
        endgame, clusters, normalized, targets, false, nothing)
Result(records::Vector{PathResult}, conflicts::Vector{Vector{Int}}, unsure::Vector{Int},
        @nospecialize(expected), retracked::Vector{Int}, seconds::Dict{Symbol,Float64},
        @nospecialize(certification), @nospecialize(endgame),
        clusters::Vector{SingularCluster}, normalized::Symbol) =
    Result(records, conflicts, unsure, expected, retracked, seconds, certification,
        endgame, clusters, normalized, :all, false, nothing)

"""
    nregular(R)

The number of paths that end at a nonsingular solution.
"""
nregular(R::Result) = nnonsingular(R)
"""
    nsingular(R; counting_multiplicities = false, options...)

The number of distinct singular solutions. Set `counting_multiplicities = true` to count
all paths to these solutions.
"""
function nsingular(R::Result; counting_multiplicities::Bool = false, kwargs...)
    counting_multiplicities && isempty(kwargs) && return count(is_singular, R.records)
    nresults(R; only_singular = true, multiple_results = counting_multiplicities, kwargs...)
end
"""
    nat_infinity(R)

The number of paths that go to infinity.
"""
nat_infinity(R::Result) = count(r -> r.kind === :at_infinity, R.records)
"""
    nexcess_solutions(R)

For an overdetermined system, the number of paths that end at a solution of the square subsystem which
is not a solution of all equations.
"""
nexcess_solutions(R::Result) = count(r -> r.status === :excess_solution, R.records)
"""
    nfailed(R)

The number of paths where the tracking failed.
"""
nfailed(R::Result) = count(is_failed, R.records)

"""
    nunconfirmed(R::Result)

Count paths where confirmation reached its step limit or the solver
skipped confirmation of an infinity estimate. These paths can still lead to
finite regular roots.
"""
nunconfirmed(R::Result) = count(r -> r.endgame !== nothing &&
    r.endgame.confirmation in (:max_steps, :unconfirmed_infinity), R.records)

"""
    solutions(R::Result)

The decided regular endpoints, one per conflict cluster. Use `path_results(R)[R.unsure]` to inspect uncertain paths.
"""
function solutions(R::Result; only_singular = false, only_nonsingular = !only_singular, kwargs...)
    results(solution, R; only_singular, only_nonsingular, kwargs...)
end

"""
    is_complete(R::Result)

Whether the distinct solutions number `expected`: with a complete start set, a set of
`expected` distinct endpoints is the whole solution set (each path has one endpoint and
distinct endpoints come from distinct paths). Says nothing about which start each
solution came from; see the `verify` option of [`solve`](@ref).

With an endgame: every path is decided (regular, singular or at infinity), the regular
endpoints are distinct, every singular cluster is consistent (complete cycles), and the
distinct regular solutions number `expected` if it is given. Regular endpoints are
certified separately (`certification`). The other verdicts have no certificate.
A skipped infinity check or an exhausted confirmation limit prevents completion.
See [`nunconfirmed`](@ref).
"""
function is_complete(R::Result)
    (R.stopped || any(is_invalid_startvalue, R.records)) && return false
    ok = isempty(R.conflicts) && isempty(R.unsure) && nfailed(R) == 0 && nunconfirmed(R) == 0
    R.endgame === nothing && return ok && R.expected !== nothing && length(solutions(R)) == R.expected
    if R.targets === :regular
        return ok && (R.expected === nothing || length(solutions(R)) == R.expected)
    elseif R.targets === :isolated
        return ok &&
            all(c -> (c.dim !== nothing && c.dim ≥ 1) || c.consistent, R.clusters) &&
            (R.expected === nothing || length(solutions(R)) == R.expected)
    end
    ok &&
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
    from_track
end
_record_cond(r::PathResult) = !isnan(r.cond) || isnothing(r.endgame) ? r.cond : r.endgame.cond
_extended_precision(r::PathResult) =
    r.x_ext !== nothing || any(a -> a.x_ext !== nothing, r.attempts)

function Base.show(io::IO, r::PathResult)
    title = r.start > 0 ? "PathResult(path $(r.start), :$(r.status)" : "PathResult(:$(r.status)"
    if is_finite(r) && textwidth(title) + 6 <= displaysize(io)[2]
        print(io, _point_preview(io, r.x; prefix = title * ", ", suffix = ")", digits = 4))
    else
        print(io, title, ")")
    end
end

Base.show(io::IO, ::MIME"text/plain", r::PathResult) = _print_block(io -> _show_record(io, r), io)

function _show_record(io::IO, r::PathResult)
    println(io, "PathResult:")
    r.start > 0 && _print_fieldname(io, :path_number, r.start)
    println(io, " • return_code → :", r.return_code)
    isnan(r.residual) || _print_fieldname(io, :residual, r.residual)
    acc = _record_accuracy(r)
    isnan(acc) || _print_fieldname(io, "estimated accuracy", acc)
    _print_steps(io, r.accepted_steps, r.rejected_steps)
    E = r.endgame
    κ = _record_cond(r)
    isnan(κ) || _print_fieldname(io, :condition_jacobian, κ)
    if r.kind === :singular
        _print_fieldname(io, :singular, true)
        r.multiplicity > 0 && _print_fieldname(io, :multiplicity, r.multiplicity)
        _print_fieldname(io, :winding_number, r.winding)
    end
    _print_tracking_precision(io, r)
    # Information that v2 did not have.
    r.reverse in (:mismatch, :failed) && _println_warning(io, " • reverse_check → :$(r.reverse)")
    length(r.attempts) > 1 && _print_fieldname(io, :attempts, length(r.attempts))
    if E !== nothing && r.kind === :singular && E.confirmation !== :none
        println(io, " • endgame → :", E.confirmation)
    end
    _print_coordinates(io, is_finite(r) ? "solution" : "last point", r.x, "solution(r)")
    isnothing(r.start_solution) || println(io, _point_preview(io, r.start_solution;
        prefix = " • start_solution(r) → "))
    isnothing(r.valuation) || println(io, _point_preview(io, r.valuation;
        prefix = " • valuation(r) → "))
end

# Distinct solutions as in v2: one per conflict group and one per singular cluster.
function _result_counts(R::Result)
    nonsingular = nresults(R; only_nonsingular = true)
    # Without clusters it is not known which paths end at the same singular point.
    grouped = !isempty(R.clusters) || R.targets !== :regular
    singular = grouped ? nresults(R; only_singular = true) : 0
    (; nonsingular, singular,
        real_nonsingular = nresults(R; only_nonsingular = true, only_real = true),
        real_singular = nresults(R; only_singular = true, only_real = true))
end

_solutions_header(n) = "Result with $n $(_plural("solution", n))"

function Base.show(io::IO, R::Result)
    c = _result_counts(R)
    print(io, _solutions_header(c.nonsingular + c.singular))
    isempty(R.unsure) || print(io, " (", _count_string(length(R.unsure), "unsure endpoint"), ")")
end

Base.show(io::IO, ::MIME"text/plain", R::Result) = _print_block(io -> _show_result(io, R), io)

function _show_solve_settings(io, R)
    if R.seed !== nothing
        label = R.seed_from_solver ? "construction_seed" : "random_seed"
        println(io, "• ", label, ": ", sprint(show, R.seed))
    end
    R.start_system === :none || println(io, "• start_system: :", R.start_system)
end

function _show_result(io::IO, R::Result)
    c = _result_counts(R)
    _print_header(io, _solutions_header(c.nonsingular + c.singular))
    n = length(R.records)
    println(io, "• $n $(_plural("path", n)) tracked")
    println(io, "• $(c.nonsingular) non-singular $(_plural("solution", c.nonsingular)) ",
        "($(c.real_nonsingular) real)")
    c.singular > 0 && println(io, "• $(c.singular) singular $(_plural("solution", c.singular)) ",
        "($(c.real_singular) real)")
    nsing = c.singular == 0 ? nsingular(R; counting_multiplicities = true) : 0
    nsing > 0 && println(io, "• $nsing $(_plural("path", nsing)) to singular solutions (not examined)")
    nex = nexcess_solutions(R)
    nex > 0 && println(io, "• $nex excess $(_plural("solution", nex))")
    _show_solve_settings(io, R)
    # Information that v2 did not have. Print it only when it is relevant.
    C = R.certification
    C === nothing || isempty(certificates(C)) || println(io, "• $(ncertified(C)) $(_plural("solution", ncertified(C))) ",
        "certified ($(ndistinct_certified(C)) distinct)")
    if R.expected !== nothing && c.nonsingular != R.expected
        _println_warning(io, "• expected $(R.expected) $(_plural("solution", R.expected))")
    end
    isnothing(R.projective_groups) || println(io, "• homogeneous equations: the solutions are points in ",
        "projective space. For affine solutions use `projective = false`")
    nfail = nfailed(R)
    nfail > 0 && _println_warning(io, "• $nfail $(_plural("path", nfail)) failed")
    ninf = nat_infinity(R)
    ninf > 0 && println(io, "• $ninf $(_plural("solution", ninf)) at infinity")
    nconf, nunsure = length(R.conflicts), length(R.unsure)
    if nconf + nunsure > 0
        parts = String[]
        nconf > 0 && push!(parts, "$nconf $(_plural("conflict", nconf))")
        nunsure > 0 && push!(parts, "$nunsure unsure $(_plural("endpoint", nunsure))")
        _println_warning(io, "• " * join(parts, ", ") * " (see path_results)")
    end
    R.stopped && _println_warning(io, "• stopped early (incomplete)")
    if c.singular > 0
        println(io, "• multiplicity table of singular solutions:")
        _singular_multiplicities_table(io, R)
    end
end

# One row per multiplicity: the number of distinct singular solutions with
# that many paths, and how many of them are real.
function _singular_multiplicities_table(io::IO, R::Result)
    total = Dict{Int,Int}()
    nreal = Dict{Int,Int}()
    for r in _selected_paths(R; only_singular = true)
        m = r.cluster > 0 ? R.clusters[r.cluster].multiplicity : 1
        total[m] = get(total, m, 0) + 1
        is_real(r) && (nreal[m] = get(nreal, m, 0) + 1)
    end
    rows = [[m, total[m], get(nreal, m, 0), total[m] - get(nreal, m, 0)]
            for m in sort!(collect(keys(total)))]
    _box_table(io, ["mult.", "total", "# real", "# non-real"], rows)
end

# Clusters (size > 1) of the points xs[idx] that lie within relative distance rtol of each
# other (transitively): sort by a random real projection, compare inside the window the
# projection allows, union-find. O(N log N) for well separated points.
function clusters(xs, idx::Vector{Int}; rtol = 1e-6, σ::Union{Nothing,AbstractVector{<:Real}} = nothing)
    (isempty(idx) || !(rtol > 0)) && return Vector{Int}[]
    fin_idx = Int[i for i in idx if all(isfinite, xs[i])]
    length(fin_idx) <= 1 && return Vector{Int}[]
    n = length(xs[fin_idx[1]])
    v = [cis(2π * k / (n + 1) + 0.5) * (1 + k / n) for k = 1:n] # fixed generic direction
    inv_σ = σ === nothing ? nothing : Float64[(s > 0 && isfinite(s) ? inv(Float64(s)) : 1.0) for s in σ]
    pr = Vector{Float64}(undef, length(fin_idx))
    @inbounds for (pos, i) in enumerate(fin_idx)
        acc = 0.0
        if inv_σ === nothing
            for k = 1:n
                acc += real(v[k] * xs[i][k])
            end
        else
            for k = 1:n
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
        for b = a+1:length(o)
            j = o[b]
            isfinite(w) && (pr[j] - pr[i] > w) && break
            if sigma_reldist(xs[fin_idx[i]], xs[fin_idx[j]], σ) < rtol ||
                    sigma_reldist(xs[fin_idx[j]], xs[fin_idx[i]], σ) < rtol
                parent[find(i)] = find(j)
            end
        end
    end
    g = Dict{Int,Vector{Int}}()
    for i in eachindex(fin_idx)
        push!(get!(g, find(i), Int[]), fin_idx[i])
    end
    sort!([sort!(c) for c in values(g) if length(c) > 1])
end

function _map_records_and_clusters(R::Result, map_endpoint, map_attempt, map_endgame, map_cluster)
    records = Vector{PathResult}(undef, length(R.records))
    for i in eachindex(R.records)
        r = R.records[i]
        x, x_ext = map_endpoint(r)
        atts = TrackerResult[map_attempt(a) for a in r.attempts]
        eg = r.endgame === nothing ? nothing : map_endgame(r.endgame, x, x_ext)
        # A change in the number of coordinates requires a new valuation.
        valuation = length(x) == length(r.x) ? r.valuation : nothing
        records[i] = PathResult(r.start, r.status, x, r.stage, atts, r.reverse,
            r.kind, r.winding, r.cluster, eg, x_ext, r.projective_groups, NaN, 0, NaN,
            r.start_solution, valuation, r.boundary, r.reverse_interval, r.waypoints)
    end
    sclusters = SingularCluster[
        SingularCluster(cl.members, map_cluster(cl.point), cl.multiplicity,
            cl.windings, cl.consistent, cl.dim, cl.isolated)
        for cl in R.clusters
    ]
    records, sclusters
end

function _prune_dropped_records!(records::Vector{PathResult}, conflicts::Vector{Vector{Int}},
        unsure::Vector{Int}, cert::Union{Nothing,CertificationResult},
        sclusters::Vector{SingularCluster}, removed::Set{Int},
        cert_map::Dict{Int,SolutionCertificate};
        extra_unsure::Vector{Int} = Int[], merge_cert_conflicts::Bool = false)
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
        kept_certs = SolutionCertificate[_reindex_certificate(cert_map[idx], k) for (k, idx) in enumerate(ok_after)]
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
    (new_conflicts, new_unsure, new_cert, new_sclusters)
end

function _merge_singular_clusters!(records::Vector{PathResult},
        sclusters::Vector{SingularCluster}, rtol::Float64, σ::AbstractVector{<:Real};
        reindex::Bool = true)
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
                push!(merged, SingularCluster(members, pt, length(members), windings,
                    consistent, dim_m, iso))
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
    out
end

"""
    DetourOptions(; mode = :local, max_radii = 2, max_chords = 4)
    DetourOptions(profile; options...)

Control retries for paths that stall. Pass the options to `solve` with
the `detours` keyword. Use `:local` to try detours in the complex parameter
plane or `:none` to disable them. The profiles `:fast`, `:default` and
`:thorough` set limits on the radii and chords to try.
"""
Base.@kwdef struct DetourOptions
    mode::Symbol = :local
    max_radii::Int = 2
    max_chords::Int = 4
end

with_options(o::DetourOptions; kw...) =
    DetourOptions(; (f => getfield(o, f) for f in fieldnames(DetourOptions))..., kw...)

function DetourOptions(profile::Symbol; mode::Union{Nothing,Symbol} = nothing, kw...)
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
    DetourOptions(; merge(merge(prof, (mode = m,)), values(kw))...)
end

function resolve_detour_options(detours::Union{Symbol,DetourOptions}, profile::Symbol)
    o = detours isa DetourOptions ? detours :
        (detours === :default ? DetourOptions(profile) : DetourOptions(profile; mode = detours))
    o.mode in (:none, :local) || throw(ArgumentError("detours mode must be :none or :local"))
    o.max_radii ≥ 0 && o.max_chords ≥ 0 ||
        throw(ArgumentError("detour limits must be nonnegative"))
    o.max_radii == 0 || o.max_chords == 0 ? with_options(o; mode = :none) : o
end

# Base first-pass settings for solve. Short DD/QD budgets let a stalled
# start-system path move on to detour retracking. Parameter paths and
# monodromy use the larger limits in _regular_tracking_options below.
# Work-saving regular path rules (`_REGULAR_DEFAULT`) apply only to first passes;
# `TrackerOptions()`, retracks, and reverse checks keep `_STRICT_RULES`.
const DEFAULT_FIRST_PASS = TrackerOptions(; β_τ = 0.8, max_steps = 2_500,
    max_dd_steps = 600, max_qd_steps = 100, max_cost_units = 25_000,
    regular = _REGULAR_DEFAULT)
const DEFAULT_RETRACK = (TrackerOptions(), TrackerOptions(; β_τ = 0.1))
# Settings of the reverse checks: independent of the options that produced the path.
_reverse_options(factorization) = TrackerOptions(; factorization)

function first_pass_options(profile::Symbol)
    if profile === :fast
        TrackerOptions(:fast; β_τ = 0.8, max_steps = 2_000, max_dd_steps = 300,
            max_qd_steps = 30, regular = _REGULAR_DEFAULT)
    elseif profile === :default
        DEFAULT_FIRST_PASS
    elseif profile === :thorough
        TrackerOptions(:thorough; β_τ = 0.6, max_steps = 5_000, max_dd_steps = 1_500,
            max_qd_steps = 250, regular = _REGULAR_DEFAULT)
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
end

# A regular parameter path can spend hundreds of steps in double-double
# precision and still be advancing. Raise the work limit with the step limits.
# Keep the predictor, tolerance and trust region selected by the profile.
function _regular_tracking_options(o::TrackerOptions)
    with_options(o; mode = :main,
        max_steps = max(o.max_steps, 10_000),
        max_dd_steps = max(o.max_dd_steps, 3_000),
        max_qd_steps = max(o.max_qd_steps, 400),
        max_cost_units = max(o.max_cost_units, 60_000))
end

# Detailed constructors describe an entire stage. A named tuple overrides
# only the selected fields of the profile.
function _solve_tracker_options(profile, regular, overrides)
    overrides isa TrackerOptions && return overrides
    o = first_pass_options(profile)
    regular && (o = _regular_tracking_options(o))
    overrides === nothing ? o : with_options(o; overrides...)
end

# Keep the optional extension with the resolved schedule. Normalization and
# reusable solvers pass these stages on to another solve.
struct _RetrySchedule{T<:TrackerOptions} <: AbstractVector{T}
    stages::Vector{T}
    extension::Union{Nothing,T}
end
Base.size(s::_RetrySchedule) = size(s.stages)
Base.getindex(s::_RetrySchedule, i::Int) = s.stages[i]
Base.IndexStyle(::Type{<:_RetrySchedule}) = IndexLinear()

function _retry_options(o, main, overrides)
    if overrides isa NamedTuple
        # The retry has its own predictor and trust region. Keep user limits.
        return with_options(o; factorization = main.factorization,
            newton_tol = main.newton_tol, max_precision = main.max_precision,
            max_steps = min(o.max_steps, get(overrides, :max_steps, o.max_steps)),
            max_dd_steps = min(o.max_dd_steps, get(overrides, :max_dd_steps, o.max_dd_steps)),
            max_qd_steps = min(o.max_qd_steps, get(overrides, :max_qd_steps, o.max_qd_steps)),
            max_cost_units = min(o.max_cost_units, get(overrides, :max_cost_units, o.max_cost_units)))
    end
    with_options(o; factorization = main.factorization, max_precision = main.max_precision)
end

function default_retrack(profile::Symbol)
    if profile === :fast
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
    eg.winding <= 1 || !isfinite(eg.accuracy) || eg.accuracy >= 1e-2 ||
        !isfinite(eg.radius) || eg.radius > 1e-3
end

