# Set-layer side of the harness: run `solve` (first pass + retrack stages + reverse check)
# on every cached scenario and write one row per scenario.
#
#   julia --project=benchmarks benchmarks/harness/solve.jl <label> [interpreted] [scaled] [option=value ...]
#
# Without options this runs solve's defaults (first pass β_τ = 0.8, endgame :auto, mild
# certification; scaled runs certify through `Scaled`, in the original coordinates). `option=value` replaces the first
# pass by TrackerOptions(option = value, ...); the retrack stages are solve's defaults.
# `endgame=<method>` (auto, power_series, cauchy, none) sets EndgameOptions(method =
# <method>) or turns the endgame off; the row counts regular / singular / at infinity /
# failed paths and the singular clusters that are not complete cycles. Rows go to
# benchmarks/log/solve_runs.tsv (or `HC_RUNS`); non-default labels end in @<mode>. Endpoints go to
# benchmarks/cache/endpoints/<commit>_solve-<label>_<mode>[_scaled].jls, in run.jl format.
# The opt-in hybrid compiles only the Float64 joint residual/Jacobian. All modes certify interpreted.
using HomotopyContinuation, HomotopyContinuation.ModelKit, Serialization, Printf, Dates
include(joinpath(@__DIR__, "load_system.jl"))
include(joinpath(@__DIR__, "evaluators.jl"))
include(joinpath(@__DIR__, "scaled.jl"))

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const CACHE = joinpath(ROOT, "benchmarks", "cache")
const RUNS = get(ENV, "HC_RUNS", joinpath(ROOT, "benchmarks", "log", "solve_runs.tsv"))
const COLUMNS = [
    "date", "commit", "label", "system", "paths", "success", "distinct",
    "complete", "conflicts0", "failed0", "retracked", "unresolved", "unsure",
    "reverse_checked", "reverse_mismatch", "reverse_failed", "t_first", "t_retrack",
    "t_verify", "t_certify", "t_total", "endgame", "regular", "singular", "at_infinity",
    "failed", "clusters", "inconsistent", "t_endgame",
]

const USAGE = "usage: solve.jl <label> [interpreted] [scaled] [option=value ...]"
pos = filter(a -> !occursin('=', a), ARGS)
label = isempty(pos) ? error(USAGE) : popfirst!(pos)
scaled = !isempty(pos) && last(pos) == "scaled"
scaled && pop!(pos)
mode = isempty(pos) ? "interpreted" : popfirst!(pos)
isempty(pos) || error(USAGE)
evaluator = harness_evaluator(mode)
eg = filter(a -> startswith(a, "endgame="), ARGS)
# `normalize=<x>` sets solve's normalize threshold (default: solve's)
nm = filter(a -> startswith(a, "normalize="), ARGS)
normalize = isempty(nm) ? nothing : parse(Float64, split(nm[end], '=')[2])
# `normalize_path=<two_stage|geometric>` sets how solve normalizes (default: solve's)
np = filter(a -> startswith(a, "normalize_path="), ARGS)
normalize_path = isempty(np) ? nothing : Symbol(split(np[end], '=')[2])
# no `endgame=` argument: solve's default (EndgameOptions()); `endgame=none` turns it off
endgame = isempty(eg) ? EndgameOptions() : eg[end] == "endgame=none" ? nothing :
    EndgameOptions(; method = Symbol(split(eg[end], '=')[2]))
# `HC_BOUNDARY_FORCING=0` turns the (default) boundary forcing off
if endgame !== nothing && get(ENV, "HC_BOUNDARY_FORCING", "1") == "0"
    endgame = HomotopyContinuation.with_options(endgame; boundary_forcing = false)
end
opts = map(
    filter(
        a -> occursin('=', a) && !startswith(a, "endgame=") &&
            !startswith(a, "normalize"), ARGS
    )
) do a
    k, v = Symbol.(split(a, '='; limit = 2))
    F = fieldtype(TrackerOptions, k)
    k => (F === Symbol ? Symbol(v) : parse(F, String(v)))
end
sha = readchomp(`git -C $ROOT rev-parse --short HEAD`)
dirty = !isempty(readchomp(`git -C $ROOT status --porcelain -- src benchmarks/harness`))
commit = dirty ? sha * "-dirty" : sha
date = Dates.format(now(), "yyyy-mm-ddTHH:MM")
new = !isfile(RUNS)
io = open(RUNS, "a")
new && println(io, join(COLUMNS, '\t'))
endpoints = Dict{String, Any}()
# `HC_ONLY=<regex>` restricts the scenarios (smoke tests)
only = Regex(get(ENV, "HC_ONLY", ""))
for f in sort(filter(f -> endswith(f, ".jls") && occursin(only, f), readdir(CACHE)))
    data = deserialize(joinpath(CACHE, f))
    sys = load_system(data.system)
    name = hasproperty(data, :name) ? data.name : sys.name
    F = build_system(sys, Variable, System)
    G = evaluator(F)
    d = ones(length(sys.vars))
    if scaled
        c, d = harness_scaling(sys)
        G = Scaled(G, c, d)
    end
    H = ParameterHomotopy(G, data.p₀, data.p₁)
    starts = [s ./ d for s in data.start]
    # options: solve's default first pass unless set on the command line
    kw = (;
        endgame, certify = :mild,
        options = isempty(opts) ? HomotopyContinuation.DEFAULT_FIRST_PASS : TrackerOptions(; opts...),
        (normalize === nothing ? (;) : (; normalize))...,
        (normalize_path === nothing ? (;) : (; normalize_path))...,
    )
    solve(H, starts[1:1]; expected = nothing, kw...) # compile
    t = @elapsed R = solve(H, starts; kw...)
    xs = [d .* r.x for r in R.records]
    endpoints[name] = (; status = [r.status for r in R.records], x = xs)
    row = (;
        date, commit, label = mode == "interpreted" ? label : "$label@$mode", system = scaled ? name * "~scaled" : name,
        paths = length(starts), success = count(is_success, R.records),
        distinct = length(solutions(R)), complete = is_complete(R),
        conflicts0 = count(r -> r.attempts[1].status === :success && length(r.attempts) > 1, R.records),
        failed0 = count(r -> r.attempts[1].status !== :success, R.records),
        retracked = join(R.retracked, ','),
        unresolved = sum(length, R.conflicts; init = 0) + count(!is_success, R.records),
        unsure = length(R.unsure),
        reverse_checked = count(r -> r.reverse !== :none, R.records),
        reverse_mismatch = count(r -> r.reverse === :mismatch, R.records),
        reverse_failed = count(r -> r.reverse === :failed, R.records),
        t_first = round(R.seconds[:first], sigdigits = 4),
        t_retrack = round(R.seconds[:retrack], sigdigits = 4),
        t_verify = round(R.seconds[:verify], sigdigits = 4),
        t_certify = round(R.seconds[:certify], sigdigits = 4), t_total = round(t, sigdigits = 4),
        endgame = endgame === nothing ? "none" : String(endgame.method),
        regular = nregular(R), singular = nsingular(R), at_infinity = nat_infinity(R),
        failed = nfailed(R), clusters = length(R.clusters),
        inconsistent = count(c -> !c.consistent, R.clusters),
        t_endgame = round(R.seconds[:endgame], sigdigits = 4),
    )
    println(io, join(values(row), '\t'))
    flush(io)
    @printf(
        "%-40s %6d %6d distinct %6d %-5s retracked %-10s unsure %d rev mismatch %d/%d  %.2f s\n",
        row.system, row.paths, row.success, row.distinct, row.complete, row.retracked,
        row.unsure, row.reverse_mismatch, row.reverse_checked, t
    )
    endgame === nothing || @printf(
        "    endgame %s: regular %d singular %d (%d clusters, %d inconsistent) at infinity %d failed %d unconfirmed %d, endgame %.2f s\n",
        row.endgame, row.regular, row.singular, row.clusters, row.inconsistent, row.at_infinity,
        row.failed, nunconfirmed(R), row.t_endgame
    )
end
close(io)
serialize(joinpath(CACHE, "endpoints", "$(commit)_solve-$(label)_$(mode)$(scaled ? "_scaled" : "").jls"), endpoints)
