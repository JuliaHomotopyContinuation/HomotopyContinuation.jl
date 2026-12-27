# HomotopyContinuation side of the harness: track v2's start solutions p₀ → p₁ with HomotopyContinuation's tracker.
#
#   julia --project=benchmarks benchmarks/harness/run.jl <label> [interpreted] [scaled]
#
# `scaled` tracks every system after a fixed random rescaling G(y) = c .* F(D y), with
# row factors cᵢ and column factors D = diag(dⱼ) drawn from 10^U(-3, 3) (seeded), from
# y₀ = D⁻¹ x₀. The scaling wraps the unchanged program (`Scaled` below): inputs are
# multiplied by d, outputs by c. Endpoints are mapped back (x = D y) before they are compared with v2
# and certified, and system names get the suffix `~scaled`. A scaling-invariant tracker
# gives the same steps and failures with and without it.
#
# Needs benchmarks/cache/*.jls from benchmarks/hc/reference.jl.
#
# Outputs (see benchmarks/log/README.md):
#   benchmarks/results/<commit>_<label>_<mode>.tsv   one row per path
#   benchmarks/log/runs.tsv                          one row per system, appended
#   benchmarks/cache/endpoints/<commit>_<label>_<mode>.jls   endpoints, for certification
# `<commit>` is the short HEAD hash, suffixed `-dirty` if the worktree has changes to
# src/ or benchmarks/harness/ (such runs are for exploration, not for the log).
using HomotopyContinuation, HomotopyContinuation.ModelKit, Serialization, Statistics, Printf, Dates, Random
using HomotopyContinuation: set_scale!
include(joinpath(@__DIR__, "load_system.jl"))
include(joinpath(@__DIR__, "scaled.jl"))

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const CACHE = joinpath(ROOT, "benchmarks", "cache")
const RESULTS = joinpath(ROOT, "benchmarks", "results")
# `HC_RUNS=<path>` writes the per-system rows elsewhere (concurrent sweeps, merged afterwards)
const RUNS = get(ENV, "HC_RUNS", joinpath(ROOT, "benchmarks", "log", "runs.tsv"))

const RUN_COLUMNS = [
    "date", "commit", "label", "mode", "julia", "cpu", "threads", "system", "paths",
    # robustness
    "success", "step_size_too_small", "max_steps", "nonfinite", "duplicates",
    "mismatch_hc", "hc_success",
    # cost
    "accepted", "rejected", "factorizations", "solves",
    "total_s", "median_us", "p90_us", "hc_accepted", "hc_median_us",
    "results_file", "accuracy_limit",
]

# trailing `key=value` arguments set TrackerOptions fields, e.g. `floor=start_set`
const USAGE = "usage: run.jl <label> [interpreted] [scaled] [option=value ...]"
pos = filter(a -> !occursin('=', a), ARGS)
label = length(pos) ≥ 1 ? pos[1] : error(USAGE)
mode = length(pos) ≥ 2 ? pos[2] : "interpreted"
scaled = length(pos) ≥ 3 && pos[3] == "scaled"
tracker_options = map(filter(a -> occursin('=', a), ARGS)) do a
    k, v = Symbol.(split(a, '='; limit = 2))
    F = fieldtype(TrackerOptions, k)
    k => (F === Symbol ? Symbol(v) : parse(F, String(v)))
end

function commit_id()
    sha = readchomp(`git -C $ROOT rev-parse --short HEAD`)
    dirty = !isempty(readchomp(`git -C $ROOT status --porcelain -- src benchmarks/harness`))
    return dirty ? sha * "-dirty" : sha
end
cpu() = Sys.cpu_info()[1].model

reldist(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))

# number of successful endpoints that coincide with an earlier successful endpoint
function duplicates(xs)
    d = 0
    for i in eachindex(xs), j in 1:(i - 1)
        reldist(xs[i], xs[j]) < 1.0e-6 && (d += 1; break)
    end
    return d
end

commit = commit_id()
mkpath(RESULTS)
mkpath(dirname(RUNS))
results_file = "$(commit)_$(label)_$(mode)$(scaled ? "_scaled" : "").tsv"
endpoints = Dict{String, Any}() # name => (; status, x), certified by benchmarks/hc/certify.jl
new_runs = !isfile(RUNS)
runs = open(RUNS, "a")
new_runs && println(runs, join(RUN_COLUMNS, '\t'))
date = Dates.format(now(), "yyyy-mm-ddTHH:MM")

open(joinpath(RESULTS, results_file), "w") do io
    println(
        io, join(
            [
                "system", "path", "status", "accepted", "rejected", "factorizations",
                "solves", "seconds", "t", "accuracy", "hc_status", "hc_accepted", "hc_seconds",
                "matches_hc",
            ], '\t'
        )
    )
    @printf(
        "%-34s %6s %8s %6s %6s %9s %9s %10s %10s\n", "system", "paths", "success",
        "dups", "≠v2", "steps", "v2 steps", "µs/path", "v2 µs/path"
    )
    for f in sort(filter(endswith(".jls"), readdir(CACHE)))
        data = deserialize(joinpath(CACHE, f))
        sys = load_system(data.system)
        name = hasproperty(data, :name) ? data.name : sys.name
        F = build_system(sys, Variable, System)
        d = ones(length(sys.vars))
        G = InterpretedSystem(F)
        if scaled
            c, d = harness_scaling(sys)
            G = Scaled(G, c, d)
        end
        T = Tracker(
            ParameterHomotopy(G, data.p₀, data.p₁);
            options = TrackerOptions(; tracker_options...)
        )
        set_scale!(T, [s ./ d for s in data.start])
        track(T, data.start[1] ./ d) # compile
        results = map(data.start) do s
            t = @elapsed r = track(T, s ./ d)
            # back to the original coordinates
            (
                TrackerResult(
                    r.status, d .* r.x, r.t, r.accuracy, r.accepted_steps,
                    r.rejected_steps, r.factorizations, r.solves
                ), t,
            )
        end
        rs = first.(results)
        ts = last.(results)
        endpoints[name] = (; status = [r.status for r in rs], x = [r.x for r in rs])
        mism = 0
        for (i, (r, t)) in enumerate(results)
            hc = data.hc[i]
            both = is_success(r) && hc.status === :success
            m = both && reldist(r.x, hc.x) < 1.0e-6
            mism += both && !m
            println(
                io, join(
                    Any[
                        name, i, r.status, r.accepted_steps, r.rejected_steps,
                        r.factorizations, r.solves, t, r.t, r.accuracy, hc.status, hc.accepted,
                        hc.seconds, m,
                    ], '\t'
                )
            )
        end
        nstat(s) = count(r -> r.status === s, rs)
        row = (;
            date, commit, label, mode, julia = string(VERSION), cpu = cpu(),
            threads = Threads.nthreads(), system = scaled ? name * "~scaled" : name, paths = length(rs),
            success = nstat(:success), step_size_too_small = nstat(:step_size_too_small),
            max_steps = nstat(:max_steps), nonfinite = nstat(:terminated_nonfinite),
            duplicates = duplicates([r.x for r in rs if is_success(r)]),
            mismatch_hc = mism, hc_success = count(p -> p.status === :success, data.hc),
            accepted = sum(r -> r.accepted_steps, rs), rejected = sum(r -> r.rejected_steps, rs),
            factorizations = sum(r -> r.factorizations, rs), solves = sum(r -> r.solves, rs),
            total_s = round(sum(ts), sigdigits = 4),
            median_us = round(1.0e6 * median(ts), digits = 2),
            p90_us = round(1.0e6 * quantile(ts, 0.9), digits = 2),
            hc_accepted = sum(p -> p.accepted, data.hc),
            hc_median_us = round(1.0e6 * median(p -> p.seconds, data.hc), digits = 2),
            results_file, accuracy_limit = nstat(:accuracy_limit),
        )
        @assert collect(string.(keys(row))) == RUN_COLUMNS
        println(runs, join(values(row), '\t'))
        flush(runs)
        @printf(
            "%-34s %6d %8d %6d %6d %9d %9d %10.1f %10.1f\n", row.system, row.paths,
            row.success, row.duplicates, mism, row.accepted, row.hc_accepted,
            row.median_us, row.hc_median_us
        )
    end
end
close(runs)
mkpath(joinpath(CACHE, "endpoints"))
serialize(joinpath(CACHE, "endpoints", replace(results_file, ".tsv" => ".jls")), endpoints)
println("\nlogged to benchmarks/log/runs.tsv, per-path results in benchmarks/results/$results_file")
