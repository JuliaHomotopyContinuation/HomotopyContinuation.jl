# Certify endpoints with the reference version's interval-arithmetic (Krawczyk) certification
# (Breiding, Rose, Timme 2023): which successful endpoints are certified solutions, how
# many of them are distinct, and how many are certified real.
#
#   julia --threads=auto --project=benchmarks/reference benchmarks/reference/certify.jl <commit>_<label>_<mode>
#   julia --threads=auto --project=benchmarks/reference benchmarks/reference/certify.jl --solsets
#
# The first form certifies HomotopyContinuation's endpoints from benchmarks/cache/endpoints/<run>.jls and
# the reference version's endpoints of the same paths, at the target parameters p₁ of each scenario. The
# second certifies the monodromy solution sets in benchmarks/cache/solsets/. Appends one
# row per system and tracker to benchmarks/log/certification.tsv.
using HomotopyContinuation, Serialization, Dates, LinearAlgebra
include(joinpath(@__DIR__, "..", "harness", "load_system.jl"))

const CACHE = joinpath(@__DIR__, "..", "cache")
const LOG = joinpath(@__DIR__, "..", "log", "certification.tsv")
const COLUMNS = [
    "date", "run", "system", "tracker", "paths", "success", "certified",
    "distinct_certified", "real_certified", "distinct_real_certified", "seconds",
]

# the reference version's certify throws (LAPACKException) when an endpoint's Jacobian is exactly singular
# in Float64. Such endpoints are not certifiable: drop them and certify the rest together.
function certify_robust(F, xs, p)
    kw = (; show_progress = false, threading = Threads.nthreads() > 1)
    try
        return certify(F, xs, p; kw...)
    catch e
        e isa Union{CompositeException, TaskFailedException, LinearAlgebra.LAPACKException} || rethrow()
        ok = filter(xs) do x
            try
                certify(F, [x], p; show_progress = false, threading = false)
                true
            catch e
                e isa LinearAlgebra.LAPACKException || rethrow()
                false
            end
        end
        return isempty(ok) ? nothing : certify(F, ok, p; kw...)
    end
end

function certify_row(F, xs, p, run, name, tracker, npaths)
    t = @elapsed C = isempty(xs) ? nothing : certify_robust(F, xs, p)
    row = (;
        date = Dates.format(now(), "yyyy-mm-ddTHH:MM"), run, system = name, tracker,
        paths = npaths, success = length(xs),
        certified = isnothing(C) ? 0 : ncertified(C),
        distinct_certified = isnothing(C) ? 0 : ndistinct_certified(C),
        real_certified = isnothing(C) ? 0 : nreal_certified(C),
        distinct_real_certified = isnothing(C) ? 0 : ndistinct_real_certified(C),
        seconds = round(t, digits = 2),
    )
    @assert collect(string.(keys(row))) == COLUMNS
    return row
end

function log_rows(rows)
    new = !isfile(LOG)
    return open(LOG, "a") do io
        new && println(io, join(COLUMNS, '\t'))
        for r in rows
            println(io, join(values(r), '\t'))
            println(
                rpad(r.system, 34), rpad(r.tracker, 11), r.success, " ok, ", r.certified,
                " certified, ", r.distinct_certified, " distinct, ",
                r.distinct_real_certified, " distinct real  (", r.seconds, " s)"
            )
        end
    end
end

system_of(path) = build_system(load_system(path), Variable, System)

if ARGS == ["--solsets"]
    rows = map(sort(filter(endswith(".jls"), readdir(joinpath(CACHE, "solsets"))))) do f
        set = deserialize(joinpath(CACHE, "solsets", f))
        certify_row(
            system_of(set.system), set.solutions, set.p, "solset",
            replace(f, ".jls" => ""), "monodromy", set.expected
        )
    end
    log_rows(rows)
else
    run = only(ARGS)
    endpoints = deserialize(joinpath(CACHE, "endpoints", run * ".jls"))
    rows = NamedTuple[]
    for name in sort(collect(keys(endpoints)))
        data = deserialize(joinpath(CACHE, name * ".jls"))
        F = system_of(data.system)
        e = endpoints[name]
        wx = [x for (s, x) in zip(e.status, e.x) if s === :success]
        hx = [p.x for p in data.hc if p.status === :success]
        push!(rows, certify_row(F, wx, data.p₁, run, name, "hc3", length(e.x)))
        push!(rows, certify_row(F, hx, data.p₁, run, name, "hc", length(data.hc)))
    end
    log_rows(rows)
end
