# julia --project=. benchmarks/nag/literature/run.jl > results.tsv
module LiteratureSurvey
using LinearAlgebra
include("compare.jl")

function run(io, args; recovery = nothing)
    if !isnothing(recovery)
        println(recovery, "case\tinitial_issues\tretries\thigher_paths\tdeflated_paths\twitnesses_by_multiplicity\tremaining_issues\tstatus")
    end
    BLAS.set_num_threads(1)
    strict = "--strict" in args
    limits = filter(s -> startswith(s, "--max-paths="), args)
    max_paths = isempty(limits) ? 1024 : parse(Int, last(split(only(limits), '=')))
    max_paths > 0 || error("Expected a positive path limit")
    seeds = filter(s -> startswith(s, "--seed="), args)
    seed = isempty(seeds) ? 17 : parse(Int, last(split(only(seeds), '=')))
    seed >= 0 || error("Expected a nonnegative seed")
    selected = filter(s -> s != "--strict" && !(s in limits) && !(s in seeds), args)
    names = isempty(selected) ? sort(collect(keys(cases))) : selected
    previous = Dict{String, Vector{SubString{String}}}()
    for line in eachline(joinpath(@__DIR__, "..", "results", "literature.tsv"))
        row = split(line, '\t')
        previous[first(row)] = row
    end
    failures = String[]
    passed = partial = mismatch = skipped = 0
    resolved(s) = s in ("ok", "recovered")
    println(io, join(previous["case"], '\t'))
    for name in names
        output = IOBuffer()
        compare(output, name; max_paths, seed, recovery)
        row = String(take!(output))
        print(io, row)
        flush(io)
        fields = split(chomp(row), '\t')
        status, observed, points, trace, match = fields[7:11]
        old = previous[name]
        if status == "budget"
            skipped += 1
        elseif match == "true" && points == "true" && trace in ("true", "missing")
            status == "partial" ? (partial += 1) : (passed += 1)
        else
            mismatch += 1
        end
        # A known disagreement is still reported. Fail if it changes without
        # reaching the expected answer, or if any earlier check regresses.
        if strict ? (!resolved(status) || match != "true" || points != "true" || trace == "false") :
                (
                    fields[2:4] != old[2:4] || fields[6] != old[6] || status == "error" ||
                    (resolved(old[7]) && !resolved(status)) || (old[7] != "budget" && status == "budget") ||
                    (match != "true" && observed != old[8]) || (old[9] == "true" && points != "true") ||
                    (old[10] == "true" && trace != "true")
                )
            push!(failures, name)
        end
    end
    println(
        stderr, "$passed matched, $partial matched with partial stages, ",
        "$mismatch mismatched, $skipped over budget"
    )
    return isempty(failures) || error("Check " * join(failures, ", "))
end

report = filter(s -> startswith(s, "--recovery="), ARGS)
if isempty(report)
    run(stdout, ARGS)
else
    open(last(split(only(report), '='; limit = 2)), "w") do recovery
        run(stdout, filter(!=(only(report)), ARGS); recovery)
    end
end
end
