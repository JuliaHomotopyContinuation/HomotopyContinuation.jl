# julia --project=. -t1 benchmarks/nag/decomposition.jl
module DecompositionComparison

using HomotopyContinuation, LinearAlgebra
include("examples.jl")

function compare(name, method, seed)
    F = example(name)
    D = nid(F; method, seed, workers = 1)
    profile = String[]
    matches = true
    for d in (nvariables(F)-1):-1:0
        parts = components(D,d)
        matches &= matches_components(name, d, [W.points for W in parts])
        push!(profile, isempty(parts) ? "-" : join(sort(degree.(parts)), ","))
    end
    traces = all(W -> W.trace_status in (:not_applicable, :heuristic_complete), components(D))
    # Count partial stages separately from agreement with the known components.
    partial = count(r -> get(r, :coverage, nothing) === :partial, D.reports)
    (name, method, seed, join(profile, "/"), partial, traces, matches)
end

BLAS.set_num_threads(1)
println("system\tmethod\tseed\tdegrees_descending_dim\tpartial_stages\ttrace_pass\tmatch")
for name in (examples..., catalog_examples...), method in (:slices, :cascade, :regenerative_cascade, :u_regeneration, :regeneration),
        seed in seeds
    println(join(compare(name, method, seed), '\t'))
    flush(stdout)
end
end
