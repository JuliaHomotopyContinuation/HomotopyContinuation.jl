# julia --startup-file=no -t1 --project=benchmarks/hc benchmarks/nag/hc.jl
using HomotopyContinuation
using LinearAlgebra
BLAS.set_num_threads(1)
include("examples.jl")

function summarize(N, name, n)
    isnothing(N) && return ("no result", false, missing)
    sets = witness_sets(N)
    # The default query hides witness sets that did not pass the breakup test.
    all_sets = witness_sets(N; only_irreducible = false)
    unresolved = sum(length, values(all_sets); init = 0) - sum(length, values(sets); init = 0)
    groups = sort!(collect(sets); by = first, rev = true)
    profile = isempty(groups) ? "empty" :
        join(("$d:" * join(sort(degree.(W)), ",") for (d, W) in groups), " ")
    matches = unresolved == 0 && all(0:(n - 1)) do d
        matches_components(name, d, solutions.(get(sets, d, [])))
    end
    return profile, matches, unresolved
end

println("julia\thc\tsystem\tsorted\tseed\tdimension:degrees\tmatch\tunresolved")
for name in examples, order in (true, false, :randomized), seed in seeds
    F = example(name)
    N = nid(F; sorted = order, seed = UInt32(seed), threading = false, show_progress = false)
    row = (VERSION, pkgversion(HomotopyContinuation), name, order, seed, summarize(N, name, size(F, 2))...)
    println(join(row, '\t'))
    flush(stdout)
end
