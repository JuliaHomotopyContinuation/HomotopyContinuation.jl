# julia --project=. benchmarks/nag/literature/demo.jl [case] [method] [checkpoint-directory]
using HomotopyContinuation
include("systems.jl")

name = get(ARGS, 1, "alrashed_ex511_spheres_parabolas")
method = Symbol(get(ARGS, 2, "u_regeneration"))
problem = Literature.system(name)
data = problem.data
get(data, "space", "affine") == "affine" && !haskey(data, "exclude_zeros") ||
    error("Use run.jl for projective systems and open sets.")
store = length(ARGS) >= 3 ? DirectoryCheckpoints(ARGS[3]) : MemoryCheckpoints()
println(stderr, name, "   arXiv ", data["paper"], "   ", data["section"])
D = nid(
    problem.F; method, progress = true, seed = 17, max_paths = 1024,
    checkpoints = store, batch_size = 16
)
function describe(profile)
    dims = sort(unique(first.(profile)); rev = true)
    return join(
        (
            "dim $d   " * join(sort([k for (i, k) in profile if i == d]), ", ")
                for d in dims
        ), "    |    "
    )
end

expected = data["profile"]
observed = sort([[dim(W), degree(W)] for W in components(D)])
println("Expected    ", describe(expected))
println("Observed    ", describe(observed))
println(expected == observed ? "Component counts and degrees match." : "Check the component counts and degrees.")
show(stdout, MIME"text/plain"(), diagnose(D))
println()
