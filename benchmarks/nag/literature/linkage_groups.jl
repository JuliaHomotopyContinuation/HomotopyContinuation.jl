# julia --project=. -t4 benchmarks/nag/literature/linkage_groups.jl
module LinkageGroups
using HomotopyContinuation, LinearAlgebra
include("large.jl")

function check(io, D, seed, nloops, checkpoints; proposed = nothing)
    i = only(findall(W -> dim(W) == 1, witness_sets(D)))
    generators = isnothing(proposed) ? Dict() : Dict(i => proposed)
    R = certify_component_groups(D; seed, nloops, generators, checkpoints, workers = 4)
    layer = R.layers[i]
    show(stderr, MIME"text/plain"(), R)
    println(stderr)
    group = layer.group
    group.certified || error("Could not certify all loops")
    @assert all(l -> l.inferred_last_root == 0 && all(p -> p.certified, l.path_results), group.loops)
    @assert sort(length.(orbits(group))) == [4, 4, 4, 4, 4, 4, 6, 6]
    @assert all(r -> r.dimension == 1 || r.status === :unsupported, R.layers)
    @assert all(a -> a.symmetric, layer.actions)
    @assert sort(group_order.(layer.actions)) == [24, 24, 24, 24, 24, 24, 720, 720]
    for (id, action) in enumerate(component_groups(R))
        isnothing(action) && continue
        row = (D.seed, seed, nloops, layer.status, id, action.degree, action.name, action.order)
        println(io, join(row, '\t'))
    end
    flush(io)
    return layer
end

function run(io)
    BLAS.set_num_threads(1)
    root = joinpath(@__DIR__, "..", "..", "cache", "nag-large")
    store = DirectoryCheckpoints(joinpath(root, "linkage-groups"))
    name = LargeSurvey.linkage
    println(io, "slice_seed\tloop_seed\tloops\tlayer_status\tcomponent\tdegree\tgroup\torder")
    for seed in (17, 29)
        D = LargeSurvey.calculate(LargeSurvey.system(name), name, seed, root, 4, false)
        result = check(io, D, seed, 15, store)
        @assert result.status === :verified && group_order(result.group) == factorial(big(4))^6 * factorial(big(6))^2
        if seed == 17
            # Keep the witness order fixed for an independent membership test.
            proposed = result.group.generators
            partial = check(io, D, 29, 15, store; proposed)
            @assert partial.status === :inconclusive && count(partial.membership) == 8
            extended = check(io, D, 29, 24, store; proposed)
            @assert extended.status === :verified && extended.same_group
        end
    end
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    run(stdout)
end
end
