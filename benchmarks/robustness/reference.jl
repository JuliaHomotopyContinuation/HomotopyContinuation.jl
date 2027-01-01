using HomotopyContinuation, LinearAlgebra, Random, SHA, Serialization
const HC = HomotopyContinuation
include("examples.jl")
include("../matched/large_inputs.jl")
include("../harness/load_system.jl")

# The order here is also the order in which the symbolic variables are created.
function eachcase(f, inputs, limit)
    if isnothing(inputs)
        for d in examples()
            f(d, collect(eachindex(d.start)))
        end
        return
    end
    for line in Iterators.drop(eachline(joinpath(@__DIR__, "../log/extended_84c614a8.tsv")), 1)
        suite, name, count = split(line, '\t')
        large = suite == "large"
        path = joinpath(inputs, large ? "large" : "cache", name * ".jls")
        data = deserialize(path)
        F = large ? large_problem(name).F : build_system(load_system(data.system), Variable, System)
        n = length(data.start)
        n == parse(Int, count) || error("Wrong number of starts for $name")
        ids = n <= limit ? collect(1:n) : round.(Int, range(1, n; length = limit))
        f((; name = String(name), F, start = data.start, data.p₀, data.p₁, target = nothing), ids)
    end
    return
end

# Bind a reference to the equations, the directed route and the entire ordered
# input, including starts that can affect scaling but were not sampled.
signature(d, ids) = HC.Checkpoints._checkpoint_hash(
    (
        :linear, HC.Checkpoints._checkpoint_hash(d.F),
        d.p₀, d.p₁, d.start, ids,
    )
)

function generate(dir, d, ids; max_steps = 4096, workers = Threads.nthreads())
    file = joinpath(dir, d.name * ".jls")
    key = signature(d, ids)
    if isfile(file)
        ref = deserialize(file)
        ref.key == key && ref.max_steps == max_steps ||
            error("Different inputs or budget for $(d.name). Use a new directory.")
        return ref
    end
    size(d.F, 1) == size(d.F, 2) || error("Only square systems are supported")
    # Keep unsuccessful proofs too. The solver under test never selects the reference set.
    paths = certify_paths(d.F, d.start[ids], d.p₀, d.p₁; workers, max_steps, min_step = 1.0e-35)
    ref = (; key, ids, max_steps, paths)
    mkpath(dir)
    serialize(file * ".tmp", ref)
    mv(file * ".tmp", file)
    return ref
end

function make_reference(dir, inputs = nothing, limit = 64; max_steps = 4096)
    limit >= 2 && max_steps > 0 || error("Invalid sample or step limit")
    return eachcase(inputs, limit) do d, ids
        t = time()
        ref = generate(dir, d, ids; max_steps)
        println(
            d.name, " ", count(r -> r.certified, ref.paths), "/", length(ids),
            " ", round(time() - t; digits = 2), " s"
        )
        flush(stdout)
    end
end
