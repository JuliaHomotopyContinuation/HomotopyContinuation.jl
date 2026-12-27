using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Serialization, SHA
include("../large_scale/suite.jl")
using .LargeScaleSuite

const LARGE_CASES = readlines(joinpath(@__DIR__, "large_cases.txt"))

function large_problem(name)
    spec = get_benchmark(name)
    return spec.build(Variable, System; det_fn = ModelKit.symbolic_det, rng = MersenneTwister(1))
end

function prepare(dir, name, n)
    file = joinpath(dir, name * ".jls")
    isfile(file) && error("Input exists: $file")
    prob = large_problem(name)
    F = InterpretedSystem(prob.F)
    println(name, " n = ", prob.n, " k = ", prob.k)
    flush(stdout)
    # Stop on the best fiber. Use its parameters, which can differ from prob.p0.
    next = 250
    function stop(ns, no, stats)
        if ns >= next
            println(name, " ", ns, " starts after ", stats.tracked_paths, " paths")
            flush(stdout)
            next += 500
        end
        return ns >= n
    end
    Random.seed!(1)
    result = @time monodromy_solve(
        F, [prob.x0], prob.p0; stop_callback = stop,
        workers = Threads.nthreads(:default), symmetry = nothing, conjugation = false,
        certify = :none, seed = 1, show_progress = false
    )
    @assert result.symmetry === nothing
    xs = solutions(result)
    length(xs) >= n || error("Only $(length(xs)) starts for $name")
    # The last batch can take the count above n. Sample without replacement.
    start = xs[randperm(Xoshiro(42), length(xs))[1:n]]
    @assert all(x -> all(isfinite, x), start) && allunique(start)
    data = (; name, start, p₀ = result.parameters, p₁ = prob.p1)
    @assert data.p₀ != data.p₁
    tmp = file * ".tmp"
    serialize(tmp, data)
    mv(tmp, file)
    println(name, " ", n, " of ", length(xs), " ", bytes2hex(open(sha256, file)))
    return flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    mkpath(ARGS[1])
    for name in (isempty(ARGS[2:end]) ? LARGE_CASES : ARGS[2:end])
        name in LARGE_CASES || error("Unknown large case: $name")
        prepare(ARGS[1], name, 10_000)
    end
end
