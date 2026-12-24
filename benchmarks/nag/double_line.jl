# Control for a known nonreduced component. Here the x derivative alone
# cuts out the reduced support. This choice is specific to the double line.
using HomotopyContinuation
using LinearAlgebra, Random
BLAS.set_num_threads(1)
include("examples.jl")

function double_line_trial(seed)
    F = example(:double)
    x, y = variables(F)
    f = only(expressions(F))
    rng = Xoshiro(seed)
    L = rand_subspace(2; dim = 1, rng)
    M = rand_subspace(2; dim = 1, rng)
    sliced = System([f, L.A[1, 1] * x + L.A[1, 2] * y - L.b[1]], [x, y])
    R = solve(
        sliced; start_system = :total_degree, tearing = :none,
        seed, targets = :all, workers = 1
    )
    @assert nsingular(R) == 2 && length(R.clusters) == 1
    cluster = only(R.clusters)
    cache = HomotopyContinuation.DeflationCache(sliced, InterpretedSystem(sliced), ComplexF64[])
    local_root = HomotopyContinuation.deflate_singular!(cache, cluster.point)
    @assert local_root.converged && local_root.isolated === true

    # Recover the support symbolically for this example. The local result
    # only describes the isolated zero on L. It does not supply a moving system.
    G = System([differentiate(f, x)], [x, y])
    function move(point, from, to)
        result = solve(
            G, [point]; start_subspace = from, target_subspace = to,
            intrinsic = false, certify = :full, workers = 1, rng
        )
        @assert nregular(result) == ncertified(result.certification) == 1
        z = only(solutions(result))
        @assert norm(to.A * z - to.b, Inf) < 1.0e-10
        @assert abs(z[1] - 1) < 1.0e-10
        return z
    end
    moved = move(local_root.x, L, M)
    returned = move(moved, M, L)
    err = norm(returned - local_root.x, Inf)
    @assert err < 1.0e-10
    return (seed, nsingular(R), length(R.clusters), cluster.consistent, local_root.stages, err)
end

println("seed\tsingular_paths\tclusters\tconsistent\tstages\treturn_error")
for seed in seeds
    println(join(double_line_trial(seed), '\t'))
end
