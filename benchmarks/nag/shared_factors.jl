using HomotopyContinuation, LinearAlgebra, Random, Statistics

# These public calls also run on v2.24.1. Construct the witnesses outside
# the timing loop. In v2 the previous call sets the RNG for the next slice.
function examples(seed)
    @var x y z u
    p = x * y - x^2 - z + 1
    q = x^4 + x^2 - y - 1
    h = (z - 3) * (z - 5)
    sphere = x^2 + y^2 + z^2 - 1
    a = x^2 + y^2 + z^2 + u^2
    b = x^3 + y^3 + z^3 + 3u^3
    c = x^4 + y^4 + 4z^4 - u^4
    projective = System([a * c, b * c], [x, y, z, u])
    mixed = System([p * q * (x - 3) * (x - 5), p * q * (y - 3) * (y - 5), p * h], [x, y, z])
    pair = System([q, h, sphere], [x, y, z])
    F = System([q, h], [x, y, z])
    opts = (; threading = false, show_progress = false)
    Random.seed!(seed)
    if pkgversion(HomotopyContinuation).major == 2
        S = regeneration(F; opts..., seed, sorted = true)
        Random.seed!(seed)
        decompose(copy(S); opts..., seed)
    end
    W = witness_set(F; dim = 1, seed, show_progress = false)
    if pkgversion(HomotopyContinuation).major == 2
        Random.seed!(seed)
        decompose([W]; opts..., seed)
    end
    H = witness_set(System([sphere], [x, y, z]); dim = 2, seed, show_progress = false)
    return (; seed, projective, mixed, pair, W, H)
end

function computation(A, name)
    opts = (; threading = false, show_progress = false)
    if name === :pair
        return pkgversion(HomotopyContinuation).major == 2 ? intersect(A.W, A.H; opts...) :
            intersect(A.W, A.H; opts..., seed = A.seed)
    end
    return nid(getproperty(A, name); opts..., seed = A.seed, sorted = true)
end

function check_result(A, name, R)
    sets = R isa WitnessSet ? [R] : R isa AbstractVector ? R :
        collect(Iterators.flatten(values(witness_sets(R))))
    shape = sort([(dim(W), degree(W)) for W in sets])
    expected = name === :pair ? [(0, 16)] : name === :projective ? [(1, 6), (2, 4)] :
        [fill((0, 1), 8); [(1, 4), (1, 4), (2, 2)]]
    @assert shape == expected
    name === :pair || @assert all(W -> is_irreducible(W) === true, sets)
    F = getproperty(A, name)
    residual = maximum(norm(F(x), Inf) for W in sets for x in solutions(W))
    @assert residual < 1.0e-5
    return residual
end

function measure(A, name)
    Random.seed!(A.seed)
    r = @timed computation(A, name)
    residual = check_result(A, name, r.value)
    return r, residual
end

function main()
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    println("# Julia ", VERSION, ", ", Sys.CPU_NAME, ", ", pathof(HomotopyContinuation))
    println("case\tseed\tmedian_ms\tmedian_bytes\tmax_residual")
    for seed in (isempty(ARGS) ? UInt32[17] : parse.(UInt32, ARGS))
        A = examples(seed)
        for name in (:projective, :mixed, :pair)
            for _ in 1:2
                measure(A, name)
            end
            GC.gc(false)
            samples = [measure(A, name) for _ in 1:11]
            println(
                join(
                    (
                        name, Int(seed), median([1000r.time for (r, _) in samples]),
                        median([r.bytes for (r, _) in samples]), maximum(last, samples),
                    ), '\t'
                )
            )
        end
    end
    return
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
