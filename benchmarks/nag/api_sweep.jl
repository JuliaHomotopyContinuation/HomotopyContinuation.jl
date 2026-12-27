using HomotopyContinuation, LinearAlgebra, Random

# Report warm, end-to-end public calls. Keep the checks outside the timer.
function measure(label, run, check)
    times = Float64[]
    bytes = Int[]
    for i in -1:9
        Random.seed!(27)
        i == 1 && GC.gc(false)
        r = @timed run()
        @assert check(r.value) label
        i <= 0 && continue
        push!(times, 1.0e3 * r.time)
        push!(bytes, r.bytes)
    end
    return println(label, '\t', round(sort!(times)[5]; digits = 5), '\t', sort!(bytes)[5])
end

function sweep()
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    println("# Julia ", VERSION, ", ", Sys.CPU_NAME, ", ", pathof(HomotopyContinuation))
    println("operation\tmedian_ms\tmedian_bytes")
    @var x y t
    L = LinearSubspace([0 1], [1])
    F = System([y - x^2], [x, y])
    build() = witness_set(F, L, [[-1, 1], [1, 1]])
    W = build()
    measure("witness_set", build, w -> degree(w) == 2 && dim(w) == 1)
    target = LinearSubspace([0 1], [1.5])
    oncurve(p) = abs(p[2] - p[1]^2) < 1.0e-8
    measure(
        "move_slice", () -> move_slice(W, target; seed = 17),
        w -> degree(w) == 2 && all(p -> oncurve(p) && abs(p[2] - 1.5) < 1.0e-8, solutions(w))
    )
    measure("trace_test", () -> trace_test(W; seed = 17), e -> e < 1.0e-6)
    for n in (1, 64, 256)
        measure(
            "sample_points $n", () -> sample_points(W, n; seed = 17),
            ps -> length(ps) == n && all(oncurve, ps)
        )
    end

    qs = [ComplexF64[s, s^2] for s in (-63:2:63) ./ 128]
    measure(
        "tangent_space 64", () -> [tangent_space(F, p) for p in qs],
        ts -> all(zip(ts, qs)) do (T, p)
            size(T) == (2, 1) && abs(T[2] - 2p[1] * T[1]) < 1.0e-10
        end
    )
    points = [isodd(i) ? q : q + [0, 2] for (i, q) in enumerate(qs)]
    for (name, f) in (("factored", (y - x^2) * (y - x^2 - 2)), ("expanded", y^2 - 2x^2 * y + x^4 - 2y + 2x^2))
        G = System([f], [x, y])
        U = witness_set(G, L, [[-1, 1], [1, 1]])
        V = witness_set(G, L, [[-im, 1], [im, 1]])
        D = NumericalIrreducibleDecomposition([U, V])
        correct(hits) = length(hits) == 64 &&
            all(i -> only(hits[i]) === (isodd(i) ? U : V), eachindex(points))
        measure("membership $name scalar 64", () -> [membership(p, D) for p in points], correct)
        measure("membership $name batch 64", () -> membership(points, D), correct)
    end

    PW = pseudo_witness_set(PolynomialMap([t, t^2], [t]); seed = 5)
    mixed = points[1:16]
    measure(
        "pseudo membership 16", () -> membership(mixed, PW; seed = 8),
        answers -> isequal(answers, isodd.(eachindex(mixed)))
    )
    G = System([(y - x^2) * (y - x^2 - 2)], [x, y])
    decomp() = nid(G; method = :u_regeneration, seed = 17, progress = false)
    measure("nid", decomp, D -> degrees(D) == Dict(1 => [2, 2]))
    D = decomp()
    measure("audit", () -> audit(D), report -> report.status === :clean)
    return measure(
        "compare_decompositions", () -> compare_decompositions(D, D; seed = 53),
        r -> r.agree && isempty(r.inconclusive)
    )
end

sweep()
