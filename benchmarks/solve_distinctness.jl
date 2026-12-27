# Run in a separate process. Only this benchmark adds a more specific
# distinct_classes method to HomotopyContinuation. The solver API and task settings stay fixed.
# julia --project=. --startup-file=no -t4 benchmarks/solve_distinctness.jl
# Optional controls: ROUNDS=8 WORKERS=4 CASES=sign14,grid128
using HomotopyContinuation, LinearAlgebra, Serialization
include(joinpath(@__DIR__, "harness", "load_system.jl"))
BLAS.set_num_threads(1)

sweep(cs) = HomotopyContinuation._distinct_classes_sweep(cs)
production(cs) = invoke(HomotopyContinuation.distinct_classes, Tuple{AbstractVector{SolutionCertificate}}, cs)

# Compare the original incremental index too. All endpoints must participate
# in union-find, even repeated roots. A later box can resolve an earlier pair.
function incremental(cs)
    n = length(cs)
    classes = zeros(Int, n)
    unresolved = Tuple{Int, Int}[]
    start = findfirst(is_certified, cs)
    isnothing(start) && return classes, unresolved
    index = HomotopyContinuation._RootIndex(length(cs[start].solution))
    HomotopyContinuation._ensure_scale!(index, cs[start].solution)
    sizehint!(index.bucket_head, n)
    sizehint!(index.bucket_next, n)
    ids = sizehint!(Int[], n)
    nearby = Int[]
    for k in start:n
        c = cs[k]
        is_certified(c) || continue
        classes[k] = k
        wide = HomotopyContinuation._box_proj_radius(index, c.enclosure) > 0.5 / HomotopyContinuation._HASH_INV_CELL
        HomotopyContinuation._gather_candidates!(nearby, index, c.solution, wide)
        for id in nearby
            j = ids[id]
            relation = HomotopyContinuation._certificate_relation(cs[j], c)
            if relation === :same
                HomotopyContinuation.uf_union!(classes, j, k)
            elseif relation === :undecided
                push!(unresolved, (j, k))
            end
        end
        push!(ids, k)
        HomotopyContinuation._link_root!(index, c.solution, wide)
    end
    for id in ids
        classes[id] = HomotopyContinuation.uf_find(classes, id)
    end
    filter!(p -> classes[p[1]] != classes[p[2]], unresolved)
    return classes, unresolved
end

function grid(n, d; coupled = false)
    @var x[1:n]
    eqs = [x[i]^d - 1 for i in 1:n]
    if coupled
        eqs = [eqs[i] + 0.125x[mod1(i + 1, n)] for i in 1:n]
    end
    return System(eqs, x)
end

function cyclic(n)
    @var z[1:n]
    F = [sum(prod(z[mod1(i + j, n)] for j in 0:(k - 1)) for i in 1:n) for k in 1:(n - 1)]
    return System([F; prod(z) - 1], z)
end

function cases()
    return [
        ("small", grid(2, 4), 16), ("cyclic5", cyclic(5), 70),
        ("coupled", grid(8, 2; coupled = true), 256), ("grid32", grid(2, 32), 1024),
        ("sign10", grid(10, 2), 1024), ("sign12", grid(12, 2), 4096),
        ("grid128", grid(2, 128), 16384), ("sign14", grid(14, 2), 16384),
        ("grid256", grid(2, 256), 65536), ("sign16", grid(16, 2), 65536),
    ]
end

function same_results(ref, r)
    @assert (is_complete(ref), ref.conflicts, ref.unsure) == (is_complete(r), r.conflicts, r.unsure)
    a, b = ref.certification, r.certification
    @assert a.classes == b.classes && a.undecided == b.undecided
    @assert length(ref.records) == length(r.records)
    @assert all(zip(a.certificates, b.certificates)) do (x, y)
        (is_certified(x), HomotopyContinuation.is_real(x), x.precision) == (is_certified(y), HomotopyContinuation.is_real(y), y.precision)
    end
    return @assert all(zip(ref.records, r.records)) do (x, y)
        (x.start, x.status, x.kind) == (y.start, y.status, y.kind) &&
            (isequal(x.x, y.x) || isapprox(x.x, y.x; rtol = 1.0e-12, atol = 1.0e-14))
    end
end

function check_timing(fn, cs, repetitions)
    t = @timed for i in 1:repetitions
        fn(cs)
    end
    return (t.time / repetitions, t.bytes / repetitions)
end

function measure(name, f, expected, workers, methods, rounds)
    HomotopyContinuation._bench_index[] = sweep
    ref = f(workers)
    C = ref.certification
    cs = certificates(C)
    if !isnothing(expected)
        @assert is_complete(ref) && distinctness_proven(C)
        @assert ndistinct_certified(C) == ncertified(C) == expected
    end
    baseline = sweep(cs)
    iters = clamp(cld(16384, length(cs)), 1, 1000)
    println(
        join(
            (
                "case", name, workers, length(ref.records), nregular(ref), ncertified(C),
                ndistinct_certified(C), is_complete(ref), distinctness_proven(C),
            ), ","
        )
    )
    for (method, fn) in methods
        HomotopyContinuation._bench_index[] = fn
        @assert baseline == fn(cs)
        check_timing(fn, cs, iters)
        warm = f(workers)
        same_results(ref, warm)
        println(join(("retained", name, workers, method, Base.summarysize(warm)), ","))
        flush(stdout)
    end
    GC.gc()
    for i in 1:rounds
        for (method, fn) in (isodd(i) ? methods : reverse(methods))
            HomotopyContinuation._bench_index[] = fn
            GC.gc(false)
            lo = time_ns()
            t = @timed f(workers)
            hi = time_ns()
            same_results(ref, t.value)
            println(
                join(
                    (
                        "solve", name, workers, method, i, t.time, t.bytes, t.gctime,
                        t.compile_time, t.value.seconds[:certify], lo, hi,
                    ), ","
                )
            )
            flush(stdout)
        end
    end
    # Compare exactly the same proof objects outside the full solve timings.
    for i in 1:10
        for (method, fn) in (isodd(i) ? methods : reverse(methods))
            s, b = check_timing(fn, cs, iters)
            println(join(("check", name, workers, method, i, s, b), ","))
        end
    end
    flush(stdout)
    HomotopyContinuation._bench_index[] = sweep
    return nothing
end

function run_comparison()
    rounds = parse(Int, get(ENV, "ROUNDS", "8"))
    workers = parse.(Int, split(get(ENV, "WORKERS", string(Threads.nthreads(:default))), ','))
    selected = split(get(ENV, "CASES", ""), ','; keepempty = false)
    methods = [(:sweep, sweep), (:incremental, incremental), (:production, production)]
    get(ENV, "SKIP_INCREMENTAL", "0") == "1" && deleteat!(methods, 2)
    for (name, F, n) in cases(), w in workers
        isempty(selected) || name in selected || continue
        measure(name, k -> solve(F; seed = 17, workers = k, progress = false), n, w, methods, rounds)
    end
    # These optional parameter solves use the same local cache as profile_stages.jl.
    for name in ("fano_quintic_lines_g1", "steiner_conics_real_g2", "cyclooctane")
        name in selected || continue
        data = deserialize(joinpath(@__DIR__, "cache", name * ".jls"))
        F = build_system(load_system(data.system), Variable, System)
        H = ParameterHomotopy(InterpretedSystem(F), data.p₀, data.p₁)
        for w in workers
            measure(
                name, k -> solve(H, data.start; workers = k, progress = false),
                nothing, w, methods, rounds
            )
        end
    end
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    @eval HomotopyContinuation begin
        const _bench_index = Ref{Function}(_distinct_classes_sweep)
        distinct_classes(c::Vector{SolutionCertificate}) =
            _bench_index[](c)::Tuple{Vector{Int}, Vector{Tuple{Int, Int}}}
    end
    run_comparison()
end
