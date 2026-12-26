# julia --project=. -t4 benchmarks/certification_scale.jl
# All roots have first coordinate 1. Repeat the input in reverse order so
# most duplicates arrive after the representative has left the memory cache.
using HomotopyContinuation

function grid(n)
    @var x[1:n] y
    F = System([y - 1; [xi^2 - 1 for xi in x]], [y; x])
    P = [ComplexF64[1; [isodd(k >> i) ? 1 : -1 for i in 0:(n - 1)]] for k in 0:(2^n - 1)]
    return F, P
end

function insert_all(F, cs)
    d = DistinctCertifiedSolutions(F)
    for c in cs
        HomotopyContinuation._insert_certificate!(d, c)
    end
    @assert distinctness_proven(d)
    return d
end

function compare(n)
    F, P = grid(n)
    xs = [P; reverse(P)]
    w = Threads.nthreads(:default)
    batch = @timed certify(F, xs; workers = w)
    streamed = @timed certify(F, xs; workers = w, summary = true, batch_size = 128)
    for C in (batch.value, streamed.value)
        @assert distinctness_proven(C) && ndistinct_certified(C) == length(P)
        @assert ncertified(C) == length(xs)
    end
    s = streamed.value
    t = @timed insert_all(F, certificates(batch.value))
    @assert length(t.value) == nduplicates(t.value) == length(P)
    println(
        (;
            roots = length(P), workers = w, batch_seconds = batch.time,
            summary_seconds = streamed.time, insertion_seconds = t.time,
            batch_result_bytes = Base.summarysize(batch.value), summary_result_bytes = Base.summarysize(s),
            s.spilled, s.file_bytes,
        )
    )
    return flush(stdout)
end

function witness(n, workers)
    F, P = grid(n)
    L = LinearSubspace(zeros(0, n + 1), Float64[])
    W = witness_set(F, L, P; workers)
    D = NumericalIrreducibleDecomposition(F, [W], WitnessSet[], NamedTuple[], UInt64(17))
    A = decompose(D; workers, progress = false)
    @assert length(A.components) == length(P)
    @assert all(w -> ndistinct_certified(certification(w)) == 1, A.components)
    return degree(W)
end

compare(4)
for n in (10, 12, 14)
    compare(n)
end
for workers in unique([1, Threads.nthreads(:default)])
    witness(4, workers)
    t = @timed witness(10, workers)
    println((; witnesses = t.value, workers, seconds = t.time, allocated = t.bytes))
end
