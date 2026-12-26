# julia --project=. --startup-file=no benchmarks/factorization_dispatch.jl
# Keep the numerical kernel fixed. Change only how the tracker selects it.
using HomotopyContinuation, LinearAlgebra, Statistics

function first_solve()
    @var x y a b
    H = ParameterHomotopy(System([x^2 - a, y^2 - b], [x, y], [a, b]), [1, 1], [4, 9])
    starts = [ComplexF64[u, v] for u in (-1, 1) for v in (-1, 1)]
    for pass in 1:2
        t = @timed Base.invokelatest(solve, H, starts; options = TrackerOptions(), workers = 2)
        xs = solutions(t.value)
        @assert length(xs) == 4 && all(z -> any(x -> x ≈ z, xs), ([2u, 3v] for u in (-1, 1) for v in (-1, 1)))
        println((; pass, seconds = t.time, compile_s = get(t, :compile_time, missing), bytes = t.bytes))
    end
    return
end

# Use separate Julia processes to detect invalidation of the default solver
# when an extension adds methods without enabling its tag.
if ARGS == ["default"]
    first_solve()
    exit()
end

struct SplitTag end

function HomotopyContinuation.factorization_workspace(tag::SplitTag, H, default)
    isnothing(default.split) && return nothing
    return HomotopyContinuation.FactorizationWorkspace(tag, default, default.split)
end

HomotopyContinuation.factorize_jacobian!(w::HomotopyContinuation.FactorizationWorkspace{SplitTag}, J) =
    HomotopyContinuation.factorize!(w.factors, J)

function kernel!(T, A, b, x, n)
    for _ in 1:n
        HomotopyContinuation.factorize!(T.LU, A)
        issuccess(T.LU) || error("singular matrix")
        ldiv!(x, T.LU, b)
        ldiv!(x, T.LU, b)
    end
    return x
end

function paths(T, start, n)
    for _ in 1:n
        r = track(T, start)
        @assert is_success(r)
    end
    return
end

function warm(T, start)
    A = ComplexF64[1.2 + im 0.1; -0.5im 3.2]
    x = similar(start)
    @assert kernel!(T, A, start, x, 1) ≈ A \ start
    paths(T, start, 1)
    n, m = 100_000, 2_000
    kernel_bytes = (@allocated kernel!(T, A, start, x, n)) / n
    path_bytes = (@allocated paths(T, start, m)) / m
    kernel_ns = median([(@elapsed kernel!(T, A, start, x, n)) * 1.0e9 / n for _ in 1:9])
    path_us = median([(@elapsed paths(T, start, m)) * 1.0e6 / m for _ in 1:9])
    return (; kernel_ns, kernel_bytes, path_us, path_bytes)
end

function compare()
    @var x y a b
    F = System([x^2 - a, y^2 - b], [x, y], [a, b])
    H = ParameterHomotopy(F, [1, 1], [4, 9])
    start = ComplexF64[1, 1]
    normal = TrackerOptions()
    tagged = TrackerOptions(factorization = SplitTag())
    reference = nothing
    for (name, opts) in ((:default, normal), (:tag, tagged), (:same_tag, tagged), (:default_again, normal))
        # Defer dispatch until the timer starts. The warm measurements call
        # the same methods directly and exclude compilation of the harness.
        init = @timed Base.invokelatest(Tracker, H, opts, false)
        T = init.value
        first = @timed Base.invokelatest(track, T, start)
        @assert is_success(first.value) && first.value.x ≈ [2, 3]
        isnothing(reference) && (reference = first.value.x)
        @assert first.value.x == reference
        @assert isconcretetype(fieldtype(typeof(T), :LU))
        @assert (T.LU isa HomotopyContinuation.FactorizationWorkspace{SplitTag}) == (opts === tagged)
        println(
            (;
                name, setup_s = init.time, first_path_s = first.time,
                setup_compile_s = get(init, :compile_time, missing),
                path_compile_s = get(first, :compile_time, missing),
                warm(T, start)...,
            )
        )
    end
    return
end

if ARGS == ["unused"]
    first_solve()
else
    compare()
end
