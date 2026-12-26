# julia --threads=1 --project=. benchmarks/harness/simd_slp.jl > simd.tsv
# Compare the interpreter at a fixed width. Time one residual, one joint
# evaluation with Jacobian, and all three curved predictor passes separately.
include("monodromy_single_thread.jl")
const MK = HomotopyContinuation.ModelKit

function ns_per_call(f::F, n) where {F}
    t = time_ns()
    for _ in 1:n
        f()
    end
    return (time_ns() - t) / n
end

function time_pair(ref::F, new::G) where {F, G}
    ref()
    new()
    n = clamp(round(Int, 1.0e6 / min(ns_per_call(ref, 30), ns_per_call(new, 30))), 10, 100000)
    tr, tn = zeros(11), zeros(11)
    for i in eachindex(tr)
        if isodd(i)
            tr[i] = ns_per_call(ref, n)
            tn[i] = ns_per_call(new, n)
        else
            tn[i] = ns_per_call(new, n)
            tr[i] = ns_per_call(ref, n)
        end
    end
    return sort!(tr)[6], sort!(tn)[6]
end

sample(rng, ::Type{ComplexF64}) = randn(rng, ComplexF64)
sample(rng, ::Type{MK.ComplexVec{N}}) where {N} =
    MK._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), Val(N)))

function predictor!(u, t, xs, p)
    MK._arc_predict!(u, t, Val(1), xs[1], p)
    MK._arc_predict!(u, t, Val(2), xs[2], p)
    return MK._arc_predict!(u, t, Val(3), xs[3], p)
end

function previous!(u, t, xs, p)
    MK.execute_taylor!(u, Val(1), t, xs[1], nothing, p)
    MK.execute_taylor!(u, Val(2), t, xs[2], nothing, p; incremental = true)
    return MK.execute_taylor!(u, Val(3), t, xs[3], nothing, p; incremental = true)
end

function check_and_time(f, ::Type{T}, i) where {T}
    m, n = size(f)
    t = MK.tapes(f.cache, Vector{T})
    ref = MK.interpreter(T, t.eval)
    ref.fused = nothing
    tape = MK.taylor_tape(t)
    rng = Random.Xoshiro(762 + i)
    width = sizeof(T) ÷ sizeof(ComplexF64)
    u, v = zeros(T, m), zeros(T, m)
    x, p = zeros(T, n), zeros(T, nparameters(f))
    X, P = TaylorVector{4}(T, n), TaylorVector{4}(T, length(p))
    xs = (TaylorVector{1}(X), TaylorVector{2}(X), TaylorVector{3}(X))
    for _ in 1:12
        for a in (X.data, P.data), j in eachindex(a)
            a[j] = sample(rng, T)
        end
        x .= X.data[1, :]
        p .= P.data[1, :]
        MK.execute!(u, t.eval, x, p)
        MK.execute!(v, ref, x, p)
        @assert isequal(u, v)
        for k in 1:3
            MK._arc_predict!(u, t, Val(k), xs[k], P)
            MK.execute_taylor!(v, Val(k), tape, xs[k], nothing, P; incremental = k > 1)
            @assert isequal(u, v)
        end
    end
    @assert @allocated(predictor!(u, t, xs, P)) == 0
    U = zeros(T, m, n)
    GC.gc()
    tr, tn = time_pair(
        () -> MK.execute!(v, ref, x, p),
        () -> MK.execute!(u, t.eval, x, p)
    )
    # No extra work between repetitions. These are warm parameter stages.
    jac = () -> MK.execute!(u, U, t.jac, x, p)
    jac()
    tj = first(time_pair(jac, jac))
    tt, ta = time_pair(() -> previous!(v, tape, xs, P), () -> predictor!(u, t, xs, P))
    @assert isequal(u, v)
    println(
        join(
            (
                i, basename(first(MONODROMY_CASES[i])), width, m, n, length(p),
                length(t.eval.sequence.instructions) - 1, length(t.arc.high) - 1,
                tr, tn, tj, tt, ta,
            ), '\t'
        )
    )
    return flush(stdout)
end

function main()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    println("case\tsystem\twidth\tm\tn\tparameters\toperations\thigh_only\tplain_value_ns\tvalue_ns\tjac_ns\tfull_taylor_ns\tpredictor_ns")
    for (i, (path, _)) in enumerate(MONODROMY_CASES)
        f = InterpretedSystem(build_system(load_system(path * ".toml"), Variable, System))
        for T in (ComplexF64, MK.ComplexVec{2}, MK.ComplexVec4, MK.ComplexVec8)
            check_and_time(f, T, i)
        end
    end
    return
end
main()
