# julia --threads=1 --project=. benchmarks/harness/simd_slp.jl > simd.tsv
# Compare the interpreter at a fixed width. Time one residual, one joint
# evaluation with Jacobian, and all three curved predictor passes separately.
include("monodromy_single_thread.jl")
const MK = HomotopyContinuation.ModelKit

function ns_per_call(f::F, n) where {F}
    t = time_ns()
    for _ = 1:n
        f()
    end
    (time_ns() - t) / n
end

function time_pair(ref::F, new::G) where {F,G}
    ref()
    new()
    n = clamp(round(Int, 1e6 / min(ns_per_call(ref, 30), ns_per_call(new, 30))), 10, 100000)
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
    sort!(tr)[6], sort!(tn)[6]
end

sample(rng, ::Type{ComplexF64}) = randn(rng, ComplexF64)
sample(rng, ::Type{MK.ComplexVec{N}}) where {N} =
    MK._pack_cvec(ntuple(_ -> randn(rng, ComplexF64), Val(N)))

function predictor!(u, t, xs, p)
    MK._arc_predict!(u, t, Val(1), xs[1], p)
    MK._arc_predict!(u, t, Val(2), xs[2], p)
    MK._arc_predict!(u, t, Val(3), xs[3], p)
end

function previous!(u, t, xs, p)
    MK.execute_taylor!(u, Val(1), t, xs[1], nothing, p)
    MK.execute_taylor!(u, Val(2), t, xs[2], nothing, p; incremental = true)
    MK.execute_taylor!(u, Val(3), t, xs[3], nothing, p; incremental = true)
end

# The unfused tape may group summands differently. The same fused tape
# must produce exactly the same components at all widths.
relative_error(a::ComplexF64, b) = abs(a - b) / max(1.0, abs(a), abs(b))
relative_error(a::MK.ComplexVec{W}, b) where {W} =
    maximum(j -> relative_error(MK.lane(a, j), MK.lane(b, j)), 1:W)

function check_lanes(f, X, P, residual::Vector{MK.ComplexVec{W}}, J, coefficients, trial) where {W}
    t = MK.tapes(f.cache, Vector{ComplexF64})
    Y = TaylorVector{4}(ComplexF64, length(X))
    Q = TaylorVector{4}(ComplexF64, length(P))
    v = zeros(ComplexF64, length(residual))
    D = zeros(ComplexF64, size(J))
    # Exercise the compact predictor used during tracking. Lanes share
    # a chord slope, but each lane has its own point on the chord.
    linear = ntuple(_ -> similar(residual), 3)
    pred = MK._predictor_tape(f.cache, MK.ComplexVec{W})
    p0, slope = P.data[1, :], MK.lane.(P.data[2, :], 1)
    for k in 1:3
        MK.execute_linear_predictor_fast!(linear[k], Val(k), pred,
            TaylorVector{k}(X), p0, slope, (objectid(P.data), trial), k > 1)
    end
    for j in 1:W
        Y.data .= MK.lane.(X.data, j)
        Q.data .= MK.lane.(P.data, j)
        y, q = Y.data[1, :], Q.data[1, :]
        MK.execute!(v, t.eval, y, q)
        @assert isequal(v, MK.lane.(residual, j))
        MK.execute!(v, D, t.jac, y, q)
        @assert isequal(D, MK.lane.(J, j))
        params = TaylorVector{2}(permutedims(hcat(q, slope)))
        for k = 1:3
            MK._arc_predict!(v, t, Val(k), TaylorVector{k}(Y), Q)
            @assert isequal(v, MK.lane.(coefficients[k], j))
            MK.taylor!(v, Val(k), f, TaylorVector{k}(Y), params;
                incremental = k > 1)
            @assert isequal(v, MK.lane.(linear[k], j))
        end
    end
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
    U = zeros(T, m, n)
    coefficients = ntuple(_ -> similar(u), 3)
    for trial = 1:12
        for a in (X.data, P.data), j in eachindex(a)
            a[j] = sample(rng, T)
        end
        x .= X.data[1, :]
        p .= P.data[1, :]
        MK.execute!(u, t.eval, x, p)
        MK.execute!(v, ref, x, p)
        @assert maximum(relative_error.(u, v)) <= 1e-12
        residual = copy(u)
        MK.execute!(u, U, t.jac, x, p)
        for k = 1:3
            MK._arc_predict!(u, t, Val(k), xs[k], P)
            MK.execute_taylor!(v, Val(k), tape, xs[k], nothing, P; incremental = k > 1)
            @assert isequal(u, v)
            copyto!(coefficients[k], u)
        end
        width == 1 || check_lanes(f, X, P, residual, U, coefficients, trial)
    end
    @assert @allocated(predictor!(u, t, xs, P)) == 0
    GC.gc()
    tr, tn = time_pair(() -> MK.execute!(v, ref, x, p),
        () -> MK.execute!(u, t.eval, x, p))
    # No extra work between repetitions. These are warm parameter stages.
    jac = () -> MK.execute!(u, U, t.jac, x, p)
    jac()
    tj = first(time_pair(jac, jac))
    tt, ta = time_pair(() -> previous!(v, tape, xs, P), () -> predictor!(u, t, xs, P))
    @assert isequal(u, v)
    println(join((i, basename(first(MONODROMY_CASES[i])), width, m, n, length(p),
        length(t.eval.sequence.instructions) - 1, length(t.arc.high) - 1,
        tr, tn, tj, tt, ta), '\t'))
    flush(stdout)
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
end
main()
