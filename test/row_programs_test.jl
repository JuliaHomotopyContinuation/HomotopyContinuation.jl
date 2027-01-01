# Taylor coefficients of programs against contour integrals of the same function in 512 bits.
# The reference uses only +, *, / and the elementary functions of Base for BigFloat.
module RowProgramsTest
using HomotopyContinuation, HomotopyContinuation.ModelKit
using LinearAlgebra, Random, Test
using HomotopyContinuation: ComplexDF64, ComplexQD
const MK = HomotopyContinuation.ModelKit
const BigC = Complex{BigFloat}

reference(::typeof(exp), z) = exp(z)
reference(::typeof(expm1), z) = exp(z) - 1
reference(::typeof(log), z) = log(z)
reference(::typeof(log1p), z) = log(1 + z)
reference(::typeof(sqrt), z) = sqrt(z)
reference(::typeof(cbrt), z) = exp(log(z) / 3)
reference(::typeof(sinh), z) = (exp(z) - exp(-z)) / 2
reference(::typeof(cosh), z) = (exp(z) + exp(-z)) / 2
reference(::typeof(tanh), z) = (exp(2z) - 1) / (exp(2z) + 1)
reference(::typeof(sin), z) = -im * reference(sinh, im * z)
reference(::typeof(cos), z) = reference(cosh, im * z)
reference(::typeof(tan), z) = -im * reference(tanh, im * z)
reference(::typeof(atanh), z) = (log(1 + z) - log(1 - z)) / 2
reference(::typeof(atan), z) = -im * reference(atanh, im * z)
reference(::typeof(asinh), z) = log(z + sqrt(z^2 + 1))
reference(::typeof(acosh), z) = log(z + sqrt(z - 1) * sqrt(z + 1))
reference(::typeof(asin), z) = -im * reference(asinh, im * z)
reference(::typeof(acos), z) = big(pi) / 2 - reference(asin, z)
reference(::typeof(^), z, b) = exp(b * log(z))
call(f, args::BigC...) = reference(f, args...)
call(f, z::BigC, b::Rational) = reference(f, z, BigC(b))
call(f, z::BigC, b::Float64) = reference(f, z, BigC(b))
call(f, args...) = f(args...)

const SYSTEMS = [
    "nop" => (3, 0, (x, p) -> [x[1]^5 * x[2] - 2x[3]^2 + 1, (x[1] + x[2])^3 - x[1] * x[2] * x[3], 3x[1] * x[2] * x[3]^4 - x[3]]),
    "poly" => (
        3, 3, (x, p) -> [
            p[1] * x[1]^3 - p[2] * x[1] * x[2] - x[3] + p[3] * x[2]^2,
            (p[1] - p[2]) * x[2]^2 - x[1] * x[3] + (x[1] - x[2]) * (p[3] - x[3]),
            p[3]^2 * x[3]^2 - (p[1] * x[2] - p[2] * x[1]) * x[3] - p[1] * p[2],
        ],
    ),
    "rat" => (
        3, 3, (x, p) -> [
            (x[1] + x[2] + p[1]) / (x[1] + 5) + 1 / (x[2] + 6) + x[3],
            p[2] / (x[3] + p[3] + 7) - x[1] / (x[1] + 5)^2, (p[1] + p[2]) / (p[3] + 5) * x[1] - x[2]^2,
        ],
    ),
    "trans" => (
        3, 3, (x, p) -> [
            call(exp, p[1] * x[1]) + call(sin, x[2] + p[2]) * call(cos, x[3]) - p[3],
            call(sqrt, x[2] + p[1] + 6) - p[2] * x[3]^2 + call(cos, x[2] + p[2]),
            x[1] * x[2] - call(exp, x[3]) * call(sin, x[1]),
        ],
    ),
    "functions" => (
        2, 1, (x, p) -> [
            call(f, (x[1] + x[2] * p[1]) / 8 + 1 // 4)
                for f in (exp, expm1, log, log1p, sqrt, cbrt, sin, cos, tan, sinh, cosh, tanh, asin, acos, atan, asinh, atanh)
        ],
    ),
    "acosh" => (2, 1, (x, p) -> [call(acosh, x[1] / 8 + 3 // 1 + p[1] * x[2] / 8)]),
    "powers" => (
        2, 1, (x, p) -> [
            call(^, x[1] + 4, 5 // 2), call(^, x[1] + 4, -3 // 2), call(^, x[2] + 4, 0.3),
            call(^, x[2] + 4, x[1]), call(^, x[1] * p[1] + 4, p[1]), call(^, p[1] + 4, 7 // 3) * x[1],
            (x[1] + 3)^-3 * x[2],
        ],
    ),
]
# Rows 1, 2, ... of `X` and `P` are the Taylor coefficients.
function contour(f, X::Matrix, P::Matrix, order::Int)
    return setprecision(BigFloat, 512) do
        r, n = big(2.0)^-28, 16
        at(A, s) = [sum(BigC(A[k, j]) * s^(k - 1) for k in axes(A, 1); init = zero(BigC)) for j in axes(A, 2)]
        points = [r * cis(2 * big(pi) * j / n) for j in 0:(n - 1)]
        values = [f(at(X, s), at(P, s)) for s in points]
        [sum(values[j][i] / points[j]^k for j in 1:n) / n for k in 0:order, i in eachindex(values[1])]
    end
end
# Largest error of a coefficient, relative to max(1, |coefficient|).
gap(u, ref) = Float64(maximum(abs(BigC(a) - b) / max(1, abs(b)) for (a, b) in zip(u, ref); init = big(0.0)))
gap(u::AbstractArray{<:MK.ComplexVec}, ref) = maximum(gap([MK.lane(a, w) for a in u], ref[w]) for w in eachindex(ref))

const TOLERANCE = Dict(ComplexF64 => 1.0e-13, MK.ComplexVec8 => 1.0e-13, ComplexDF64 => 1.0e-28, ComplexQD => 1.0e-58)
pack(::Type{T}, samples) where {T} = T.(samples[1])
pack(::Type{MK.ComplexVec8}, samples) = [MK._pack_cvec(ntuple(w -> samples[w][i], 8)) for i in CartesianIndices(samples[1])]

function errors(name, n, np, f, ::Type{T}, rng) where {T}
    @var x[1:n] p[1:np]
    F = InterpretedSystem(System(f(x, p), x, p))
    m = size(F, 1)
    lanes = T <: MK.ComplexVec ? 8 : 1
    worst = Dict{String, Float64}()
    note!(mode, e) = (worst[mode] = max(get(worst, mode, 0.0), isnan(e) ? Inf : e))
    ref(Xs, Ps, order, rows) = (r = [contour(f, X, P, order)[rows, :] for (X, P) in zip(Xs, Ps)]; lanes == 1 ? r[1] : r)
    for rep in 1:3, rows in (np == 0 ? (0,) : (1, 2, 4))
        Xs = [randn(rng, ComplexF64, 5, n) for _ in 1:lanes]
        Ps = [randn(rng, ComplexF64, max(rows, 1), np) for _ in 1:lanes]
        slope = Ps[1][min(2, end), :]
        rows == 2 && foreach(P -> P[2, :] .= slope, Ps)
        X, P = pack(T, Xs), pack(T, Ps)
        q = rows == 0 ? nothing : rows == 1 ? vec(P) : TaylorVector{rows}(P)
        kind = ("no parameters", "constant", "chord", "", "curved")[rows + 1]
        zero_top(K) = [vcat(A[1:K, :], zeros(ComplexF64, 1, n)) for A in Xs]
        refs = [ref(zero_top(K), Ps, K, :) for K in 1:3]
        top(K) = lanes == 1 ? refs[K][K + 1, :] : [r[K + 1, :] for r in refs[K]]
        full(K) = lanes == 1 ? refs[K] : refs[K]
        tx = (TaylorVector{1}(X), TaylorVector{2}(X), TaylorVector{3}(X))
        tx = ntuple(k -> TaylorVector{k}(X[1:k, :]), 3)
        u, U = Vector{T}(undef, m), TaylorVector{4}(T, m)
        for repeats in 1:2
            for K in 1:3, _ in 1:repeats
                taylor!(u, Val(K), F, tx[K], q; incremental = K > 1)
                note!("$kind passes x$repeats", gap(u, top(K)))
            end
        end
        for K in 1:3
            taylor!(U, Val(K), F, tx[K], q; incremental = K > 1)
            note!("$kind passes, all rows", gap(U.data[1:(K + 1), :], full(K)))
        end
        for K in (3, 1, 2)
            taylor!(u, Val(K), F, tx[K], q)
            note!("$kind one call", gap(u, top(K)))
        end
        S = TaylorVector{5}(T, m)
        taylor!(S, Val(4), F, TaylorVector{5}(X), q)
        note!("$kind series", gap(S.data, ref(Xs, Ps, 4, :)))
        if T <: MK.ComplexVec && rows == 2
            W = MK._predictor_tape(F.cache, T)
            for K in 1:3
                chord!(u, K, W, X[1:K, :], P[1, :], slope, (UInt(5), rep), K > 1)
                note!("chord batch passes", gap(u, top(K)))
            end
        end
    end
    return worst
end
chord!(u, K, W, X, p0, slope, tag, incremental) =
    MK.execute_linear_predictor!(u, K, W, X, p0, slope, tag, incremental)

function run_tests()
    for (name, (n, np, f)) in SYSTEMS, T in (ComplexF64, MK.ComplexVec8, ComplexDF64, ComplexQD)
        worst = try
            errors(name, n, np, f, T, Random.Xoshiro(731))
        catch e
            Dict("ERROR " * first(sprint(showerror, e), 200) => Inf)
        end
        @testset "$name $T" begin
            @test all(<=(TOLERANCE[T]), values(worst))
        end
    end
    return
end

# Different calls that share a tape do not see each other's coefficients.
function interleaved()
    @var x[1:2] p[1:1]
    F = InterpretedSystem(System([x[1]^3 * x[2] + p[1], exp(x[1]) - p[1] * x[2]], x, p))
    rng = Random.Xoshiro(5)
    X, P = randn(rng, ComplexF64, 5, 2), randn(rng, ComplexF64, 4, 1)
    tx = ntuple(k -> TaylorVector{k}(X[1:k, :]), 3)
    a, b, U = zeros(ComplexF64, 2), zeros(ComplexF64, 2), TaylorVector{5}(ComplexF64, 2)
    taylor!(a, Val(1), F, tx[1], TaylorVector{4}(P))
    taylor!(U, Val(4), F, TaylorVector{5}(X), TaylorVector{4}(P))
    taylor!(a, Val(2), F, tx[2], TaylorVector{4}(P); incremental = true)
    taylor!(b, Val(2), F, tx[2], TaylorVector{4}(P))
    return @test a ≈ b rtol = 1.0e-14
end

function exponent_zero()
    @var x
    seq = MK.instruction_sequence(System([x^7 + x], [x]))
    k = findfirst(i -> i.op === MK.OP_POW_INT, seq.instructions)
    @test k !== nothing
    i = seq.instructions[k]
    seq.instructions[k] = MK.Instruction((i.input[1], Int32(0), i.input[3], i.input[4]), i.op, i.output)
    U = TaylorVector{5}(ComplexF64, 1)
    MK.execute_taylor!(U, Val(4), MK.TaylorTape{ComplexF64}(seq), TaylorVector{2}(ComplexF64[0.0; 1.0;;]), nothing, nothing)
    return @test U.data ≈ ComplexF64[1, 1, 0, 0, 0]
end

# Constant exponents that are not constants of the program: x^p at x = 0 has the coefficients
# of the program with the number in place of p.
function zero_base(::Type{T}) where {T}
    @var x[1:3] p[1:3]
    f(x, a, b, c) = [x[1]^a * x[2] + x[1], (x[1] * x[2])^(b + 1) - x[2]^a, (x[1] + x[3])^c + c * x[2], x[1]^x[3] * x[2]]
    F = InterpretedSystem(System(f(x, p...), x, p))
    G = InterpretedSystem(System([f(x, 3, 1, 5 // 2)[1:3]; x[1]^2 * x[2]], x))
    lanes = T <: MK.ComplexVec ? 8 : 1
    rng = Random.Xoshiro(17)
    Xs = [randn(rng, ComplexF64, 4, 3) for _ in 1:lanes]
    for (w, X) in enumerate(Xs)
        isodd(w) && (X[1, 1] = 0)
        X[:, 3] .= (2, 0, 0, 0)
        w == 3 && (X[:, 1] .= 0)
    end
    same(a, b) = gap(a, lanes == 1 ? BigC.(b) : [[BigC(MK.lane(v, w)) for v in b] for w in 1:lanes]) <= TOLERANCE[T]
    X, q = pack(T, Xs), T.(ComplexF64[3, 1, 2.5])
    chord = TaylorVector{2}(vcat(permutedims(q), zeros(T, 1, 3)))
    u, v, U, V = Vector{T}(undef, 4), Vector{T}(undef, 4), Matrix{T}(undef, 4, 3), Matrix{T}(undef, 4, 3)
    evaluate!(u, F, X[1, :], q)
    evaluate!(v, G, X[1, :])
    @test same(u, v)
    ModelKit.jacobian!(U, F, X[1, :], q)
    ModelKit.jacobian!(V, G, X[1, :])
    @test same(U[:, 1:2], V[:, 1:2])
    for parameters in (q, chord)
        for K in 1:3
            tx = TaylorVector{K}(X[1:K, :])
            taylor!(u, Val(K), F, tx, parameters; incremental = K > 1)
            taylor!(v, Val(K), G, tx; incremental = K > 1)
            @test same(u, v)
            R, S = TaylorVector{4}(T, 4), TaylorVector{4}(T, 4)
            taylor!(R, Val(K), F, tx, parameters)
            taylor!(S, Val(K), G, tx)
            @test same(R.data[1:(K + 1), :], S.data[1:(K + 1), :])
        end
        R, S = TaylorVector{4}(T, 4), TaylorVector{4}(T, 4)
        taylor!(R, Val(3), F, TaylorVector{4}(X), parameters)
        taylor!(S, Val(3), G, TaylorVector{4}(X))
        @test same(R.data, S.data)
    end
    if T <: MK.ComplexVec
        W = MK._predictor_tape(F.cache, T)
        for K in 1:3
            chord!(u, K, W, X[1:K, :], q, zeros(ComplexF64, 3), (UInt(7), 1), K > 1)
            taylor!(v, Val(K), G, TaylorVector{K}(X[1:K, :]); incremental = K > 1)
            @test same(u, v)
        end
    end
    # the exponent moves: the coefficients are singular again
    chord.data[2, 1] = one(T)
    taylor!(u, Val(1), F, TaylorVector{1}(X[1:1, :]), chord)
    return @test !isfinite(lanes == 1 ? abs(ComplexF64(u[1])) : abs(MK.lane(u[1], 1)))
end

@testset "Taylor coefficients" begin
    run_tests()
    exponent_zero()
    interleaved()
    @testset "zero base $T" for T in (ComplexF64, MK.ComplexVec8, ComplexDF64, ComplexQD)
        zero_base(T)
    end
end
end
