# julia --startup-file=no --threads=1 --project=. benchmarks/nag/membership.jl
using HomotopyContinuation, LinearAlgebra, Random

const C = ComplexF64
const HC = HomotopyContinuation
const CASES = (
    :parabola, :line, :twisted, :two_parabolas, :two_lines,
    :projective, :quartic, :octic, :nonic, :expanded,
)

function membership_cases(name)
    @var x y z
    ts = [(2i - 65) / 128 for i in 1:64]
    L = LinearSubspace([0 1], [1])
    other = Vector{C}[]
    if name in (:line, :two_lines)
        f = y - x - 1
        if name == :two_lines
            f *= y - x - 3
            other = [C[t, t + 3] for t in ts]
        end
        F = System([f], [x, y])
        starts = [C[0, 1]]
        on = [C[t, t + 1] for t in ts]
        off = [C[t, t + 2] for t in ts]
    elseif name == :twisted
        F = System([y - x^2, z - x * y], [x, y, z])
        L = LinearSubspace([0 0 1], [1])
        starts = [C[a, a^2, 1] for a in (cispi(2k / 3) for k in 0:2)]
        on = [C[t, t^2, t^3] for t in ts]
        off = [C[t, t^2, t^3 + 1] for t in ts]
    elseif name == :projective
        F = System([x^2 - y * z], [x, y, z])
        L = LinearSubspace([0 1 -1])
        starts = [C[-1, 1, 1], C[1, 1, 1]]
        scales = C[1, -2, im, 1 + im]
        on = [scales[mod1(i, 4)] .* C[t, t^2, 1] for (i, t) in enumerate(ts)]
        off = [scales[mod1(i, 4)] .* C[t, t^2 + 1, 1] for (i, t) in enumerate(ts)]
    else
        d = name == :nonic ? 9 : name == :octic ? 8 : name == :quartic ? 4 : 2
        f = y - x^d
        if name in (:two_parabolas, :expanded)
            # Same variety and witnesses. The expanded form requires tracking.
            f = name == :expanded ? y^2 - 2x^2 * y + x^4 - 2y + 2x^2 : f * (f - 2)
            other = [C[t, t^2 + 2] for t in ts]
        end
        F = System([f], [x, y])
        starts = d == 2 ? [C[-1, 1], C[1, 1]] : [C[cispi(2k / d), 1] for k in 0:(d - 1)]
        on = [C[t, t^d] for t in ts]
        off = [C[t, t^d + 1] for t in ts]
    end
    W = WitnessSet(fixed(F), L, starts; projective = name == :projective)
    @assert degree(W) == length(starts) && dim(W) == 1
    @assert length(unique(on)) == 64
    @assert all(q -> norm(F(q), Inf) < 1.0e-10, vcat(starts, on, other))
    @assert all(q -> norm(F(q), Inf) > 0.9, off)
    (; A, b) = HC.extrinsic(L)
    @assert all(q -> norm(A * q - b, Inf) > 1.0e-6, on)
    known = [copy(starts[mod1(i, length(starts))]) for i in 1:64]
    mixed = [isodd(i) ? on[i] : isempty(other) || i % 4 == 0 ? off[i] : other[i] for i in 1:64]
    cases = [
        (:on, on, fill(true, 64)), (:off, off, fill(false, 64)),
        (:mixed, mixed, isodd.(1:64)), (:known, known, fill(true, 64)),
    ]
    isempty(other) || push!(cases, (:other, other, fill(false, 64)))
    return W, cases
end

function measure(name)
    W, cases = membership_cases(name)
    for (mode, points, expected) in cases
        for run in -2:15
            run == 1 && GC.gc(false)
            Random.seed!(1992000 + run)
            r = @timed membership(points, W; threading = false, show_progress = false)
            @assert isequal(r.value, expected) (name, mode, run, r.value)
            run > 0 || continue
            println(
                join(
                    (
                        name, mode, run, r.time, r.bytes, r.gctime, r.compile_time,
                        count(isequal(true), r.value), count(isequal(false), r.value),
                    ), '\t'
                )
            )
        end
    end
    return flush(stdout)
end

BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
@info "Membership benchmark" julia = VERSION package = Base.pkgversion(HC) source = pathof(HC)
println("case\tmode\trun\tseconds\tbytes\tgc_seconds\tcompile_seconds\ttrue\tfalse")
for name in CASES
    Random.seed!(17)
    measure(name)
end
