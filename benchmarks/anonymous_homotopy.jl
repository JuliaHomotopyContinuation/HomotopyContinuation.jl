# julia --project=. --threads=1 benchmarks/anonymous_homotopy.jl
# Add --trace-compile=stderr to inspect the specializations of track.
module AnonymousTrackerBenchmark

using HomotopyContinuation, Statistics
const HC = HomotopyContinuation

# H(x,c) = x² - a(c), with affine a. The callback gives a and its slope.
struct Quadratic{F} <: HC.AbstractSolverHomotopy
    coefficient::F
end
Base.size(::Quadratic) = (1, 1)
HC.make_segment(::Quadratic) = HC.make_chord_segment()

function HC.homotopy_eval!(u::Vector{E}, H::Quadratic, S, x, at, B) where {E}
    c, _, _ = HC._chord_c_omc_dc(E, S, at)
    u[1] = x[1]^2 - first(H.coefficient(c))
    return nothing
end
function HC.homotopy_eval_and_jac!(u, J, H::Quadratic, S, x, at, B)
    HC.homotopy_eval!(u, H, S, x, at, B)
    J[1, 1] = 2x[1]
    return nothing
end
HC.homotopy_prepare_taylor!(::Quadratic, S, at, B) = nothing
function HC.homotopy_taylor!(
        u::Vector{E}, ::Val{K}, H::Quadratic, S, tx, at, B;
        incremental = false
    ) where {E, K}
    c, _, dc = HC._chord_c_omc_dc(E, S, at)
    u[1] = K == 1 ? -last(H.coefficient(c)) * dc :
        K == 2 ? tx[1, 2]^2 : 2tx[1, 2] * tx[1, 3]
    return nothing
end

function sample(T, x, root)
    t = @timed track(T, x)
    @assert is_success(t.value) && only(solution(t.value)) ≈ root
    return t
end

function measure(@nospecialize(H), root, label)
    x = ComplexF64[1]
    # Include compilation of the constructor and the first track in the timers.
    setup = @timed Base.invokelatest(Tracker, H)
    T = setup.value
    first = @timed Base.invokelatest(track, T, x)
    @assert is_success(first.value) && only(solution(first.value)) ≈ root
    times = [sample(T, x, root) for _ in 1:1000]
    println(
        join(
            (
                label, 1.0e3 * setup.time, 1.0e3 * first.time, 1.0e3 * first.compile_time,
                1.0e6 * median(t.time for t in times), median(t.bytes for t in times),
                first.value.accepted_steps, first.value.rejected_steps,
            ), '\t'
        )
    )
    return T, first.value
end

function main()
    a = Quadratic(c -> (4 - 3c, -3))
    b = Quadratic(c -> (9 - 8c, -8))
    @assert typeof(a) !== typeof(b)
    println("type\tsetup_ms\tfirst_ms\tfirst_compile_ms\twarm_us\tbytes\taccepted\trejected")
    A, u = measure(HC.AnonymousHomotopy(a), 2, "shared-a")
    B, v = measure(HC.AnonymousHomotopy(b), 3, "shared-b")
    @assert typeof(A) === typeof(B)
    C, w = measure(a, 2, "direct-a")
    D, z = measure(b, 3, "direct-b")
    @assert typeof(C) !== typeof(D)
    for (r, s) in ((u, w), (v, z))
        @assert solution(r) == solution(s) && r.accepted_steps == s.accepted_steps &&
            r.rejected_steps == s.rejected_steps
    end
    return
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
end
