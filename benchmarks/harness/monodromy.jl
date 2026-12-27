# Hand-rolled monodromy loops through `solve`: p₀ → p_a → p_b → p₀ with random complex
# p_a, p_b, starting from the full solution set at p₀ (benchmarks/cache). Every leg must
# return all N solutions, distinct and certified; after a loop the set must equal the one
# at p₀ (a bijection), and the loop's permutation of it is reported.
#   julia --project=benchmarks benchmarks/harness/monodromy.jl <cache name> [loops = 10] [seed = 1] [evaluator = interpreted]
using HomotopyContinuation, HomotopyContinuation.ModelKit, Serialization, Printf, Random, LinearAlgebra
const ROOT = joinpath(@__DIR__, "..", "..")
include(joinpath(ROOT, "benchmarks/harness/load_system.jl"))
include(joinpath(@__DIR__, "evaluators.jl"))
name = ARGS[1]
loops = parse(Int, get(ARGS, 2, "10"))
rng = MersenneTwister(parse(Int, get(ARGS, 3, "1")))
d = deserialize(joinpath(ROOT, "benchmarks/cache", name * ".jls"))
F = harness_evaluator(get(ARGS, 4, "interpreted"))(build_system(load_system(d.system), Variable, System))
println("tracking evaluator: ", typeof(F))
p₀ = ComplexF64.(d.p₀)
S = [ComplexF64.(x) for x in d.start]
N = length(S)
# HC_EG=none: no endgame; HC_TARGETS=regular|isolated|all (default: regular)
# HC_CHEAP=1: first pass in Float64 only (HC_STEPS, 500 steps), no retracks
TARGETS = Symbol(get(ENV, "HC_TARGETS", "regular"))
EG = get(ENV, "HC_EG", "") == "none" ? nothing : :auto
CHEAP = get(ENV, "HC_CHEAP", "") == "1"
OPTS = CHEAP ? HomotopyContinuation.with_options(HomotopyContinuation.DEFAULT_FIRST_PASS; max_precision = :float64, max_steps = parse(Int, get(ENV, "HC_STEPS", "500"))) : HomotopyContinuation.DEFAULT_FIRST_PASS
RETRACK = CHEAP ? () : HomotopyContinuation.DEFAULT_RETRACK
println("targets ", TARGETS, " endgame ", EG !== nothing, " cheap ", CHEAP, " first pass ", OPTS.max_precision, " max_steps ", OPTS.max_steps)
reld(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))

# index of the solution in Y nearest to x (bucketed by the rounded first coordinates)
function matcher(Y)
    key(x) = (round(Int, 1.0e3 * real(x[1]) / max(1, abs(x[1]))), round(Int, 1.0e3 * imag(x[1]) / max(1, abs(x[1]))))
    B = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (j, y) in enumerate(Y)
        push!(get!(B, key(y), Int[]), j)
    end
    return x -> begin
        best, bj = Inf, 0
        k = key(x)
        for a in -1:1, b in -1:1, j in get(B, (k[1] + a, k[2] + b), Int[])
            e = reld(x, Y[j]); e < best && ((best, bj) = (e, j))
        end
        (bj, best)
    end
end

@printf("%s: N = %d, %d parameters, %d variables, %d loops\n", name, N, length(p₀), length(S[1]), loops)
ONESHOT = get(ENV, "HC_ONESHOT", "") == "1"
NW = Threads.nthreads()
S_mon = ONESHOT ? nothing : Solver(
        F; start_parameters = p₀, target_parameters = p₀ .+ 0.01,
        targets = TARGETS, endgame = EG, certify = :mild, verify = :none,
        options = OPTS, retrack = RETRACK, workers = NW
    )
if ONESHOT
    solve(
        ParameterHomotopy(F, p₀, p₀ .+ 0.01), S[1:2]; targets = TARGETS, certify = :mild,
        verify = :none, expected = nothing, workers = NW
    ) # compile
else
    solve(S_mon, S[1:2]; start_parameters = p₀, target_parameters = p₀ .+ 0.01, expected = nothing) # compile
end
X = copy(S)
total_lost = 0
for l in 1:loops
    pa = randn(rng, ComplexF64, length(p₀)) .* (norm(p₀) / sqrt(length(p₀)))
    pb = randn(rng, ComplexF64, length(p₀)) .* (norm(p₀) / sqrt(length(p₀)))
    for (leg, (a, b)) in enumerate(((p₀, pa), (pa, pb), (pb, p₀)))
        t = if ONESHOT
            H = ParameterHomotopy(F, a, b)
            @elapsed R = solve(
                H, X; targets = TARGETS, expected = N, endgame = EG,
                certify = :mild, verify = :none, options = OPTS, retrack = RETRACK, workers = NW
            )
        else
            @elapsed R = solve(S_mon, X; start_parameters = a, target_parameters = b, expected = N)
        end
        C = R.certification
        sol = solutions(R)
        nd = ndistinct_certified(C)
        if nd < N # :mild misses ill-conditioned zeros; is the set still certified at :full?
            Cf = certify(HomotopyContinuation.certifiable(F), sol, b; level = :full)
            @printf("    leg %d: :mild certifies %d distinct, :full %d\n", leg, nd, ndistinct_certified(Cf))
            nd = ndistinct_certified(Cf)
        end
        lost = N - length(sol)
        global total_lost += max(lost, 0)
        @printf(
            "  loop %d leg %d: success %5d distinct %5d certified distinct %5d conflicts %d unsure %d failed %d retracked %-3s complete %-5s %6.2f s\n",
            l, leg, count(is_success, R.records), length(sol), nd, length(R.conflicts),
            length(R.unsure), count(r -> !is_success(r), R.records), R.retracked, is_complete(R), t
        )
        flush(stdout)
        # keep the start order: X[i] is where start i went (a failed path keeps NaN)
        Xn = [fill(NaN + 0im, length(S[1])) for _ in 1:N]
        for r in R.records
            is_success(r) && (Xn[r.start] = r.x)
        end
        global X = Xn
    end
    # back at p₀: the same set, permuted
    m = matcher(S)
    hit = zeros(Int, N)
    worst = 0.0
    perm = zeros(Int, N)
    for i in 1:N
        all(isfinite, X[i]) || continue
        j, e = m(X[i])
        (j > 0 && e < 1.0e-8) || continue
        hit[j] += 1; perm[i] = j; worst = max(worst, e)
    end
    @printf(
        "  loop %d back at p₀: matched %d of %d, each original solution hit once: %s, worst rel. distance %.1e, moved by the loop %d\n",
        l, count(>(0), perm), N, all(==(1), hit), worst, count(i -> perm[i] != 0 && perm[i] != i, 1:N)
    )
    flush(stdout)
end
println("total lost over all legs: ", total_lost)
