# Warm interpreted full solves, same Julia process in both modes (POSIX CPU clock).
# julia --startup-file=no -t1 --project=benchmarks benchmarks/matched/numerical.jl
using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Serialization
include("../harness/load_system.jl")
include("../harness/scaled.jl")
BLAS.set_num_threads(1)
@assert Threads.nthreads() == 1
const CACHE = joinpath(@__DIR__, "..", "cache")

function compare(file, j, scaled)
    data = deserialize(joinpath(CACHE, file))
    sys = load_system(data.system)
    F = InterpretedSystem(build_system(sys, Variable, System))
    c, d = harness_scaling(sys)
    scaled || fill!(d, 1.0)
    H = ParameterHomotopy(scaled ? Scaled(F, c, d) : F, data.p₀, data.p₁)
    X = [x ./ d for x in data.start]
    ref = Dict{Bool, Any}()
    for pair in 0:2, fast in (iseven(j + pair + scaled) ? (false, true) : (true, false))
        withenv("HC_SCHUR" => fast ? "1" : "0") do
            opts = EndgameOptions(boundary_forcing = fast)
            Random.seed!(1234); GC.gc()
            cpu = ccall(:clock, Clong, ()); start = time_ns()
            R = solve(H, X; certify = :full, endgame = opts, workers = 1)
            elapsed = (time_ns() - start) / 1.0e9; cpu_s = (ccall(:clock, Clong, ()) - cpu) / 1.0e6
            observed = (
                [
                    (r.x .* d, r.status, r.kind, r.winding, r.stage, r.reverse, r.cluster)
                        for r in R.records
                ], R.certification.classes, R.certification.undecided,
            )
            if pair == 0
                ref[fast] = observed
            else
                @assert isequal(observed, ref[fast])
            end
            println(
                join(
                    (
                        scaled ? "scaled" : "plain", splitext(file)[1], pair,
                        fast ? "boundary" : "base", elapsed, cpu_s, ndistinct_certified(R.certification),
                        is_complete(R),
                    ), '\t'
                )
            )
            flush(stdout)
        end
    end
    return
end

println("scale\tscenario\tpair\tmode\tseconds\tcpu\tcertified\tcomplete")
for (j, file) in enumerate(sort(filter(endswith(".jls"), readdir(CACHE))))
    isempty(ARGS) || splitext(file)[1] in ARGS || continue
    for scaled in (false, true)
        compare(file, j, scaled)
    end
end
