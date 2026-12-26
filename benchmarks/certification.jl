# Cost and agreement of HomotopyContinuation's certification and duplicate detector on harness endpoints.
#
#   julia --project=benchmarks benchmarks/certification.jl <results-label> [system ...]
#
# For each system (default: all) of benchmarks/cache/endpoints/<results-label>.jls, takes
# HomotopyContinuation's successful endpoints, then reports single-threaded µs per endpoint (after a warm-up
# call) for `certify` at level :mild and :full and for `duplicates!`, the certified /
# distinct / real counts, and the detector's verdicts against the certified classes.
# A second copy of every 4th certified endpoint, perturbed by 1e-9 (relative) and moved
# back by one Newton step, stands for a second path converging to the same zero.
# v2's single-threaded time on the same endpoints: benchmarks/hc/certify_time.jl.
using HomotopyContinuation, HomotopyContinuation.ModelKit, Serialization, Printf, LinearAlgebra
using HomotopyContinuation: endpoint_weights
include(joinpath(@__DIR__, "harness", "load_system.jl"))

const CACHE = joinpath(@__DIR__, "cache")

function with_duplicates(G, xs, p)
    ys = copy(xs)
    c = HomotopyContinuation.DuplicateCache(G)
    origin = collect(eachindex(xs))
    for k in 1:4:length(xs)
        x = xs[k] .* (1 .+ 1.0e-9 .* cis.(2π .* mod.(0.31 .* (1:length(xs[k])) .+ 0.17k, 1)))
        ModelKit.evaluate_and_jacobian!(c.u, c.U, G, x, p)
        HomotopyContinuation.factorize!(c.LU, c.U)
        LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
        push!(ys, x .- c.Δ)
        push!(origin, k)
    end
    return ys, origin
end

run = ARGS[1]
E = deserialize(joinpath(CACHE, "endpoints", run * ".jls"))
names = length(ARGS) > 1 ? ARGS[2:end] : sort(collect(keys(E)))
@printf(
    "%-36s %6s %9s %9s %9s  %-22s %s\n", "system", "points", "mild µs", "full µs",
    "dups µs", "certified/distinct/real", "detector: merge split unsure unconverged"
)
for name in names
    data = deserialize(joinpath(CACHE, name * ".jls"))
    G = InterpretedSystem(build_system(load_system(data.system), Variable, System))
    p = data.p₁
    e = E[name]
    xs = [x for (s, x) in zip(e.status, e.x) if s === :success]
    isempty(xs) && continue
    certify(G, xs[1:1], p; level = :mild)
    certify(G, xs[1:1], p)
    tm = @elapsed certify(G, xs, p; level = :mild)
    tf = @elapsed R = certify(G, xs, p)
    ok = [i for i in eachindex(xs) if is_certified(certificates(R)[i])]
    ys, origin = with_duplicates(G, xs[ok], p)
    truth = [R.classes[ok[k]] for k in origin]
    w = endpoint_weights(ys)
    duplicates!(G, deepcopy(ys[1:1]), p; weights = w)
    td = @elapsed D = duplicates!(G, ys, p; weights = w)
    unsure = Set(D.unsure)
    bad = Set(D.unconverged)
    merges = splits = 0
    # pairs within a detector cluster or a true class (all other pairs agree)
    groups = Dict{Tuple{Symbol, Int}, Vector{Int}}()
    for i in eachindex(ys)
        push!(get!(groups, (:det, D.cluster[i]), Int[]), i)
        push!(get!(groups, (:cls, truth[i]), Int[]), i)
    end
    seen = Set{Tuple{Int, Int}}()
    for g in values(groups), i in g, j in g
        i < j && (i, j) ∉ seen || continue
        push!(seen, (i, j))
        same, real_same = D.cluster[i] == D.cluster[j], truth[i] == truth[j]
        merges += same && !real_same
        splits += !same && real_same && (i, j) ∉ unsure && i ∉ bad && j ∉ bad
    end
    @printf(
        "%-36s %6d %9.1f %9.1f %9.1f  %-22s %d %d %d %d\n", name, length(xs),
        1.0e6tm / length(xs), 1.0e6tf / length(xs), 1.0e6td / length(ys),
        "$(ncertified(R))/$(ndistinct_certified(R))/$(nreal_certified(R))",
        merges, splits, length(D.unsure), length(D.unconverged)
    )
end
