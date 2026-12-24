# julia --project=. -t4 benchmarks/nag/literature/large.jl [case ...]
module LargeSurvey

using LinearAlgebra, Random, HomotopyContinuation, HomotopyContinuation.ModelKit
include("compare.jl")

const hilbert = ("hilbert_scheme_gr26_p14", "hilbert_scheme_y5_p14", "hilbert_scheme_hilb2_p2")
const linkage = "cubic_12bar_spherical_linkage"
const skew = "skew6_rank4_locus"
const names = (hilbert..., skew, "factor_analysis_mle_21", linkage)

# The first 15 quadrics define Gr(2,6). Keep that intermediate variety.
# Both changes of generators are upper triangular with unit diagonal.
# Keep them fixed when changing the random slices and monodromy loops.
function mix_generators(F)
    rng = Xoshiro(17)
    rows = copy(expressions(F))
    for block in (1:15, 16:length(rows))
        for i in block, j in (i + 1):last(block)
            rows[i] += randn(rng, ComplexF64) * rows[j]
        end
    end
    return System(rows, variables(F))
end

function calculate(problem, name, seed, root, workers, progress)
    method = name == skew ? :u_regeneration : :regeneration
    tag = name in hilbert ? "mixed" : name == skew ? "u_regeneration" :
        name == linkage ? "original" : "natural"
    folder = join((name, method, seed, tag), "_")
    checkpoints = DirectoryCheckpoints(joinpath(root, folder))
    opts = (; method, seed, workers, progress, checkpoints, max_paths = 131072)
    F = problem.F
    if name in hilbert
        run = projective_nid(mix_generators(F); opts...)
        # Check distinctness again on the original quadrics in the same chart.
        original = System([expressions(F); run.patches], variables(F))
        for W in witness_sets(run.decomposition)
            witness_set(original, W.slice, W.points)
        end
        return run.decomposition
    elseif name == linkage
        # Start with the four fixed joints. Close the two subchains before
        # inserting the bar between the first two moving joints.
        order = [6, 7, 10, 11, 14, 15, 2, 16, 17, 3, 12, 8, 4, 13, 9, 5, 1]
        return nid(F; opts..., order, max_loops_no_progress = 120)
    end
    return nid(F; opts...)
end

function report(io, problem, name, seed, D)
    r = check_decomposition(problem, D)
    matched = r.profile == problem.data["profile"]
    points = sum(degree, witness_sets(D); init = 0)
    err = maximum(
        (
            begin
                y = Complex{BigFloat}.(x)
                scale = max.(1, abs.(problem.evaluate_rows(y; bound = true)))
                maximum(abs.(problem.evaluate_rows(y)) ./ scale)
            end for W in witness_sets(D) for x in W.points
        ); init = 0.0
    )
    issues = Dict{Symbol, Int}()
    for e in diagnose(D).events
        e.outcome === :unresolved || continue
        issues[e.reason] = get(issues, e.reason, 0) + max(1, length(e.indices))
    end
    unresolved = join(("$s=$(issues[s])" for s in sort(collect(keys(issues)))), ",")
    paths = sum(t -> get(t, :paths, 0), D.reports; init = 0)
    parts = [t.result for t in D.reports if t.stage === :partition]
    profile = join((join(row, ",") for row in r.profile), "|")
    fields = (
        name, seed, r.status, length(r.profile), points, profile, r.checked,
        round(Float64(err); sigdigits = 4), r.trace, matched, paths,
        sum(t -> t.tracked_paths, parts; init = 0), sum(t -> t.loops, parts; init = 0), unresolved,
    )
    println(io, join(fields, '\t'))
    flush(io)
    return matched && r.checked && r.trace && points == sum(last, r.profile; init = 0)
end

function run(
        io, selected = names; seeds = (17, 29), workers = 4, progress = :auto,
        root = joinpath(@__DIR__, "..", "..", "cache", "nag-large")
    )
    BLAS.set_num_threads(1)
    all(in(names), selected) || error("Unknown large system. Choose from " * join(names, ", "))
    println(io, "case\tseed\tstatus\tcomponents\twitnesses\tobserved\tpoints_ok\tmax_scaled_residual\ttrace\tmatch\tpath_legs\tmonodromy_paths\tloops\tunresolved")
    failed = String[]
    for name in selected, seed in seeds
        problem = system(name)
        println(stderr, name, "   seed ", seed)
        D = calculate(problem, name, seed, root, workers, progress)
        report(io, problem, name, seed, D) || push!(failed, "$name ($seed)")
    end
    return isempty(failed) || error("Check " * join(failed, ", "))
end

if abspath(PROGRAM_FILE) == @__FILE__
    run(stdout, isempty(ARGS) ? names : ARGS)
end
end
