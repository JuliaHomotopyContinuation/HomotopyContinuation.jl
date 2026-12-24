# Fast (~10–15 s) tripwire screen for development iterations and bitwise-parity checks.
#
#   julia --startup-file=no -t1 --project=benchmarks benchmarks/harness/tripwire.jl [--save FILE | --check FILE] [regex]
#
# Runs a curated subset of the 40 cached scenarios covering the historical tripwires
# (four-bar plain+scaled, Fano g1, Steiner real g2, RC #414, #574, #502, tritangents,
# cyclooctane) plus small-solve per-call latency (2–40 paths).
using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, Serialization, Printf
include(joinpath(@__DIR__, "load_system.jl"))
include(joinpath(@__DIR__, "scaled.jl"))

BLAS.set_num_threads(1)

const CACHE = joinpath(@__DIR__, "..", "cache")

# (scenario_name, scaled, certify_level, label)
const TRIPWIRE_CASES = [
    ("hyperbola_path_jumping", false, :mild, "small-2"),
    ("biquadratic_factorization_issue649", false, :mild, "small-6"),
    ("five_point_relative_pose", false, :mild, "small-40"),
    ("bicritical_cycle_issue502_instance", false, :mild, "eg-502"),
    ("tritangents", false, :mild, "dbbd-4x3"),
    ("cyclooctane", false, :mild, "banded-slice"),
    ("steiner_conics_real_g2", false, :mild, "jump-2250"),
    ("fano_quintic_lines_g1", false, :mild, "qd-37"),
    ("jacobian_3torsion_genus3_issue574_instance", false, :mild, "eg-574"),
    ("rc_circuit_badly_scaled_issue414_instance", false, :mild, "eg-rc414"),
    ("alt_nine_point_four_bar", false, :mild, "schur-plain"),
    ("alt_nine_point_four_bar", true, :mild, "schur-scaled"),
]

function main(args)
    save_path = nothing
    check_path = nothing
    filter_rx = r""
    i = 1
    while i <= length(args)
        if args[i] == "--save" && i < length(args)
            save_path = args[i + 1]
            i += 2
        elseif args[i] == "--check" && i < length(args)
            check_path = args[i + 1]
            i += 2
        else
            filter_rx = Regex(args[i])
            i += 1
        end
    end

    baseline = check_path === nothing ? nothing : deserialize(check_path)
    snapshot = Dict{String, Any}()
    mismatches = 0

    @printf(
        "%-46s %6s %5s %5s %5s %5s %4s  %7s %7s %7s %7s\n",
        "case", "paths", "reg", "sing", "inf", "fail", "unc", "total_s", "first", "eg", "cert"
    )
    println("-"^116)
    flush(stdout)

    total_warm = 0.0
    for (name, scaled, cert_level, tag) in TRIPWIRE_CASES
        key = scaled ? "$(name)~scaled" : name
        occursin(filter_rx, key) || occursin(filter_rx, tag) || continue
        data = deserialize(joinpath(CACHE, name * ".jls"))
        sys = load_system(data.system)
        F = InterpretedSystem(build_system(sys, Variable, System))
        d = ones(length(sys.vars))
        G = F
        if scaled
            c, d = harness_scaling(sys)
            G = Scaled(F, c, d)
        end
        H = ParameterHomotopy(G, data.p₀, data.p₁)
        starts = [s ./ d for s in data.start]

        # Warm-up on 1–4 starts (small systems run full warm-up for clean timing)
        warm_starts = length(starts) <= 40 ? starts : starts[1:min(4, length(starts))]
        solve(H, warm_starts; certify = cert_level, expected = nothing)
        GC.gc()

        reps = length(starts) <= 40 ? 20 : 1
        t0 = time_ns()
        R = nothing
        for _ in 1:reps
            R = solve(H, starts; certify = cert_level)
        end
        elapsed = (time_ns() - t0) / 1.0e9 / reps
        total_warm += elapsed

        obs = (
            records = [
                (
                    r.start, r.status, r.kind, r.winding, r.cluster, r.stage, r.reverse,
                    r.x .* d,
                ) for r in R.records
            ],
            step_totals = (
                sum(r -> r.attempts[1].accepted_steps, R.records),
                sum(r -> r.attempts[1].rejected_steps, R.records),
                sum(r -> r.attempts[1].factorizations, R.records),
                sum(r -> r.attempts[1].solves, R.records),
                sum(r -> r.endgame === nothing ? 0 : r.endgame.steps, R.records),
            ),
            conflicts = R.conflicts,
            unsure = R.unsure,
            certified = R.certification === nothing ? -1 : ncertified(R.certification),
            distinct_certified = R.certification === nothing ? -1 : ndistinct_certified(R.certification),
            complete = is_complete(R),
            unconfirmed = nunconfirmed(R),
        )
        snapshot[key] = obs

        @printf(
            "%-46s %6d %5d %5d %5d %5d %4d  %7.3f %7.3f %7.3f %7.3f",
            key, length(starts), nregular(R), nsingular(R), nat_infinity(R), nfailed(R),
            nunconfirmed(R), elapsed, R.seconds[:first], R.seconds[:endgame], R.seconds[:certify]
        )

        if baseline !== nothing && haskey(baseline, key)
            ref = baseline[key]
            flds = hasproperty(ref, :step_totals) ?
                (:records, :step_totals, :conflicts, :unsure, :certified, :distinct_certified, :complete, :unconfirmed) :
                (:records, :conflicts, :unsure, :certified, :distinct_certified, :complete, :unconfirmed)
            if all(f -> isequal(getfield(obs, f), getfield(ref, f)), flds)
                println("  [OK bitwise]")
            else
                mismatches += 1
                println("  [DIFF!]")
                if obs.records != ref.records
                    ndiff = count(k -> !isequal(obs.records[k], ref.records[k]), eachindex(obs.records))
                    @printf("    records differ on %d / %d paths\n", ndiff, length(obs.records))
                    k = findfirst(k -> !isequal(obs.records[k], ref.records[k]), eachindex(obs.records))
                    if k !== nothing
                        println("    first diff path $k:")
                        println(
                            "      obs: ", obs.records[k][1:7], " max|Δx|=",
                            maximum(abs, obs.records[k][8] .- ref.records[k][8])
                        )
                        println("      ref: ", ref.records[k][1:7])
                    end
                end
                for fld in flds
                    fld === :records && continue
                    isequal(getfield(obs, fld), getfield(ref, fld)) ||
                        println("    $fld: obs=$(getfield(obs, fld)) ref=$(getfield(ref, fld))")
                end
            end
        else
            println()
        end
        flush(stdout)
    end

    println("-"^116)
    @printf("Sum of warm times: %.3f s\n", total_warm)

    if save_path !== nothing
        mkpath(dirname(abspath(save_path)))
        serialize(save_path, snapshot)
        println("Saved baseline snapshot to $save_path")
    end

    return if mismatches > 0
        println(stderr, "FAIL: $mismatches case(s) differed from baseline.")
        exit(1)
    end
end

main(ARGS)
