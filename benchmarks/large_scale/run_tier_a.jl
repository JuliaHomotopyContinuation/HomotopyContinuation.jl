#!/usr/bin/env julia
# Large-Scale Monodromy Benchmark Runner for HomotopyContinuation.jl (`benchmarks/large_scale/run_tier_a.jl`)
#
# Runs all Tier A large-scale monodromy problems (96k – 363k solutions) from
# `benchmarks/large_scale/suite.jl` (with optional `--tier=tier_b|all`, `--verify-seeds`,
# `--smoke`, checkpointing, and CSV reporting).
#
# Usage:
#   # Run all Tier A problems (default):
#   julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl
#
#   # Run with checkpointing & incremental CSV logging:
#   julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
#       --checkpoints=/tmp/hc_tier_a_ckpt --csv=tier_a_results.csv
#
#   # Quick smoke test across all Tier A systems (stops at 16 orbits or 25s each):
#   julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl --smoke
#
#   # Verify exact seeds, Jacobian ranks, symmetry invariance, and DAG sizes:
#   julia --project=. benchmarks/large_scale/run_tier_a.jl --tier=all --verify-seeds
#
#   # Filter subset / run specific Tier B systems:
#   julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl --only=gaussian_mixture_4_moments,cyclic11
#   julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl --tier=tier_b --timeout=600

using HomotopyContinuation
using HomotopyContinuation.ModelKit
using LinearAlgebra
using Printf
using Random

include(joinpath(@__DIR__, "suite.jl"))
using .LargeScaleSuite

# ---------------------------------------------------------------------------
# CLI Argument Parsing
# ---------------------------------------------------------------------------

Base.@kwdef mutable struct RunnerConfig
    tier::Symbol = :tier_a
    only::Vector{String} = String[]
    exclude::Vector{String} = String[]
    workers::Int = Threads.nthreads()
    timeout::Float64 = Inf
    max_loops::Union{Nothing, Int} = nothing
    max_orbits::Union{Nothing, Int} = nothing
    certify::Symbol = :auto
    profile::Symbol = :fast
    graph::Symbol = :auto
    tearing::Symbol = :safe
    seed::UInt64 = UInt64(1)
    checkpoints_dir::Union{Nothing, String} = nothing
    failure_logs_dir::Union{Nothing, String} = nothing
    checkpoint_interval::Float64 = 120.0
    csv_path::Union{Nothing, String} = nothing
    include_quotient::Bool = false
    block_orbits::Bool = false
    stop_at_lower_bound::Bool = false
    verify_seeds::Bool = false
    smoke::Bool = false
    no_warmup::Bool = false
end

function print_usage()
    return println(
        """
        Usage: julia --threads=N --project=. benchmarks/large_scale/run_tier_a.jl [OPTIONS]

        Options:
          --tier=tier_a|tier_b|all   Benchmark tier to run (default: tier_a)
          --only=a,b,...             Comma-separated list of benchmark names to run
          --exclude=a,b,...          Comma-separated list of benchmark names to skip
          --workers=N                Number of monodromy worker threads (default: Threads.nthreads())
          --timeout=SECONDS          Per-benchmark wall-clock timeout in seconds (default: Inf)
          --max-loops=K              max_loops_no_progress stopping parameter (default: solver default)
          --max-orbits=N             Stop early once N orbits are discovered (via stop_callback)
          --certify=auto|mild|full|none   Certification mode (default: auto)
          --profile=fast|default|thorough Tracker profile (default: fast)
          --graph=auto|arc_grid|arc_grow|petal|K4|K32  Monodromy graph topology (default: auto)
          --tearing=safe|none        Variable tearing mode (default: safe)
          --seed=INT                 Deterministic RNG seed (default: 1)
          --checkpoints=DIR          Enable resumable DirectoryCheckpoints under DIR/<name>
          --failure-logs=DIR         Append failed discovery segments to DIR/<name>.tsv
          --checkpoint-interval=SEC  Seconds between checkpoint saves (default: 120)
          --csv=PATH                 Append per-benchmark CSV metrics to PATH
          --include-quotient         Also run tensor decompositions modulo block permutations
          --block-orbits             Compare permuted tensor blocks without expanding each orbit
          --stop-at-lower-bound      Pass expected target even for lower-bound benchmarks
          --verify-seeds             Verify builders, seeds, Jacobian ranks, symmetries & DAG sizes only
          --smoke                    Fast smoke run across selected benchmarks (max_orbits=16, timeout=25s, certify=none)
          --no-warmup                Skip initial JIT warmup
          -h, --help                 Show this help message
        """
    )
end

function parse_cli(args::Vector{String})
    cfg = RunnerConfig()
    timeout_set = false
    max_loops_set = false
    max_orbits_set = false
    certify_set = false

    for arg in args
        if arg == "-h" || arg == "--help"
            print_usage()
            exit(0)
        elseif arg == "--verify-seeds"
            cfg.verify_seeds = true
        elseif arg == "--smoke"
            cfg.smoke = true
        elseif arg == "--include-quotient"
            cfg.include_quotient = true
        elseif arg == "--block-orbits"
            cfg.block_orbits = true
        elseif arg == "--stop-at-lower-bound"
            cfg.stop_at_lower_bound = true
        elseif arg == "--no-warmup"
            cfg.no_warmup = true
        elseif startswith(arg, "--tier=")
            t = Symbol(split(arg, "=", limit = 2)[2])
            t in (:tier_a, :tier_b, :all) || error("Invalid --tier=$t (use tier_a, tier_b, or all)")
            cfg.tier = t
        elseif startswith(arg, "--only=")
            val = split(arg, "=", limit = 2)[2]
            append!(cfg.only, filter(!isempty, String.(split(val, ","))))
        elseif startswith(arg, "--exclude=")
            val = split(arg, "=", limit = 2)[2]
            append!(cfg.exclude, filter(!isempty, String.(split(val, ","))))
        elseif startswith(arg, "--workers=")
            cfg.workers = parse(Int, split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--timeout=")
            cfg.timeout = parse(Float64, split(arg, "=", limit = 2)[2])
            timeout_set = true
        elseif startswith(arg, "--max-loops=")
            cfg.max_loops = parse(Int, split(arg, "=", limit = 2)[2])
            max_loops_set = true
        elseif startswith(arg, "--max-orbits=")
            cfg.max_orbits = parse(Int, split(arg, "=", limit = 2)[2])
            max_orbits_set = true
        elseif startswith(arg, "--certify=")
            cfg.certify = Symbol(split(arg, "=", limit = 2)[2])
            certify_set = true
        elseif startswith(arg, "--profile=")
            cfg.profile = Symbol(split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--graph=")
            cfg.graph = Symbol(split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--tearing=")
            cfg.tearing = Symbol(split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--seed=")
            cfg.seed = parse(UInt64, split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--checkpoints=")
            cfg.checkpoints_dir = String(split(arg, "=", limit = 2)[2])
            isempty(strip(cfg.checkpoints_dir)) && throw(ArgumentError("--checkpoints requires a directory"))
        elseif startswith(arg, "--failure-logs=")
            cfg.failure_logs_dir = String(split(arg, "=", limit = 2)[2])
            isempty(strip(cfg.failure_logs_dir)) && throw(ArgumentError("--failure-logs requires a directory"))
        elseif startswith(arg, "--checkpoint-interval=")
            cfg.checkpoint_interval = parse(Float64, split(arg, "=", limit = 2)[2])
        elseif startswith(arg, "--csv=")
            cfg.csv_path = String(split(arg, "=", limit = 2)[2])
        else
            error("Unknown CLI argument: $arg (use --help)")
        end
    end

    if cfg.smoke
        max_orbits_set || (cfg.max_orbits = 16)
        timeout_set || (cfg.timeout = 25.0)
        max_loops_set || (cfg.max_loops = 2)
        certify_set || (cfg.certify = :none)
    end
    return cfg
end

function select_benchmarks(cfg::RunnerConfig)
    pool = if cfg.tier === :tier_a
        TIER_A_BENCHMARKS
    elseif cfg.tier === :tier_b
        TIER_B_BENCHMARKS
    else
        LARGE_SCALE_SUITE
    end
    if !isempty(cfg.only)
        # Allow selecting by name even across tiers if --only is explicit
        only_set = Set(cfg.only)
        pool = [b for b in LARGE_SCALE_SUITE if b.name in only_set]
        missing_names = setdiff(only_set, Set(b.name for b in pool))
        isempty(missing_names) || error("Unknown benchmark name(s): $(join(sort!(collect(missing_names)), ", "))")
    end
    if !isempty(cfg.exclude)
        ex_set = Set(cfg.exclude)
        pool = [b for b in pool if !(b.name in ex_set)]
    end
    return pool
end

# ---------------------------------------------------------------------------
# HomotopyContinuation Symmetry & DAG Inspection Helpers
# ---------------------------------------------------------------------------

function build_hc_symmetry(sym_spec)
    sym_spec === nothing && return (nothing, true)
    if sym_spec.kind === :blocks
        G = block_symmetric_group(sym_spec.blocks; max_orbit = sym_spec.max_orbit)
        return (G, sym_spec.expand_orbits)
    elseif sym_spec.kind === :generators
        G = SymmetryGroup(sym_spec.generators...; max_orbit = sym_spec.max_orbit)
        return (G, sym_spec.expand_orbits)
    else
        error("Unsupported symmetry_spec kind: $(sym_spec.kind)")
    end
end

# ---------------------------------------------------------------------------
# Seed, Jacobian Rank, Symmetry & DAG Verification Mode
# ---------------------------------------------------------------------------

function run_verify_seeds(specs, cfg::RunnerConfig)
    println("==============================================================================================================================")
    @printf(
        "HomotopyContinuation.jl Large-Scale Suite Seed, Rank & DAG Verification (%d systems, tier=%s)\n",
        length(specs), string(cfg.tier)
    )
    println("==============================================================================================================================")
    @printf(
        "%-30s %-6s %10s | %9s %8s %9s | %-18s | %-9s | %s\n",
        "Benchmark", "Tier", "m×n×k", "||F(x0)||", "rank", "σ_min", "DAG nodes (det?)", "Sym", "Status"
    )
    println("-"^126)

    n_pass = 0
    n_fail = 0
    for spec in specs
        rng = MersenneTwister(Int(cfg.seed) + 1000)
        t_build = @elapsed prob = spec.build(Variable, System; det_fn = ModelKit.symbolic_det, rng = rng)
        F_sys = prob.F
        m, n, k = prob.m, prob.n, prob.k
        @assert size(F_sys) == (m, n) "Expected size ($m,$n), got $(size(F_sys))"
        @assert nparameters(F_sys) == k "Expected k=$k params, got $(nparameters(F_sys))"
        @assert length(prob.x0) == n
        @assert length(prob.p0) == k

        n_dag = ModelKit.dag_node_count(F_sys)
        dag_str = spec.uses_symbolic_det ? "$(n_dag) (det)" : "$(n_dag)"

        F_interp = InterpretedSystem(F_sys)
        u = zeros(ComplexF64, m)
        J = zeros(ComplexF64, m, n)
        ModelKit.evaluate_and_jacobian!(u, J, F_interp, prob.x0, prob.p0)
        res = norm(u, Inf)
        sv = svdvals(J)
        rk = count(s -> s > 1.0e-10 * max(1.0, sv[1]), sv)
        smin = sv[min(m, n)]

        # Check symmetry invariance if symmetry_spec is provided
        sym_str = spec.needs_quotient_dedup ? "quot" : (spec.symmetry_order > 1 ? "|G|=$(spec.symmetry_order)" : "-")
        sym_ok = true
        if prob.symmetry_spec !== nothing
            G, _ = build_hc_symmetry(prob.symmetry_spec)
            for g in G.generators
                gx = g(prob.x0)
                ug = zeros(ComplexF64, m)
                ModelKit.evaluate!(ug, F_interp, gx, prob.p0)
                if norm(ug, Inf) > 1.0e-9
                    sym_ok = false
                end
            end
        end
        # Check orbit_fingerprint invariance under block swap if present
        if haskey(prob.extra, :orbit_fingerprint) && haskey(prob.extra, :blocks)
            fp = prob.extra[:orbit_fingerprint]
            blks = prob.extra[:blocks]
            x_sw = copy(prob.x0)
            x_sw[blks[1]], x_sw[blks[2]] = prob.x0[blks[2]], prob.x0[blks[1]]
            if norm(fp(prob.x0) - fp(x_sw), Inf) > 1.0e-10
                sym_ok = false
            end
        end

        ok = isfinite(res) && res < 1.0e-9 && rk == n && sym_ok
        status = ok ? "PASS" : "FAIL"
        ok ? (n_pass += 1) : (n_fail += 1)
        if !ok
            reasons = String[]
            res < 1.0e-9 || push!(reasons, "res=$(res)")
            rk == n || push!(reasons, "rank=$rk/$n")
            sym_ok || push!(reasons, "SYM_FAIL")
            status = "FAIL(" * join(reasons, ",") * ")"
        end

        dims_str = @sprintf("%dx%dx%d", m, n, k)
        @printf(
            "%-30s %-6s %10s | %9.2e %3d/%-4d %9.2e | %-18s | %-9s | %s (%.2fs)\n",
            spec.name, string(spec.tier), dims_str, res, rk, n, smin,
            dag_str, sym_str, status, t_build
        )
        flush(stdout)
    end
    println("-"^126)
    @printf("Seed/Rank/DAG Summary: %d/%d PASSED, %d FAILED\n", n_pass, length(specs), n_fail)
    return n_fail == 0
end

# ---------------------------------------------------------------------------
# Full / Smoke Monodromy Runner
# ---------------------------------------------------------------------------

function warmup_monodromy(workers::Int)
    @var _wx _wy _wa _wb
    Fw = InterpretedSystem(System([_wx^3 - _wa, _wy^3 - _wb]; variables = [_wx, _wy], parameters = [_wa, _wb]))
    monodromy_solve(Fw; expected = 9, workers = workers, seed = 1, certify = :none)
    return nothing
end

function target_match(prob, expanded, ns, no)
    # Check every expanded member. A full orbit count can hide lost paths.
    matches = prob.is_lower_bound ? (>=) : (==)
    return matches(no, prob.expected_orbits) &&
        (expanded ? matches(ns, prob.expected_roots) : ns == no)
end

function init_csv!(path::String)
    mkpath(dirname(abspath(path)))
    return open(path, "w") do io
        println(
            io, join(
                [
                    "name", "tier", "m", "n", "k", "dag_nodes", "workers",
                    "found_sols", "expected_roots", "found_orbits", "expected_orbits", "is_lower_bound",
                    "certified_distinct", "tracked_paths", "path_ratio", "failures", "repaired",
                    "fast_hit_pct", "cycles", "t_total", "t_seed", "t_track", "t_dedup", "status",
                    "expanded", "target_match", "certified_all", "wall_s", "gc_s", "allocated_bytes", "gc_live_bytes", "process_peak_rss_bytes",
                ], ","
            )
        )
    end
end

function append_csv!(path::String, row::NamedTuple)
    return open(path, "a") do io
        println(
            io, join(
                [
                    row.name, row.tier, row.m, row.n, row.k, row.dag_nodes, row.workers,
                    row.found_sols, row.expected_roots, row.found_orbits, row.expected_orbits, row.is_lower_bound,
                    row.certified_distinct, row.tracked_paths, @sprintf("%.3f", row.path_ratio),
                    row.failures, row.repaired, @sprintf("%.2f", row.fast_hit_pct), row.cycles,
                    @sprintf("%.3f", row.t_total), @sprintf("%.3f", row.t_seed),
                    @sprintf("%.3f", row.t_track), @sprintf("%.3f", row.t_dedup), row.status,
                    row.expanded, row.target_match, row.certified_all,
                    @sprintf("%.3f", row.wall_s), @sprintf("%.3f", row.gc_s),
                    row.allocated_bytes, row.gc_live_bytes, row.process_peak_rss_bytes,
                ], ","
            )
        )
    end
end

function run_benchmark_suite(specs, cfg::RunnerConfig)
    if !cfg.no_warmup
        warmup_monodromy(cfg.workers)
    end
    if cfg.csv_path !== nothing
        init_csv!(cfg.csv_path)
    end

    mode_str = cfg.smoke ? "SMOKE (max_orbits=$(cfg.max_orbits), timeout=$(cfg.timeout)s)" :
        (isfinite(cfg.timeout) ? "TIMED (timeout=$(cfg.timeout)s)" : "FULL")
    println("==========================================================================================================================================")
    @printf(
        "HomotopyContinuation.jl Large-Scale Monodromy Suite — tier=%s | mode=%s | workers=%d | certify=%s | graph=%s | tearing=%s\n",
        string(cfg.tier), mode_str, cfg.workers, string(cfg.certify), string(cfg.graph), string(cfg.tearing)
    )
    if cfg.checkpoints_dir !== nothing
        println("Checkpoints directory: ", cfg.checkpoints_dir, " (interval = ", cfg.checkpoint_interval, "s)")
    end
    if cfg.csv_path !== nothing
        println("CSV output: ", cfg.csv_path)
    end
    println("==========================================================================================================================================")
    @printf(
        "%-30s %10s %3s | %15s %14s %7s | %14s %5s %4s %5s %3s | %27s | %-14s\n",
        "Benchmark", "m×n×k", "det", "sols/exp", "orbs/exp", "cert",
        "paths (ratio)", "fail", "rep", "fast%", "cyc", "time (sd/tr/dd)", "status"
    )
    println("-"^140)
    flush(stdout)

    n_ran = 0
    n_skipped = 0
    n_errors = 0

    for spec in specs
        if spec.needs_quotient_dedup && !cfg.include_quotient
            n_skipped += 1
            @printf(
                "%-30s %10s %3s | %15s %14s %7s | %-47s | %-14s\n",
                spec.name, "-", spec.uses_symbolic_det ? "yes" : "-",
                "-", "0/$(spec.expected_orbits)", "-",
                "requires custom quotient dedup (pass --include-quotient)", "SKIP_QUOTIENT"
            )
            flush(stdout)
            continue
        end

        rng = MersenneTwister(Int(cfg.seed) + 1000)
        prob = spec.build(Variable, System; det_fn = ModelKit.symbolic_det, rng = rng)
        n_dag = ModelKit.dag_node_count(prob.F)
        det_str = spec.uses_symbolic_det ? "yes" : "-"
        F_interp = InterpretedSystem(prob.F)
        sym, expand_orbits = build_hc_symmetry(prob.symmetry_spec)
        # A tensor with ten factors has 10! ordered versions. Even for six
        # factors, retaining all images can exceed workstation memory.
        blocks = if spec.needs_quotient_dedup && haskey(prob.extra, :blocks)
            prob.extra[:blocks]
        elseif cfg.block_orbits && !expand_orbits && prob.symmetry_spec.kind === :blocks
            prob.symmetry_spec.blocks
        else
            nothing
        end
        if spec.needs_quotient_dedup && isnothing(blocks)
            @warn "No block action for this quotient. Skipping to avoid counting ordered points." name = spec.name
            n_skipped += 1
            continue
        end
        n_ran += 1
        by_blocks = !isnothing(blocks)
        comparison = by_blocks ? (; same_class = block_permutation_classes(blocks)) : (;)
        if by_blocks
            sym = nothing
            expand_orbits = false
        end

        # Target stopping counts:
        # - For exact known counts (and not smoke), pass `expected` (or `expected_orbits` if symmetric).
        # - For literature lower bounds (`is_lower_bound=true`), omit expected cap unless `--stop-at-lower-bound`.
        exp_arg = nothing
        exp_orb_arg = nothing
        if !cfg.smoke && (!prob.is_lower_bound || cfg.stop_at_lower_bound)
            if by_blocks
                exp_orb_arg = prob.expected_orbits
            elseif sym === nothing
                exp_arg = prob.expected_roots
            else
                exp_orb_arg = prob.expected_orbits
                expand_orbits && (exp_arg = prob.expected_roots)
            end
        end

        graph_arg = cfg.graph
        max_loops_kw = cfg.max_loops === nothing ? (;) : (; max_loops_no_progress = cfg.max_loops)

        # Optional smoke / orbit-cap stop_callback (always checks orbit count so symmetric
        # systems actually track paths instead of stopping on the initial orbit expansion)
        stop_cb = if cfg.max_orbits !== nothing
            cap = cfg.max_orbits
            (_ns, no, _st) -> (no >= cap)
        else
            nothing
        end

        # Optional per-benchmark checkpoints directory
        ckpt = if cfg.checkpoints_dir !== nothing
            dir = joinpath(cfg.checkpoints_dir, spec.name)
            mkpath(dir)
            DirectoryCheckpoints(dir)
        else
            nothing
        end

        dims_str = @sprintf("%dx%dx%d", prob.m, prob.n, prob.k)
        try
            measured = @timed monodromy_solve(
                F_interp, [prob.x0], prob.p0;
                expected = exp_arg,
                expected_orbits = exp_orb_arg,
                symmetry = sym,
                expand_orbits = expand_orbits,
                timeout = cfg.timeout,
                stop_callback = stop_cb,
                certify = cfg.certify,
                profile = cfg.profile,
                graph = graph_arg,
                tearing = cfg.tearing,
                workers = cfg.workers,
                checkpoints = ckpt,
                failure_log = isnothing(cfg.failure_logs_dir) ? nothing :
                    joinpath(cfg.failure_logs_dir, spec.name * ".tsv"),
                checkpoint_interval = cfg.checkpoint_interval,
                seed = cfg.seed,
                max_loops_kw...,
                comparison...,
            )

            live_bytes = Base.gc_live_bytes()
            peak = Sys.maxrss()
            R = measured.value
            st = R.statistics
            ns = nsolutions(R)
            no = norbits(R)
            C = certification(R)
            nc = C === nothing ? 0 : ndistinct_certified(C)
            matched = target_match(prob, expand_orbits, ns, no)
            certified_all = ns > 0 && C !== nothing && nc == ns && distinctness_proven(C)
            full_run = !cfg.smoke && !isfinite(cfg.timeout) && isnothing(cfg.max_orbits)
            if R.status in (:incomplete_return, :incomplete_certification) ||
                    ((is_complete(R) || full_run) && !matched)
                n_errors += 1
                @warn "Incomplete benchmark return" name = spec.name status = R.status ns no nc
            end
            denom_cnt = max(1, sym === nothing ? ns : no)
            ratio = st.tracked_paths / denom_cnt
            t_tot = get(st.seconds, :total, 0.0)
            t_sd = get(st.seconds, :seed, 0.0)
            t_tr = get(st.seconds, :track, 0.0)
            t_dd = get(st.seconds, :dedup, 0.0)
            fast_pct = st.tracked_paths > 0 ?
                100.0 * st.duplicate_fast_hits / max(1, st.tracked_paths - st.tracking_failures) : 0.0

            lb_sfx = prob.is_lower_bound ? "+" : ""
            sols_str = !expand_orbits ?
                @sprintf("%d (unexp)", ns) :
                @sprintf("%d/%d%s", ns, prob.expected_roots, lb_sfx)
            orbs_str = @sprintf("%d/%d%s", no, prob.expected_orbits, lb_sfx)
            paths_str = @sprintf("%d (%4.1fx)", st.tracked_paths, ratio)
            time_str = @sprintf("%6.2fs (%.1f/%.1f/%.1f)", t_tot, t_sd, t_tr, t_dd)

            @printf(
                "%-30s %10s %3s | %15s %14s %7d | %14s %5d %4d %4.1f%% %3d | %27s | %-14s\n",
                spec.name, dims_str, det_str, sols_str, orbs_str, nc,
                paths_str, st.tracking_failures, st.jump_collisions_repaired,
                fast_pct, st.completed_cycles, time_str, string(R.status)
            )
            flush(stdout)

            row = (
                name = spec.name, tier = string(spec.tier),
                m = prob.m, n = prob.n, k = prob.k, dag_nodes = n_dag, workers = cfg.workers,
                found_sols = ns, expected_roots = prob.expected_roots,
                found_orbits = no, expected_orbits = prob.expected_orbits,
                is_lower_bound = prob.is_lower_bound,
                certified_distinct = nc, tracked_paths = st.tracked_paths,
                path_ratio = ratio, failures = st.tracking_failures,
                repaired = st.jump_collisions_repaired, fast_hit_pct = fast_pct,
                cycles = st.completed_cycles,
                t_total = t_tot, t_seed = t_sd, t_track = t_tr, t_dedup = t_dd,
                status = string(R.status),
                expanded = expand_orbits, target_match = matched, certified_all = certified_all,
                wall_s = measured.time, gc_s = measured.gctime, allocated_bytes = measured.bytes,
                gc_live_bytes = live_bytes, process_peak_rss_bytes = peak,
            )
            cfg.csv_path !== nothing && append_csv!(cfg.csv_path, row)
        catch err
            n_errors += 1
            @printf("%-30s %10s %3s | ERROR: %s\n", spec.name, dims_str, det_str, sprint(showerror, err))
            flush(stdout)
        end
    end

    println("-"^140)
    @printf("Completed: ran=%d, skipped_quotient=%d, errors=%d\n", n_ran, n_skipped, n_errors)
    return n_errors == 0
end

# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------

function main(args::Vector{String})
    cfg = parse_cli(args)
    specs = select_benchmarks(cfg)
    return if cfg.verify_seeds
        ok = run_verify_seeds(specs, cfg)
        exit(ok ? 0 : 1)
    else
        ok = run_benchmark_suite(specs, cfg)
        exit(ok ? 0 : 1)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
