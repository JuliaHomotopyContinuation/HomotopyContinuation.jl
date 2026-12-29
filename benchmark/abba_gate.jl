# Interleaved ABBA benchmark regression gate for CI and local main-vs-branch comparisons.
#
# Usage (local):
#   julia --startup-file=no benchmark/abba_gate.jl --base main --head HEAD
#
# Usage (CI with checked-out directories):
#   julia --startup-file=no benchmark/abba_gate.jl \
#       --base-dir /path/to/base --head-dir /path/to/head \
#       --blocks 4 --blocks-per-worker 2 --threads 4 --report report.md --fail-on-regression

using Dates: UTC, format, now
using Printf: @sprintf

const READY_SENTINEL = "__HC_ABBA_READY__"
const DONE_SENTINEL = "__HC_ABBA_DONE__"
const DEPOT_SEP = Sys.iswindows() ? ";" : ":"
const AGGREGATE_1T_THRESHOLD = 0.03
const AGGREGATE_ALL_THRESHOLD = 0.04

struct GateConfig
    base_dir::String
    head_dir::String
    base_ref::String
    head_ref::String
    base_label::String
    head_label::String
    blocks::Int
    blocks_per_worker::Int
    threads::Int
    report_path::String
    fail_on_regression::Bool
    skip_precompile::Bool
end

struct WorkerRow
    key::String
    group::String
    name::String
    kind::String
    threaded::Bool
    min_ns::Float64
    min_bytes::Float64
    time_threshold::Float64
    time_floor_ns::Float64
    mem_threshold::Float64
    mem_floor_bytes::Int
    status::String
    error::String
end

struct CaseResult
    key::String
    group::String
    name::String
    threaded::Bool
    base_times::Vector{Float64}
    head_times::Vector{Float64}
    base_bytes::Vector{Float64}
    head_bytes::Vector{Float64}
    med_base_ns::Float64
    med_head_ns::Float64
    med_base_bytes::Float64
    med_head_bytes::Float64
    min_delta::Float64
    max_delta::Float64
    time_reg::Bool
    time_win::Bool
    mem_reg::Bool
    mem_win::Bool
    head_error::String
    base_error::String
    is_new::Bool
end

struct AggregateCheck
    n_compared::Int
    n_compared_1t::Int
    block_geomean_1t::Vector{Float64}
    block_geomean_all::Vector{Float64}
    reg_1t::Bool
    reg_all::Bool
    removed_keys::Vector{String}
end

function parse_gate_args(args::Vector{String})
    base_dir = ""
    head_dir = ""
    base_ref = ""
    head_ref = ""
    base_label = ""
    head_label = ""
    blocks = 4
    blocks_per_worker = 2
    threads = min(4, Sys.CPU_THREADS)
    report_path = ""
    fail_on_regression = true
    skip_precompile = false

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--base-dir" && i < length(args)
            base_dir = abspath(args[i + 1])
            i += 2
        elseif arg == "--head-dir" && i < length(args)
            head_dir = abspath(args[i + 1])
            i += 2
        elseif arg == "--base" && i < length(args)
            base_ref = args[i + 1]
            i += 2
        elseif arg == "--head" && i < length(args)
            head_ref = args[i + 1]
            i += 2
        elseif arg == "--base-label" && i < length(args)
            base_label = args[i + 1]
            i += 2
        elseif arg == "--head-label" && i < length(args)
            head_label = args[i + 1]
            i += 2
        elseif arg == "--blocks" && i < length(args)
            blocks = parse(Int, args[i + 1])
            i += 2
        elseif arg == "--blocks-per-worker" && i < length(args)
            blocks_per_worker = parse(Int, args[i + 1])
            i += 2
        elseif arg == "--threads" && i < length(args)
            threads = parse(Int, args[i + 1])
            i += 2
        elseif arg == "--report" && i < length(args)
            report_path = abspath(args[i + 1])
            i += 2
        elseif arg == "--fail-on-regression"
            fail_on_regression = true
            i += 1
        elseif arg == "--no-fail-on-regression"
            fail_on_regression = false
            i += 1
        elseif arg == "--skip-precompile"
            skip_precompile = true
            i += 1
        else
            error("Unknown argument: $arg")
        end
    end

    if isempty(base_dir) && isempty(base_ref)
        base_ref = "main"
    end
    if isempty(head_dir) && isempty(head_ref)
        head_ref = "HEAD"
    end
    blocks >= 1 || error("--blocks must be >= 1")
    blocks_per_worker >= 1 || error("--blocks-per-worker must be >= 1")
    threads >= 1 || error("--threads must be >= 1")
    return GateConfig(
        base_dir, head_dir, base_ref, head_ref,
        base_label, head_label, blocks, blocks_per_worker, threads,
        report_path, fail_on_regression, skip_precompile,
    )
end

function git_short_rev(dir::String)
    try
        return strip(read(`git -C $dir rev-parse --short=8 HEAD`, String))
    catch
        return basename(dir)
    end
end

function median_val(xs::AbstractVector{<:Real})
    s = sort(collect(Float64, xs))
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : 0.5 * (s[n ÷ 2] + s[n ÷ 2 + 1])
end

function geomean_val(xs::AbstractVector{Float64})
    isempty(xs) && return NaN
    return exp(sum(log, xs) / length(xs))
end

function fmt_time(ns::Float64)
    isnan(ns) && return "n/a"
    if ns < 1.0e3
        return @sprintf("%.1f ns", ns)
    elseif ns < 1.0e6
        return @sprintf("%.2f us", ns / 1.0e3)
    elseif ns < 1.0e9
        return @sprintf("%.2f ms", ns / 1.0e6)
    else
        return @sprintf("%.3f s", ns / 1.0e9)
    end
end

function fmt_bytes(b::Float64)
    isnan(b) && return "n/a"
    if b == 0.0
        return "0 B"
    elseif b < 10.0
        return @sprintf("%.2f B", b)
    elseif b < 1024.0
        return @sprintf("%d B", round(Int, b))
    elseif b < 1024.0^2
        return @sprintf("%.1f KiB", b / 1024.0)
    elseif b < 1024.0^3
        return @sprintf("%.2f MiB", b / 1024.0^2)
    else
        return @sprintf("%.2f GiB", b / 1024.0^3)
    end
end

function fmt_pct(delta::Float64)
    isnan(delta) && return "n/a"
    return @sprintf("%+.1f%%", delta * 100.0)
end

function escape_md(s::AbstractString)
    clean = replace(String(s), '|' => "\\|", '\n' => ' ', '\r' => ' ')
    return length(clean) > 200 ? clean[1:200] * "..." : clean
end

function julia_cmd(env_overrides::Dict{String, String}, args::Vector{String})
    env = copy(ENV)
    for (k, v) in env_overrides
        env[k] = v
    end
    exe = Base.julia_cmd().exec[1]
    return Cmd(`$exe $args`; env = env)
end

function depot_overlay(overlay_depot::String, shared_depot::String)
    return string(overlay_depot, DEPOT_SEP, shared_depot, DEPOT_SEP)
end

function depot_shared(shared_depot::String)
    return string(shared_depot, DEPOT_SEP)
end

function prepare_arm(name::String, dir::String, overlay_depot::String, shared_depot::String)
    mkpath(overlay_depot)
    println("[abba_gate] Instantiating and caching dependencies for $name ($dir)...")
    flush(stdout)
    inst_env = Dict(
        "JULIA_DEPOT_PATH" => depot_shared(shared_depot),
        "JULIA_PKG_PRECOMPILE_AUTO" => "0",
        "OPENBLAS_NUM_THREADS" => "1",
        "OMP_NUM_THREADS" => "1",
    )
    run(
        julia_cmd(
            inst_env,
            [
                "--startup-file=no",
                "--project=$dir",
                "-e",
                # Precompile third-party dependencies into the shared depot so CI
                # caches persist them across runs, while keeping HomotopyContinuation
                # itself isolated in each arm's overlay depot.
                "using Pkg; Pkg.instantiate(); " *
                    "deps = collect(keys(Pkg.project().dependencies)); " *
                    "!isempty(deps) && Pkg.precompile(deps)",
            ],
        ),
    )

    println("[abba_gate] Precompiling $name into isolated cache...")
    flush(stdout)
    pre_env = Dict(
        "JULIA_DEPOT_PATH" => depot_overlay(overlay_depot, shared_depot),
        "OPENBLAS_NUM_THREADS" => "1",
        "OMP_NUM_THREADS" => "1",
    )
    run(
        julia_cmd(
            pre_env,
            [
                "--startup-file=no",
                "--project=$dir",
                "-e",
                "using Pkg; Pkg.precompile(; strict = true)",
            ],
        ),
    )
    return nothing
end

function read_worker_tsv(path::String)
    rows = WorkerRow[]
    lines = readlines(path)
    for line in @view lines[2:end]
        isempty(line) && continue
        parts = split(line, '\t'; keepempty = true)
        push!(
            rows,
            WorkerRow(
                String(parts[1]),
                String(parts[2]),
                String(parts[3]),
                String(parts[4]),
                parts[5] == "true",
                parse(Float64, parts[6]),
                parse(Float64, parts[7]),
                parse(Float64, parts[8]),
                parse(Float64, parts[9]),
                parse(Float64, parts[10]),
                parse(Int, parts[11]),
                String(parts[12]),
                length(parts) >= 13 ? String(parts[13]) : "",
            ),
        )
    end
    return rows
end

function prepare_frozen_inputs(
        base_dir::String,
        depot_path::String,
        prep_script::String,
        suite_script::String,
        frozen_path::String,
    )
    println("[abba_gate] Generating deterministic frozen start sets on base (1 thread)...")
    flush(stdout)
    env = Dict(
        "JULIA_DEPOT_PATH" => depot_path,
        "OPENBLAS_NUM_THREADS" => "1",
        "OMP_NUM_THREADS" => "1",
    )
    run(
        julia_cmd(
            env,
            [
                "--startup-file=no",
                "--threads=1",
                "--project=$base_dir",
                prep_script,
                "--suite", suite_script,
                "--out", frozen_path,
            ],
        ),
    )
    return nothing
end

mutable struct WorkerProcess
    proc::Base.Process
end

function start_worker(
        dir::String,
        depot_path::String,
        worker_script::String,
        suite_script::String,
        frozen_path::String,
        threads::Int,
    )
    env = Dict(
        "JULIA_DEPOT_PATH" => depot_path,
        "OPENBLAS_NUM_THREADS" => "1",
        "OMP_NUM_THREADS" => "1",
    )
    args = [
        "--startup-file=no",
        "--threads=$threads",
        "--project=$dir",
        worker_script,
        "--suite", suite_script,
        "--frozen", frozen_path,
    ]
    threads <= 1 && push!(args, "--no-threaded")

    cmd = pipeline(julia_cmd(env, args); stderr = stderr)
    proc = open(cmd, "r+")

    while true
        eof(proc) && error("Benchmark worker exited before becoming ready ($dir)")
        line = strip(readline(proc))
        line == READY_SENTINEL && break
    end
    return WorkerProcess(proc)
end

function run_worker_block(w::WorkerProcess, out_tsv::String)
    println(w.proc, "RUN ", out_tsv)
    flush(w.proc)
    while true
        eof(w.proc) && error("Benchmark worker exited unexpectedly while running $out_tsv")
        line = strip(readline(w.proc))
        line == DONE_SENTINEL && break
    end
    return read_worker_tsv(out_tsv)
end

function stop_worker(w::WorkerProcess)
    try
        if isopen(w.proc)
            println(w.proc, "QUIT")
            flush(w.proc)
            close(w.proc)
        end
    catch
    end
    try
        wait(w.proc)
    catch
    end
    return nothing
end

function rel_byte_delta(b::Float64, h::Float64)
    if b == 0.0
        return h == 0.0 ? 0.0 : Inf
    end
    return (h - b) / b
end

function evaluate_results(
        base_blocks::Vector{Vector{WorkerRow}},
        head_blocks::Vector{Vector{WorkerRow}},
    )
    results = CaseResult[]
    nblocks = length(head_blocks)
    head_first = head_blocks[1]

    base_maps = [Dict(r.key => r for r in blk) for blk in base_blocks]
    head_maps = [Dict(r.key => r for r in blk) for blk in head_blocks]

    head_keys = Set(r.key for r in head_first)
    removed_keys = sort!(String[r.key for r in base_blocks[1] if !(r.key in head_keys)])

    for template in head_first
        k = template.key
        h_rows = [m[k] for m in head_maps]
        b_rows = [get(m, k, nothing) for m in base_maps]

        head_err_idx = findfirst(r -> r.status != "OK", h_rows)
        if head_err_idx !== nothing
            push!(
                results,
                CaseResult(
                    k, template.group, template.name, template.threaded,
                    Float64[], Float64[], Float64[], Float64[],
                    NaN, NaN, NaN, NaN, NaN, NaN,
                    false, false, false, false,
                    h_rows[head_err_idx].error, "", false,
                ),
            )
            continue
        end

        if all(isnothing, b_rows)
            h_times = Float64[r.min_ns for r in h_rows]
            h_bytes = Float64[r.min_bytes for r in h_rows]
            push!(
                results,
                CaseResult(
                    k, template.group, template.name, template.threaded,
                    Float64[], h_times, Float64[], h_bytes,
                    NaN, median_val(h_times), NaN, median_val(h_bytes),
                    NaN, NaN, false, false, false, false,
                    "", "", true,
                ),
            )
            continue
        end

        base_err_idx = findfirst(r -> r === nothing || r.status != "OK", b_rows)
        if base_err_idx !== nothing
            err_msg = b_rows[base_err_idx] === nothing ? "missing in block $base_err_idx" : b_rows[base_err_idx].error
            h_times = Float64[r.min_ns for r in h_rows]
            h_bytes = Float64[r.min_bytes for r in h_rows]
            push!(
                results,
                CaseResult(
                    k, template.group, template.name, template.threaded,
                    Float64[], h_times, Float64[], h_bytes,
                    NaN, median_val(h_times), NaN, median_val(h_bytes),
                    NaN, NaN, false, false, false, false,
                    "", err_msg, false,
                ),
            )
            continue
        end

        b_times = Float64[r.min_ns for r in b_rows]
        h_times = Float64[r.min_ns for r in h_rows]
        b_bytes = Float64[r.min_bytes for r in b_rows]
        h_bytes = Float64[r.min_bytes for r in h_rows]

        deltas = [(h_times[i] - b_times[i]) / b_times[i] for i in 1:nblocks]
        med_b = median_val(b_times)
        med_h = median_val(h_times)
        med_bb = median_val(b_bytes)
        med_hb = median_val(h_bytes)

        t_thr = template.time_threshold
        t_flr = template.time_floor_ns
        time_reg = all(d -> d > t_thr, deltas) && (med_h - med_b > t_flr)
        time_win = all(d -> d < -t_thr, deltas) && (med_b - med_h > t_flr)

        m_thr = template.mem_threshold
        m_flr = Float64(template.mem_floor_bytes)
        mem_deltas = [rel_byte_delta(b_bytes[i], h_bytes[i]) for i in 1:nblocks]
        if med_bb == 0.0
            mem_reg = all(>(0.0), h_bytes)
            mem_win = false
        else
            mem_reg = all(d -> d > m_thr, mem_deltas) && (med_hb - med_bb > m_flr)
            mem_win = (all(>(0.0), b_bytes) && all(==(0.0), h_bytes)) ||
                (all(d -> d < -m_thr, mem_deltas) && (med_bb - med_hb > m_flr))
        end

        push!(
            results,
            CaseResult(
                k, template.group, template.name, template.threaded,
                b_times, h_times, b_bytes, h_bytes,
                med_b, med_h, med_bb, med_hb,
                minimum(deltas), maximum(deltas),
                time_reg, time_win, mem_reg, mem_win,
                "", "", false,
            ),
        )
    end

    valid = [r for r in results if !isempty(r.base_times) && !isempty(r.head_times)]
    valid_1t = [r for r in valid if !r.threaded]
    block_gm_all = Float64[
        geomean_val(Float64[r.head_times[b] / r.base_times[b] for r in valid])
            for b in 1:nblocks
    ]
    block_gm_1t = Float64[
        geomean_val(Float64[r.head_times[b] / r.base_times[b] for r in valid_1t])
            for b in 1:nblocks
    ]
    reg_1t = !isempty(valid_1t) && all(g -> g > 1.0 + AGGREGATE_1T_THRESHOLD, block_gm_1t)
    reg_all = !isempty(valid) && all(g -> g > 1.0 + AGGREGATE_ALL_THRESHOLD, block_gm_all)

    agg = AggregateCheck(
        length(valid), length(valid_1t), block_gm_1t, block_gm_all,
        reg_1t, reg_all, removed_keys,
    )
    return results, agg
end

function status_label(r::CaseResult)
    !isempty(r.head_error) && return "ERROR"
    !isempty(r.base_error) && return "BASE_ERROR"
    r.is_new && return "NEW"
    if r.time_reg && r.mem_reg
        return "REGRESSION (time+alloc)"
    elseif r.time_reg
        return "REGRESSION (time)"
    elseif r.mem_reg
        return "REGRESSION (alloc)"
    elseif r.time_win && r.mem_win
        return "IMPROVEMENT (time+alloc)"
    elseif r.time_win
        return "IMPROVEMENT (time)"
    elseif r.mem_win
        return "IMPROVEMENT (alloc)"
    else
        return "same"
    end
end

function is_regression(r::CaseResult)
    return !isempty(r.head_error) || !isempty(r.base_error) || r.time_reg || r.mem_reg
end

function is_improvement(r::CaseResult)
    return !is_regression(r) && !r.is_new && (r.time_win || r.mem_win)
end

function has_gate_failure(results::Vector{CaseResult}, agg::AggregateCheck)
    return any(is_regression, results) || agg.reg_1t || agg.reg_all || agg.n_compared == 0
end

function render_report(
        results::Vector{CaseResult},
        agg::AggregateCheck,
        base_label::String,
        head_label::String,
        blocks::Int,
        blocks_per_worker::Int,
        threads::Int,
        elapsed_s::Float64,
    )
    regs = filter(is_regression, results)
    wins = filter(is_improvement, results)
    failed = has_gate_failure(results, agg)
    med_gm_all = isempty(agg.block_geomean_all) ? NaN : median_val(agg.block_geomean_all)
    med_gm_1t = isempty(agg.block_geomean_1t) ? NaN : median_val(agg.block_geomean_1t)

    n_fail_reasons = length(regs) + (agg.reg_1t ? 1 : 0) + (agg.reg_all ? 1 : 0) + (agg.n_compared == 0 ? 1 : 0)

    io = IOBuffer()
    println(io, "<!-- hc-benchmark-gate -->")
    if failed
        println(io, "## Benchmark Regression Gate: FAILED ($n_fail_reasons failure$(n_fail_reasons == 1 ? "" : "s"))")
    elseif !isempty(wins)
        println(io, "## Benchmark Regression Gate: PASSED ($(length(wins)) improvement$(length(wins) == 1 ? "" : "s"), 0 regressions)")
    else
        println(io, "## Benchmark Regression Gate: PASSED (no robust changes)")
    end
    println(io)
    println(io, "- **Comparison:** `", base_label, "` (base) vs `", head_label, "` (head)")
    println(
        io,
        "- **Design:** ", blocks, " interleaved ABBA blocks (", blocks_per_worker,
        " blocks/worker pair, same runner), 1T + ", threads, "T suites, Julia ", VERSION,
        ", total ", @sprintf("%.1f s", elapsed_s),
    )
    println(
        io,
        "- **Geometric mean (head / base):** 1T `",
        isnan(med_gm_1t) ? "n/a" : @sprintf("%.3fx", med_gm_1t), "` (", fmt_pct(med_gm_1t - 1.0),
        "), all `", isnan(med_gm_all) ? "n/a" : @sprintf("%.3fx", med_gm_all), "` (",
        fmt_pct(med_gm_all - 1.0), "), compared ", agg.n_compared, "/", length(results), " cases",
    )
    println(
        io,
        "- **Rule:** Fails on any per-case time/allocation regression observed in **every** ABBA block (above threshold + floor), any zero-alloc kernel starting to allocate, any aggregate geomean slowdown (> +3% 1T / +4% all across every block), or any benchmark error.",
    )
    println(io)

    if failed
        println(io, "### Failures")
        println(io)
        if agg.n_compared == 0
            println(io, "- **NO COMPARED BENCHMARKS:** 0 cases ran cleanly on both base and head.")
        end
        if agg.reg_1t
            lo, hi = minimum(agg.block_geomean_1t) - 1.0, maximum(agg.block_geomean_1t) - 1.0
            println(
                io,
                "- **AGGREGATE 1T REGRESSION:** geometric mean ",
                fmt_pct(med_gm_1t - 1.0), " (blocks ", fmt_pct(lo), " .. ", fmt_pct(hi),
                ", threshold +", round(Int, AGGREGATE_1T_THRESHOLD * 100), "%)",
            )
        end
        if agg.reg_all
            lo, hi = minimum(agg.block_geomean_all) - 1.0, maximum(agg.block_geomean_all) - 1.0
            println(
                io,
                "- **AGGREGATE ALL REGRESSION:** geometric mean ",
                fmt_pct(med_gm_all - 1.0), " (blocks ", fmt_pct(lo), " .. ", fmt_pct(hi),
                ", threshold +", round(Int, AGGREGATE_ALL_THRESHOLD * 100), "%)",
            )
        end
        if !isempty(regs)
            println(io)
            println(io, "| Benchmark | Base | Head | Change | Block range | Alloc (base -> head) | Reason |")
            println(io, "| --- | ---: | ---: | ---: | --- | --- | --- |")
            for r in regs
                if !isempty(r.head_error)
                    println(io, "| `", r.key, "` | n/a | ERROR | n/a | n/a | n/a | head: ", escape_md(r.head_error), " |")
                elseif !isempty(r.base_error)
                    println(io, "| `", r.key, "` | ERROR | ", fmt_time(r.med_head_ns), " | n/a | n/a | n/a | base: ", escape_md(r.base_error), " |")
                else
                    pct = fmt_pct((r.med_head_ns - r.med_base_ns) / r.med_base_ns)
                    rng = "$(fmt_pct(r.min_delta)) .. $(fmt_pct(r.max_delta))"
                    alloc = "$(fmt_bytes(r.med_base_bytes)) -> $(fmt_bytes(r.med_head_bytes))"
                    println(
                        io,
                        "| `", r.key, "` | ", fmt_time(r.med_base_ns), " | ", fmt_time(r.med_head_ns),
                        " | **", pct, "** | ", rng, " | ", alloc, " | **", status_label(r), "** |",
                    )
                end
            end
        end
        println(io)
    end

    if !isempty(agg.removed_keys)
        println(io, "_Removed benchmarks relative to base:_ ", join(["`$k`" for k in agg.removed_keys], ", "))
        println(io)
    end

    println(io, "### All Benchmarks (", length(results), " cases)")
    println(io)
    println(io, "| Benchmark | Base | Head | Change | Block range | Alloc (base -> head) | Status |")
    println(io, "| --- | ---: | ---: | ---: | --- | --- | --- |")
    for r in results
        if !isempty(r.head_error)
            println(io, "| `", r.key, "` | n/a | ERROR | n/a | n/a | n/a | **ERROR** |")
        elseif !isempty(r.base_error)
            println(io, "| `", r.key, "` | ERROR | ", fmt_time(r.med_head_ns), " | n/a | n/a | n/a | **BASE_ERROR** |")
        elseif r.is_new
            println(
                io,
                "| `", r.key, "` | n/a | ", fmt_time(r.med_head_ns), " | new | n/a | n/a -> ",
                fmt_bytes(r.med_head_bytes), " | NEW |",
            )
        else
            pct = fmt_pct((r.med_head_ns - r.med_base_ns) / r.med_base_ns)
            rng = "$(fmt_pct(r.min_delta)) .. $(fmt_pct(r.max_delta))"
            alloc = "$(fmt_bytes(r.med_base_bytes)) -> $(fmt_bytes(r.med_head_bytes))"
            st = status_label(r)
            st_fmt = is_regression(r) ? "**$st**" : (is_improvement(r) ? "**$st**" : st)
            println(
                io,
                "| `", r.key, "` | ", fmt_time(r.med_base_ns), " | ", fmt_time(r.med_head_ns),
                " | ", pct, " | ", rng, " | ", alloc, " | ", st_fmt, " |",
            )
        end
    end
    println(io)
    println(io, "_Generated ", format(now(UTC), "yyyy-mm-dd HH:MM:SS"), " UTC_")
    return String(take!(io))
end

function render_crash_report(stage::String, err, base_label::String, head_label::String)
    io = IOBuffer()
    println(io, "<!-- hc-benchmark-gate -->")
    println(io, "## Benchmark Regression Gate: ERROR")
    println(io)
    println(io, "- **Comparison:** `", base_label, "` (base) vs `", head_label, "` (head)")
    println(io, "- **Failing stage:** `", stage, "`")
    println(io, "- **Error:** `", escape_md(sprint(showerror, err)), "`")
    println(io)
    println(io, "_Generated ", format(now(UTC), "yyyy-mm-dd HH:MM:SS"), " UTC_")
    return String(take!(io))
end

function write_report_file(path::String, content::String)
    isempty(path) && return nothing
    mkpath(dirname(path))
    write(path, content)
    return nothing
end

function main()
    cfg = parse_gate_args(ARGS)
    t_start = time()
    work = mktempdir(; prefix = "hc_abba_")
    created_worktrees = String[]
    repo_root = normpath(joinpath(@__DIR__, ".."))
    stage = "setup"
    base_label = isempty(cfg.base_label) ? cfg.base_ref : cfg.base_label
    head_label = isempty(cfg.head_label) ? cfg.head_ref : cfg.head_label

    try
        base_dir = cfg.base_dir
        head_dir = cfg.head_dir
        if isempty(base_dir)
            base_dir = joinpath(work, "wt_base")
            run(`git -C $repo_root worktree add --detach $base_dir $(cfg.base_ref)`)
            push!(created_worktrees, base_dir)
        end
        if isempty(head_dir)
            if cfg.head_ref == "HEAD" && isempty(strip(read(`git -C $repo_root status --porcelain`, String)))
                head_dir = repo_root
            else
                head_dir = joinpath(work, "wt_head")
                run(`git -C $repo_root worktree add --detach $head_dir $(cfg.head_ref)`)
                push!(created_worktrees, head_dir)
            end
        end

        base_label = isempty(cfg.base_label) ? git_short_rev(base_dir) : cfg.base_label
        head_label = isempty(cfg.head_label) ? git_short_rev(head_dir) : cfg.head_label

        shared_depot = first(DEPOT_PATH)
        depot_base = joinpath(work, "depot_base")
        depot_head = joinpath(work, "depot_head")

        if !cfg.skip_precompile
            stage = "precompile_base"
            prepare_arm("base ($base_label)", base_dir, depot_base, shared_depot)
            stage = "precompile_head"
            prepare_arm("head ($head_label)", head_dir, depot_head, shared_depot)
        end

        depot_base_path = cfg.skip_precompile ? depot_shared(shared_depot) : depot_overlay(depot_base, shared_depot)
        depot_head_path = cfg.skip_precompile ? depot_shared(shared_depot) : depot_overlay(depot_head, shared_depot)

        prep_script = joinpath(head_dir, "benchmark", "prepare_frozen_inputs.jl")
        worker_script = joinpath(head_dir, "benchmark", "abba_worker.jl")
        suite_script = joinpath(head_dir, "benchmark", "suite.jl")
        frozen_path = joinpath(work, "frozen_inputs.jls")

        stage = "prepare_frozen_inputs"
        prepare_frozen_inputs(
            base_dir, depot_base_path, prep_script, suite_script, frozen_path,
        )

        base_blocks = Vector{Vector{WorkerRow}}(undef, cfg.blocks)
        head_blocks = Vector{Vector{WorkerRow}}(undef, cfg.blocks)

        b = 1
        while b <= cfg.blocks
            b_end = min(b + cfg.blocks_per_worker - 1, cfg.blocks)
            stage = "workers_blocks_$(b)_to_$(b_end)"
            println("[abba_gate] Starting worker pair for blocks $b..$b_end/$(cfg.blocks)...")
            flush(stdout)
            w_base = start_worker(base_dir, depot_base_path, worker_script, suite_script, frozen_path, cfg.threads)
            w_head = start_worker(head_dir, depot_head_path, worker_script, suite_script, frozen_path, cfg.threads)
            try
                for blk in b:b_end
                    order = isodd(blk) ? (:base, :head) : (:head, :base)
                    stage = "block_$(blk)"
                    println("[abba_gate] Block $blk/$(cfg.blocks): $(order[1]) -> $(order[2])")
                    flush(stdout)
                    for arm in order
                        out_tsv = joinpath(work, "b$(blk)_$(arm).tsv")
                        if arm == :base
                            base_blocks[blk] = run_worker_block(w_base, out_tsv)
                        else
                            head_blocks[blk] = run_worker_block(w_head, out_tsv)
                        end
                    end
                end
            finally
                stop_worker(w_base)
                stop_worker(w_head)
            end
            b = b_end + 1
        end

        stage = "evaluate"
        results, agg = evaluate_results(base_blocks, head_blocks)
        elapsed_s = time() - t_start
        report = render_report(
            results, agg, base_label, head_label, cfg.blocks, cfg.blocks_per_worker, cfg.threads, elapsed_s,
        )

        println()
        println(report)
        write_report_file(cfg.report_path, report)

        regs = filter(is_regression, results)
        if get(ENV, "GITHUB_ACTIONS", "") == "true"
            if agg.n_compared == 0
                println("::error::No benchmark cases compared cleanly between base and head.")
            end
            if agg.reg_1t
                println("::error::Robust aggregate 1T slowdown: $(fmt_pct(median_val(agg.block_geomean_1t) - 1.0))")
            end
            if agg.reg_all
                println("::error::Robust aggregate overall slowdown: $(fmt_pct(median_val(agg.block_geomean_all) - 1.0))")
            end
            for r in regs
                if !isempty(r.head_error)
                    println("::error::Benchmark $(r.key) failed on head: $(r.head_error)")
                elseif !isempty(r.base_error)
                    println("::error::Benchmark $(r.key) failed on base: $(r.base_error)")
                else
                    pct = fmt_pct((r.med_head_ns - r.med_base_ns) / r.med_base_ns)
                    println(
                        "::error::Robust $(status_label(r)) in $(r.key): " *
                            "$(fmt_time(r.med_base_ns)) -> $(fmt_time(r.med_head_ns)) ($pct), " *
                            "alloc $(fmt_bytes(r.med_base_bytes)) -> $(fmt_bytes(r.med_head_bytes))",
                    )
                end
            end
        end

        if cfg.fail_on_regression && has_gate_failure(results, agg)
            exit(1)
        end
    catch err
        crash_report = render_crash_report(stage, err, base_label, head_label)
        write_report_file(cfg.report_path, crash_report)
        if get(ENV, "GITHUB_ACTIONS", "") == "true"
            println("::error::ABBA benchmark gate crashed in $stage: $(sprint(showerror, err))")
        end
        rethrow()
    finally
        for wt in created_worktrees
            try
                run(`git -C $repo_root worktree remove --force $wt`)
            catch
            end
        end
        rm(work; recursive = true, force = true)
    end
    return nothing
end

main()
