# Persistent worker process executed by `benchmark/abba_gate.jl` for one commit.
# Builds and warms up the full suite once, then executes timed measurement blocks on demand
# via stdin commands (`RUN <out_tsv>` / `QUIT`) using unique stdout sentinels.

const READY_SENTINEL = "__HC_ABBA_READY__"
const DONE_SENTINEL = "__HC_ABBA_DONE__"

function parse_worker_args(args::Vector{String})
    suite_path = ""
    frozen_path = ""
    include_threaded = true
    single_out = ""
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--suite" && i < length(args)
            suite_path = args[i + 1]
            i += 2
        elseif arg == "--frozen" && i < length(args)
            frozen_path = args[i + 1]
            i += 2
        elseif arg == "--no-threaded"
            include_threaded = false
            i += 1
        elseif arg == "--out" && i < length(args)
            single_out = args[i + 1]
            i += 2
        else
            error("Unknown argument: $arg")
        end
    end
    isempty(suite_path) && error("--suite is required")
    return (
        suite_path = suite_path,
        frozen_path = frozen_path,
        include_threaded = include_threaded,
        single_out = single_out,
    )
end

const WORKER_CFG = parse_worker_args(ARGS)
include(WORKER_CFG.suite_path)

@noinline function run_micro_loop(f::F, inner::Int) where {F}
    for _ in 1:inner
        f()
    end
    return nothing
end

function warmup_case(c::BenchmarkCase{F}) where {F}
    f = c.fn
    if c.kind == MICRO
        for _ in 1:c.warmup
            run_micro_loop(f, c.inner)
        end
    else
        for _ in 1:c.warmup
            f()
        end
    end
    return nothing
end

function measure_case(c::BenchmarkCase{F}) where {F}
    f = c.fn
    if c.kind == MICRO
        run_micro_loop(f, c.inner)
        best_ns = Inf
        best_bytes_per_call = Inf
        for _ in 1:c.reps
            b = @timed run_micro_loop(f, c.inner)
            ns = (b.time * 1.0e9) / c.inner
            bpc = b.bytes / c.inner
            ns < best_ns && (best_ns = ns)
            bpc < best_bytes_per_call && (best_bytes_per_call = bpc)
        end
        return (ns = best_ns, bytes = best_bytes_per_call)
    else
        GC.gc()
        times = Vector{Float64}(undef, c.reps)
        allocs = Vector{Float64}(undef, c.reps)
        for i in 1:c.reps
            b = @timed f()
            times[i] = b.time * 1.0e9
            allocs[i] = Float64(b.bytes)
        end
        # Select the median-time sample so GC/contention regressions are not masked
        # and `(ns, bytes)` come from the same representative execution.
        perm = sortperm(times)
        mid = perm[(length(perm) + 1) ÷ 2]
        return (ns = times[mid], bytes = allocs[mid])
    end
end

function sanitize_field(s::AbstractString)
    clean = replace(String(s), '\t' => ' ', '\n' => ' ', '\r' => ' ')
    return length(clean) > 200 ? clean[1:200] * "..." : clean
end

function run_measurement_pass(
        cases::Vector{BenchmarkCase},
        build_errors::Dict{String, String},
        warmup_errors::Dict{String, String},
        out_path::String,
    )
    open(out_path, "w") do io
        println(
            io,
            "key\tgroup\tname\tkind\tthreaded\tmin_ns\tmin_bytes\ttime_threshold\ttime_floor_ns\tmem_threshold\tmem_floor_bytes\tstatus\terror",
        )
        for (k, msg) in sort!(collect(build_errors); by = first)
            grp = first(split(k, '/'))
            println(
                io,
                join(
                    (
                        k, grp, "__setup__", "macro", "false",
                        "NaN", "-1.0", "0.08", "0.0", "0.05", "0",
                        "ERROR", sanitize_field(msg),
                    ),
                    '\t',
                ),
            )
        end
        for c in cases
            key = "$(c.group)/$(c.name)"
            kind_str = c.kind == MICRO ? "micro" : "macro"
            if haskey(warmup_errors, key)
                println(
                    io,
                    join(
                        (
                            key, c.group, c.name, kind_str, string(c.threaded),
                            "NaN", "-1.0",
                            string(c.time_threshold), string(c.time_floor_ns),
                            string(c.mem_threshold), string(c.mem_floor_bytes),
                            "ERROR", warmup_errors[key],
                        ),
                        '\t',
                    ),
                )
                continue
            end
            try
                r = measure_case(c)
                println(
                    io,
                    join(
                        (
                            key, c.group, c.name, kind_str, string(c.threaded),
                            string(r.ns), string(r.bytes),
                            string(c.time_threshold), string(c.time_floor_ns),
                            string(c.mem_threshold), string(c.mem_floor_bytes),
                            "OK", "",
                        ),
                        '\t',
                    ),
                )
            catch err
                msg = sanitize_field(sprint(showerror, err))
                println(
                    io,
                    join(
                        (
                            key, c.group, c.name, kind_str, string(c.threaded),
                            "NaN", "-1.0",
                            string(c.time_threshold), string(c.time_floor_ns),
                            string(c.mem_threshold), string(c.mem_floor_bytes),
                            "ERROR", msg,
                        ),
                        '\t',
                    ),
                )
            end
        end
    end
    return nothing
end

function run_worker()
    build_errors = Dict{String, String}()
    cases = build_suite(;
        threaded = false,
        include_threaded = WORKER_CFG.include_threaded,
        frozen_path = WORKER_CFG.frozen_path,
        build_errors = build_errors,
    )
    warmup_errors = Dict{String, String}()
    for c in cases
        key = "$(c.group)/$(c.name)"
        try
            warmup_case(c)
        catch err
            warmup_errors[key] = sanitize_field(sprint(showerror, err))
        end
    end

    if !isempty(WORKER_CFG.single_out)
        run_measurement_pass(cases, build_errors, warmup_errors, WORKER_CFG.single_out)
        return nothing
    end

    println(READY_SENTINEL)
    flush(stdout)

    for line in eachline(stdin)
        cmd = strip(line)
        isempty(cmd) && continue
        if cmd == "QUIT"
            break
        elseif startswith(cmd, "RUN ")
            out_path = String(strip(cmd[5:end]))
            run_measurement_pass(cases, build_errors, warmup_errors, out_path)
            println(DONE_SENTINEL)
            flush(stdout)
        else
            error("Unknown worker command: $cmd")
        end
    end
    return nothing
end

run_worker()
