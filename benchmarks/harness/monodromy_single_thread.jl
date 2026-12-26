# Julia --threads=1 --project=. benchmarks/harness/monodromy_single_thread.jl
# The 14 README systems, one worker, no orbit or conjugation shortcuts.
# Time the full public solve with certification. Exclude input construction,
# compilation warm-up and output comparisons. Use --pipe for paired runs.
using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Random, SHA
import Arblib
include("load_system.jl")

const MONODROMY_CASES = [
    ("tier_a/wnt_shuttle_19v_crn", 9),
    ("tier_a/nash_game_3x3x3", 10),
    ("tier_c/decomposable_ex13_wreath_fiber_50", 50),
    ("tier_a/triangulation_4view", 142),
    ("tier_a/chicago_trifocal", 312),
    ("hcjl/tritangents", 720),
    ("tier_a/steiner_conics", 3264),
    ("hcjl/fano_quintic_lines", 2875),
    ("tier_a/coupled_cluster_grassmannian_3_7", 2883),
    ("tier_a/line_multiview_m5", 3651),
    ("tier_a/phylo_cfn_5leaf_binary_ml", 5344),
    ("tier_a/alt_nine_point_four_bar", 8652),
    ("tier_b/helton_vinnikov_quintic_det", 33280),
    ("tier_b/genus5_quadritangents_32v", 11904),
]

function solution_digest(r)
    io = IOBuffer()
    write(io, r.parameters)
    for x in solutions(r)
        write(io, x)
    end
    return bytes2hex(sha256(take!(io)))
end

function disk_digest(c)
    io = IOBuffer()
    write(io, c.classes)
    for cert in certificates(c)
        write(io, cert.index, cert.certified, cert.real, cert.precision)
        for box in (cert.enclosure, cert.uniqueness), b in box
            write(io, b.m, b.r)
        end
        # The Float64 disks are only comparison data for an Arb proof.
        # Include the exact bounds at the original precision in the digest.
        for box in (cert.arb_enclosure, cert.arb_uniqueness)
            write(io, !isnothing(box))
            isnothing(box) && continue
            for z in box
                for part in (Arblib.realref(z), Arblib.imagref(z))
                    data = Arblib.dump_string(part)
                    write(io, sizeof(data), data)
                end
            end
        end
    end
    return bytes2hex(sha256(take!(io)))
end

const MONODROMY_HEADER = join(
    (
        "case", "system", "seed", "rep", "time_s", "bytes",
        "gc_s", "compile_s", "target", "solutions", "distinct", "status", "paths",
        "failures", "repairs", "cycles", "proofs", "arb", "seed_s", "track_s",
        "dedup_s", "lift_s", "solution_sha256", "disk_sha256", "discarded", "fast_hits",
    ), '\t'
)

function benchmark_monodromy(F, i, seed, rep)
    path, target = MONODROMY_CASES[i]
    Random.seed!(seed)
    # A short run on each input warms the code and the symbolic caches.
    # Timed runs always start a new discovery graph and run to completion.
    stop = rep == 0 ? ((_, _, s) -> s.tracked_paths >= 256) : nothing
    GC.gc()
    t = @timed monodromy_solve(
        F; expected = target, seed, workers = 1, certify = :auto,
        symmetry = nothing, conjugation = false, stop_callback = stop, show_progress = false
    )
    r = t.value
    s, c = r.statistics, certification(r)
    @assert r.workers == 1 && r.symmetry === nothing
    if rep != 0
        @assert is_complete(r) && distinctness_proven(c)
        @assert nsolutions(r) == ndistinct_certified(c) == target
    end
    println(
        join(
            (
                i, basename(path), seed, rep, t.time, t.bytes, t.gctime, t.compile_time,
                target, nsolutions(r), ndistinct_certified(c), r.status, s.tracked_paths,
                s.tracking_failures, s.jump_collisions_repaired, s.completed_cycles,
                s.krawczyk_certifications, s.arb_escalations, s.seconds[:seed], s.seconds[:track],
                s.seconds[:dedup], s.seconds[:lift], solution_digest(r), disk_digest(c),
                s.discarded_uncertified, s.duplicate_fast_hits,
            ), '\t'
        )
    )
    return flush(stdout)
end

function monodromy_bench_main()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    println(stderr, "Julia ", VERSION, " on ", Sys.CPU_NAME)
    println(MONODROMY_HEADER)
    flush(stdout)
    inputs = Dict{Int, InterpretedSystem}()
    function measure(i, seed, rep)
        F = get!(inputs, i) do
            sys = load_system(first(MONODROMY_CASES[i]) * ".toml")
            InterpretedSystem(build_system(sys, Variable, System))
        end
        return benchmark_monodromy(F, i, seed, rep)
    end
    return if "--pipe" in ARGS
        for line in eachline(stdin)
            measure(parse.(Int, split(line))...)
        end
    else
        seed = parse(Int, get(ENV, "HC_SEED", "1"))
        reps = parse(Int, get(ENV, "HC_REPS", "3"))
        for i in eachindex(MONODROMY_CASES), rep in 0:reps
            measure(i, seed, rep)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && monodromy_bench_main()
