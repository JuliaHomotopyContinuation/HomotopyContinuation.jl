# Breiding et al. (2026, arXiv:2601.04383v3) §4.2: 3RPR Parallel Manipulator Benchmarks
#
# Usage:
#   julia --project=. -t 8 benchmarks/nag/3rpr.jl [2p|3pc|3pA|all] [--workers=N] [--warmup=1] [--runs=3] \
#       [--max-time=SEC] [--max-loops=80] [--max-no-progress=6] [--max-points=4000] [--no-progress]
#
# Examples:
#   julia --project=. -t 8 benchmarks/nag/3rpr.jl 2p              # 2-param (c1, c2), deg Δ = 12
#   julia --project=. -t 8 benchmarks/nag/3rpr.jl 3pc             # 3-param (c1, c2, c3), deg Δ = 12
#   julia --project=. -t 8 benchmarks/nag/3rpr.jl 3pA             # 3-param (c1, c2, A2), deg Δ = 24 (full run)
#   julia --project=. -t 8 benchmarks/nag/3rpr.jl all --warmup=1 --runs=3

module Benchmark3RPR

using LinearAlgebra, Printf, HomotopyContinuation

function build_3rpr_equations()
    @var p1 p2 phi1 phi2 c1 c2 c3 A2
    # Fixed geometric parameters from Breiding et al. (2026) §4.2 eq. (4.5)
    a2 = 1.4; a3 = 0.7; b3 = 1.0; A3 = 0.9; B3 = 0.6

    g1 = phi1^2 + phi2^2 - 1
    g2 = p1^2 + p2^2 - 2*(a3*p1 + b3*p2)*phi1 + 2*(b3*p1 - a3*p2)*phi2 + a3^2 + b3^2 - c1
    g3 = p1^2 + p2^2 - 2*A2*p1 +
         2*((a2 - a3)*p1 - b3*p2 + A2*a3 - A2*a2)*phi1 +
         2*(b3*p1 + (a2 - a3)*p2 - A2*b3)*phi2 +
         (a2 - a3)^2 + b3^2 + A2^2 - c2
    g4 = p1^2 + p2^2 - 2*(A3*p1 + B3*p2) + A3^2 + B3^2 - c3
    (; p1, p2, phi1, phi2, c1, c2, c3, A2, g = [g1, g2, g3, g4])
end

function find_smooth_critical_seed(eq)
    z_vars = [eq.p1, eq.p2, eq.phi1, eq.phi2]
    g_2p = [subs(e, [eq.A2, eq.c3] => [1.6, 1.0]) for e in eq.g]
    G_2p = System(g_2p, z_vars, [eq.c1, eq.c2])
    detJ_2p = det(ModelKit.jacobian(G_2p))
    # g1, g4, detJ_2p are independent of (c1, c2), so slicing phi1 gives an exact smooth seed
    S_seed = System([g_2p[1], g_2p[4], detJ_2p, eq.phi1 - 0.6 - 0.1im], z_vars)
    R_seed = solve(S_seed; start_system = :total_degree, seed = 10, progress = false)
    z0 = first(r.x for r in R_seed.records if is_success(r))
    c1_0 = ComplexF64(subs(g_2p[2] + eq.c1, z_vars => z0))
    c2_0 = ComplexF64(subs(g_2p[3] + eq.c2, z_vars => z0))
    (; c1_0, c2_0, z0)
end

function count_real_roots(G_param::System, param_vals::AbstractVector{<:Real})
    S = System(subs(expressions(G_param), parameters(G_param) => Float64.(param_vals)), variables(G_param))
    R = solve(S; start_system = :total_degree, seed = 1, progress = false)
    count(r -> is_success(r) && maximum(abs ∘ imag, r.x) < 1e-6, R.records)
end

function heading(title::String, subtitle::String)
    if stdout isa Base.TTY && !haskey(ENV, "NO_COLOR")
        printstyled("\n  ══  $title\n"; color = :light_blue, bold = true)
    else
        println("\n  ══  $title")
    end
    println("      ", subtitle, "\n")
    flush(stdout)
end

function median_val(v::Vector{Float64})
    s = sort(v)
    n = length(s)
    isodd(n) ? s[(n + 1) ÷ 2] : 0.5 * (s[n ÷ 2] + s[n ÷ 2 + 1])
end

function fmt_sec(t::Float64)
    t < 0.01 ? @sprintf("%.4f s", t) : t < 1.0 ? @sprintf("%.3f s", t) : @sprintf("%.2f s", t)
end

function measure_runs(f; warmup::Int = 1, runs::Int = 3)
    runs >= 1 || throw(ArgumentError("runs must be >= 1"))
    warmup >= 0 || throw(ArgumentError("warmup must be >= 0"))
    for _ in 1:warmup
        f(false)
    end
    t_pw = Vector{Float64}(undef, runs)
    t_comp = Vector{Float64}(undef, runs)
    t_tot = Vector{Float64}(undef, runs)
    local last_val
    for r in 1:runs
        last_val = f(r == 1)
        t_pw[r] = last_val.t_pw
        t_comp[r] = last_val.t_comp
        t_tot[r] = last_val.t_pw + last_val.t_comp
    end
    (; value = last_val,
       pw_med = median_val(t_pw), pw_min = minimum(t_pw), pw_max = maximum(t_pw),
       comp_med = median_val(t_comp), comp_min = minimum(t_comp), comp_max = maximum(t_comp),
       tot_med = median_val(t_tot), tot_min = minimum(t_tot), tot_max = maximum(t_tot),
       warmup, runs)
end

function summarize_complement(name::String, m, G_param::System, workers::Int)
    PW = m.value.PW
    C = m.value.C
    idx0 = count(rp -> rp.index == 0, C.routing_points)
    tot_evals = C.stats.newton_hits + C.stats.homotopy_fallbacks
    hit_pct = tot_evals > 0 ? round(100.0 * C.stats.newton_hits / tot_evals; digits = 2) : 100.0
    rcounts = [count_real_roots(G_param, pt) for pt in region_samples(C)]
    uniq_counts = sort!(unique(rcounts))

    println()
    println("  Summary ($name, workers = $workers, $(m.runs) runs, $(m.warmup) warmup):")
    println("    PW = $PW  (trace_err = $(@sprintf("%.1e", PW.trace_error)))")
    println("    Pseudo-witness time     : median $(fmt_sec(m.pw_med))  (min $(fmt_sec(m.pw_min)), max $(fmt_sec(m.pw_max)))")
    println("    Complement time         : median $(fmt_sec(m.comp_med))  (min $(fmt_sec(m.comp_min)), max $(fmt_sec(m.comp_max)))")
    println("    Total time              : median $(fmt_sec(m.tot_med))  (min $(fmt_sec(m.tot_min)), max $(fmt_sec(m.tot_max)))")
    println("    Complex critical points : $(C.stats.complex_critical)")
    println("    Real routing points     : $(length(C.routing_points))  (index-0: $idx0)")
    println("    Connected regions       : $(nregions(C))")
    println("    Euler characteristics   : $(C.euler_characteristics)")
    println("    Real root counts/region : $(sort(rcounts))  (distinct: $uniq_counts)")
    println("    Paths / edges           : $(C.stats.tracked_paths) paths across $(C.stats.loops) edges")
    println("    OracleStepper Newton    : $(hit_pct)%  ($(C.stats.newton_hits) hits, $(C.stats.homotopy_fallbacks) fallbacks)")
    flush(stdout)
    (; name, degree = degree(PW), regions = nregions(C), routing_points = length(C.routing_points),
       index0 = idx0, complex_critical = C.stats.complex_critical,
       distinct_real_roots = uniq_counts,
       pw_med = m.pw_med, comp_med = m.comp_med,
       tot_med = m.tot_med, tot_min = m.tot_min, tot_max = m.tot_max)
end

function run_2p(eq, seed_info; workers = Threads.nthreads(), progress = TerminalProgress(interval = 0.05),
        warmup = 1, runs = 3, max_time = Inf, max_loops = 80, max_loops_no_progress = 6, max_points = 2_000)
    heading("3RPR 2-parameter (c1, c2)",
        "deg(Δ) = 12   ·   center = (4.72, 4.33)   ·   Breiding et al. §4.2: 24 routing pts (15 index-0), 8 regions")
    z_vars = [eq.p1, eq.p2, eq.phi1, eq.phi2]
    g_2p = [subs(e, [eq.A2, eq.c3] => [1.6, 1.0]) for e in eq.g]
    G_2p = System(g_2p, z_vars, [eq.c1, eq.c2])
    detJ = det(ModelKit.jacobian(G_2p))
    F = System([g_2p; detJ], [eq.c1, eq.c2, eq.p1, eq.p2, eq.phi1, eq.phi2])
    seed_pt = vcat(ComplexF64[seed_info.c1_0, seed_info.c2_0], seed_info.z0)

    m = measure_runs(; warmup, runs) do show_prog
        t_pw = @elapsed PW = pseudo_witness_set(F, [eq.c1, eq.c2]; seed_point = seed_pt, seed = 11, workers)
        t_comp = @elapsed C = hypersurface_complement(PW; c = [4.72, 4.33], seed = 12,
            workers, progress = show_prog ? progress : false,
            max_time, max_loops, max_loops_no_progress, max_points)
        (; PW, C, t_pw, t_comp)
    end
    summarize_complement("2p", m, G_2p, workers)
end

function run_3pc(eq, seed_info; workers = Threads.nthreads(), progress = TerminalProgress(interval = 0.05),
        warmup = 1, runs = 3, max_time = Inf, max_loops = 80, max_loops_no_progress = 6, max_points = 2_000)
    heading("3RPR 3-parameter (c1, c2, c3)",
        "deg(Δ) = 12 (455 terms)   ·   center = (4.72, 4.33, 1.70)   ·   Breiding et al. §4.2: 60 routing pts, 9 regions")
    z_vars = [eq.p1, eq.p2, eq.phi1, eq.phi2]
    g_3pc = [subs(e, [eq.A2] => [1.6]) for e in eq.g]
    G_3pc = System(g_3pc, z_vars, [eq.c1, eq.c2, eq.c3])
    detJ = det(ModelKit.jacobian(G_3pc))
    F = System([g_3pc; detJ], [eq.c1, eq.c2, eq.c3, eq.p1, eq.p2, eq.phi1, eq.phi2])
    seed_pt = vcat(ComplexF64[seed_info.c1_0, seed_info.c2_0, 1.0], seed_info.z0)

    m = measure_runs(; warmup, runs) do show_prog
        t_pw = @elapsed PW = pseudo_witness_set(F, [eq.c1, eq.c2, eq.c3]; seed_point = seed_pt, seed = 21, workers)
        t_comp = @elapsed C = hypersurface_complement(PW; c = [4.72, 4.33, 1.70], seed = 22,
            workers, progress = show_prog ? progress : false,
            max_time, max_loops, max_loops_no_progress, max_points)
        (; PW, C, t_pw, t_comp)
    end
    summarize_complement("3pc", m, G_3pc, workers)
end

function run_3pA(eq, seed_info; workers = Threads.nthreads(), progress = TerminalProgress(interval = 0.05),
        warmup = 1, runs = 3, max_time = Inf, max_loops = 80, max_loops_no_progress = 6, max_points = 4_000)
    heading("3RPR 3-parameter (c1, c2, A2)  [Breiding et al. 14-day benchmark]",
        "deg(Δ) = 24 (symbolic Δ unknown)   ·   center = (4.72, 4.33, 1.70)   ·   workers = $workers")
    z_vars = [eq.p1, eq.p2, eq.phi1, eq.phi2]
    g_3pA = [subs(e, [eq.c3] => [1.0]) for e in eq.g]
    G_3pA = System(g_3pA, z_vars, [eq.c1, eq.c2, eq.A2])
    detJ = det(ModelKit.jacobian(G_3pA))
    F = System([g_3pA; detJ], [eq.c1, eq.c2, eq.A2, eq.p1, eq.p2, eq.phi1, eq.phi2])
    seed_pt = vcat(ComplexF64[seed_info.c1_0, seed_info.c2_0, 1.6], seed_info.z0)

    m = measure_runs(; warmup, runs) do show_prog
        t_pw = @elapsed PW = pseudo_witness_set(F, [eq.c1, eq.c2, eq.A2]; seed_point = seed_pt, seed = 31, workers)
        t_comp = @elapsed C = hypersurface_complement(PW; c = [4.72, 4.33, 1.70], seed = 32,
            workers, progress = show_prog ? progress : false,
            max_time, max_loops, max_loops_no_progress, max_points)
        (; PW, C, t_pw, t_comp)
    end
    summarize_complement("3pA", m, G_3pA, workers)
end

function parse_args(args)
    modes = String[]
    max_time = Inf
    max_loops = 80
    max_no_prog = 6
    max_points = 4_000
    workers = Threads.nthreads()
    warmup = 1
    runs = 3
    use_progress = true
    for a in args
        if a in ("2p", "3pc", "3pA", "all")
            push!(modes, a)
        elseif startswith(a, "--max-time=")
            max_time = parse(Float64, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--max-loops=")
            max_loops = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--max-no-progress=")
            max_no_prog = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--max-points=")
            max_points = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--workers=")
            workers = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--warmup=")
            warmup = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--runs=")
            runs = parse(Int, split(a, "="; limit = 2)[2])
        elseif a == "--no-warmup"
            warmup = 0
        elseif a == "--no-progress"
            use_progress = false
        elseif a == "--progress"
            use_progress = true
        else
            error("Unknown argument: $a\nUsage: julia --project=. -t 8 benchmarks/nag/3rpr.jl [2p|3pc|3pA|all] [--workers=N] [--warmup=1] [--runs=3] [--max-time=SEC] [--max-loops=N] [--max-no-progress=N] [--max-points=N] [--no-progress]")
        end
    end
    isempty(modes) && push!(modes, "all")
    if "all" in modes
        modes = ["2p", "3pc", "3pA"]
    end
    (; modes, max_time, max_loops, max_no_prog, max_points, workers, warmup, runs, use_progress)
end

function main(args = ARGS)
    BLAS.set_num_threads(1)
    cfg = parse_args(args)
    eq = build_3rpr_equations()
    seed_info = find_smooth_critical_seed(eq)
    prog = cfg.use_progress ? TerminalProgress(stderr; interval = 0.05) : false
    println("Running 3RPR benchmarks: workers=$(cfg.workers) (nthreads=$(Threads.nthreads())), warmup=$(cfg.warmup), runs=$(cfg.runs)")
    flush(stdout)

    results = NamedTuple[]
    for m in cfg.modes
        if m == "2p"
            push!(results, run_2p(eq, seed_info; workers = cfg.workers, progress = prog,
                warmup = cfg.warmup, runs = cfg.runs, max_time = cfg.max_time,
                max_loops = cfg.max_loops, max_loops_no_progress = cfg.max_no_prog,
                max_points = cfg.max_points))
        elseif m == "3pc"
            push!(results, run_3pc(eq, seed_info; workers = cfg.workers, progress = prog,
                warmup = cfg.warmup, runs = cfg.runs, max_time = cfg.max_time,
                max_loops = cfg.max_loops, max_loops_no_progress = cfg.max_no_prog,
                max_points = cfg.max_points))
        elseif m == "3pA"
            push!(results, run_3pA(eq, seed_info; workers = cfg.workers, progress = prog,
                warmup = cfg.warmup, runs = cfg.runs, max_time = cfg.max_time,
                max_loops = cfg.max_loops, max_loops_no_progress = cfg.max_no_prog,
                max_points = cfg.max_points))
        end
    end

    println("\n  ══════════════════════════════════════════════════════════════════════════════════════════════")
    println("  3RPR Benchmark Summary (workers=$(cfg.workers), warmup=$(cfg.warmup), runs=$(cfg.runs))")
    println("  ══════════════════════════════════════════════════════════════════════════════════════════════")
    @printf("    %-6s  %4s  %9s  %9s  %9s  %9s  %9s   %s\n",
        "Case", "Deg", "PW Med", "Comp Med", "Tot Med", "Tot Min", "Tot Max", "Topology")
    println("    " * "─"^90)
    for r in results
        @printf("    %-6s  %4d  %9s  %9s  %9s  %9s  %9s   %d crit, %d rout (%d idx0), %d reg %s\n",
            r.name, r.degree, fmt_sec(r.pw_med), fmt_sec(r.comp_med),
            fmt_sec(r.tot_med), fmt_sec(r.tot_min), fmt_sec(r.tot_max),
            r.complex_critical, r.routing_points, r.index0, r.regions, string(r.distinct_real_roots))
    end
    println("  ══════════════════════════════════════════════════════════════════════════════════════════════\n")
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

end # module
