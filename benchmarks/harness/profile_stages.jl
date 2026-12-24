# Stage and micro-kernel profiler for key HomotopyContinuation scenarios.
#
#   julia --startup-file=no -t1 --project=benchmarks benchmarks/harness/profile_stages.jl [interpreted] [regex]
#
# Reports:
# 1. Exact SolveResult stage wall times (:first, :retrack, :verify, :endgame, :certify, :normalize)
#    plus accepted/rejected/factorization/solve counts from first pass and endgame steps.
# 2. Isolated warm per-call micro-timings (ns/call) for F+J, F(DD), Taylor k=1..3,
#    LU factor+solve, check_regular (total vs cond(J) SVD), duplicates!, and certify (:mild).
using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Serialization, Printf
include(joinpath(@__DIR__, "load_system.jl"))
include(joinpath(@__DIR__, "evaluators.jl"))

BLAS.set_num_threads(1)

const CACHE = joinpath(@__DIR__, "..", "cache")

const PROFILE_CASES = [
    "alt_nine_point_four_bar",
    "fano_quintic_lines_g1",
    "steiner_conics_real_g2",
    "tritangents",
    "cyclooctane",
    "jacobian_3torsion_genus3_issue574_instance",
    "rc_circuit_badly_scaled_issue414_instance",
    "five_point_relative_pose",
]

function bench_ns(f, min_iters = 50, target_s = 0.05)
    f() # warm
    n = min_iters
    while true
        t0 = time_ns()
        for _ in 1:n
            f()
        end
        dt = (time_ns() - t0) / 1.0e9
        dt >= target_s && return (dt * 1.0e9) / n
        n = min(n * 4, 2_000_000)
        n == 2_000_000 && return (dt * 1.0e9) / n
    end
    return
end

function main(args)
    mode = "interpreted"
    rest = copy(args)
    if !isempty(rest) && rest[1] == "interpreted"
        mode = popfirst!(rest)
    end
    evaluator = harness_evaluator(mode)
    filter_rx = isempty(rest) ? r"" : Regex(rest[1])

    println("=== 1. Solve stage breakdown (warm, single thread, mode = $mode, certify = :mild) ===")
    @printf(
        "%-42s %6s %7s %7s %7s %7s %7s  %9s %9s %8s\n",
        "scenario", "paths", "total", "first", "endgame", "cert", "norm",
        "acc1", "fac1", "eg_steps"
    )
    println("-"^124)
    flush(stdout)

    micro_rows = NamedTuple[]

    for name in PROFILE_CASES
        occursin(filter_rx, name) || continue
        data = deserialize(joinpath(CACHE, name * ".jls"))
        sys = load_system(data.system)
        F = evaluator(build_system(sys, Variable, System))
        H = ParameterHomotopy(F, data.p₀, data.p₁)
        starts = data.start

        solve(H, starts; certify = :mild) # full warmup (including any DD/QD rungs reached)
        GC.gc()
        t_total = @elapsed R = solve(H, starts; certify = :mild)

        acc1 = sum(r -> r.attempts[1].accepted_steps, R.records)
        fac1 = sum(r -> r.attempts[1].factorizations, R.records)
        eg_steps = sum(r -> r.endgame === nothing ? 0 : r.endgame.steps, R.records)
        t_norm = get(R.seconds, :normalize, 0.0)

        @printf(
            "%-42s %6d %7.3f %7.3f %7.3f %7.3f %7.3f  %9d %9d %8d\n",
            name, length(starts), t_total, R.seconds[:first], R.seconds[:endgame],
            R.seconds[:certify], t_norm, acc1, fac1, eg_steps
        )
        flush(stdout)

        # Micro-benchmarks at a representative regular endpoint (or start[1])
        idx = something(findfirst(is_success, R.records), 1)
        x0 = copy(R.records[idx].x)
        p1 = copy(data.p₁)
        _, n = size(F)
        u = zeros(ComplexF64, n)
        U = zeros(ComplexF64, n, n)
        xd = HomotopyContinuation.ComplexDF64.(x0)
        pd = HomotopyContinuation.ComplexDF64.(p1)
        ud = zeros(HomotopyContinuation.ComplexDF64, n)
        lu_active = HomotopyContinuation.tracker_lu(F, n)
        lu_dense = HomotopyContinuation.SplitLU(n)
        ModelKit.evaluate_and_jacobian!(u, U, F, x0, p1)
        b = copy(u)
        dx = similar(u)
        tx1 = ModelKit.TaylorVector{1}(ComplexF64, n)
        tx2 = ModelKit.TaylorVector{2}(ComplexF64, n)
        tx3 = ModelKit.TaylorVector{3}(ComplexF64, n)
        tx1.data[1, :] .= x0
        tx2.data[1, :] .= x0; tx2.data[2, :] .= 1.0e-2
        tx3.data[1, :] .= x0; tx3.data[2:3, :] .= 1.0e-2
        seg = HomotopyContinuation.SegmentState(H)
        tp_lin = seg.tp_lin

        ns_fj = bench_ns(() -> ModelKit.evaluate_and_jacobian!(u, U, F, x0, p1))
        ns_fdd = bench_ns(() -> ModelKit.evaluate!(ud, F, xd, pd))
        ns_t1 = bench_ns(() -> ModelKit.taylor!(u, Val(1), F, tx1, tp_lin))
        ns_t123 = bench_ns(
            () -> begin
                ModelKit.taylor!(u, Val(1), F, tx1, tp_lin)
                ModelKit.taylor!(u, Val(2), F, tx2, tp_lin; incremental = true)
                ModelKit.taylor!(u, Val(3), F, tx3, tp_lin; incremental = true)
            end
        )
        ns_fac_act = bench_ns(() -> HomotopyContinuation.factorize!(lu_active, U))
        HomotopyContinuation.factorize!(lu_active, U)
        ns_sol_act = bench_ns(() -> LinearAlgebra.ldiv!(dx, lu_active, b))
        ns_fac_den = bench_ns(() -> HomotopyContinuation.factorize!(lu_dense, U))

        # check_regular & SVD cost on regular point
        E = Endgame(H, starts)
        ns_svd = bench_ns(() -> LinearAlgebra.cond(U), 20, 0.04)
        ns_chk = bench_ns(() -> HomotopyContinuation.check_regular(E, x0), 10, 0.04)

        # Single-endpoint certify (:mild) cost (using CertifyCache)
        Fcert = HomotopyContinuation.certifiable(F)
        cc = HomotopyContinuation.CertifyCache(Fcert)
        ns_cert1 = bench_ns(() -> HomotopyContinuation.certify_endpoint!(cc, x0, p1, 1; level = :mild), 10, 0.04)

        # Single-endpoint duplicates! cost
        dc = HomotopyContinuation.DuplicateCache(F)
        w = ones(n)
        xtmp = copy(x0)
        ns_dup1 = bench_ns(() -> (copyto!(xtmp, x0); HomotopyContinuation.newton_estimate!(dc, xtmp, p1, w)), 10, 0.04)

        push!(
            micro_rows, (;
                name, n, np = length(p1), nreg = nregular(R),
                ns_fj, ns_fdd, ns_t1, ns_t123, ns_fac_act, ns_sol_act, ns_fac_den,
                ns_svd, ns_chk, ns_dup1, ns_cert1, lu_type = string(nameof(typeof(lu_active))),
            )
        )
    end

    println("\n=== 2. Isolated warm micro-timings (ns / call) ===")
    @printf(
        "%-34s %3s %3s %-17s %7s %7s %7s %7s %7s %7s %8s %8s %8s %8s\n",
        "scenario", "n", "np", "LU", "F+J", "F_dd", "T123", "fac", "sol", "fac_den",
        "SVD", "chk_reg", "dup_1", "cert_1"
    )
    println("-"^145)
    for r in micro_rows
        @printf(
            "%-34s %3d %3d %-17s %7.0f %7.0f %7.0f %7.0f %7.0f %7.0f %8.0f %8.0f %8.0f %8.0f\n",
            r.name[1:min(end, 34)], r.n, r.np, r.lu_type,
            r.ns_fj, r.ns_fdd, r.ns_t123, r.ns_fac_act, r.ns_sol_act, r.ns_fac_den,
            r.ns_svd, r.ns_chk, r.ns_dup1, r.ns_cert1
        )
    end

    println("\n=== 3. Projected regular-endpoint overhead (nreg × per-endpoint cost, seconds) ===")
    @printf(
        "%-42s %6s  %8s %8s %8s %8s\n",
        "scenario", "nreg", "SVD_est", "chk_est", "dup_est", "cert_est"
    )
    println("-"^86)
    for r in micro_rows
        @printf(
            "%-42s %6d  %8.3f %8.3f %8.3f %8.3f\n",
            r.name, r.nreg,
            r.nreg * r.ns_svd / 1.0e9, r.nreg * r.ns_chk / 1.0e9,
            r.nreg * r.ns_dup1 / 1.0e9, r.nreg * r.ns_cert1 / 1.0e9
        )
    end
    return
end

main(ARGS)
