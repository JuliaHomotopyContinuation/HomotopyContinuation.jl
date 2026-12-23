# Golden Path Tracking Baseline for Regular Endpoints
#
# Establishes and verifies a ground-truth regular-endpoint tracking baseline across:
#   1. Self-contained suite (--suite synthetic): analytical & real-world fixture regular
#      paths covering every LU/QR backend (SplitLU, SchurLU, BlockSchurLU, ConstRowSchurLU,
#      TriSchurLU, BandedLU, BLU_SLOT, SplitQR/BatchQR, SquaredSystem), path types
#      (:linear, :arc, :geometric), and hard regular crossings/folds/pinches.
#   2. Cached 37-system regular corpus (--suite cached, 79,872 paths): all regular-endpoint
#      parameter homotopies from benchmarks/cache/*.jls.
#
# Ground-truth verification:
#   - Synthetic cases: exact closed-form analytic continuation or verified fixture goals.
#   - Cached cases (--build-golden): strict conservative tracking (β_τ = 0.25, _STRICT_RULES,
#     detours = :none), reverse-check on every path (verify = :all), and interval Krawczyk
#     certification (certify = :mild) verifying distinct regular zeros and exact start->end
#     bijection.
#
# Usage:
#   julia --project=. --threads=8 --startup-file=no benchmarks/robustness/golden_baseline.jl [options]
#
# Options:
#   --suite <synthetic|cached|all>   Which suite to run (default: all)
#   --cache <dir>                    Directory with cached .jls files
#   --build-golden <file.jls>        Build & verify golden ground truth, save to file
#   --golden <file.jls>              Verify current tracker against saved golden file
#   --out-tsv <file.tsv>             Write per-case metrics TSV
#   --compare-tsv <file.tsv>         Compare current run against a saved metrics TSV
#   --workers <int>                  Worker count for timed runs (default: Threads.nthreads())
#   --reps <int>                     Timed repetitions per case (default: 3)
#   --filter <regex>                 Filter cases by regex
#   --label <str>                    Label recorded in TSV (default: current git short SHA)

using HomotopyContinuation, HomotopyContinuation.ModelKit
using LinearAlgebra, Printf, Random, Serialization, SHA, Statistics, TOML

const HC = HomotopyContinuation
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "benchmarks", "harness", "load_system.jl"))

BLAS.set_num_threads(1)

# The 9 cached scenarios that have singular / at-infinity endpoints (excluded from the
# 37-system regular-endpoint suite; the remaining 37 scenarios = 79,872 regular paths).
const NON_REGULAR_CACHED = Set([
    "bicritical_cycle_issue502_instance",
    "bicritical_cycle_issue502_instance_v1",
    "bicritical_cycle_issue502_instance_v2",
    "jacobian_3torsion_genus3_issue574_instance",
    "jacobian_3torsion_genus3_issue574_instance_v1",
    "jacobian_3torsion_genus3_issue574_instance_v2",
    "rc_circuit_badly_scaled_issue414_instance",
    "rc_circuit_badly_scaled_issue414_instance_v1",
    "rc_circuit_badly_scaled_issue414_instance_v2",
])

struct GoldenCase
    name::String
    category::String
    H::Any
    starts::Vector{Vector{ComplexF64}}
    exact_goals::Union{Nothing,Vector{Vector{ComplexF64}}}
    scale::Union{Nothing,Vector{Float64}}
    certifiable::Bool
end

# ---------------------------------------------------------------------------
# Self-contained synthetic & fixture regular-endpoint cases (no external cache)
# ---------------------------------------------------------------------------
function build_synthetic_cases()::Vector{GoldenCase}
    cases = GoldenCase[]
    rng = MersenneTwister(20261222)

    # 1. Smooth dense square (SplitLU), linear + arc + geometric
    let
        @var x[1:8] p[1:8]
        F = InterpretedSystem(System([x[i]^2 - p[i] for i in 1:8], x, p))
        p0 = ComplexF64[1.1 + 0.2im * i for i in 1:8]
        p1 = ComplexF64[2.3 - 0.15im * i for i in 1:8]
        starts = [ComplexF64[((m >> (i - 1)) & 1 == 0 ? 1 : -1) * sqrt(p0[i]) for i in 1:8] for m in 0:255]
        for (tag, path, bend) in (("dense8_linear", :linear, 0.0),
                                  ("dense8_arc", :arc, 0.2),
                                  ("dense8_geo", :geometric, 0.0))
            H = ParameterHomotopy(F, p0, p1; path, bend)
            # For linear/geo/arc with Re(p) > 0 everywhere, principal branch matches start sign
            goals = path === :linear ?
                [ComplexF64[((m >> (i - 1)) & 1 == 0 ? 1 : -1) * sqrt(p1[i]) for i in 1:8] for m in 0:255] :
                nothing
            push!(cases, GoldenCase(tag, "synthetic_sq", H, starts, goals, nothing, true))
        end
    end

    # 2. BlockSchurLU structural system (n = 40)
    let
        @var x[1:40] p
        z = [v^2 - p for v in x]
        g = sum(z[1:10])
        eqs = Expression[]
        for k in 1:10
            a, b, c = z[(3k + 8):(3k + 10)]
            append!(eqs, (a + g, b + g, c + g, a + b + c + 3g + z[k]))
        end
        F = InterpretedSystem(System(eqs, x, [p]))
        H = ParameterHomotopy(F, ComplexF64[1.0 + 0.1im], ComplexF64[4.0 - 0.2im])
        s0, s1 = sqrt(ComplexF64(1.0 + 0.1im)), sqrt(ComplexF64(4.0 - 0.2im))
        signs = [[isodd(j >> mod(i, 6)) ? 1.0 : -1.0 for i in 1:40] for j in 1:64]
        starts = [s0 .* sg for sg in signs]
        goals = [s1 .* sg for sg in signs]
        push!(cases, GoldenCase("block_schur40", "synthetic_la", H, starts, goals, nothing, true))
    end

    # 3. BLU_SLOT high-dimensional dense system (n = 58 > BATCH_MAX_DENSE_N = 56)
    let
        @var y[1:58] p
        zy = [v^2 - p for v in y]
        gy = sum(zy)
        F = InterpretedSystem(System([zy[i] + 0.01 * gy for i in 1:58], y, [p]))
        H = ParameterHomotopy(F, ComplexF64[1.0], ComplexF64[4.0])
        starts = [ComplexF64[isodd(j >> mod(i, 6)) ? 1.0 : -1.0 for i in 1:58] for j in 1:32]
        goals = [2.0 .* s for s in starts]
        push!(cases, GoldenCase("slot_dense58", "synthetic_la", H, starts, goals, nothing, true))
    end

    # 4. ConstRowSchurLU system (n = 16)
    let
        @var cx[1:16] cp
        ceqs = Expression[]
        for i in 1:10
            push!(ceqs, (i + 1) * cx[i] + 0.5 * cx[mod1(i + 1, 10)] - 0.3 * cx[10 + mod1(i, 6)] - cp)
        end
        for j in 1:6
            push!(ceqs, cx[10 + j]^2 - (1.0 + 0.2 * j) * cp)
        end
        F = InterpretedSystem(System(ceqs, cx, [cp]))
        H = ParameterHomotopy(F, ComplexF64[1.0 + 0.1im], ComplexF64[2.5 - 0.2im])
        # Build exact starts by solving the 10x10 linear block for each of 64 sign combos of cx[11:16]
        A_lin = zeros(ComplexF64, 10, 10)
        B_lin = zeros(ComplexF64, 10, 6)
        for i in 1:10
            A_lin[i, i] = i + 1
            A_lin[i, mod1(i + 1, 10)] += 0.5
            B_lin[i, mod1(i, 6)] = -0.3
        end
        solve_const(pv, mask) = begin
            tail = ComplexF64[((mask >> (j - 1)) & 1 == 0 ? 1 : -1) * sqrt((1.0 + 0.2 * j) * pv) for j in 1:6]
            head = A_lin \ (fill(pv, 10) .- B_lin * tail)
            vcat(head, tail)
        end
        starts = [solve_const(ComplexF64(1.0 + 0.1im), m) for m in 0:63]
        goals = [solve_const(ComplexF64(2.5 - 0.2im), m) for m in 0:63]
        push!(cases, GoldenCase("const_row16", "synthetic_la", H, starts, goals, nothing, true))
    end

    # 5. BandedLU system (n = 16)
    let
        @var bx[1:16] bp
        beqs = Expression[bx[i]^2 + (i > 1 ? 0.1 * bx[i - 1] : 0) + (i < 16 ? 0.1 * bx[i + 1] : 0) - bp for i in 1:16]
        F = InterpretedSystem(System(beqs, bx, [bp]))
        # Use exact start roots refined from bp = 4.0 to bp = 9.0
        p0 = ComplexF64[4.0 + 0.2im]
        p1 = ComplexF64[9.0 - 0.3im]
        H = ParameterHomotopy(F, p0, p1)
        u_tmp = zeros(ComplexF64, 16); J_tmp = zeros(ComplexF64, 16, 16)
        starts = Vector{ComplexF64}[]
        for m in 0:31
            x0 = ComplexF64[((m >> mod(i - 1, 5)) & 1 == 0 ? 1 : -1) * sqrt(p0[1]) for i in 1:16]
            for _ in 1:12
                ModelKit.evaluate_and_jacobian!(u_tmp, J_tmp, F, x0, p0)
                x0 .-= J_tmp \ u_tmp
            end
            push!(starts, x0)
        end
        push!(cases, GoldenCase("banded16", "synthetic_la", H, starts, nothing, nothing, true))
    end

    # 6. Overdetermined QR (16x8, 128 paths) & SquaredSystem (16x8)
    let
        @var yv[1:8] pv[1:8]
        eqs = Expression[yv[i]^2 - pv[i] for i in 1:8]
        for k in 1:8
            i1, i2, i3 = mod1(k, 8), mod1(k + 1, 8), mod1(k + 2, 8)
            push!(eqs, (yv[i1]^2 - pv[i1]) + 0.5 * (yv[i2]^2 - pv[i2]) + 0.25 * yv[i3] * (yv[i1]^2 - pv[i1]))
        end
        F_od = InterpretedSystem(System(eqs, yv, pv))
        p0 = ComplexF64[1.1 + 0.15im * i for i in 1:8]
        p1 = ComplexF64[2.5 - 0.12im * i for i in 1:8]
        starts = [ComplexF64[((m >> (i - 1)) & 1 == 0 ? 1 : -1) * sqrt(p0[i]) for i in 1:8] for m in 0:127]
        goals = [ComplexF64[((m >> (i - 1)) & 1 == 0 ? 1 : -1) * sqrt(p1[i]) for i in 1:8] for m in 0:127]
        push!(cases, GoldenCase("overdet_qr_16x8", "synthetic_qr",
            ParameterHomotopy(F_od, p0, p1), starts, goals, nothing, false))
        sq = square_up(F_od; mode = :dense, seed = 17)
        push!(cases, GoldenCase("squared_16x8", "synthetic_qr",
            ParameterHomotopy(sq, p0, p1), starts, goals, nothing, false))
    end

    # 7. Hard regular fold / crossing / pinch / overdet-fold cases with exact analytic goals
    let
        @var u v w y t e
        s0 = 2 + t^2 - t^3 / 3
        # A5: double simultaneous crossing with row mix
        fu = (u - s0)^2 - (t^2 + e^2)
        fv = (v - s0)^2 - (t^2 + e^2)
        F_a5 = InterpretedSystem(System([fu + 0.3 * fv, 0.2 * fu - fv, w^2 - 1, y^2 - 4], [u, v, w, y], [t, e]))
        gap = 1e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        H_a5 = ParameterHomotopy(F_a5, ComplexF64[p0, gap], ComplexF64[p1, gap])
        root_a5(r, su, sv, sw, sy) = ComplexF64[
            2 + r^2 - r^3 / 3 + su * sqrt(r^2 + gap^2),
            2 + r^2 - r^3 / 3 + sv * sqrt(r^2 + gap^2), sw, 2 * sy]
        starts = [root_a5(p0, su, sv, sw, sy) for su in (1, -1) for sv in (1, -1) for sw in (1, -1) for sy in (1, -1)]
        goals = [root_a5(p1, su, sv, sw, sy) for su in (1, -1) for sv in (1, -1) for sw in (1, -1) for sy in (1, -1)]
        push!(cases, GoldenCase("hard_double_fold_A5", "synthetic_hard", H_a5, starts, goals, nothing, true))
    end
    let
        @var q[1:38] t e
        s0 = 2 + t^2 - t^3 / 3
        eqs = Expression[(q[1] - s0)^2 - (t^2 + e^2)]
        for k in 2:38
            push!(eqs, q[k] - (1 + 0.01 * k * t))
        end
        F_a3 = InterpretedSystem(System(eqs, q, [t, e]))
        gap = 1e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        H_a3 = ParameterHomotopy(F_a3, ComplexF64[p0, gap], ComplexF64[p1, gap])
        root_a3(r, sgn) = ComplexF64[k == 1 ? (2 + r^2 - r^3 / 3 + sgn * sqrt(r^2 + gap^2)) : (1 + 0.01 * k * r) for k in 1:38]
        starts = [root_a3(p0, isodd(j) ? 1 : -1) for j in 1:16]
        goals = [root_a3(p1, isodd(j) ? 1 : -1) for j in 1:16]
        push!(cases, GoldenCase("hard_highdim_fold_A3", "synthetic_hard", H_a3, starts, goals, nothing, true))
    end
    let
        @var u v p e
        F_gate = InterpretedSystem(System([(p^2 + e^2) * u^2 - (p - im * e)^2, v^8 - 1], [u, v], [p, e]))
        gap = 1e-18
        root_g(s) = (s - im * gap) / hypot(s, gap)
        branches(s) = [ComplexF64[sgn * root_g(s), cispi(k / 4)] for k in 0:7 for sgn in (1, -1)]
        H_gate = ParameterHomotopy(F_gate, ComplexF64[-1.0, gap], ComplexF64[1.0, gap])
        push!(cases, GoldenCase("hard_subulp_pinch_gate16", "synthetic_hard",
            H_gate, branches(-1.0), branches(1.0), nothing, true))
    end
    let
        @var xv1 xv2 qa qb
        sc6 = exp2.(Float64[-30, 30, -20, 25, -10, 15])
        F_fod = InterpretedSystem(System([
            sc6[1] * (xv1^2 - qa),
            sc6[2] * (xv2^2 - qb),
            sc6[3] * ((xv1^2 - qa) + (xv2^2 - qb)),
            sc6[4] * (2 * (xv1^2 - qa) - (xv2^2 - qb)),
            sc6[5] * (xv1^2 - qa) * (xv2 + 1),
            sc6[6] * ((xv1^2 - qa) + 3 * (xv2^2 - qb)),
        ]; variables = [xv1, xv2], parameters = [qa, qb]))
        δ = 1e-8
        p0 = ComplexF64[1.0 + δ * im, 2.0 + 0.1im]
        p1 = ComplexF64[-1.0 + δ * im, 3.0 - 0.2im]
        x1_0, x1_1 = sqrt(p0[1]), im * sqrt(-p1[1])
        x2_0, x2_1 = sqrt(p0[2]), sqrt(p1[2])
        starts4 = [ComplexF64[s1 * x1_0, s2 * x2_0] for s1 in (1, -1) for s2 in (1, -1)]
        goals4 = [ComplexF64[s1 * x1_1, s2 * x2_1] for s1 in (1, -1) for s2 in (1, -1)]
        push!(cases, GoldenCase("hard_overdet_fold_6x2", "synthetic_hard",
            ParameterHomotopy(F_fod, p0, p1), vcat(starts4, starts4), vcat(goals4, goals4), nothing, false))
    end

    # 8. Real-world hard regular path fixtures from test/fixtures/
    let
        vec64(xs) = ComplexF64[complex(pair...) for pair in xs]
        sys_f = load_system("hcjl/fano_quintic_lines.toml")
        F_f = InterpretedSystem(build_system(sys_f, Variable, System))
        df = TOML.parsefile(joinpath(ROOT, "test", "fixtures", "guarded_fano.toml"))
        H_f = ParameterHomotopy(F_f, vec64(df["p"]), vec64(df["q"]); path = :arc, bend = df["bend"])
        push!(cases, GoldenCase("fixture_fano_arc", "fixture_hard",
            H_f, vec64.(df["starts"]), vec64.(df["goals"]), nothing, true))

        sys_s = load_system("tier_a/steiner_conics.toml")
        F_s = InterpretedSystem(build_system(sys_s, Variable, System))
        ds = TOML.parsefile(joinpath(ROOT, "test", "fixtures", "guarded_steiner.toml"))
        H_s = ParameterHomotopy(F_s, vec64(ds["p"]), vec64(ds["q"]))
        push!(cases, GoldenCase("fixture_steiner_real", "fixture_hard",
            H_s, vec64.(ds["starts"]), vec64.(ds["goals"]), Float64.(ds["scale"]), true))
    end

    cases
end

function build_cached_cases(cache_dir::String)::Vector{GoldenCase}
    isdir(cache_dir) || error("Cache directory not found: $cache_dir")
    files = sort(filter(endswith(".jls"), readdir(cache_dir)))
    cases = GoldenCase[]
    for f in files
        name = first(splitext(f))
        name in NON_REGULAR_CACHED && continue
        d = deserialize(joinpath(cache_dir, f))
        hasproperty(d, :system) || continue
        sys = load_system(d.system)
        F = InterpretedSystem(build_system(sys, Variable, System))
        H = ParameterHomotopy(F, ComplexF64.(d.p₀), ComplexF64.(d.p₁))
        starts = Vector{ComplexF64}[ComplexF64.(s) for s in d.start]
        push!(cases, GoldenCase(name, "cached_regular", H, starts, nothing, nothing, true))
    end
    cases
end

# Deterministic quantized endpoint digest (1e-9 quantization ignores benign 1-ULP FMA jitter
# while catching any branch jump or accuracy loss).
function quantized_endpoint_sha(xs::Vector{Vector{ComplexF64}})
    ctx = SHA.SHA256_CTX()
    buf = IOBuffer()
    for x in xs
        for z in x
            re_q = round(Int64, clamp(real(z) * 1e9, -9e18, 9e18))
            im_q = round(Int64, clamp(imag(z) * 1e9, -9e18, 9e18))
            write(buf, re_q, im_q)
        end
    end
    SHA.update!(ctx, take!(buf))
    bytes2hex(SHA.digest!(ctx))[1:16]
end

function max_rel_diff(a::Vector{ComplexF64}, b::Vector{ComplexF64})
    d = norm(a - b, Inf)
    d / max(1.0, norm(a, Inf), norm(b, Inf))
end

function run_strict_golden_reference(c::GoldenCase, workers::Int)
    # Independent conservative reference: β_τ = 0.25, _STRICT_RULES (no work-saving
    # shared_predictor / early_newton / expand_radius), detours = :none, verify = :all,
    # certify = :mild (when square/certifiable).
    strict_opts = TrackerOptions(; β_τ = 0.25, max_steps = 20_000, max_dd_steps = 6_000,
        max_qd_steps = 1_000, max_cost_units = 200_000, regular = HC._STRICT_RULES)
    strict_retrack = (TrackerOptions(; β_τ = 0.1, max_steps = 20_000, max_dd_steps = 6_000,
        max_qd_steps = 1_000, max_cost_units = 200_000, regular = HC._STRICT_RULES),)
    cert_mode = c.certifiable ? :mild : :none
    R = solve(c.H, c.starts; targets = :regular, endgame = nothing,
        options = strict_opts, retrack = strict_retrack,
        detours = :none, verify = :all, certify = cert_mode,
        workers = workers, show_progress = false)
    n = length(c.starts)
    n_ok = count(is_success, R.records)
    n_rev_ok = count(r -> r.reverse === :ok, R.records)
    n_conf = sum(length, R.conflicts; init = 0)
    n_cert = R.certification === nothing ? -1 : ndistinct_certified(R.certification)
    xs = Vector{ComplexF64}[copy(r.x) for r in R.records]
    statuses = Symbol[r.status for r in R.records]

    # Cross-check against exact analytical goals if supplied
    exact_diffs = 0
    max_exact_err = 0.0
    if c.exact_goals !== nothing
        for i in 1:n
            err = max_rel_diff(xs[i], c.exact_goals[i])
            max_exact_err = max(max_exact_err, err)
            err > 1e-8 && (exact_diffs += 1)
        end
    end
    (; statuses, xs, n_ok, n_rev_ok, n_conf, n_cert, exact_diffs, max_exact_err,
       sha = quantized_endpoint_sha(xs))
end

function run_default_regular(c::GoldenCase, workers::Int, reps::Int)
    kw = (; targets = :regular, endgame = nothing, certify = :none,
          workers = workers, show_progress = false)
    # Warm-up (compile all kernels on the full case or subset)
    warm = length(c.starts) <= 64 ? c.starts : c.starts[1:min(32, length(c.starts))]
    solve(c.H, warm; kw...)
    GC.gc()

    times = Float64[]
    R_last = nothing
    for _ in 1:reps
        t0 = time_ns()
        R_last = solve(c.H, c.starts; kw...)
        push!(times, (time_ns() - t0) / 1e6) # ms
    end
    R = R_last
    n = length(c.starts)
    acc = sum(r -> sum(a -> a.accepted_steps, r.attempts), R.records)
    rej = sum(r -> sum(a -> a.rejected_steps, r.attempts), R.records)
    fac = sum(r -> sum(a -> a.factorizations, r.attempts), R.records)
    slv = sum(r -> sum(a -> a.solves, r.attempts), R.records)
    cost = sum(r -> sum(a -> a.cost_units, r.attempts), R.records)
    n_ok = count(is_success, R.records)
    n_fail = n - n_ok
    n_conf = sum(length, R.conflicts; init = 0)
    n_retrack = sum(R.retracked; init = 0)
    n_ext = count(r -> r.x_ext !== nothing, R.records)
    xs = Vector{ComplexF64}[copy(r.x) for r in R.records]
    statuses = Symbol[r.status for r in R.records]
    (; statuses, xs, n_ok, n_fail, n_conf, n_retrack, n_ext,
       acc, rej, fac, slv, cost,
       wall_ms = median(times), times_ms = times,
       sha = quantized_endpoint_sha(xs))
end

function compare_against_goals(obs_statuses, obs_xs, ref_statuses, ref_xs)
    n = length(obs_xs)
    status_diffs = 0
    coord_diffs = 0
    max_err = 0.0
    for i in 1:n
        if obs_statuses[i] !== ref_statuses[i]
            status_diffs += 1
        elseif obs_statuses[i] === :success
            err = max_rel_diff(obs_xs[i], ref_xs[i])
            max_err = max(max_err, err)
            err > 1e-8 && (coord_diffs += 1)
        end
    end
    (; status_diffs, coord_diffs, max_err)
end

function parse_args(args)
    cfg = Dict{Symbol,Any}(
        :suite => "all",
        :cache => get(ENV, "HC_BENCH_CACHE", joinpath(ROOT, "benchmarks", "cache")),
        :build_golden => nothing,
        :golden => nothing,
        :out_tsv => nothing,
        :compare_tsv => nothing,
        :workers => Threads.nthreads(),
        :reps => 3,
        :filter => r"",
        :label => "",
    )
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--suite"; cfg[:suite] = args[i + 1]; i += 2
        elseif a == "--cache"; cfg[:cache] = args[i + 1]; i += 2
        elseif a == "--build-golden"; cfg[:build_golden] = args[i + 1]; i += 2
        elseif a == "--golden"; cfg[:golden] = args[i + 1]; i += 2
        elseif a == "--out-tsv"; cfg[:out_tsv] = args[i + 1]; i += 2
        elseif a == "--compare-tsv"; cfg[:compare_tsv] = args[i + 1]; i += 2
        elseif a == "--workers"; cfg[:workers] = parse(Int, args[i + 1]); i += 2
        elseif a == "--reps"; cfg[:reps] = parse(Int, args[i + 1]); i += 2
        elseif a == "--filter"; cfg[:filter] = Regex(args[i + 1]); i += 2
        elseif a == "--label"; cfg[:label] = args[i + 1]; i += 2
        else error("Unknown option: $a")
        end
    end
    has_cache(dir) = isdir(dir) && any(f -> endswith(f, ".jls") && !startswith(f, "golden_"), readdir(dir))
    if !has_cache(cfg[:cache]) && has_cache("/Users/sascha/code/wndr/benchmarks/cache")
        cfg[:cache] = "/Users/sascha/code/wndr/benchmarks/cache"
    end
    cfg
end

function load_tsv_map(path::String)
    lines = readlines(path)
    hdr = split(lines[1], '\t')
    idx = Dict(h => i for (i, h) in enumerate(hdr))
    m = Dict{String,Dict{String,String}}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        cols = split(ln, '\t')
        row = Dict(h => cols[idx[h]] for h in hdr)
        m[row["case"]] = row
    end
    m
end

function main(args)
    cfg = parse_args(args)
    cases = GoldenCase[]
    if cfg[:suite] in ("synthetic", "all")
        append!(cases, build_synthetic_cases())
    end
    if cfg[:suite] in ("cached", "all")
        append!(cases, build_cached_cases(cfg[:cache]))
    end
    cases = filter(c -> occursin(cfg[:filter], c.name), cases)
    println("Golden Regular Path Tracking Baseline | suite=$(cfg[:suite]) | cases=$(length(cases)) | workers=$(cfg[:workers]) | reps=$(cfg[:reps])")
    flush(stdout)

    # Mode 1: Build and verify golden ground truth
    if cfg[:build_golden] !== nothing
        golden = Dict{String,Any}()
        total_paths = 0
        total_issues = 0
        @printf("%-42s %6s %6s %6s %6s %6s  %-16s\n",
            "case", "paths", "ok", "rev_ok", "conf", "cert", "sha16")
        println("-"^98)
        for c in cases
            ref = run_strict_golden_reference(c, cfg[:workers])
            n = length(c.starts)
            total_paths += n
            # Check strict invariants (allow duplicate-start synthetic cases like overdet_fold_6x2)
            has_dup_starts = length(unique(c.starts)) < n
            ok_flag = ref.n_ok == n && ref.n_rev_ok == n && ref.exact_diffs == 0 &&
                (has_dup_starts || (ref.n_conf == 0 && (!c.certifiable || ref.n_cert == n)))
            ok_flag || (total_issues += 1)
            golden[c.name] = (;
                category = c.category,
                n_paths = n,
                statuses = ref.statuses,
                xs = c.exact_goals !== nothing ? c.exact_goals : ref.xs,
                n_cert = ref.n_cert,
                n_rev_ok = ref.n_rev_ok,
                sha = quantized_endpoint_sha(c.exact_goals !== nothing ? c.exact_goals : ref.xs),
            )
            @printf("%-42s %6d %6d %6d %6d %6d  %-16s%s\n",
                c.name, n, ref.n_ok, ref.n_rev_ok, ref.n_conf, ref.n_cert,
                golden[c.name].sha, ok_flag ? "" : "  [CHECK!]")
            flush(stdout)
        end
        mkpath(dirname(abspath(cfg[:build_golden])))
        serialize(cfg[:build_golden], golden)
        println("-"^98)
        println("Saved golden ground truth ($total_paths paths, $total_issues warnings) to $(cfg[:build_golden])")
        return
    end

    # Mode 2: Measure default regular tracker (and optionally verify against golden + compare TSV)
    golden = cfg[:golden] === nothing ? nothing : deserialize(cfg[:golden])
    prev_tsv = cfg[:compare_tsv] === nothing ? nothing : load_tsv_map(cfg[:compare_tsv])

    rows = NamedTuple[]
    tot_paths = 0; tot_ok = 0; tot_fail = 0; tot_sdiff = 0; tot_cdiff = 0
    tot_acc = 0; tot_rej = 0; tot_fac = 0; tot_slv = 0; tot_cost = 0; tot_retrack = 0
    tot_ms = 0.0
    prev_tot_ms = 0.0
    prev_tot_fac = 0
    speedups = Float64[]

    @printf("%-42s %6s %6s %5s %5s %9s %9s %8s %7s\n",
        "case", "paths", "ok", "sdiff", "cdiff", "steps", "LUs", "ms", "ratio")
    println("-"^108)
    for c in cases
        obs = run_default_regular(c, cfg[:workers], cfg[:reps])
        n = length(c.starts)
        ref_statuses, ref_xs = if c.exact_goals !== nothing
            (fill(:success, n), c.exact_goals)
        elseif golden !== nothing && haskey(golden, c.name)
            g = golden[c.name]
            (g.statuses, g.xs)
        else
            (nothing, nothing)
        end
        cmp = ref_xs === nothing ? (; status_diffs = 0, coord_diffs = 0, max_err = NaN) :
            compare_against_goals(obs.statuses, obs.xs, ref_statuses, ref_xs)

        ratio_str = "   —  "
        if prev_tsv !== nothing && haskey(prev_tsv, c.name)
            p_ms = parse(Float64, prev_tsv[c.name]["wall_ms"])
            p_fac = parse(Int, prev_tsv[c.name]["factorizations"])
            prev_tot_ms += p_ms
            prev_tot_fac += p_fac
            sp = p_ms / obs.wall_ms
            push!(speedups, sp)
            ratio_str = @sprintf("%5.2fx", sp)
        end

        tot_paths += n; tot_ok += obs.n_ok; tot_fail += obs.n_fail
        tot_sdiff += cmp.status_diffs; tot_cdiff += cmp.coord_diffs
        tot_acc += obs.acc; tot_rej += obs.rej; tot_fac += obs.fac
        tot_slv += obs.slv; tot_cost += obs.cost; tot_retrack += obs.n_retrack
        tot_ms += obs.wall_ms

        push!(rows, (;
            case = c.name, category = c.category, paths = n,
            ok = obs.n_ok, fail = obs.n_fail, conflicts = obs.n_conf, retracked = obs.n_retrack,
            ext_paths = obs.n_ext, status_diffs = cmp.status_diffs, coord_diffs = cmp.coord_diffs,
            accepted = obs.acc, rejected = obs.rej, factorizations = obs.fac,
            solves = obs.slv, cost_units = obs.cost,
            wall_ms = round(obs.wall_ms; digits = 3), sha = obs.sha,
        ))
        flag = (cmp.status_diffs > 0 || cmp.coord_diffs > 0 || obs.n_fail > 0) ? " [DIFF!]" : ""
        @printf("%-42s %6d %6d %5d %5d %9d %9d %8.2f %s%s\n",
            c.name, n, obs.n_ok, cmp.status_diffs, cmp.coord_diffs,
            obs.acc + obs.rej, obs.fac, obs.wall_ms, ratio_str, flag)
        flush(stdout)
    end
    println("-"^108)
    @printf("TOTAL (%d cases): paths=%d ok=%d fail=%d sdiff=%d cdiff=%d retrack=%d steps=%d (acc=%d rej=%d) LUs=%d wall=%.2f ms\n",
        length(cases), tot_paths, tot_ok, tot_fail, tot_sdiff, tot_cdiff, tot_retrack,
        tot_acc + tot_rej, tot_acc, tot_rej, tot_fac, tot_ms)
    if !isempty(speedups)
        geomean_sp = exp(mean(log.(speedups)))
        sum_sp = prev_tot_ms / tot_ms
        lu_delta = 100.0 * (tot_fac - prev_tot_fac) / prev_tot_fac
        @printf("VS BASELINE: sum_speedup=%.3fx (%.2f -> %.2f ms) | geomean=%.3fx | LU_delta=%+.2f%% (%d -> %d)\n",
            sum_sp, prev_tot_ms, tot_ms, geomean_sp, lu_delta, prev_tot_fac, tot_fac)
    end

    if cfg[:out_tsv] !== nothing
        mkpath(dirname(abspath(cfg[:out_tsv])))
        open(cfg[:out_tsv], "w") do io
            cols = keys(first(rows))
            println(io, join(string.(cols), '\t'))
            for r in rows
                println(io, join([getfield(r, k) for k in cols], '\t'))
            end
        end
        println("Wrote baseline TSV to $(cfg[:out_tsv])")
    end

    if tot_sdiff > 0 || tot_cdiff > 0 || tot_fail > 0
        println(stderr, "GOLDEN BASELINE MISMATCH: fail=$tot_fail status_diffs=$tot_sdiff coord_diffs=$tot_cdiff")
        exit(1)
    end
end

main(ARGS)
