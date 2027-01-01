# Perturbation suites S01 to S12 from PR 788, commit 24c9f845.
# S13 checks the four certified examples added after review.
# S14 repeats the full analytic sweep from the review.
# S15 tests cancellation of the nonlinear remainder in fixed directions.
# See README.md for coverage and reference limits.

using HomotopyContinuation, HomotopyContinuation.ModelKit
using HomotopyContinuation: set_scale!
using LinearAlgebra, Printf, Random, Serialization, Statistics, TOML

const HC = HomotopyContinuation
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "benchmarks", "harness", "load_system.jl"))
include(joinpath(ROOT, "benchmarks", "harness", "scaled.jl"))
include("phase_folds.jl")
include("phase_suites.jl")

BLAS.set_num_threads(1)

const DEFAULT_REG_OPTS = TrackerOptions(;
    β_τ = 0.8, max_steps = 10_000,
    max_dd_steps = 3_000, max_qd_steps = 400, max_cost_units = 60_000,
    regular = HC.HCCore._REGULAR_DEFAULT
)

const STRICT_REF_OPTS = TrackerOptions(;
    β_τ = 0.2, max_steps = 20_000,
    max_dd_steps = 6_000, max_qd_steps = 1_000, max_cost_units = 200_000,
    regular = HC.HCCore._STRICT_RULES
)

struct SuiteRow
    suite::String
    case::String
    trials::Int
    passed::Int
    jumps::Int
    failures::Int
    max_work_ratio::Float64
    total_lus::Int
    notes::String
end

@inline function rel_err(a::AbstractVector, b::AbstractVector)
    err = norm(a - b, Inf) / max(1.0, norm(a, Inf), norm(b, Inf))
    return isfinite(err) ? err : Inf
end

# Run first-pass tracking (either scalar or batch via solve with retrack=() and detours=:none)
# so failures and branch jumps are NEVER masked by retry/detour fallbacks unless requested.
function eval_paths(
        H, starts, goals; opts::TrackerOptions = DEFAULT_REG_OPTS,
        mode::Symbol = :scalar, allow_restart::Bool = false,
        scale::Union{Nothing, Vector{Float64}} = nothing, tol::Float64 = 1.0e-7
    )
    n = length(starts)
    n == length(goals) && n > 0 || error("Missing reference endpoints")
    jumps = 0
    fails = 0
    lus = 0
    steps = 0
    if mode === :scalar && !allow_restart
        T = Tracker(H; options = opts)
        if scale !== nothing
            copyto!(T.s, scale)
        else
            set_scale!(T, starts)
        end
        for i in 1:n
            r = track(T, starts[i])
            lus += r.factorizations
            steps += r.accepted_steps + r.rejected_steps
            if !is_success(r)
                fails += 1
            elseif rel_err(r.x, goals[i]) > tol
                jumps += 1
            end
        end
    else
        # Use solve() with retrack = () when !allow_restart, or with straight-reanchor allowed
        retrack = allow_restart ? (HC.HCCore.with_options(opts; β_τ = min(0.4, opts.β_τ), regular = HC.HCCore._STRICT_RULES),) : ()
        R = if scale === nothing
            solve(
                H, starts; options = opts, retrack = retrack, targets = :regular,
                endgame = nothing, certify = :none, verify = :none,
                detours = :none, tearing = :none, normalize = Inf, workers = 1,
                show_progress = false
            )
        else
            # First pass directly with explicit scale
            recs = HC.HCCore.first_pass([H], starts, opts, 0.0, Dict(:first => 0.0), false; scale = scale)
            (; records = recs)
        end
        length(R.records) == n || error("Incomplete batch")
        for i in 1:n
            rec = R.records[i]
            rec.start == i || error("Unexpected start index")
            lus += sum(a -> a.factorizations, rec.attempts)
            steps += sum(a -> a.accepted_steps + a.rejected_steps, rec.attempts)
            if !is_success(rec)
                fails += 1
            elseif rel_err(rec.x, goals[i]) > tol
                jumps += 1
            end
        end
    end
    return (; ok = (jumps == 0 && fails == 0), jumps, fails, lus, steps, n)
end

# Helper builders for canonical analytic problems
function make_fold_system(;
        n::Int = 2, k_folds::Int = 1, gap::Float64 = 1.0e-7,
        b::Float64 = 0.371, η::Float64 = 0.95, row_mix::Bool = false,
        row_swap::Bool = false, smooth_drift::Float64 = 0.0
    )
    @var x[1:n] t e
    s0 = 2 + t^2 - t^3 / 3
    eqs = Expression[]
    for j in 1:k_folds
        push!(eqs, (x[j] - s0)^2 - (t^2 + e^2))
    end
    for j in (k_folds + 1):n
        drift = smooth_drift == 0.0 ? Expression(1) : (1 + smooth_drift * t)
        push!(eqs, drift * (x[j] - (1 + 0.01 * j * t)))
    end
    if row_mix && k_folds >= 2
        e1, e2 = eqs[1], eqs[2]
        eqs[1] = e1 + 0.3 * e2
        eqs[2] = 0.2 * e1 - e2
    elseif row_swap && n >= 2
        eqs[1], eqs[2] = eqs[2], eqs[1]
    end
    F = InterpretedSystem(System(eqs, x, [t, e]))
    p0 = complex(-b, η * gap)
    p1 = p0 + 1
    H = ParameterHomotopy(F, ComplexF64[p0, gap], ComplexF64[p1, gap])
    function root(r, signs)
        v = Vector{ComplexF64}(undef, n)
        c = 2 + r^2 - r^3 / 3
        sq = sqrt(r^2 + gap^2)
        for j in 1:k_folds
            v[j] = c + signs[j] * sq
        end
        for j in (k_folds + 1):n
            v[j] = 1 + 0.01 * j * r
        end
        return v
    end
    # Build up to 8 representative branches (covering all sign combinations for k<=3)
    n_br = min(8, 1 << k_folds)
    sign_sets = [[((m >> (j - 1)) & 1 == 0 ? 1 : -1) for j in 1:k_folds] for m in 0:(n_br - 1)]
    starts = [root(p0, sg) for sg in sign_sets]
    goals = [root(p1, sg) for sg in sign_sets]
    return (F, H, starts, goals)
end

function make_pinch_system(; n::Int = 1, gap::Float64 = 1.0e-16, b::Float64 = 0.5)
    @var u[1:n] t e
    eqs = Expression[u[1]^2 - ((t - b)^2 + e^2)]
    for k in 2:n
        push!(eqs, u[k] - (1 + 0.01 * k * t))
    end
    F = InterpretedSystem(System(eqs, u, [t, e]))
    H = ParameterHomotopy(F, ComplexF64[0.0, gap], ComplexF64[1.0, gap])
    root(s, sgn) = ComplexF64[k == 1 ? sgn * sqrt((s - b)^2 + gap^2) : (1 + 0.01 * k * s) for k in 1:n]
    starts = [root(0.0, 1), root(0.0, -1)]
    goals = [root(1.0, 1), root(1.0, -1)]
    return (F, H, starts, goals)
end

function make_narrow_turn_system(; n::Int = 2, gap::Float64 = 1.0e-16, b::Float64 = 0.371)
    @var u[1:n] p e
    eqs = Expression[(p^2 + e^2) * u[1]^2 - (p - im * e)^2]
    for k in 2:n
        push!(eqs, u[k] - (1 + 0.01 * k * p))
    end
    F = InterpretedSystem(System(eqs, u, [p, e]))
    H = ParameterHomotopy(F, ComplexF64[-b, gap], ComplexF64[1 - b, gap])
    rt(s) = (s - im * gap) / hypot(s, gap)
    root(s, sgn) = ComplexF64[k == 1 ? sgn * rt(s) : (1 + 0.01 * k * s) for k in 1:n]
    starts = [root(-b, 1), root(-b, -1)]
    goals = [root(1 - b, 1), root(1 - b, -1)]
    return (F, H, starts, goals)
end

function make_overdet_fold(; δ::Float64 = 1.0e-8, rscales = exp2.(Float64[-30, 30, -20, 25, -10, 15]))
    @var xv1 xv2 qa qb
    F = InterpretedSystem(
        System(
            [
                rscales[1] * (xv1^2 - qa),
                rscales[2] * (xv2^2 - qb),
                rscales[3] * ((xv1^2 - qa) + (xv2^2 - qb)),
                rscales[4] * (2 * (xv1^2 - qa) - (xv2^2 - qb)),
                rscales[5] * (xv1^2 - qa) * (xv2 + 1),
                rscales[6] * ((xv1^2 - qa) + 3 * (xv2^2 - qb)),
            ]; variables = [xv1, xv2], parameters = [qa, qb]
        )
    )
    p0 = ComplexF64[1.0 + δ * im, 2.0 + 0.1im]
    p1 = ComplexF64[-1.0 + δ * im, 3.0 - 0.2im]
    H = ParameterHomotopy(F, p0, p1)
    x1_0, x1_1 = sqrt(p0[1]), im * sqrt(-p1[1])
    x2_0, x2_1 = sqrt(p0[2]), sqrt(p1[2])
    starts = [ComplexF64[s1 * x1_0, s2 * x2_0] for s1 in (1, -1) for s2 in (1, -1)]
    goals = [ComplexF64[s1 * x1_1, s2 * x2_1] for s1 in (1, -1) for s2 in (1, -1)]
    return (F, H, starts, goals)
end

function load_fixtures()
    vec64(xs) = ComplexF64[complex(pair...) for pair in xs]
    sys_f = load_system("hcjl/fano_quintic_lines.toml")
    F_f = InterpretedSystem(build_system(sys_f, Variable, System))
    df = TOML.parsefile(joinpath(ROOT, "test", "fixtures", "guarded_fano.toml"))
    H_f = ParameterHomotopy(F_f, vec64(df["p"]), vec64(df["q"]); path = :arc, bend = df["bend"])

    sys_s = load_system("tier_a/steiner_conics.toml")
    F_s = InterpretedSystem(build_system(sys_s, Variable, System))
    ds = TOML.parsefile(joinpath(ROOT, "test", "fixtures", "guarded_steiner.toml"))
    H_s = ParameterHomotopy(F_s, vec64(ds["p"]), vec64(ds["q"]))
    return (
        fano = (F = F_f, H = H_f, starts = vec64.(df["starts"]), goals = vec64.(df["goals"]), scale = nothing),
        steiner = (F = F_s, H = H_s, starts = vec64.(ds["starts"]), goals = vec64.(ds["goals"]), scale = Float64.(ds["scale"])),
    )
end

# ---------------------------------------------------------------------------
# S01: Initial-step jitter sweep
# ---------------------------------------------------------------------------
function run_S01(opts::TrackerOptions, fixtures)
    rows = SuiteRow[]
    h0s = [0.023, 0.031, 0.039, 0.045, 0.0487, 0.05, 0.0513, 0.057, 0.068, 0.083, 0.11]
    _, H_a1, s_a1, g_a1 = make_fold_system(; n = 2, k_folds = 1, gap = 1.0e-7, row_swap = true)
    _, H_a5, s_a5, g_a5 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, row_mix = true)
    _, H_a3, s_a3, g_a3 = make_fold_system(; n = 38, k_folds = 1, gap = 1.0e-7)
    _, H_od, s_od, g_od = make_overdet_fold(; δ = 1.0e-8)
    _, H_nt, s_nt, g_nt = make_narrow_turn_system(; n = 2, gap = 1.0e-14, b = 0.371)

    cases = [
        ("A1_fold_swap", H_a1, s_a1, g_a1, :scalar, nothing, false),
        ("A5_double_fold", H_a5, s_a5, g_a5, :scalar, nothing, false),
        ("A3_n38_fold_batch", H_a3, vcat(s_a3, s_a3, s_a3, s_a3), vcat(g_a3, g_a3, g_a3, g_a3), :batch, nothing, false),
        ("overdet_fold_6x2", H_od, vcat(s_od, s_od), vcat(g_od, g_od), :batch, nothing, false),
        ("narrow_turn_1e-14", H_nt, s_nt, g_nt, :scalar, nothing, true),
        ("fixture_fano_arc", fixtures.fano.H, fixtures.fano.starts, fixtures.fano.goals, :batch, nothing, false),
        ("fixture_steiner_real", fixtures.steiner.H, fixtures.steiner.starts, fixtures.steiner.goals, :batch, fixtures.steiner.scale, false),
    ]
    for (cname, H, st, gl, mode, sc, rest) in cases
        passed = 0; jumps = 0; fails = 0; lus_list = Int[]; bad_h = Float64[]
        for h0 in h0s
            o = HC.HCCore.with_options(opts; initial_step = h0)
            r = eval_paths(H, st, gl; opts = o, mode = mode, scale = sc, allow_restart = rest)
            passed += r.ok ? 1 : 0
            jumps += r.jumps; fails += r.fails
            push!(lus_list, r.lus)
            r.ok || push!(bad_h, h0)
        end
        ratio = maximum(lus_list) / max(1, minimum(lus_list))
        note = isempty(bad_h) ? "" : "fail h0=$(bad_h[1:min(4, end)])"
        push!(rows, SuiteRow("S01_h0_jitter", cname, length(h0s), passed, jumps, fails, ratio, sum(lus_list), note))
    end
    return rows
end

# ---------------------------------------------------------------------------
# S02: Crossing-location phase shift sweep across (0, 1)
# ---------------------------------------------------------------------------
function run_S02(opts::TrackerOptions)
    rows = SuiteRow[]
    bs = [
        0.004, 0.011, 0.025, 0.049, 0.05, 0.051, 0.099, 0.1, 0.147, 0.211,
        0.301, 0.371, 0.499, 0.5, 0.501, 0.629, 0.743, 0.851, 0.9, 0.949,
        0.95, 0.989, 0.996,
    ]
    # 1. Single fold phase sweep
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = Float64[]
        for b in bs
            _, H, st, gl = make_fold_system(; n = 2, k_folds = 1, gap = 1.0e-7, b = b, η = 0.95)
            r = eval_paths(H, st, gl; opts = opts)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, b)
        end
        push!(
            rows, SuiteRow(
                "S02_phase_sweep", "single_fold_1e-7", length(bs), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "bad b=$(bad[1:min(4, end)])"
            )
        )
    end
    # 2. Double simultaneous fold phase sweep (even det phase = +1!)
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = Float64[]
        for b in bs
            _, H, st, gl = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, b = b, η = 0.95, row_mix = true)
            r = eval_paths(H, st, gl; opts = opts)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, b)
        end
        push!(
            rows, SuiteRow(
                "S02_phase_sweep", "double_fold_1e-7", length(bs), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "bad b=$(bad[1:min(4, end)])"
            )
        )
    end
    # 3. Real-axis narrow turn (1e-16) with straight restart allowed
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = Float64[]
        for b in bs
            _, H, st, gl = make_narrow_turn_system(; n = 2, gap = 1.0e-16, b = b)
            r = eval_paths(H, st, gl; opts = opts, mode = :batch, allow_restart = true)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, b)
        end
        push!(
            rows, SuiteRow(
                "S02_phase_sweep", "narrow_turn_1e-16", length(bs), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "bad b=$(bad[1:min(4, end)])"
            )
        )
    end
    # 4. Stationary quadratic hiding exchange (SQ) phase sweep across (0, 1) × h0 jitter
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = String[]
        @var qx qz qy qt qe qa
        qu = 2 + qt^2 - qt^3 / 3
        qf = (qt + im * qe) * ((qx - qu)^2 - (qt^2 + qe^2))
        qg = (qz - 2)^2 - qa^2
        F_sq = InterpretedSystem(System([2 * qf + qg, qf - 3 * qg, qy^4 - 1], [qx, qz, qy], [qt, qe, qa]))
        qgap = 1.1509824544889134e-7; qsep = 0.0021370945935248837
        qroot(s, j) = ComplexF64[2 + s^2 - s^3 / 3 + (-1)^j * sqrt(s^2 + qgap^2), 2 + qsep, im^((j - 1) ÷ 2)]
        sq_bs = [0.0029019992500172284, 0.011, 0.049, 0.05, 0.051, 0.075, 0.147, 0.371, 0.5, 0.743, 0.95, 0.975]
        for b in sq_bs
            qs0 = complex(-b, -0.9717711525186257 * qgap)
            H_sq = ParameterHomotopy(F_sq, [qs0, qgap, qsep], [1 + qs0, qgap, qsep])
            s_sq = [qroot(qs0, j) for j in 1:8]; g_sq = [qroot(1 + qs0, j) for j in 1:8]
            b_ok = true; b_j = 0; b_f = 0; b_l = 0
            for h0 in (0.031, 0.05, 0.077)
                r = eval_paths(H_sq, s_sq, g_sq; opts = HC.HCCore.with_options(opts; initial_step = h0), mode = :batch)
                b_ok &= r.ok; b_j += r.jumps; b_f += r.fails; b_l += r.lus
            end
            passed += b_ok ? 1 : 0; jumps += b_j; fails += b_f; push!(lus, b_l)
            b_ok || push!(bad, "b=$b(j=$b_j)")
        end
        push!(
            rows, SuiteRow(
                "S02_phase_sweep", "SQ_hidden_exchange", length(sq_bs), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad[1:min(4, end)], ", ")
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S03: Row & column scaling invariance (including subnormal det trap & Scaled wrapper!)
# ---------------------------------------------------------------------------
# Support the scalar fields on PR 764 and the grouped determinant on PR 788.
function trial_det_error(p, reference)
    isnothing(p) && return Inf
    if hasproperty(p, :det_trial)
        d = p.det_trial
        r, i, e = d.r, d.i, d.e
    else
        p.det_trial_ok || return Inf
        r, i, e = p.det_trial_r, p.det_trial_i, p.det_trial_e
    end
    z = Complex{BigFloat}(r, i) * ldexp(big(1.0), e)
    return Float64(abs(z - reference) / abs(reference))
end

function run_S03(opts::TrackerOptions)
    rows = SuiteRow[]
    # 1. Direct determinant extraction test under alternating subnormal-trap diagonal scales
    #    D = diag(2^-550, 2^-500, 2^525, 2^525): det = 1, intermediate product hits 2^-1050 (subnormal!)
    let
        rng = MersenneTwister(303)
        scales_list = [
            ("mod_1e3", [1.0e-3, 1.0e3, 1.0e-2, 1.0e2]),
            ("pow2_30", exp2.([-30.0, 30.0, -25.0, 25.0])),
            ("nonpow2_1e12", [1.0e-12, 1.0e12, 3.7e-11, 2.9e11]),
            ("subnorm_trap_f64", [exp2(-550.0), exp2(-500.0), exp2(525.0), exp2(525.0)]),
            ("subnorm_trap_1e160", [1.0e-160, 1.0e-160, 1.0e160, 1.0e160]),
        ]
        passed = 0; fails = 0; bad = String[]
        for (sname, sc) in scales_list
            # A triangular matrix keeps the diagonal pivots in the intended order.
            A0 = Diagonal(sc) * (Matrix{ComplexF64}(I, 4, 4) .+ 0.05 .* triu(randn(rng, ComplexF64, 4, 4), 1))
            # Compute the determinant independently at higher precision.
            d_ref = det(Complex{BigFloat}.(A0))
            F_s = HC.SplitLU(4)
            HC.factorize!(F_s, A0)
            # Read the trial determinant after a real Newton guard update.
            # The batch update includes its scale fallback on each lane.
            rules = HC.HCCore._REGULAR_DEFAULT
            st = HC.TrackState(ones(ComplexF64, 4), 0.05, 0.8)
            HC.HCCore._det_newton_step!(st, F_s, 1, 1, rules)
            err_s = trial_det_error(st.history, d_ref)
            BF = HC.LA.BatchSplitLU{8}(4)
            M8 = [ModelKit.ComplexVec8(A0[i, j]) for i in 1:4, j in 1:4]
            HC.LA.batch_factorize!(BF, M8)
            slots = [(; st = HC.TrackState(ones(ComplexF64, 4), 0.05, 0.8), iters = 0) for _ in 1:8]
            HC.HCCore._batch_det_newton_typed!(slots, collect(1:8), BF, BF.nonsingular, 8, rules)
            err_b = maximum(slot -> trial_det_error(slot.st.history, d_ref), slots)

            ok = err_s < 1.0e-10 && err_b < 1.0e-10
            passed += ok ? 1 : 0
            ok || (fails += 1; push!(bad, "$sname(sc=$(round(err_s; sigdigits = 2)),simd=$(round(err_b; sigdigits = 2)))"))
        end
        push!(
            rows, SuiteRow(
                "S03_scaling", "det_subnormal_trap", length(scales_list), passed, 0, fails,
                1.0, 0, isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # 2. Fold tracking under explicit row/col scaling AND Scaled(F, c, d) wrapper
    let
        F0, H0, st0, gl0 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, row_mix = true)
        rng = MersenneTwister(304)
        configs = [
            ("unscaled", ones(4), ones(4), false),
            ("Scaled_1e3_a", exp10.(6 .* rand(rng, 4) .- 3), exp10.(6 .* rand(rng, 4) .- 3), true),
            ("Scaled_1e3_b", exp10.(6 .* rand(rng, 4) .- 3), exp10.(6 .* rand(rng, 4) .- 3), true),
            ("Scaled_2p30", exp2.(Float64[-30, 30, -25, 25]), exp2.(Float64[20, -20, 15, -15]), true),
            ("Scaled_1e12", [1.0e-12, 1.0e12, 3.3e-11, 7.1e11], [1.0e-6, 1.0e6, 2.2e-5, 5.1e5], true),
        ]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for (tag, c, d, use_wrap) in configs
            G = use_wrap ? Scaled(F0, c, d) : F0
            H = ParameterHomotopy(G, H0.p, H0.q)
            st = [s ./ d for s in st0]
            gl = [g ./ d for g in gl0]
            # Check scalar and batch execution.
            r1 = eval_paths(H, st, gl; opts = opts, mode = :scalar)
            r2 = eval_paths(H, vcat(st, st), vcat(gl, gl); opts = opts, mode = :batch)
            ok = r1.ok && r2.ok
            passed += ok ? 1 : 0
            jumps += r1.jumps + r2.jumps; fails += r1.fails + r2.fails
            push!(lus, r1.lus)
            ok || push!(bad, "$tag(sc_j=$(r1.jumps),bt_j=$(r2.jumps),sc_f=$(r1.fails),bt_f=$(r2.fails))")
        end
        # Report whether the wrapper changes probe availability.
        can_p_raw = HC.HCCore._can_probe(H0)
        can_p_sc = HC.HCCore._can_probe(ParameterHomotopy(Scaled(F0, ones(4), ones(4)), H0.p, H0.q))
        probe_note = can_p_raw == can_p_sc ? "" : "Scaled disables _can_probe ($can_p_raw->$can_p_sc)"
        note = join(filter(!isempty, [isempty(bad) ? "" : join(bad, "; "), probe_note]), " | ")
        push!(
            rows, SuiteRow(
                "S03_scaling", "double_fold_scaled_wrap", length(configs), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), note
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S04: Permutation, Unitary Equation/Variable Mixing, & Complex Phase Rotation
# ---------------------------------------------------------------------------
function run_S04(opts::TrackerOptions)
    rows = SuiteRow[]
    rng = MersenneTwister(404)

    # 1. Haar unitary equation mixing Q * F(x, t) = 0 on n=6 single fold & n=4 double fold
    for (tag, n, kf) in (("unitary_eq_mix_n6_1fold", 6, 1), ("unitary_eq_mix_n4_2fold", 4, 2))
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Int[]
        @var x[1:n] t e
        s0 = 2 + t^2 - t^3 / 3
        base_eqs = Expression[j <= kf ? ((x[j] - s0)^2 - (t^2 + e^2)) : (x[j] - (1 + 0.01 * j * t)) for j in 1:n]
        gap = 1.0e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        rt(r, signs) = ComplexF64[j <= kf ? (2 + r^2 - r^3 / 3 + signs[j] * sqrt(r^2 + gap^2)) : (1 + 0.01 * j * r) for j in 1:n]
        sign_sets = [[((m >> (j - 1)) & 1 == 0 ? 1 : -1) for j in 1:kf] for m in 0:((1 << kf) - 1)]
        starts = [rt(p0, sg) for sg in sign_sets]
        goals = [rt(p1, sg) for sg in sign_sets]
        for trial in 1:6
            Q = Matrix(qr(randn(rng, ComplexF64, n, n)).Q)
            eqs_q = [sum(Q[i, j] * base_eqs[j] for j in 1:n) for i in 1:n]
            F = InterpretedSystem(System(eqs_q, x, [t, e]))
            H = ParameterHomotopy(F, ComplexF64[p0, gap], ComplexF64[p1, gap])
            r = eval_paths(H, starts, goals; opts = opts)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, trial)
        end
        push!(
            rows, SuiteRow(
                "S04_symmetry", tag, 6, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail trials=$bad"
            )
        )
    end

    # 2. Haar unitary VARIABLE rotation x = Q * y (non-axis-aligned fold!)
    for (tag, n, kf) in (("unitary_var_rot_n4_1fold", 4, 1), ("unitary_var_rot_n4_2fold", 4, 2))
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Int[]
        @var y[1:n] t e
        s0 = 2 + t^2 - t^3 / 3
        gap = 1.0e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        rt(r, signs) = ComplexF64[j <= kf ? (2 + r^2 - r^3 / 3 + signs[j] * sqrt(r^2 + gap^2)) : (1 + 0.01 * j * r) for j in 1:n]
        sign_sets = [[((m >> (j - 1)) & 1 == 0 ? 1 : -1) for j in 1:kf] for m in 0:((1 << kf) - 1)]
        starts_x = [rt(p0, sg) for sg in sign_sets]
        goals_x = [rt(p1, sg) for sg in sign_sets]
        for trial in 1:6
            Q = Matrix(qr(randn(rng, ComplexF64, n, n)).Q)
            x_expr = [sum(Q[i, j] * y[j] for j in 1:n) for i in 1:n]
            eqs_y = Expression[j <= kf ? ((x_expr[j] - s0)^2 - (t^2 + e^2)) : (x_expr[j] - (1 + 0.01 * j * t)) for j in 1:n]
            F = InterpretedSystem(System(eqs_y, y, [t, e]))
            H = ParameterHomotopy(F, ComplexF64[p0, gap], ComplexF64[p1, gap])
            starts_y = [Q' * sx for sx in starts_x]
            goals_y = [Q' * gx for gx in goals_x]
            r = eval_paths(H, starts_y, goals_y; opts = opts)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, trial)
        end
        push!(
            rows, SuiteRow(
                "S04_symmetry", tag, 6, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail trials=$bad"
            )
        )
    end

    # 3. Time-varying complex equation phase factor (1 + i*α*t)^2 * F_fold(x, t)
    let
        @var x y t e
        s0 = 2 + t^2 - t^3 / 3
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        gap = 1.0e-7; b = 0.371; η = 0.95
        p0 = complex(-b, η * gap); p1 = p0 + 1
        rt(r, sg) = ComplexF64[2 + r^2 - r^3 / 3 + sg * sqrt(r^2 + gap^2), 1 + r^2]
        starts = [rt(p0, 1), rt(p0, -1)]
        goals = [rt(p1, 1), rt(p1, -1)]
        for α in (0.0, 2.0, 5.0, 10.0, 25.0)
            fac = (1 + im * α * t)^2
            F = InterpretedSystem(System([fac * ((x - s0)^2 - (t^2 + e^2)), (1 - im * α * t) * (y - (1 + t^2))], [x, y], [t, e]))
            H = ParameterHomotopy(F, ComplexF64[p0, gap], ComplexF64[p1, gap])
            r = eval_paths(H, starts, goals; opts = opts)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, α)
        end
        push!(
            rows, SuiteRow(
                "S04_symmetry", "complex_phase_factor_fold", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail α=$bad"
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S05: Dimension-padding cliffs (n=2..58) & multi-vanishing-row Q3 blind spot
# ---------------------------------------------------------------------------
function run_S05(opts::TrackerOptions)
    rows = SuiteRow[]
    dims = [2, 4, 5, 8, 9, 12, 13, 24, 38, 58]

    # 1. Dimension padding of single fold (gap = 1e-7) across n = 2..58
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = Int[]
        for n in dims
            _, H, st, gl = make_fold_system(; n = n, k_folds = 1, gap = 1.0e-7, b = 0.371, η = 0.95)
            # Test batch (8 copies) AND scalar
            r1 = eval_paths(H, st, gl; opts = opts, mode = :scalar)
            r2 = eval_paths(H, repeat(st, 4), repeat(gl, 4); opts = opts, mode = :batch)
            ok = r1.ok && r2.ok
            passed += ok ? 1 : 0; jumps += r1.jumps + r2.jumps; fails += r1.fails + r2.fails
            push!(lus, r1.lus)
            ok || push!(bad, n)
        end
        push!(
            rows, SuiteRow(
                "S05_dim_cliffs", "pad_single_fold_n2..58", length(dims), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail n=$bad"
            )
        )
    end

    # 2. Dimension padding of sub-ULP real pinch (gap = 1e-18, A9) across n = 1, 2, 4, 8, 9, 12, 16!
    #    Directly probes restart.jl's n_vars <= 8 ? 40 : 2 max_qd_steps cliff!
    let pinch_dims = [1, 2, 4, 8, 9, 12, 16]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for n in pinch_dims
            _, H, st, gl = make_pinch_system(; n = n, gap = 1.0e-18, b = 0.5)
            # Use full solve() with targets=:regular, endgame=nothing, detours=:none (triggers _recover_straight_reanchor!)
            R = solve(
                H, st; targets = :regular, endgame = nothing, detours = :none,
                certify = :none, verify = :all, tearing = :none, show_progress = false
            )
            ok = all(
                i -> is_success(R.records[i]) && R.records[i].reverse === :ok &&
                    rel_err(R.records[i].x, gl[i]) < 1.0e-8, 1:2
            )
            fl = count(!is_success, R.records)
            jp = count(i -> is_success(R.records[i]) && rel_err(R.records[i].x, gl[i]) >= 1.0e-8, 1:2)
            rv = count(r -> is_success(r) && r.reverse !== :ok, R.records)
            passed += ok ? 1 : 0; jumps += jp; fails += fl + rv
            push!(lus, sum(r -> sum(a -> a.factorizations, r.attempts), R.records))
            ok || push!(bad, "n=$n(fail=$fl,jump=$jp,rev_bad=$rv)")
        end
        push!(
            rows, SuiteRow(
                "S05_dim_cliffs", "pad_subulp_pinch_n1..16", length(pinch_dims), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # 3. Multi-vanishing-row fraction k/n in n = 12 (k = 1, 2, 3, 4, 5, 6) with smooth drift
    #    Probes Hadamard Q3 + top-2 outlier blind spot when k >= n/4!
    let ks = [1, 2, 3, 4, 5, 6]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for k in ks
            _, H, st, gl = make_fold_system(; n = 12, k_folds = k, gap = 1.0e-7, b = 0.371, η = 0.95, smooth_drift = 0.4)
            # Also check initial_step jitter {0.045, 0.05, 0.057}
            ok_k = true; jp_k = 0; fl_k = 0; lu_k = 0
            for h0 in (0.045, 0.05, 0.057)
                r = eval_paths(H, st, gl; opts = HC.HCCore.with_options(opts; initial_step = h0))
                ok_k &= r.ok; jp_k += r.jumps; fl_k += r.fails; lu_k += r.lus
            end
            passed += ok_k ? 1 : 0; jumps += jp_k; fails += fl_k; push!(lus, lu_k)
            ok_k || push!(bad, "k=$k(j=$jp_k,f=$fl_k)")
        end
        push!(
            rows, SuiteRow(
                "S05_dim_cliffs", "multi_vanishing_rows_n12", length(ks), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # 4. Direct unit probe of _had_effective_dL when 4 of 12 rows vanish (Q3 blind spot)
    let
        buf = zeros(Float64, 12)
        r_prev = vcat(fill(100.0, 4), ones(8)) # 4 rows shrunk by 10x each -> dL_row = log(10) per vanishing row
        r_next = ones(12)
        dL_raw = 4 * log(10.0) # exact det drop
        dL_eff = HC.HCCore._had_effective_dL(dL_raw, r_prev, r_next, buf, 12)
        # Should retain at least single-row collapse log(10.0) ≈ 2.3026, not diluted 4/12*log(10) ≈ 0.7675!
        ok = dL_eff >= 0.95 * log(10.0)
        push!(
            rows, SuiteRow(
                "S05_dim_cliffs", "had_Q3_4of12_unit", 1, ok ? 1 : 0, 0, ok ? 0 : 1,
                1.0, 0, @sprintf("dL_eff=%.3f vs log(10)=%.3f (ratio=%.2f)", dL_eff, log(10.0), dL_eff / log(10.0))
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S06: Execution context parity (scalar vs batch, lane packing, segment split)
# ---------------------------------------------------------------------------
function run_S06(opts::TrackerOptions, fixtures)
    rows = SuiteRow[]

    # 1. Lane packing and batch size on the four-variable double fold.
    let
        _, H_a5, s_a5, g_a5 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, row_mix = true)
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        packings = [
            ("scalar", s_a5, g_a5, :scalar),
            ("batch_8", repeat(s_a5, 2), repeat(g_a5, 2), :batch),
            ("batch_9", vcat(s_a5, s_a5, s_a5[1:1]), vcat(g_a5, g_a5, g_a5[1:1]), :batch),
            ("batch_15_rev", reverse(vcat(repeat(s_a5, 3), s_a5[1:3])), reverse(vcat(repeat(g_a5, 3), g_a5[1:3])), :batch),
            ("batch_17", vcat(repeat(s_a5, 4), s_a5[1:1]), vcat(repeat(g_a5, 4), g_a5[1:1]), :batch),
        ]
        for (tag, st, gl, mode) in packings
            r = eval_paths(H_a5, st, gl; opts = opts, mode = mode)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails
            push!(lus, round(Int, r.lus / length(st)))
            r.ok || push!(bad, tag)
        end
        push!(
            rows, SuiteRow(
                "S06_context", "lane_packing_A5", length(packings), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ",")
            )
        )
    end

    # 2. A new segment starts without the previous determinant history.
    let
        _, H_a5, s_a5, g_a5 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, b = 0.371, η = 0.95, row_mix = true)
        # Remaining time of crossing is r* = 1 - 0.371 = 0.629
        splits = [0.75, 0.65, 0.635, 0.63, 0.6295, 0.6291, 0.6289, 0.625, 0.5]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        T = Tracker(H_a5; options = opts)
        set_scale!(T, s_a5)
        for rm in splits
            ok_s = true; jp_s = 0; fl_s = 0; lu_s = 0
            for i in eachindex(s_a5)
                r1 = track(T, s_a5[i]; from = 1.0, to = rm)
                lu_s += r1.factorizations
                if !is_success(r1)
                    ok_s = false; fl_s += 1; continue
                end
                x_mid = r1.x_ext !== nothing ? r1.x_ext : r1.x
                r2 = track(T, x_mid; from = rm, to = 0.0)
                lu_s += r2.factorizations
                if !is_success(r2)
                    ok_s = false; fl_s += 1
                elseif rel_err(r2.x, g_a5[i]) > 1.0e-7
                    ok_s = false; jp_s += 1
                end
            end
            passed += ok_s ? 1 : 0; jumps += jp_s; fails += fl_s; push!(lus, lu_s)
            ok_s || push!(bad, rm)
        end
        push!(
            rows, SuiteRow(
                "S06_context", "segment_split_near_fold", length(splits), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail rm=$(bad[1:min(4, end)])"
            )
        )
    end

    # 3. Compare assignments and report work on the two fixtures.
    for (fname, fx) in (("parity_fano_sc_vs_bt", fixtures.fano), ("parity_steiner_sc_vs_bt", fixtures.steiner))
        r_sc = eval_paths(fx.H, fx.starts, fx.goals; opts = opts, mode = :scalar, scale = fx.scale)
        r_bt = eval_paths(fx.H, fx.starts, fx.goals; opts = opts, mode = :batch, scale = fx.scale)
        ok = r_sc.ok && r_bt.ok
        ratio = max(r_sc.lus, r_bt.lus) / max(1, min(r_sc.lus, r_bt.lus))
        note = ok ? @sprintf("sc_LU=%d bt_LU=%d", r_sc.lus, r_bt.lus) :
            "sc(j=$(r_sc.jumps),f=$(r_sc.fails)) bt(j=$(r_bt.jumps),f=$(r_bt.fails))"
        push!(
            rows, SuiteRow(
                "S06_context", fname, 2, (r_sc.ok ? 1 : 0) + (r_bt.ok ? 1 : 0),
                r_sc.jumps + r_bt.jumps, r_sc.fails + r_bt.fails, ratio, r_sc.lus + r_bt.lus, note
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S07: Adversarial Geometry & Mathematical Corner Cases
# ---------------------------------------------------------------------------
function run_S07(opts::TrackerOptions)
    rows = SuiteRow[]

    # 1. Opposing forward + backward singularities (tests _singularity_distance vector-average blinding!)
    #    x1 has forward fold at t = +0.40 (gap 1e-7), x2 has backward fold at t = -0.25 (before start or right behind!)
    let
        @var x1 x2 t e
        # At t ≈ 0.35: x1 sees forward singularity at s0 = +0.05; x2 has a singularity at t = 0.32 (behind by -0.03)!
        eqs = [
            (x1 - (2 + t^2))^2 - ((t - 0.4)^2 + e^2),
            (x2 - (2 + t^2))^2 - ((t - 0.34)^2 + (1.0e-3)^2),
        ]
        F = InterpretedSystem(System(eqs, [x1, x2], [t, e]))
        gap = 1.0e-7
        p0 = ComplexF64[0.0 + 0.95 * gap * im, gap]
        p1 = ComplexF64[1.0 + 0.95 * gap * im, gap]
        H = ParameterHomotopy(F, p0, p1)
        rt(s, s1, s2) = ComplexF64[
            2 + s^2 + s1 * sqrt((s - 0.4)^2 + gap^2),
            2 + s^2 + s2 * sqrt((s - 0.34)^2 + (1.0e-3)^2),
        ]
        starts = [rt(p0[1], s1, s2) for s1 in (1, -1) for s2 in (1, -1)]
        goals = [rt(p1[1], s1, s2) for s1 in (1, -1) for s2 in (1, -1)]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        for h0 in (0.031, 0.043, 0.05, 0.061, 0.077)
            r = eval_paths(H, starts, goals; opts = HC.HCCore.with_options(opts; initial_step = h0))
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, h0)
        end
        push!(
            rows, SuiteRow(
                "S07_adversarial", "opposing_fwd_bwd_folds", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail h0=$bad"
            )
        )
    end

    # 2. Mild algebraic branch point α = 3/2: (x - (2 + t^2))^2 - ((t - b)^2 + e^2)^3 = 0
    #    Here τ = 3d/(2 - 3/2) = 6d, so max(0.9ρ, τ/3) = 2d > d!!
    let
        @var x y t e
        b = 0.371; gap = 1.0e-4
        eqs = [(x - (2 + t^2))^2 - ((t - b)^2 + e^2)^3, y - (1 + t)]
        F = InterpretedSystem(System(eqs, [x, y], [t, e]))
        p0 = ComplexF64[0.0 + 0.95 * gap * im, gap]
        p1 = ComplexF64[1.0 + 0.95 * gap * im, gap]
        H = ParameterHomotopy(F, p0, p1)
        # Along Im(t) = +0.95*gap, Re(t) from 0 to 1: (t - b)^2 + gap^2 has Re > 0 throughout!
        rt(s, sg) = ComplexF64[2 + s^2 + sg * sqrt(((s - b)^2 + gap^2)^3), 1 + s]
        starts = [rt(p0[1], 1), rt(p0[1], -1)]
        goals = [rt(p1[1], 1), rt(p1[1], -1)]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        for h0 in (0.031, 0.045, 0.05, 0.063, 0.081)
            r = eval_paths(H, starts, goals; opts = HC.HCCore.with_options(opts; initial_step = h0))
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, h0)
        end
        push!(
            rows, SuiteRow(
                "S07_adversarial", "branch_alpha_3_2", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail h0=$bad"
            )
        )
    end

    # For the model C + (d-s)^α the first singularity is exactly d away.
    # This tests the step proposal separately from any Newton rejection.
    for α in (1.5, 1.74, 1.76, 1.8, 1.9)
        d = 0.025
        x1 = -α * d^(α - 1)
        x2 = α * (α - 1) / 2 * d^(α - 2)
        x3 = -α * (α - 1) * (α - 2) / 6 * d^(α - 3)
        X = reshape(ComplexF64[1, x1, x2, x3], 4, 1)
        τ = abs(x2 / x3)
        st = HC.TrackState(ComplexF64[1], opts.initial_step, opts.β_τ)
        h = first(HC.HCCore._step_plan(X, [1.0], st, τ, opts, opts.regular, false, HC.HCCore.F64))
        ok = 0 < h <= d
        push!(
            rows, SuiteRow(
                "S07_adversarial", "step_alpha_$α", 1, Int(ok), 0,
                Int(!ok), 1.0, 0, "distance=$d step=$h"
            )
        )
    end

    # 3. Complex-angled fold / cubic branch point (120° phase shift, below 166° exact_flip threshold!)
    #    (x - (2 + t^2))^3 - ((t - b)^2 + e^2) = 0 -> near t = b ± ie, det(J) = 3(x-c)^2 rotates by ~120°!
    let
        @var x y t e
        b = 0.371; gap = 1.0e-6
        F = InterpretedSystem(System([(x - (2 + t^2))^3 - ((t - b)^2 + e^2), y - (1 + t)], [x, y], [t, e]))
        p0 = ComplexF64[0.0 + 0.9 * gap * im, gap]
        p1 = ComplexF64[1.0 + 0.9 * gap * im, gap]
        H = ParameterHomotopy(F, p0, p1)
        # Re((s - b)^2 + gap^2) > 0 everywhere so principal cube root tracks smoothly!
        rt(s, k) = ComplexF64[2 + s^2 + cispi(2k / 3) * (((s - b)^2 + gap^2)^(1 / 3)), 1 + s]
        starts = [rt(p0[1], k) for k in 0:2]
        goals = [rt(p1[1], k) for k in 0:2]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        for h0 in (0.029, 0.041, 0.05, 0.063, 0.083)
            r = eval_paths(H, starts, goals; opts = HC.HCCore.with_options(opts; initial_step = h0))
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, h0)
        end
        push!(
            rows, SuiteRow(
                "S07_adversarial", "cubic_branch_120deg", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail h0=$bad"
            )
        )
    end

    # 4. Asymmetric twin folds closely spaced (b1 = 0.371, b2 = 0.371 + 5e-5)
    let
        @var x1 x2 t e
        s0 = 2 + t^2 - t^3 / 3
        F = InterpretedSystem(
            System(
                [
                    (x1 - s0)^2 - ((t - 0.371)^2 + e^2),
                    (x2 - s0)^2 - ((t - 0.37105)^2 + e^2),
                ], [x1, x2], [t, e]
            )
        )
        gap = 1.0e-7
        p0 = ComplexF64[0.0 + 0.95 * gap * im, gap]
        p1 = ComplexF64[1.0 + 0.95 * gap * im, gap]
        H = ParameterHomotopy(F, p0, p1)
        rt(s, s1, s2) = ComplexF64[
            2 + s^2 - s^3 / 3 + s1 * sqrt((s - 0.371)^2 + gap^2),
            2 + s^2 - s^3 / 3 + s2 * sqrt((s - 0.37105)^2 + gap^2),
        ]
        starts = [rt(p0[1], s1, s2) for s1 in (1, -1) for s2 in (1, -1)]
        goals = [rt(p1[1], s1, s2) for s1 in (1, -1) for s2 in (1, -1)]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        for h0 in (0.031, 0.045, 0.05, 0.061, 0.079)
            r = eval_paths(H, starts, goals; opts = HC.HCCore.with_options(opts; initial_step = h0))
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, h0)
        end
        push!(
            rows, SuiteRow(
                "S07_adversarial", "asymmetric_twin_folds", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail h0=$bad"
            )
        )
    end

    # 5. Overdetermined Grassmannian >116° rotation THROUGH a close fold + unbalanced row-scale drift
    let
        @var u1 u2 c1 c2 qa qb
        # Row 1,2 rotate >116° while u1^2 - qa undergoes close fold!
        # Also add opposite row scaling (1 + 2^12*c1) vs 1/(1 + 2^12*c1) -> cancels rs_exp_sum!
        F_rf = InterpretedSystem(
            System(
                [
                    c1 * (u1^2 - qa),
                    c2 * (u1^2 - qa),
                    (u2^2 - qb),
                    (u2^2 - qb) + (c1 + c2) * (u1^2 - qa),
                    (c1 - 2 * c2) * (u1^2 - qa) + 0.5 * (u2^2 - qb),
                ]; variables = [u1, u2], parameters = [c1, c2, qa, qb]
            )
        )
        δ = 1.0e-7
        p0 = ComplexF64[1.0, 0.0, 1.0 + δ * im, 2.0 + 0.1im]
        p1 = ComplexF64[-1.0, 2.0, -1.0 + δ * im, 3.0 - 0.2im]
        H_rf = ParameterHomotopy(F_rf, p0, p1)
        x1_0, x1_1 = sqrt(p0[3]), im * sqrt(-p1[3])
        x2_0, x2_1 = sqrt(p0[4]), sqrt(p1[4])
        starts = [ComplexF64[s1 * x1_0, s2 * x2_0] for s1 in (1, -1) for s2 in (1, -1)]
        goals = [ComplexF64[s1 * x1_1, s2 * x2_1] for s1 in (1, -1) for s2 in (1, -1)]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = Float64[]
        for h0 in (0.031, 0.045, 0.05, 0.065, 0.083)
            r1 = eval_paths(H_rf, starts, goals; opts = HC.HCCore.with_options(opts; initial_step = h0), mode = :scalar)
            r2 = eval_paths(
                H_rf, vcat(starts, starts), vcat(goals, goals);
                opts = HC.HCCore.with_options(opts; initial_step = h0), mode = :batch
            )
            ok = r1.ok && r2.ok
            passed += ok ? 1 : 0; jumps += r1.jumps + r2.jumps; fails += r1.fails + r2.fails
            push!(lus, r1.lus)
            ok || push!(bad, h0)
        end
        push!(
            rows, SuiteRow(
                "S07_adversarial", "overdet_rotation_plus_fold", 5, passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : "fail h0=$bad"
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S08: Logarithmic gap frontier δ ∈ [1e-3, 1e-18]
# ---------------------------------------------------------------------------
function run_S08(opts::TrackerOptions)
    rows = SuiteRow[]
    gaps = [1.0e-3, 1.0e-5, 1.0e-7, 1.0e-9, 1.0e-12, 1.0e-15, 1.0e-18]
    h0s = [0.037, 0.05, 0.067]

    # 1. Single fold gap frontier
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = String[]
        for g in gaps
            ok_g = true; jp_g = 0; fl_g = 0; lu_g = 0
            _, H, st, gl = make_fold_system(; n = 2, k_folds = 1, gap = g, b = 0.371, η = 0.95)
            for h0 in h0s
                r = eval_paths(
                    H, st, gl; opts = HC.HCCore.with_options(opts; initial_step = h0),
                    mode = :batch, allow_restart = true
                )
                ok_g &= r.ok; jp_g += r.jumps; fl_g += r.fails; lu_g += r.lus
            end
            passed += ok_g ? 1 : 0; jumps += jp_g; fails += fl_g; push!(lus, lu_g)
            ok_g || push!(bad, @sprintf("%.0e(j=%d,f=%d)", g, jp_g, fl_g))
        end
        push!(
            rows, SuiteRow(
                "S08_gap_frontier", "single_fold_1e-3..1e-18", length(gaps), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # 2. Double simultaneous fold gap frontier
    let passed = 0, jumps = 0, fails = 0, lus = Int[], bad = String[]
        for g in gaps
            ok_g = true; jp_g = 0; fl_g = 0; lu_g = 0
            _, H, st, gl = make_fold_system(; n = 4, k_folds = 2, gap = g, b = 0.371, η = 0.95, row_mix = true)
            for h0 in h0s
                r = eval_paths(
                    H, st, gl; opts = HC.HCCore.with_options(opts; initial_step = h0),
                    mode = :batch, allow_restart = true
                )
                ok_g &= r.ok; jp_g += r.jumps; fl_g += r.fails; lu_g += r.lus
            end
            passed += ok_g ? 1 : 0; jumps += jp_g; fails += fl_g; push!(lus, lu_g)
            ok_g || push!(bad, @sprintf("%.0e(j=%d,f=%d)", g, jp_g, fl_g))
        end
        push!(
            rows, SuiteRow(
                "S08_gap_frontier", "double_fold_1e-3..1e-18", length(gaps), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # 3. Overdetermined 6x2 fold gap frontier (δ = 1e-3 .. 1e-12)
    let od_gaps = [1.0e-3, 1.0e-5, 1.0e-7, 1.0e-9, 1.0e-12]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for g in od_gaps
            ok_g = true; jp_g = 0; fl_g = 0; lu_g = 0
            _, H, st, gl = make_overdet_fold(; δ = g)
            for h0 in h0s
                r = eval_paths(
                    H, vcat(st, st), vcat(gl, gl); opts = HC.HCCore.with_options(opts; initial_step = h0),
                    mode = :batch, allow_restart = true
                )
                ok_g &= r.ok; jp_g += r.jumps; fl_g += r.fails; lu_g += r.lus
            end
            passed += ok_g ? 1 : 0; jumps += jp_g; fails += fl_g; push!(lus, lu_g)
            ok_g || push!(bad, @sprintf("%.0e(j=%d,f=%d)", g, jp_g, fl_g))
        end
        push!(
            rows, SuiteRow(
                "S08_gap_frontier", "overdet_fold_1e-3..1e-12", length(od_gaps), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S09: Real-world parameter micro-perturbations (fano & steiner)
# ---------------------------------------------------------------------------
function run_S09(opts::TrackerOptions, fixtures)
    rows = SuiteRow[]
    rng = MersenneTwister(909)
    for (fname, fx) in (("micro_perturb_fano", fixtures.fano), ("micro_perturb_steiner", fixtures.steiner))
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        epsilons = [1.0e-10, 1.0e-7, 1.0e-5, 1.0e-3]
        for eps_p in epsilons
            dp = eps_p .* (randn(rng, ComplexF64, length(fx.H.p)) .* max.(abs.(fx.H.p), 1.0))
            dq = eps_p .* (randn(rng, ComplexF64, length(fx.H.q)) .* max.(abs.(fx.H.q), 1.0))
            p_new = fx.H.p .+ dp
            q_new = fx.H.q .+ dq
            # Track starts from original p -> p_new with strict options to estimate starts at p_new
            H_shift = ParameterHomotopy(fx.F, fx.H.p, p_new)
            T_sh = Tracker(H_shift; options = STRICT_REF_OPTS)
            set_scale!(T_sh, fx.starts)
            starts_new = Vector{ComplexF64}[]
            shift_ok = true
            for s in fx.starts
                rs = track(T_sh, s)
                if !is_success(rs)
                    shift_ok = false; break
                end
                push!(starts_new, rs.x)
            end
            if !shift_ok
                fails += 1
                push!(bad, "start shift failed at $eps_p")
                continue
            end

            H_new = ParameterHomotopy(fx.F, p_new, q_new; path = fx.H.path, bend = fx.H.bend[])
            # Consistency check only. Both directions can exchange the same roots.
            R_ref = solve(
                H_new, starts_new; options = STRICT_REF_OPTS, retrack = (),
                targets = :regular, endgame = nothing, detours = :none, verify = :all,
                certify = :none, tearing = :none, normalize = Inf, workers = 1, show_progress = false
            )
            if length(R_ref.records) != length(starts_new) ||
                    !all(r -> is_success(r) && r.reverse === :ok, R_ref.records)
                fails += 1
                push!(bad, "strict comparison unavailable at $eps_p")
                continue
            end
            goals_new = [copy(r.x) for r in R_ref.records]

            r = eval_paths(H_new, starts_new, goals_new; opts = opts, mode = :batch, scale = fx.scale)
            passed += r.ok ? 1 : 0; jumps += r.jumps; fails += r.fails; push!(lus, r.lus)
            r.ok || push!(bad, @sprintf("eps=%.0e(j=%d,f=%d)", eps_p, r.jumps, r.fails))
        end
        push!(
            rows, SuiteRow(
                "S09_micro_perturb", fname, length(epsilons), passed, jumps, fails,
                isempty(lus) ? 1.0 : maximum(lus) / max(1, minimum(lus)), sum(lus),
                isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S10: Zeno-trap & false-positive efficiency checks on benign smooth systems
# ---------------------------------------------------------------------------
function run_S10(opts::TrackerOptions)
    rows = SuiteRow[]
    opts_unguarded = HC.HCCore.with_options(
        opts; regular = HC.HCCore.RegularPathOptions(;
            shared_predictor = true, early_newton = true, expand_radius = true
        )
    )

    # 1. Smooth inflection point x(t) = (t - 0.5)^3 + 0.05*(t - 0.5)
    let
        @var x t
        F = InterpretedSystem(System([x - ((t - 0.5)^3 + 0.05 * (t - 0.5))], [x], [t]))
        H = ParameterHomotopy(F, ComplexF64[0.0], ComplexF64[1.0])
        st = [ComplexF64[-0.125 - 0.025]]
        gl = [ComplexF64[0.125 + 0.025]]
        r_g = eval_paths(H, st, gl; opts = opts)
        r_u = eval_paths(H, st, gl; opts = opts_unguarded)
        ratio = r_g.lus / max(1, r_u.lus)
        ok = r_g.ok && ratio <= 1.8
        push!(
            rows, SuiteRow(
                "S10_zeno_guard", "smooth_inflection", 1, ok ? 1 : 0, r_g.jumps, r_g.fails,
                ratio, r_g.lus, @sprintf("guarded=%d vs unguarded=%d LUs", r_g.lus, r_u.lus)
            )
        )
    end

    # 2. High-dim smooth O(n) determinant drift (n = 24): (1 + 2t) factor on every row
    let
        @var x[1:24] t
        F = InterpretedSystem(System([(1 + 2 * t) * (x[i]^2 - (2 + t)) for i in 1:24], x, [t]))
        H = ParameterHomotopy(F, ComplexF64[0.0], ComplexF64[1.0])
        st = [fill(ComplexF64(sqrt(2.0)), 24)]
        gl = [fill(ComplexF64(sqrt(3.0)), 24)]
        r_g = eval_paths(H, st, gl; opts = opts)
        r_u = eval_paths(H, st, gl; opts = opts_unguarded)
        ratio = r_g.lus / max(1, r_u.lus)
        ok = r_g.ok && ratio <= 1.5
        push!(
            rows, SuiteRow(
                "S10_zeno_guard", "smooth_drift_n24", 1, ok ? 1 : 0, r_g.jumps, r_g.fails,
                ratio, r_g.lus, @sprintf("guarded=%d vs unguarded=%d LUs", r_g.lus, r_u.lus)
            )
        )
    end

    # 3. Steady complex determinant rotation (A6): (1 + 6im*t)^3 * (x^2 - (2 + t))
    let
        @var x t
        F = InterpretedSystem(System([(1 + 6im * t)^3 * (x^2 - (2 + t))], [x], [t]))
        H = ParameterHomotopy(F, ComplexF64[0.0], ComplexF64[1.0])
        st = [ComplexF64[sqrt(2.0)]]
        gl = [ComplexF64[sqrt(3.0)]]
        r_g = eval_paths(H, st, gl; opts = opts)
        r_u = eval_paths(H, st, gl; opts = opts_unguarded)
        ratio = r_g.lus / max(1, r_u.lus)
        ok = r_g.ok && ratio <= 1.8
        push!(
            rows, SuiteRow(
                "S10_zeno_guard", "steady_phase_rotation_A6", 1, ok ? 1 : 0, r_g.jumps, r_g.fails,
                ratio, r_g.lus, @sprintf("guarded=%d vs unguarded=%d LUs", r_g.lus, r_u.lus)
            )
        )
    end

    # 4. Smooth turning point x(t) = (t - 0.5)^2 + c3*(t - 0.5)^3 (x1 -> 0 at t = 0.5, no singularity!)
    let
        @var x t
        passed = 0; jumps = 0; fails = 0; max_rat = 1.0; tot_l = 0; notes = String[]
        for c3 in (0.0, 0.01, 10.0)
            F = InterpretedSystem(System([x - ((t - 0.5)^2 + c3 * (t - 0.5)^3)], [x], [t]))
            H = ParameterHomotopy(F, ComplexF64[0.0], ComplexF64[1.0])
            st = [ComplexF64[0.25 - 0.125 * c3]]
            gl = [ComplexF64[0.25 + 0.125 * c3]]
            r_g = eval_paths(H, st, gl; opts = opts)
            r_u = eval_paths(H, st, gl; opts = opts_unguarded)
            ratio = r_g.lus / max(1, r_u.lus)
            max_rat = max(max_rat, ratio); tot_l += r_g.lus
            ok = r_g.ok && ratio <= 2.0
            passed += ok ? 1 : 0; jumps += r_g.jumps; fails += r_g.fails
            push!(notes, @sprintf("c3=%.2g:%d/%d", c3, r_g.lus, r_u.lus))
        end
        push!(
            rows, SuiteRow(
                "S10_zeno_guard", "smooth_turning_point", 3, passed, jumps, fails,
                max_rat, tot_l, join(notes, ", ")
            )
        )
    end
    return rows
end

# ---------------------------------------------------------------------------
# S11: Leave-One-Out (LOO) Component Ablation across all RegularPathOptions flags
# ---------------------------------------------------------------------------
function run_S11(fixtures)
    println("\n=== S11: Leave-One-Out Component Ablation ===")
    # Fast representative robustness + performance workload
    _, H_a1, s_a1, g_a1 = make_fold_system(; n = 2, k_folds = 1, gap = 1.0e-7, row_swap = true)
    _, H_a5, s_a5, g_a5 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, row_mix = true)
    _, H_a3, s_a3, g_a3 = make_fold_system(; n = 38, k_folds = 1, gap = 1.0e-7)
    _, H_od, s_od, g_od = make_overdet_fold(; δ = 1.0e-8)
    _, H_nt, s_nt, g_nt = make_narrow_turn_system(; n = 2, gap = 1.0e-14, b = 0.371)

    # Load optional performance inputs from the benchmark cache.
    cache_dir = get(ENV, "HC_BENCH_CACHE", joinpath(ROOT, "benchmarks", "cache"))
    perf_cases = Any[]
    for cname in ("katsura10", "cyclooctane", "tritangents", "steiner_conics_real")
        fp = joinpath(cache_dir, cname * ".jls")
        if !isfile(fp)
            @warn "No performance input for $cname" path = fp
            continue
        end
        d = deserialize(fp)
        sys = load_system(d.system)
        F = InterpretedSystem(build_system(sys, Variable, System))
        H = ParameterHomotopy(F, ComplexF64.(d.p₀), ComplexF64.(d.p₁))
        st = Vector{ComplexF64}[ComplexF64.(s) for s in d.start]
        push!(perf_cases, (cname, H, st))
    end

    # Singular attractor unit check
    @var su sv st_v
    F_sing = InterpretedSystem(System([sv + sv^2, su * sv + sv^2 + 0 * st_v], [su, sv], [st_v]))
    H_sing = ParameterHomotopy(F_sing, [0.0], [1.0])

    # Stationary quadratic hiding exchange (guarded_pade_test line 276)
    @var qx qz qy qt qe qa
    qu = 2 + qt^2 - qt^3 / 3
    qf = (qt + im * qe) * ((qx - qu)^2 - (qt^2 + qe^2))
    qg = (qz - 2)^2 - qa^2
    F_sq = InterpretedSystem(System([2 * qf + qg, qf - 3 * qg, qy^4 - 1], [qx, qz, qy], [qt, qe, qa]))
    qgap = 1.1509824544889134e-7; qsep = 0.0021370945935248837
    qs0 = complex(-0.0029019992500172284, -0.9717711525186257 * qgap)
    H_sq = ParameterHomotopy(F_sq, [qs0, qgap, qsep], [1 + qs0, qgap, qsep])
    qroot(s, j) = ComplexF64[2 + s^2 - s^3 / 3 + (-1)^j * sqrt(s^2 + qgap^2), 2 + qsep, im^((j - 1) ÷ 2)]
    s_sq = [qroot(qs0, j) for j in 1:8]; g_sq = [qroot(1 + qs0, j) for j in 1:8]

    configs = Tuple{String, TrackerOptions}[
        ("ALL_ON (_REGULAR_DEFAULT)", DEFAULT_REG_OPTS),
        ("ALL_OFF (β=0.8)", HC.HCCore.with_options(DEFAULT_REG_OPTS; regular = HC.HCCore._REGULAR_OFF)),
        ("STOCK_MAIN (β=0.4, OFF)", HC.HCCore.with_options(DEFAULT_REG_OPTS; β_τ = 0.4, regular = HC.HCCore._REGULAR_OFF)),
        ("STRICT_RULES (β=0.8)", HC.HCCore.with_options(DEFAULT_REG_OPTS; regular = HC.HCCore._STRICT_RULES)),
    ]
    for f in fieldnames(HC.HCCore.RegularPathOptions)
        push!(
            configs, (
                "LOO -$(f)", HC.HCCore.with_options(
                    DEFAULT_REG_OPTS;
                    regular = HC.HCCore._regular_default(; f => false)
                ),
            )
        )
    end

    @printf(
        "%-34s | %4s %4s %4s %4s %4s %4s %4s %4s | %9s %8s\n",
        "config", "A1", "A5", "A3", "OD", "NT", "SQ", "Fano", "Stnr", "perf_LUs", "perf_ms"
    )
    println("-"^102)
    for (cname, o) in configs
        # Test each hard case across 5 initial-step jitters!
        function jitter_check(H, st, gl; mode = :scalar, sc = nothing, rest = false)
            bad = 0
            for h0 in (0.031, 0.045, 0.05, 0.057, 0.077)
                r = eval_paths(
                    H, st, gl; opts = HC.HCCore.with_options(o; initial_step = h0),
                    mode = mode, scale = sc, allow_restart = rest
                )
                bad += r.jumps + r.fails
            end
            return bad
        end
        b_a1 = jitter_check(H_a1, s_a1, g_a1)
        b_a5 = jitter_check(H_a5, s_a5, g_a5)
        b_a3 = jitter_check(H_a3, repeat(s_a3, 4), repeat(g_a3, 4); mode = :batch)
        b_od = jitter_check(H_od, vcat(s_od, s_od), vcat(g_od, g_od); mode = :batch)
        b_nt = jitter_check(H_nt, s_nt, g_nt; rest = true)
        b_sq = jitter_check(H_sq, s_sq, g_sq; mode = :batch)
        b_fn = jitter_check(fixtures.fano.H, fixtures.fano.starts, fixtures.fano.goals; mode = :batch)
        b_st = jitter_check(
            fixtures.steiner.H, fixtures.steiner.starts, fixtures.steiner.goals;
            mode = :batch, sc = fixtures.steiner.scale
        )

        # Measure one worker after an untimed warmup.
        p_lus = 0; p_ms = 0.0; p_conf = 0
        for (_, Hp, stp) in perf_cases
            solve(
                Hp, stp; options = o, targets = :regular,
                endgame = nothing, certify = :none, workers = 1, show_progress = false
            )
            t0 = time_ns()
            Rp = solve(
                Hp, stp; options = o, targets = :regular, endgame = nothing,
                certify = :none, workers = 1, show_progress = false
            )
            p_ms += (time_ns() - t0) / 1.0e6
            p_lus += sum(r -> sum(a -> a.factorizations, r.attempts), Rp.records)
            p_conf += sum(length, Rp.conflicts; init = 0) + count(!is_success, Rp.records)
        end
        @printf(
            "%-34s | %4d %4d %4d %4d %4d %4d %4d %4d | %9d %8.1f%s\n",
            cname, b_a1, b_a5, b_a3, b_od, b_nt, b_sq, b_fn, b_st,
            p_lus, p_ms, p_conf > 0 ? " (conf=$p_conf)" : ""
        )
        flush(stdout)
    end
    return
end

# ---------------------------------------------------------------------------
# S12: Hyperparameter sensitivity (β_τ, newton_tol, scale_floor)
# ---------------------------------------------------------------------------
function run_S12(opts::TrackerOptions, fixtures)
    rows = SuiteRow[]
    _, H_a5, s_a5, g_a5 = make_fold_system(; n = 4, k_folds = 2, gap = 1.0e-7, row_mix = true)
    _, H_a3, s_a3, g_a3 = make_fold_system(; n = 38, k_folds = 1, gap = 1.0e-7)
    _, H_od, s_od, g_od = make_overdet_fold(; δ = 1.0e-8)

    # Check both sides of the β_τ = 0.8 boundary.
    let betas = [0.4, 0.6, 0.7, 0.75, 0.8, 0.85, 0.95]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for β in betas
            o = HC.HCCore.with_options(opts; β_τ = β)
            r1 = eval_paths(H_a5, s_a5, g_a5; opts = o)
            r2 = eval_paths(H_a3, repeat(s_a3, 4), repeat(g_a3, 4); opts = o, mode = :batch)
            r3 = eval_paths(H_od, vcat(s_od, s_od), vcat(g_od, g_od); opts = o, mode = :batch)
            r4 = eval_paths(fixtures.fano.H, fixtures.fano.starts, fixtures.fano.goals; opts = o, mode = :batch)
            r5 = eval_paths(
                fixtures.steiner.H, fixtures.steiner.starts, fixtures.steiner.goals;
                opts = o, mode = :batch, scale = fixtures.steiner.scale
            )
            j = r1.jumps + r2.jumps + r3.jumps + r4.jumps + r5.jumps
            f = r1.fails + r2.fails + r3.fails + r4.fails + r5.fails
            ok = (j == 0 && f == 0)
            passed += ok ? 1 : 0; jumps += j; fails += f
            push!(lus, r1.lus + r2.lus + r3.lus + r4.lus + r5.lus)
            ok || push!(bad, "β=$β(j=$j,f=$f)")
        end
        push!(
            rows, SuiteRow(
                "S12_sensitivity", "beta_tau_0.4..0.95", length(betas), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end

    # newton_tol sweep
    let tols = [1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9, 1.0e-10]
        passed = 0; jumps = 0; fails = 0; lus = Int[]; bad = String[]
        for nt in tols
            o = HC.HCCore.with_options(opts; newton_tol = nt)
            r1 = eval_paths(H_a5, s_a5, g_a5; opts = o)
            r2 = eval_paths(fixtures.fano.H, fixtures.fano.starts, fixtures.fano.goals; opts = o, mode = :batch)
            r3 = eval_paths(
                fixtures.steiner.H, fixtures.steiner.starts, fixtures.steiner.goals;
                opts = o, mode = :batch, scale = fixtures.steiner.scale
            )
            j = r1.jumps + r2.jumps + r3.jumps
            f = r1.fails + r2.fails + r3.fails
            ok = (j == 0 && f == 0)
            passed += ok ? 1 : 0; jumps += j; fails += f
            push!(lus, r1.lus + r2.lus + r3.lus)
            ok || push!(bad, "tol=$nt(j=$j,f=$f)")
        end
        push!(
            rows, SuiteRow(
                "S12_sensitivity", "newton_tol_1e-6..1e-10", length(tols), passed, jumps, fails,
                maximum(lus) / max(1, minimum(lus)), sum(lus), isempty(bad) ? "" : join(bad, ", ")
            )
        )
    end
    return rows
end

function main(args)
    only_set = nothing
    do_ablation = false
    out_tsv = nothing
    i = 1
    while i <= length(args)
        if args[i] == "--only"
            only_set = Set(split(args[i + 1], ',')); i += 2
        elseif args[i] == "--ablation"
            do_ablation = true; i += 1
        elseif args[i] == "--out"
            out_tsv = args[i + 1]; i += 2
        else
            error("Unknown arg: $(args[i])")
        end
    end
    valid = Set(@sprintf("S%02d", i) for i in 1:15)
    if only_set !== nothing
        unknown = setdiff(only_set, valid)
        isempty(unknown) || error("Unknown suites: $(join(sort!(collect(unknown)), ", "))")
    end
    want(s) = only_set === nothing || s in only_set

    fixtures = any(want, ("S01", "S06", "S09", "S11", "S12")) || do_ablation ? load_fixtures() : nothing
    all_rows = SuiteRow[]

    println("==================================================================================================================")
    println("  HOMOTOPY TRACKING ROBUSTNESS EVALUATION FRAMEWORK")
    println("==================================================================================================================")
    @printf(
        "%-18s %-28s %6s %6s %5s %5s %7s %9s  %s\n",
        "suite", "case", "trials", "pass", "jumps", "fails", "max/min", "total_LUs", "diagnostics"
    )
    println("-"^118)
    flush(stdout)

    clean(r) = r.passed == r.trials && r.jumps == 0 && r.failures == 0
    function emit(rs::Vector{SuiteRow})
        isempty(rs) && error("Empty suite")
        for r in rs
            push!(all_rows, r)
            flag = clean(r) ? "OK" : "ISSUE"
            @printf(
                "%-18s %-28s %6d %6d %5d %5d %6.2fx %9d  [%s] %s\n",
                r.suite, r.case, r.trials, r.passed, r.jumps, r.failures,
                r.max_work_ratio, r.total_lus, flag, r.notes
            )
            flush(stdout)
        end
        return
    end

    want("S01") && emit(run_S01(DEFAULT_REG_OPTS, fixtures))
    want("S02") && emit(run_S02(DEFAULT_REG_OPTS))
    want("S03") && emit(run_S03(DEFAULT_REG_OPTS))
    want("S04") && emit(run_S04(DEFAULT_REG_OPTS))
    want("S05") && emit(run_S05(DEFAULT_REG_OPTS))
    want("S06") && emit(run_S06(DEFAULT_REG_OPTS, fixtures))
    want("S07") && emit(run_S07(DEFAULT_REG_OPTS))
    want("S08") && emit(run_S08(DEFAULT_REG_OPTS))
    want("S09") && emit(run_S09(DEFAULT_REG_OPTS, fixtures))
    want("S10") && emit(run_S10(DEFAULT_REG_OPTS))
    want("S12") && emit(run_S12(DEFAULT_REG_OPTS, fixtures))
    want("S13") && emit(run_S13(DEFAULT_REG_OPTS))
    want("S14") && emit(run_S14(DEFAULT_REG_OPTS))
    want("S15") && emit(run_S15(DEFAULT_REG_OPTS))

    println("-"^118)
    # A trial in S14 is one path. Elsewhere a trial can cover many
    # paths or just one numerical check. Never combine these pass rates.
    sweep, checks = filter(r -> r.suite == "S14_sweep", all_rows),
        filter(r -> r.suite != "S14_sweep", all_rows)
    for (name, rows) in (("Diagnostics", checks), ("Analytic sweep", sweep))
        isempty(rows) && continue
        @printf(
            "%s: %d/%d passed | %d/%d cases clean | jumps=%d | fails=%d\n",
            name, sum(r -> r.passed, rows), sum(r -> r.trials, rows),
            count(clean, rows), length(rows), sum(r -> r.jumps, rows), sum(r -> r.failures, rows)
        )
    end
    flush(stdout)

    if out_tsv !== nothing
        mkpath(dirname(abspath(out_tsv)))
        open(out_tsv, "w") do io
            println(io, "suite\tcase\ttrials\tpassed\tjumps\tfails\tmax_work_ratio\ttotal_lus\tnotes")
            for r in all_rows
                println(
                    io, join(
                        (
                            r.suite, r.case, r.trials, r.passed, r.jumps, r.failures,
                            round(r.max_work_ratio; digits = 3), r.total_lus, r.notes,
                        ), '\t'
                    )
                )
            end
        end
        println("Wrote robustness report to $out_tsv")
    end

    if do_ablation || (only_set !== nothing && "S11" in only_set)
        run_S11(fixtures)
    end
    return all(clean, all_rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS) || exit(1)
end
