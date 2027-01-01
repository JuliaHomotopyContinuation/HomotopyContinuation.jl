using HomotopyContinuation: set_scale!
# The analytic sign is the reference, even if both endpoints are certified
# and a reverse pass returns to the start. See phase_folds.jl and golden.tsv.
function run_S13(opts)
    rows = SuiteRow[]
    for d in phase_fold_cases()
        H = ParameterHomotopy(InterpretedSystem(d.F), d.p₀, d.p₁; path = :linear)
        suite = "S13_phase"
        for (tag, o) in (("first", opts), ("strict", TrackerOptions()))
            r = eval_paths(H, d.start, d.target; opts = o)
            push!(
                rows, SuiteRow(
                    suite, d.name * "_" * tag, 1, Int(r.ok),
                    r.jumps, r.fails, 1.0, r.lus, "scalar"
                )
            )
        end
        if d.name == "phase_batch"
            for n in (7, 8)
                r = eval_paths(H, d.start[1:n], d.target[1:n]; opts, mode = :batch)
                push!(
                    rows, SuiteRow(
                        suite, "phase_batch_$n", 1, Int(r.ok),
                        r.jumps, r.fails, 1.0, r.lus, ""
                    )
                )
            end
        end
        # Exercise the actual default endgame and the conservative reverse
        # check used by the proposed reference builder in PR 788.
        strict = d.name == "phase_reverse"
        settings = if strict
            o = TrackerOptions(;
                β_τ = 0.25, max_steps = 20_000, max_dd_steps = 6_000,
                max_qd_steps = 1_000, max_cost_units = 200_000, regular = HC.HCCore._STRICT_RULES
            )
            (;
                targets = :regular, endgame = nothing, options = o,
                retrack = (HC.HCCore.with_options(o; β_τ = 0.1),), detours = :none, verify = :all, certify = :mild,
            )
        else
            (;)
        end
        Random.seed!(0x6831)
        result = solve(H, d.start; settings..., workers = 1, show_progress = false)
        records = result.records
        n = length(d.start)
        sort([r.start for r in records]) == collect(1:n) || error("Incomplete solve for $(d.name)")
        cert = isnothing(result.certification) ? 0 : ndistinct_certified(result.certification)
        rev = count(r -> r.reverse === :ok, records)
        jumps = count(r -> is_success(r) && !(rel_err(r.x, d.target[r.start]) <= 1.0e-8), records)
        fails = count(!is_success, records)
        ok = jumps == fails == 0 && (!strict || (rev == cert == n && isempty(result.conflicts)))
        lus = sum(a.factorizations for r in records for a in r.attempts; init = 0)
        push!(
            rows, SuiteRow(
                suite, d.name * "_solve", 1, Int(ok), jumps, fails, 1.0,
                lus, "certified=$cert reverse_ok=$rev paths=$n"
            )
        )
    end
    return rows
end

# Reproduce the complete 83,664-path review sweep. Each trial follows
# one sign. Keep a counterexample per row so the output stays bounded.
function run_S14(opts)
    @var x y t e a
    rows = SuiteRow[]
    rates = (4.0, 10.0, 25.0, 50.0, 100.0, 200.0)
    for (name, center) in (
            ("cubic", s -> 2 + s^2 - s^3 / 3),
            ("quadratic", s -> 2 + s^2), ("line", s -> 2 + 2 * s),
        )
        c = center(t)
        f = (x - c)^2 - (t^2 + e^2)
        for (tag, eq, speeds) in (
                ("factor", (t + im * e) * f, (1.0,)), ("pair", f, (1.0,)),
                ("phase", (1 + im * a * t)^2 * f, rates),
                ("smooth", (1 + (a * t)^2) * f, rates),
            )
            paired = tag == "pair"
            g = paired ? (y - c)^2 - (t^2 + e^2) : y - 1
            F = InterpretedSystem(System([eq, g], [x, y], [t, e, a]))
            trials = jumps = fails = lus = 0
            low, high = typemax(Int), 0
            first_bad = ""
            for rate in speeds, gap in (1.0e-6, 1.0e-7), b in 0.003:0.002:0.997
                H = ParameterHomotopy(F, [-b, gap, rate], [1 - b, gap, rate]; path = :linear)
                function root(s, sign)
                    u = center(s) + sign * hypot(s, gap)
                    return ComplexF64[u, paired ? u : 1.0]
                end
                starts = [root(-b, sign) for sign in (1, -1)]
                T = set_scale!(Tracker(H; options = opts), starts)
                for (i, sign) in enumerate((1, -1))
                    r = track(T, starts[i])
                    trials += 1
                    lus += r.factorizations
                    low = min(low, r.factorizations)
                    high = max(high, r.factorizations)
                    if !is_success(r)
                        fails += 1
                    elseif !(norm(r.x - root(1 - b, sign), Inf) <= 1.0e-6)
                        jumps += 1
                    else
                        continue
                    end
                    if isempty(first_bad)
                        first_bad = "rate=$rate gap=$gap b=$b sign=$sign status=$(r.status)"
                    end
                end
            end
            push!(
                rows, SuiteRow(
                    "S14_sweep", name * "_" * tag, trials, trials - jumps - fails,
                    jumps, fails, high / max(low, 1), lus, first_bad
                )
            )
        end
    end
    return rows
end

function run_S15(opts)
    rows = SuiteRow[]
    for (; name, system, start, goal, p₀, p₁) in direction_cases()
        proof = only(certify_paths(system, [start], p₀, p₁; workers = 1, max_steps = 4096, min_step = 1.0e-35))
        proof.certified && rel_err(proof.end_box.center, goal) <= 1.0e-10 ||
            error("Could not verify the positive branch for $name")
        H = ParameterHomotopy(InterpretedSystem(system), p₀, p₁; path = :linear)
        r = eval_paths(H, [start], [goal]; opts)
        rec = only(solve(H, [start]; workers = 1, show_progress = false).records)
        fails = r.fails + Int(!is_success(rec))
        wrong = is_success(rec) && rel_err(rec.x, goal) > 1.0e-8
        jumps = r.jumps + Int(wrong)
        lus = r.lus + sum(a.factorizations for a in rec.attempts; init = 0)
        note = "direct_jumps=$(r.jumps) solve_jumps=$(Int(wrong)) certified_steps=$(proof.steps)"
        push!(
            rows, SuiteRow(
                "S15_direction", name, 2, 2 - jumps - fails,
                jumps, fails, 1.0, lus, note
            )
        )
    end
    return rows
end
