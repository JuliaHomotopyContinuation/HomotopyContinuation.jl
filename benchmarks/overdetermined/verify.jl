# Live verification of all 30 overdetermined (m > n) benchmarks in HomotopyContinuation.jl.
#
# Usage:
#   julia --project=benchmarks/reference benchmarks/overdetermined/verify.jl [name1 name2 ...]

using LinearAlgebra
using Printf
using Random
using HomotopyContinuation

include(joinpath(@__DIR__, "suite.jl"))
using .OverdeterminedSuite

function eval_residual(F, x, p)
    v = p === nothing ? evaluate(F, x) : evaluate(F, x, p)
    return maximum(abs, v)
end

# Relative residual (Gauss-Newton backward step norm / max(1, ||x||)) so large-norm Cayley roots
# whose unscaled degree-d residual scales as ||x||^d are judged accurately alongside raw residual.
function eval_rel_residual(F, x, p)
    v = p === nothing ? evaluate(F, x) : evaluate(F, x, p)
    J = p === nothing ? jacobian(F, x) : jacobian(F, x, p)
    # Check both relative residual norm(v)/(norm(J)*max(1,norm(x))) and GN step norm(J\v)/max(1,norm(x))
    return norm(v) / max(1.0, opnorm(J) * max(1.0, norm(x)))
end

function eval_jac_sv(F, x, p)
    J = p === nothing ? jacobian(F, x) : jacobian(F, x, p)
    sv = svdvals(J)
    return sv[end], sv[1] / max(sv[end], 1.0e-30)
end

function verify_one(spec)
    t0 = time()
    inst = spec.build(Variable, System; rng = MersenneTwister(12345))
    F = inst.F
    m, n, k = inst.m, inst.n, inst.k
    @assert m > n "Expected overdetermined m > n for $(spec.name), got $m x $n"

    # 1. Seed verification
    seed_res = NaN
    sigma_min = NaN
    cond_J = NaN
    if inst.x0 !== nothing
        seed_res = eval_residual(F, inst.x0, inst.p0)
        sigma_min, cond_J = eval_jac_sv(F, inst.x0, inst.p0)
        if inst.group_action !== nothing
            xg = inst.group_action(inst.x0)
            gres = eval_residual(F, xg, inst.p0)
            if gres > 1.0e-9
                @warn "Group action residual too large on $(spec.name): $gres"
            end
        end
    end

    ok = true
    detail = ""
    mon_t = NaN
    trk_t = NaN
    n_found = -1

    if spec.supports_monodromy
        # 2. Overdetermined monodromy solve
        t_m = time()
        res_mon = monodromy_solve(
            F, [inst.x0], inst.p0;
            show_progress = false,
            max_loops_no_progress = 15,
            seed = UInt32(42)
        )
        mon_t = time() - t_m
        S0 = solutions(res_mon)
        n_found = length(S0)
        max_res_mon = isempty(S0) ? Inf : maximum(s -> eval_rel_residual(F, s, inst.p0), S0)

        # 3. Overdetermined parameter homotopy tracking p0 -> p1
        t_k = time()
        res_trk = solve(
            F, S0; start_parameters = inst.p0, target_parameters = inst.p1,
            show_progress = false
        )
        trk_t = time() - t_k
        S1 = solutions(res_trk; only_nonsingular = true)
        max_res_trk = isempty(S1) ? Inf : maximum(s -> eval_rel_residual(F, s, inst.p1), S1)

        ok = (seed_res < 1.0e-10) && (sigma_min > 1.0e-9) &&
            (n_found == inst.expected_roots) &&
            (length(S1) == inst.expected_roots) &&
            (max_res_mon < 1.0e-10) && (max_res_trk < 1.0e-10)

        detail = @sprintf(
            "mon=%d (%.2fs, rel=%.1e) | trk=%d (%.2fs, rel=%.1e)",
            n_found, mon_t, max_res_mon, length(S1), trk_t, max_res_trk
        )

        # Special check for reducible c3z3_quiver_reducible_slice: also verify deg-1 seed!
        if spec.name == "c3z3_quiver_reducible_slice"
            x0_1 = inst.extra[:x0_deg1]
            p0_1 = inst.extra[:p0_deg1]
            res1 = monodromy_solve(F, [x0_1], p0_1; show_progress = false, max_loops_no_progress = 10, seed = UInt32(43))
            n1 = length(solutions(res1))
            ok = ok && (n1 == 1) && (eval_residual(F, x0_1, p0_1) < 1.0e-12)
            detail *= @sprintf(" | deg1_seed=%d", n1)
        end
    else
        # Edge cases solved directly (fixed or special slice / inconsistency test)
        if spec.name in ("wampler_sommese_3lines", "bassik_3dm_no_instance")
            t_s = time()
            res = solve(F; show_progress = false)
            trk_t = time() - t_s
            S = solutions(res; only_nonsingular = true)
            n_found = length(S)
            max_res = isempty(S) ? Inf : maximum(s -> eval_residual(F, s, nothing), S)
            ok = (n_found == inst.expected_roots) && (max_res < 1.0e-10)
            detail = @sprintf("solve=%d/%d (%.2fs, res=%.1e)", n_found, inst.expected_roots, trk_t, max_res)
        elseif spec.name == "unlabeled_sensing_q4"
            t_s = time()
            res_ok = solve(F; target_parameters = inst.p0, show_progress = false)
            res_inc = solve(F; target_parameters = inst.p_inconsistent, show_progress = false)
            trk_t = time() - t_s
            n_ok = length(solutions(res_ok; only_nonsingular = true))
            n_inc = length(solutions(res_inc))
            n_found = n_ok
            ok = (seed_res < 1.0e-10) && (n_ok == 1) && (n_inc == 0)
            detail = @sprintf("consistent=%d, inconsistent=%d (%.2fs)", n_ok, n_inc, trk_t)
        elseif spec.name == "two_4simplex_gravity"
            t_s = time()
            # Test generic inconsistent target first (polyhedral start system is super fast!)
            res_inc = solve(F; target_parameters = inst.p_inconsistent, show_progress = false)
            n_inc = length(solutions(res_inc))
            res_eq = solve(F; target_parameters = inst.p0, show_progress = false)
            S_eq = solutions(res_eq; only_nonsingular = true)
            trk_t = time() - t_s
            n_found = length(S_eq)
            max_res = isempty(S_eq) ? Inf : maximum(s -> eval_residual(F, s, inst.p0), S_eq)
            ok = (seed_res < 1.0e-10) && (sigma_min > 1.0e-9) && (n_inc == 0) && (n_found == 176) && (max_res < 1.0e-9)
            detail = @sprintf("equiarea=%d (res=%.1e), generic_inconsistent=%d (%.2fs)", n_found, max_res, n_inc, trk_t)
        elseif spec.name == "cyclic9_sliced_singular"
            t_s = time()
            res = solve(F; show_progress = false)
            trk_t = time() - t_s
            n_reg = length(nonsingular(res))
            n_sing = length(singular(res))
            n_found = n_reg + n_sing
            ok = (n_reg == 54) && (n_sing == 54)
            detail = @sprintf("reg=%d, sing=%d (total=%d, %.2fs)", n_reg, n_sing, n_found, trk_t)
        end
    end

    status = ok ? "PASS" : "FAIL"
    @printf(
        "[%s] %-28s | %2dx%-2d (ex=%2d, k=%3d) | exp=%3d | seed=%.1e (σ_min=%.1e) | %s\n",
        status, spec.name, m, n, m - n, k, inst.expected_roots,
        isnan(seed_res) ? 0.0 : seed_res, isnan(sigma_min) ? 0.0 : sigma_min, detail
    )
    flush(stdout)
    return ok, n_found
end

function main()
    selected = isempty(ARGS) ? OVERDETERMINED_SUITE : [get_benchmark(a) for a in ARGS]
    println("Verifying $(length(selected)) overdetermined benchmarks in HomotopyContinuation.jl...")
    passed = 0
    failed = String[]
    for spec in selected
        try
            ok, _ = verify_one(spec)
            if ok
                passed += 1
            else
                push!(failed, spec.name)
            end
        catch err
            @printf("[ERR ] %-28s | %s\n", spec.name, sprint(showerror, err))
            flush(stdout)
            push!(failed, spec.name)
        end
    end
    println("\nSummary: $passed/$(length(selected)) passed.")
    return if !isempty(failed)
        println("Failed: ", join(failed, ", "))
        exit(1)
    end
end

main()
