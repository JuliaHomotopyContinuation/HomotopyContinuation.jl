# Monodromy benchmark harness for HomotopyContinuation.jl (WP-M1 .. WP-M4).
#
# Usage:
#   julia --threads=8 --project=. benchmarks/harness/monodromy_bench.jl [wp_m1|wp_m2|wp_m3|wp_m4|<system_name>...]
#   HC_WORKERS=1,8,16 julia --threads=16 --project=. benchmarks/harness/monodromy_bench.jl wp_m2
#   HC_SEED=1 HC_UNKNOWN=1 ...

using HomotopyContinuation, HomotopyContinuation.ModelKit, LinearAlgebra, Printf, Random, TOML

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "benchmarks", "harness", "load_system.jl"))

const STEINER_REAL = Float64[
    10124547 // 662488724, 8554609 // 755781377, 5860508 // 2798943247,
    -251402893 // 1016797750, -25443962 // 277938473, 1,
    520811 // 1788018449, 2183697 // 542440933, 9030222 // 652429049,
    -12680955 // 370629407, -24872323 // 105706890, 1,
    6537193 // 241535591, -7424602 // 363844915, 6264373 // 1630169777,
    13097677 // 39806827, -29825861 // 240478169, 1,
    13173269 // 2284890206, 4510030 // 483147459, 2224435 // 588965799,
    33318719 // 219393000, 92891037 // 755709662, 1,
    8275097 // 452566634, -19174153 // 408565940, 5184916 // 172253855,
    -23713234 // 87670601, 28246737 // 81404569, 1,
]

const WP_M1_SYSTEMS = [
    ("tier_a/wnt_shuttle_19v_crn.toml", 9),
    ("tier_a/nash_game_3x3x3.toml", 10),
    ("tier_c/decomposable_ex13_wreath_fiber_50.toml", 50),
    ("tier_a/triangulation_4view.toml", 142),
    ("tier_a/chicago_trifocal.toml", 312),
    ("hcjl/tritangents.toml", 720),
    ("tier_a/steiner_conics.toml", 3264),
]

const WP_M1_START_PAIR_STRESS = [
    "tier_a/alt_nine_point_four_bar.toml",
    "tier_a/phylo_cfn_5leaf_binary_ml.toml",
]

const WP_M2_SYSTEMS = [
    ("hcjl/cyclooctane.toml", 1408),
    ("hcjl/fano_quintic_lines.toml", 2875),
    ("tier_a/coupled_cluster_grassmannian_3_7.toml", 2883),
    ("tier_a/line_multiview_m5.toml", 3651),
    ("tier_a/phylo_cfn_5leaf_binary_ml.toml", 5344),
    ("tier_a/alt_nine_point_four_bar.toml", 8652),
    ("tier_b/genus5_quadritangents_32v.toml", 11904),
    ("tier_b/autocalib_ffuv0_17v.toml", 16188),
]

const WP_M3_EXTRA = [
    ("tier_b/radial_camera_4view_13pt.toml", 3584),
    ("tier_b/schubert_gr38_simple_13v.toml", 6006),
    ("tier_b/helton_vinnikov_quintic_det.toml", 33280),
]

function load_interpreted(relpath::String)
    sys = load_system(relpath)
    F = build_system(sys, Variable, System)
    return (sys.name, InterpretedSystem(F), size(F, 2), nparameters(F))
end

function run_one(
        relpath::String, expected_count::Int;
        workers::Int = Threads.nthreads(), seed::UInt64 = UInt64(1),
        pass_expected::Bool = true, symmetry = nothing,
        expected_orbits = nothing, graph::Symbol = :auto,
        max_loops_no_progress::Int = 5, max_active_nodes::Int = 6,
        label::String = ""
    )
    name, F, n, k = load_interpreted(relpath)
    tag = isempty(label) ? name : label
    exp_arg = pass_expected ? expected_count : nothing
    # Warm compilation on first call in process? Caller handles warmup once.
    R = monodromy_solve(
        F;
        expected = exp_arg,
        expected_orbits = expected_orbits,
        symmetry = symmetry,
        graph = graph,
        max_loops_no_progress = max_loops_no_progress,
        max_active_nodes = max_active_nodes,
        workers = workers,
        seed = seed,
    )
    st = R.statistics
    ns = nsolutions(R)
    no = norbits(R)
    C = certification(R)
    nc = C === nothing ? 0 : ndistinct_certified(C)
    ratio = expected_count > 0 ? st.tracked_paths / (symmetry === nothing ? expected_count : max(1, no)) : 0.0
    t_tot = get(st.seconds, :total, 0.0)
    t_tr = get(st.seconds, :track, 0.0)
    t_dd = get(st.seconds, :dedup, 0.0)
    t_sd = get(st.seconds, :seed, 0.0)
    fast_pct = st.tracked_paths > 0 ? 100.0 * st.duplicate_fast_hits / max(1, st.tracked_paths - st.tracking_failures) : 0.0
    @printf(
        "%-36s %2d×%-3d w=%2d | %6d/%-6d (orb=%5d) cert=%6d | paths=%7d (%4.1fx) fail=%4d rep=%3d fast=%4.1f%% cyc=%2d | %7.3fs (sd=%.2f tr=%.2f dd=%.2f) %-14s\n",
        tag, n, k, workers, ns, expected_count, no, nc,
        st.tracked_paths, ratio, st.tracking_failures, st.jump_collisions_repaired,
        fast_pct, st.completed_cycles, t_tot, t_sd, t_tr, t_dd, string(R.status)
    )
    flush(stdout)
    return R
end

function run_start_pair_stress(paths; seed::UInt64 = UInt64(1), trials::Int = 5)
    println("\n--- Unseeded start_pair Stress Checks ---")
    for relpath in paths
        name, F, n, k = load_interpreted(relpath)
        rng = Random.Xoshiro(seed)
        ok_cnt = 0
        worst_res = 0.0
        t0 = time()
        for _ in 1:trials
            sp = start_pair(F; rng)
            if sp !== nothing
                x0, p0 = sp
                u = zeros(ComplexF64, n)
                ModelKit.evaluate!(u, F, x0, p0)
                r = norm(u, Inf)
                worst_res = max(worst_res, r)
                ok_cnt += 1
            end
        end
        dt = time() - t0
        @printf(
            "%-36s %2d×%-3d | %d/%d succeeded in %.3fs (worst ||F(x0;p0)||_inf = %.2e)\n",
            name, n, k, ok_cnt, trials, dt, worst_res
        )
        flush(stdout)
    end
    return
end

function run_steiner_real_check(R_steiner; workers::Int = Threads.nthreads())
    println("\n--- Downstream solve(R_steiner, STEINER_REAL) ---")
    t = @elapsed Rs = solve(R_steiner, STEINER_REAL; workers)
    C = Rs.certification
    nd = C === nothing ? 0 : ndistinct_certified(C)
    nr = C === nothing ? 0 : ndistinct_real_certified(C)
    @printf(
        "steiner_conics -> STEINER_REAL: sols=%d, certified=%d, real_certified=%d, complete=%s, time=%.3fs\n",
        length(solutions(Rs)), nd, nr, string(is_complete(Rs)), t
    )
    flush(stdout)
    return Rs
end

function warmup_monodromy(workers::Int)
    @var _wx _wy _wa _wb
    Fw = InterpretedSystem(System([_wx^3 - _wa, _wy^3 - _wb]; variables = [_wx, _wy], parameters = [_wa, _wb]))
    monodromy_solve(Fw; expected = 9, workers, seed = 1)
    return nothing
end

function radial_camera_z24_symmetry()
    # Z_2^4 deck group (order 16: 3,584 -> 224 orbits) on radial_camera_4view_13pt
    g1(x) = (y = copy(x); y[7:14] .*= -1; y)
    g2(x) = (y = copy(x); y[15:22] .*= -1; y)
    g3(x) = (
        y = copy(x); for i in (3, 6, 9, 12, 17, 20)
            y[i] = -y[i]
        end; y
    )
    g4(x) = (
        y = copy(x); for i in (1, 2, 4, 5, 7, 8, 10, 11, 15, 16, 18, 19)
            y[i] = -y[i]
        end; y
    )
    return SymmetryGroup(g1, g2, g3, g4)
end

function alt_fourbar_z2_symmetry()
    # Z_2 left/right dyad relabeling (8,652 -> 4,326 orbits)
    return block_symmetric_group([[1, 2, 5, 6], [3, 4, 7, 8]])
end

function alt_fourbar_roberts_symmetry()
    # Full 6-element Roberts cognates + relabeling symmetry (8,652 -> 1,442 orbits),
    # exercising parameter-dependent deck transformations g(x, p)!
    g_swap = block_symmetric_group([[1, 2, 5, 6], [3, 4, 7, 8]])
    function g_roberts(sol::AbstractVector, p::AbstractVector)
        x, a, y, b, xh, ah, yh, bh = sol[1], sol[2], sol[3], sol[4], sol[5], sol[6], sol[7], sol[8]
        out = Vector{ComplexF64}(undef, 24)
        out[1] = a - x
        out[2] = a
        out[3] = y * (a - x) / (y - x)
        out[4] = (a * y - b * x) / (y - x)
        out[5] = ah - xh
        out[6] = ah
        out[7] = yh * (ah - xh) / (yh - xh)
        out[8] = (ah * yh - bh * xh) / (yh - xh)
        @inbounds for j in 1:8
            out[8 + j] = (p[j] + sol[8 + j] * x) / (x - a)
            out[16 + j] = (p[8 + j] + sol[16 + j] * xh) / (xh - ah)
        end
        return out
    end
    return SymmetryGroup(g_swap, g_roberts)
end

function helton_vinnikov_z24_symmetry()
    # Z_2^4 diagonal sign conjugation S C S (S = diag(1, ±1, ±1, ±1, ±1)) on 5x5 symmetric matrix C:
    # vars = [c12, c13, c14, c15, c23, c24, c25, c34, c35, c45]
    pairs = ((1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5))
    gens = [
        let k = kk
            x -> ComplexF64[((a == k) ⊻ (b == k)) ? -x[idx] : x[idx] for (idx, (a, b)) in enumerate(pairs)]
        end
            for kk in 2:5
    ]
    return SymmetryGroup(gens...)
end

function main()
    args = isempty(ARGS) ? ["wp_m1"] : ARGS
    seed = parse(UInt64, get(ENV, "HC_SEED", "1"))
    pass_expected = get(ENV, "HC_UNKNOWN", "0") != "1"
    workers_env = get(ENV, "HC_WORKERS", string(Threads.nthreads()))
    worker_list = [parse(Int, strip(s)) for s in split(workers_env, ",") if !isempty(strip(s))]
    graph = Symbol(get(ENV, "HC_GRAPH", "auto"))

    println(
        "HomotopyContinuation Monodromy Benchmark | Threads=", Threads.nthreads(),
        " | workers=", worker_list, " | seed=", seed, " | graph=:", graph,
        " | expected=", pass_expected
    )
    warmup_monodromy(maximum(worker_list))

    for arg in args
        if arg == "wp_m1"
            println("\n=== WP-M1 Benchmark Suite (9 Gate Systems) ===")
            for w in worker_list
                R_steiner = nothing
                for (path, exp_n) in WP_M1_SYSTEMS
                    R = run_one(path, exp_n; workers = w, seed, pass_expected, graph)
                    if endswith(path, "steiner_conics.toml")
                        R_steiner = R
                    end
                end
                if R_steiner !== nothing && nsolutions(R_steiner) == 3264
                    run_steiner_real_check(R_steiner; workers = w)
                end
            end
            run_start_pair_stress(WP_M1_START_PAIR_STRESS; seed)
        elseif arg == "wp_m2"
            println("\n=== WP-M2 Benchmark Suite (Thread Scaling + Large Systems) ===")
            for w in worker_list
                println("\n-- workers = $w --")
                for (path, exp_n) in WP_M2_SYSTEMS
                    run_one(path, exp_n; workers = w, seed, pass_expected, graph)
                end
            end
        elseif arg == "wp_m3"
            println("\n=== WP-M3 Benchmark Suite (Symmetry, Permutations, CMR & 33k Memory Cap) ===")
            w = worker_list[1]
            # 1. tritangents with S_3 (720 -> 120 orbits)
            sym_tri = block_symmetric_group([[4, 5, 6], [7, 8, 9], [10, 11, 12]])
            run_one(
                "hcjl/tritangents.toml", 720; workers = w, seed, symmetry = sym_tri,
                expected_orbits = 120, pass_expected = false, label = "tritangents [S_3: 120 orb]"
            )
            # 2. radial_camera_4view_13pt with Z_2^4 (3,584 -> 224 orbits)
            run_one(
                "tier_b/radial_camera_4view_13pt.toml", 3584; workers = w, seed,
                symmetry = radial_camera_z24_symmetry(), expected_orbits = 224,
                pass_expected = false, label = "radial_camera_4view [Z2^4: 224]"
            )
            # 3. alt_nine_point_four_bar with Z_2 (4,326 orbits) and Roberts cognates (1,442 orbits)
            run_one(
                "tier_a/alt_nine_point_four_bar.toml", 8652; workers = w, seed,
                symmetry = alt_fourbar_z2_symmetry(), expected_orbits = 4326,
                pass_expected = false, label = "alt_four_bar [Z_2: 4326 orb]"
            )
            run_one(
                "tier_a/alt_nine_point_four_bar.toml", 8652; workers = w, seed,
                symmetry = alt_fourbar_roberts_symmetry(), expected_orbits = 1442,
                pass_expected = false, label = "alt_four_bar [Roberts: 1442 orb]"
            )
            # 4. schubert_gr38_simple_13v (6,006 sols unknown-count CMR accuracy)
            R_sch = run_one(
                "tier_b/schubert_gr38_simple_13v.toml", 6006; workers = w, seed,
                pass_expected = false, label = "schubert_gr38 [unknown + CMR]"
            )
            @printf(
                "   -> schubert_gr38 CMR estimated_solutions = %.1f (true = 6006, rel_err = %.2f%%)\n",
                R_sch.statistics.estimated_solutions,
                100.0 * abs(R_sch.statistics.estimated_solutions - 6006) / 6006
            )
            # 5. helton_vinnikov_quintic_det (33,280 sols: :petal default + :K4 max_active_nodes=4)
            run_one(
                "tier_b/helton_vinnikov_quintic_det.toml", 33280; workers = w, seed,
                pass_expected = true, graph = :auto, label = "helton_vinnikov [33280, :petal]"
            )
            run_one(
                "tier_b/helton_vinnikov_quintic_det.toml", 33280; workers = w, seed,
                pass_expected = true, graph = :K4, max_active_nodes = 4,
                label = "helton_vinnikov [33280, K4 cap=4]"
            )
            run_one(
                "tier_b/helton_vinnikov_quintic_det.toml", 33280; workers = w, seed,
                symmetry = helton_vinnikov_z24_symmetry(), expected_orbits = 2080,
                pass_expected = false, label = "helton_vinnikov [Z2^4: 2080 orb]"
            )
        elseif arg == "wp_m4"
            println("\n=== WP-M4 Benchmark Suite (verify_completeness & LinearSubspace witness partitions) ===")
            w = worker_list[1]
            println("\n-- Part 1: Unknown-count monodromy_solve + verify_completeness(R) --")
            for (path, exp_n) in [
                    ("tier_a/wnt_shuttle_19v_crn.toml", 9),
                    ("tier_a/nash_game_3x3x3.toml", 10),
                    ("tier_a/triangulation_4view.toml", 142),
                    ("tier_a/chicago_trifocal.toml", 312),
                ]
                R = run_one(
                    path, exp_n; workers = w, seed, pass_expected = false,
                    label = replace(basename(path), ".toml" => "") * " [unknown]"
                )
                tv = @elapsed ok = verify_completeness(R; trace_tol = 1.0e-12, workers = w)
                @printf("   -> verify_completeness = %s (in %.3fs)\n", string(ok), tv)
                flush(stdout)
            end

            println("\n-- Part 2: Breiding 2608.01966 Eq. 1.2 (supplied surface and curve witnesses, 100 seeded runs) --")
            @var bx by bz
            # Exact 11-component system from Breiding 2608.01966 Eq. 1.2 (breiding2026_mixed_dim.toml):
            #   dim 2: 1 quadric surface x*y - x^2 - z + 1 = 0 (degree 2)
            #   dim 1: 2 quartic curves {x^4 + x^2 - y - 1 = 0, z = 3} and {z = 5} (degrees 4, 4)
            #   dim 0: 8 isolated points {3, 5}^3 (8 x degree 1)
            F_nid = InterpretedSystem(
                System(
                    [
                        (bx * by - bx^2 - bz + 1) * (bx^4 + bx^2 - by - 1) * (bx - 3) * (bx - 5),
                        (bx * by - bx^2 - bz + 1) * (bx^4 + bx^2 - by - 1) * (by - 3) * (by - 5),
                        (bx * by - bx^2 - bz + 1) * (bz - 3) * (bz - 5),
                    ]; variables = [bx, by, bz]
                )
            )
            function _breiding_run_seed(s::Int; check_slice::Bool = s <= 10)
                rng_s = Random.Xoshiro(UInt64(s) + 0x1000)
                # Construct witnesses on the line L2 (codimension 2) and plane L1 (codimension 1)
                # Dim 2 witness set (codim 2): solve {x*y - x^2 - z + 1 = 0, A2*p = b2}
                L2 = rand_subspace(3; codim = 2, rng = rng_s)
                # Parameterize L2 intrinsically: u0 + Y2*λ, plug into quadric -> quadratic in λ
                Y2, u2 = intrinsic(L2)
                yx, yy, yz = Y2[1, 1], Y2[2, 1], Y2[3, 1]
                ux, uy, uz = u2[1], u2[2], u2[3]
                qa = yx * yy - yx^2
                qb = ux * yy + uy * yx - 2 * ux * yx - yz
                qc = ux * uy - ux^2 - uz + 1.0
                disc = sqrt(qb^2 - 4 * qa * qc)
                λ1 = (-qb + disc) / (2 * qa)
                λ2 = (-qb - disc) / (2 * qa)
                W2 = Vector{ComplexF64}[u2 .+ Y2[:, 1] .* λ1, u2 .+ Y2[:, 1] .* λ2]
                d2 = monodromy_decompose!(F_nid, W2, L2; trace_tol = 1.0e-6, workers = 1, seed = s)

                # Dim 1 witness set (codim 1): solve {x^4 + x^2 - y - 1 = 0, z ∈ {3,5}, a1'x = b1}
                L1 = rand_subspace(3; codim = 1, rng = rng_s)
                A1, b1 = extrinsic(L1)
                a1x, a1y, a1z = A1[1, 1], A1[1, 2], A1[1, 3]
                W1 = Vector{ComplexF64}[]
                for zv in (3.0 + 0im, 5.0 + 0im)
                    # Substitute y = x^4 + x^2 - 1 into a1x*x + a1y*(x^4 + x^2 - 1) + a1z*zv = b1
                    # Companion matrix of a1y*x^4 + a1y*x^2 + a1x*x + (a1z*zv - a1y - b1) = 0
                    c0 = (a1z * zv - a1y - b1[1]) / a1y
                    c1 = a1x / a1y
                    c2 = 1.0 + 0im
                    Cmat = ComplexF64[
                        0 0 0 -c0;
                        1 0 0 -c1;
                        0 1 0 -c2;
                        0 0 1 0
                    ]
                    for xv in eigvals(Cmat)
                        yv = xv^4 + xv^2 - 1.0
                        push!(W1, ComplexF64[xv, yv, zv])
                    end
                end
                # Randomly permute W1 so component grouping is non-trivial
                Random.shuffle!(rng_s, W1)
                d1 = monodromy_decompose!(F_nid, W1, L1; trace_tol = 1.0e-6, workers = 1, seed = s + 1000)

                ok2 = length(d2.components) == 1 && sort(length.(d2.components)) == [2] && all(d2.verified)
                ok1 = length(d1.components) == 2 && sort(length.(d1.components)) == [4, 4] && all(d1.verified)
                # Also verify single-seed LinearSubspace monodromy_solve with in-loop trace_test = :auto
                ok_sl = true
                if check_slice
                    R_sl2 = monodromy_solve(F_nid, W2[1], L2; workers = 1, seed = s)
                    R_sl1 = monodromy_solve(F_nid, W1[1], L1; workers = 1, seed = s)
                    ok_sl = is_complete(R_sl2) && nsolutions(R_sl2) == 2 &&
                        is_complete(R_sl1) && nsolutions(R_sl1) == 4
                end
                return ok2 && ok1 && ok_sl
            end
            # Warm up monodromy_decompose!, certified merge verification, and slice monodromy_solve.
            _breiding_run_seed(0; check_slice = true)
            t_nid0 = time()
            n_pass = 0
            for s in 1:100
                _breiding_run_seed(s) && (n_pass += 1)
            end
            dt_nid = time() - t_nid0
            @printf(
                "Breiding 2608.01966 Eq. 1.2 (supplied witnesses, dim2 [2] + dim1 [4,4]): %d/100 seeded runs passed in %.2fs\n",
                n_pass, dt_nid
            )
            flush(stdout)
        else
            # Lookup individual system by basename or relative path
            all_sys = vcat(WP_M1_SYSTEMS, WP_M2_SYSTEMS, WP_M3_EXTRA)
            matched = false
            for (path, exp_n) in all_sys
                if path == arg || replace(basename(path), ".toml" => "") == arg
                    for w in worker_list
                        run_one(path, exp_n; workers = w, seed, pass_expected, graph)
                    end
                    matched = true
                    break
                end
            end
            if !matched
                println("Unknown benchmark target: $arg")
            end
        end
    end
    return
end

main()
