# Self-contained multi-subsystem benchmark definitions shared by both
# `benchmark/benchmarks.jl` (BenchmarkTools) and `benchmark/abba_gate.jl` (CI ABBA gate).
#
# Covers the v3.md baseline across subsystems:
# - ModelKit & LA hot kernels (zero-allocation microbenchmarks)
# - Tracking & singular endgame
# - Parameter homotopies across the 6 large-scale shapes and 6 diverse original-40 shapes
#   (trimmed to deterministic path subsets with frozen start sets shared by base & head)
# - Stress-suite bundles (divergent, singular/multiplicity, badly scaled, overdetermined)
# - Ab-initio solving (total degree, polyhedral, reusable solver retarget)
# - Endpoint certification, certified path tracking (4-tier precision ladder), certified monodromy
# - Real-world monodromy (WP_M1 systems from v3.md)
# - Numerical algebraic geometry (witness_set, nid)
# - Multi-threaded scaling (parameter sweep, polyhedral, 512-path cyclic11, parallel & streaming certify)

using HomotopyContinuation
using LinearAlgebra: I, ldiv!
using Random: MersenneTwister, randn
using Serialization: deserialize

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))

include(joinpath(REPO_ROOT, "benchmarks", "harness", "load_system.jl"))
include(joinpath(REPO_ROOT, "benchmarks", "large_scale", "suite.jl"))
using .LargeScaleSuite: get_benchmark
include(joinpath(REPO_ROOT, "benchmarks", "robustness", "examples.jl"))

@enum BenchmarkKind::UInt8 MICRO MACRO

struct BenchmarkCase{F}
    name::String
    group::String
    kind::BenchmarkKind
    threaded::Bool
    inner::Int
    warmup::Int
    reps::Int
    time_threshold::Float64
    time_floor_ns::Float64
    mem_threshold::Float64
    mem_floor_bytes::Int
    fn::F
end

function micro_case(
        group::String,
        name::String,
        fn::F;
        inner::Int = 10_000,
        warmup::Int = 3,
        reps::Int = 9,
        time_threshold::Float64 = 0.1,
        time_floor_ns::Float64 = 10.0,
        mem_threshold::Float64 = 0.05,
        mem_floor_bytes::Int = 0,
    ) where {F}
    return BenchmarkCase{F}(
        name, group, MICRO, false, inner, warmup, reps,
        time_threshold, time_floor_ns, mem_threshold, mem_floor_bytes, fn,
    )
end

function macro_case(
        group::String,
        name::String,
        fn::F;
        threaded::Bool = false,
        warmup::Int = 1,
        reps::Int = 5,
        time_threshold::Float64 = threaded ? 0.12 : 0.08,
        time_floor_ns::Float64 = threaded ? 1.0e6 : 5.0e5,
        mem_threshold::Float64 = threaded ? 0.1 : 0.05,
        mem_floor_bytes::Int = threaded ? 4096 : 1024,
    ) where {F}
    return BenchmarkCase{F}(
        name, group, MACRO, threaded, 1, warmup, reps,
        time_threshold, time_floor_ns, mem_threshold, mem_floor_bytes, fn,
    )
end

# ── Shared catalog constants (used by both prepare_frozen_inputs.jl and suite.jl) ──

const LARGE_SHAPE_CASES = (
    ("matmul_secant_sigma5", 64),
    ("secant_sigma6_3_4_6", 64),
    ("tensor_singular_tuples_6_8_13", 64),
    ("so7_orthogonal_group", 64),
    ("cc_lih_ccs_4_8", 64),
    ("cyclic11", 64),
)

const THREADED_LARGE_CASE = ("cyclic11", "cyclic11_512", 512)

const ORIGINAL_SHAPE_CASES = (
    ("alt_nine_point_four_bar", "tier_a/alt_nine_point_four_bar.toml", 64, false),
    ("fano_quintic_lines", "hcjl/fano_quintic_lines.toml", 64, false),
    ("steiner_conics", "tier_a/steiner_conics.toml", 64, false),
    ("tritangents", "hcjl/tritangents.toml", 64, false),
    ("cyclooctane", "hcjl/cyclooctane.toml", 64, false),
    ("five_point_relative_pose", "tier_a/five_point_relative_pose.toml", 40, true),
)

function build_large_shape_problem(name::String)
    spec = get_benchmark(name)
    return spec.build(Variable, System; det_fn = HomotopyContinuation.ModelKit.symbolic_det, rng = MersenneTwister(1))
end

function build_toml_system(relpath::String)
    sys = load_system(relpath)
    return sys, build_system(sys, Variable, System)
end

function generate_frozen_inputs()
    frozen = Dict{String, Tuple{Vector{Vector{ComplexF64}}, Vector{ComplexF64}, Vector{ComplexF64}}}()

    # Use deterministic single-threaded monodromy so frozen start sets are
    # identical across runs and never depend on parallel discovery order.
    for (name, nmax) in LARGE_SHAPE_CASES
        prob = build_large_shape_problem(name)
        F = InterpretedSystem(prob.F)
        stop_cb(ns, no, stats) = ns >= nmax
        R = monodromy_solve(
            F, [prob.x0], prob.p0;
            stop_callback = stop_cb, workers = 1,
            symmetry = nothing, conjugation = false, certify = :none,
            seed = 1, show_progress = false,
        )
        nsolutions(R) >= nmax || error("Expected at least $nmax starts for $name, got $(nsolutions(R))")
        xs = Vector{ComplexF64}[Vector{ComplexF64}(s) for s in solutions(R)[1:nmax]]
        frozen[name] = (xs, Vector{ComplexF64}(R.parameters), Vector{ComplexF64}(prob.p1))
    end

    let (base_name, key_name, nmax) = THREADED_LARGE_CASE
        prob = build_large_shape_problem(base_name)
        F = InterpretedSystem(prob.F)
        stop_cb(ns, no, stats) = ns >= nmax
        R = monodromy_solve(
            F, [prob.x0], prob.p0;
            stop_callback = stop_cb, workers = 1,
            symmetry = nothing, conjugation = false, certify = :none,
            seed = 1, show_progress = false,
        )
        nsolutions(R) >= nmax || error("Expected at least $nmax starts for $key_name, got $(nsolutions(R))")
        xs = Vector{ComplexF64}[Vector{ComplexF64}(s) for s in solutions(R)[1:nmax]]
        frozen[key_name] = (xs, Vector{ComplexF64}(R.parameters), Vector{ComplexF64}(prob.p1))
    end

    rng = MersenneTwister(0x4843_0046)
    for (name, relpath, nmax, use_instance_target) in ORIGINAL_SHAPE_CASES
        _, F_sym = build_toml_system(relpath)
        F = InterpretedSystem(F_sym)
        stop_cb(ns, no, stats) = ns >= nmax
        R = monodromy_solve(
            F;
            stop_callback = stop_cb, workers = 1,
            symmetry = nothing, conjugation = false, certify = :none,
            seed = 1, show_progress = false,
        )
        nsolutions(R) >= nmax || error("Expected at least $nmax starts for $name, got $(nsolutions(R))")
        xs = Vector{ComplexF64}[Vector{ComplexF64}(s) for s in solutions(R)[1:nmax]]
        p0 = Vector{ComplexF64}(R.parameters)
        p1 = use_instance_target ? Vector{ComplexF64}(instance_parameters(relpath)) :
            randn(rng, ComplexF64, length(p0))
        frozen[name] = (xs, p0, p1)
    end
    return frozen
end

function katsura_system(n::Int)
    @var x[1:(n + 1)]
    eqs = Expression[x[1] + sum(2 * x[i] for i in 2:(n + 1)) - 1]
    for l in 0:(n - 1)
        eq = -x[l + 1]
        for i in (-n):n
            j = l - i
            abs(j) <= n && (eq += x[abs(i) + 1] * x[abs(j) + 1])
        end
        push!(eqs, eq)
    end
    return System(eqs, x)
end

function cyclic_system(n::Int)
    @var x[1:n]
    eqs = Expression[]
    for k in 1:(n - 1)
        s = zero(Expression)
        for i in 1:n
            p = one(Expression)
            for j in 0:(k - 1)
                p *= x[mod1(i + j, n)]
            end
            s += p
        end
        push!(eqs, s)
    end
    push!(eqs, prod(x) - 1)
    return System(eqs, x)
end

# ── 1. ModelKit hot kernels ──

function add_modelkit_cases!(cases::Vector{BenchmarkCase}, rng::MersenneTwister)
    F5 = InterpretedSystem(katsura_system(5))
    n = 6
    x = randn(rng, ComplexF64, n)
    u = zeros(ComplexF64, n)
    U = zeros(ComplexF64, n, n)
    tx = TaylorVector{4}(ComplexF64, n)
    for i in 1:n
        tx[i] = (x[i], randn(rng, ComplexF64), randn(rng, ComplexF64), randn(rng, ComplexF64))
    end
    push!(
        cases,
        micro_case(
            "modelkit", "katsura5_evaluate!",
            let u = u, F = F5, x = x
                () -> evaluate!(u, F, x)
            end;
            inner = 20_000,
        ),
    )
    push!(
        cases,
        micro_case(
            "modelkit", "katsura5_evaluate_and_jacobian!",
            let u = u, U = U, F = F5, x = x
                () -> evaluate_and_jacobian!(u, U, F, x)
            end;
            inner = 20_000,
        ),
    )
    push!(
        cases,
        micro_case(
            "modelkit", "katsura5_taylor3!",
            let u = u, F = F5, tx = tx
                () -> taylor!(u, Val(3), F, tx)
            end;
            inner = 10_000,
        ),
    )

    mk_mod = HomotopyContinuation.ModelKit
    x8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:n]
    u8 = similar(x8)
    U8 = [mk_mod.ComplexVec8(0.0) for _ in 1:n, _ in 1:n]
    push!(
        cases,
        micro_case(
            "modelkit", "katsura5_simd8_eval_and_jac!",
            let u8 = u8, U8 = U8, F = F5, x8 = x8
                () -> evaluate_and_jacobian!(u8, U8, F, x8)
            end;
            inner = 5_000,
        ),
    )

    push!(
        cases,
        macro_case(
            "modelkit", "katsura8_dag_and_compile",
            () -> InterpretedSystem(katsura_system(8));
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )
    return cases
end

# ── 2. LA hot kernels (zero-allocation) ──

function run_split_lu!(lu_f, A, x, b)
    HomotopyContinuation.LA.factorize!(lu_f, A)
    ldiv!(x, lu_f, b)
    return nothing
end

function run_batch_lu!(blu, A8, X8, B8)
    HomotopyContinuation.LA.batch_factorize!(blu, A8)
    HomotopyContinuation.LA.batch_ldiv!(X8, blu, B8)
    return nothing
end

function run_ext_lu!(elu, A, x, b)
    HomotopyContinuation.LA.factorize!(elu, A)
    ldiv!(x, elu, b)
    return nothing
end

function add_la_cases!(cases::Vector{BenchmarkCase}, rng::MersenneTwister)
    la_mod = HomotopyContinuation.LA
    mk_mod = HomotopyContinuation.ModelKit
    for n in (4, 6, 8, 16)
        A = randn(rng, ComplexF64, n, n) + 3.0 * I
        b = randn(rng, ComplexF64, n)
        x = zeros(ComplexF64, n)
        lu_f = la_mod.SplitLU(n)
        inner = n <= 6 ? 20_000 : 5_000
        push!(
            cases,
            micro_case(
                "la", "split_lu_$(n)",
                let lu_f = lu_f, A = A, x = x, b = b
                    () -> run_split_lu!(lu_f, A, x, b)
                end;
                inner = inner,
            ),
        )
    end
    for n in (4, 8)
        A8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:n, _ in 1:n]
        for i in 1:n
            A8[i, i] = A8[i, i] + mk_mod.ComplexVec8(3.0)
        end
        B8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:n]
        X8 = similar(B8)
        blu = la_mod.BatchSplitLU{8}(n)
        inner = n <= 4 ? 10_000 : 3_000
        push!(
            cases,
            micro_case(
                "la", "batch_lu8_$(n)",
                let blu = blu, A8 = A8, X8 = X8, B8 = B8
                    () -> run_batch_lu!(blu, A8, X8, B8)
                end;
                inner = inner,
            ),
        )
    end

    # Overdetermined QR (scalar + 8-wide SIMD)
    A_qr = randn(rng, ComplexF64, 12, 8)
    for i in 1:8
        A_qr[i, i] += 3.0
    end
    b_qr = randn(rng, ComplexF64, 12)
    x_qr = zeros(ComplexF64, 8)
    qr_f = la_mod.SplitQR(12, 8)
    push!(
        cases,
        micro_case(
            "la", "split_qr_12x8",
            let qr_f = qr_f, A = A_qr, x = x_qr, b = b_qr
                () -> run_split_lu!(qr_f, A, x, b)
            end;
            inner = 5_000,
        ),
    )

    A_qr8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:8, _ in 1:6]
    for i in 1:6
        A_qr8[i, i] = A_qr8[i, i] + mk_mod.ComplexVec8(3.0)
    end
    B_qr8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:8]
    X_qr8 = [mk_mod.ComplexVec8(0.0) for _ in 1:6]
    bqr8 = la_mod.BatchQR{8}(8, 6)
    push!(
        cases,
        micro_case(
            "la", "batch_qr8_8x6",
            let bqr = bqr8, A8 = A_qr8, X8 = X_qr8, B8 = B_qr8
                () -> run_batch_lu!(bqr, A8, X8, B8)
            end;
            inner = 3_000,
        ),
    )

    # Structured SchurLU (scalar + 8-wide SIMD, 3 groups of 3 = 9x9)
    @var sx[1:3] sy[1:3] sz[1:3] sp
    svars = vcat(sx, sy, sz)
    seqs = Expression[]
    gsum = sum(sx) + sp
    for i in 1:3
        append!(
            seqs,
            [
                sy[i]^2 + sz[i] + gsum,
                sy[i] + 2 * sz[i]^2 - sx[i],
                sy[i] * sz[i] + sx[i]^2 - sp,
            ],
        )
    end
    F_sc = InterpretedSystem(System(seqs, svars, [sp]))
    layout_sc = la_mod.schur_layout(F_sc)
    if layout_sc !== nothing
        sc_lu = la_mod.SchurLU(layout_sc)
        bsc_lu = la_mod.BatchSchurLU{8}(layout_sc)
        As_sc = [zeros(ComplexF64, 9, 9) for _ in 1:8]
        u_sc = zeros(ComplexF64, 9)
        for w in 1:8
            evaluate_and_jacobian!(u_sc, As_sc[w], F_sc, randn(rng, ComplexF64, 9) .+ 1.5, ComplexF64[1.2 + 0.1im * w])
        end
        b_sc = randn(rng, ComplexF64, 9)
        x_sc = zeros(ComplexF64, 9)
        push!(
            cases,
            micro_case(
                "la", "schur_lu_9",
                let sc_lu = sc_lu, A = As_sc[1], x = x_sc, b = b_sc
                    () -> run_split_lu!(sc_lu, A, x, b)
                end;
                inner = 10_000,
            ),
        )
        A_sc8 = [
            mk_mod.ComplexVec8(
                ntuple(w -> real(As_sc[w][i, j]), 8),
                ntuple(w -> imag(As_sc[w][i, j]), 8),
            ) for i in 1:9, j in 1:9
        ]
        B_sc8 = [mk_mod.ComplexVec8(ntuple(_ -> randn(rng), 8), ntuple(_ -> randn(rng), 8)) for _ in 1:9]
        X_sc8 = similar(B_sc8)
        push!(
            cases,
            micro_case(
                "la", "batch_schur_lu8_9",
                let bsc = bsc_lu, A8 = A_sc8, X8 = X_sc8, B8 = B_sc8
                    () -> run_batch_lu!(bsc, A8, X8, B8)
                end;
                inner = 3_000,
            ),
        )
    end

    # Extended-precision Double-Double LU
    A_dd = mk_mod.ComplexDF64.(randn(rng, ComplexF64, 6, 6) + 3.0 * I)
    b_dd = mk_mod.ComplexDF64.(randn(rng, ComplexF64, 6))
    x_dd = zeros(mk_mod.ComplexDF64, 6)
    elu_dd = la_mod.ExtendedLU{mk_mod.ComplexDF64}(6)
    push!(
        cases,
        micro_case(
            "la", "extended_lu_df64_6",
            let elu = elu_dd, A = A_dd, x = x_dd, b = b_dd
                () -> run_ext_lu!(elu, A, x, b)
            end;
            inner = 5_000,
        ),
    )
    return cases
end

# ── 3. Tracking & Endgame ──

function add_tracking_cases!(cases::Vector{BenchmarkCase})
    @var x y a b
    F_reg = InterpretedSystem(System([x^2 + y^2 - a, x * y - b], [x, y], [a, b]))
    H_reg = ParameterHomotopy(F_reg, ComplexF64[2.0, 1.0], ComplexF64[3.0, 0.5])
    T_reg = Tracker(H_reg)
    x0_reg = ComplexF64[1.0, 1.0]
    push!(
        cases,
        micro_case(
            "tracking", "tracker_parameter_path",
            let T = T_reg, x0 = x0_reg
                () -> track(T, x0)
            end;
            inner = 2_000, time_floor_ns = 200.0,
        ),
    )

    F_sing = InterpretedSystem(System([x^2 - a, y^2 - b], [x, y], [a, b]))
    H_sing = ParameterHomotopy(F_sing, ComplexF64[1.0, 1.0], ComplexF64[0.0, 0.0])
    ET_sing = EndgameTracker(H_sing)
    x0_sing = ComplexF64[1.0, 1.0]
    push!(
        cases,
        macro_case(
            "tracking", "endgame_singular_path",
            let ET = ET_sing, x0 = x0_sing
                () -> track(ET, x0)
            end;
            warmup = 3, reps = 7, time_threshold = 0.1, time_floor_ns = 5.0e4,
        ),
    )
    return cases
end

# ── 4. v3.md Parameter Homotopy Shapes (trimmed path subsets, shared frozen inputs) ──

function add_parameter_homotopy_cases!(
        cases::Vector{BenchmarkCase},
        frozen::Dict{String, Tuple{Vector{Vector{ComplexF64}}, Vector{ComplexF64}, Vector{ComplexF64}}},
    )
    for (name, _) in LARGE_SHAPE_CASES
        prob = build_large_shape_problem(name)
        F = InterpretedSystem(prob.F)
        xs, p0, p1 = frozen[name]
        H = ParameterHomotopy(F, p0, p1)
        push!(
            cases,
            macro_case(
                "param_homotopy", name,
                let H = H, xs = xs
                    () -> solve(H, xs; threading = false, show_progress = false, certify = :none)
                end;
                warmup = 1, reps = 3,
            ),
        )
    end

    for (name, relpath, _, _) in ORIGINAL_SHAPE_CASES
        _, F_sym = build_toml_system(relpath)
        F = InterpretedSystem(F_sym)
        xs, p0, p1 = frozen[name]
        H = ParameterHomotopy(F, p0, p1)
        push!(
            cases,
            macro_case(
                "param_homotopy", name,
                let H = H, xs = xs
                    () -> solve(H, xs; threading = false, show_progress = false, certify = :none)
                end;
                warmup = 1, reps = 3,
            ),
        )
    end
    return cases
end

# ── 5. Stress Suite Bundles (divergent, singular, badly scaled, overdetermined) ──

function instantiate_toml_system(relpath::String)
    sys, F_raw = build_toml_system(relpath)
    isempty(sys.params) && return F_raw
    p1 = instance_parameters(relpath)
    return System(F_raw(variables(F_raw), p1), variables(F_raw))
end

function solve_bundle(systems::Vector{System})
    for F in systems
        solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    end
    return nothing
end

function add_stress_cases!(cases::Vector{BenchmarkCase})
    divergent = System[
        instantiate_toml_system("tier_c/infinite_endpoints_quadrics.toml"),
        instantiate_toml_system("tier_c/linear_pentapod_pedal_factorization.toml"),
    ]
    push!(
        cases,
        macro_case(
            "stress", "divergent_bundle",
            let sys = divergent
                () -> solve_bundle(sys)
            end;
            warmup = 1, reps = 3,
        ),
    )

    singular = System[
        instantiate_toml_system("tier_c/heart_curve_fritz_john_cusp.toml"),
        instantiate_toml_system("tier_c/molecular_config_mult8.toml"),
        instantiate_toml_system("tier_c/caprasse_mult4.toml"),
    ]
    push!(
        cases,
        macro_case(
            "stress", "singular_bundle",
            let sys = singular
                () -> solve_bundle(sys)
            end;
            warmup = 1, reps = 3,
        ),
    )

    badly_scaled = System[
        instantiate_toml_system("tier_c/toric_near_infinity_eps1e10.toml"),
        instantiate_toml_system("tier_c/beltran_leykin_tropical_multiscale.toml"),
        instantiate_toml_system("tier_c/p1121_weighted_projective_3var.toml"),
    ]
    push!(
        cases,
        macro_case(
            "stress", "badly_scaled_bundle",
            let sys = badly_scaled
                () -> solve_bundle(sys)
            end;
            warmup = 1, reps = 5,
        ),
    )

    k4 = katsura_system(4)
    ex4 = expressions(k4)
    k4_od = System(vcat(ex4, [ex4[1] + 2 * ex4[2], ex4[3] - ex4[4]]), variables(k4))
    push!(
        cases,
        macro_case(
            "stress", "overdetermined_7x5",
            let F = k4_od
                () -> solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 5, time_floor_ns = 2.0e5,
        ),
    )
    return cases
end

# ── 6. Ab-initio Solving & Reusable Retargeting ──

function add_solving_cases!(cases::Vector{BenchmarkCase})
    k4 = katsura_system(4)
    k7 = katsura_system(7)
    k8 = katsura_system(8)
    c6 = cyclic_system(6)
    c7 = cyclic_system(7)

    push!(
        cases,
        macro_case(
            "solving", "katsura4_total_degree",
            let F = k4
                () -> solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "katsura4_polyhedral",
            let F = k4
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 2.0e5,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "katsura7_total_degree",
            let F = k7
                () -> solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "katsura7_polyhedral",
            let F = k7
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "katsura8_polyhedral",
            let F = k8
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "cyclic6_polyhedral",
            let F = c6
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )
    push!(
        cases,
        macro_case(
            "solving", "cyclic7_polyhedral",
            let F = c7
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )

    @var x y a b
    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    S = Solver(Fp; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0], threading = false)
    starts = [[1.0, 1.0], [-1.0, -1.0]]
    q_tgt = [3.0, 1.0]
    push!(
        cases,
        macro_case(
            "solving", "reusable_solver_retarget",
            let S = S, starts = starts, q_tgt = q_tgt
                () -> solve(S, starts; target_parameters = q_tgt, show_progress = false)
            end;
            warmup = 3, reps = 7, time_threshold = 0.1, time_floor_ns = 5.0e3,
        ),
    )

    @var u[1:2] v[1:2]
    F_mh = System(
        [
            u[1]^2 * v[1] + 2 * u[2]^2 * v[2] + u[1] + v[2] - 1,
            u[1]^2 * v[2] - u[2]^2 * v[1] + 3 * u[2] - v[1] + 2,
            u[1] * v[1]^2 + u[2] - v[1] - 1,
            u[2] * v[2]^2 + v[2] - u[2] - 2,
        ],
        vcat(u, v);
        variable_groups = [collect(u), collect(v)],
    )
    push!(
        cases,
        macro_case(
            "solving", "multihomogeneous_4var",
            let F = F_mh
                () -> solve(F; start_system = :multihomogeneous, seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    k5 = katsura_system(5)
    push!(
        cases,
        macro_case(
            "solving", "result_iterator_katsura5",
            let F = k5
                () -> begin
                    it = solve(F; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false, iterator_only = true)
                    return collect(solutions(it))
                end
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )
    return cases
end

# ── 7. Certification & Certified Path Tracking ──

function run_duplicates!(F, sols)
    return HomotopyContinuation.Certification.duplicates!(F, sols)
end

function add_certification_cases!(cases::Vector{BenchmarkCase})
    k4 = katsura_system(4)
    R4 = solve(k4; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "certification", "katsura4_certify",
            let F = k4, R = R4
                () -> certify(F, R; threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    k5 = katsura_system(5)
    R5 = solve(k5; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "certification", "katsura5_certify",
            let F = k5, R = R5
                () -> certify(F, R; threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 2.0e5,
        ),
    )

    F5 = InterpretedSystem(k5)
    sols5 = solutions(R5)
    push!(
        cases,
        macro_case(
            "certification", "duplicates_katsura5",
            let F = F5, sols = sols5
                () -> run_duplicates!(F, sols)
            end;
            warmup = 3, reps = 7, time_threshold = 0.1, time_floor_ns = 1.0e4,
        ),
    )

    ex4 = expressions(k4)
    k4_od = System(vcat(ex4, [ex4[1] + 2 * ex4[2], ex4[3] - ex4[4]]), variables(k4))
    R4_od = solve(k4_od; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "certification", "overdetermined_certify_full",
            let F = k4_od, R = R4_od
                () -> certify(F, R; level = :full, threading = false, show_progress = false)
            end;
            warmup = 1, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    @var z[1:4] p[1:4]
    Fm = System(
        [
            z[1]^2 + z[2]^2 - p[1],
            z[2]^2 + z[3]^2 - p[2],
            z[3]^2 + z[4]^2 - p[3],
            z[1] * z[2] * z[3] * z[4] - p[4],
        ],
        z, p,
    )
    x_seed = ComplexF64[1.0, 0.5, -0.7, 0.8]
    p_seed = Fm(x_seed, ComplexF64[0, 0, 0, 0])
    p_tgt = p_seed .+ ComplexF64[0.1 + 0.05im, -0.08 + 0.03im, 0.04 - 0.07im, 0.02 + 0.06im]

    push!(
        cases,
        macro_case(
            "certified_tracking", "certify_paths_4var",
            let F = Fm, starts = [x_seed], p0 = p_seed, p1 = p_tgt
                () -> certify_paths(F, starts, p0, p1; threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    rob_cases = filter(e -> e.name in ("simple", "flat", "cubic_turn", "pole_1.0e-8", "finish_1.0e-8"), examples())
    push!(
        cases,
        macro_case(
            "certified_tracking", "robustness_precision_ladder",
            let rob = rob_cases
                () -> begin
                    for e in rob
                        certify_paths(e.F, e.start, e.p₀, e.p₁; threading = false, show_progress = false)
                    end
                    return nothing
                end
            end;
            warmup = 1, reps = 5, time_floor_ns = 2.0e5,
        ),
    )

    @var w q
    F_loop = System([w^3 - q], [w], [q])
    loop_pts = [1.0 + 0.0im, 0.0 + 1.0im, -1.0 + 0.0im, 0.0 - 1.0im, 1.0 + 0.0im]
    loop_starts = [[1.0 + 0.0im], [cis(2 * pi / 3)], [cis(4 * pi / 3)]]
    push!(
        cases,
        macro_case(
            "certified_tracking", "certify_monodromy_group",
            let F = F_loop, starts = loop_starts, loops = [loop_pts]
                () -> certify_monodromy_group(F, starts, loops; threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )
    return cases
end

# ── 8. Real-World Monodromy (WP_M1 from v3.md) ──

function add_monodromy_cases!(cases::Vector{BenchmarkCase})
    for (name, relpath, reps) in (
            ("wnt_shuttle_19v_crn", "tier_a/wnt_shuttle_19v_crn.toml", 3),
            ("nash_game_3x3x3", "tier_a/nash_game_3x3x3.toml", 3),
            ("wreath_fiber_50", "tier_c/decomposable_ex13_wreath_fiber_50.toml", 3),
            ("triangulation_4view", "tier_a/triangulation_4view.toml", 3),
            ("tritangents", "hcjl/tritangents.toml", 3),
        )
        _, F_sym = build_toml_system(relpath)
        F = InterpretedSystem(F_sym)
        push!(
            cases,
            macro_case(
                "monodromy", name,
                let F = F
                    () -> monodromy_solve(F; seed = UInt32(1), workers = 1, show_progress = false)
                end;
                warmup = 1, reps = reps,
            ),
        )
    end

    @var sx[1:3] sp[1:3]
    F_sym = System(
        [
            sx[1]^2 + sx[2]^2 - sp[1],
            sx[2]^2 + sx[3]^2 - sp[2],
            sx[1] * sx[2] * sx[3] - sp[3],
        ],
        sx, sp,
    )
    push!(
        cases,
        macro_case(
            "monodromy", "monodromy_symmetric_3var",
            let F = F_sym
                () -> monodromy_solve(
                    F, [[1.0, 1.0, 1.0]], [2.0, 2.0, 1.0];
                    group_action = x -> -x, seed = UInt32(1), workers = 1, show_progress = false,
                )
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )
    return cases
end

# ── 9. Numerical Algebraic Geometry ──

function add_nag_cases!(cases::Vector{BenchmarkCase})
    @var x y z
    F_cubic = System([x^3 + y^3 + z^3 - 1], [x, y, z])
    push!(
        cases,
        macro_case(
            "nag", "witness_set_cubic_surface",
            let F = F_cubic
                () -> witness_set(F; seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    c = x^2 + y^2 - 9
    F_mixed = System([c * (x + y - 3), c * (x - y - 1)], [x, y])
    push!(
        cases,
        macro_case(
            "nag", "nid_circle_plus_point",
            let F = F_mixed
                () -> nid(F; seed = UInt32(1), threading = false, show_progress = false)
            end;
            warmup = 1, reps = 3,
        ),
    )

    W_circle = witness_set(System([x^2 + y^2 - 9], [x, y]); seed = UInt32(1), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "nag", "nag_membership_and_trace",
            let W = W_circle
                () -> begin
                    membership(W, [3.0, 0.0]; show_progress = false)
                    membership(W, [1.0, 1.0]; show_progress = false)
                    return trace_test(W; show_progress = false)
                end
            end;
            warmup = 2, reps = 5, time_floor_ns = 1.0e5,
        ),
    )

    W_pw = witness_set(System([y - x^2, z * (z - x^3)], [x, y, z]); dim = 1, seed = UInt32(7), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "nag", "pseudo_witness_decompose",
            let W = W_pw, proj = [x, z]
                () -> begin
                    PW = pseudo_witness_set(W, proj; seed = 8)
                    return decompose(PW; seed = 1)
                end
            end;
            warmup = 1, reps = 3,
        ),
    )
    return cases
end

# ── 10. Multi-Threaded Scaling (-t 4, >= 11 chunks to saturate all 4 threads) ──

function add_threaded_cases!(
        cases::Vector{BenchmarkCase},
        rng::MersenneTwister,
        frozen::Dict{String, Tuple{Vector{Vector{ComplexF64}}, Vector{ComplexF64}, Vector{ComplexF64}}},
    )
    @var x[1:4] p[1:4]
    F_sweep = System(
        [
            x[1]^2 + x[2]^2 + x[3] - p[1],
            x[2]^2 + x[3]^2 + x[4] - p[2],
            x[3]^2 + x[4]^2 + x[1] - p[3],
            x[4]^2 + x[1]^2 + x[2] - p[4],
        ],
        x, p,
    )
    p0 = randn(rng, ComplexF64, 4)
    R0 = solve(F_sweep; target_parameters = p0, start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    starts = solutions(R0)
    targets = [randn(rng, ComplexF64, 4) for _ in 1:64]

    push!(
        cases,
        macro_case(
            "threaded", "parameter_sweep_64targets",
            let F = F_sweep, starts = starts, p0 = p0, targets = targets
                () -> solve(F, starts; start_parameters = p0, target_parameters = targets, threading = true, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 5,
        ),
    )

    k8 = katsura_system(8)
    push!(
        cases,
        macro_case(
            "threaded", "katsura8_polyhedral",
            let F = k8
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = true, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 3,
        ),
    )

    c7 = cyclic_system(7)
    push!(
        cases,
        macro_case(
            "threaded", "cyclic7_polyhedral",
            let F = c7
                () -> solve(F; start_system = :polyhedral, seed = UInt32(1), threading = true, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 3,
        ),
    )

    let (base_name, key_name, _) = THREADED_LARGE_CASE
        prob = build_large_shape_problem(base_name)
        F = InterpretedSystem(prob.F)
        xs, p0_c, p1_c = frozen[key_name]
        H = ParameterHomotopy(F, p0_c, p1_c)
        push!(
            cases,
            macro_case(
                "threaded", "cyclic11_512paths",
                let H = H, xs = xs
                    () -> solve(H, xs; threading = true, show_progress = false, certify = :none)
                end;
                threaded = true, warmup = 1, reps = 3,
            ),
        )
    end

    k7 = katsura_system(7)
    R7 = solve(k7; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false)
    push!(
        cases,
        macro_case(
            "threaded", "certify_katsura7",
            let F = k7, R = R7
                () -> certify(F, R; threading = true, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 5,
        ),
    )

    R_c7 = solve(c7; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false)
    sols_c7 = solutions(R_c7)
    push!(
        cases,
        macro_case(
            "threaded", "streaming_certify_cyclic7",
            let F = c7, sols = sols_c7
                () -> certify(F, sols; threading = true, summary = true, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 3,
        ),
    )

    _, F_wnt_sym = build_toml_system("tier_a/wnt_shuttle_19v_crn.toml")
    F_wnt = InterpretedSystem(F_wnt_sym)
    push!(
        cases,
        macro_case(
            "threaded", "monodromy_wnt_shuttle_4t",
            let F = F_wnt
                () -> monodromy_solve(F; seed = UInt32(1), workers = 4, show_progress = false)
            end;
            threaded = true, warmup = 1, reps = 3,
        ),
    )
    return cases
end

function load_or_generate_frozen(frozen_path::String)
    if !isempty(frozen_path) && isfile(frozen_path)
        return deserialize(frozen_path)::Dict{String, Tuple{Vector{Vector{ComplexF64}}, Vector{ComplexF64}, Vector{ComplexF64}}}
    end
    return generate_frozen_inputs()
end

function safe_add_group!(
        cases::Vector{BenchmarkCase},
        build_errors::Dict{String, String},
        group_name::String,
        f::Function,
    )
    try
        f(cases)
    catch err
        build_errors["$(group_name)/__setup__"] = sprint(showerror, err)
    end
    return cases
end

function build_suite(;
        threaded::Bool = false,
        include_threaded::Bool = false,
        frozen_path::String = "",
        build_errors::Union{Nothing, Dict{String, String}} = nothing,
    )
    cases = BenchmarkCase[]
    frozen = load_or_generate_frozen(frozen_path)
    run_group(gname, f) = build_errors === nothing ? f(cases) : safe_add_group!(cases, build_errors, gname, f)

    if threaded
        run_group("threaded", c -> add_threaded_cases!(c, MersenneTwister(0x4843_0002), frozen))
    else
        rng = MersenneTwister(0x4843_0001)
        run_group("modelkit", c -> add_modelkit_cases!(c, rng))
        run_group("la", c -> add_la_cases!(c, rng))
        run_group("tracking", add_tracking_cases!)
        run_group("param_homotopy", c -> add_parameter_homotopy_cases!(c, frozen))
        run_group("stress", add_stress_cases!)
        run_group("solving", add_solving_cases!)
        run_group("certification", add_certification_cases!)
        run_group("monodromy", add_monodromy_cases!)
        run_group("nag", add_nag_cases!)
        if include_threaded && Threads.nthreads() > 1
            run_group("threaded", c -> add_threaded_cases!(c, MersenneTwister(0x4843_0002), frozen))
        end
    end
    return cases
end
