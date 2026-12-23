module Workloads

# Shared workload corpus covering the public API across all workspace layers.
# Used by TTFX checks and quality contracts (`concrete_types`, `jet`, `strict_mode`).

using HomotopyContinuation
using Random: MersenneTwister, randn

const SEED = UInt32(0x1234)

function square_system()
    @var x y
    return System([x^2 + y - 1, x * y - 0.5], [x, y])
end

function param_system()
    @var x y a b
    return System([x^2 - a, x * y - a + b], [x, y], [a, b])
end

const WORKLOADS = (
    :total_degree_serial,
    :total_degree_threaded,
    :polyhedral_serial,
    :polyhedral_threaded,
    :multi_homogeneous,
    :overdetermined_total_degree,
    :overdetermined_polyhedral,
    :singular_endgame,
    :parameter_continuation,
    :parameter_sweep,
    :system_to_system_homotopy,
    :reusable_solver,
    :typed_solve_options,
    :typed_core_verbs,
    :result_iterator,
    :tracker_track,
    :newton_refine,
    :composition_and_fix_parameters,
    :monodromy_solve,
    :certify_solutions,
    :witness_set,
    :numerical_irreducible_decomposition,
    :modelkit_evaluation,
)

workloads() = WORKLOADS
run(name::Symbol) = run(Val(name))

function run(::Val{:total_degree_serial})
    return solve(
        square_system(), TotalDegree();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:total_degree_threaded})
    return solve(
        square_system(), TotalDegree();
        seed = SEED, threading = true, show_progress = false
    )
end

function run(::Val{:polyhedral_serial})
    return solve(
        square_system(), Polyhedral();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:polyhedral_threaded})
    return solve(
        square_system(), Polyhedral();
        seed = SEED, threading = true, show_progress = false
    )
end

function run(::Val{:multi_homogeneous})
    @var x y
    F = System([x * y - 2, x^2 * y + y - 3], [x, y]; variable_groups = [[x], [y]])
    return solve(
        F, MultiHomogeneous();
        seed = SEED, threading = false, show_progress = false
    )
end

function overdetermined_system()
    @var x y
    return System([x^2 - 1, y^2 - 1, x * y - 1], [x, y])
end

function run(::Val{:overdetermined_total_degree})
    return solve(
        overdetermined_system(), TotalDegree();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:overdetermined_polyhedral})
    return solve(
        overdetermined_system(), Polyhedral();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:singular_endgame})
    @var x y
    F = System([(x - 1)^2, y - 1], [x, y])
    return solve(
        F, TotalDegree();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:parameter_continuation})
    F = param_system()
    return solve(
        F, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:parameter_sweep})
    F = param_system()
    rng = MersenneTwister(17)
    targets = [randn(rng, 2) for _ in 1:3]
    return solve(
        F, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = targets,
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:system_to_system_homotopy})
    @var x y
    G = System([x^2 - 1, y^2 - 1], [x, y])
    F = square_system()
    starts = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]]
    return solve(
        G, F, starts;
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:reusable_solver})
    F = param_system()
    S = Solver(
        F;
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
        threading = false
    )
    r1 = solve(S, [[1.0, 1.0]]; show_progress = false)
    r2 = solve(S, [[1.0, 1.0]]; target_parameters = [3.0, 1.0], show_progress = false)
    return (r1, r2)
end

function run(::Val{:result_iterator})
    it = solve(
        square_system(), TotalDegree();
        seed = SEED, threading = false, show_progress = false, iterator_only = true
    )
    return collect(solutions(it))
end

function run(::Val{:tracker_track})
    F = param_system()
    H = ParameterHomotopy(InterpretedSystem(F), ComplexF64[1.0, 0.0], ComplexF64[2.0, 4.0])
    T = Tracker(H)
    return track(T, ComplexF64[1.0, 1.0])
end

function run(::Val{:newton_refine})
    @var x y
    F = System([x^2 + y^2 - 1, x - y], [x, y])
    r = inv(sqrt(2.0))
    return newton(F, ComplexF64[r + 0.05, r - 0.05])
end

function run(::Val{:composition_and_fix_parameters})
    @var x y a
    outer = System([x^2 + y^2 - a, x - y], [x, y], [a])
    inner = System([x + 0.5y, y - 0.25x], [x, y])
    comp = fix_parameters(outer ∘ inner, [2.0])
    return solve(
        comp, TotalDegree();
        seed = SEED, threading = false, show_progress = false
    )
end

function run(::Val{:monodromy_solve})
    @var x y a b
    F = System([x^2 + y^2 - a, x - y - b], [x, y], [a, b])
    return monodromy_solve(
        F, [[1.0, 0.0]], [1.0, 1.0];
        seed = SEED, workers = 1, show_progress = false, max_loops_no_progress = 4
    )
end

function run(::Val{:certify_solutions})
    F = square_system()
    R = solve(
        F, TotalDegree();
        seed = SEED, threading = false, show_progress = false
    )
    return certify(F, R; threading = false, show_progress = false)
end

function run(::Val{:witness_set})
    @var x y
    F = System([x^2 + y^2 - 1], [x, y])
    return witness_set(
        F; dim = 1, seed = SEED, workers = 1, progress = false
    )
end

function run(::Val{:numerical_irreducible_decomposition})
    @var x y
    F = System([(x^2 + y^2 - 1) * (x - y)], [x, y])
    return numerical_irreducible_decomposition(
        F; seed = SEED, workers = 1, progress = false
    )
end

function run(::Val{:modelkit_evaluation})
    F = InterpretedSystem(square_system())
    u = zeros(ComplexF64, 2)
    U = zeros(ComplexF64, 2, 2)
    x = ComplexF64[0.7, -0.3]
    evaluate!(u, F, x)
    evaluate_and_jacobian!(u, U, F, x)
    tx = TaylorVector{4}(ComplexF64, 2)
    tx[1] = (x[1], 1.0 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)
    tx[2] = (x[2], 0.5 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im)
    taylor!(u, Val(3), F, tx)
    return (u, U)
end

function run(::Val{:typed_solve_options})
    F = square_system()
    opts = SolveOptions(;
        targets = SolveTargets.Regular,
        profile = SolveProfile.Fast,
        verify = VerifyMode.None,
        certify = CertifyMode.Mild,
        tearing = TearingMode.None,
        endgame = EndgameMode.Disabled,
        detours = DetourMode.Disabled,
    )
    start_opts = StartSystemOptions(; scaling = ScalingMode.Auto, seed = SEED)
    R = solve(F, TotalDegree(), opts; start_options = start_opts, progress = false)
    S = Solver(F, TotalDegree(), opts; start_options = start_opts)
    return (R, solve(S; progress = false))
end

function run(::Val{:typed_core_verbs})
    F = square_system()
    Fp = param_system()
    opts = SolveOptions(;
        targets = SolveTargets.Regular,
        profile = SolveProfile.Fast,
        verify = VerifyMode.None,
        certify = CertifyMode.Mild,
        tearing = TearingMode.None,
        endgame = EndgameMode.Disabled,
        detours = DetourMode.Disabled,
    )
    sopt = StartSystemOptions(; seed = SEED)
    it = result_iterator(F, TotalDegree(), opts; start_options = sopt)
    pts = collect(solutions(it))
    pv = ComplexF64[1.0, 0.0]
    qv = ComplexF64[2.0, 4.0]
    res = solve_many(
        Fp, [ComplexF64[1.0, 1.0]], [pv, qv], opts;
        start_parameters = pv, seed = SEED, progress = false
    )
    return (pts, res)
end

end
