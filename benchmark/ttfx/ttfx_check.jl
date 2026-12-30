# Self-contained first-use workload for the TTFX pull-request check. It runs
# after `using HomotopyContinuation` and exercises typical default user calls
# across every major subsystem (with multi-threading active via JULIA_NUM_THREADS):
# `@var`/`@polyvar` system construction, Katsura-5 auto/polyhedral and total-degree
# solves with result inspection, multi-homogeneous & overdetermined solves,
# ResultIterator + streaming certification, single/multi-target parameter
# continuation, reusable `Solver`, system-to-system homotopy, `Tracker`/`newton`,
# solution certification, certified path tracking, monodromy, checkpoints, and
# positive-dimensional NAG (`witness_set`, `nid`, `membership`, `trace_test`).
using HomotopyContinuation
using Random: Random

Random.seed!(1)

if !@isdefined(_ttfx_katsura)
    function _ttfx_katsura(n::Int)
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
end

let
    @polyvar u v
    System([u^2 + v - 1, u * v - 0.5])

    F = _ttfx_katsura(5)
    R = solve(F)
    solutions(R)
    real_solutions(R)
    show(devnull, MIME"text/plain"(), R)
    solve(F; start_system = :total_degree)

    # Multi-homogeneous and overdetermined solves
    @var x y a b
    F_mh = System([x * y - 2, x^2 * y + y - 3], [x, y]; variable_groups = [[x], [y]])
    solve(F_mh; start_system = :multihomogeneous)

    F_od = System([x^2 - 1, y^2 - 1, x * y - 1], [x, y])
    R_od = solve(F_od; start_system = :total_degree)
    certify(F_od, R_od)

    # Streaming ResultIterator + streaming certification + checkpoints
    F_sq = System([x^2 + y - 1, x * y - 0.5], [x, y])
    it = solve(F_sq; start_system = :total_degree, iterator_only = true)
    certify(F_sq, it; summary = true)
    solve(F_sq; start_system = :total_degree, checkpoints = MemoryCheckpoints())

    # Parameter continuation, reusable Solver, system-to-system, Tracker, newton
    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    solve(
        Fp, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
    )
    solve(
        Fp, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = [[2.0, 4.0], [3.0, 1.0]],
    )
    S = Solver(Fp; start_parameters = [1.0, 0.0], target_parameters = [2.0, 4.0])
    solve(S, [[1.0, 1.0]])

    G_start = System([x^2 - 1, y^2 - 1], [x, y])
    solve(G_start, F_sq, [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]])
    H_tr = ParameterHomotopy(InterpretedSystem(Fp), ComplexF64[1.0, 0.0], ComplexF64[2.0, 4.0])
    track(Tracker(H_tr), ComplexF64[1.0, 1.0])
    newton(F_sq, ComplexF64[0.7, 0.6])

    # Solution certification and certified path tracking
    certify(F, R)
    F_cp = System([x^2 + y^2 - a, x * y - b], [x, y], [a, b])
    certify_paths(F_cp, [ComplexF64[1.0, 1.0]], ComplexF64[2.0, 1.0], ComplexF64[2.2, 0.9])

    # Monodromy
    Fm = System([x^2 + y^2 - a, x - y - b], [x, y], [a, b])
    monodromy_solve(Fm, [[1.0, 0.0]], [1.0, 1.0])

    # Numerical algebraic geometry (witness set, NID, membership, trace test)
    Fw = System([x^2 + y^2 - 1], [x, y])
    W = witness_set(Fw)
    membership(W, [1.0, 0.0])
    trace_test(W)
    c = x^2 + y^2 - 4
    nid(System([c * (x + y - 2), c * (x - y - 1)], [x, y]))
end
