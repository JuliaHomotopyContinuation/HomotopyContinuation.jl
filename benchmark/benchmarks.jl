# Benchmark suite entry point for AirspeedVelocity.jl and local runs.

using BenchmarkTools: @benchmarkable, BenchmarkGroup
using HomotopyContinuation
using Random: MersenneTwister, Random, randn

const SUITE = BenchmarkGroup()

function _katsura_system(n::Int)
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

function _register_modelkit_benchmarks!(suite::BenchmarkGroup)
    g = suite["modelkit"] = BenchmarkGroup()
    F = InterpretedSystem(_katsura_system(5))
    rng = MersenneTwister(0x4843_0001)
    n = 6
    x = randn(rng, ComplexF64, n)
    u = zeros(ComplexF64, n)
    U = zeros(ComplexF64, n, n)
    tx = TaylorVector{4}(ComplexF64, n)
    for i in 1:n
        tx[i] = (x[i], randn(rng, ComplexF64), randn(rng, ComplexF64), randn(rng, ComplexF64))
    end
    g["katsura5_evaluate!"] = @benchmarkable evaluate!($u, $F, $x)
    g["katsura5_evaluate_and_jacobian!"] = @benchmarkable evaluate_and_jacobian!($u, $U, $F, $x)
    g["katsura5_taylor3!"] = @benchmarkable taylor!($u, Val(3), $F, $tx)
    return g
end

function _register_tracking_benchmarks!(suite::BenchmarkGroup)
    g = suite["tracking"] = BenchmarkGroup()
    @var x y a b
    F = InterpretedSystem(System([x^2 + y^2 - a, x * y - b], [x, y], [a, b]))
    H = ParameterHomotopy(F, ComplexF64[2.0, 1.0], ComplexF64[3.0, 0.5])
    T = Tracker(H)
    x0 = ComplexF64[1.0, 1.0]
    g["tracker_parameter_path"] = @benchmarkable track($T, $x0)
    return g
end

function _register_solving_benchmarks!(suite::BenchmarkGroup)
    g = suite["solving"] = BenchmarkGroup()
    k4 = _katsura_system(4)
    g["katsura4_total_degree"] = @benchmarkable solve(
        $k4; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false
    )
    g["katsura4_polyhedral"] = @benchmarkable solve(
        $k4; start_system = :polyhedral, seed = UInt32(1), threading = false, show_progress = false
    )

    @var x y a b
    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    S = Solver(
        Fp;
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
        threading = false
    )
    starts = [[1.0, 1.0], [-1.0, -1.0]]
    g["reusable_solver_retarget"] = @benchmarkable solve(
        $S, $starts; target_parameters = $[3.0, 1.0], show_progress = false
    )

    R4 = solve(
        k4; start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false
    )
    g["katsura4_certify"] = @benchmarkable certify(
        $k4, $R4; threading = false, show_progress = false
    )
    return g
end

Random.seed!(0x4843_4245_4e43_4831)
_register_modelkit_benchmarks!(SUITE)
_register_tracking_benchmarks!(SUITE)
_register_solving_benchmarks!(SUITE)
