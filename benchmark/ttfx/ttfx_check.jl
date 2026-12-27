# Self-contained first-use workload for the TTFX pull-request check. It runs
# after `using HomotopyContinuation` and exercises typical default user calls
# (no keyword overrides that bypass default threading, progress, or tearing):
# Katsura-5 default auto/polyhedral and total-degree solves, parameter
# continuation, solution certification, monodromy solving, and a positive-
# dimensional witness set.
using HomotopyContinuation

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

let
    F = _ttfx_katsura(5)
    R = solve(F)
    solve(F; start_system = :total_degree)

    @var x y a b
    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    solve(
        Fp, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
    )

    certify(F, R)

    Fm = System([x^2 + y^2 - a, x - y - b], [x, y], [a, b])
    monodromy_solve(Fm, [[1.0, 0.0]], [1.0, 1.0])

    Fw = System([x^2 + y^2 - 1], [x, y])
    witness_set(Fw)
end
