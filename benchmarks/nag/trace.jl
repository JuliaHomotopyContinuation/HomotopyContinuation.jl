# A single branch of this cubic passes every sufficiently small midpoint test.
using HomotopyContinuation
using LinearAlgebra
BLAS.set_num_threads(1)

function trace_trials()
    @var x y
    F = System([x^3 - x - y], [x, y])
    L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
    P = [ComplexF64[t, 0] for t in (0, -1, 1)]
    println("seed\tlimit\tfound\tcomplete\tpost_check\tgroups\tverified")
    for seed in 1:20
        d = monodromy_decompose!(F, copy.(P), L; workers = 1, seed)
        for limit in (5, 30)
            R = monodromy_solve(F, P[1], L; workers = 1, seed, max_loops_no_progress = limit)
            check = verify_completeness(R; workers = 1)
            println(
                join(
                    (
                        seed, limit, nsolutions(R), is_complete(R), check,
                        join(length.(d.components), ","), all(d.verified),
                    ), '\t'
                )
            )
            flush(stdout)
        end
    end
    return
end

trace_trials()
