# julia --project=. -t4 benchmarks/iterator_certification.jl
# The corresponding v2 test is in hc/partition_check.jl.
using HomotopyContinuation

function check_iterator()
    @var x y
    grid = System([x^4 - 1, y^4 - 1], [x, y])
    same = System([x - 1, y^16 - 1], [x, y])
    mask = BitVector(isodd(i) for i in 1:16)
    for (name, F, n) in ((:same, same, 16), (:grid, grid, 16), (:mask, grid, 8))
        for workers in (1, 4), batch_size in (2, 64)
            for _ in 1:10
                it = solve(
                    F; seed = 17, iterator_only = true, start_system = :total_degree,
                    workers, bitmask = name === :mask ? mask : nothing
                )
                c = certify(F, it; workers, summary = true, batch_size)
                @assert distinctness_proven(c) && ndistinct_certified(c) == n
                @assert ncertified(c) == n && nfailed(c) == 0
            end
            println((; name, workers, batch_size, n))
        end
    end
    return
end

check_iterator()
