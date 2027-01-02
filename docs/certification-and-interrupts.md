# Large certification jobs and interrupt recovery

This report describes the certification of large sets of solutions and what happens when a computation is interrupted. The tests were done on 30 December 2026 with Julia 1.13.3 and four threads on an Apple M4 Max. The commit is `321b2002`.

The [comparison of duplicate checks](standard-solve-distinctness.md) is about the results of `solve(F)`.

## How duplicate solutions are found

A certificate proves that there is a solution in a box. Since two paths can have the same endpoint, it must be decided which certificates belong to the same solution. For large sets one needs a method to select the boxes that must be compared.

Monodromy and incremental certification use the same [spatial index](../src/certification/root_index.jl). All coordinates are mapped to two numbers. Therefore, solutions can also be distinguished if they all have the same first coordinate. Entries that are close to each other are compared. Large boxes are always included. The index only selects the candidates. To prove that two certificates belong to the same solution, one box must be contained in the region in which the other certificate guarantees a unique solution. If this can't be decided, both candidates are kept.

```julia
using HomotopyContinuation
@var x y
F = System([x - 1, y^16 - 1], [x, y])
it = solve(F; iterator_only = true, start_system = :total_degree, seed = 17)
s = certify(F, it; workers = 4, summary = true, batch_size = 8)
@assert ncertified(s) == length(it) && nfailed(s) == 0
@assert distinctness_proven(s) && ndistinct_certified(s) == 16
```

Here, the iterator is read once by one task, and the successful endpoints in each batch are certified by several threads. With `summary = true` only the certificates for one batch are kept in memory. The boxes from earlier batches are stored in a temporary file until the function returns. The memory for the index still grows with the number of distinct solutions. With `summary = false` (default) all certificates are returned.

Note that `nfailed(s)` is the number of endpoints that could not be certified. Failed paths are not included and must be checked separately. The number of distinct solutions is only proved if `distinctness_proven(s)` is true.

## Test results

The [test for iterators](../benchmarks/iterator_certification.jl) was successful in 120 runs. We used one or four threads and batches of size 2 or 64. The systems have 16 solutions on a grid, 16 solutions with first coordinate 1, or 8 selected start solutions. The [tests for batches](../test/streaming_certification_test.jl) also include repeated solutions, undecided boxes and proofs in arbitrary precision.

## Time and memory

In this [test](../benchmarks/certification_scale.jl) there are 16,384 solutions, which all have the same first coordinate. Each of them is given twice, the second time in reverse order. Path tracking is not included in the times. In both cases, all 32,768 points were certified and 16,384 distinct solutions were found.

| Four workers | Time | Returned data | Temporary file |
|---|---:|---:|---:|
| All certificates | 0.055 s | 48,844,604 bytes | None |
| Summary with batches of 128 | 0.33 s | 80 bytes | 11,996,928 bytes |

In a separate test the same certificates were added one after the other. With `PackedKDTree` the time decreased from 10.31 s to 0.017 s (median of five runs).

For 1,024 isolated witness points the slice is now certified once, before the boxes are distributed to the components. Each thread has its own cache. With one thread, the total allocated memory for the construction and the decomposition decreased from 473 MB to 8.1 MB. With four threads it was 8.3 MB. The certificates that are kept use about 2 MB in both versions. These numbers are not the maximal memory of the process.

## Stop and restart a solve

```julia
using HomotopyContinuation
Base.exit_on_sigint(false)  # Enable Ctrl+C exceptions in a Julia script.
@var x
F = System([x^32 - 1], [x])
store = DirectoryCheckpoints("root-checkpoints")
opts = (; workers = 4, seed = 43, start_system = :total_degree,
    checkpoints = store, batch_size = 8, catch_interrupt = true)
R = solve(F; opts...)
if R.stopped
    R = solve(F; opts...)  # Reuse completed batches with the same inputs.
end
```

By default (`catch_interrupt = false`) an interrupt throws an exception. With `catch_interrupt = true` the partial result is returned after all threads have finished. In this case, `R.stopped` is `true` and `is_complete(R)` is `false`. Paths that were not finished have the status `:interrupted` and are counted as failed. Solutions are only taken from paths that have reached the target. If the computation is interrupted before, the result can be empty. For an iterator, the interrupt must be handled in the loop that reads it.

`monodromy_solve(F; catch_interrupt = true)` returns the solutions found so far with the status `:interrupted`. Such a result is not complete.

In two tests a SIGINT was sent to a Julia process with four threads. In the first test, the process was interrupted during path tracking. Four certified solutions were returned, and three paths were marked as interrupted. Afterwards, the same solver computed all seven paths. In the second test, the process was interrupted after eight endgames. Eight solutions were returned and five checkpoints were stored. After the restart all 32 paths were computed. The [tests](../test/interrupt_test.jl) also include the default behavior, other exceptions, and interrupts in intermediate steps.

## Verification

All 36 test files passed in separate Julia processes during the development. The working directory also contained earlier changes to the ball arithmetic and to the certification. For a clean copy of the changes, all 151 tests in the files for batches, interrupts and iterators passed with one thread and with four threads. The times were measured with `-O0 --compiled-modules=existing`. For the clean copy `--compile=min` was used in addition.

## Repeat the tests

```sh
julia --project=. -t4 benchmarks/iterator_certification.jl
julia --project=. -t4 benchmarks/certification_scale.jl
```
