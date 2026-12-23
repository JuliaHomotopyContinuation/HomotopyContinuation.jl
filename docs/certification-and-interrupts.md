# Large certification jobs and interrupt recovery

Tests on 12 December 2026 used Julia 1.13.3 with four worker threads.
The HomotopyContinuation baseline was `046b9b4`. The HC tests used HomotopyContinuation.jl
2.24.1 in a separate Julia environment.

For the results of a standard `solve(F)`, see the
[comparison of duplicate checks](standard-solve-distinctness.md).

## How HomotopyContinuation finds duplicate roots

A certificate proves that a root exists in a box. Two paths can reach the
same root. A large job needs a way to find which boxes require comparison.

[HC](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/certification.jl#L3707-L3745)
divides the real part of one coordinate into intervals. It tracks selected
paths again to check smaller groups. If all roots have the same first
coordinate, this coordinate cannot separate them.

HomotopyContinuation uses the [same spatial index](../src/certification/root_index.jl)
for monodromy and incremental certification. It maps all coordinates to
two numbers. It checks nearby entries and includes wide boxes in the
search. The index selects candidates only. The proof must show that one
box lies inside the region where the other proof guarantees a unique root.
If the comparison remains unresolved, HomotopyContinuation keeps both candidates. This
also corrects a monodromy error that could merge an unresolved pair.

```julia
using HomotopyContinuation
@var x y
F = System([x - 1, y^16 - 1], [x, y])
it = solve(F; iterator_only = true, start_system = :total_degree, seed = 17)
s = certify(F, it; workers = 4, summary = true, batch_size = 8)
@assert ncertified(s) == length(it) && nfailed(s) == 0
@assert distinctness_proven(s) && ndistinct_certified(s) == 16
```

One task reads the iterator once. Workers certify the successful endpoints
in each batch. The summary keeps one batch of representative certificates
in memory. A temporary file holds older boxes until the function returns.
The index and file offsets grow with the number of distinct representatives.
Use the default `summary = false` to keep all certificates.

The summary counts failures to certify submitted endpoints. It excludes
failed paths. Check the path results separately when some paths can fail.
Use `distinctness_proven` before you use the distinct count.

## Test results

The [HomotopyContinuation iterator test](../benchmarks/iterator_certification.jl) passed
120 runs. It used one or four workers and batches of 2 or 64. The systems
had 16 roots on a grid, 16 roots with first coordinate 1, or 8 selected
starts. The [batch tests](../test/streaming_certification_test.jl) also
check repeated roots, unresolved boxes and arbitrary precision proofs.

The [HC test](../benchmarks/hc/partition_check.jl) ran 10 times for each
combination of options. A limit of two forces splits on small systems.
The initial boundaries were −2 and 2. The maximum depth was 12.

| HC 2.24.1 | Runs | Incorrect counts | Exceptions |
|---|---:|---:|---:|
| Limit 50,000, serial and threaded | 80 | 0 | 0 |
| Limit 2, serial | 110 | 0 | 0 |
| Limit 2, threaded | 110 | 11 | 2 |

With oversized groups enabled, HC sometimes counted 15 of 16 distinct
roots. For four starts at 1, −1, 1, −1 it sometimes counted three distinct
roots of `x² − 1`. The counts varied between runs. The exceptions occurred
when a worker tried to store an interval in an array of type `Vector{Nothing}`.

HC can skip the distinctness check for oversized groups. For `x = 1`
and `y^16 = 1`, it reported 16 certificates and zero distinct roots
when the limit was two and it skipped that group. This is documented
behavior. In 47 of the 300 runs, the test checked the certificate count
only because HC could skip some groups.

The [proposed HC patch](../benchmarks/hc/hc-2.24.1-iterator.patch) makes
the certificate and interval variables local to each worker callback.
It also lets the two arrays hold an interval or `nothing`. A separate
copy of HC passed 1,500 runs with the patch. Of those, 200 checked the
certificate count only. This test does not cover the full HC test suite.

## Time and memory

The [scale test](../benchmarks/certification_scale.jl) used 16,384 roots.
All roots had the same first coordinate. The test repeated them in reverse
order. It excluded path tracking. Both modes certified all 32,768 inputs
and found 16,384 distinct roots.

| Four workers | Time | Returned data | Temporary file |
|---|---:|---:|---:|
| All certificates | 0.23 s | 39,220,048 bytes | None |
| Summary with batches of 128 | 0.84 s | 64 bytes | 11,996,928 bytes |

A separate test inserted the same certificates into the incremental
accumulator. Time decreased from 10.31 s to 0.047 s after the index change.
These are individual measurements after compilation.

For 1,024 isolated witnesses, HomotopyContinuation now checks the slice once before
it distributes the proof boxes to components. Each worker uses a private
cache. With one worker, total allocation for construction and decomposition
decreased from 473 MB to 26 MB. With four workers, it was 26.4 MB.
The retained proofs used about 2 MB in both versions. These measurements
do not give peak process memory.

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

The default `catch_interrupt = false` propagates the interrupt. With
recovery enabled, HomotopyContinuation waits for worker tasks before it reads the records.
An interrupted solve has `stopped == true` and `is_complete(R) == false`.
Unfinished records have status `:interrupted` and count as failures.
Only completed target endpoints can supply solutions. If the interrupt
occurs before the target stage, the result can be empty. For a result
iterator, handle the interrupt in the loop that reads it.

`monodromy_solve(F; catch_interrupt = true)` returns the solutions found so far with the
status `:interrupted`. Such a result is not complete.

Two tests sent a real SIGINT to a Julia process with four workers.
During tracking, HomotopyContinuation returned four certified roots and marked three
paths as interrupted. The same solver then completed all seven paths.
After eight endgames, HomotopyContinuation returned eight roots and kept five checkpoints.
The restart completed all 32 paths. The [regression tests](../test/interrupt_test.jl)
also check the default behavior, other exceptions and intermediate stages.

## Verification of HomotopyContinuation

All 36 test files passed across separate Julia processes during development.
The working directory included earlier edits to ball arithmetic and
certification. A clean copy of the changes passed all 151 checks in the
streaming, interrupt and iterator test files with one thread and again
with four threads. The timing runs used `-O0 --compiled-modules=existing`.
The clean regression runs also used `--compile=min`.

## Repeat the tests

Use a separate environment for HC. The historical benchmark project uses
an older version. The HC test exits with an error if it detects incorrect
counts or interval assignment errors.

```sh
julia --project=. -t4 benchmarks/iterator_certification.jl
julia --project=. -t4 benchmarks/certification_scale.jl
hc_project=$(mktemp -d)
julia --project="$hc_project" -e 'using Pkg; Pkg.add(PackageSpec(name="HomotopyContinuation", version=v"2.24.1"))'
REPEATS=10 julia --project="$hc_project" -t4 benchmarks/hc/partition_check.jl
```

Apply the optional patch only to a separate checkout of HC 2.24.1.
Use that checkout as the active project and repeat the last command
with `REPEATS=50`.
