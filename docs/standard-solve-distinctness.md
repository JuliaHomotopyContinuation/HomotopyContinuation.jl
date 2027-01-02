# Duplicate checks in a standard solve

After the endpoints have been certified, `solve` must decide which of them represent the same solution. On 30 December 2026 we compared two methods for this: the original method, which sorts one-dimensional projections, and the spatial index, which is now used for large sets. We used commit `321b2002` with Julia 1.13.3 on an Apple M4 Max.

In all computations both methods gave the same status for every path, the same classes of certified solutions, the same real solutions and the same undecided pairs. The endpoints agreed up to a relative tolerance of 10⁻¹² and an absolute tolerance of 10⁻¹⁴.

## When the index is used

The endpoints are certified by several threads in [`solve`](../src/core/solve/pipeline.jl). For fewer than 1,024 certificates, the [original method](../src/certification/krawczyk.jl) is used. It projects the boxes to intervals, sorts them and compares the pairs that overlap.

For 1,024 or more certificates the function `_indexed_classes` in [root_index.jl](../src/certification/root_index.jl) is used. It works with two projections, which are rounded outwards. The weights are in `[1, 2)` and are computed by the deterministic generator SplitMix64. If the first projection does not separate the boxes, or if there are too many boxes for which it overflows, a `PackedKDTree` is used instead. The index only selects the pairs. Whether two certificates belong to the same solution is proved as before by the uniqueness in Krawczyk's method. The [tests](../test/batch_distinctness_test.jl) contain boxes that cross a boundary, clusters with many points, solutions with coordinates in `{±1}`, projections that overflow, and solutions on a hyperplane.

## Results

The times and the allocated memory are medians, and 1 MB is 1,000,000 bytes. The sign systems have one equation `xᵢ² = 1` for every variable. The grid is given by the two equations `x²⁵⁶ = 1` and `y²⁵⁶ = 1`. The columns "Integrated" are for the spatial index.

| System | Workers | Roots | Original ms | Integrated ms | Original MB | Integrated MB |
|---|---:|---:|---:|---:|---:|---:|
| 16 sign variables | 1 | 65,536 | 4,718 | 4,490 | 776.9 | 755.5 |
| 16 sign variables | 4 | 65,536 | 1,710 | 1,496 | 838.0 | 816.7 |
| 14 sign variables | 4 | 16,384 | 342.3 | 326.6 | 204.2 | 199.5 |
| Grid | 4 | 65,536 | 549.6 | 551.2 | 368.5 | 359.1 |
| Fano lines | 4 | 2,875 | 191.3 | 191.4 | 31.2 | 31.0 |
| Steiner conics | 4 | 3,264 | 150.7 | 148.4 | 30.7 | 27.5 |
| Cyclooctane | 4 | 1,408 | 38.5 | 38.0 | 20.1 | 19.1 |

For 16 sign variables and four threads, the time for finding duplicates alone decreased from 121.2 ms to 14.2 ms (by a factor of 8.6). With one thread it is 14.0 ms with the index. For the grid with 65,536 solutions it decreased from 6.9 ms to 5.6 ms, and to 4.4 ms in the second measurement.

The [complete results](../benchmarks/results/solve-distinctness.csv) also contain small systems and the time for the certification. Differences of a few percent can be due to variations between the runs. For example, the grid in two variables with 1,024 solutions takes 8.61 ms with the index and 8.68 ms without it.

In a [second measurement](../benchmarks/results/solve-distinctness-repeat.csv) there were fewer other programs running. With four threads, the total time for 16 sign variables decreased by 13.1% from 1,712 ms to 1,487 ms. The time for finding duplicates decreased from 131.3 ms to 14.3 ms. For the large grid the total time decreased by 1.1% from 546.6 ms to 540.3 ms, and the time for finding duplicates from 6.62 ms to 4.39 ms. For the sign system the result has 163.1 MB in both cases, and the median of the maximal resident memory was 1.54 GB. Thus, less memory is allocated during the computation, but we can't conclude that the maximal memory of the process is smaller.

## Repeat the comparison

In this [benchmark](../benchmarks/solve_distinctness.jl) the original method is taken from commit `a7ea610`. For the comparison, only this method is replaced in the Julia process of the benchmark. All other settings are the defaults of `solve`. Both methods get the same inputs, and one BLAS thread is used. The generated systems use seed 17. The last three systems in the table are parameter homotopies from the local cache of the benchmarks.

We used macOS and four Julia threads. The first compilation is not included. Both methods were run once before the measurement, and their order was changed in every second round. During the first measurements other Julia processes were running. The times for finding duplicates are from ten rounds with the same certificates.

The [script for the measurement](../benchmarks/harness/solve_metrics.py) stores the allocated memory together with the times from Julia. On macOS and Linux it also measures the resident memory about every millisecond. If this field is empty, there was at least one run without such a measurement. Every command needs a new file for the data.

```sh
python3 benchmarks/harness/solve_metrics.py four.log > four.csv
export SKIP_INCREMENTAL=1
WORKERS=1 ROUNDS=6 CASES=grid32,grid128,grid256,sign10,sign12,sign14,sign16 \
    python3 benchmarks/harness/solve_metrics.py one.log > one.csv
CASES=grid256,sign16 python3 benchmarks/harness/solve_metrics.py repeat.log > repeat.csv
# This command requires the local parameter data in benchmarks/cache.
ROUNDS=4 CASES=fano_quintic_lines_g1,steiner_conics_real_g2,cyclooctane \
    python3 benchmarks/harness/solve_metrics.py parameters.log > parameters.csv
```
