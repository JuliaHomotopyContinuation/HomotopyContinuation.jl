# Duplicate checks in a standard solve

On 30 December 2026 (v3 at `321b2002`, Julia 1.13.3 on Apple M4 Max), we compared the
reference 1D Weyl sweep against the production batch index across all standard solve
cases. All timed solves agreed with the reference method on path status, certified
root classes, real root flags and unresolved pairs, with endpoints matching to relative
tolerance 10⁻¹² and absolute tolerance 10⁻¹⁴.

## When the solver uses the index

The [solver](../src/core/solve/pipeline.jl) already certifies endpoints in
parallel. It then checks which endpoints represent the same root.
For fewer than 1,024 entries, [the original method](../src/certification/krawczyk.jl)
sorts projected intervals and checks overlapping pairs.

For larger batches (`N >= 1024`), HomotopyContinuation uses `_indexed_classes` in
[root_index.jl](../src/certification/root_index.jl): an outward-rounded two-projection
sweep with deterministic SplitMix64 weights in `[1, 2)` and strided coordinate scaling,
falling back automatically to the box-aware `PackedKDTree` if the primary 1D projection
degenerates or too many enclosures overflow. The index selects candidate pairs only;
the existing Krawczyk uniqueness proof establishes equality. The
[tests](../test/batch_distinctness_test.jl) cover boundary-straddling boxes, crowded
clusters, discrete `{±1}^k` strata, overflowed projections, and hyperplane fallback.

## Full solve results

Times and allocations are medians. MB means 1,000,000 bytes. The two
columns for each measurement compare the original method with the
integrated method. The sign systems have one equation `xᵢ² = 1` per
variable. The grid has two equations `x²⁵⁶ = 1` and `y²⁵⁶ = 1`.

| System | Workers | Roots | Original ms | Integrated ms | Original MB | Integrated MB |
|---|---:|---:|---:|---:|---:|---:|
| 16 sign variables | 1 | 65,536 | 4,718 | 4,490 | 776.9 | 755.5 |
| 16 sign variables | 4 | 65,536 | 1,710 | 1,496 | 838.0 | 816.7 |
| 14 sign variables | 4 | 16,384 | 342.3 | 326.6 | 204.2 | 199.5 |
| Grid | 4 | 65,536 | 549.6 | 551.2 | 368.5 | 359.1 |
| Fano lines | 4 | 2,875 | 191.3 | 191.4 | 31.2 | 31.0 |
| Steiner conics | 4 | 3,264 | 150.7 | 148.4 | 30.7 | 27.5 |
| Cyclooctane | 4 | 1,408 | 38.5 | 38.0 | 20.1 | 19.1 |

For 16 sign variables and four workers, the duplicate check alone took
121.2 ms with the original Weyl sweep and **14.2 ms** with the production batch index
(8.6× faster; **14.0 ms** on 1 worker). On the 65,536-root grid, the check dropped from
6.9 ms to **5.6 ms** (4.4 ms on repeat).

The [main results](../benchmarks/results/solve-distinctness.csv) include
small cases, both methods and the time for certification. Changes
below a few percent can be due to timing variation. The two-variable
grid with 1,024 roots took 8.61 ms after the change and 8.68 ms before it.

In a [second measurement](../benchmarks/results/solve-distinctness-repeat.csv)
with less background activity, total 4-thread solve time decreased by 13.1% on the
16-variable sign system (1,712 ms → 1,487 ms; check 131.3 ms → 14.3 ms) and by 1.1%
on the large grid (546.6 ms → 540.3 ms; check 6.62 ms → 4.39 ms). The sign system
returned 163.1 MB of data in both cases, with 1.54 GB median sampled peak resident
memory. The tests show lower allocation during the solve. They do not establish a
reduction in peak process memory.

## Repeat the comparison

The [benchmark](../benchmarks/solve_distinctness.jl) uses the sorting
method from HomotopyContinuation `a7ea610` as the reference. Only the duplicate check
changes between runs. The benchmark installs a method in its own Julia
process. Each case uses the same inputs, one BLAS thread and the standard
solver settings. The generated systems use seed 17. The last three cases
use parameter homotopies from the local benchmark cache.

I used Julia 1.13.3 on macOS with four Julia worker threads. I excluded
initial compilation, warmed each method and reversed the order on alternate
rounds. The first measurements overlapped with other Julia jobs.
The [measurement script](../benchmarks/harness/solve_metrics.py) records
allocations with Julia timing data. It samples resident memory at about
1 ms intervals on macOS and Linux. A blank memory field means that at
least one run had no sample. The check times use ten rounds on the same
certificates. Each command requires a new file for the raw measurements.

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
