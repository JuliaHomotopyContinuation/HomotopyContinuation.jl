# Duplicate checks in a standard solve

On 12 December 2026, I compared three methods in HomotopyContinuation. All 380 timed
solves agreed with the original method on the path status, certified
root classes, real root flags and unresolved pairs. I also compared the
path endpoints with a relative tolerance of 10⁻¹² and an absolute
tolerance of 10⁻¹⁴.

## When the solver uses the index

The [solver](../src/core/solve/pipeline.jl) already certifies endpoints in
parallel. It then checks which endpoints represent the same root.
For fewer than 1,024 entries, [the original method](../src/certification/krawczyk.jl)
sorts projected intervals and checks overlapping pairs.

For larger batches, HomotopyContinuation now uses the [monodromy index](../src/certification/root_index.jl).
The incremental method must search adjacent cells at each insertion. In a
batch, HomotopyContinuation first checks the entries in each cell. It then checks adjacent
cells only for boxes that can cross a cell boundary. A fixed scale factor
for each coordinate reduces collisions on symmetric systems.

Each projected box must have a radius less than half the cell width.
Thus an overlapping pair in different cells must include a box that can
cross a boundary. The cells must be adjacent. The index selects pairs
for the existing proof procedure. It cannot establish equality.

HomotopyContinuation returns to the original method for wide boxes, nonfinite projections,
unresolved pairs or more than four comparisons per input on average.
In these cases, construction of the index can add work. The
[tests](../test/batch_distinctness_test.jl) include points on opposite
sides of a cell boundary and a group of crowded cells.

## Full solve results

Times and allocations are medians. MB means 1,000,000 bytes. The two
columns for each measurement compare the original method with the
integrated method. The sign systems have one equation `xᵢ² = 1` per
variable. The grid has two equations `x²⁵⁶ = 1` and `y²⁵⁶ = 1`.

| System | Workers | Roots | Original ms | Integrated ms | Original MB | Integrated MB |
|---|---:|---:|---:|---:|---:|---:|
| 16 sign variables | 1 | 65,536 | 5,568 | 5,368 | 606.8 | 583.1 |
| 16 sign variables | 4 | 65,536 | 1,706 | 1,511 | 645.2 | 621.5 |
| 14 sign variables | 4 | 16,384 | 325.6 | 310.6 | 157.4 | 152.1 |
| Grid | 4 | 65,536 | 428.3 | 418.0 | 376.7 | 364.9 |
| Fano lines | 4 | 2,875 | 356.1 | 355.7 | 178.8 | 177.2 |
| Steiner conics | 4 | 3,264 | 172.1 | 172.2 | 30.3 | 27.9 |
| Cyclooctane | 4 | 1,408 | 59.3 | 59.6 | 13.9 | 12.8 |

For 16 sign variables and four workers, the duplicate check alone took
101.3 ms with sorting, 87.4 ms with the incremental index and 11.1 ms
with the batch index. On the grid, these times were 6.6, 12.0 and 4.6 ms.
The incremental method took more time on several systems. This is why
the solver uses a separate procedure for batches.

The [main results](../benchmarks/results/solve-distinctness.csv) include
small cases, all three methods and the time for certification. Changes
below a few percent can be due to timing variation. The two-variable
grid with 1,024 roots took 6.67 ms after the change and 6.54 ms before it.

In a [second measurement](../benchmarks/results/solve-distinctness-repeat.csv)
with less background activity, solve time decreased by 9.4% on the
16-variable sign system and by 0.8% on the large grid. The sign system
returned 138.9 MB of data in both cases. The median sampled peak resident
memory was 7.66 GB in both cases. This includes the Julia runtime, compiled
code and previously allocated memory. The tests show lower allocation
during the solve. They do not establish a reduction in peak process memory.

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
