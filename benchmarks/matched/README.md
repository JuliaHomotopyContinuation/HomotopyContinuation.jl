# Extended parameter homotopy benchmark

The original 40 cases have 80,875 paths. This benchmark adds six cases from
[the large monodromy suite](../large_scale/README.md). Each new case uses
10,000 ordered starts for one parameter homotopy. The full run has 140,875 paths.
The original benchmark and its cache stay unchanged.

| System | Variables | Parameters | Work to measure |
| --- | ---: | ---: | --- |
| `matmul_secant_sigma5` | 50 | 50 | Rank-5 decomposition on a linear slice of 3 × 4 × 5 tensors |
| `secant_sigma6_3_4_6` | 66 | 66 | Rank-6 decomposition on a linear slice of 3 × 4 × 6 tensors |
| `tensor_singular_tuples_6_8_13` | 27 | 624 | Singular vector tuples of a 6 × 8 × 13 tensor |
| `so7_orthogonal_group` | 49 | 21 | Quadratic constraints and a dense linear slice |
| `cc_lih_ccs_4_8` | 17 | 1,054 | Coupled cluster equations with many determinant terms |
| `cyclic11` | 11 | 112 | Cyclic products up to degree 11 |

## Baseline on 20 December 2026

[Case times and hashes](../log/extended_84c614a8.tsv) compare main at
`3204b48c` and PR #762 at `84c614a8` on an Apple M4 Max with Julia 1.13.3.
Times are sums of three-trial medians in seconds. Gains are geometric means
of the individual main-to-PR ratios (summed-time ratios in parentheses).

| Cases | Main 1 | PR 1 | Gain 1 (geomean / sum) | Main 8 | PR 8 | Gain 8 (geomean / sum) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 40 | 27.134 | 18.677 | 1.380× / 1.453× | 5.463 | 3.158 | 1.366× / 1.730× |
| New 6 | 128.562 | 56.491 | 2.184× / 2.276× | 17.968 | 8.105 | 2.173× / 2.217× |
| All 46 | 155.696 | 75.168 | 1.465× / 2.071× | 23.431 | 11.264 | 1.452× / 2.080× |

All six new cases returned 10,000 regular endpoints (all externally certified
distinct by HomotopyContinuation.jl v2.24.1). Across all 46 cases (140,875
paths), status counts matched identically between `main` and the PR (`0` status
changes), and single- vs. eight-thread endpoints matched bit-for-bit (`0`
coordinate changes). On `fano_quintic_lines_g1`, a 1-ULP rounding difference on
one path of the 32-path normalization pilot triggered `:geometric` normalization
on the PR (2/32 vs. 1/32 extended-precision pilot steps), tracing a different
homotopy path to the same 2,875 externally certified distinct solutions. The
runs excluded certification. A new input file with a different hash defines a
different comparison.

Keep the case order fixed. The original cases use file size and then file name.
The new cases use file name. Cyclic 11 and the tensor systems share variable
names. Building Cyclic 11 first changes the internal variable order. On the
PR the rank-5 program for evaluation with the Jacobian had 6,721 instructions
in this suite and 8,611 when built first in a new process.

## Prepare the inputs once

Use Julia 1.13.3 and Python 3.9 or later. Use the same Julia version and
dependency versions for both projects. Run the commands from the repository root.
Use trusted Julia serialization files only.

```sh
export OPENBLAS_NUM_THREADS=1
D=benchmarks/matched
CACHE=benchmarks/cache
LARGE=benchmarks/cache/extended
julia --project=. --startup-file=no --threads=8 --gcthreads=1 "$D/large_inputs.jl" "$LARGE"
```

The generator starts monodromy at the seed of each problem. It disables symmetry,
conjugation and certification. It stops when one fiber has at least 10,000
solutions. It samples 10,000 indices without replacement. It saves the selected
starts in order, the parameters of that fiber and the target from the problem
builder. It checks that all starts are finite and that no two stored vectors
are exactly equal.

Parallel discovery order can change even with a fixed seed. Keep the six files
for all comparisons. To recover after an interrupted generation, supply only
the missing case names after the directory. Existing files are protected.

## Compare two revisions

Set MAIN and PR to two project directories with dependencies installed.
Set OUT to a new directory. The harness reads the original cache file names
and SHA-256 values from [the reference table](../log/matched_03d4867.tsv).
It ignores unrelated files. The two projects use the same system builders.

```sh
python3 "$D/extended.py" "$MAIN" "$PR" "$CACHE" "$LARGE" "$OUT"
python3 "$D/extended_summary.py" "$OUT"
julia --project="$PR" --startup-file=no --threads=1 "$D/check_extended.jl" "$OUT" "$LARGE" > "$OUT/checks.tsv"
```

The harness starts four Julia processes. Each project uses one and eight compute
threads. Each process uses one BLAS thread and one GC thread. Warm-up uses all
starts for each original case and the first 256 starts for each new case.
Only warm-up can run in parallel across processes. The order changes between
trials. Each timed call runs the interpreted `solve` with all starts and
`certify = :none`. Construction, input checks and output checks are outside the timer.

- `solve.tsv` contains all calls. Use only rows with `accepted = 1`. The default
  is three accepted calls per configuration. The harness repeats calls that
  include compilation. Set `--reps N` to change the trial count.
- `cases.tsv` gives the median of each measurement, input and endpoint hashes,
  and scalar instruction counts for evaluation and evaluation with the Jacobian.
- `summary.tsv` gives the geometric mean of the case ratios and the ratio of
  summed medians. A gain above one means the PR took less time. Scaling divides
  one-thread time by eight-thread time on the same revision.
- `checks.tsv` compares the status at each start index. For matching finite
  statuses it counts coordinate differences above
  `1e-8 * max(1, norm(x, Inf), norm(y, Inf))`. The check requires identical
  endpoint hashes across repeated calls in each configuration.
  On the six new problems it also reports the largest value of
  `norm(F, Inf) / max(1, opnorm(J, Inf) * max(1, norm(x, Inf)))`
  at starts and at finite endpoints. Small residuals do not prove
  distinctness, path identity or completeness.
