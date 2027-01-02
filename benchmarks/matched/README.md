# Comparison of two revisions

This benchmark compares two revisions of HomotopyContinuation.jl. Both revisions track the same paths, and `solve` is called with the same start solutions and parameters. By default there are 69 systems with 115 sets of start solutions, and 145,654 paths are tracked for each revision and each number of threads. The measured time includes the endgame.

| `--suite` | Systems | Sets of start solutions | Paths |
|---|---:|---:|---:|
| `routine` (default) | 69 | 115 | 145,654 |
| `legacy` | 46 | 46 | 140,875 |
| `endgame` | 23 | 69 | 4,779 |
| `acsv` (separate) | 1 | 3 | 9,828 |

For the [endgame cases](endgame_cases.tsv) there are three sets of generic start solutions (`v0`, `v1`, `v2`) for every target. The table contains the expected number of paths of each kind for one set of start solutions. In 11 of the systems all paths diverge. Seven systems have paths of both kinds. In total these 18 systems have 3,786 paths to infinity, and the seven mixed systems also have 261 paths to finite singular solutions. The remaining five systems have 321 finite regular endpoints. They test whether large solutions are confused with paths to infinity. The system ACSV alone has 9,531 paths to infinity. It is measured separately, since otherwise it would dominate the total time.

The suite `legacy` consists of the original 40 cases and of six cases from [the large monodromy suite](../large_scale/README.md). Each of the six large cases uses 10,000 start solutions in a fixed order.

| System | Variables | Parameters | Description |
| --- | ---: | ---: | --- |
| `matmul_secant_sigma5` | 50 | 50 | Rank-5 decomposition on a linear slice of 3 × 4 × 5 tensors |
| `secant_sigma6_3_4_6` | 66 | 66 | Rank-6 decomposition on a linear slice of 3 × 4 × 6 tensors |
| `tensor_singular_tuples_6_8_13` | 27 | 624 | Singular vector tuples of a 6 × 8 × 13 tensor |
| `so7_orthogonal_group` | 49 | 21 | Quadratic constraints and a dense linear slice |
| `cc_lih_ccs_4_8` | 17 | 1,054 | Coupled cluster equations with many determinant terms |
| `cyclic11` | 11 | 112 | Cyclic products up to degree 11 |

## Results from 20 December 2026

The [times and hashes](../log/extended_84c614a8.tsv) compare the main branch at `3204b48c` with PR #762 at `84c614a8` on an Apple M4 Max with Julia 1.13.3. For every case the median of three runs was taken. The table shows the sums of these medians in seconds. The gain is the time of the main branch divided by the time of the PR, once as geometric mean over the cases and once for the sums.

| Cases | Main 1 | PR 1 | Gain 1 (geomean / sum) | Main 8 | PR 8 | Gain 8 (geomean / sum) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 40 | 27.134 | 18.677 | 1.380× / 1.453× | 5.463 | 3.158 | 1.366× / 1.730× |
| New 6 | 128.562 | 56.491 | 2.184× / 2.276× | 17.968 | 8.105 | 2.173× / 2.217× |
| All 46 | 155.696 | 75.168 | 1.465× / 2.071× | 23.431 | 11.264 | 1.452× / 2.080× |

Here, 1 and 8 are the numbers of threads. In each of the six new cases there were 10,000 regular endpoints, which were certified to be distinct by release 2.24.1 of this package. The status of all 140,875 paths was the same for both revisions, and the endpoints with one and with eight threads were equal. The certification is not included in the times.

For `fano_quintic_lines_g1` the two revisions used different homotopies. Before the computation, 32 paths are tracked to decide whether the variables are normalized. Because of a rounding error in the last digit, two instead of one of these paths needed extended precision, and the PR chose the normalization `:geometric`. The result were the same 2,875 distinct solutions.

The order of the cases should not be changed. The original cases are sorted by the size of the file and then by name, the six large cases are sorted by name, and the endgame cases follow in the order of the table. The reason is that Cyclic 11 and the tensor systems use the same names for their variables. If Cyclic 11 is constructed first, then the internal order of the variables is different. For instance, the program for evaluating the rank-5 system and its Jacobian had 6,721 instructions in this benchmark and 8,611 instructions when this system was constructed first in a new process.

## Prepare the input

The input is computed once and then used for both revisions. We need Julia 1.13.3 and Python 3.9 or later, and both projects should use the same versions of Julia and of all dependencies. The commands are run from the root of the repository. Note that files that were written by the Julia module `Serialization` should only be opened if they come from a source you trust.

```sh
export OPENBLAS_NUM_THREADS=1
D=benchmarks/matched
CACHE=benchmarks/cache
LARGE=benchmarks/cache/extended
julia --project=. --startup-file=no --threads=8 --gcthreads=1 "$D/large_inputs.jl" "$LARGE"
julia --project=benchmarks/reference --startup-file=no --threads=8 benchmarks/reference/tier_c_multistart.jl \
    $(awk 'NR > 1 {print $1}' "$D/endgame_cases.tsv")
```

The second script computes the start solutions for the endgame cases in the environment `benchmarks/reference`, which uses a [fixed release](../log/README.md#reference-data). The three sets for a system are stored together in `$CACHE/tier_c_multistart`. If they are stored in another directory, use the option `--tier-c DIR` of `extended.py`. The hash of each file, and the order of the start solutions and parameters, are checked.

The start solutions of the large cases are computed by monodromy with the seed that is given for each problem, without symmetries, conjugation and certification. The computation stops when there are at least 10,000 solutions for one parameter. From these, 10,000 are chosen at random without repetition. The file contains the chosen solutions in their order, the parameter and the target parameter. It is checked that all entries are finite and that no two of the vectors are equal.

With several threads, the order in which solutions are found can change even if the seed is fixed. Therefore, the same six files must be used for all comparisons. If the computation was interrupted, pass the names of the missing cases after the directory. Existing files are not overwritten.

## Compare two revisions

Let `MAIN` and `PR` be the directories of two projects whose dependencies are installed, and let `OUT` be a new directory. The names and the SHA-256 values of the original files are read from [this table](../log/matched_03d4867.tsv). Other files in the directory are ignored. Both projects use the same functions for constructing the systems.

```sh
python3 "$D/extended.py" "$MAIN" "$PR" "$CACHE" "$LARGE" "$OUT"
python3 "$D/extended_summary.py" "$OUT"
julia --project="$PR" --startup-file=no --threads=1 "$D/check_extended.jl" "$OUT" "$LARGE" > "$OUT/checks.tsv"
```

Four Julia processes are started, one for each project with one and with eight threads. Each of them uses one thread for BLAS and one for the garbage collection. Before the measurements the functions are compiled by solving each case once, where only the first 256 start solutions are used for the six large cases. At this stage the processes can run at the same time. Afterwards, only one process computes at a time, and their order changes between the runs. In each run `solve` is called with all start solutions and `certify = :none`. The time for constructing the system and for checking input and output is not included.

The results are stored in the following files.

- `solve.tsv` contains all runs. Only the rows with `accepted = 1` should be used. By default, there are three such runs for each configuration. A run is repeated if something was compiled during the run. The number of runs can be changed by `--reps N`.
- `cases.tsv` contains the median of each measurement, the hashes of input and endpoints, and the number of instructions for evaluating the system with and without its Jacobian. It also contains the method for the normalization, the number of unconfirmed paths, and the number of steps in the endgame, in total and for the paths to infinity. If the normalization is different, a start solution can be connected to a different endpoint.
- `summary.tsv` contains the geometric mean of the ratios and the ratio of the sums. A number greater than one means that the PR was faster. The scaling is the time with one thread divided by the time with eight threads for the same revision.
- `checks.tsv` compares the status for every start solution. If both endpoints are finite and have the same status, the differences greater than `1e-8 * max(1, norm(x, Inf), norm(y, Inf))` are counted. In each configuration the hashes of the endpoints must be equal for all runs.
  For each set of start solutions of the endgame cases, the number of regular and singular solutions and of paths to infinity must be as expected, for the PR with one and with eight threads. The distinct regular solutions are also certified. This does not prove which start solution is connected to which endpoint, or that a path diverges.
  For the six large problems, the maximum of `norm(F, Inf) / max(1, opnorm(J, Inf) * max(1, norm(x, Inf)))` over the start solutions and the finite endpoints is reported, too.
