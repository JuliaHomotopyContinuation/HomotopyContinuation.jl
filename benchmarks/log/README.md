# Results of the benchmarks

This directory contains the results of our measurements. When a change affects path tracking, the benchmarks are run again and the results are added here, such that one can see how the running time and the number of failed paths have changed over time.

## Workflow

1. Commit the change.
2. Once for every computer, or when the collection of systems has changed, compute the [reference data](#reference-data):
   `julia --project=benchmarks/reference benchmarks/reference/reference.jl`
3. Run the benchmark without uncommitted changes:
   `julia --project=benchmarks benchmarks/harness/run.jl <label> [interpreted]`
   To test whether the tracker depends on the scaling, run it a second time with `scaled` as third argument. Then, every system is tracked in the form G(y) = c .* F(D y), where the entries of c and of the diagonal matrix D are fixed random numbers in 10^U(-3, 3). The names of the systems get the suffix `~scaled` and the files the suffix `_scaled`. The endpoints are transformed back to the original coordinates, so that they can be certified and compared as before.
4. Certify the endpoints, and also the reference endpoints, with the release that computed the reference data:
   `julia --threads=auto --project=benchmarks/reference benchmarks/reference/certify.jl <commit>_<label>_<mode>`
5. Add an entry to `CHANGELOG.md`, and commit it together with `runs.tsv` and the new file with the results.

If there are uncommitted changes in `src/` or `benchmarks/harness/`, the commit is called `<sha>-dirty`. Such rows should not be added to the repository.

## Matched set solves

The [comparison of two revisions](../matched/README.md) uses the original 40 cases, six large homotopies and three sets of start solutions for each of the 23 endgame systems. Two revisions are measured with one and with eight threads. The option `--suite legacy` selects the first 46 cases, and `--suite acsv` a system with many divergent paths.

With `benchmarks/harness/solve.jl LABEL [interpreted] [scaled]` the function `solve` is run for a single revision, including the certification.

The files `matched_<commit>.tsv` contain the results of an earlier version of this comparison with the 40 original cases. There, each process used one Julia thread and one BLAS thread. The construction of the system, the preparation of the solver, the first run (which includes compilation) and three further runs were timed separately. The endpoints, including singular ones, were certified afterwards by a separate process. This time is given in its own column. Solutions for which the linear algebra failed because of an exactly singular matrix are counted as not certified.

## Files

- `runs.tsv`: one row for every system and every run. The columns are:
  - description of the run: `date`, `commit`, `label`, `mode`, `julia`, `cpu`, `threads`, `system`, `paths`
  - results: `success`, the numbers of failed paths `step_size_too_small`, `max_steps`, `nonfinite`, and `duplicates`, which is the number of endpoints that are equal to an earlier endpoint. This indicates that the tracker jumped from one path to another. Furthermore, `mismatch_hc` is the number of paths with an endpoint different from the reference, and `hc_success` is the number of successful paths in the reference.
  - work: `accepted`, `rejected`, `factorizations`, `solves` (sums over all paths), `total_s`, `median_us`, `p90_us` (time per path), and the reference values `hc_accepted`, `hc_median_us`
  - `results_file`: the file in `benchmarks/results/` with the results for each path
- `../results/<commit>_<label>_<mode>.tsv`: one row for every path. It contains the status, the number of steps, the time, the last value of `t` and `accuracy`, which is the norm of the last Newton update. The latter is also given for failed paths. The next columns contain status, steps and time of the same path in the reference.
- `certification.tsv`: one row for every run, system and origin of the endpoints. The origin is `wndr` for the endpoints of the run, `hc` for the reference endpoints and `monodromy` for the start solutions. The columns are the number `success` of endpoints, the number of `certified` and of `distinct_certified` solutions, and the same for real solutions (`real_certified`, `distinct_real_certified`).
- `CHANGELOG.md`: for every commit, what was changed and how the results changed.

## Paired numerical solves

The following experiment compares different options for the linear algebra and the endgame. It can be repeated by

```sh
julia --startup-file=no -t1 --project=benchmarks benchmarks/matched/numerical.jl
```

To use only some of the cases, pass their names as arguments.

The file `numerical_241459b.tsv` contains the results for two configurations that were run in the same process. Both use the same start solutions in the same order, the interpreter, one Julia thread, one BLAS thread, `workers=1` and `certify=:full`. Here, `base` uses dense linear algebra and `EndgameOptions(boundary_forcing=false)`. The configuration `boundary` uses Schur complements and `EndgameOptions(boundary_forcing=true)`. These are the default options now. The script selects the linear algebra by the environment variable `HC_SCHUR`. The rows with `pair=0` belong to a first run for compilation and are not used. In pairs 1 and 2 the order of the two configurations is different. The columns `seconds` and `cpu` contain the time for the whole call of `solve`. To compare the configurations for one scaling, add the times of the 40 cases for each configuration and each pair, and divide the two mean values. For both scalings together, the times are added before they are divided.

The file `numerical_screens_29be2e9.tsv` contains the results of an experiment with four configurations in separate processes. They are `base` (dense linear algebra), `boundary` (as above), `finish` (Schur complement and larger steps at the end of the path) and `both` (all of these). For the last two configurations some endpoints were no longer confirmed. The times in this file can't be compared with the times in the other files, because other programs were running at the same time.

In `numerical_ladder_a983c43.tsv` the comparison was repeated in separate processes, where also the CPU time was measured and the order of the configurations changed. Here, `schur` uses only the structure of the matrices in the LU factorization, and `optimistic` is `boundary` with up to six attempts to finish regular paths earlier. The latter is not used in the package. Between `base` and `boundary` the time decreased from 69.92 to 47.63 seconds for the original systems and from 74.50 to 51.85 seconds for the scaled systems.

Note that `benchmarks/harness/solve.jl` uses `certify=:mild`, so that its times can't be compared with those in this section.

## Reference data

The start solutions and the reference endpoints were computed with release 2.22.4 of this package, which is fixed in the environment `benchmarks/reference`. In this way, they do not depend on the revision that is tested. The script `benchmarks/reference/reference.jl` chooses random complex parameters p₀ and p₁ with a fixed seed, solves the system for p₀ and tracks the solutions to p₁ with one thread. The times in the reference belong to the computer on which the reference was computed.

For the following systems all solutions for p₀ were computed by monodromy with `benchmarks/reference/solution_sets.jl`: four-bar linkages (8652 solutions), lines on quintic threefolds (2875), Steiner's conics (3264) and tritangents (720). It was certified by `certify.jl --solsets` that these are distinct solutions, and their number is equal to the known number of solutions. For each of them the same start solutions are also tracked to three more random parameters p₁, which have the seeds 1, 2 and 3. These cases are called `<name>_g1` to `<name>_g3`.

In `steiner_conics_real` the solutions are tracked to five real conics for which all 3264 solutions are real. The cases `steiner_conics_real_g<k>` have the same target but start from the target of `steiner_conics_g<k>`. There, the reference has 3264 distinct endpoints.
