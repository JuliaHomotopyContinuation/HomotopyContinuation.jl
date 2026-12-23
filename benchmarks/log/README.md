# Progress log

Every change that can affect tracking is measured with the harness and recorded here, so
that performance and robustness can be plotted over the project's history.

## Workflow

1. Commit the change.
2. Once per machine, or when the system set changes, build the HC.jl reference caches:
   `julia --project=benchmarks/hc benchmarks/hc/reference.jl`
3. Run the harness on the clean commit:
   `julia --project=benchmarks benchmarks/harness/run.jl <label> [interpreted|compiled]`
   and, for scaling invariance, again with a third argument `scaled`: every system is
   tracked as G(y) = c .* F(D y) with fixed random cᵢ, dⱼ ∈ 10^U(-3, 3), applied around
   the unchanged program (inputs times d, outputs times c); rows get the
   system suffix `~scaled`, files the suffix `_scaled`. Endpoints are mapped back to the
   original coordinates, so certification and the HC.jl comparison work unchanged.
4. Certify the endpoints (Wndr's and HC.jl's) with HC.jl's interval certification:
   `julia --threads=auto --project=benchmarks/hc benchmarks/hc/certify.jl <commit>_<label>_<mode>`
5. Add an entry to `CHANGELOG.md` and commit `runs.tsv`, the new results file and the entry.

Runs from a worktree with uncommitted changes under `src/` or `benchmarks/harness/` get
the commit `<sha>-dirty`; don't commit those rows.

## Matched set solves

The [extended benchmark](../matched/README.md) runs 40 reference cases,
six large homotopies and three sets of starts for each of 23 endgame systems.
It measures two revisions with one and eight compute threads. Use
`--suite legacy` for the original 46 cases and `--suite acsv` for the large
divergence test.

`benchmarks/harness/solve.jl LABEL [interpreted|compiled|hybrid] [scaled]` runs Wndr's
set solve, including bulk certification. `hybrid` compiles only the Float64 joint
residual/Jacobian; Taylor, extended precision and certification stay interpreted.
It is a benchmark option, not the package default. The historical HC tracking times in the cache
measure a different operation. To compare set solves, run the following from the root,
sequentially on an idle machine with the reference cache and both manifests installed:

```sh
export REV=$(git rev-parse HEAD) OUT="$PWD/.amp/in/matched"
for mode in hc-none wndr-interpreted hc-all wndr-compiled; do
    bash benchmarks/matched/run.sh "$mode" || break
done
bash benchmarks/matched/run.sh certify hc-none wndr-interpreted hc-all wndr-compiled
python3 benchmarks/matched/summary.py "$OUT/$REV/data"
```

The launcher freezes the selected revision and reuses completed rows. Use a fresh `OUT`
for independent repeats; `ONLY` filters scenario names by regex. Each mode uses one Julia
and one BLAS thread, the original cached system, parameters and ordered starts. Both
packages retain their own set-level algorithms. Wndr disables only the **bulk** certificate;
internal classification may still use certification. HC uses a prepared explicit linear
parameter homotopy. The common external HC verifier considers finite regular and singular
candidates; an exactly singular LAPACK failure is isolated and counted as uncertified.

Separate symbolic construction, solver setup, first full-set solve (including deferred
compilation) and three warmed full-set solve times. Verification is timed separately, not
included in a synthetic end-to-end timing. Result hashes bind each repetition to the
verified endpoints. `scenario_summary.tsv` includes raw warm repeat times and distinct
certificates. Compare only matched scenario sets. Compiled Wndr uses the compiled tracker
at all precisions, but its interval certifier is interpreted and its generated Taylor
passes do not reuse the incremental interpreter tape.

## Files

- `runs.tsv`: one row per system per run, appended. Columns:
  - identity: `date`, `commit`, `label`, `mode` (interpreted/compiled), `julia`, `cpu`,
    `threads`, `system`, `paths`
  - robustness: `success`, `step_size_too_small`, `max_steps`, `nonfinite` (failure
    counts by status), `duplicates` (successful endpoints equal to an earlier one: a
    sign of path jumping), `mismatch_hc` (paths both trackers finished but with different
    endpoints), `hc_success`
  - cost: `accepted`, `rejected`, `factorizations`, `solves` (totals over all paths),
    `total_s`, `median_us`, `p90_us` (wall time per path), `hc_accepted`, `hc_median_us`
  - `results_file`: per-path file in `benchmarks/results/`
- `../results/<commit>_<label>_<mode>.tsv`: one row per path (status, steps, time, final
  `t`, `accuracy` = last weighted Newton update, also for failed paths), with HC.jl's status,
  steps and time for the same path alongside.
- `certification.tsv`: one row per run, system and tracker (`wndr`, `hc`, or `monodromy`
  for the solution sets): `success` endpoints, how many are `certified` solutions,
  `distinct_certified` (distinct certified solutions: the robust count of solutions found),
  `real_certified`, `distinct_real_certified`.
- `CHANGELOG.md`: what each logged commit changed and what it did to the numbers.

## Paired numerical solves

Reproduce with `julia --startup-file=no -t1 --project=benchmarks benchmarks/matched/numerical.jl`.
Optional arguments are exact cache scenario names for shorter runs.

`numerical_241459b.tsv` measures the public opt-in profile in one process. Both arms
use the same ordered start set, interpreted evaluator, Julia/BLAS thread count (one),
`workers=1` and `certify=:full`. `base` uses the defaults; `boundary` enables both
`WNDR_SCHUR=1` and `EndgameOptions(boundary_forcing=true)`. `pair=0` is a full warm-up,
excluded from reported times. Pairs 1 and 2 run the arms in opposite orders. `seconds`
and `cpu` cover the entire `solve` call, not compilation warm-up, explicit pre-run GC,
case construction, correctness comparisons or later external HC verification. To
score a scale, sum the 40 solve times per arm and pair; divide the two arms' means.
For a combined speedup, sum elapsed times across scales before dividing.

`numerical_screens_29be2e9.tsv` is a separate four-arm run in isolated Julia processes:
`base` = dense, `boundary` = Schur plus scoped forcing, `finish` = Schur plus larger
finish/confirmation steps, `both` = all three. The last two lost confirmation evidence.
Do not compare absolute seconds between TSVs; concurrent load differed.

`numerical_ladder_a983c43.tsv` repeats the comparison in separate frozen processes
with CPU timing and a rotating first arm. `schur` is structural LU alone; `optimistic`
adds the rejected six-attempt regular finish to `boundary`. Dense → boundary again
took 69.92 → 47.63 s plain and 74.50 → 51.85 s scaled.

For the stock robustness harness (which uses `certify=:mild` and external HC, not
the paired timing protocol), set `WNDR_SCHUR=1 WNDR_BOUNDARY_FORCING=1` before running
`benchmarks/harness/solve.jl`. The latter environment variable is a harness switch;
application code uses the Julia keyword shown above.

## Reference setup

Hard systems (four-bar 8652, Fano quintic 2875, Steiner 3264, tritangents 720) start from
full solution sets computed with HC.jl monodromy (`benchmarks/hc/solution_sets.jl`); each
set is certified complete and distinct (`certify.jl --solsets`). Scenario
`steiner_conics_real` tracks the generic Steiner set to the real five-conic configuration
of HC.jl's certification test, which has 3264 real solutions. Each hard system also has
`<name>_g1`..`_g3`: the same start set tracked to three more random complex targets
(p₁ seeded 1, 2, 3). `steiner_conics_real_g<k>` tracks from the target of
`steiner_conics_g<k>` (HC.jl's endpoints there, all 3264 successful and distinct) to the
real five-conic configuration.

Start solutions and HC.jl reference runs: HC.jl 2.22.4, `compile = :all`, single thread,
seeded random complex parameters p₀ → p₁ (`benchmarks/hc/reference.jl`). HC.jl timings
come from the run that built the cache, so compare them only on the same machine.
