# Does every path end at the correct solution?

If two paths come close to each other, the tracker can jump from one path to the other. In this case the set of endpoints can still be correct, and one does not notice the error by counting the distinct solutions. Therefore, in this benchmark every endpoint is compared with the solution that belongs to its start solution. In this way we also find regular paths that were lost, and changes in the number of steps.

See also the [first measurements for PR #764](results-605e4e87.md) and a [study of seven other criteria for accepting a step](probe-study.md).

## Small systems

Run the following commands from the root of the repository. Use Julia 1.13.3 and the same manifest as for the reference. Files that were written by the Julia module `Serialization` should only be opened if they come from a source you trust.

```sh
D=benchmarks/robustness
OUT="$(mktemp -d)"
julia --project=. --startup-file=no -t4 "$D/runtests.jl"
julia --project=. --startup-file=no -t4 "$D/generate.jl" "$OUT/reference"
julia --project=. --startup-file=no -t4 "$D/compare.jl" "$OUT/reference" "$OUT/results"
python3 "$D/check.py" "$D/golden.tsv" "$OUT/results"
julia --project=. --startup-file=no -t1 "$D/track.jl" "$OUT/reference" > "$OUT/direct.tsv"
julia --project=. --startup-file=no -t4 "$D/localize.jl" "$OUT/reference" > "$OUT/boundary.tsv"
```

The [reference](golden.tsv) consists of 63 paths for twelve systems. For each system there is a formula for the correct solution at every point of the path. The tests compute the certificates for the paths again, compare the input and the solutions, and check that exchanged solutions are detected. For the revision `605e4e87` the script `check.py` reports errors. The last two commands show whether an error occurs in path tracking or at the beginning of the endgame.

For the first eight systems there are ten paths for which the tracker stops and `solve` has to track the path again with other options. By keeping `direct.tsv` in a separate file only the final result of `solve` is checked. To require that the tracker succeeds for every certified path, store the file as `results/track.tsv` and run `check.py` again.

## Perturbations

The script [framework.jl](framework.jl) contains the tests from [PR #788](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/pull/788/commits/24c9f845214e03adf7c182e517453962ec291fcd). For both PRs there are known errors in the complete run. In this case the results are still written, and the exit code is 1. If the name of a suite is not valid, the script stops.

```sh
D=benchmarks/robustness
OUT="$(mktemp -d)"
julia --project=. --startup-file=no -t4 "$D/framework.jl" --only S13
julia --project=. --startup-file=no -t4 "$D/framework.jl" --out "$OUT/checks.tsv"
HC_BENCH_CACHE="$INPUTS/cache" julia --project=. --startup-file=no -t4 "$D/framework.jl" --only S11
```

| Suite | Test |
|---|---|
| S01, S02 | The initial step and the position of a narrow turn are changed. |
| S03, S04 | Equations and variables are scaled, equations are replaced by linear combinations, and the coordinates are rotated. The products in the determinants are compared with a higher precision. |
| S05, S06 | Further variables are added. The number of turns, the size of the batch, the order of the start solutions and the end of the segment are changed. |
| S07, S08 | Branch points that are close to the path, and smaller distances between the paths. The proposed step is tested for exponents on both sides of 1.75. |
| S09 | The parameters for the Fano and the Steiner problem are changed. The results are compared with stricter options and with tracking backwards, which only shows whether they are consistent. |
| S10 | The additional work for smooth paths. |
| S11 | One criterion is switched off at a time, and the errors and the work are printed. Here, errors are expected. This suite is optional. |
| S12 | The factor for the trust region and the tolerance in Newton's method are changed. |
| S13 | [Four systems](phase_folds.jl) with a formula for the solutions and with certified paths. They are solved with default options, with strict options forth and back, and with seven and eight start solutions. |
| S14 | 83,664 single paths for which the sign of the solution is known. The center, the factor of the equation, the distance, the position of the crossing and the sign of the start solution are changed. |
| S15 | 18 certified examples in which a nonlinear test can be zero on two different branches. The tracker and `solve` with default options are compared. |

With `--ablation` the suite S11 is included in the complete run. It can also measure the time for Katsura, cyclooctane, tritangents and Steiner if these files are in the cache. If a file is missing, this is reported. The work should only be compared for the same input.

One trial can consist of many paths, but in S14 every trial is a single path. For this reason S14 is reported separately. A jump is a successful path whose endpoint is not within the tolerance of the correct solution. If a bound for the step size is violated, then the proposed step was too large, which does not mean that the tracker has accepted it. The comparison with certified solutions above is a stronger test.

In the systems of S13 an equation is multiplied by a factor that is nonzero on the real segment, and the sign of each solution does not change. When tracking forth and back, both signs can be exchanged twice, so that the error is not detected. Hence, one should use `golden.tsv` and the certified paths for these systems. They were not computed by tracking forth and back.

## The reference

The reference is computed once with a revision that is known to be correct. The directory, the input, the exported index and the manifest should be stored together. Then, the same scripts are run for other revisions by choosing another directory for `--project`. For each of them use a new directory for the results. The reference should not be computed again with the revision that is tested.

1. The function `certify_paths` follows the solutions of a square affine system along the line. If it is successful, there are certified enclosures for both endpoints. Paths that could not be certified are stored together with the reason.
2. The reference belongs to fixed equations, parameters, start solutions (in their order) and indices. If one of them changes, the comparison is not valid. When a reference is used again, the script compares the input and certifies both endpoints once more. The stored certificate for the path itself is not computed again.
3. Two enclosures describe the same solution if one of them lies in the region of uniqueness of the other. This is tested for every certified path. It is also checked that the enclosures for different start solutions, and for different endpoints, are disjoint.
4. The tested revision uses a fixed straight line. Automatic normalization, detours and tearing are switched off, and every path is tracked backwards, too. If there is an endgame, this begins where the endgame starts. The endpoint is certified by the script. For the small systems it is also certified by `solve`.
5. The endpoints are compared with the help of the index of the start solution. Two endpoints are equal if one enclosure is contained in the other, and different if the enclosures are disjoint. Tracking backwards or a small residual is not sufficient to prove this.

This certifies the endpoint of the exact path for each start solution, and we compare it with the computed endpoint. It does not show which way the numerical tracker has taken between the two points.

## What is changed

In each trial a single option is changed. We use the floating-point numbers before and after the initial step size, an initial step that is 1% smaller or larger, the next floating-point number for the beginning of the endgame, the reversed order of the start solutions, and one instead of several threads. For the last test Julia must be started with at least two threads. For the small systems the first 1, 7, 8, 9, 15 and 16 start solutions are also tracked separately, if there are enough of them. For the cubic system there are two more initial step sizes, which are neighboring floating-point numbers and were found by bisection.

The script `track.jl` tests the tracker without the endgame and without tracking failed paths again. It uses the strict default options and the options for the first pass of `solve` with the scaling for all start solutions. The script `localize.jl` certifies, for three of the systems, the path to the beginning of the endgame. It checks the first attempt, the same path with the scalar tracker and the same scaling, the path backwards, and the final result.

## The 46 systems of the matched benchmark

Here, we use the [input of the matched benchmark](../matched/README.md). Let `INPUTS` be a directory with the subdirectories `cache/` for the original 40 cases and `large/` for the six large cases. The order of the systems is the one in `benchmarks/log/extended_84c614a8.tsv`. The input is compared with the reference. The endgame cases of the matched benchmark are not part of this reference. For them, the numbers of endpoints are checked and the finite regular solutions are certified.

```sh
D=benchmarks/robustness
OUT="$(mktemp -d)"
julia --project=. --startup-file=no -t8 "$D/generate.jl" "$OUT/reference" "$INPUTS" 64 4096
julia --project=. --startup-file=no -t1 "$D/export.jl" "$OUT/reference" "$INPUTS" 64 > "$OUT/index.tsv"
julia --project=. --startup-file=no -t8 "$D/compare.jl" "$OUT/reference" "$OUT/results" "$INPUTS" 64
julia --project=. --startup-file=no -t1 "$D/track.jl" "$OUT/reference" "$INPUTS" 64 > "$OUT/results/track.tsv"
python3 "$D/check.py" "$OUT/index.tsv" "$OUT/results"
```

To see whether the results are reproducible, repeat the computation in a new process with the same system, start solutions, options, seed and number of threads. If the number of steps already changes here, then a change in another comparison is not necessarily caused by the algorithm.

```sh
julia --project=. --startup-file=no -t8 "$D/compare.jl" --repeat "$OUT/reference" "$OUT/repeat" "$INPUTS" 64
python3 "$D/check.py" --repeat "$OUT/index.tsv" "$OUT/repeat"
```

In this example up to 64 start solutions with evenly spaced indices are chosen for each system, and there are at most 4,096 certified steps for each path. To get a larger reference, use a new directory and increase the two numbers. With 10000 all start solutions of these systems are used. Note that certified tracking can take much longer than `solve`.

In each trial `solve` is called with all start solutions. The status, the distance to the earlier endpoint and the work are compared for all of them, but the correct endpoint is only known for the chosen paths that could be certified. The script `track.jl` only tracks these. For the RC circuit, `solve` normally uses a path with two segments. The results for this system are only valid for the straight line that is used here.

## Results

- `systems.tsv` contains the numbers for each trial. If `distinct_certified` is negative, the endpoints were not certified by `solve`. They are still compared with the reference.
- `paths.tsv` contains the index, the status and the work for each chosen path. Other paths are listed if their status has changed or if the endpoint has moved. `no_reference` is the number of these paths together with the chosen paths that could not be certified. Other paths without changes are not counted.
- `match` and `wrong_root` are based on certified solutions. `lost_regular` means that there is no regular endpoint for a certified regular path. `unproven` means that the endpoint could not be certified, and `unresolved` that it could not be decided whether the two solutions are equal.
- `inaccurate` means that the distance from the endpoint to its refined solution is larger than `1e-8`, divided by the maximum of one and the two maximum norms. The same bound is used for the distance to the endpoint in the first run.
- `work_changed` is the number of paths for which the number of accepted or rejected steps, the cost, the number of steps in the endgame or the number of attempts has changed. This is not an error.

The exit code of `check.py` is 1 if there is a wrong endpoint, a lost path, an endpoint that could not be checked, a different status or a large distance, or if the files are not complete. For paths without a reference nothing is known. They can be certified with more steps or studied separately. When two revisions are compared, one should distinguish the number of solutions, the number of certified paths and the work.
