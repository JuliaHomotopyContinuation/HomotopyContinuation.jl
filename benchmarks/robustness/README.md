# Check regular path assignments

Use this benchmark to find a change of branch, a lost regular path or a change in work. It compares each result with the root that belongs to the original start. A count of distinct roots cannot detect a permutation.

See the [initial measurements on PR #764](results-605e4e87.md) and the [study of seven alternative tracking rules](probe-study.md).

## Quick check

Run the commands from the repository root. Use Julia 1.13.3 and the project manifest used for the reference. Only load trusted Julia serialization files.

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

[The small reference](golden.tsv) has 63 paths on twelve systems. Each system has an independent formula for the correct root at every point on the line. The tests regenerate path certificates, check the frozen inputs and roots and deliberately exchange roots. The Python check reports solver failures on revision `605e4e87`. The two last commands isolate a problem in direct tracking or at the endgame boundary.

On the original eight systems, direct tracking stops on ten paths that need solver recovery. Keep the results in `direct.tsv` to check the solver separately. To require direct tracking to complete every certified path, put the file in `results/track.tsv` and run the Python check again.

## Perturbation tests

The [framework](framework.jl) adapts the tests from [PR #788](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/pull/788/commits/24c9f845214e03adf7c182e517453962ec291fcd). Run it from the repository root. The full run can report known failures on both PRs. It writes the report before it returns exit code 1 for failed checks. An invalid suite name stops the run.

```sh
D=benchmarks/robustness
OUT="$(mktemp -d)"
julia --project=. --startup-file=no -t4 "$D/framework.jl" --only S13
julia --project=. --startup-file=no -t4 "$D/framework.jl" --out "$OUT/checks.tsv"
HC_BENCH_CACHE="$INPUTS/cache" julia --project=. --startup-file=no -t4 "$D/framework.jl" --only S11
```

| Suite | Test |
|---|---|
| S01, S02 | Change the initial step and the position of a narrow turn. |
| S03, S04 | Change equation and variable scales, mix equations and rotate coordinates. Compare determinant products with higher precision. |
| S05, S06 | Add independent variables. Change the number of folds, batch size, start order and segment boundary. |
| S07, S08 | Check close branch points and smaller gaps. Test the proposed step at exponents on both sides of 1.75. |
| S09 | Perturb the Fano and Steiner parameters. Compare with a stricter solve and reverse tracking. This measures consistency only. |
| S10 | Measure extra work on smooth paths. |
| S11 | Disable one rule at a time. This optional diagnostic prints errors and work. Disabled rules can cause expected failures. |
| S12 | Vary the trust region factor and Newton tolerance. |
| S13 | Check [four systems](phase_folds.jl) with analytic assignments and independent path certificates. Include the default solve, a strict round trip and seven and eight starts. |
| S14 | Test 83,664 scalar paths with known signs. Vary the center, equation multiplier, gap, crossing position and starting sign. |
| S15 | Check 18 certified examples where a nonlinear probe can give zero on two distinct branches. Compare direct tracking and the default solve. |

Use `--ablation` to include S11 in a full run. Its optional timing inputs are Katsura, cyclooctane, tritangents and Steiner. Use a trusted cache. The diagnostic reports missing inputs. Compare work only when the inputs agree.

A trial can contain many paths. The framework reports S14 separately because each trial in S14 contains one path. A jump counts a successful result outside the error tolerance for the assigned target. A failed step bound indicates a problem with the proposal. It does not show that the tracker accepted that step. The certified comparison above uses root enclosures for a stronger test.

The four new examples multiply an equation by a factor that cannot vanish on the real segment. Each root must keep its sign. The strict round trip can exchange both signs twice. Use `golden.tsv` and the saved path certificates to check these cases. No reference comes from the strict round trip.

## Keep the reference fixed

Generate the reference once on a trusted revision. Keep the directory, the input files, the exported index and the manifest together. Run the same scripts with `--project` set to the candidate source directory. Use a new results directory for each candidate. Do not regenerate the reference from the candidate.

1. `certify_paths` follows a square affine system along the exact directed line. A successful result contains enclosures at both ends. The reference keeps unsuccessful attempts and their stop reasons.
2. The reference key covers the equations, the parameter endpoints, all ordered start vectors and the selected indices. A change to the input or sample invalidates the comparison. The reference files contain the original path results. On reuse, the script checks their input keys and certifies the two endpoint roots again. It trusts the saved continuation proof.
3. For each certified reference, a new enclosure must lie inside the old uniqueness region or the old enclosure must lie inside the new uniqueness region. The script also checks that different starts and different targets in the reference have disjoint enclosures.
4. The candidate runs with a fixed linear path. The script disables automatic normalization, detours and tearing. It requests all reverse checks. In a solve with an endgame, the reverse check starts at the boundary. The script certifies the candidate root separately at the target. For the small examples it also requests full solver certification.
5. The comparison uses the original start index after each permutation. Identity requires enclosure inclusion. Disjoint root enclosures prove different roots. A reverse check or a small residual cannot prove a path assignment.

The reference certifies the continuation of the isolated root associated with each start. The check compares the reported target with that root. It cannot prove the route that the numerical tracker actually followed between the two points.

## Changes under test

Each trial changes one condition. The tests use the previous and next floating-point values of the initial step, a 1% decrease and increase, the next floating-point value of the endgame boundary, reversed start order and a single worker. Run with at least two Julia threads to include the worker comparison. The small examples also use prefixes of 1, 7, 8, 9, 15 and 16 starts when possible. The cubic example adds two adjacent initial steps found by bisection.

`track.jl` tests direct scalar tracking to the target. It uses both the strict defaults and the first-pass options with the full start-set scale. It has no automatic retry or endgame. `localize.jl` uses an additional certified path to the exact boundary on three diagnostic systems. It checks the first attempt, a scalar replay with the same scale, the reverse result and the final assignment.

## Certified reference for the 46 original systems

Use the [matched benchmark inputs](../matched/README.md). Set `INPUTS` to a directory with `cache/` for the original 40 cases and `large/` for the six additional cases. The benchmark uses the order in `benchmarks/log/extended_84c614a8.tsv`. The reference key checks the actual input data. The separate endgame tests in the routine benchmark check endpoint counts and certify finite regular roots. They do not extend the certified path reference.

```sh
D=benchmarks/robustness
OUT="$(mktemp -d)"
julia --project=. --startup-file=no -t8 "$D/generate.jl" "$OUT/reference" "$INPUTS" 64 4096
julia --project=. --startup-file=no -t1 "$D/export.jl" "$OUT/reference" "$INPUTS" 64 > "$OUT/index.tsv"
julia --project=. --startup-file=no -t8 "$D/compare.jl" "$OUT/reference" "$OUT/results" "$INPUTS" 64
julia --project=. --startup-file=no -t1 "$D/track.jl" "$OUT/reference" "$INPUTS" 64 > "$OUT/results/track.tsv"
python3 "$D/check.py" "$OUT/index.tsv" "$OUT/results"
```

Check repeatability in a separate process. Keep the system, starts, options, random seed and worker count fixed. Compare the work counts before you attribute a change to the algorithm.

```sh
julia --project=. --startup-file=no -t8 "$D/compare.jl" --repeat "$OUT/reference" "$OUT/repeat" "$INPUTS" 64
python3 "$D/check.py" --repeat "$OUT/index.tsv" "$OUT/repeat"
```

The example selects up to 64 evenly spaced start indices per system before the candidate runs. It limits each attempt to 4,096 certified steps. For a larger reference, use a new directory and increase these two numbers. A sample size of 10000 covers all starts in this input set. Certification can take much longer than the ordinary solve.

The solver runs on every start in each trial. The script checks status, movement and work for every start. Only selected paths with a successful reference have an independent assignment check. `track.jl` runs only on those paths. The RC circuit instance normally uses two stages. Its straight-line results apply only to the fixed route used here.

## Read the results

- `systems.tsv` gives counts by trial. A negative `distinct_certified` means that the solver did not run its own endpoint certification. The benchmark still checks the paths with a reference.
- `paths.tsv` gives the original index, status and work for each selected path. It also lists unsampled paths with a change of status or large movement. `no_reference` counts these rows and the selected paths without a proof. It excludes unsampled, unchanged paths.
- `match` and `wrong_root` require certified root comparisons. `lost_regular` means that the candidate did not return a regular endpoint for a certified regular path. `unproven` means that point certification failed. `unresolved` means that neither identity nor separation was proved.
- `inaccurate` means that the scaled distance from the reported point to its independently refined center exceeds `1e-8`. The scale is the maximum of one and the two infinity norms. The same threshold flags movement relative to the base run. Only the certified enclosures can establish identity.
- `work_changed` counts changes to accepted steps, rejected steps, total tracking cost, endgame steps or retry stage. Changes to work alone do not fail the comparison.

The checker returns exit code 1 for an assignment error, a lost path, an inconclusive candidate check, a changed status or a large displacement. It also rejects incomplete records. Treat a path without a reference as an open coverage gap. Increase the proof budget or investigate that path separately. Keep root counts, proof coverage and work changes separate when comparing revisions.
