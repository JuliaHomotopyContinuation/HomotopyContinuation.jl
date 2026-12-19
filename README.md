# HomotopyContinuation.jl

Homotopy continuation in Julia: path tracking with a Float64 → double-double → quad-double
precision ladder, an endgame for singular and diverging paths, and a set-level `solve`
that retracks conflicts, certifies the endpoints and reports a complete, distinct solution
set. Version 3 rebuilds the numerical continuation, endgame, certification, and monodromy engines from scratch.

## Start with a solver script

```julia
using HomotopyContinuation
@var x
F = System([x^2 - 4], [x])
R = solve(F; show_progress = false)
sort(only.(real_solutions(R)))  # [-2.0, 2.0]
```

Most HomotopyContinuation.jl v2 scripts run directly with `using HomotopyContinuation`.
If a script depends on v2 defaults for projective coordinates, singular
root counts or witness sets, use `import HomotopyContinuation` and `using HomotopyContinuation.HCCompat`.
The [migration guide](docs/hc-migration.md) lists the differences.

## Browser solver

The [WebAssembly build](wasm/README.md) solves polynomial systems offline.
The browser parses the equations and prepares HomotopyContinuation's interpreter. Run
`make -C wasm float64` (fast Float64 build) or `make -C wasm adaptive`
(double-double/quad-double tracking and `DDDisk` certification for ill-conditioned
roots) and open `wasm/build/<profile>/index.html` offline.
The [library interface](wasm/PACKAGE.md) also supports reusable parameter
homotopies, affine slices, numerical deflation and witness sets for
affine complete intersections.

## Default numerical profile

Two settings are on by default:

- **Structural Schur LU**: disjoint pairs of local unknowns are detected from the
  Jacobian's symbolic sparsity and eliminated before the global block is factored.
  Unsupported layouts and unusable pivots fall back to dense LU. `HC_SCHUR=0` forces
  dense LU.
- **`EndgameOptions(boundary_forcing = true)`**: two strongly contracting Float64 Newton
  steps may stop at a relative error target **only on the first pass to the endgame
  boundary**. Retracks, direct finishes, confirmations and certificates stay strict.
  `boundary_forcing = false` turns it off.

Neither changes the equations or skips a start. Against the previous dense profile, on the 40 interpreted harness scenarios
(one Julia/BLAS thread, `certify = :full`) the two together took **47.60 vs 69.64 s plain**
and **51.74 vs 73.93 s scaled** (1.45×), and every one of the 80,382 regular endpoints
reached the same externally certified root for the same start, per scale.
[Paired measurements](benchmarks/log/numerical_241459b.tsv).
Subsequent upgrades (8-wide SIMD batch tracking, projective-chart endgame confirmation,
scale-invariant LVZ deflation, and the pure-Julia SymbolicKit DAG backend) brought the
40-scenario `certify = :full` total to **26.9 s plain / 28.0 s scaled** with **80,401 / 80,402**
v3-certified distinct zeros (`40/40` complete).

## Numerical algebraic geometry

Use [numerical decomposition](docs/geometry.md) to compute witness sets,
sample a component or test membership. The five methods include the
classical cascade, the regenerative cascade and u-generation.

```julia
using HomotopyContinuation
@var x y
c = x^2 + y^2 - 9
F = System([c*(x+y-3), c*(x-y-1)], [x,y])
D = nid(F; method = :u_generation, seed = 17)
[(dim(W), degree(W)) for W in components(D)]  # [(1, 2), (0, 1)]
```

HomotopyContinuation certifies the square systems in `nid`. If the slice has extra equations,
HomotopyContinuation checks them numerically. Use `nid(F; certify_overdetermined = true)`
to require a proof for all equations on the slice. For an overdetermined
`solve`, use `solve(F; certify = :full)` to request that proof.

If the numerical trace test detects an incomplete sample, `nid` and
`decompose` can [recover missing witness points](docs/geometry.md#recover-missing-witness-points).
The search needs at least one point on each component. Use `recover = false`
to keep the original sample.

Use [component group certification](docs/geometry.md#check-component-groups-after-decomposition)
after a numerical decomposition. The report lists each component, its
degree, the group of certified permutations and the group order. It supports
both complete intersections and overdetermined components whose excess equations
satisfy exact polynomial syzygies.

The [terminal display](docs/geometry.md#watch-a-calculation) shows progress
for `solve`, `monodromy_solve` and `nid`. The [remaining time](docs/geometry.md#estimated-time-remaining)
applies to the current phase, leg, target or trace test. Run the
[three examples](benchmarks/nag/terminal_progress.jl) with
`julia --project=. -t4 benchmarks/nag/terminal_progress.jl`. Set
`progress = false` to disable the display.
See the [114 test systems](benchmarks/nag/literature/README.md)
and [sources for each algorithm](docs/algorithm_tests.md).

Use `diagnose(D)` to see which paths HomotopyContinuation repeated and which stages
remain unresolved. The [recovery guide](docs/checkpoints.md#automatic-recovery)
explains the checks on each replacement. Use `D.reports` for the path
data. A numerical trace pass alone cannot establish completeness or
irreducibility.

## Track regular solutions

Monodromy tracks each leg to its target without an endgame. For a parameter
solve between regular fibers, use `solve(H, starts; endgame = false)` or
`Solver(H; endgame = false)`. The spelling `endgame = nothing` has the same
effect. Keep the default endgame if the target can have singular solutions
or paths that go to infinity.

The fast and default profiles allow 10,000 steps per monodromy leg or
parameter path. This includes up to 3,000 double-double steps and 400
quad-double steps. The work limit is 60,000 units. The first limit reached
stops that attempt. Set `options = TrackerOptions(...)` to specify your own
limits; raising a step limit via `TrackerOptions(profile; ...)` or
`with_options` automatically raises `max_cost_units` unless you pass it explicitly.

With an endgame, these limits apply up to the boundary. Use
`endgame = EndgameOptions(...)` to set the finish, sampling and
confirmation limits independently of the main tracker.
After a failed confirmation, the default and fast profiles permit one
direct quad-double retry and one complex detour. The thorough profile
permits two direct retries and six detours. Each detour uses two segments.
The solver checks a candidate on the reverse path before it accepts the solution.
Use `EndgameOptions(max_qd_retries = 2, max_qd_detours = 6)` to select the
full retry search with the other default limits. Set either limit to zero
to disable that part of the search.

## Custom Jacobian factorizations

Use `TrackerOptions(factorization = MyTag())` to select a
[custom Jacobian factorization](docs/factorizations.md) for path tracking.
Define methods for your tag and its workspace. Each tracker has its own
storage. You can use the standard solver for a system or for one matrix.

## Restart a computation

Use [checkpoints](docs/checkpoints.md) to resume a computation from disk.
For square affine systems, `checkpointed_certify_paths` checks the
roots at every waypoint before it starts the next leg. Use `restart_from`
to repeat a suspect leg and all later legs. The [u-generation example](benchmarks/nag/checkpoints.jl)
shows how to continue a run in a new Julia process.
Pass `checkpoints = "path/to/directory"` to `solve(F; ...)`, `nid`,
`monodromy_solve`, `monodromy_decompose!` or `certify_monodromy_group`.
HomotopyContinuation writes each record directly to a temporary file in that directory.
You can also pass `DirectoryCheckpoints(path)`. Use a private directory
and the same seed for a restart. The initial
solve saves batches of 64 paths by default. Monodromy discovery requests
a save every 120 seconds. Partitioning saves after each loop.

## Benchmark against HomotopyContinuation.jl

### Summary

All 40 parameter homotopies of the harness (80,875 ordered paths), the same start
solutions and targets for both packages, one Julia/BLAS thread, Julia 1.13.3 on an Apple
M4 Max, comparing v3 (`03d4867`, default profile) against HomotopyContinuation.jl v2.22.4.

| | v3 (interpreted) | v2.22.4 `compile = :none` | v2.22.4 `compile = :all` |
|---|---:|---:|---:|
| Distinct certified zeros | **80,394** | 80,260 | 80,257 |
| Scenarios with fewer certified zeros than v3 | – | 6 | 5 |
| Warm set solve, total of 40 scenarios (s) | **26.0** | 355.4 | 267.4 |
| Stress suite, correct endpoint structure (of 228) | **223** | 188 | – |

![HomotopyContinuation.jl v3 vs v2.22.4: time to solve per system](docs/speed_vs_hc.svg)

### How it is measured

- **Same work on both sides**: each package runs its own whole set solve (tracking,
  endgame, its own duplicate handling) on the prepared homotopy; v3 runs with
  `certify = :none` for the timing. Times are the median of three warm repeats per
  scenario, excluding symbolic construction, setup and first-call compilation.
- **Certified** counts are distinct solutions proven by the same external verifier, HC.jl's
  interval `certify`, applied to every package's finite endpoints alike.
- v3 and v2.22.4 ran in separate processes at different times, so ratios are indicative,
  not controlled. Driver: `benchmarks/matched/run.sh` and `driver.jl`; protocol in
  [benchmarks/log/README.md](benchmarks/log/README.md#matched-set-solves). Data:
  [v3](benchmarks/log/matched_03d4867.tsv), [HC.jl both modes](benchmarks/log/matched_dfbf413.tsv)
  (HC.jl inputs and version are unchanged since).

### Per system

Times are warm median seconds. Bold: more certified zeros than both HC.jl modes.

| system | paths | v3 certified | HC.jl `:none` certified | HC.jl `:all` certified | v3 s | HC.jl `:none` s | HC.jl `:all` s | speedup vs `:none` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `alt_nine_point_four_bar` | 8652 | 8652 | 8652 | 8652 | 3.71 | 59.24 | 55.80 | 16.0× |
| `alt_nine_point_four_bar_g1` | 8652 | 8652 | 8652 | 8652 | 2.96 | 72.90 | 45.86 | 24.7× |
| `alt_nine_point_four_bar_g2` | 8652 | 8652 | 8652 | 8652 | 3.09 | 52.91 | 56.52 | 17.1× |
| `alt_nine_point_four_bar_g3` | 8652 | 8652 | 8652 | 8652 | 3.36 | 70.89 | 51.78 | 21.1× |
| `bicritical_cycle_issue502` | 127 | 127 | 127 | 127 | 0.01 | 0.03 | 0.03 | 4.8× |
| `bicritical_cycle_issue502_instance` | 127 | 86 | 86 | 86 | 0.13 | 0.02 | 0.02 | 0.2× |
| `biquadratic_factorization_issue649` | 6 | 6 | 6 | 6 | 0.00 | 0.00 | 0.00 | 2.0× |
| `biquadratic_factorization_issue649_instance` | 6 | 6 | 6 | 6 | 0.00 | 0.00 | 0.00 | 1.9× |
| `coinciding_paths_no_branch_point` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.5× |
| `cyclic7` | 924 | 924 | 924 | 924 | 0.06 | 0.29 | 0.30 | 4.8× |
| `cyclooctane` | 1408 | 1408 | 1408 | 1408 | 0.21 | 0.90 | 0.73 | 4.3× |
| `eco8` | 64 | 64 | 64 | 64 | 0.00 | 0.01 | 0.01 | 3.9× |
| `fano_quintic_lines` | 2875 | **2875** | 2864 | 2863 | 1.18 | 12.04 | 5.59 | 10.2× |
| `fano_quintic_lines_g1` | 2875 | **2875** | 2855 | 2853 | 1.27 | 17.89 | 5.11 | 14.1× |
| `fano_quintic_lines_g2` | 2875 | **2875** | 2867 | 2867 | 1.08 | 10.23 | 4.45 | 9.5× |
| `fano_quintic_lines_g3` | 2875 | **2875** | 2860 | 2859 | 1.19 | 11.33 | 4.49 | 9.5× |
| `five_point_relative_pose` | 40 | 40 | 40 | 40 | 0.00 | 0.02 | 0.01 | 4.5× |
| `hyperbola_path_jumping` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.6× |
| `jacobian_3torsion_genus3_issue574` | 732 | 732 | 732 | 732 | 0.07 | 0.33 | 0.32 | 4.6× |
| `jacobian_3torsion_genus3_issue574_instance` | 732 | 348 | 348 | 348 | 1.63 | 2.23 | 2.27 | 1.4× |
| `katsura10` | 1024 | 1024 | 1024 | 1024 | 0.20 | 1.14 | 0.89 | 5.7× |
| `noon5` | 233 | 233 | 233 | 233 | 0.01 | 0.05 | 0.03 | 6.5× |
| `rc_circuit_badly_scaled_issue414` | 144 | 144 | 144 | 144 | 0.01 | 0.05 | 0.02 | 3.5× |
| `rc_circuit_badly_scaled_issue414_instance` | 144 | **88** | 9 | 9 | 1.08 | 0.99 | 0.56 | 0.9× |
| `six_revolute_ik` | 16 | 16 | 16 | 16 | 0.00 | 0.01 | 0.01 | 4.7× |
| `steiner_conics` | 3264 | 3264 | 3264 | 3264 | 0.37 | 3.18 | 2.34 | 8.6× |
| `steiner_conics_g1` | 3264 | 3264 | 3264 | 3264 | 0.45 | 3.91 | 3.04 | 8.7× |
| `steiner_conics_g2` | 3264 | 3264 | 3264 | 3264 | 0.39 | 3.59 | 2.71 | 9.3× |
| `steiner_conics_g3` | 3264 | 3264 | 3264 | 3264 | 0.34 | 2.91 | 2.36 | 8.5× |
| `steiner_conics_real` | 3264 | 3264 | 3264 | 3264 | 0.77 | 6.75 | 5.30 | 8.8× |
| `steiner_conics_real_g1` | 3264 | 3264 | 3264 | 3264 | 0.68 | 5.37 | 4.65 | 7.9× |
| `steiner_conics_real_g2` | 3264 | 3264 | 3263 | 3264 | 0.63 | 5.89 | 4.11 | 9.3× |
| `steiner_conics_real_g3` | 3264 | 3264 | 3264 | 3264 | 0.78 | 7.19 | 5.33 | 9.2× |
| `stewart_gough_fk` | 40 | 40 | 40 | 40 | 0.00 | 0.03 | 0.02 | 6.6× |
| `tritangents` | 720 | 720 | 720 | 720 | 0.11 | 1.17 | 0.90 | 10.6× |
| `tritangents_g1` | 720 | 720 | 720 | 720 | 0.07 | 0.60 | 0.46 | 8.9× |
| `tritangents_g2` | 720 | 720 | 720 | 720 | 0.08 | 0.70 | 0.65 | 9.3× |
| `tritangents_g3` | 720 | 720 | 720 | 720 | 0.08 | 0.57 | 0.71 | 7.5× |
| `zero_solution_constant_path_issue647` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.5× |
| `zero_solution_constant_path_issue647_instance` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.6× |
| **total (40)** | 80875 | 80394 | 80260 | 80257 | 26.0 | 355.4 | 267.4 | 13.7× |

Where v3 is slower:

- **RC circuit, badly scaled (#414)**: 1.08 s against HC.jl's 0.99 / 0.56 s, but v3 returns
  **88** HC.jl-certified zeros (and 95 v3 Arb-certified regular zeros, up to `|x| ~ 5.7e20`)
  against HC.jl's 9. The extra time is the endgame and projective-chart confirmations.
- **Bicritical cycle (#502)**: 0.13 s against HC.jl's 0.02 s, spent confirming and deflating
  its 40 singular clusters.
- **The smallest systems** (2–6 paths) take well under 10 ms on both sides; there v3's
  fixed per-solve overhead dominates.

Where the counts differ: Fano (v3 all 2,875 on every target, HC.jl loses some), RC, and
one Steiner real target for HC.jl `:none`.

### Stress suite

228 generated and collected systems, solved with total-degree homotopies. The judge
uses counts from construction, literature, or a certified candidate union. It does
not certify singularity, divergence, or component dimension. The `bertini` family and some
`posdim` systems come from the Bertini and Bertini2 repositories and the SIAM book
*Numerically Solving Polynomial Systems with Bertini*.

| family | systems | v3 passes | HC.jl passes |
|---|---:|---:|---:|
| dense | 25 | 25 | 25 |
| deficient | 15 | 15 | 15 |
| sparse | 24 | 23 | **24** |
| singular | 42 | **42** | 29 |
| positive-dimensional | 15 | **15** | 12 |
| scaling | 22 | **22** | 17 |
| clusters | 20 | **19** | 12 |
| classic | 28 | **26** | 21 |
| HC.jl test systems | 10 | **10** | 9 |
| Bertini | 27 | **26** | 24 |
| **total** | **228** | **223** | **188** |

At `cddebf1`, v3 recovered **38 more distinct certified zeros** on bigsol7/8,
Wilkinson20 and book_unscaled than at F1. Excluding Griffis–Duffy I, the scores
changed from 218/227 to **222/227** for v3 and remained **187/227** for HC.
Both packages' scores rose on Griffis–Duffy I because removing false component
certificates changed the judge's candidate union, not because a solver found more
isolated roots. HomotopyContinuation now labels its 128 paths singular and certifies none as isolated.
The unchanged positive-dimensional judge accepts this; it is not a decomposition.

[Per-system stress results](benchmarks/log/stress_cddebf1.tsv) include uncertain cases.
The repaired v3 certifier agreed with HC's final regular distinct counts on both
sets of candidates on every system. v3 took 70.3 s under shared load; HC's stress
times include compilation per system and are not comparable.

### Monodromy

See the [numerical algebraic geometry research plan](docs/numerical_algebraic_geometry.md)
and [experiments with Bertini and HomotopyContinuation.jl](benchmarks/nag/README.md).

`monodromy_solve` finds solutions of a parameterized system at a specified
or random parameter value. For parameter vectors, the default graph
(`:arc_grid`) uses two nodes. One path is straight and two paths curve in
opposite directions. Each path keeps its own matches between the nodes.
When all paths finish, HomotopyContinuation can replace one node to try new paths.

If you know the solution count, set `expected` or `target_solutions_count`.
HomotopyContinuation stops at the target or after 20 rounds without a new solution.
Without a target, HomotopyContinuation uses `stopping = :connected`. It checks the loop
permutations of the known solutions and can also stop after 20 clean
checks. Tracking failures or an open mesh restart the checks, while repaired
collisions that still close cleanly are treated as neutral. If 40 rounds pass without a new
solution and the checks still fail, the status is `:inconclusive`. A successful
heuristic stop does not prove completeness. Use `verify_completeness`
for a separate check.

The default parameter graph uses complex conjugation at real nodes when
HomotopyContinuation verifies that the equations respect it. This applies with or without
supplied starts and target counts. Custom sampling, custom duplicate
checks, symmetry groups and permutation recording disable this default.

A conjugate can belong to another component. **Set `conjugation = false`
for a component search**, even if you know the degree of the component.
A target count alone does not select a component.

Use `graph = :arc_grow` to add nodes up to `max_active_nodes`. The
`:K4`, `:K32` and `:petal` graphs remain available. Linear subspace
searches keep the `:K4` graph and the trace test. Use `stopping = :rounds`
to select a fixed limit on rounds without new solutions.

If a parameter path stops with `:step_size_too_small`, HomotopyContinuation can retry it
once from the same start in double-double precision. The retry follows
the same curve and obeys the precision limit.

#### Find one solution per class

Use `same_class` when continuation maps each class onto one class at the
next parameter. For example, each of the two values of `x^3 - x` below
has three generic roots. HomotopyContinuation can discover both values from one start.

```julia
using HomotopyContinuation
@var x p
F = System([(x^3 - x)^2 - p], [x], [p])
same(u, v) = isapprox(u[1]^3 - u[1], v[1]^3 - v[1]; atol = 1e-8)
R = monodromy_solve(F; same_class = same, expected_classes = 2,
                    seed = 21, workers = 1)
@assert is_complete(R) && nclasses(R) == 2
```

The comparison can also accept `(u, v, p)`. HomotopyContinuation reconstructs the original
coordinates at each node before comparison. Treat the inputs as read-only
and copy any data you need to keep. For interchangeable factors, pass
`same_class = block_permutation_classes(blocks)` to compare complete blocks
without generating all orderings.

`solutions(R)` contains one representative per class. Subsequent
`solve(R, q)` tracks only those representatives. Use `symmetry` with
generators if you need to expand the orbits. Certification verifies the
individual roots. You must check that the class relation holds along
the paths. The full-fiber trace test does not apply to representatives.

With `graph = :petal`, workers share the solutions at one parameter value.
If a loop finds new orbits and all its remaining starts are in use, an idle
worker can start a second loop. Both loops use the same worker limit.
Each loop tracks each orbit at most once. Workers take a partial batch
even if only one start remains. HomotopyContinuation counts the loops as complete after
all assigned batches finish and no new starts remain.

#### Head-to-head against HomotopyContinuation.jl v2.24.1

14 parameterized systems from `benchmarks/systems/` (`seed = 1`, 8 Julia threads, Julia
1.13.3 on an Apple M4 Max; driver `benchmarks/harness/monodromy_bench.jl`, v3 at `b35f5a4`).
HomotopyContinuation runs with its default `certify = :auto` (100% Krawczyk/Arb certified distinct roots,
interpreted DAG with zero per-system compilation). HomotopyContinuation.jl v2.24.1 runs with
`threading = true`, `timeout = 60.0`, and default `compile = :mixed` (so HC.jl times include
its per-system JIT compilation) in both default (`duplicate_check = :heuristic`, uncertified)
and `duplicate_check = :certified` modes.

| system | `n × k` | target | v3 cert (8t) | HC.jl v2.24.1 `:heuristic` | HC.jl v2.24.1 `:certified` | v3 s | HC.jl `:heuristic` s | HC.jl `:certified` s | speedup (heur / cert) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `wnt_shuttle_19v_crn` | `19×36` | 9 | 9 | 9 | 9 | **0.139** | 3.291 | 3.624 | 23.7× / 26.1× |
| `nash_game_3x3x3` | `6×54` | 10 | 10 | 10 | 10 | **0.005** | 2.506 | 2.562 | 501× / 512× |
| `decomposable_ex13_wreath_fiber_50` | `5×5` | 50 | **50** | 10 | 24 | **0.013** | 2.342 | 2.555 | 180× / 197× |
| `triangulation_4view` | `11×35` | 142 | 142 | 142 | 142 | **0.025** | 2.747 | 3.228 | 110× / 129× |
| `chicago_trifocal` | `30×33` | 312 | 312 | 312 | 312 | **0.304** | 10.196 | 12.750 | 33.5× / 41.9× |
| `tritangents` | `12×20` | 720 | 720 | 720 | 720 | **0.061** | 5.241 | 6.568 | 85.9× / 108× |
| `steiner_conics` | `15×30` | 3,264 | 3,264 | 3,264 | 3,264 | **0.209** | 4.181 | 13.800 | 20.0× / 66.0× |
| `fano_quintic_lines` | `6×125` | 2,875 | **2,875** | 2,874 | 2,874 | **0.771** | 27.818 | 34.491 | 36.1× / 44.7× |
| `coupled_cluster_grassmannian_3_7` | `13×455` | 2,883 | 2,883 | 2,883 | 2,883 | **1.252** | 16.837 | 26.388 | 13.4× / 21.1× |
| `line_multiview_m5` | `9×15` | 3,651 | 3,651 | 3,651 | 3,651 | **1.579** | 13.915 | 25.110 | 8.8× / 15.9× |
| `phylo_cfn_5leaf_binary_ml` | `23×16` | 5,344 | 5,344 | 5,344 | 5,344 | **2.472** | 17.422 | 32.049 | 7.0× / 13.0× |
| `alt_nine_point_four_bar` | `24×16` | 8,652 | 8,652 | 8,652 | 8,652 | **1.655** | 18.591 | 55.496 | 11.2× / 33.5× |
| `genus5_quadritangents_32v` | `32×45` | 11,904 | **11,904** | 11,904 | 5,276† | **14.583** | 38.915 | 68.474† | 2.7× / >4.7× |
| `helton_vinnikov_quintic_det` | `10×10` | 33,280 | **33,280** | 33,195 | 17,948† | **4.026** | 40.707 | 64.058† | 10.1× / >15.9× |
| **total (14)** | | **73,096** | **73,096 (14/14)** | 72,970 (11/14) | 51,109 (10/14) | **27.1** | 204.7 | 351.2† | **7.6× / >13.0×** |

† Hit the 60 s timeout in HC.jl v2.24.1 `:certified`. HomotopyContinuation had **0 tracking failures** across
all 14 systems (vs. 1,246 failures in HC.jl v2.24.1 `:heuristic` and 312 in `:certified`).

#### Symmetry, scaling, and completeness verification

- **Symmetry orbits (`SymmetryGroup` / `block_symmetric_group`, 8t)**: `tritangents` under
  `S₃` (`120` orbits, `720/720` cert, `830` paths, `0.183 s`), `radial_camera_4view_13pt`
  under `ℤ₂⁴` (`224` orbits, `3,584/3,584` cert, `2.645 s`), `alt_nine_point_four_bar` under
  `S₃ × ℤ₂` Roberts cognates `g(x, p)` (`1,442` orbits, `8,652/8,652` cert, `0.882 s`), and
  `helton_vinnikov_quintic_det` under `ℤ₂⁴` (`2,080` orbits, `33,280/33,280` cert, `0.939 s`).
- **1 → 8 → 16 thread scaling**: `fano_quintic_lines` `11.56 s → 0.77 s → 0.52 s`,
  `coupled_cluster_grassmannian_3_7` `8.53 s → 1.25 s → 0.95 s`,
  `phylo_cfn_5leaf_binary_ml` `19.42 s → 2.47 s → 1.49 s`,
  `alt_nine_point_four_bar` `13.80 s → 1.66 s → 1.32 s`.
- **Trace tests and witness partitions**: unknown-count
  `monodromy_solve` + `verify_completeness(R; trace_tol = 1e-12)` verifies `wnt_shuttle_19v_crn`
  (`3.57 s`), `nash_game_3x3x3` (`0.054 s`), `triangulation_4view` (`0.608 s`), and
  `chicago_trifocal` (`38.46 s`, `21,960` bilinear paths to `1.56e-27`).
  For [Breiding, Eq. 1.2](https://arxiv.org/abs/2608.01966), `monodromy_decompose!`
  grouped the supplied witnesses into one surface and two curves on **100 / 100**
  seeded runs in `3.15 s`. This benchmark omits the eight isolated points.
- **Loop bijection sanity check**: `benchmarks/harness/monodromy.jl` runs 10 loops
  `p₀ → p_a → p_b → p₀` through `solve` on Fano (2,875) and the nine-point four-bar (8,652):
  all 60 legs complete, every leg certified distinct, every loop a bijection of the start set.
