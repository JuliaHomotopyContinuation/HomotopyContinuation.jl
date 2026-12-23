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
The [migration guide](hc-migration.md) lists the differences.

## Browser solver

The [WebAssembly build](../wasm/README.md) solves polynomial systems offline.
The browser parses the equations and prepares HomotopyContinuation's interpreter. Run
`make -C wasm float64` (fast Float64 build) or `make -C wasm adaptive`
(double-double/quad-double tracking and `DDDisk` certification for ill-conditioned
roots) and open `wasm/build/<profile>/index.html` offline.
The [library interface](../wasm/PACKAGE.md) also supports reusable parameter
homotopies, affine slices, numerical deflation and witness sets for
affine complete intersections.

## Default numerical profile

Two settings are on by default:

- **Structural Schur LU**: disjoint pairs of local unknowns are detected from the
  Jacobian's symbolic sparsity and eliminated before the global block is factored.
  Unsupported layouts and unusable pivots fall back to dense LU. `HC_SCHUR=0` forces
  dense LU.
- **`EndgameOptions(boundary_forcing = true)`** lets the default solver stop strongly
  contracting Float64 Newton corrections early at interior points of the first pass
  and the direct finish. The boundary point and final endpoint must still meet the
  full tolerance. Endgame samples, chart checks and high-precision retries keep the
  strict rules. Set `boundary_forcing = false` to disable early stopping.

Neither changes the equations or skips a start. The original measurements below used
early stopping only before the endgame boundary. Against the previous dense profile, on the 40 interpreted harness scenarios
(one Julia/BLAS thread, `certify = :full`) the two together took **47.60 vs 69.64 s plain**
and **51.74 vs 73.93 s scaled** (1.45×), and every one of the 80,382 regular endpoints
reached the same externally certified root for the same start, per scale.
[Paired measurements](../benchmarks/log/numerical_241459b.tsv).
Subsequent upgrades (8-wide SIMD batch tracking, projective-chart endgame confirmation,
scale-invariant LVZ deflation, and the pure-Julia SymbolicKit DAG backend) brought the
40-scenario `certify = :full` total to **26.9 s plain / 28.0 s scaled** with **80,401 / 80,402**
v3-certified distinct zeros (`40/40` complete).

## Numerical algebraic geometry

Use [numerical decomposition](geometry.md) to compute witness sets,
sample a component or test membership. The five methods include the
classical cascade, the regenerative cascade and u-regeneration.

```julia
using HomotopyContinuation
@var x y
c = x^2 + y^2 - 9
F = System([c*(x+y-3), c*(x-y-1)], [x,y])
D = nid(F; method = :u_regeneration, seed = 17)
[(dim(W), degree(W)) for W in components(D)]  # [(1, 2), (0, 1)]
```

HomotopyContinuation certifies the square systems in `nid`. If the slice has extra equations,
HomotopyContinuation checks them numerically. Use `nid(F; certify_overdetermined = true)`
to require a proof for all equations on the slice. For an overdetermined
`solve`, use `solve(F; certify = :full)` to request that proof.

If the numerical trace test detects an incomplete sample, `nid` and
`decompose` can [recover missing witness points](geometry.md#recover-missing-witness-points).
The search needs at least one point on each component. Use `recover = false`
to keep the original sample.

Use [component group certification](geometry.md#check-component-groups-after-decomposition)
after a numerical decomposition. The report lists each component, its
degree, the group of certified permutations and the group order. It supports
both complete intersections and overdetermined components whose excess equations
satisfy exact polynomial syzygies.

The [terminal display](geometry.md#watch-a-calculation) shows progress
for `solve`, `monodromy_solve` and `nid`. The [remaining time](geometry.md#estimated-time-remaining)
applies to the current phase, leg, target or trace test. Run the
[three examples](../benchmarks/nag/terminal_progress.jl) with
`julia --project=. -t4 benchmarks/nag/terminal_progress.jl`. Set
`progress = false` to disable the display.
See the [114 test systems](../benchmarks/nag/literature/README.md)
and [sources for each algorithm](algorithm_tests.md).

Use `diagnose(D)` to see which paths HomotopyContinuation repeated and which stages
remain unresolved. The [recovery guide](checkpoints.md#automatic-recovery)
explains the checks on each replacement. Use `D.reports` for the path
data. A numerical trace pass alone cannot establish completeness or
irreducibility.

See [linear subspaces](docs/linear_subspaces.md) for the construction of
slices, for example the product `L × K`.

## Track regular solutions

Monodromy tracks each leg to its target without an endgame. For a parameter
solve between regular fibers, use `solve(H, starts; endgame = false)` or
`Solver(H; endgame = false)`. The spelling `endgame = nothing` has the same
effect. Keep the default endgame if the target can have singular solutions
or paths that go to infinity.

The number and order of the starts do not select the parameter path. For a
linear path, the solver compares the start and target magnitudes of each
parameter. It skips pairs with a zero magnitude. If the larger magnitude is
more than `normalize` times the smaller one, the solver uses two stages.
The default threshold is `1e6`. Above that threshold, `normalize_path = :geometric`
selects a geometric path. Use `normalize = Inf` to keep the specified path
at all scales. Explicit arc and geometric paths stay unchanged.

If a step is too small to advance the clock, the solver can restart the
clock on the remaining straight segment. Without an endgame, local detours
require `detours = :local`. A detour can exchange the endpoints of two starts.
With an endgame, `verify = :all` checks the path back from the boundary.
An endpoint certificate proves that a root exists. It does not prove which
start reaches that root.

The fast and default profiles allow 10,000 steps per monodromy leg or
parameter path. This includes up to 3,000 double-double steps and 400
quad-double steps. The work limit is 60,000 units. The first limit reached
stops that attempt. Set `options = TrackerOptions(...)` to specify your own
limits; raising a step limit via `TrackerOptions(profile; ...)` or
`with_options` automatically raises `max_cost_units` unless you pass it explicitly.

With an endgame, these limits apply up to the boundary. Use
`endgame = EndgameOptions(...)` to set the finish, sampling and
confirmation limits independently of the main tracker.

For `targets = :isolated`, the solver first tries to reach the target directly.
If the path grows rapidly, it can also check the path in projective coordinates.
A large finite root can look like a pole. The default uses `confirm = :all`
to check doubtful infinity estimates.

Use `profile = :fast` to skip this extra check for isolated roots.
To change only this check, use `endgame = EndgameOptions(:isolated; confirm = :finite)`.
If the samples indicate infinity, the solver can miss a large finite root.
It records `:at_infinity` with `confirmation = :unconfirmed_infinity`.
The count from `nunconfirmed(result)` includes these paths.
Failed paths and doubtful singular clusters still get confirmation in both modes.

The default and fast profiles do not start quad-double retries in the final
endgame. They can increase precision up to double-double. If a path already
needs quad-double precision at the boundary, the solver keeps it. Rounding
that point can merge distinct roots. The intermediate stage of a normalized
solve keeps its regular path recovery budget.
Use `profile = :thorough` for full confirmation, larger budgets and quad-double
recovery. This permits two direct retries, six complex detours and retries of
Cauchy segments. Each detour uses two segments and a reverse check.
To set these limits separately, use `max_qd_retries`, `max_qd_detours` and
`allow_cauchy_qd` in `EndgameOptions`. Endpoint certification has its own precision limits.

## Custom Jacobian factorizations

Use `TrackerOptions(factorization = MyTag())` to select a
[custom Jacobian factorization](factorizations.md) for path tracking.
Define methods for your tag and its workspace. Each tracker has its own
storage. You can use the standard solver for a system or for one matrix.

## Restart a computation

Use [checkpoints](checkpoints.md) to resume a computation from disk.
For square affine systems, `checkpointed_certify_paths` checks the
roots at every waypoint before it starts the next leg. Use `restart_from`
to repeat a suspect leg and all later legs. The [u-regeneration example](../benchmarks/nag/checkpoints.jl)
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

All 46 parameter homotopies of the extended benchmark (140,875 ordered paths:
the original 40 harness cases with 80,875 paths plus 6 large 10,000-path
systems from `benchmarks/large_scale/`), the same start solutions and targets
for both packages, one Julia/BLAS thread, Julia 1.13.3 on an Apple M4 Max,
comparing v3 (`84c614a8`, default profile) against HomotopyContinuation.jl
v2.24.1.

| | v3 (interpreted) | v2.24.1 `compile = :none` | v2.24.1 `compile = :all` |
|---|---:|---:|---:|
| Distinct certified zeros (all 46) | **140,394** | 140,307 | 140,310 |
| Scenarios with fewer certified zeros than v3 | – | 5 | 4 |
| Warm set solve, original 40 scenarios (80,875 paths, s) | **18.7** | 145.2 | 123.1 |
| Warm set solve, 6 large scenarios (60,000 paths, s) | **56.5** | 568.7 | 497.1 |
| Warm set solve, total of 46 scenarios (140,875 paths, s) | **75.2** | 713.9 | 620.2 |
| Speedup over v2.24.1 (all 46) | – | **9.5×** | **8.3×** |
| Stress suite, correct endpoint structure (of 228) | **223** | 188 | – |

![HomotopyContinuation.jl v3 vs v2.24.1: time to solve per system](speed_vs_hc.svg)

### How it is measured

- **Same work on both sides**: each package runs its own whole set solve (tracking,
  endgame, its own duplicate handling) on the prepared homotopy; v3 runs with
  `certify = :none` for the timing. Times are the median of three warm repeats per
  scenario, excluding symbolic construction, setup and first-call compilation
  (in `compile = :all` mode, v2.24.1 spends an additional ~475 s in setup and
  first-call JIT compilation/warm-up across the 46 systems, including ~267 s of
  LLVM compilation on the 6 large systems alone; v3 has zero per-system JIT).
- **Certified** counts are distinct solutions proven by the same external verifier, HC.jl
  v2.24.1's interval `certify`, applied to every package's finite endpoints alike.
- v3 and v2.24.1 ran sequentially on an idle machine in separate Julia processes on the
  exact same serialized start solutions and parameter hashes. Protocol:
  [benchmarks/matched/README.md](../benchmarks/matched/README.md) and
  [benchmarks/log/README.md](../benchmarks/log/README.md#matched-set-solves). Data:
  [46-system v3 vs. v2.24.1](../benchmarks/log/matched_extended_84c614a8.tsv),
  [46-system 1t/8t PR vs. main](../benchmarks/log/extended_84c614a8.tsv).

### Per system

Times are warm median seconds. Bold: more certified zeros than both HC.jl modes.

| system | paths | v3 certified | HC.jl `:none` certified | HC.jl `:all` certified | v3 s | HC.jl `:none` s | HC.jl `:all` s | speedup (`:none` / `:all`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `alt_nine_point_four_bar` | 8652 | 8652 | 8652 | 8652 | 2.40 | 28.68 | 25.38 | 11.9× / 10.6× |
| `alt_nine_point_four_bar_g1` | 8652 | 8652 | 8652 | 8652 | 1.88 | 21.71 | 19.17 | 11.5× / 10.2× |
| `alt_nine_point_four_bar_g2` | 8652 | 8652 | 8652 | 8652 | 2.01 | 23.67 | 20.91 | 11.8× / 10.4× |
| `alt_nine_point_four_bar_g3` | 8652 | 8652 | 8652 | 8652 | 2.21 | 25.60 | 22.61 | 11.6× / 10.3× |
| `bicritical_cycle_issue502` | 127 | 127 | 127 | 127 | 0.01 | 0.02 | 0.01 | 3.6× / 2.8× |
| `bicritical_cycle_issue502_instance` | 127 | 86 | 86 | 86 | 0.03 | 0.02 | 0.01 | 0.5× / 0.4× |
| `biquadratic_factorization_issue649` | 6 | 6 | 6 | 6 | 0.00 | 0.00 | 0.00 | 1.1× / 0.9× |
| `biquadratic_factorization_issue649_instance` | 6 | 6 | 6 | 6 | 0.00 | 0.00 | 0.00 | 1.3× / 1.0× |
| `coinciding_paths_no_branch_point` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.1× / 0.1× |
| `cyclic7` | 924 | 924 | 924 | 924 | 0.05 | 0.22 | 0.16 | 4.5× / 3.3× |
| `cyclooctane` | 1408 | 1408 | 1408 | 1408 | 0.12 | 0.52 | 0.42 | 4.2× / 3.4× |
| `eco8` | 64 | 64 | 64 | 64 | 0.00 | 0.01 | 0.01 | 3.4× / 2.7× |
| `fano_quintic_lines` | 2875 | **2875** | 2873 | 2873 | 0.68 | 4.65 | 3.30 | 6.8× / 4.8× |
| `fano_quintic_lines_g1` | 2875 | **2875** | 2872 | 2873 | 1.76 | 4.73 | 3.44 | 2.7× / 2.0× |
| `fano_quintic_lines_g2` | 2875 | 2875 | 2875 | 2875 | 0.65 | 4.42 | 3.13 | 6.8× / 4.8× |
| `fano_quintic_lines_g3` | 2875 | 2875 | 2875 | 2875 | 0.72 | 4.73 | 3.35 | 6.5× / 4.6× |
| `five_point_relative_pose` | 40 | 40 | 40 | 40 | 0.00 | 0.02 | 0.01 | 4.8× / 3.3× |
| `hyperbola_path_jumping` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.1× / 0.1× |
| `jacobian_3torsion_genus3_issue574` | 732 | 732 | 732 | 732 | 0.05 | 0.22 | 0.17 | 4.2× / 3.3× |
| `jacobian_3torsion_genus3_issue574_instance` | 732 | 348 | 348 | 348 | 1.52 | 1.23 | 1.06 | 0.8× / 0.7× |
| `katsura10` | 1024 | 1024 | 1024 | 1024 | 0.15 | 0.66 | 0.46 | 4.4× / 3.1× |
| `noon5` | 233 | 233 | 233 | 233 | 0.01 | 0.03 | 0.02 | 4.6× / 3.2× |
| `rc_circuit_badly_scaled_issue414` | 144 | 144 | 144 | 144 | 0.01 | 0.04 | 0.02 | 4.6× / 2.3× |
| `rc_circuit_badly_scaled_issue414_instance` | 144 | **88** | 8 | 9 | 0.85 | 0.64 | 0.41 | 0.8× / 0.5× |
| `six_revolute_ik` | 16 | 16 | 16 | 16 | 0.00 | 0.01 | 0.01 | 3.9× / 3.6× |
| `steiner_conics` | 3264 | 3264 | 3264 | 3264 | 0.26 | 1.90 | 1.53 | 7.2× / 5.9× |
| `steiner_conics_g1` | 3264 | 3264 | 3264 | 3264 | 0.32 | 2.44 | 2.00 | 7.6× / 6.3× |
| `steiner_conics_g2` | 3264 | 3264 | 3264 | 3264 | 0.27 | 1.98 | 1.62 | 7.3× / 5.9× |
| `steiner_conics_g3` | 3264 | 3264 | 3264 | 3264 | 0.24 | 1.76 | 1.43 | 7.2× / 5.9× |
| `steiner_conics_real` | 3264 | 3264 | 3264 | 3264 | 0.59 | 3.72 | 3.04 | 6.3× / 5.1× |
| `steiner_conics_real_g1` | 3264 | 3264 | 3264 | 3264 | 0.53 | 3.14 | 2.58 | 5.9× / 4.9× |
| `steiner_conics_real_g2` | 3264 | 3264 | 3263 | 3264 | 0.49 | 2.76 | 2.24 | 5.7× / 4.6× |
| `steiner_conics_real_g3` | 3264 | 3264 | 3264 | 3264 | 0.59 | 3.91 | 3.21 | 6.6× / 5.4× |
| `stewart_gough_fk` | 40 | 40 | 40 | 40 | 0.00 | 0.02 | 0.01 | 4.6× / 3.5× |
| `tritangents` | 720 | 720 | 720 | 720 | 0.09 | 0.61 | 0.47 | 6.8× / 5.3× |
| `tritangents_g1` | 720 | 720 | 720 | 720 | 0.05 | 0.35 | 0.27 | 6.8× / 5.1× |
| `tritangents_g2` | 720 | 720 | 720 | 720 | 0.05 | 0.39 | 0.30 | 7.1× / 5.4× |
| `tritangents_g3` | 720 | 720 | 720 | 720 | 0.06 | 0.37 | 0.29 | 6.5× / 5.0× |
| `zero_solution_constant_path_issue647` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.2× / 0.1× |
| `zero_solution_constant_path_issue647_instance` | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.2× / 0.1× |
| **original (40)** | **80875** | **80394** | **80308** | **80311** | **18.7** | **145.2** | **123.1** | **7.8× / 6.6×** |
| `cc_lih_ccs_4_8` | 10000 | **10000** | 9999 | 9999 | 10.19 | 93.56 | 84.79 | 9.2× / 8.3× |
| `cyclic11` | 10000 | 10000 | 10000 | 10000 | 1.82 | 10.32 | 7.31 | 5.7× / 4.0× |
| `matmul_secant_sigma5` | 10000 | 10000 | 10000 | 10000 | 11.07 | 98.61 | 92.71 | 8.9× / 8.4× |
| `secant_sigma6_3_4_6` | 10000 | 10000 | 10000 | 10000 | 18.47 | 190.15 | 189.77 | 10.3× / 10.3× |
| `so7_orthogonal_group` | 10000 | 10000 | 10000 | 10000 | 5.64 | 49.06 | 34.78 | 8.7× / 6.2× |
| `tensor_singular_tuples_6_8_13` | 10000 | 10000 | 10000 | 10000 | 9.30 | 127.02 | 87.78 | 13.7× / 9.4× |
| **large (6)** | **60000** | **60000** | **59999** | **59999** | **56.5** | **568.7** | **497.1** | **10.1× / 8.8×** |
| **total (46)** | **140875** | **140394** | **140307** | **140310** | **75.2** | **713.9** | **620.2** | **9.5× / 8.3×** |

Where v3 is slower:

- **RC circuit, badly scaled (#414)**: 0.85 s against HC.jl's 0.64 / 0.41 s, but v3 returns
  **88** HC.jl-certified zeros (and 95 v3 Arb-certified regular zeros, up to `|x| ~ 5.7e20`)
  against HC.jl's 8 / 9. The extra time is the endgame and projective-chart confirmations.
- **3-torsion, genus 3 (#574)** and **Bicritical cycle (#502)**: 1.52 s vs. 1.23 / 1.06 s
  and 0.03 s vs. 0.02 / 0.01 s, spent confirming and deflating singular clusters (336 and
  40 singular endpoints respectively; HC.jl recovers 292 singular endpoints on #574).
- **The smallest systems** (2–6 paths) take well under 10 ms on both sides; there v3's
  fixed per-solve overhead dominates.

Where the counts differ: RC (+80 / +79 zeros for v3), Fano (v3 finds all 2,875 on every
target while v2.24.1 loses 2–3 on two targets), `cc_lih_ccs_4_8` (v3 finds all 10,000 while
v2.24.1 loses 1 in both modes), and one Steiner real target for HC.jl `:none`.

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

[Per-system stress results](../benchmarks/log/stress_cddebf1.tsv) include uncertain cases.
The repaired v3 certifier agreed with HC's final regular distinct counts on both
sets of candidates on every system. v3 took 70.3 s under shared load; HC's stress
times include compilation per system and are not comparable.

### Monodromy

See the [numerical algebraic geometry research plan](numerical_algebraic_geometry.md)
and [experiments with Bertini and HomotopyContinuation.jl](../benchmarks/nag/README.md).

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
1.13.3 on an Apple M4 Max, v3 at `84c614a8`). HomotopyContinuation runs with its default
`:arc_grid` graph and `certify = :auto` (100% Krawczyk/Arb certified distinct roots,
interpreted DAG with zero per-system compilation; median of three warm repeats).
HomotopyContinuation.jl v2.24.1 runs with `threading = true`, `timeout = 60.0`, and
default `compile = :mixed` (so HC.jl times include its per-system JIT compilation) in
both default (`duplicate_check = :heuristic`, uncertified) and
`duplicate_check = :certified` modes.

| system | `n × k` | target | v3 cert (8t) | HC.jl v2.24.1 `:heuristic` | HC.jl v2.24.1 `:certified` | v3 s | HC.jl `:heuristic` s | HC.jl `:certified` s | speedup (heur / cert) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `wnt_shuttle_19v_crn` | `19×36` | 9 | 9 | 9 | 9 | **0.002** | 3.291 | 3.624 | 1521× / 1675× |
| `nash_game_3x3x3` | `6×54` | 10 | 10 | 10 | 10 | **0.001** | 2.506 | 2.562 | 2832× / 2895× |
| `decomposable_ex13_wreath_fiber_50` | `5×5` | 50 | **50** | 10 | 24 | **0.007** | 2.342 | 2.555 | 349× / 381× |
| `triangulation_4view` | `11×35` | 142 | 142 | 142 | 142 | **0.007** | 2.747 | 3.228 | 388× / 456× |
| `chicago_trifocal` | `30×33` | 312 | 312 | 312 | 312 | **0.068** | 10.196 | 12.750 | 150× / 188× |
| `tritangents` | `12×20` | 720 | 720 | 720 | 720 | **0.029** | 5.241 | 6.568 | 179× / 224× |
| `steiner_conics` | `15×30` | 3,264 | 3,264 | 3,264 | 3,264 | **0.117** | 4.181 | 13.800 | 35.8× / 118× |
| `fano_quintic_lines` | `6×125` | 2,875 | **2,875** | 2,874 | 2,874 | **0.286** | 27.818 | 34.491 | 97.4× / 121× |
| `coupled_cluster_grassmannian_3_7` | `13×455` | 2,883 | 2,883 | 2,883 | 2,883 | **0.443** | 16.837 | 26.388 | 38.0× / 59.6× |
| `line_multiview_m5` | `9×15` | 3,651 | 3,651 | 3,651 | 3,651 | **0.496** | 13.915 | 25.110 | 28.0× / 50.6× |
| `phylo_cfn_5leaf_binary_ml` | `23×16` | 5,344 | 5,344 | 5,344 | 5,344 | **1.484** | 17.422 | 32.049 | 11.7× / 21.6× |
| `alt_nine_point_four_bar` | `24×16` | 8,652 | 8,652 | 8,652 | 8,652 | **0.808** | 18.591 | 55.496 | 23.0× / 68.7× |
| `genus5_quadritangents_32v` | `32×45` | 11,904 | **11,904** | 11,904 | 5,276† | **2.643** | 38.915 | 68.474† | 14.7× / >25.9× |
| `helton_vinnikov_quintic_det` | `10×10` | 33,280 | **33,280** | 33,195 | 17,948† | **0.850** | 40.707 | 64.058† | 47.9× / >75.3× |
| **total (14)** | | **73,096** | **73,096 (14/14)** | 72,970 (11/14) | 51,109 (10/14) | **7.2** | 204.7 | 351.2† | **28.3× / >48.5×** |

† Hit the 60 s timeout in HC.jl v2.24.1 `:certified`. HomotopyContinuation had **0 tracking failures** across
all 14 systems (vs. 1,246 failures in HC.jl v2.24.1 `:heuristic` and 312 in `:certified`).

#### Symmetry, scaling, and completeness verification

- **Symmetry orbits (`SymmetryGroup` / `block_symmetric_group`, 8t)**: `tritangents` under
  `S₃` (`120` orbits, `720/720` cert, `354` paths, `0.011 s`), `radial_camera_4view_13pt`
  under `ℤ₂⁴` (`224` orbits, `3,584/3,584` cert, `0.211 s`), `alt_nine_point_four_bar` under
  `S₃ × ℤ₂` Roberts cognates `g(x, p)` (`1,442` orbits, `8,652/8,652` cert, `0.218 s`), and
  `helton_vinnikov_quintic_det` under `ℤ₂⁴` (`2,080` orbits, `33,280/33,280` cert, `0.417 s`).
- **1 → 8 → 16 thread scaling**: `fano_quintic_lines` `1.75 s → 0.26 s → 0.20 s`,
  `coupled_cluster_grassmannian_3_7` `2.11 s → 0.43 s → 0.29 s`,
  `phylo_cfn_5leaf_binary_ml` `9.34 s → 1.54 s → 1.09 s`,
  `alt_nine_point_four_bar` `6.06 s → 0.88 s → 0.61 s`.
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
