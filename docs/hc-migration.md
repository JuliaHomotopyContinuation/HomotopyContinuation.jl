# Migrating from HomotopyContinuation.jl v2 to v3

Start with `using HomotopyContinuation`. You can call `solve`, `monodromy_solve`, `nid`,
`regeneration`, `decompose` and `trace_test` directly. Both interfaces
use the same polynomial variables, system types and tracking algorithms.

The defaults are those of v2:

- If the equations are homogeneous, `solve`, `nid`, `witness_set`, `regeneration` and
  `monodromy_solve` work in projective space. Dimensions are projective and solutions are
  representatives on a random affine chart. Use `projective = false` for the affine cone.
  A system in one variable is always affine.
- `solve` and `monodromy_solve` draw a new random seed for each call. The result stores and shows
  it. Use `seed = seed(R)` to repeat a computation. With `checkpoints` the seed is fixed. The
  default seed of `nid` is fixed, too.
- `solve` returns a `Result` with one `PathResult` per path. `track(::Tracker, ...)` returns a
  `TrackerResult`.

If the equations are homogeneous in several variable groups, `nid` and `witness_set` ask for a
choice: `HomotopyContinuation.projective_nid` and `HomotopyContinuation.projective_witness_sets`
work in products of projective spaces, and `projective = false` in the affine cone.

A few return values still differ from v2. For old scripts that depend on them, use
`import HomotopyContinuation` followed by `using HomotopyContinuation.HCCompat` in place of
`using HomotopyContinuation`:

| Call | `HomotopyContinuation.HCCompat` | `HomotopyContinuation` |
|---|---|---|
| `solve(F)` with too few equations | Throw a `FiniteException`. | Throw an `ArgumentError`. |
| `solve(G, F, starts)` | `gamma = 1` | A random `gamma`. |
| `nsingular(R)` | Count distinct singular endpoints of a stored result. | Count paths to singular endpoints. |
| `EndgameOptions` | Accept `max_endgame_steps`. | Use the options of v3. |

These names of v2 are not available:

| v2 | v3 |
|---|---|
| `CompiledSystem`, `MixedSystem`, `CompiledHomotopy`, `MixedHomotopy`, `set_default_compile` | Remove them. v3 does not compile systems. |
| `AffineChartSystem`, `AffineChartHomotopy` | `on_affine_chart(F)` returns a `System`. |
| `RandomizedSystem`, `CompositionSystem` | `square_up`, `compose` |
| `EndgameTracker`, `PolyhedralTracker`, `OverdeterminedTracker` | `Solver` and `solver_startsolutions` |
| `TrackerParameters` and its constants | `tracker_options = (parameters = :conservative,)` |
| `start_solution(r)` | `starts[path_number(r)]` |
| `results(W)` for a witness set | `solutions(W)` |

## Solve and check the roots

```julia
import HomotopyContinuation
using HomotopyContinuation.HCCompat
@var x p
F = System([x^2 - 4], [x])
R = solve(F; show_progress = false, threading = true, seed = UInt32(17))
@assert sort(only.(real_solutions(R))) ≈ [-2, 2]
@assert length(results(R; only_real = true, only_nonsingular = true)) == 2

C = certify(F, R; show_progress = false, threading = true)
@assert distinctness_proven(C) && ndistinct_certified(C) == 2
```

`solve([x^2 - 4])` also works. Use `solution(r)` for a single record.
Use `path_results(R)` to inspect every path, including failures.
`results(R)` selects one record per finite endpoint. `solutions(R)`
selects regular solutions. Set `only_nonsingular = false` to include
singular endpoints. Set `multiple_results = true` to retain repeated paths.

The functions `solution`, `accuracy`, `residual`, `cond`, `winding_number`,
`multiplicity`, `steps`, `accepted_steps`, `rejected_steps`, `path_number` and
`last_path_point` read the data of one path, as in v2. v3 does not store the
start solution and the valuation of a path. Use `starts[path_number(r)]` for the
start solution. In `last_path_point` the path goes from `t = 0` to `t = 1`.

For a certificate use `is_certified`, `is_real`, `is_complex`,
`solution_candidate`, `solution_approximation` and `certified_solution_interval`.
`distinct_certificates` and `distinct_solutions` select one entry per zero.

`real_solutions` uses numerical tolerances. Supply `atol` and `rtol` if
the classification matters. Use a certificate for a proof. A certificate
for an endpoint does not identify the path that led to it.

## Track individual starts

```julia
@var x t
T = Tracker(Homotopy([x^2 - (4 - 3t)], [x], t))
r = track(T, [1.0], 1, 0)
```

```julia
tracker, starts = total_degree(F; seed = 17)
records = track.(tracker, starts)
@assert count(is_success, records) == 2

tracker, starts = polyhedral(F; seed = 17)
@assert count(is_success, track.(tracker, starts)) == 2
```

Keep each start with its tracker. The start index identifies the path and
the mixed cell. Use `solve(F)` for checks that compare different paths.
To start on a slice, use `solve(F; target_subspace = L)`. To move the
points to a new slice, supply `start_subspace` and `target_subspace`.

## Supply starts and change the target

```julia
G = System([x^2 - 1], [x])
starts = [[-1.0], [1.0]]
R = solve(G, F, starts)
A = System([x^2 - p], [x], [p])
targets = [[4.0], [9.0]]
pairs = solve(A, starts; start_parameters = [1.0], target_parameters = targets)
for (result, q) in pairs
    @assert all(z -> only(z)^2 ≈ only(q), solutions(result))
end

iters = solve(A, starts; start_parameters = [1.0], target_parameters = targets,
              iterator_only = true)
@assert sort(only.(collect(real_solutions(iters[2])))) ≈ [-3, 3]
@assert sort(only.(collect(real_solutions(iters[1])))) ≈ [-2, 2]
positive = bitmask_filter(is_positive, iters[1])
@assert only(only(collect(solutions(positive)))) ≈ 2
```

Supply both parameter vectors when you want to track existing points.
If you supply only `target_parameters`, the adapter uses a new start
system and ignores the supplied points. The native interface rejects
this ambiguous call. For a start and target system, the adapter uses
`gamma = 1` by default. This preserves a phase already present in
the equations when you reverse a path.

The standard call returns a result and its target for each entry.
The iterator call returns one iterator for each target, in input order.
Each iterator keeps its own target. Read an iterator from one task at a time.
Keep the supplied start solutions unchanged until you finish.
`bitmask_filter` tracks the selected paths once to build a mask. Reading
the filtered iterator repeats those paths with their original path numbers.

You can supply a result iterator as the starts for another iterator.
An unsuccessful path gives an `:invalid_start` record in the next iterator.
Use `bitmask_filter(is_success, it)` first to skip unsuccessful starts.
The second iterator requests each selected start when it needs it.

An iterator retains no earlier endpoints. It cannot remove duplicate roots
across paths. Use `certify(A, iters[1]; target_parameters = targets[1], summary = true)`
to count distinct certified roots. Check failed paths separately. A summary
only includes endpoints submitted for certification.

To stop after the first regular solution, use
`solve(G, F, starts; stop_early_cb = is_success)`. To recover a partial
result on Ctrl+C, use `catch_interrupt = true`. Check `R.stopped` and
`is_complete(R)` before you use a partial result. For an iterator,
handle interrupts in the loop that reads it.

## Reuse a certification cache

The native interface and the adapter share the same cache. Use one
cache per system. Supply new parameter values for each problem.

```julia
cache = CertificationCache(A)
q = certification_parameters([4.0])
c = certify_solution(A, [2.0], q, cache, 1)
@assert is_certified(c) && is_real(c)
batch = certify(A, [[3.0], [-3.0]], [9.0], cache)
@assert ndistinct_certified(batch) == 2
```

You can also use `certify(A, points, p; cache)`. Use `nothing` for
the parameters of a system without parameters. The optional sixth
argument to `certify_solution` controls the reality check. A value of
`true` still requires real coefficients and real parameters.
Each worker in a batch has a separate workspace. For concurrent calls,
construct separate caches from the symbolic system.

## Monodromy and decomposition

```julia
M = monodromy_solve(A, [1.0], [1.0]; target_solutions_count = 2,
                    seed = UInt32(17), show_progress = false)
@assert nsolutions(M) == 2

@var y
c = x^2 + y^2 - 9
D = nid(System([c*(x+y-3), c*(x-y-1)], [x,y]); seed = UInt32(17),
        show_progress = false, threading = false)
@assert degrees(D) == Dict(1 => [2], 0 => [1])
W = only(witness_sets(D; dim = 1)[1])
@assert membership([[3,0], [2,1]], W; show_progress = false) == [true, false]
```

With `group_action`, both interfaces return one representative per orbit.
Use `equivalence_classes = false` to return every solution. The HomotopyContinuation
option `symmetry` returns every solution by default.
Use `duplicate_check = :certified` for certified comparisons. The function
`ndiscarded_uncertified(M)` counts rejected candidates that failed
certification. Use `ncertified_distinct(M)` to count certified roots.

Use `distance`, `unique_points_atol` or `unique_points_rtol` to group
solutions numerically. A distance can assign two distinct roots to the
same group. HomotopyContinuation checks the full coordinates in insertion order. It
tests a custom distance for the triangle inequality on a few points, as in version 2, and
compares with all points if it fails. Set `triangle_inequality = false` if you are not sure. These options cannot be used
with a group action or with `duplicate_check = :certified`.

Use HomotopyContinuation's [class comparison](README_v3.md#find-one-solution-per-class)
when the equivalence relation is preserved along every path. Supply
`same_class(x, y)` or `same_class(x, y, p)` and set `expected_classes`
or `target_solutions_count` to the number of classes. HomotopyContinuation retains one
representative per class and can eliminate variables during tracking.
An arbitrary numerical `distance` still disables elimination.

Both interfaces use two nodes and three paths per pair for parameter
vectors by default. With a target count, the search stops when it reaches
the target or after 20 rounds without a new solution. Without a target,
both interfaces use connected stopping. This rule checks the loop
permutations and can stop after 20 clean checks. It allows up to 40 rounds
without progress. If the checks do not pass before the limit, the result is
`:inconclusive`. A heuristic stop gives no proof of completeness.

The default parameter graph can add complex conjugates at real nodes,
including when you supply starts or `target_solutions_count`. Set
`conjugation = false` to stay on the components selected by your starts.
Recording permutations disables automatic conjugation. With a target count, the search then
completes the current round, so that the permutations are known for all solutions.

With `stopping = :rounds`, the adapter allows 15 rounds without a new
solution. Native HomotopyContinuation allows five. Set `max_loops_no_progress` to change
the limit. Linear subspace searches retain the original graph and trace test.

The loop schedule can differ from v2. The default `reuse_loops = :all`
uses the HomotopyContinuation scheduler. The value `:none` discards each completed loop.
The value `:random` uses a graph of four random parameter points.
The field `M.statistics.tracked_loops[]` gives a snapshot of the number
of completed cycles. Use `M.statistics.tracked_paths` for the number of
individual path segments.

For a parameter fiber, `verify_solution_completeness(F, points, p)`
uses the numerical trace test. It can return `nothing` if HomotopyContinuation cannot
verify the input points or complete the test.

`witness_sets(D)` groups the irreducible components by dimension in both interfaces. For
the sets before the decomposition, use `witness_supersets(D)`.
`witness_set(F)`, `witness_set(F, L)` and `witness_set(W, L)` work as in version 2, also for
rational equations. For a projective variety, `codim(W)` is the codimension of the variety.
In version 2 it was the dimension of the slice, which is larger by one.

Use `witness_sets(D, d)[d]` for components of dimension `d` in either
interface. Use `ncomponents(D, d)` for their count. The adapter keeps
the HomotopyContinuation decomposition in `D.native`. Its reports contain the path outcomes.
Use `only_irreducible = false` with the adapter to include undecided
groups. For HomotopyContinuation, use `degrees(D; only_irreducible = true)` or
`ncomponents(D; only_irreducible = true)` to exclude them.
`is_irreducible(W)` returns `true` or `:undecided`. Test with
`is_irreducible(W) === true` when you need a Boolean.

Use `regeneration(F; max_codim = k)` to get a vector of witness sets
through codimension `k`. Use `decompose` to split these sets. For affine
sets with path reports, use `D = HomotopyContinuation.regenerate(F)` and `HomotopyContinuation.decompose(D)`.
Both interfaces support [automatic recovery of missing witness points](geometry.md#recover-missing-witness-points).

The adapter keeps square certificates in `W.native.square` when the
slice has extra equations. In this case `certification(W)` returns
`nothing`. Use `nid(F; certify_overdetermined = true)` to require proof
for every equation. Rational inputs always require this proof.
Intersection with a rational equation also excludes the original poles.

`membership(point, W)` can return `missing` if HomotopyContinuation cannot decide.
Check `ismissing` before using this result as a Boolean. The HomotopyContinuation call
`membership(W.native, point)` returns `:member`, `:nonmember` or `:inconclusive`.
Both use the trace test to decide whether witness points are missing. This is numerical evidence.
In both interfaces, `point in W` returns a Boolean and throws an error if the test is inconclusive.
`membership(point, D)` returns the components of a decomposition that contain the point.

## Options and defaults

| v2 call or option | HomotopyContinuation behavior |
|---|---|
| `threading = true` | The default, as in v2. Use all Julia threads. `threading = false` uses one. Use `workers = n` instead to set a limit. Each thread gets its own copy of the system. For your own system types this is a `deepcopy`, as in v2. If that is not safe, define `HomotopyContinuation.worker_system(F::MySystem)` or use `threading = false`. |
| `show_progress = false` | Disable progress display. The HomotopyContinuation option `progress` also accepts an IO stream or callback for solves. The display has the layout of v2 and names the method and start system on its first line. `certify` shows progress by default only on an interactive terminal. |
| `path_info(tracker, x₀, t₁, t₀)`, `path_table` | Available. The table lists, for each step, whether it was accepted, `t`, `Δt`, `|x|` and the precision (`F64`, `DD` or `QD`). The v2 columns `ω`, `|Δx₀|`, `h₀`, `acc`, `μ`, `τ`, `Δx_t` and `Δpred` are not recorded. `path_info(S::Solver, starts, i)` tracks the `i`-th start solution. |
| `solve(F; target_parameters = [p₁, p₂, …])` | Uses the two-step approach automatically: solve once from scratch for random complex parameters (seeded by `seed`), then track those solutions to every target with a parameter homotopy. v2 instead warned and solved each target from scratch. `start_system` and the other start-system options apply to the first step; `transform_parameters`, `transform_result` and `flatten` apply to the second. |
| `tracker_options`, `endgame_options` | Supply HomotopyContinuation's `TrackerOptions` and `EndgameOptions`. A named tuple works too, for example `endgame_options = (only_nonsingular = true,)`. `only_nonsingular` and `endgame_start` have the meaning of v2. The other fields can differ from v2. The adapter maps `max_endgame_steps` to per-segment limits and a total cost budget. A zero budget leaves the paths unfinished. |
| `tracker_options = (parameters = :conservative,)` | Use a smaller initial step, a smaller trust region and slower step growth. |
| `target_solutions_count` | Set the expected monodromy solution count. The HomotopyContinuation name is `expected`. |
| `only_non_zero = true` | The same as `only_torus = true`. |
| `compile` | Remove it. v3 does not compile systems. |
| A misspelled keyword | An error with a suggestion. v2 ignored some of them. |
| `catch_interrupt` | HomotopyContinuation propagates interrupts by default. Set this option to `true` for a partial result. This also works for `monodromy_solve`, whose result then has the status `:interrupted`. |
| `loop_finished_callback` | Use `stop_callback = (nsolutions, norbits, statistics) -> Bool` in `monodromy_solve`. |
| `unique_points(X; group_action = g)` | Same. `multiplicities` and `UniquePoints` also accept `group_action` and `group_actions`. |
| `nsingular(R; counting_multiplicities = true)` | Count all paths to singular endpoints. |

Use one spelling per option. Use the public functions above instead of
depending on the fields or concrete types of v2 results.

HomotopyContinuation uses a spatial index to compare certified roots. For an iterator,
`npaths` counts the paths selected by the mask. `target_iterator_length`
counts the regular endpoints submitted for certification. HomotopyContinuation does not
expose a v2 partition tree. It uses `leaf_size_bound` as a batch size.
The v2 tree settings for boundaries, coordinate, maximum depth and
oversized leaves have no effect. HomotopyContinuation always stores proof enclosures
in full certificates. Use `save(path, C)` for a readable record
of a certification result. The file is for inspection only.

A trace test and `is_irreducible` give numerical evidence. For an
independent check of a trace, use `HomotopyContinuation.certify_parallel_trace`. Its
status can prove that a subset is incomplete.
