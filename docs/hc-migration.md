# Migrating from HomotopyContinuation.jl v2 to v3

Start with `using HomotopyContinuation`. You can call `solve`, `monodromy_solve`, `nid`,
`regeneration`, `decompose` and `trace_test` directly. The examples below
use this interface. See the [manual](src/index.md) and its [solve examples](src/solve_examples.md).

## Does the system describe affine or projective points?

Both v2.24.1 and v3 use the equations to make this choice by default.
**Check one-variable systems and any code that reads `codim(W)`.**
These cases can give different results after migration.

An affine solution is a vector. A projective solution is a direction.
All nonzero multiples of a vector represent the same projective point.
The zero vector has no direction. A chart equation such as `cᵀx = 1`
selects one representative. A different chart can change every coordinate
without changing the point.

For an ordinary polynomial system, check the degree of the terms **within
each equation**. Each equation can have its own degree. Parameters act as
coefficients. For example, `x^2 - a*y^2` is homogeneous in `x, y` if `a` is
a parameter. The equation `x^2 - a` is affine for a generic value of `a`.
With `variable_groups`, check homogeneity separately in each group.

| Input to `solve` | v2.24.1 default | v3 default |
|---|---|---|
| `[x^2 - 1]` | Two affine roots, −1 and 1 | Same |
| `[x]` with one variable | No projective point | One affine root at 0 |
| `[x^2 - y^2]` | Two projective points | Same directions, with ratios `x/y = ±1` |
| `[x, y]` | No projective point | Same. Use `projective = false` to get the affine origin. |

In v3, `projective = :auto` is the default. For `solve` it leaves a single
variable affine. It also leaves a system affine if every group contains
only one variable. Use `projective = true` to require homogeneous polynomial
equations. Use `projective = false` to keep affine coordinates. This choice
can change the dimension of the solution set. For example, `x^2 - y^2 = 0`
in affine space gives two lines. Use `nid` or a slice to study them.
An unsliced affine `solve` throws `FiniteException` in this case.

```julia
using HomotopyContinuation
@var x y z
directions = System([x^2 - y^2], [x, y])
R = solve(directions; seed = UInt32(17), show_progress = false)
ratios = [q[1] / q[2] for q in solutions(R)]
@assert sort(ratios; by = real) ≈ [-1, 1]
@assert nreal(R) == 2
@assert nreal_certified(certify(directions, R; show_progress = false)) == 2

origin = System([x, y], [x, y])
@assert nresults(solve(origin; show_progress = false)) == 0
A = solve(origin; projective = false, show_progress = false)
@assert maximum(abs, only(solutions(A))) < 1e-10
```

For isolated projective roots, `solve`, `monodromy_solve` and `certify`
use a random linear equation with real coefficients to fix the scale
of each group. This preserves real directions. Two calls can use different
scales. Compare ratios within each group, or normalize both points before
you compare coordinates. A numerical test with `is_real` uses a tolerance.
Use `nreal_certified` to count only the roots with a proof of reality.

### Dimensions and witness sets

For `x^2 + y^2 = 5z^2` the projective curve has dimension 1 in a
projective plane of dimension 2. In v2, `codim(W)` included the chart
equation and returned 2. In v3 it gives the geometric codimension, 1.
The degree stays 2. The affine cone has dimension 2 in a space of dimension 3.

```julia
C = System([x^2 + y^2 - 5z^2], [x, y, z])
curve = witness_set(C; seed = 17, show_progress = false)
cone = witness_set(C; projective = false, seed = 17, show_progress = false)
@assert (dim(curve), codim(curve), degree(curve)) == (1, 1, 2)
@assert (dim(cone), codim(cone), degree(cone)) == (2, 1, 2)
```

For this projective conic, `total_degree(C)` reports one missing equation.
The chart already fixes the scale. The curve still needs one slice.

The projective witness keeps a copy of the homogeneous system. You can
add equations to `C` later without changing `curve`. Treat `system(curve)`
as read-only. Use `copy(system(curve))` to edit the equations. Create a
new witness set for the changed system.

For homogeneous equations in several declared groups, `solve` can use one
chart per group. For a product of projective spaces, use `projective_nid`
or `projective_witness_sets`. The ordinary `nid` and `witness_set` require
an explicit choice for these systems. Use `projective = false` for the affine cone.

### What counts as an isolated point after another intersection?

If the first intersection gives a surface and a line, the next equation
can cut the line at a point on the surface. If that point belongs to a
curve or surface in the full intersection, it is not isolated. As in v2,
`intersect` keeps the full equations for the next hypersurface cut on
the lower-dimensional part. In v3, look for `W.residual` in this case.
The components of `decompose(W)` keep this flag.
Use `intersect(W, h; residual = false)` to cut the selected set alone.
The [witness set example](src/witness_sets.md) shows why the counts differ.

## Does the computation change?

Yes. The same geometry can give different path counts, timings, order of
solutions and last digits. Compare residuals and sets of roots. For projective
points compare ratios using a nonzero coordinate in each group.

- **Start systems.** With no supplied starts, v2 used `:polyhedral` by default
  and `:total_degree` for declared variable groups. V3 uses `:auto`. It can
  select a polyhedral, total-degree or multihomogeneous start system. It can
  also eliminate variables before tracking. Use `tearing = :none` to disable
  that step. To compare runs, select the same start system and pass the same
  options to `paths_to_track` and `solve`. If you omit the target values,
  `paths_to_track` uses generic complex parameters. A coefficient can vanish
  at a specific target and change the path count. Supply `target_parameters`
  to count the paths for that target.
- **Phases.** In both versions `solve(G, F, starts)` uses `gamma = 1` by
  default. In v3 `gamma = nothing` selects a random phase for this call.
  A direct `solve(F; start_system = :total_degree)` selects its own phases
  in v3. Remove the v2 `γ` or `gamma` option from that call.
- **Tracking and certification.** V3 can retry paths and check endpoints with
  interval arithmetic. A certificate proves a root near an endpoint. It does
  not prove which start led to it. Inspect the path records separately.
- **Randomness.** A fixed seed helps repeat a run within a version. The two
  versions can draw different charts, slices or start systems with the same seed.

For example, the start system changes the amount of work for the same equations.

```julia
P = System([x^2 + y - 1, x*y - 1], [x, y])
@assert bezout_number(P) == 4
@assert paths_to_track(P; start_system = :polyhedral) == 3
@assert paths_to_track(P; start_system = :total_degree) == 4
```

## Other defaults

- `solve`, `monodromy_solve` and `nid` draw a new random seed for each call.
  Use `seed = seed(R)` to repeat a computation. With `checkpoints` the default seed is fixed.
- If you use `solve(S, starts)` with a reusable solver, the result records
  the seed used to construct `S` when available. It labels this value
  `construction_seed`. Use the same seed when you construct the next solver.
  `R.start_system` gives the method that generated the starts. It is `:none`
  when the method is unknown.
- `solve` returns a `Result` with one `PathResult` per path. If there are too
  few equations for isolated solutions, `solve(F)` throws a `FiniteException`.
- `nsingular(R)` counts distinct singular solutions of a stored result.
  Use `counting_multiplicities = true` to count all paths to them.

## Displays and progress

Use `progress` in new code. Existing calls with `show_progress` still work.
For example, `progress = false` disables the meter. Pass an IO stream to
record progress or a function to process each event. Use one keyword per
call. The phase time covers one stage of a solve. A completed progress
bar means that all items have a result. Check the counts for the number
of successful paths and certificates.

Julia uses a short description in a list or with `println`. Use `display(R)`
or `show(stdout, "text/plain", R)` for the detailed view. The display of
`statistics(R)` omits empty categories. The properties are still available.
Use `solution(r)` to get all coordinates of a path result. The preview
rounds the coordinates without changing their values in memory.

The heading for a witness set identifies the affine or projective geometry.
For a projective variety in `n` homogeneous coordinates, the ambient
projective dimension is `n - 1`. The dimension in the heading is `dim(W)`.
These display changes do not change the slice or the interpretation of a point.

The monodromy estimate uses repeated discoveries. The order of parallel
batches can change the estimate. A finite estimate is at least the number
of solutions found. For the number of distinct certified roots, use
`ndistinct_certified(certification(M))` when the monodromy result `M`
has a certificate.

The certification summary separates proven real roots, proven nonreal roots
and roots whose reality is undecided. The last category has a root proof.
An uncertain path endpoint has no accepted solution. Use
`show(IOContext(stdout, :limit => false), "text/plain", c)` for the complete
intervals of certificate `c`. The solution and parameter files keep their
existing read and write formats. The saved certificate report still contains
the candidate and the full intervals for each certified root.

## Replacements for v2 settings

| v2 | v3 |
|---|---|
| `CompiledSystem`, `MixedSystem`, `CompiledHomotopy`, `MixedHomotopy` | Call `fixed` for interpreted evaluation. |
| `set_default_compile` | Remove this call. |
| `TrackerParameters` and its constants | Use `TrackerOptions` or `tracker_options = (parameters = :conservative,)`. |
| `BSPPartition`, `bsp` and the tree statistics | Version 3 uses a spatial index. Use the iterator counts below to inspect the work. |

### Imports and endgame limits

Replace `using HomotopyContinuation.HCCompat` with `using HomotopyContinuation`.
The separate module is gone. Scripts that already use the v2 import need
no change to that line. Keep `bezout_number(F)` for the total-degree bound.
The package also exports `UniquePoints`, `search_in_radius` and `add!`.
If another package exports one of these names, qualify it, for example
`HomotopyContinuation.add!`.

Remove `max_endgame_steps`. To reproduce the limits that the former module
set for a nonnegative integer `n`, pass the following options to `solve`.

```julia
n = 300
k = max(1, n)
limits = EndgameOptions(finish_budget = k, segment_budget = k,
    confirm_budget = k, max_total_cost = n)
@assert limits.max_total_cost == n && limits.segment_budget == k
```

The three step limits must be positive. They apply to the direct finish,
each sampling segment and confirmation, respectively. A positive
`max_total_cost` limits the cumulative work of the Cauchy search. The
tracker charges more units for higher precision. A limit of 300 units
therefore does not mean 300 steps. The search checks the cost between
segments, so the last segment can take the total past the limit.

For `n = 0`, use `EndgameOptions(max_total_cost = 0)`. Tracking can reach
the boundary. Paths that enter the endgame then fail with zero endgame
steps and `confirmation = :budget_exhausted`. To track regular paths to the
target without an endgame, use `solve(H, starts; endgame = false)`.

```julia
stop_at_boundary = EndgameOptions(max_total_cost = 0)
R = solve(System([x^2 - 1], [x]); start_system = :total_degree,
    tearing = :none, endgame_options = stop_at_boundary, seed = 17)
@assert nfailed(R) == 2 && isempty(solutions(R))
@assert all(r -> r.endgame.steps == 0 && r.endgame.confirmation === :budget_exhausted, R)
```

## Other interface changes

- `AffineChartSystem`, `AffineChartHomotopy`, `CompositionSystem`,
  `FixedParameterSystem`, `FixedParameterHomotopy`, `StraightLineHomotopy` and
  `SemialgebraicSetsHCSolver` are constructor functions. For dispatch, use
  the type of the returned object. `Intrinsic` and `Extrinsic` are coordinate types.
- Use `polyhedral(support, target_coeffs)` for a support and coefficients.
  The v3 algorithm selects its own intermediate coefficients. It has no
  three-argument form with user-specified intermediate coefficients.
- ModelKit uses its own symbolic representation. Evaluation does not
  accept the SymEngine `bits` option.
- As in v2, `real_solutions` and `nreal` include finite singular roots.
  Add `only_nonsingular = true` to exclude them. Filters on a vector of
  path results retain all selected paths because a vector has no clusters.
- `solve` screens explicit coefficient and parameter starts for large
  residuals before tracking. It allows approximate input. Single-path
  tracking checks the Newton correction. Neither check certifies a root.

## Solve and check the roots

```julia
using HomotopyContinuation
@var x p
F = System([x^2 - 4], [x])
R = solve(F; show_progress = false, threading = true, seed = UInt32(17))
@assert sort(only.(real_solutions(R))) ≈ [-2, 2]
@assert length(results(R; only_real = true, only_nonsingular = true)) == 2

C = certify(F, R; show_progress = false, threading = true)
@assert distinctness_proven(C) && ndistinct_certified(C) == 2
```

`solve([x^2 - 4])` also works. Use `solution(r)` for a single record.
By default, `results(R)` selects one record per finite solution and
`solutions(R)` selects regular solutions. Set `only_nonsingular = false` to
include singular solutions. Set `multiple_results = true` to retain repeated paths.

### Read the result and check uncertain endpoints

For a stored `Result`, v3 excludes uncertain endpoints from `results(R)`,
`solutions(R)` and `real_solutions(R)`. The same rule applies to `nresults(R)`,
`nsolutions(R)`, `nreal(R)` and the solution counts in `statistics(R)` and
the first line of the display. Use `sprint(show, MIME"text/plain"(), R)`
for the full display, which reports uncertainty separately.

The solver records positions in `R.unsure` when it cannot confirm convergence
or distinguish nearby roots. Inspect these records with
`path_results(R)[R.unsure]`. Use `path_results(R)` for every path, including
failures, or `results(R; only_finite = false)` to include uncertain records
in a selection. Check `R.conflicts` for groups of coincident endpoints.

Use `ndistinct_certified(C)` to count the distinct roots proved by `certify`.
This count alone does not establish that the list is complete.

As in v2, `is_success(r)` for a `PathResult` accepts finite singular
solutions. Use `is_nonsingular(r)` to require a regular solution. The
readable v2 properties include `r.solution`, `r.path_number`, `r.return_code`,
`r.accuracy` and `r.condition_jacobian`. At a finite singular endpoint,
`r.return_code` is `:success` and `r.singular` is `true`.

The functions `solution`, `accuracy`, `residual`, `cond`, `winding_number`,
`multiplicity`, `steps`, `accepted_steps`, `rejected_steps`, `path_number` and
`last_path_point` read the data of one path. The path goes from `t = 1` to
`t = 0`. Use `start_solution(r)` for the start coordinates. The pair `(x, t)`
from `last_path_point(r)` gives the point and path parameter at the start of
the endgame. Use `valuation(r)` to estimate how each coordinate varies near
the target. For `x(t) ≈ a*t^v` the estimate is `real(t*x′(t)/x(t))`.
An undefined estimate gives `NaN`. These three calls can return `nothing` if
the corresponding data is unavailable.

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
@assert is_success(r) && solution(r) ≈ [2]
@assert is_invalid_startvalue(track(T, [100.0]))
```

`track(T, x)` returns a `TrackerResult`. Use `EndgameTracker` for singular
endpoints or diverging paths. It returns a `PathResult`. See the
[low-level tracker API](src/tracker.md#low-level-api) to follow individual steps.

For a symbolic `Homotopy`, continue to use `Tracker(H)`. On native Julia,
`Tracker(H)` automatically wraps custom solver homotopies in
`HomotopyContinuation.OpaqueHomotopy` so different homotopy types
[share a single compiled scalar tracker](src/tracker.md#custom-homotopies).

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

An iterator tracks one start at a time. It cannot compare paths to
detect collisions. For automatically generated starts, v3 uses the
strict predictor and step rules with the default tracking options.
Use `ndistinct_certified(certify(F, it))` to count distinct certified
roots. This count cannot prove that the iterator found every root.

Supply both parameter vectors when you track an explicit list of points.
For `solve(A, starts; target_parameters = q)` with a vector of starts
and no start parameters, both versions discard the vector and solve
at `q` from scratch. This can change the number of roots you get.
For example, one start at `p = 1` tracks to one root at `p = 4`.
A fresh solve at `p = 4` finds both roots.

```julia
one_start = [[1.0]]
tracked = solve(A, one_start; start_parameters = [1.0], target_parameters = [4.0])
fresh = solve(A, one_start; target_parameters = [4.0])
@assert only(only(solutions(tracked))) ≈ 2
@assert sort(only.(real_solutions(fresh))) ≈ [-2, 2]
```

For a `ResultIterator` with stored target parameters, `solve` uses those
parameters as the new start unless you specify another start.

```julia
next_it = solve(A, iters[1]; target_parameters = [9.0], iterator_only = true)
C = certify(A, next_it)
@assert npaths(C) == target_iterator_length(C) == ndistinct_certified(C) == 2
```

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

Use one cache per system. Supply new parameter values for each problem.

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

Use `solutions(M)` for the coordinates. Use `results(M)` to inspect the
path records in that order. Each record describes only the last
segment that led to a solution. If the solver tracks solutions back to
the original parameters, the records come from that return solve.
Otherwise, an accepted start has zero steps and retains its starting
coordinates. A symmetry or conjugate image without an incoming path has
zero steps and no start solution. After variable elimination, the path
starts in reduced coordinates and the final solution uses the original
coordinates.

With `group_action`, the solver returns one representative per orbit.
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

A search can find the requested number of points at other parameter values.
After tracking back, v3 applies the same distance and tolerances at the
requested parameters. If two points now belong to one group, v3 keeps one
representative. A run that would otherwise be complete reports
`:incomplete_return` in this case.

Use HomotopyContinuation's [class comparison](README_v3.md#find-one-solution-per-class)
when the equivalence relation is preserved along every path. Supply
`same_class(x, y)` or `same_class(x, y, p)` and set `expected_classes`
or `target_solutions_count` to the number of classes. HomotopyContinuation retains one
representative per class and can eliminate variables during tracking.
An arbitrary numerical `distance` still disables elimination.

The solver uses two nodes and three paths per pair for parameter
vectors by default. With a target count, the search stops when it reaches
the target or after 20 rounds without a new solution. Without a target,
the solver uses connected stopping. This rule checks the loop
permutations and can stop after 20 clean checks. It allows up to 40 rounds
without progress. If the checks do not pass before the limit, the result is
`:inconclusive`. A heuristic stop gives no proof of completeness.

The default parameter graph can add complex conjugates at real nodes,
including when you supply starts or `target_solutions_count`. Set
`conjugation = false` to stay on the components selected by your starts.
Recording permutations disables automatic conjugation. With a target count, the search then
completes the current round, so that the permutations are known for all solutions.

With `stopping = :rounds`, the solver allows five rounds without a new
solution. Set `max_loops_no_progress` to change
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

`witness_sets(D)` groups the irreducible components by dimension. For
the sets before the decomposition, use `witness_supersets(D)`.
`witness_set(F)`, `witness_set(F, L)` and `witness_set(W, L)` work as in version 2, also for
rational equations. For a projective variety, `codim(W)` is the codimension of the variety.
In version 2 it was the dimension of the slice, which is larger by one.

For the special affine line in [Breiding, Example 2.7](https://arxiv.org/pdf/2608.01966),
`witness_set(W, L)` returns one finite point. The second path goes to infinity.
The result has `coverage === :partial`. Its point count is one. The degree
of the original surface is still two. Use `move_slice(W, L)` to require one
regular endpoint for every start. Both calls reject unresolved paths.

The numerical geometry algorithms can classify a path as going to
infinity without a separate confirmation. This decision is a heuristic.
Such a path contributes no finite solution. An uncertain endpoint
also contributes no solution.

Use `witness_sets(D, d)[d]` for components of dimension `d`.
Use `ncomponents(D, d)` for their count. The field `D.reports` contains
the path outcomes. Set `only_irreducible = false` in `witness_sets`,
`degrees` or `ncomponents` to include undecided groups.
`is_irreducible(W)` returns `true` or `:undecided`. Test with
`is_irreducible(W) === true` when you need a Boolean.

Remove the v2 keyword `is_irreducible` when you construct a witness set.
V3 checks the partition with a trace test. For one witness set, use
`D = decompose(W)` to keep the reports. Use `components(D)` for the
vector that v2 returned. For a vector of sets, `decompose(sets)` still
returns a vector.

Use `regeneration(F; max_codim = k)` to get a vector of witness sets
through codimension `k`. Use `decompose` to split these sets. For affine
sets with path reports, use `D = HomotopyContinuation.regenerate(F)` and `HomotopyContinuation.decompose(D)`.
For rational systems, both stages and `nid` use the polynomial numerators.
They exclude points where a denominator can vanish in the certified box.
For homogeneous input, the dimension is projective. For example, the
surface and curve in Section 5.3 of the paper have dimensions two and one
in projective three-space.

Equation order can affect regeneration. In Examples 5.2 and 5.4, v3 can
remove the explicit square in `[(x - 1)^2, x - 1]` and recover the line for
all three settings of `sorted`. Use `sorted = :randomized` to mix equations
when repeated factors cause problems. This can increase the path count.
If a path fails or two regular endpoints still coincide after retracking,
v3 can repeat the entire intersection. Set `max_trials_u_homotopy = 1` to
limit it to one attempt. A numerical retry is not a path certificate. Use `diagnose(D)` to check
for unresolved paths even when the degree table looks correct.

### How does v3 check the witness sets?

The [v2.24.1 implementation](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl)
and v3 both move a slice, change the auxiliary equation and move the slice back.
These differences can change the work and the result of a numerical test.

| Step | v2.24.1 | v3 |
| --- | --- | --- |
| Order the equations | For rational equations, count the points left on each test line after exclusion of poles. | Order the reduced numerators by polynomial degree. Check the original denominators on the witness boxes. |
| Track projective points | Use homogeneous slices and a random linear form in the auxiliary equation. | Choose an affine chart. Keep the chart equation separate when mixing the other equations. If membership fails near the edge of the chart, the solver can repeat the test in another chart. |
| Check for missing points | Test the trace after each intersection. Use monodromy if the test fails. | Check the intermediate sets. Standalone regeneration also checks the final intersection. In `nid`, decomposition checks the final sets. |
| Split a witness set | Test the trace with parallel slices. | Compare the slopes of the trace. Check a second slice direction for a proper subgroup or a supplied or partial sample below the degree bound. |

For `[a*c, b*c]`, the solutions are the union of `c = 0` and
`a = b = 0`. In Example 5.3, the first part is the quartic surface.
After v3 retains that surface, two witnesses remain. The next equation
`b*c` has degree seven. The solver tracks fourteen paths. Six endpoints
give the curve witnesses. The membership test places the eight singular
endpoints on the surface. In this case, `diagnose(D)` reports `:recovered`.

The solver checks the partition with a trace test. This test gives
numerical evidence. A certificate for a merge loop applies to the paths
in that loop. For projective loops, v3 uses the base slice offset to set
the scale. A point close to the chart boundary can have very large coordinates.

For example, the line `y = 1` cuts `y = x^4` at four points. If you supply
only `x = 1` and `x = -1`, the two x coordinates still sum to zero on
parallel slices. A tilted slice exposes the missing pair. See
[recovery of missing witness points](geometry.md#recover-missing-witness-points).
Neither test can find a component with no starting point.

The same issue affects membership. The two supplied points alone cannot
exclude the point `[im, 1]` from the curve. If the paths miss the point
and the tilted trace fails, `membership([im, 1], W)` returns `missing`.
After recovery, all four points belong to the same component.

Julia serialization now saves the chart with the system. The v3 reader
accepts older files. If the file omitted the chart, recompute the projective
witness set before using its slice. Older readers cannot read the new chart data.

### How do I inspect the result?

`results(W)` returns the path records in the order of `solutions(W)`, or
`nothing` for sets without records. `W ∩ h` and `W ∩ V` return one witness
set if the intersection has one nonempty slice, or a vector otherwise.
Use `intersect_witness_sets` to get a vector of individual components.

For two witness sets, `intersect(W, V)` decomposes the combined system.
It checks the resulting components for membership in both inputs.

The solver keeps square certificates in `W.square` when the
slice has extra equations. In this case `certification(W)` returns
`nothing`. Use `nid(F; certify_overdetermined = true)` to require proof
for every equation. Rational inputs always require this proof.
Intersection with a rational equation also excludes the original poles.

`membership(point, W)` can return `missing` if HomotopyContinuation cannot decide.
Check `ismissing` before using this result as a Boolean. The HomotopyContinuation call
`membership(W, point)` returns `:member`, `:nonmember` or `:inconclusive`.
`point in W` returns a Boolean and throws an error if the test is inconclusive.
`membership(point, D)` returns the components of a decomposition that contain the point.

For `membership(point, W)`, the v2 defaults are `atol = 1e-14` and
`rtol = sqrt(eps())`. The comparison radius is
`max(atol, rtol * norm(point, Inf))` in chart coordinates. A zero radius
requires exact equality of the computed coordinates. V2 used a strict
comparison that excluded even an exact match at zero radius.

The status call `membership(W, point)` uses
`tol * max(1, norm(point, Inf))` with `tol = 1e-8` by default.
To use this rule in both calls, specify the same positive `tol` and
omit `atol` and `rtol`.

Use `membership(points, W)` to check a list in input order. For affine
queries, v2 chose one random slice direction for the list. It moved the
slice and stopped at the first matching endpoint.

V3 can avoid these moves for a complete polynomial intersection. It first
checks that the number of distinct certified witnesses reaches a degree
bound. For example, a generic line cuts the parabola `y = x^2` at two
points. With both witnesses, v3 can certify a root on a slice through the
query. The entire root enclosure must fit within the requested tolerance.
If an equation excludes the entire tolerance region, v3 can reject the
point. A small residual alone cannot establish membership.

If the test cannot decide, v3 moves the slice and checks the paths. The
same applies to checkpoint replay. For a supplied sample, v3 can use a
trace test before it excludes a point. This gives numerical evidence of
completeness. V3 reuses this evidence within the list. It still checks
the endpoints for each query. A small move with up to eight witnesses
can reuse the same tracking workspace.

## Options and defaults

| v2 call or option | HomotopyContinuation behavior |
|---|---|
| `threading = true` | The default, as in v2. Use all Julia threads. `threading = false` uses one. Use `workers = n` instead to set a limit. Each thread gets its own copy of the system. For your own system types this is a `deepcopy`, as in v2. If that is not safe, define `HomotopyContinuation.worker_system(F::MySystem)` or use `threading = false`. |
| `show_progress = false` | Disable progress display. The HomotopyContinuation option `progress` also accepts an IO stream or callback for solves. The display has the layout of v2 and names the method and start system on its first line. `certify` shows progress by default only on an interactive terminal. |
| `path_info(tracker, x₀, t₁, t₀)`, `path_table` | Available. The table lists, for each step, whether it was accepted, `t`, `Δt`, `|x|` and the precision (`F64`, `DD` or `QD`). The v2 columns `ω`, `|Δx₀|`, `h₀`, `acc`, `μ`, `τ`, `Δx_t` and `Δpred` are not recorded. `path_info(S::Solver, starts, i)` tracks the `i`-th start solution. |
| `solve(F; target_parameters = [p₁, p₂, …])` | Uses the two-step approach automatically: solve once from scratch for random complex parameters (seeded by `seed`), then track those solutions to every target with a parameter homotopy. v2 instead warned and solved each target from scratch. `start_system` and the other start-system options apply to the first step; `transform_parameters`, `transform_result` and `flatten` apply to the second. |
| `tracker_options`, `endgame_options` | Supply `TrackerOptions` and `EndgameOptions`. A named tuple works too, for example `endgame_options = (only_nonsingular = true,)`. `only_nonsingular` and `endgame_start` keep their v2 meanings. See [endgame limits](#imports-and-endgame-limits) to replace `max_endgame_steps`. |
| `tracker_options = (parameters = :conservative,)` | Use a smaller initial step, a smaller trust region and slower step growth. |
| `target_solutions_count` | Set the expected monodromy solution count. The HomotopyContinuation name is `expected`. |
| `only_non_zero = true` | The same as `only_torus = true`. |
| `compile` | Remove this deprecated option. `solve`, `fixed`, `certify`, `witness_set` and `monodromy_solve` accept `true`, `false`, `:all`, `:none` and `:mixed`. All settings use the v3 interpreter. |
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
The iterator method of `certify` accepts the deprecated options `boundaries`, `coordinate`,
`max_depth` and `certify_oversized_leaves`. Remove them. They have no effect on
certification. HomotopyContinuation always stores proof enclosures
in full certificates.

**Files from v2.** Keep using `read_solutions` and `read_parameters`.
The writers keep the v2 count, blank lines and two columns for each coordinate.
Both readers accept the Boolean values `false` and `true` that Julia writes
for some coordinates. For example, `im` can appear as `false true`.
The v3 readers check the counts and the dimensions of the points.
Correct inconsistent files before you import them. See the
[file example](src/misc.md#storing-solutions-and-parameters).

As in v2, `save(path, C)` writes a certificate report and returns `path`.
The summary and individual certificates precede the v3 class information.
A class groups certificates that prove the same zero. Unresolved pairs
can reduce the final number of distinct zeros. The report can contain
disks or Arb intervals. Neither release has a reader for this report.
To use the points again, call `write_solutions(file, distinct_solutions(C))`
after you check `distinctness_proven(C)`. This saves coordinates only.
Keep the equations and parameter values to certify the points again.

A trace test and `is_irreducible` give numerical evidence. For an
independent check of a trace, use `HomotopyContinuation.certify_parallel_trace`. Its
status can prove that a subset is incomplete.
