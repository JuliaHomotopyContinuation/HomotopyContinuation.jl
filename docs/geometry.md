# Numerical algebraic geometry

Use `nid` to compute numerical witness sets and split them into groups.
The default method intersects with one equation after the other. Use the method
`:slices` for components with multiplicities, or to check the result. See
[choose a method](#choose-a-method), the
[research report](numerical_algebraic_geometry.md) for the papers and
[reference calculations](../benchmarks/nag/README.md) for the test systems. The
[algorithm index](algorithm_tests.md) links each method to a source and a test.

## Compute a decomposition

```julia
using HomotopyContinuation
@var x y
c = x^2 + y^2 - 9
F = System([c*(x+y-3), c*(x-y-1)], [x,y])
store = DirectoryCheckpoints(mktempdir())
D = nid(F; method = :u_regeneration, seed = 17, checkpoints = store)

[(dim(W), degree(W), W.trace_status) for W in components(D)]
# [(1, 2, :heuristic_complete), (0, 1, :not_applicable)]
only(components(D, 0)).points
# One point near (2,1)
```

The two equations share the circle. Away from the circle both linear
factors must vanish. Their intersection is (2,1). A generic line cuts
the circle in two points. Use `D.reports` to inspect the paths behind
this result. A singular path can end on the circle during a search
for isolated roots.

`witness_sets(D)` returns a dictionary from the dimension to the witness sets of the
irreducible components. `components(D)` returns all candidate components as a vector
and `witness_supersets(D)` the sets before the split. Each `WitnessSet` stores the original
system, the equations for tracking, the slice, the points and the
certification result. `degree(W)` counts the distinct witnesses found.
If the set is incomplete, that count can underestimate the degree.
Use `results(W)` for the retained path records or `solutions(W)` for the points.
A set without path records returns `nothing` from `results(W)`.
By default, `degrees(D)` and `ncomponents(D)` count only groups classified
as irreducible. Set `only_irreducible = false` to include undecided groups.

Without checkpoints, `nid` draws a random seed for each call. Specify
`seed = seed(D)` to repeat the computation.

Use `max_codim = k` to search through codimension `k`. All methods
apply the limit before they track paths at higher codimension. Regeneration
continues to check containment against every remaining input equation.
The limit can exclude components. An empty result for a limited search
does not show that the full system has no solutions.

## Watch a calculation

On an interactive terminal, `solve`, `monodromy_solve` and `nid` display
progress on standard error. Run the [three examples](../benchmarks/nag/terminal_progress.jl)
from the repository root.

```sh
julia --project=. -t4 benchmarks/nag/terminal_progress.jl
```

The display follows the layout of HomotopyContinuation v2. The first line
reads `method  /  stage`. For `solve` the method includes the start system. Below it come a bar or
spinner and right-aligned counts. For example:

```text
solve · polyhedral  /  tracking
Tracking 864 paths...  ━━━━━━━━────────  432/864  50%  ETA: 0:00:09
                  # paths tracked: 432
  # non-singular solutions (real): 432 (0)
      # singular endpoints (real): 0 (0)
         # total solutions (real): 432 (0)
```

* **Standard solve.** The bar counts the paths in the current phase:
  tracking, endgame or certification. The counts give the regular and
  singular endpoints and how many of them are real. The final frame adds
  the distinct certified solutions and the failed paths.
* **Many parameters.** `solve(F, S; target_parameters = [...])` counts the
  solved parameters, the tracked paths and the results.
* **Certification.** `certify` counts the processed, certified and distinct
  solutions. With a `ResultIterator`, it also shows the phase, the length of
  the start iterator and the certificates that were moved to disk.
  The default `show_progress = :auto` shows the display only on an
  interactive terminal.
* **Monodromy.** The counter shows the solutions found, or the orbits under
  the group action. The counts give the tracked paths, the new solutions
  in the current (last) loop, the generated loops (without change), an
  estimate of the number of solutions and the failed paths.
  A heuristic stop does not establish completeness.
* **Decomposition.** The block "Computing witness sets..." shows the current
  hypersurface or slice, the current path tracking or membership test and
  the number of witness points in each dimension. The block "Decomposing
  N witness sets" shows the current witness set, the points left to
  classify, the monodromy or trace test status and the degrees of the
  components found. A partial result ends with a yellow status line; see
  `diagnose(D)`. The [optional check after decomposition](#check-component-groups-after-decomposition)
  calculates the certified permutation groups.
* **Intersection and membership.** `intersect_witness_sets` and
  `membership(points, W)` with `show_progress = true` show a spinner,
  the status and the points checked.

Retries and checkpoints add a count of their own.

### Estimated time remaining

While a bar runs, the line shows `ETA: h:mm:ss`. When it is done, it
shows the elapsed time `Time: h:mm:ss`. The estimate covers the current
phase, the current leg of a slice move or intersection, the solutions or
orbits needed to reach a monodromy target, or the witnesses that still
need to pass the trace test.

HomotopyContinuation divides the remaining count by the measured rate. It starts a new
measurement when the phase changes or a checkpoint restores work. During
discovery the estimate excludes the initial solutions. Without an
estimate, the line shows the elapsed time. The estimate does not include
later phases or future retries. A callback receives `eta_scope` and
`eta_seconds`. The value `nothing` means that no estimate is available.

The live display clips long rows. After a resize, the next frame starts
below the old one. This can leave an earlier frame in the scrollback.
If the terminal has fewer than two rows or columns, the display waits for
more space. Use `live = false` for a plain log when other tasks also
write to the same terminal.

### Decomposition with checkpoints

Run the [example with two spheres, two parabolas, two lines and one point](https://arxiv.org/pdf/1010.3129#page=12)
from the repository root. Supply a directory to keep the checkpoints.
Repeat the same command after an interruption.

```sh
julia --project=. benchmarks/nag/literature/demo.jl alrashed_ex511_spheres_parabolas u_regeneration ./sphere-run
```

The display during the intersection with the last equation looks like this.

```text
u-regeneration  /  computing witness sets
◑ Computing witness sets...    Time: 0:00:30
                            Status: 
       Intersect with hypersurface: 3 / 3 (equation 3, degree 9)
                       Track paths: 0 / 9
  Current number of witness points:  
                       Dimension 2: 4
                       Dimension 1: 7
      Checkpoints (saved / reused): 7 / 0
```

The equations are sorted by degree, so the equation number can differ from the
position in `F`. An explicit `order` changes the sequence. The method `:slices`
shows the current slice instead. The time includes compilation.

Each bar counts one batch sequence, homotopy or trace check. It cannot
predict the number of monodromy loops. During partitioning, the display
shows the current witness set, its status and the degrees found. A retry
can change the partition. Checkpoint counts include saved stages
and batches. They do not measure disk space.

```text
u-regeneration  /  done
✓ Computing witness sets...    Time: 0:00:30
                            Status: done
  Current number of witness points:  
                       Dimension 2: 4
                       Dimension 1: 6
                       Dimension 0: 1
✓ Decomposing 3 witness sets    Time: 0:00:14
          Decomposing witness set: 3/3
                           Status: done
  Degrees of components of dim. 2: 2,2
  Degrees of components of dim. 1: 2,2,1,1
  Degrees of components of dim. 0: 1
     Checkpoints (saved / reused): 14 / 0
```

This is the expected result. `diagnose(D)` has the status `:recovered`. Some paths end at
singular points, and `nid` has checked that these points lie on components of larger dimension.

| Option | Behavior |
|---|---|
| `progress = :auto` | Default for all three calls. Stay silent on a redirected stream or a dumb terminal. The two solvers suppress the panel for runs shorter than 0.4 seconds. |
| `progress = false` | Disable reporting. |
| `progress = true` | Use standard error. Print a plain log if redirected. |
| `progress = io` | Use the supplied stream. A file receives plain text. |
| `progress = TerminalProgress(stderr; color = false, interval = 0.25)` | Limit the display to four intermediate frames per second. Use `live = false` to disable cursor motion. The default respects `NO_COLOR`. |
| `progress = e -> push!(events, e)` | Receive events in sequence. Each event has `kind` and elapsed seconds in `elapsed`. The two solvers can call the function from a worker task. An exception stops the calculation. |

The same options work with `witness_superset`, `regenerate` and
`decompose`. These individual operations stay silent unless a caller
requests progress. Display options do not affect checkpoint keys.

```julia
events = NamedTuple[]
D = nid(F; progress = e -> push!(events, e), checkpoints = store, seed = 17)
filter(e -> e.kind in (:layer, :witnesses, :retry, :components), events)
```

## Choose a method

| `method` | Start and continuation | Checkpoint unit |
|---|---|---|
| `:slices` | Randomize the equations to the required codimension. Solve each dimension independently. | Batches during tracking and endgames, then the slice result |
| `:regeneration` | Intersect one equation at a time. Start the new equation from a product of general linear forms. | A batch per factor move and polynomial deformation |
| `:u_regeneration` (default) | Intersect one equation at a time. Lift each witness to the roots of unity. Move the slice, deform the equation and project back. | A batch per homotopy |

`nid` uses `:u_regeneration` by default. It uses `:slices` if you pass one of the
options `dimensions`, `start_system` or `endgame_options`, which only `:slices` has.

`:regeneration` and `:u_regeneration` use the same routine for the
intersection with a hypersurface h = 0 of degree d. They differ in the start
equation h₀. It is a product of d linear forms, or uᵈ − 1 with one more variable u.

1. Hom1 moves the slice until the given witnesses are zeros of h₀.
2. Hom2 deforms h₀ to h on a fixed slice.
3. Hom3 moves the slice back and removes u. `:regeneration` does not need it.

After Hom1, a short part of each path of Hom2 is tracked. If this fails, a new
random slice or new linear forms are used, up to five times. Set
`max_trials_u_homotopy` to change this limit. The last attempt keeps the paths that
succeed, marks the result as partial and prints a warning. `warning = false` hides it.

### Components with multiplicities

Regeneration starts paths at witness points. Path tracking needs a Jacobian of full
rank there. Therefore regeneration finds only the reduced components of V(F), and only
if the components of the first equations from which they arise are reduced, too. See
Remark 2.5 and Theorem 5.1 in [arXiv:2608.01966](https://arxiv.org/abs/2608.01966).

`nid` checks every singular endpoint of Hom2. If it lies on a component of larger
dimension, nothing is lost. Otherwise the result is marked as `:partial`. You have two options.

* `nid(F; method = :slices)` finds components with multiplicities. There the singular
  points are only the endpoints of paths, and they are deflated afterwards.
* `nid(F; sorted = :randomized)` replaces the equations by a random triangular system: with
  decreasing degrees, the i-th equation is a combination of the equations from the i-th on. This
  is enough if the components are reduced but an intermediate step is not (Proposition 5.3).
  The equations of largest degree come first, so this can be much slower.

For example, V(F) for the cyclic 4-roots consists of two reduced curves of degree 2.
The default finds none of them and reports `:partial`. Both options find them.

See the [implementation](../src/numerical_algebraic_geometry/regeneration.jl). The two equation-by-equation
methods keep contained witnesses in their original dimension. This
containment test uses numerical residuals at the supplied generic points.
An exceptional slice can give a wrong decision. Repeat the test with a
fresh seed if the geometry is uncertain.

Use `witness_superset(F)` or `regenerate(F)` to stop before
partitioning. Use `decompose(D)` to run the split. Supply `target_parameters`
to fix a parameterized system. Set `max_paths` to limit each initial solve
or new cut. The limit applies separately to each stage.

## Diagnose a result

```julia
report = diagnose(D)
report.status
report.events
```

The Julia display includes a summary for a partial result or a retry.
For example, if an event refers to report 5, inspect `D.reports[5]`.
Indices in a path event refer to the starts of that homotopy, the field `leg` of the report. In a partition
event they refer to the witnesses in that dimension. The outcome of a
successful retry applies only to the indicated stage.

Use `retry = false` to disable the extra recovery attempts in `nid`.
The underlying solver still performs its usual path checks. See
[automatic recovery](checkpoints.md#automatic-recovery) for the limits.

## Recover missing witness points

The slice `y = 0` meets the parabola `y = x² - 1` at two points.
This example supplies only one of them.

```julia
using HomotopyContinuation
@var x y
F = System([x^2 - y - 1], [x, y])
L = LinearSubspace(ComplexF64[0 1], ComplexF64[0])
W = witness_set(F, L, [ComplexF64[1, 0]])
D = decompose(W; seed = 41)
degree(W)                     # 1
degree(only(witness_supersets(D))) # 2
last(D.reports).result.recovery.accepted  # true
```

In `nid` and `decompose`, the first loops can find new points. A finite
trace error of at least `trace_tol` on an undecided sample can also start a
search. HomotopyContinuation checks the new points and uses `monodromy_solve`
to search for more points on the same slice. A component with no starting
point can remain undetected.

For supplied and partial samples, a parallel trace can miss a symmetric
subset. Unless the points reach the total degree bound, the solver checks
a second slice direction. It also checks a recovered sample before it
accepts new points. The [migration guide](hc-migration.md#how-does-v3-check-the-witness-sets)
gives an example.

HomotopyContinuation checks the equations and certifies distinct roots with the same
system that it used for the input sample. A square certificate still
applies only to the square system. HomotopyContinuation repeats the partition and trace
tests. It keeps all original points in order and preserves accepted
groups and known orbits. If a check fails, HomotopyContinuation keeps the original
sample. The input stays unchanged. For a partial set, `diagnose(D).status`
remains `:partial` even after a successful search.

With numerical tracking, regeneration checks positive-dimensional sets
before the next cut. Standalone regeneration also checks the last intersection.
Only the equations already applied enter this check. If a translation
fails, recovery first tries another translation. If the check still fails
and recovery cannot verify a larger sample, the set stays partial. Use
`diagnose(D).events` to find `:recover_witnesses` events. For a partition
report `r`, inspect `r.result.recovery` if a search occurred.

Use `recover = false` to disable the search and keep other retries.
By default, `recover` takes the value of `retry`, which is `true`.
The search stops after 15 loops without progress by default. Set
`max_loops_no_progress = 0` to disable the loops. Certified tracking
and the low-level function `monodromy_decompose!` keep the original
point labels. A successful numerical trace test gives no proof of
completeness.

## Recover singular witnesses

The independent slice method keeps the path records from the square solve.
For example, consider the [Macaulay pair](https://arxiv.org/pdf/2103.05738#page=9).

```julia
using HomotopyContinuation
@var x y
F = System([x-y+x^2, x-y+y^2], [x,y])
D = nid(F; seed = 17)
r = first(D.reports)
r.raw_statuses                  # One regular path and three singular paths
r.statuses                      # One regular path and three deflated paths
t = only(r.decisions)
W = D.sets[t.witness_set]
W.points[t.point]               # Near (0,0)
t.multiplicity                  # 3
local_algebra(W, t.point).dimensions  # [1,2,3,3]
```

The regular point is (−2,2). The three paths at the origin contribute
one geometric point. In this example the two points need different
tracking equations. Use `witness_superset(F; dimensions = (0,)).sets`
to get both sets before the partition. `witness_set(F; dim = 0)` requires
a single tracking system and reports an error if there are several.

The recovery has two separate checks.

1. For a candidate isolated root, check complete winding cycles. Estimate
   the local multiplicity on the full slice before deflation. The estimate
   must stabilize and agree with the path count. HomotopyContinuation tries coordinate
   equations first, then [Jacobian minors](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf#page=14).
   Check the rank before the cuts. Certify the regularized slice, check
   the original residuals, and require disjoint enclosures. The reported
   multiplicity applies to the tracking system after removal of explicit
   powers. Use `local_algebra(W, i)` to check the original system.
2. A path can end on a component of larger dimension. HomotopyContinuation can move
   a slice from that point to an earlier witness set and compare the
   certified root classes. At an intersection it can also move the
   earlier witnesses toward the point. A verified singular endpoint
   can establish numerical membership. It cannot start a regular path.
   A failed move alone gives no decision.

For a line through a known witness and a candidate, HomotopyContinuation also tests
the polynomial restrictions at equally spaced complex arguments.
For maximum degree m, the m + 1 values determine each restriction in
exact arithmetic. The residual test uses floating point. This test is
useful at component intersections and for different slice types in a
common projective chart. Look for `:line_membership` in the decisions.
A higher-dimensional match accounts for a path without adding a component.

The limits for automatic recovery are order 5 and 500,000 matrix entries
for the local algebra, codimension 6 and 128 minors per step for automatic
Jacobian deflation, and 32 evaluations per line. The forward membership
fallback uses at most eight starts per witness set. Inconclusive cases
stay partial. The [paper tests](../benchmarks/nag/literature/README.md)
include examples with multiplicities two, three and four.

## Use conjugation during decomposition

For a system with real coefficients, HomotopyContinuation can reuse complex conjugates
when it splits a witness set. This requires certified points on the
original sliced system. HomotopyContinuation checks the equations and any fixed chart.
It skips this step for certified path tracking and for points certified
only on a square projection.

* On a real slice, HomotopyContinuation matches each witness to its complex conjugate.
  If every witness has a partner, HomotopyContinuation tracks one trace translation.
  It gets the second sample by conjugating the first sample of the
  partner. A real witness is its own partner.
* On a complex slice, HomotopyContinuation starts with ordinary three-leg loops. If the
  first four loops make no progress and the limit permits at least
  seven rounds, HomotopyContinuation tries one pair of maps. For each map, HomotopyContinuation tracks
  through a random intermediate slice to the conjugate of the original
  slice. It conjugates the endpoints and checks that they match the
  original points one to one.
  Conjugation can exchange components. HomotopyContinuation only joins points after it
  composes two such maps. This gives a loop on the original slice.
  HomotopyContinuation returns to ordinary loops if a map is incomplete or if more
  work is necessary.

Use `conjugation = false` with `nid`, `decompose`, or
`monodromy_decompose!` to disable both shortcuts. The option only
affects the partition step. The numerical trace checks still apply.
With either setting, HomotopyContinuation interpolates slice coefficients linearly for
square sliced systems. It uses geodesics for excess equations.

## Interpret the evidence

During partitioning, `certified_tracking = true` applies to two separate
calculations.

| Calculation | What HomotopyContinuation checks | What to do if the result is inconclusive |
|---|---|---|
| Monodromy loop | HomotopyContinuation certifies a path back to the original slice and matches its endpoint to a known witness. A successful match connects two labels. | Try another loop to find more connections. |
| Trace test | HomotopyContinuation certifies paths to translated slices and computes an interval for the trace defect of a group. An interval that excludes zero rules out the group as a complete sample. | If the interval is too wide, the trace needs tighter endpoint bounds. More loops cannot narrow the same interval for the same group. |

The second orientation changes the trace test. It can reveal a false split
even when all loop paths have certificates. More precision alone cannot
remove exact cancellation on a symmetric slice.

For a separate check of a specified loop, use `certify_monodromy_loop`.
Inspect `certified` and `return_code` before using its `permutation`.
For a single family of parallel slices, use `certify_parallel_trace`.
Inspect `status`, `certified_paths`, `total_paths` and `defect_upper_bound`.
In a certified partition, `trace_statuses` reports the trace decision for
each group. The field `loops` counts attempted loops.

* `W.coverage == :supplied` means the caller supplied the sample.
  `:numerical` records a numerical result. `:partial` flags unresolved
  paths or a loss of regular starts. `:degree_bound` applies to the
  indicated square slice or a single isolated point. It gives no global
  guarantee about other dimensions.
* `W.trace_status == :heuristic_complete` means the group passed the
  numerical trace test. A union of components can pass. A missing
  component can go undetected. Inspect `:inconclusive` and
  `:certified_incomplete` groups before using them as components.
* If a group contains only part of the witness set and passes the first
  trace test, HomotopyContinuation repeats the test with a different slice orientation.
  Symmetry can cause a false split to pass the first test. HomotopyContinuation uses
  the same second set of samples for all groups. This adds up to three
  path segments per witness. The check of the full witness set uses only
  the first orientation.
* With `certified_tracking = true`, HomotopyContinuation tracks each witness to the new
  slice. Both translations start from the certified box at that endpoint.
  A failed path makes the second test inconclusive for the affected group.
  A pass on both slices still gives only `:heuristic_complete`.
* A numerical loop cannot merge a group that already passed both checks.
  HomotopyContinuation rejects the entire numerical loop if the active points do not map
  one to one.
* Two paths can exchange components even when all endpoints are distinct.
  For numerical partition loops and trace samples, HomotopyContinuation uses the thorough
  tracking profile with a smaller trust region (`β_τ = 0.2`). This can
  increase tracking time. It reduces the risk of a path jump. Only
  certified path tracking proves that the path stayed on its branch.
  The change leaves ordinary monodromy discovery and the trace tolerance
  unchanged. HomotopyContinuation recomputes numerical partitions saved with older settings.
* A numerical loop joins two points only if certified path tracking confirms the
  path. If this is not possible, the path must return to its start when it is
  tracked back. The audit reports these merges as `:certified_spanning_tree`
  or `:reverse_verified`.
* If there are more equations than the codimension k, the certified paths use k of
  the equations that are regular at all witness points. Random combinations
  are only used if there are no such equations. The audit then reports
  `:certified_subsystem`. A certified zero of k equations need not be a zero of the
  others, so this does not prove that a witness point lies on V(F). It proves
  the following. If the start point lies on V(F) and V(F) has codimension k there,
  then the end point lies on the same component. All points of the path are
  regular, so the path cannot change the component.
* For a group that passes, HomotopyContinuation also checks for smaller groups with
  zero trace. Both parts must pass on both slices. HomotopyContinuation checks splits
  with at least two points on each side through degree 12. For degrees
  13 to 64, it checks splits with two points on one side. It skips this
  search above degree 64. These limits bound the cost of the search.
  The separate certified tracking method keeps its certified path links.
* HomotopyContinuation certifies square systems during decomposition. A slice can have more
  equations than variables, even when the input system is square. By default,
  HomotopyContinuation checks all residuals and uses a square system to certify distinct roots.
  In this case, `certification(W)` is `nothing`. Inspect `W.square.system` and
  `W.square.certification` for the equations and proof. This proof applies only
  to the square system. A small residual can occur without a common root.
* Use `nid(F; certify_overdetermined = true)` to require a common root of all
  sliced tracking equations. The same option applies to `witness_superset`
  and `regenerate`. Inspect `certification(W)` for the proof.
  An unresolved candidate can leave an empty or partial result. This does
  not prove that the component is absent. A certificate after deflation
  applies to the regularized equations. The original equations remain in
  `W.system`. Component dimensions and multiplicities remain numerical.
  Rational input and `certified_tracking = true` still require full checks.
* `certified_tracking = true` uses certified paths for the incremental
  moves and the monodromy split. An initial square solve still uses
  endpoint certification. A failed certified move throws
  `CheckpointRejected`. An unresolved preparation stops the cut after
  the available retries. At the hypersurface, singular and infinite endpoints stay in
  the report. Only regular, distinct lifts can move to the final slice.
* A coordinate near zero can cause a reverse check to fail. HomotopyContinuation can
  retry a suspect path with certified forward tracking. The report
  retains the first result and each retry. If the first homotopy of an
  intersection fails, it is repeated with new random data, up to five times.
  The report records each failed attempt with the stage `retry_slice`.
* Two paths of one homotopy have different regular endpoints. If two
  endpoints agree, a path has jumped. Both paths are tracked again with
  strict settings. Read `retries` and `collisions` in the report. The trace
  test cannot replace this check. A lost line has a vanishing trace by itself.
* A path can end at a singular point. If the point lies on a component of higher
  dimension, nothing is lost, and the report records the decision `:membership`.
  Otherwise the report is `:partial`, see
  [components with multiplicities](#components-with-multiplicities).
* If monodromy gives an inconclusive group, HomotopyContinuation can try new loops.
  For ordinary overdetermined tracking it can use a random square system. It keeps both
  partitions in `result.retry`. A retry must pass all trace tests, keep
  previously accepted groups and preserve every known orbit. Each group
  is checked against the original tracking equations.
* Inspect `D.reports` even when `D.sets` is empty. Failed or unresolved
  paths cannot establish emptiness. A numerical witness decomposition
  describes the recovered regular support. It is not a primary
  decomposition of an ideal.

## Check component groups after decomposition

Run this optional check on a saved result. It leaves the decomposition,
trace tests and path warnings unchanged. The example uses a parabola and
a line. A loop around zero exchanges the two parabola points and fixes
the point on the line.

```julia
using HomotopyContinuation
@var x y
slice(t) = LinearSubspace(ComplexF64[0 1], ComplexF64[t])
loop = slice.([1, im, -1, -im, 1])
F = System([(x^2-y)*(x-3)], [x,y])
W = witness_set(F, first(loop), [ComplexF64[1,1], ComplexF64[-1,1], ComplexF64[3,1]])
D = decompose(W; seed = 17)
store = DirectoryCheckpoints(mktempdir())
R = certify_component_groups(D; checkpoints = store,
    loops = Dict(1 => [loop]), generators = Dict(1 => [[2,1,3]]))
display(R)
groups = component_groups(R)
groups[1].name               # "S2"
group_order(groups[1])       # 2
[2,1] in groups[1]           # true
groups[2].name               # "trivial"
```

```text
Component groups   verified   1 layer
Dimension 1   verified
  Component   Degree   Group             Order
  1           2        S2                2
  2           1        trivial           1
```

The index in `component_groups(R)` matches the index in `components(D)`.
A missing action gives `nothing` and preserves the numbering of later
components. Each action has local labels from 1 through its degree.
`indices` maps them to the witness set. `generators` gives the local
permutation for each loop. The labels S, A and C indicate symmetric,
alternating and cyclic groups. When the type is unknown, the report
gives a subgroup of the symmetric group and its exact order.

For a result from `nid`, call `certify_component_groups(D)`. To check
one component, call `certify_component_group(components(D)[i])`.
The single-component form takes lists of loops and generators directly.
The decomposition form takes dictionaries keyed by index in
`witness_supersets(D)`. Two sets can have the same dimension. A permutation
maps each starting index to its ending index in that set's `points` array.

By default the check uses 15 fresh loops. It translates parallel slices
in four sectors of a complex line. After each set of four loops, it
changes the direction and distance. The numerical search can track only
part of a fiber and use curved paths. The proof uses straight segments
in the slice coefficients. It checks every path, matches the endpoints
by uniqueness enclosures and requires a bijection. It then uses
Schreier–Sims to check group membership and compute exact group orders.

* With explicit loops and generators, each loop must give the proposed
  permutation in the specified order. Each loop starts and ends at the
  stored slice.
* With generators alone, `membership` gives one result per proposed
  permutation. The check requires all results to be true and both groups
  to have the same order. A false result applies only to the subgroup
  generated by the proof loops. This is separate from point membership
  with `membership(W, x)`.
* Without proposals, the check compares the certified orbits with the
  recorded component partition. The `actions` field contains the
  component groups for that layer. The optional generator comparison
  applies to whole witness sets. Check `layer.status` and `layer.reason`
  separately. A proposal can remain inconclusive even when the proof
  loops establish the group on each component.

| Layer status | Meaning |
|---|---|
| `:verified` | All loops passed. The orbits match the partition and any generator checks passed. |
| `:conflict` | A certified permutation crosses a component boundary or differs from the proposed action of a specified loop. |
| `:inconclusive` | A loop failed, a reported component still has several orbits, or the two groups could not be shown equal. Inspect `reason` and `group.loops`. |
| `:unsupported` | The sliced system is not square or the tracking equations differ from the reduced support. |
| `:not_applicable` | The layer has no moving slice. |

Use the same checkpoint directory and seed with a larger `nloops` to
extend a search. HomotopyContinuation rechecks the saved base points and endpoint matches
and rebuilds the group. It trusts the stored path certificates. Supply
explicit loops with different slice orientations if translations do
not generate enough permutations.
The `fiber_complete` flag requires as many disjoint certified roots as
the Bézout bound for the square slice. The `full_symmetric` flag means
the group contains every permutation of the supplied points. In general
the check proves a subgroup. It does not prove that the decomposition
contains every component or that each component is irreducible.

## Operate on witnesses

```julia
circle = only(components(D, 1))
moved = sample(circle; seed = 29)
back = move_slice(moved, circle.slice; seed = 43)
membership(circle, [0,3])       # :member
trace_test(circle)              # relative trace error, near zero
points = sample_points(circle, 10; seed = 5)
cut = intersect_hypersurface(circle, x)
```

The functions for moving, sampling, testing, decomposing, projecting and
intersecting also accept pseudo-witness sets. See
[operations on images](#operations-on-images). To build slices, see
[linear subspaces](linear_subspaces.md).

| Operation | Result and limits |
|---|---|
| `witness_set(F; dim=d)` | Compute one set on a random slice. The equations can be rational. Use `codim` instead of `dim` if you prefer. Without both, the dimension is the corank of the Jacobian matrix at a random point, and no component has a smaller dimension. Use `witness_superset(F; dimensions=(d,)).sets` for multiple tracking systems. |
| `witness_set(F, L)` | Use the slice L. If L is not generic, points can be missing. `witness_set(F, L, points)` checks supplied data. |
| `sample(W)` and `move_slice(W, L)` | Move the witnesses to a random slice or to the slice L. An incomplete move throws an error. |
| `sample_points(W, N)` | Return N points on the variety from random parallel slices. |
| `trace_test(W)` | Return the relative trace error on two parallel slices. Pass a subset of the points as second argument to test it. A failed path gives `Inf`. |
| `membership(W, x)` | Move the slice through x. The result is `:member` or `:nonmember` if all paths arrive and W passes the trace test. A failed path or missing witness points give `:inconclusive`. `x in W` returns a Boolean and throws an error if the test is inconclusive. |
| `membership(x, D)` | Return the components of the decomposition D that contain x. `x in D` returns a Boolean. |
| `diagonal_intersection(X,Y)` | Move product witnesses to the diagonal for a proper intersection. |
| `intersect_witness_sets(X,Y)` | Solve the combined equations and test each component against both inputs. Return the accepted components as a vector of witness sets. Inconclusive components are left out with a warning. See [intersections](#intersect-components-of-one-system). |
| `X ∩ Y` or `W ∩ h` | Intersect two witness sets or intersect a witness set with the hypersurface `h = 0`. The result is a single witness set for one nonempty slice and a vector otherwise. `intersect_hypersurface(W, h)` also returns the path reports. |
| `project_witness(W,A)` | Estimate the image dimension from the tangent space. Keep the cuts, source lifts and groups of coincident images. |
| `projection_fiber(F,A,y)` | Solve for affine lifts. For xy = 1, zero lies in the closure of the projection to x but has no affine lift. |
| `projective_nid(F; groups)` | Split components in a generic affine chart with one patch per projective factor. Read `decomposition` and `patches` from the result. A component outside the chart is invisible. |
| `projective_witness_sets(F, counts; groups)` | Compute each requested multidegree with a random patch per factor. The equations must be homogeneous in each factor. |
| `tangent_space(F,x)` | Compute the numerical kernel of the Jacobian. At singular points its dimension can exceed the local dimension. With a witness set as first argument, x must lie on its variety. |
| `singular_locus(F; expected_rank)` | Solve the rank-drop equations with Jacobian minors. Further local tests are necessary to identify embedded components. |
| `deflate_witness(F,L,points)` | Add minors at the observed rank until the slice is regular or the depth limit is reached. Use generic points of equal rank. |
| `local_algebra(W,i)` | Estimate multiplicity on the original slice at the i-th witness point. If W is not decomposed, this only describes the component of that point. `local_algebra(F,x)` returns a truncated dual basis and numerical Hilbert function. An unstable dimension gives `:truncated`. |
| `local_branches(F,x; radius, neighborhood)` | Compute local cycles of a complete intersection curve around a generic projection. Check that the neighborhood isolates the desired fiber. Repeat with smaller radii. |
| `ed_critical_points(F,center)` | Solve the distance Lagrange equations on a smooth complete intersection. |
| `real_points_per_component(F,center)` | Collect real critical points and isolated real rank drops. This does not certify emptiness or compute real topology. |

`tangent_space`, `singular_locus`, `ed_critical_points` and `local_algebra(W, x)` also accept a
witness set instead of the system. The results are restricted to the variety of W.

### Use the decomposition

A decomposition is a collection of its components.

```julia
@var x y z
f = x^2 + y^2 + z^2 - 1
D = nid(System([f*(x-2)*z, f*(y-1)*z], [x, y, z]))
dim(D), degree(D), length(D)   # (2, 3, 3)
components(D; dim = 2)         # the sphere and the plane z = 0
[(dim(W), degree(W)) for W in D]
membership([1, 0, 0], D)       # the sphere and the plane
[2, 1, 5] in D                 # true, a point on the line
```

`degree(D)` adds the degrees of the components of the largest dimension. If a point satisfies the
equations and no component contains it, the decomposition is incomplete, for example because
of `max_codim`. Then `membership` gives a warning and `in` throws an error.

### Intersect components of one system

```julia
sphere = only(W for W in D if degree(W) == 2)
plane = only(W for W in D if dim(W) == 2 && degree(W) == 1)
only(sphere ∩ plane)           # the circle, dimension 1 and degree 2
```

Both components have the same equations. HomotopyContinuation leaves out the factors that do
not vanish on a component. Here this gives `f` for the sphere and `z` for the plane.
Without explicit factors, for example after `expand`, a part of the intersection can stay
hidden in a larger component of the combined equations. A warning tells you about this case.
Then use equations that only one of the components satisfies.

Repeated powers of explicit factors are removed for tracking. Expanded
repeated factors can require deflation. Keep the original equations for
multiplicity. For example, `(x-1)^2` in two variables has one witness on
a generic line and generic multiplicity two.

## Work with projections

A pseudo-witness set describes the closure Y of an image π(X) without
equations for Y. It stores the source equations, the map, an image slice M,
a fiber slice N, the image points on M and their lifts in X. If the general
fiber of X over Y is finite, there is no fiber slice to choose.

The curve below has two components. Its projection to (x,z) is the cubic
z = x³ together with the line z = 0.

```julia
using HomotopyContinuation
@var x y z
F = System([y - x^2, z * (z - x^3)], [x, y, z])
W = witness_set(F; dim = 1, seed = 7)
PW = pseudo_witness_set(W, [x, z]; seed = 8)
degree(PW)                        # 4

parts = decompose(PW; seed = 1)
degree.(parts)                    # [1, 3]
is_irreducible.(parts)            # [true, true]

cubic = parts[2]
membership(cubic, [2, 8])         # :in_image
membership(cubic, [2, 0])         # :nonmember
trace_test(cubic)                 # near zero
points = sample_points(cubic, 5; seed = 3)

moved = sample(cubic; seed = 29)
back = move_slice(moved, image_slice(cubic), fiber_slice(cubic); seed = 43)

cut = intersect_hypersurface(cubic, z - 8; seed = 5)
length(cut)                       # 3
```

### Decompose an image

`decompose` uses the same monodromy method for witness sets and
pseudo-witness sets. Only the slices differ.

* The points are the lifts. Every loop moves M and N, so the slice keeps
  the form π⁻¹(M) ∩ N.
* The trace test translates M and sums the image points. The default
  `trace_tol` is `1e-8`. For witness sets it is `1e-6`. Far from the
  origin, two points near a common asymptote can have an almost linear
  trace, so a larger tolerance can split an irreducible image.
* A search for missing points and a retry with new loops follow the rules
  for [witness sets](#recover-missing-witness-points). With one lift per
  image point, the search can also add lifts.
* Orbits of lifts with a common image point form one component. Two
  components of X with the same image give one component of Y.

The result is a vector of pseudo-witness sets. The trace status is
`:heuristic_complete`, `:trace_union` or `:inconclusive`. An image of
dimension zero, or one that fills the target space, needs no trace test and
has the status `:not_applicable`. The last entry of `reports` keeps the
partition, the number of loops and the number of added lifts.

`decompose` also takes a vector of pseudo-witness sets.
`certified_tracking = true` throws an error for pseudo-witness sets. It
works for one witness set and for a vector of witness sets.

### Operations on images

| Operation | Result and limits |
|---|---|
| `pseudo_witness_set(W, map)` | The map is a list of variables, a matrix, a `LinearProjection`, a `PolynomialMap` or a `RationalMap`. For a nonlinear map, monodromy starts from given points and cannot leave their component. If W is reducible, the result can describe the image of one component only, without a warning. Decompose W first and use each component. |
| `sample(PW)` and `move_slice(PW, M, N)` | Move the lifts to a new product slice. The fiber slice N is optional. |
| `sample_points(PW, N)` | Return N points on the image. |
| `trace_test(PW)` | Return the relative error of the trace of the image points. Use `projected_trace_test(PW)` for a status and several directions. |
| `is_irreducible(PW)` | Return `true` for a component from `decompose` with a passed trace test. Without a decomposition, a passed trace test only shows completeness. The result is then `:undecided`, except for degree one. |
| `membership(PW, y)` | Distinguish `:in_image`, `:in_closure_only`, `:in_closure`, `:nonmember` and `:inconclusive`. Use `pseudo_membership` for the full record. |
| `linear_subspace(PW)` | Return the image slice M. |
| `intersect_hypersurface(PW, h)` | Cut the image by h = 0 in the target coordinates. Pass `variables` if the map is not a projection to coordinates. |
| `slice_pseudo_witness(PW, eqs, vars)` | Cut by several equations. Read `components` and `unresolved` from the result. |
| `intersect_witness_sets(X,Y)` and `diagonal_intersection(X,Y)` | Intersect two images in the same target space. Both return vectors of pseudo-witness sets. Points where two components of the same source equations meet are not found. See below. |
| `pseudo_witness_set(PW, A)` and `project_witness(PW, A)` | Project the image further by the matrix A. The first form also takes coordinate indices or target variables. |
| `image_dimension(PW, A)` | Estimate the dimension of the further projection. |
| `decompose(PW)` | Split the image into components, see above. |
| `tropical_membership(PW, w)`, `newton_polytope(PW)` and `implicitize(PW)` | Study the equation of a hypersurface. |
| `local_algebra(PW, i, j)` | Estimate the multiplicity of the source X at the j-th lift of the i-th image point. |
| `audit(PW)`, `cross_check(PW)` and `verify_pseudo_witness(PW)` | Check the stored data again. |
| `solutions`, `degree`, `dim`, `codim`, `ambient_dim`, `system` and `certification` | Read the data. The points and dimensions are those of the image. |

The certification of component groups needs equations for the variety itself.
It is only available for witness sets. `decompose` with
`certified_tracking = true` is also restricted to witness sets.

`local_algebra(PW, i, j)` describes the source X and not the image. For
example, y = x², u² = 0 is a double curve, but its image in the (x,y)-plane
is a reduced parabola.

A component from `decompose` keeps the source equations of the whole set.
These equations can define more than the component.
`slice_pseudo_witness` therefore tests an image point of every part for
membership in PW. It drops the parts outside PW and returns undecided parts
in `unresolved`. `intersect_hypersurface` returns only the confirmed parts.
For witness sets, `intersect_witness_sets` applies the same kind of test.
`intersect_hypersurface` and `diagonal_intersection` start from the given
witnesses and do not need it.

Two components from the same `decompose` call share their source equations.
These equations are singular where the components meet, even if the
components cross transversally. The intersection functions do not find such
points, and for pseudo-witness sets the result can be empty without a
warning. `intersect_witness_sets` for witness sets has the same limit. To
intersect two components, describe them by separate equations if possible.

## Work in projective space

Homogeneous equations define a variety in projective space. Dimensions, codimensions and
slices are then projective:

```julia
using HomotopyContinuation
@var x y z w
C = System([x*z-y^2, x*w-y*z, y*w-z^2], [x,y,z,w])
D = nid(C)
degrees(D)                        # Dict(1 => [3]), a curve of degree 3
W = witness_set(C; dim = 1)
is_linear(linear_subspace(W))     # true, the slice has no constant terms
```

The points of a witness set are representatives on a random affine chart. Use
`projective = false` for the affine cone. Its dimension is larger by one.

For a product of projective spaces use `HomotopyContinuation.projective_nid(F; groups)` or, for the
specified slice types, `HomotopyContinuation.projective_witness_sets`. A degree in the chart can
differ from a multidegree.

## Restart a run

Pass `checkpoints = DirectoryCheckpoints(path)` and a fixed `seed`.
Repeat the call with the same inputs. Keep the directory private.
Use `checkpoint_revision` to separate changes to the code or acceptance
rules. See [checkpoints and recovery](checkpoints.md) for the exact
restart boundaries. Set `batch_size` to limit how many paths can be
in progress during the first pass, the initial endgames and each
incremental move. Cross-path checks and the final assembly can repeat.
