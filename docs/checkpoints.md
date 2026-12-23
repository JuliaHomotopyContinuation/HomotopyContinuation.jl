# Restart a computation from a checkpoint

A checkpoint stores the result of a completed stage. HomotopyContinuation checks the result
before it saves it. HomotopyContinuation checks it again before it uses it. No checkpoint
contains a live tracker or a worker task.

For a restart on disk, set `checkpoints` to a nonempty directory path or
to `DirectoryCheckpoints(path)`. HomotopyContinuation creates the directory if necessary.
Use the same directory for the restart. The default `checkpoints = nothing`
disables persistent checkpoints.

## Monodromy failure log

Set `failure_log = "logs/failures.tsv"` in `monodromy_solve` to record failed
discovery segments and rejected endpoints. The default is off. You can change
the file on restart. HomotopyContinuation appends each record immediately and closes the file.
Use one file per system. A restart can repeat work after the last checkpoint.
The file contains attempts, so repeated attempts can appear more than once.

Use `stage` to separate tracking failures from endpoint checks. For a petal,
`loop_or_edge` gives the loop number and `start_orbit` identifies the start
at the hub. For a graph, use the edge number and `route` to identify the
source. The `x_start` column gives the start of the failed **leg**.
The `t` column gives the progress on that leg from 0 to 1. The tracker can
also return an earlier point in `checkpoint_t` and `checkpoint_x`.

For parameter homotopies, use `p_start`, `p_target`, `x_start` and `scale`
to repeat a segment on the same tracking system. With tearing, use the
reduced system. Slice moves store the two slice descriptions. Intrinsic
slice failures can have an ambient start and an intrinsic stop point.
Complex vectors use `real,imag` pairs separated by `;`. The real scale
vector uses the same separator. An empty field indicates an absent vector.

HomotopyContinuation evaluates `residual_inf` and the unscaled Jacobian condition number
`jacobian_cond_2` at the reported stop point in double precision. An
unavailable measurement has the value `NaN`. These diagnostics do not
certify a solution or prove that a path encountered a singularity.

## Automatic recovery

HomotopyContinuation can repeat a failed operation at each of the following stages.
It keeps the original evidence. Use `diagnose(D)` for a decomposition,
`diagnose(run)` for a certified path run or `diagnose(err)` after a
`CheckpointRejected` exception.

| Observation | Recovery action | Acceptance check |
|---|---|---|
| A stored record fails its checksum or its validation | Recompute that record or load the previous monodromy state. | Apply the same stage checks again. |
| A certified path reaches a step or precision limit or appears singular | Track only the affected paths from the last checked roots. Change the predictor and first step. | Use the same parameter segment, the same step count and precision limits per attempt, and the same proof checks. Certify the endpoints again and separate them from all earlier endpoints. |
| An ordinary incremental move has a failed reverse check or an uncertain regular endpoint | Try certified forward tracking from the original start. | Accept only a successful proof. The first path verdict stays in the report. |
| The first homotopy of `:regeneration` or `:u_regeneration` fails, or its endpoints cannot start the second one | Repeat it with fresh random data from the same witnesses, up to five attempts. | All paths must pass. The last attempt keeps the paths that succeed, and the result is partial. |
| Two paths of an intersection have the same regular endpoint | Track both paths again with the thorough profile. | The endpoints must differ. Otherwise the report lists them in `collisions` and is partial. |
| An independent slice has failed or duplicate paths | Use a new start seed and the thorough profile. For a failed lower slice with a common explicit factor, solve the cofactor equations. | Require fewer unresolved paths and retain every accepted regular root class on the full slice. Keep any isolated multiple witness that passes the local checks. |
| A winding cycle is incomplete | Retry the same slice with the Cauchy endgame. | Check the cycles again. Apply the same retention test. |
| A regular endpoint is uncertain | Retry the slice without automatic scaling. | Keep the same certification requirements. A large coordinate alone cannot establish divergence. |
| A singular cluster remains | Check the local algebra before adding equations, or check membership in an earlier set. | See [singular witness recovery](geometry.md#recover-singular-witnesses). |
| The whole sample has a finite trace error at or above the tolerance and a group remains undecided | [Search for missing witnesses](geometry.md#recover-missing-witness-points) on the same slice. | Check all original points, distinctness and the equations. Repeat the partition and trace tests. Keep all accepted groups and known orbits. |
| A partition fails a trace test | Try new loops. For an ordinary overdetermined system try random square equations. | Preserve every accepted group and every known orbit. A group proved incomplete must gain witnesses. Each new group must pass the numerical trace test. |

The first partition attempt allows 15 consecutive loops without progress.
If a merge occurred and two or more groups still fail the trace test,
the automatic second attempt allows 30 such loops. Otherwise the limit
stays at 15. Set `max_loops_no_progress` explicitly to use the same limit
on both attempts. Set `retry = false` to disable the second attempt.
Each retry must preserve previously accepted groups. A higher limit
can reuse the last saved partition for the same system and seed.

A singular endgame alone does not trigger a repeat of an entire dimension.
The solver selects one slice retry. It can change scaling and the endgame
in the same retry. `r.retry` contains both attempts, the new seed, the
scaling and endgame settings, the action and the acceptance decision.
If every equation contains h, the zero set is the union of h = 0 and
the zero set of the cofactors. Only slices below the hypersurface
dimension can use the cofactor retry. The full system remains available
for endpoint checks.

The slice checkpoint key includes the retry settings. Slice moves
have their own checkpoints. HomotopyContinuation can use the same path records after
a restart and repeat the local tests. For a slice with singular clusters,
`r.raw_statuses` contains the selected solve before recovery.
`r.decisions` links the path indices to earlier or new witness sets.
In a product of projective spaces, `slice_type` refers to an entry of
the result of `projective_witness_sets`.

The initial solver also has its own path retries. HomotopyContinuation does not retry an
I/O error as a mathematical failure. It does not relax a tolerance or
replace certified paths with ordinary tracking.

The following example makes the first step too small for the step budget
on the second leg. The automatic retry changes the first step and keeps
the same budget.

```julia
using HomotopyContinuation
@var x p
F = System([x^2-p], [x], [p])
store = MemoryCheckpoints()
run = checkpointed_certify_paths(store, F, [[1],[-1]], [1,4,9];
    leg_options = Dict(2 => (initial_step = 1e-12, max_steps = 12)))
report = diagnose(run)
report.status                  # :recovered
report.events                  # The two retries on leg 2
run.history[2].retries         # Original results and replacement settings
```

Set `retry = false` for a run without the extra recovery attempts.
A change to this switch preserves earlier accepted path proofs. Use
`restart_from` to force a new calculation. The
[tests](../test/retry_test.jl) also cover a batch where one path passes
and two fail. Only the two failed paths are repeated. No dependent leg
starts if the new results fail validation.

The status `:ok` means the report has no recorded issues. `:recovered`
means that the extra checks or a retry resolved the issues. `:partial` means that
uncertainty remains. `:blocked` means the next stage could not start.
None of these states proves that the full decomposition is complete.

## Run the three legs of u-regeneration

The moves below follow the same steps as `method = :u_regeneration`, but with
certified paths and explicit waypoints.

Run these commands from the repository root. Use a private directory on
a local disk.

```sh
store=$(mktemp -d)
julia --project=. benchmarks/nag/checkpoints.jl "$store" 2
julia --project=. benchmarks/nag/checkpoints.jl "$store"
```

The [example](../benchmarks/nag/checkpoints.jl) intersects the affine line
with x² − 4 = 0. Start at x = 0 with u = 1 and u = −1.

| Leg | Move | Check at the end |
|---|---|---|
| 1 | Change x = 0 to x + u = 1/4. | Both roots of u² = 1 have a distinct lift. |
| 2 | Change u² − 1 to i(x² − 4). Keep the slice fixed. | Each lift ends at a distinct root of the new system. |
| 3 | Change the slice to u = 0. | The two endpoints have x = −2 and x = 2. |

The first process saves four batches. The second process checks these
batches and tracks only the two paths of leg 3. It keeps both coordinates.
Here the degree bound of two proves that the two distinct roots exhaust
the univariate problem. A general system needs its own completeness proof.

The [restart tests](../test/checkpoints_test.jl) also cover a singular
target, a truncated file and a batch with the wrong path order. The
last case has a valid checksum. The check at the join rejects it.
Another test moves to x² = 10⁻⁸⁷ and back. The restart uses the
arbitrary-precision enclosure from the first move.

## Restart or change a leg

```julia
using HomotopyContinuation
store = DirectoryCheckpoints(directory)
run = checkpointed_certify_paths(store, F, starts, waypoints; batch_size = 32)

# Discard the tracking decisions from leg 2 onwards for this run.
replay = checkpointed_certify_paths(store, F, starts, waypoints;
    batch_size = 32, restart_from = 2)

# Change the precision limit for leg 2 only.
retry = checkpointed_certify_paths(store, F, starts, waypoints;
    batch_size = 32, leg_options = Dict(2 => (max_precision = 2048,)))
```

Use the same system, ordered starts, parameters and options to resume.
Each pair of consecutive waypoints defines one leg. A batch contains a
fixed range of start indices. Changing the worker count preserves these
ranges. Changing the batch size can change them.

* After an interruption, repeat the call. HomotopyContinuation repeats unfinished batches.
  Each batch depends on the corresponding batch in the preceding leg.
* If a file is missing or fails a checksum or validation, HomotopyContinuation repeats that batch
  and all its subsequent moves. It checks the other batches for reuse.
* To correct a route, change the relevant waypoints. The first changed
  segment and its successors get new keys. Earlier legs remain available.
* If you suspect a tracking error, set `restart_from` to the first suspect
  leg. Use `restart_from = 1` to track all paths again. Increment `revision`
  if you change the algorithm or the rules for accepting results.
* If a new batch fails validation, HomotopyContinuation throws `CheckpointRejected`.
  Inspect `err.value.leg`, `err.value.indices` and `err.value.results`.
  A failure can occur even if all the individual paths succeeded.
  For example, two endpoint boxes could overlap.

`run.boxes` contains the final certified boxes in start order.
`run.history` gives the leg, indices, key, result identifier and source
of each batch. The source is `:computed` for a new key, `:reused` for a
valid record and `:repaired` for a rejected record that HomotopyContinuation replaced.
`:refreshed` means HomotopyContinuation bypassed lookup. This also occurs after HomotopyContinuation
computes the preceding batch for the first time.

### What the checks establish

1. HomotopyContinuation certifies the starting roots and proves that their boxes are disjoint.
2. The [path driver](../src/certification/checkpointed_paths.jl) requires one
   successful certified path per start. At each join, one root enclosure
   must lie inside the other box's uniqueness region for the same system.
3. HomotopyContinuation certifies each endpoint again at the specified parameter value.
   It checks the identity of the root and separation from every preceding
   endpoint in that leg. For d endpoints this takes up to d(d − 1)/2
   pair checks per pass. The next leg uses the new enclosures.
4. HomotopyContinuation starts the next leg only after all batches pass. A saved batch
   alone gives no evidence that the whole leg passed.

Reuse trusts the original path certificate. The endpoint check cannot
prove which path reached that endpoint. The stored result does not contain
a proof of every tracking step for a separate checker.

This driver supports regular paths of square affine systems. It does
not certify singular endpoints, membership, irreducibility or the
completeness of the starting set. Ordinary tracking does not
give the same path proof.

## Restart the initial solve

```julia
using HomotopyContinuation
@var x y
F = System([x^5 + y - 1, y^4 + x - 1], [x,y])
store = DirectoryCheckpoints("root-checkpoints")
R = solve(F; start_system = :polyhedral, checkpoints = store,
    seed = 43, batch_size = 8, certify = :full, tearing = :none)
ndistinct_certified(R.certification)  # 20
```

Repeat the call with the same inputs and directory. HomotopyContinuation saves the
first tracking pass and the initial endgames in batches of 64 paths
by default. The total-degree and multihomogeneous methods each use one
tracking pass. The polyhedral method saves both the toric pass and the
coefficient pass. The example uses three batches for each pass and three
for the endgames.

HomotopyContinuation uses the actual homotopy data and starts to identify tracking work.
It uses the boundary points after retracking to identify endgames.
A loaded batch supplies the same numerical evidence as the earlier run.
The [solver](../src/solve/checkpoints.jl) still compares roots across
batches, checks cycles and assembles the final certification result.
It can reuse individual certificates. A restart can repeat setup,
retracking, reverse checks, cluster analysis and final processing.

This option applies to `solve(F; ...)` with a polynomial system and no
supplied start points. The generic slice and classical cascade call
this method. The [interruption tests](../test/solve_checkpoint_test.jl)
stop a solve twice, replace a damaged batch and check a singular cluster
whose two paths are in different batches.

## Resume monodromy

```julia
using HomotopyContinuation
@var x p
F = System([x^5-p], [x], [p])
path = mktempdir()
paused = monodromy_solve(F, [1], [1]; graph = :K4, seed = 3, workers = 1,
    checkpoints = path,
    stop_callback = (_, _, stats) -> stats.tracked_paths >= 5)
result = monodromy_solve(F, [1], [1]; graph = :K4, seed = 3, workers = 1,
    checkpoints = path)
```

In another Julia process, supply the existing directory and recreate
the same problem. Keep the seed, worker count and tracking settings.
With a store, the default seed is zero. You can change the timeout,
stop callback and limit on loops without progress. The timeout starts
again. Path counts include earlier work and can include a final
transport to the requested fiber.

| Calculation | Save point | Checks on restart |
|---|---|---|
| `monodromy_solve` | When all active loops or the graph finish, after a stop request and at a time interval | Check graph and orbit indices, point data, certificate or convergence flags, and outstanding work. Rebuild locks, evaluators and trackers. Restore the random generators and pending queues. |
| `monodromy_decompose!` | The initial trace samples and each completed loop | Rebuild the base fiber. Check the partition and recompute trace decisions. Keep separate records for numerical and certified tracking. |
| `certify_monodromy_group` | Each successful loop | Certify the base fiber again. Check path starts, match endpoints to base boxes and check the permutation. Recompute the group from accepted permutations. Failed loops remain unsaved. |
| [`certify_component_groups`](geometry.md#check-component-groups-after-decomposition) | Each successful proof loop on a witness slice | Rebuild the group and compare the current component labels and proposed generators again. Keep the same seed to extend the loop count. |

The discovery scheduler checks `checkpoint_interval` in seconds.
The default is 120. When a save is due, workers finish their current
batches before HomotopyContinuation writes the snapshot. No worker starts another
batch during the save. Set the interval to `Inf` for saves only at
round boundaries and stops. A long batch, trace test or write can
exceed the interval. The interval does not give a maximum recovery time.

With `graph = :petal`, up to two loops can use the same solution set.
Each loop has its own parameters, next orbit index and optional permutation.
HomotopyContinuation saves these together with the shared solutions after all active batches
finish. A restart can also read a checkpoint from the earlier single-loop
scheduler. Use the new scheduler to read a checkpoint with two active loops.

Discovery and partitioning alternate between two records. If the
newer record is damaged, HomotopyContinuation tries the preceding one. A process
interruption during a decomposition loop usually costs one loop.
The first trace calculation and final transport can require a repeat.
An interrupted certified group calculation repeats the unfinished loop.

Discovery checkpoints retain the original numerical evidence. Loading
the graph does not certify every path. Use `certify_monodromy_group`
when the path permutations require proof. Set `checkpoint_revision`
to a new value when you change the code, a custom sampler or a symmetry.
Custom functions must derive their choices from the supplied data and
random generator. A checkpoint cannot restore external mutable state.

## Use the same store for other stages

Use a private directory for large jobs. The optional `MemoryCheckpoints()`
store keeps a copy of each record in the current process. Use it only
for small jobs or tests. In the [stage API](../src/checkpoints.jl), a stage key
depends on its name, revision, inputs and ordered parent result identifiers.
A result identifier also includes the result bytes. A different accepted
parent result changes the keys of its dependents.

```julia
using HomotopyContinuation
store = MemoryCheckpoints()
roots = checkpoint!(store, :lift, 2;
    validate = (xs, d) -> length(unique(xs)) == length(xs) == d &&
        all(x -> x^d == 1, xs)) do d
    [-1, 1]
end
points = checkpoint!(store, :slice, 1//4; parents = (roots,),
    validate = (xs, c, us) -> length(xs) == length(us) &&
        all(i -> xs[i] + us[i] == c, eachindex(us))) do c, us
    c .- us
end
checkpoint_value(points)  # [5//4, -3//4]
```

Use exact arithmetic for this example. For floating-point data, use
enclosures or specify the numerical evidence and its limits. A validator
must return `true` to accept a result. Its strength determines what the
checkpoint establishes. The API gives the computation and validator
independent copies of inputs and parent values. A failed computation or
check leaves the previous record in place. Use `refresh = true` to bypass
lookup for one stage. If the result bytes do not change, dependent
stages retain their keys. The path driver also forces a replay of
subsequent moves for a batch that it had to compute again.

Include every relevant input. For random choices, first save a stage that
generates the actual matrices, slice coefficients and equation order from
a seed and a problem specification. Pass that checkpoint as a parent.
Keep the original specification and the code to run the stages again.
The store does not infer a job from a directory of records.

### Storage requirements

HomotopyContinuation streams the record to a temporary file in the checkpoint directory.
It reads that file in blocks of up to 256 KiB to calculate the checksum.
After the checks pass, HomotopyContinuation writes the checksum and renames the file.
On restart, HomotopyContinuation verifies the checksum before it decodes the data.
The file format is unchanged.

The solver keeps its current state during the write. Julia also uses
memory to track references between objects. A restart needs memory for
the decoded state. For monodromy, allow disk space for two saved records
and one temporary file during replacement.

* Only use trusted writers and trusted directories. HomotopyContinuation checks a
  [SHA-256](https://docs.julialang.org/en/v1/stdlib/SHA/) digest over the
  key and payload before decoding. A writer can replace both. Julia
  [Serialization](https://docs.julialang.org/en/v1/stdlib/Serialization/)
  requires trusted data.
* The key includes the format version, Julia version, machine type and
  versions of HomotopyContinuation, Arblib and MultiFloats. Keep the same environment.
  The store does not detect local code changes. Use `revision` to
  separate them. A different byte representation can cause a cache miss.
* Use one writer per key. A temporary file and a rename in the same
  directory prevent a partial record from replacing the last good record.
  This does not guarantee persistence after a power failure. I/O and
  decoding errors stop the run. Correct the cause before you restart.
* For another storage system, implement `HomotopyContinuation.read_checkpoint(store, key)`
  and `HomotopyContinuation.write_checkpoint!(store, key, bytes)` for a subtype of
  `CheckpointStore`. Reads must return a byte vector or `nothing` for a
  missing key. Writes must publish a complete record atomically.

## Checkpoints for numerical decomposition

The [implementation guide](geometry.md) lists the current save points.
The table gives the validation requirements for extending those stages.
The driver reconstructs the containment and merge decisions from saved
path results. It retains these decisions in `D.reports` during the run.

| Stage | Save | Condition for the next stage |
|---|---|---|
| Prepare the equations | Original and transformed equations, scaling, order, random matrices, slices, chart and seed | Check dimensions, degrees and indices. Keep the relation to every original equation. |
| Test containment | Input witness set, equation, sample points and evidence for each decision | Separate contained, cut and unresolved points. Repeat uncertain tests with a new sample. |
| Lift and track | Parent witness and root index for each lift, actual auxiliary slice, complex factor and path batches | For q witnesses and degree e, account for all q e lifts. Check every join before the next move. |
| Project and merge | Endpoints before projection, projected candidates and unresolved paths per dimension | Recheck the original equations. Keep singular and infinite endpoints separate. Never infer an empty set from failed paths. |
| Filter by membership | Candidates before filtering, higher-dimensional sets, test slices and individual path results | Retain unresolved points. A failed membership path cannot establish nonmembership. |
| Split components | Loop permutations, orbit merges, trace samples and independent degree bounds | Check bijections and repeat on a fresh slice. A trace test alone cannot prove completeness. |

Keep a separate checkpoint for each decision that removes candidates.
If a membership test changes, repeat the filtering and component split.
Reuse the unfiltered points. If a slice changes, repeat all stages that
depend on that slice. Keep each dimension's input separate from its
output until all required checks pass.
