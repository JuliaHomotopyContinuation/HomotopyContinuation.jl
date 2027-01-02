# Restart a computation from a checkpoint

A long computation can be interrupted, for example because a job on a cluster reaches its time limit. For this situation the results of completed stages can be stored on disk. Such a stored result is called a *checkpoint*. It is checked before it is saved and again before it is used.

To use checkpoints, set the option `checkpoints` to the path of a directory or to `DirectoryCheckpoints(path)`. The directory is created if it does not exist. To continue the computation, repeat the same call with the same directory. By default, `checkpoints = nothing` and nothing is stored on disk.

## Monodromy failure log

With `failure_log = "logs/failures.tsv"` the function `monodromy_solve` writes a table of all failed paths and rejected endpoints. By default, no such file is written. Each row is appended immediately. One should use a separate file for each system. The file can be changed when the computation is continued. Since some work after the last checkpoint is repeated, a path can appear more than once.

The most important columns are the following.

| Column | Meaning |
|---|---|
| `stage` | Distinguishes failures in the tracking from failures in checking the endpoint. |
| `loop_or_edge`, `start_orbit`, `route` | For the strategy `:petal`, the number of the loop and the index of the start solution. For a graph, the number of the edge, where `route` gives the direction. |
| `x_start`, `t` | The start point of the failed leg and the progress on this leg from 0 to 1. |
| `checkpoint_t`, `checkpoint_x` | An earlier point on the path, if the tracker returned one. |
| `p_start`, `p_target`, `scale` | Together with `x_start` these values can be used to repeat the path of a parameter homotopy. If tearing is used, they refer to the reduced system. |
| `residual_inf`, `jacobian_cond_2` | The residual and the condition number of the (unscaled) Jacobian at the point where the path stopped, in double precision. The value is `NaN` if it could not be computed. |

If a linear subspace is moved, the two subspaces are stored instead of the parameters. In this case, the start point can be given in the coordinates of the ambient space and the stop point in intrinsic coordinates. A complex vector is written as pairs `real,imag` separated by `;`, and the real vector `scale` uses the same separator. An empty field means that there is no value. Note that a large condition number does not prove that there is a singularity on the path.

## Automatic recovery

If some paths fail, or if a check is not successful, a part of the computation is repeated with different settings. What has happened can be seen with `diagnose(D)` for a decomposition, `diagnose(run)` for certified paths and `diagnose(err)` for an exception of type `CheckpointRejected`. The original results are kept in the reports.

| Observation | What is repeated | When the new result is accepted |
|---|---|---|
| A stored record is damaged or does not pass its checks. | The record is computed again, or the previous state of the monodromy computation is used. | The same checks are passed. |
| A certified path reaches the limit for the steps or the precision, or appears to be singular. | Only these paths are tracked again from the last checked points, with a different predictor and first step. | The same parameter segment, limits and proofs are used. The endpoints are certified again and are different from all other endpoints. |
| For an ordinary move, tracking back fails or it is not clear whether the endpoint is regular. | The path is tracked with certified path tracking from its start point. | The path is certified. The first result stays in the report. |
| The first homotopy of `:regeneration` or `:u_regeneration` fails, or its endpoints can't be used as start points for the second one. | The step is repeated with new random data, up to five times. | All paths are successful. After the last trial the successful paths are kept, and the result is partial. |
| Two paths of an intersection have the same regular endpoint. | Both paths are tracked again with stricter settings. | The endpoints are different. Otherwise, they are listed in `collisions`, and the result is partial. |
| For `:slices`, some paths fail or are duplicates. | The slice is solved again with a new seed and stricter settings. If all equations have a common factor, the equations for the cofactors are solved. | There are fewer unresolved paths, and no regular solution is lost. Isolated points with multiplicities that passed the local tests are kept. |
| A cycle in the endgame is incomplete. | The slice is solved again with the Cauchy endgame. | The same as in the previous row, and the cycles are complete. |
| It is not clear whether an endpoint is regular. | The slice is solved again without automatic scaling. | The endpoint can be certified. A large coordinate alone does not mean that the path diverges. |
| Several paths end at the same singular point. | The local algebra is computed, or membership in a component of larger dimension is tested. | See [singular witness points](geometry.md#recover-singular-witnesses). |
| The trace of all witness points is not zero and some points can't be classified. | We [search for missing witness points](geometry.md#recover-missing-witness-points) on the same slice. | The new points are distinct and satisfy the equations. The decomposition is computed again and passes the trace test. |
| A group of points does not pass the trace test. | New monodromy loops are used and, if there are more equations than needed, other random combinations of the equations. | Components that were already found are preserved, and each new group passes the trace test. |

Errors in reading or writing a file are not repeated. Tolerances are never increased, and certified paths are never replaced by ordinary ones.

The decomposition stops after 15 loops without progress. If points were joined but at least two groups still fail the trace test, a second attempt uses 30 such loops. With `max_loops_no_progress` the same number is used for both attempts. The second attempt and all other repetitions are disabled by `retry = false`.

For `:slices` each slice is solved again at most once. The report `r` of a slice contains both attempts in `r.retry`, together with the new seed, the settings and the decision. If there are singular points, `r.raw_statuses` contains the status of the paths before these points were analyzed, and `r.decisions` assigns the paths to witness sets. In a product of projective spaces `slice_type` refers to an entry of the result of `projective_witness_sets`.

In the following example the first step on the second leg is chosen too small for the maximal number of steps. The first attempt fails. Then, the first step is changed automatically, while the maximal number of steps remains the same.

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

Only the failed paths of a batch are repeated, and the next leg starts after all paths have passed the checks. Changing `retry` does not invalidate earlier results. To compute them again use `restart_from`. Further cases can be found in the [tests](../test/retry_test.jl).

The status of a report has one of the following values.

| Status | Meaning |
|---|---|
| `:ok` | There were no problems. |
| `:recovered` | All problems were resolved by further checks or by repeating a part of the computation. |
| `:partial` | Some problems remain. |
| `:blocked` | The next stage could not be started. |

Note that `:ok` and `:recovered` do not prove that a decomposition is complete.

## Run the three legs of u-regeneration

Recall that u-regeneration intersects a witness set with a hypersurface in three steps (see [choose a method](geometry.md#choose-a-method)). In this section we do these steps explicitly with certified paths and restart the computation in a second process. Both commands are run from the root of the repository.

```sh
store=$(mktemp -d)
julia --project=. benchmarks/nag/checkpoints.jl "$store" 2
julia --project=. benchmarks/nag/checkpoints.jl "$store"
```

The [example](../benchmarks/nag/checkpoints.jl) intersects the affine line with x² − 4 = 0. We start at x = 0 with u = 1 and u = −1.

| Leg | Move | Check at the end |
|---|---|---|
| 1 | Change x = 0 to x + u = 1/4. | Both roots of u² = 1 have a distinct lift. |
| 2 | Change u² − 1 to i(x² − 4). The slice is fixed. | The lifts end at distinct zeros of the new system. |
| 3 | Change the slice to u = 0. | The two endpoints have x = −2 and x = 2. |

The first process computes the legs 1 and 2 and saves four batches. The second process checks these batches and only tracks the two paths of leg 3. Since x² − 4 has degree two, the two distinct zeros are all zeros. For a general system this needs a separate proof.

The [tests](../test/checkpoints_test.jl) also contain a singular target, a truncated file and a batch in which the paths are in the wrong order. In another test we move to x² = 10⁻⁸⁷ and back, for which the enclosures are stored in arbitrary precision.

## Restart or change a leg

The function `checkpointed_certify_paths` tracks certified paths along a sequence of parameters, called waypoints. Two consecutive waypoints define one leg. The start points are divided into batches, and after each leg each batch is saved.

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

To continue a computation, the system, the start points and their order, the waypoints and the options must be the same. The number of threads can be different, but another batch size can change the batches.

* After an interruption, repeat the call. Only the unfinished batches are computed. If a file is missing or damaged, this batch is computed again on this leg and on all later legs.
* If some of the waypoints are changed, the legs before the first change are reused.
* With `restart_from = j` the leg j and all later legs are computed again. For `restart_from = 1` nothing is reused.
* The option `revision` should be changed if the algorithm or the rules for accepting a result are changed.
* If a new batch does not pass the checks, a `CheckpointRejected` exception is thrown. It contains `err.value.leg`, `err.value.indices` and `err.value.results`. This can also happen if all paths were successful, for example if the boxes of two endpoints overlap.

The result has the field `run.boxes`, the certified boxes for the endpoints in the order of the start points, and the field `run.history`, which contains the leg, the indices, the key and the source of each batch. The source has one of the following values.

| Source | Meaning |
|---|---|
| `:computed` | There was no stored result. |
| `:reused` | The stored result was used. |
| `:repaired` | The stored result was rejected and computed again. |
| `:refreshed` | The batch was computed without looking for a stored result, because of `restart_from` or because the batch on the previous leg was computed. |

### What is proved

1. The start points are certified, and their boxes are disjoint.
2. For every start point and every leg there is a certified path. Where two legs meet, one box lies in the region in which the zero of the other box is unique (see the [implementation](../src/certified_path_tracking/checkpointed_paths.jl)).
3. The endpoints are certified for the given parameters, and they are pairwise distinct. For d endpoints this needs up to d(d − 1)/2 comparisons.
4. A leg only starts if all batches of the previous leg have passed.

If a batch is reused, its path certificates are trusted. The stored data do not contain a proof for every step that could be checked independently.

The function is for regular paths of square affine systems. It does not certify singular endpoints, and it does not prove that the start points are all solutions.

## Restart the initial solve

The function `solve` can also be continued. As an example we consider a system with 20 solutions.

```julia
using HomotopyContinuation
@var x y
F = System([x^5 + y - 1, y^4 + x - 1], [x,y])
store = DirectoryCheckpoints("root-checkpoints")
R = solve(F; start_system = :polyhedral, checkpoints = store,
    seed = 43, batch_size = 8, certify = :full, tearing = :none)
ndistinct_certified(R.certification)  # 20
```

Here, the tracking of the paths and the endgames are saved in batches. The default for `batch_size` is 64. For the polyhedral homotopy both the toric pass and the coefficient pass are saved, so the example has three batches for each pass and three for the endgames. The total degree and multihomogeneous homotopies have a single pass.

After a restart, some parts are computed again. This includes the setup, the comparison of solutions from different batches, paths that are tracked a second time, and the final [certification](../src/core/solve/checkpoints.jl), for which individual certificates can be reused.

Checkpoints are available for `solve(F; ...)` if `F` is a system of polynomials and no start points are given. The method `:slices` of `nid` uses this function. In the [tests](../test/solve_checkpoint_test.jl) a computation is interrupted twice, a damaged batch is replaced, and two paths in different batches end at the same singular point.

## Resume monodromy

In the following example `monodromy_solve` is stopped after at least five paths, and then continued.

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

It is also possible to continue in another Julia process. For this, the same system, seed, number of workers and tracking options must be used. If checkpoints are used, the default seed is zero. The timeout, the function `stop_callback` and the maximal number of loops without progress can be changed. The timeout starts again, whereas the number of paths includes the earlier ones.

| Computation | When it is saved | What is done after a restart |
|---|---|---|
| `monodromy_solve` | When the active loops or the graph are finished, when the computation is stopped, and after a time interval. | The solutions, the loops and the random number generators are restored and checked. |
| `monodromy_decompose!` | After the first trace samples and after each loop. | The partition is checked and the trace tests are computed again. Numerical and certified tracking have separate checkpoints. |
| `certify_monodromy_group` | After each successful loop. | The base points are certified again, the endpoints are compared with them, and the group is computed again from the permutations. Loops that failed are not saved. |
| [`certify_component_groups`](geometry.md#check-component-groups-after-decomposition) | After each successful loop of a witness slice. | The group is computed again and compared with the components and the given generators. With the same seed the number of loops can be increased. |

The time interval for `monodromy_solve` is `checkpoint_interval = 120` seconds. The file is written after all threads have finished their current batches, so that the actual interval can be longer. With `checkpoint_interval = Inf` it is only saved at the end of a round and when the computation is stopped.

For `graph = :petal` up to two loops are active at the same time, and both are saved together with the solutions. Checkpoints from older versions with a single loop can still be read, but older versions can't read a checkpoint with two loops.

There are always two records, so that the previous one is used if the newer one is damaged. If a decomposition is interrupted, usually one loop is lost. The first trace samples and the final move to the given parameters may have to be repeated.

A checkpoint for `monodromy_solve` contains numerical results, and loading it does not certify the paths. For this use `certify_monodromy_group`. If a function for sampling parameters or a group action is changed, set `checkpoint_revision` to a new value. Such functions should only depend on their arguments and the given random number generator, because other data can't be restored.

## Use the same store for other stages

Checkpoints can also be used for other computations. The function `checkpoint!` computes a result and saves it. If the function is called again with the same name and the same input, the stored result is returned. The results of other stages are passed as `parents`. If one of them changes, all stages that depend on it are computed again.

In the following example we first compute two roots of unity and then points on a line.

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

The function `validate` must return `true` for a correct result. What is known about a checkpoint depends on this test. In the example we use exact arithmetic. For floating point numbers one should use enclosures, or a test with a tolerance. If the computation or the test fails, the previous record is kept. With `refresh = true` the stored result is ignored.

`MemoryCheckpoints()` stores the results in the memory of the current process and is useful for small examples. For large computations use a directory.

All data on which the result depends should be given as input. If random numbers are used, it is best to compute the matrices, slices and orders in a first stage from a seed, and to pass this stage as a parent. The program itself and the description of the problem should be kept, because they can't be recovered from the directory. For more information see the [implementation](../src/checkpoints.jl).

### Storage requirements

Each record is first written to a temporary file in the same directory, and the file is renamed after it has passed the checks. Therefore, an interruption does not destroy the last complete record. For monodromy, there should be enough disk space for two records and one temporary file. The current state of the computation stays in memory while it is written.

* Only use directories whose content you trust. Each file has a [SHA-256](https://docs.julialang.org/en/v1/stdlib/SHA/) checksum, which is checked before the data are read. This detects damaged files, but not files that were changed on purpose, and Julia's [Serialization](https://docs.julialang.org/en/v1/stdlib/Serialization/) is only safe for trusted data.
* A checkpoint can only be used with the same versions of Julia, HomotopyContinuation.jl, Arblib and MultiFloats, and on the same type of machine. Changes in your own code are not detected. In this case, use another `revision`.
* Only one process should write to a directory for the same computation.
* After a power failure it is not guaranteed that the last record was written. If there is an error in reading or writing a file, the computation stops.
* To use a different kind of storage, define a subtype of `CheckpointStore` with the methods `HomotopyContinuation.read_checkpoint(store, key)` and `HomotopyContinuation.write_checkpoint!(store, key, bytes)`. The first returns a vector of bytes, or `nothing` if the key does not exist. The second must write the record completely or not at all.

## Checkpoints for numerical decomposition

The function `nid` saves its intermediate results in several stages, which are described in the [guide](geometry.md). The following table explains what should be stored for each stage, and what has to be checked before the next stage starts. It is meant for extending the implementation. During the computation the decisions are also available in `D.reports`.

| Stage | What is stored | What has to be checked |
|---|---|---|
| Prepare the equations | The original and the transformed equations, scaling, order, random matrices, slices, chart and seed. | Dimensions, degrees and indices. The relation to every original equation must be known. |
| Test containment in a hypersurface | The witness set, the equation, the sample points and the reason for each decision. | Points that are contained, not contained and undecided are separated. Uncertain tests are repeated with a new sample. |
| Lift and track | For each lift the witness point and the root of unity, the slice, the complex factor and the batches of paths. | For q witness points and an equation of degree e there are q e lifts. The points where two moves meet are compared. |
| Project and merge | The endpoints before the projection, the projected points and the unresolved paths for each dimension. | The original equations are satisfied. Singular endpoints and paths to infinity are kept separately. Failed paths do not imply that the set is empty. |
| Test membership | The points before the test, the sets of larger dimension, the slices and the results of all paths. | Undecided points are kept. If a path fails, this does not mean that the point is not contained. |
| Decompose into components | The permutations of the loops, the orbits, the samples for the trace test and degree bounds. | The permutations are bijections, and the test is repeated on another slice. A trace test alone does not prove completeness. |

Each decision that removes points should have its own checkpoint. Then, if a membership test is changed, only this test and the decomposition have to be repeated. If a slice is changed, all stages that depend on it have to be repeated.
