# Numerical algebraic geometry

Let F be a system of polynomials in n variables. Its zero set V(F) is an algebraic variety, and a *numerical irreducible decomposition* represents the irreducible components of V(F) by witness sets. This guide explains how to compute such a decomposition with `nid`, and what we can do with the witness sets afterwards.

The theory is explained in [Numerical Irreducible Decomposition in Julia](https://arxiv.org/abs/2608.01966). Further papers are discussed in the [research report](numerical_algebraic_geometry.md), and the [algorithm index](algorithm_tests.md) lists a source and a test for every method. The test systems are described in the [reference calculations](../benchmarks/nag/README.md).

## Compute a decomposition

Let us consider two equations in two variables.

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

Both equations vanish on the circle c = 0. Away from the circle the two linear factors must be zero, and this gives the point (2,1). The output therefore reports a component of dimension 1 and degree 2, since a generic line intersects the circle in two points, and a component of dimension 0 and degree 1.

Recall that a witness set for a component X consists of a system of equations, a generic linear subspace L (the slice) and the points in X ∩ L. The following functions return the data of a decomposition.

* `components(D)` returns the witness sets of all components as a vector.
* `witness_sets(D)` returns a dictionary from the dimension to the witness sets of the irreducible components.
* `witness_supersets(D)` returns the witness sets before they were decomposed.
* `degrees(D)` and `ncomponents(D)` count the components that are classified as irreducible. With `only_irreducible = false` the undecided ones are counted, too.
* `D.reports` contains information about the paths that were tracked.

For a witness set `W`, `solutions(W)` returns the points and `results(W)` the corresponding path results, or `nothing` if `W` was not computed by path tracking. The number of points is `degree(W)`. If points are missing in `W`, this number is smaller than the degree of the variety.

By default, `nid` chooses a random seed for each call unless checkpoints are used. To repeat a computation use `seed = seed(D)`.

With `max_codim = k` only components of codimension at most k are computed. In this case, an empty result does not mean that F has no zeros.

## Watch a calculation

On an interactive terminal `solve`, `monodromy_solve` and `nid` display their progress on standard error. There are [three examples](../benchmarks/nag/terminal_progress.jl), which can be run from the root of the repository.

```sh
julia --project=. -t4 benchmarks/nag/terminal_progress.jl
```

The first line shows the method and the current stage. Below it are a progress bar or a spinner and several counts. For example:

```text
solve · polyhedral  /  tracking
Tracking 864 paths...  ━━━━━━━━────────  432/864  50%  ETA: 0:00:09
                  # paths tracked: 432
  # non-singular solutions (real): 432 (0)
      # singular endpoints (real): 0 (0)
         # total solutions (real): 432 (0)
```

The following counts are displayed.

| Computation | Output |
|---|---|
| `solve` | The paths in the current stage, the regular and singular endpoints (the number of real ones is in parentheses) and, at the end, the distinct certified solutions and the failed paths. |
| `solve` with many `target_parameters` | The number of solved parameters, tracked paths and results. |
| `certify` | The number of processed, certified and distinct solutions. For a `ResultIterator` also the number of certificates stored on disk. |
| `monodromy_solve` | The solutions found (orbits, if there is a group action), the new solutions in the current (last) loop, the generated loops (without change), an estimate for the number of solutions, and the tracked and failed paths. |
| `nid` | First, the current hypersurface or slice and the number of witness points in each dimension. Then, the witness set that is decomposed, the points left to classify and the degrees of the components found. The last line states if the result is partial. |
| `intersect_witness_sets` and `membership(points, W)` | With `show_progress = true`, a spinner, the status and the number of points that were tested. |

### Estimated time remaining

While a bar runs, the line shows `ETA: h:mm:ss`, and at the end the elapsed time `Time: h:mm:ss`. The estimate is the number of remaining items divided by the measured rate. It only refers to the current step of the computation, for instance the current move of a slice. Later steps and repeated paths are not included. If no estimate is available, the elapsed time is shown.

If the size of the terminal is changed, an earlier frame can remain visible above the display. When other tasks write to the same terminal, `TerminalProgress(stderr; live = false)` prints a plain log instead.

### Decomposition with checkpoints

The following command decomposes a [system with two spheres, two parabolas, two lines and one point](https://arxiv.org/pdf/1010.3129#page=12). The last argument is a directory for the checkpoints. After an interruption the same command continues the computation.

```sh
julia --project=. benchmarks/nag/literature/demo.jl alrashed_ex511_spheres_parabolas u_regeneration ./sphere-run
```

During the intersection with the last hypersurface the display looks like this.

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

The equations are sorted by degree, so that the number of an equation can differ from its position in `F`. A different sequence can be given by the option `order`. The time includes compilation. At the end we get the following output.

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

These are the two spheres, the two parabolas, the two lines and the point. Here, `diagnose(D)` has the status `:recovered`. Some of the paths end at singular points, and it was checked that these points lie on components of larger dimension.

The display is controlled by the option `progress`, which is also available for `witness_superset`, `regenerate` and `decompose`. These functions do not display anything by default.

| Option | Behavior |
|---|---|
| `progress = :auto` | The default for `solve`, `monodromy_solve` and `nid`. Nothing is printed if the output is redirected or if the computation takes less than 0.4 seconds. |
| `progress = false` | No output. |
| `progress = true` | Write to standard error. A plain log is printed if the output is redirected. |
| `progress = io` | Write to the stream `io`. A file receives plain text. |
| `progress = TerminalProgress(stderr; color = false, interval = 0.25)` | Choose the stream, the colors and the number of seconds between two updates. With `live = false` the cursor is not moved. By default, `NO_COLOR` is respected. |
| `progress = e -> push!(events, e)` | The function is called for every event. An event has the field `kind` and the elapsed seconds `elapsed`. The remaining time is given by `eta_seconds`, which can be `nothing`, and `eta_scope`. The function may be called from another task, and an exception stops the computation. |

For example, the events can be collected in a vector.

```julia
events = NamedTuple[]
D = nid(F; progress = e -> push!(events, e), checkpoints = store, seed = 17)
filter(e -> e.kind in (:layer, :witnesses, :retry, :components), events)
```

## Choose a method

A decomposition is computed in two steps. First, we compute one witness set for each dimension. Then, these witness sets are decomposed into irreducible components by monodromy. The option `method` determines how the first step is done.

| `method` | Description |
|---|---|
| `:u_regeneration` (default) | Intersect with one equation after the other. The start points for an equation of degree d are obtained from the d-th roots of unity in an additional variable u. |
| `:regeneration` | Intersect with one equation after the other. The start system for a new equation is a product of general linear forms. |
| `:slices` | For every dimension, intersect V(F) with a random linear subspace and solve the resulting system. The equations are replaced by random combinations. |

The method `:slices` is the default if one of the options `dimensions`, `start_system` or `endgame_options` is used, because only `:slices` has these options.

Let us explain the intersection with a hypersurface h = 0 of degree d. We start with an equation h₀, which is either uᵈ − 1 or a product of d linear forms.

1. The first homotopy moves the slice, such that the given witness points become zeros of h₀.
2. The second homotopy deforms h₀ to h. The slice is fixed.
3. The third homotopy moves the slice back and removes u. It is not needed for `:regeneration`.

If the first homotopy fails, or if its endpoints can't be used as start points for the second one, another random slice is chosen. The maximal number of trials is `max_trials_u_homotopy = 5`. If the last trial also fails, we continue with the paths that were successful, the result is marked as partial and a warning is printed. The warning can be disabled by `warning = false`.

The two steps of `nid` can also be called individually. `witness_superset(F)` and `regenerate(F)` only compute the witness sets, and `decompose(D)` decomposes them. For a system with parameters the values are given by `target_parameters`. The option `max_paths` limits the number of paths in each initial solve and in each intersection.

### Components with multiplicities

In regeneration witness points are used as start points for homotopy continuation. For this, the Jacobian must have full rank at these points. Therefore, regeneration only finds the reduced components of V(F), and only if the components of the first equations from which they arise are also reduced. See Remark 2.5 and Theorem 5.1 in [arXiv:2608.01966](https://arxiv.org/abs/2608.01966).

If a path of the second homotopy ends at a singular point, `nid` checks whether the point lies on a component of larger dimension. In this case nothing is lost. Otherwise, the result is marked as `:partial`, and there are two options.

* `nid(F; method = :slices)` also finds components with multiplicities. Here, singular points only appear as endpoints of paths, and they are deflated afterwards.
* `nid(F; sorted = :randomized)` replaces the equations by random combinations: the equations are sorted by decreasing degree, and the i-th new equation is a combination of the equations from the i-th on. This is sufficient if the components are reduced and only the intermediate steps are not (Proposition 5.3). Since the equations of largest degree come first, this can take much longer.

For example, V(F) for the cyclic 4-roots consists of two reduced curves of degree 2. By default, none of them is found and the result is `:partial`. Both options find them.

## Diagnose a result

Whether there were problems in the computation can be seen with `diagnose`.

```julia
report = diagnose(D)
report.status
report.events
```

The status is `:ok`, `:recovered`, `:partial` or `:blocked`. See [automatic recovery](checkpoints.md#automatic-recovery) for their meaning. Each event refers to an entry of `D.reports`, for instance `D.reports[5]`. The indices in an event for a path are the indices of the start points of that homotopy (see the field `leg` of the report). In the decomposition step they are the indices of the witness points in that dimension.

If part of the computation fails, `nid` repeats it with different settings. This can be disabled by `retry = false`.

## Recover missing witness points

If witness points are missing, `nid` and `decompose` can find them by monodromy. In the following example we intersect the parabola y = x² − 1 with the line y = 0. There are two intersection points, but we only supply one of them.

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

The second point was found, and the witness set `W` itself is not changed. A search starts if the first monodromy loops reach new points, or if some points could not be classified and the trace test for all points has an error of at least `trace_tol`. The new points are only added if they satisfy the equations, are distinct, and pass the trace test. Otherwise, the original points are kept. For regeneration the witness sets are also checked before the intersection with the next equation.

Note that a component without any starting point can't be found in this way. If the witness set was already marked as `:partial`, then `diagnose(D).status` remains `:partial`.

If points are supplied by the user, the trace test is performed for two directions of the slice, because a symmetric subset of the points can pass the test for one direction. To illustrate this, we consider the curve $y=x^4$ and the line $y=1$, which intersect in four points. If only the two points with $x=1$ and $x=-1$ are given, the sum of their $x$-coordinates is zero for all parallel lines. Therefore, the trace test is passed, although two points are missing. This is detected if the line is also rotated.

* `recover = false`: do not search for missing points. By default, `recover` has the same value as `retry`.
* `max_loops_no_progress = 15`: the search stops after this number of loops without progress. For `0` there are no loops.

With `certified_tracking = true` and in the function `monodromy_decompose!` no points are added.

## Recover singular witnesses

The method `:slices` can also find points and components with multiplicities. Let us consider the following [system by Macaulay](https://arxiv.org/pdf/2103.05738#page=9).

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

The regular solution is (−2,2). The other three paths end at the origin, which is a solution of multiplicity 3. For the origin we need additional equations to get a regular system. Therefore, the two points are in different witness sets, which are returned by `witness_superset(F; dimensions = (0,)).sets`. In contrast, `witness_set(F; dim = 0)` returns a single witness set and throws an error if several are needed.

A singular endpoint can have two reasons.

1. It is an isolated point of the intersection with the slice, but it has a multiplicity. We estimate the multiplicity from the local algebra and compare it with the number of paths. Then, equations are added: first coordinates that are zero, then [minors of the Jacobian](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf#page=14). The point is certified for the new system and must satisfy the original equations. The reported multiplicity refers to the equations after explicit powers were removed. For the original system use `local_algebra(W, i)`.
2. It lies on a component of larger dimension. This is tested by moving the slice of an earlier witness set through the point, or by testing whether the line through the point and a known witness point is contained in the variety (`:line_membership` in `r.decisions`). In this case no component is added.

If neither can be decided, the result is marked as partial. The automatic computation is limited to order 5 and 500,000 matrix entries for the local algebra, codimension 6 and 128 minors per step for the deflation, and 32 evaluations for each line. Examples with multiplicities two, three and four are given in the [paper tests](../benchmarks/nag/literature/README.md).

## Use conjugation during decomposition

If the coefficients of F are real, complex conjugation maps V(F) to itself. This can be used to save paths in the decomposition.

* If the slice is real and the complex conjugate of every witness point is again a witness point, the trace test only needs to track one translation of the slice. The other one is obtained by conjugation.
* If the slice is complex and the first four monodromy loops make no progress, we track the points to the complex conjugate of the slice and conjugate the endpoints. Since conjugation can exchange components, two such maps are composed before points are joined.

This is not used for certified path tracking, or if the points are only certified for a square subsystem. It can be disabled by `conjugation = false` in `nid`, `decompose` and `monodromy_decompose!`.

## Interpret the result

The following fields of a witness set `W` describe how reliable it is.

`W.coverage` describes the origin of the points.

| Value | Meaning |
|---|---|
| `:supplied` | The points were given by the user. |
| `:numerical` | The points were computed numerically. |
| `:partial` | Some paths could not be resolved, or start points were lost. |
| `:degree_bound` | The number of points is equal to the degree bound for the square system on this slice, or the points are isolated. This gives no information about other dimensions. |

`W.trace_status` is the result of the trace test.

| Value | Meaning |
|---|---|
| `:heuristic_complete` | The points pass the numerical trace test. |
| `:trace_union` | The monodromy loops did not join all of the points, but their union passes the trace test. |
| `:inconclusive` | It could not be decided whether the points form a component. |
| `:certified_incomplete` | It is certified that the trace is not zero, so that points are missing. |
| `:not_applicable` | No trace test is needed, for instance in dimension zero. |
| `:untested` | The witness set was not decomposed. |

Recall that the trace test checks whether the sum of the witness points is an affine linear function when the slice is translated. A union of components also passes this test, and a component that was not found at all can't be detected by it. A numerical decomposition is therefore not a proof. It also only describes the components as sets, and is not a primary decomposition of the ideal.

To make errors less likely, the following is done in the decomposition step.

* If a group of points is a proper subset of the witness set, the trace test is repeated for a second direction of the slice. It is also tested whether the group is a union of smaller groups with zero trace. For this, pairs are tested in groups of up to 64 points, and larger subsets in groups of up to 24 points.
* A monodromy loop only joins two points if the path is confirmed by certified path tracking or, if this is not possible, by tracking the path back to its start. In `audit` the two cases are `:certified_spanning_tree` and `:reverse_verified`. If there are more equations than the codimension k, the certified paths use k of the equations, and the value is `:certified_subsystem`. If V(F) has codimension k at the start point, this still proves that both points lie on the same component.
* Two paths of the same homotopy can't have the same regular endpoint. If this happens, both paths are tracked again. See `retries` and `collisions` in the report.
* If some groups remain undecided, new loops are tried. The previous result is stored in `result.retry`.

One should also look at `D.reports` if there are no components. If paths have failed, it is not clear that V(F) is empty.

### Certification

By default, the witness points are certified as distinct zeros of a square system. If there are more equations than variables on the slice, this is a square system obtained from the equations, and for the other equations only the residuals are checked. In this case `certification(W)` is `nothing`, and the square system and its certificates are `W.square.system` and `W.square.certification`.

* `certify_overdetermined = true`: certify that the witness points are zeros of all equations. Points for which this is not possible are left out, so that the result can be empty or partial. For deflated witness sets the certificate refers to the equations after the deflation. The original equations are `W.system`. This option is always used for rational functions and for certified tracking.
* `certified_tracking = true`: use certified path tracking for moving the slices and for the decomposition. The initial solve is still numerical, with certified endpoints. If a path can't be certified, the error `CheckpointRejected` can be thrown.

With certified tracking a monodromy loop proves that two points lie on the same component. The trace test computes an interval for the trace. If the interval does not contain zero, the group is not complete. If the interval is too wide, the result is inconclusive, and more loops do not change this.

It is also possible to certify a single loop by `certify_monodromy_loop` (see the fields `certified`, `return_code` and `permutation`), and a single trace test by `certify_parallel_trace` (see the fields `status`, `certified_paths`, `total_paths` and `defect_upper_bound`).

## Check component groups after decomposition

The monodromy group of a component consists of the permutations of the witness points that we get by moving the slice along loops. The function `certify_component_groups` computes certified permutations in this group. It does not change the decomposition.

As an example we consider the union of a parabola and a line. When the slice y = t moves around zero, the two points on the parabola are exchanged, and the point on the line is fixed.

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

The i-th entry of `component_groups(R)` belongs to the i-th entry of `components(D)`. It is `nothing` if no group is available. A group acts on the labels 1, ..., d, where d is the degree of the component. The field `indices` gives the corresponding points of the witness set, and `generators` the permutation for each loop. The letters S, A and C stand for symmetric, alternating and cyclic groups. For other groups only the order is given.

Usually one calls `certify_component_groups(D)` without loops. Then, 15 random loops are used, and this number can be changed by `nloops`. For a single component use `certify_component_group(components(D)[i])`.

The options `loops` and `generators` are optional. For a decomposition they are dictionaries, where the key is the index in `witness_supersets(D)`, and for a single component they are vectors. A permutation maps the index of each start point to the index of its endpoint.

* If both are given, each loop must give the corresponding permutation. Each loop starts and ends at the slice of the witness set.
* If only `generators` is given, it is tested whether these permutations are contained in the group generated by the loops, and whether they generate the same group. The field `membership` has one entry for each permutation.
* If none of them is given, the orbits of the group are compared with the decomposition.

The result is given for each witness set by `layer.status`.

| Layer status | Meaning |
|---|---|
| `:verified` | All loops are certified and the orbits agree with the decomposition. If generators were given, they were confirmed. |
| `:conflict` | A certified permutation exchanges points of different components, or a loop does not give the proposed permutation. |
| `:inconclusive` | A loop could not be certified, a component still has several orbits, or the two groups could not be shown to be equal. See `layer.reason` and `group.loops`. |
| `:unsupported` | There are too few equations, or the equations can't be reduced to a square system, or the equations for tracking are not those of the reduced variety. |
| `:not_applicable` | The dimension of the variety is zero, or it is the whole space. |

Note that the computed permutations can generate a proper subgroup of the monodromy group. The field `full_symmetric` is `true` if all permutations of the points were found, and `fiber_complete` is `true` if the number of points is equal to the Bézout bound. The computation does not prove that all components were found.

A computation can be continued with the same checkpoint directory, the same seed and a larger value for `nloops`.

## Operate on witnesses

Witness sets can be used for sampling, for testing membership and for computing intersections. The following example uses the circle from the first section.

```julia
circle = only(components(D, 1))
moved = sample(circle; seed = 29)
back = move_slice(moved, circle.slice; seed = 43)
membership(circle, [0,3])       # :member
trace_test(circle)              # relative trace error, near zero
points = sample_points(circle, 10; seed = 5)
cut = intersect_hypersurface(circle, x)
```

Most of these functions can also be used for pseudo-witness sets, see [operations on images](#operations-on-images). The construction of slices is explained in [linear subspaces](linear_subspaces.md).

Witness sets and sampling:

| Function | Description |
|---|---|
| `witness_set(F; dim = d)` | Compute a witness set on a random slice. Instead of `dim` one can use `codim`. By default, the dimension is the corank of the Jacobian at a random point, and no component has a smaller dimension. Rational functions are allowed. |
| `witness_set(F, L)` | Use the slice `L`. If `L` is not generic, points can be missing. `witness_set(F, L, points)` constructs a witness set from given points, which are checked. |
| `sample(W)`, `move_slice(W, L)` | Move the witness points to a random slice or to the slice `L`. An error is thrown if a path fails. |
| `sample_points(W, N)` | Return N points on the variety, obtained from random parallel slices. |
| `trace_test(W)` | Return the relative trace error for two parallel slices, or `Inf` if a path fails. With a subset of the points as second argument only these points are tested. |

Membership and intersections:

| Function | Description |
|---|---|
| `membership(W, x)` | Test whether the point x lies on the variety by moving the slice through x. Returns `:member`, `:nonmember` or `:inconclusive`. The last value means that a path failed or that witness points are missing. `x in W` returns a Boolean and throws an error if the test is inconclusive. |
| `membership(x, D)` | Return the components of the decomposition that contain x. `x in D` returns a Boolean. |
| `X ∩ Y`, `W ∩ h` | Intersect two witness sets, or a witness set with the hypersurface h = 0. Returns one witness set, or a vector if the intersection is empty or has points on several slices. |
| `intersect_hypersurface(W, h)` | The same as `W ∩ h`, but returns a decomposition together with the path reports. |
| `intersect_witness_sets(X, Y)` | Return the components of the intersection as a vector. Components for which membership in X and Y can't be decided are left out with a warning. See [below](#intersect-components-of-one-system). |
| `diagonal_intersection(X, Y)` | Intersect by moving the product of the witness sets to the diagonal. The intersection must have the expected dimension. |

Projections and projective varieties:

| Function | Description |
|---|---|
| `project_witness(W, A)` | Compute the image under the linear map A. Its dimension is estimated from the tangent space. |
| `projection_fiber(F, A, y)` | Compute the points of V(F) that are mapped to y. For example, for xy = 1 and the projection to x, zero lies in the closure of the image, but the fiber is empty. |
| `projective_nid(F; groups)` | Decompose a variety in a product of projective spaces on a random affine chart. The result has the fields `decomposition` and `patches`. A component that does not meet the chart is not found. |
| `projective_witness_sets(F, counts; groups)` | Compute the points for each given multidegree. The equations must be homogeneous in each group of variables. |

Singular points and local geometry:

| Function | Description |
|---|---|
| `tangent_space(F, x)` | Compute the kernel of the Jacobian at x. At a singular point its dimension can be larger than the local dimension. If a witness set is given, x must lie on its variety. |
| `singular_locus(F; expected_rank)` | Compute the points where the rank of the Jacobian drops, by using minors. This does not decide whether there are embedded components. |
| `deflate_witness(F, L, points)` | Add minors of the Jacobian until the points are regular or the maximal depth is reached. All points must have the same rank. |
| `local_algebra(W, i)` | Estimate the multiplicity of the i-th witness point. `local_algebra(F, x)` computes a basis of the truncated dual space at x and the Hilbert function. The status is `:truncated` if the dimension does not stabilize. |
| `local_branches(F, x; radius, neighborhood)` | Compute the local branches of a curve at x. The neighborhood must isolate the fiber of x under the projection. It is useful to repeat the computation with a smaller radius. |

Real points:

| Function | Description |
|---|---|
| `ed_critical_points(F, center)` | Compute the critical points of the Euclidean distance to `center` on a smooth complete intersection. |
| `real_points_per_component(F, center)` | Compute real points by minimizing the distance to `center`. An empty result does not prove that there are no real points. |

The functions `tangent_space`, `singular_locus`, `ed_critical_points` and `local_algebra(W, x)` also accept a witness set instead of the system. In this case, the result only refers to the variety of the witness set.

### Use the decomposition

A decomposition can be used like a collection of its components.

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

Here, `degree(D)` is the sum of the degrees of the components of largest dimension. If a point satisfies the equations but is not contained in any component, the decomposition is incomplete, for example because of `max_codim`. In this case `membership` prints a warning and `in` throws an error.

### Intersect components of one system

We can also intersect two components of the same system, for instance the sphere and the plane from the last example.

```julia
sphere = only(W for W in D if degree(W) == 2)
plane = only(W for W in D if dim(W) == 2 && degree(W) == 1)
only(sphere ∩ plane)           # the circle, dimension 1 and degree 2
```

Both components have the same equations. For the intersection we leave out the factors that do not vanish on a component. This gives `f` for the sphere and `z` for the plane. If the equations are not given in factored form, for example after `expand`, a part of the intersection can be hidden in a larger component of the combined equations. A warning is printed in this case, and it is better to use equations that are only satisfied by one of the components.

Powers of explicit factors are removed for tracking. For example, (x − 1)² = 0 in two variables has one witness point of multiplicity two. The multiplicity can be computed from the original equations.

## Work with projections

Let X be a variety and π a map. The image of a variety under a map is in general not closed, and equations for it are usually not known. A *pseudo-witness set* describes the closure Y of π(X) without equations for Y. It consists of the equations for X, the map, an image slice M, a fiber slice N, the image points on M and their preimages (lifts) in X. If the general fiber of π is finite, no fiber slice is needed.

In the following example we project a curve with two components to (x,z). The image is the union of the cubic z = x³ and the line z = 0.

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

The function `decompose` for pseudo-witness sets uses the same monodromy method as for witness sets. The loops move M and N, and the trace test uses the sum of the image points. Two components of X with the same image give one component of Y. The result is a vector of pseudo-witness sets.

The status of the trace test is `:heuristic_complete`, `:trace_union` or `:inconclusive`, and `:not_applicable` if the image has dimension zero or is the whole space. The default for `trace_tol` is `1e-8`, which is smaller than the default `1e-6` for witness sets. The reason is that two points near a common asymptote have an almost linear trace, so that an irreducible image could be split for a larger tolerance.

Missing points are searched as for [witness sets](#recover-missing-witness-points). The number of loops and of added lifts is stored in the last entry of `reports`. It is also possible to decompose a vector of pseudo-witness sets. The option `certified_tracking = true` is only available for witness sets.

### Operations on images

| Function | Description |
|---|---|
| `pseudo_witness_set(W, map)` | Construct a pseudo-witness set. The map is a list of variables, a matrix, a `LinearProjection`, a `PolynomialMap` or a `RationalMap`. If the map is not linear and W is reducible, the result may only describe the image of one component. In this case, one should decompose W first. |
| `sample(PW)`, `move_slice(PW, M, N)` | Move the lifts to new slices. The fiber slice N is optional. |
| `sample_points(PW, N)` | Return N points on the image. |
| `trace_test(PW)` | Return the relative trace error for the image points. `projected_trace_test(PW)` returns a status and uses several directions. |
| `is_irreducible(PW)` | Returns `true` for a component from `decompose` that passed the trace test, and for degree one. If `PW` was not decomposed, the result is `:undecided`. |
| `membership(PW, y)` | Returns `:in_image`, `:in_closure_only`, `:in_closure`, `:nonmember` or `:inconclusive`. More information is returned by `pseudo_membership`. |
| `linear_subspace(PW)` | Return the image slice M. |
| `intersect_hypersurface(PW, h)` | Intersect the image with h = 0. If the map is not a projection to coordinates, the option `variables` is needed. |
| `slice_pseudo_witness(PW, eqs, vars)` | Intersect with several equations. The result has the fields `components` and `unresolved`. |
| `intersect_witness_sets(X, Y)`, `diagonal_intersection(X, Y)` | Intersect two images in the same space. Returns a vector of pseudo-witness sets. |
| `pseudo_witness_set(PW, A)`, `project_witness(PW, A)` | Project the image by the matrix A. For the first function coordinate indices or variables can be used instead of A. |
| `image_dimension(PW, A)` | Estimate the dimension of this projection. |
| `decompose(PW)` | Decompose the image into irreducible components. |
| `tropical_membership(PW, w)`, `newton_polytope(PW)`, `implicitize(PW)` | Obtain information about the equation of a hypersurface. |
| `local_algebra(PW, i, j)` | Estimate the multiplicity of X at the j-th lift of the i-th image point. |
| `audit(PW)`, `cross_check(PW)`, `verify_pseudo_witness(PW)` | Check the data of the pseudo-witness set. |
| `solutions`, `degree`, `dim`, `codim`, `ambient_dim`, `system`, `certification` | Return the data. The points and dimensions are those of the image. |

Note that `local_algebra(PW, i, j)` describes X and not the image. For example, y = x², u² = 0 is a double curve, but its image in the (x,y)-plane is a reduced parabola. The functions for component groups are only available for witness sets.

A component from `decompose` still has the equations of the whole set. Therefore, `slice_pseudo_witness` tests whether the points in the intersection lie in the image described by `PW`. Parts for which this can't be decided are returned in `unresolved`, and `intersect_hypersurface` leaves them out.

Two components from the same call of `decompose` have the same equations for X, and these equations are singular at the points where the components meet. Such points are not found by the intersection functions, and for pseudo-witness sets the result can be empty without a warning. The same can happen in `intersect_witness_sets` for witness sets. To intersect two components it is better to describe them by separate equations.

## Work in projective space

If F is homogeneous, V(F) is a variety in projective space. In this case, dimensions, codimensions and slices are projective. For example, the following system defines the twisted cubic.

```julia
using HomotopyContinuation
@var x y z w
C = System([x*z-y^2, x*w-y*z, y*w-z^2], [x,y,z,w])
D = nid(C)
degrees(D)                        # Dict(1 => [3]), a curve of degree 3
W = witness_set(C; dim = 1)
is_linear(linear_subspace(W))     # true, the slice has no constant terms
```

The witness points are representatives on a random affine chart. With `projective = false` we get the affine cone, whose dimension is larger by one.

For varieties in a product of projective spaces there are the functions `HomotopyContinuation.projective_nid(F; groups)` and `HomotopyContinuation.projective_witness_sets`. Note that the degree on an affine chart can differ from the multidegrees.

## Restart a run

To continue a computation after an interruption, call the function with `checkpoints = DirectoryCheckpoints(path)` and a fixed `seed`, and repeat the same call later. The option `batch_size` sets the number of paths that are saved together, and `checkpoint_revision` can be changed to ignore earlier checkpoints. Only directories whose content is trusted should be used. See [checkpoints and recovery](checkpoints.md) for more information.
