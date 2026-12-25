# Tracker

[`Tracker`](@ref) is a data structure to track for a given [`AbstractHomotopy`](@ref) ``H(x,t)`` a solution
``x`` from ``t₁ ∈ ℂ`` to ``t₀ ∈ ℂ``, i.e.,  ``H(x,t₁) = 0`` and ``x'`` with ``H(x',t₀) = 0`` is
returned.
This is done by following an implicitly defined smooth path ``x(t)`` using a predictor-corrector
scheme. In particular, it is assumed that for all ``t`` on the line segment between
``t₁`` and ``t₀`` the Jacobian ``H_x(x(t),t)`` has full column-rank.
The algorithm uses as a predictor a Padé approximant of order (2,1) and as a corrector
Newton's method. The details of the algorithm are described in the article [[Tim20]](https://arxiv.org/abs/1902.02968).

## Constructor and Options
```@docs
Tracker
TrackerOptions
```

Version 3 replaces `TrackerParameters` and the constants
`DEFAULT_TRACKER_PARAMETERS`, `CONSERVATIVE_TRACKER_PARAMETERS`
and `FAST_TRACKER_PARAMETERS` with [`TrackerOptions`](@ref).
Use `tracker_options = (parameters = :conservative,)` in [`solve`](@ref)
to reduce the initial step size and to increase the step size more slowly.

## Custom homotopies

Julia can use the same compiled scalar tracker for several custom homotopy
types. For a custom implementation of `HomotopyContinuation.AbstractSolverHomotopy`,
construct the tracker with `Tracker(HomotopyContinuation.AnonymousHomotopy(H))`.
Reuse it for each start. The first call for a new type still compiles the
callbacks for that type. Each worker has its own segment and evaluation buffers.

Use this option on native Julia when you frequently introduce new homotopy
types. The extra function call can increase the time per step. If you have
many starts for one type, compare the times with `Tracker(H)`. The built-in
homotopies already share compiled code and support batch tracking where
applicable. Use them directly.

The example in `benchmarks/anonymous_homotopy.jl` gives two functions for
the coefficient in ``x^2-a(t)``. It measures setup, the first path and
subsequent paths separately.

```@docs
HomotopyContinuation.AnonymousHomotopy
```

## Tracking

```@docs
track
iterator
```

In a straight-line homotopy, each solution of the start system gives a path.
The dot in `track.(tracker, starts)` applies the tracker to all four starts.

```@example
using HomotopyContinuation #hide
@var x y
F = System([x^2 + y^2 - 3, 2x^2 + 0.5x*y + 3y^2 - 2])
G = System(im * [x^2 - 1, y^2 - 1])
H = StraightLineHomotopy(G, F)
starts = [[1,1], [-1,1], [1,-1], [-1,-1]]
tracker = Tracker(H)
paths = track.(tracker, starts)
@assert count(is_success, paths) == 4 #hide
count(is_success, paths)
```

## Tracking several paths

For compatible homotopies, [`solve`](@ref) can evaluate several paths in one
SIMD instruction sequence. The tracker selects a width for each group of
eligible starts. A single start uses scalar tracking. Groups of two or three
use two lanes, groups of four through seven use four lanes, and larger groups
use eight lanes. A lane can take a new path when the previous path finishes.
Each result keeps its original start index.

The SIMD width and the number of Julia threads are independent. One thread
can use all eight lanes. The `batch_size` option in regeneration limits the
number of paths in a group. It does not set the number of threads.

The tracker keeps the same correction and branch checks at each width.
Paths that need higher precision can continue in the scalar tracker.
Custom batch hooks written for eight lanes keep their original width.

## Result
```@docs
TrackerResult
is_invalid_startvalue
```

[`solution`](@ref) gives the final point. Check [`is_success`](@ref)
before you use it. Use [`steps`](@ref), [`accepted_steps`](@ref) and
[`rejected_steps`](@ref) to examine the work on this path.

## Low-level API

```@example
using HomotopyContinuation #hide
@var x t
H = Homotopy([x^2 - (4 - 3t)], [x], t)
T = Tracker(H)
init!(T, [1.0], 1, 0)
while is_tracking(status(T))
    step!(T)
end
@assert is_success(status(T)) && solution(T) ≈ [2] #hide
solution(T)
```

`state(T).t` is the current path parameter. On this path it decreases from
`1` to `0`. The field `state(T).segment_fraction` gives the fraction of
the segment completed. It increases from `0` to `1`. The field
`TrackerResult.t` gives this fraction when tracking stops.

```@docs
track!
init!
step!
state
status
TrackerCode
is_tracking
is_terminated
PathStepper
is_finished
```

## Extended precision

The tracker can increase the precision when roundoff prevents convergence.
Set `max_precision = :float64` and `residual = :float64` to use only `Float64` arithmetic.

1. Newton's method evaluates the residual in double-double arithmetic, but still solves with the `Float64` Jacobian.
2. If this refinement does not converge, the tracker can compute the Jacobian, its LU factorization and the Taylor coefficients of the predictor in double-double arithmetic, too.
3. By default, the tracker can also use quad-double arithmetic. Set `max_precision = :double_double` to limit it to the first two stages.

For a result `r`, `r.extended_precision_used` indicates whether tracking
used extended precision. The tracker can return to `Float64` after that.
Check `r.extended_precision` to see if `r.x_ext` contains a copy of the
last point in extended precision.

To continue a path, pass the result directly to `track(T, r, t₁, t₀)`
or use `track!(T, t₀)` on the same tracker. These calls use the saved
extended point when available. Two distinct roots can round to the same
point in `r.x`.

Use [`path_info`](@ref) to inspect the precision of each step. For
`info = path_info(T, x₀)`, `info.contraction[i]` gives the last available ratio
of successive weighted Newton correction norms on trial `i`. A value of
`NaN` means that no ratio was available, for example after one correction.
A small ratio describes Newton convergence at the trial point. It cannot
exclude a sharp turn between points. When the correction already meets
the tolerance, this measurement alone does not increase the next step.

The memory
for extended precision is allocated on first use and reused for later paths.

### Paths that get stuck in extended precision

Close to a numerically singular point the tracker can accept steps that are
so small that the path hardly advances. The options `max_dd_steps` and
`max_qd_steps` limit the number of steps in double-double and quad-double
arithmetic. The total limit is `max_steps`.

## Scaling and custom factorizations

```@docs
HomotopyContinuation.set_scale!
HomotopyContinuation.FactorizationWorkspace
HomotopyContinuation.factorization_workspace
HomotopyContinuation.factorize_jacobian!
```
