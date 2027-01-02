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

For a more conservative path tracking use `tracker_options = (parameters = :conservative,)`.

## Custom homotopies

It is possible to define your own homotopies, see [`AbstractHomotopy`](@ref). The [`Tracker`](@ref) wraps them in an `OpaqueHomotopy`, such that only the
functions for evaluating the homotopy need to be compiled.
```@docs
HomotopyContinuation.OpaqueHomotopy
```

## Tracking

```@docs
track
iterator
```

Example: tracking the four solutions of a start system.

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

[`solve`](@ref) tracks up to eight paths at the same time by using the vector instructions of the CPU. This is independent of the number of threads.

## Result
```@docs
TrackerResult
is_invalid_startvalue
```

See also [`solution`](@ref), [`is_success`](@ref), [`steps`](@ref), [`accepted_steps`](@ref) and [`rejected_steps`](@ref).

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

The current value of ``t`` is `state(T).t`. The fraction of the path that has been tracked is `state(T).segment_fraction`.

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

If the accuracy of `Float64` is not sufficient, the tracker uses extended precision in the following steps.

1. The residual in Newton's method is evaluated in double-double arithmetic, but the linear systems are still solved in `Float64`.
2. All computations are done in double-double arithmetic.
3. All computations are done in quad-double arithmetic.

With `max_precision = :double_double` the third step is not used. To only use `Float64` set `max_precision = :float64` and `residual = :float64`.
The tracker returns to `Float64` when this is possible again.

For a result `r`, `r.extended_precision_used` indicates whether extended precision was necessary to track the path. If `r.extended_precision` is true, then `r.x_ext` is the
solution in extended precision. To track this solution further use `track(T, r, t₁, t₀)`.

The precision of every step is shown by [`path_info`](@ref).

### Paths that get stuck in extended precision

Close to singular points the steps in extended precision can become very small. The number of steps in double-double and quad-double arithmetic is
limited by the options `max_dd_steps` and `max_qd_steps`. The total number of steps is limited by `max_steps`.

## Scaling and custom factorizations

```@docs
HomotopyContinuation.set_scale!
HomotopyContinuation.FactorizationWorkspace
HomotopyContinuation.factorization_workspace
HomotopyContinuation.factorize_jacobian!
```
