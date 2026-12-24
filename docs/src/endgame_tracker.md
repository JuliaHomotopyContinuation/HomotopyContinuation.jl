# EndgameTracker

[`EndgameTracker`](@ref) is a data structure to track for a given [`AbstractHomotopy`](@ref) ``H(x,t)`` a solution
``x`` from ``t₁ > 0`` to ``0``, i.e.,  ``H(x,t₁) = 0`` and ``x'`` with ``H(x',0) = 0`` is
returned.
This is done by following an implicitly defined path ``x(t)`` using [`Tracker`](@ref).
In contrast to [`Tracker`](@ref) this also has an *endgame* to handle diverging paths and singular solutions.

```@docs
AbstractPathTracker
```

## Constructor and Options
```@docs
EndgameTracker
EndgameOptions
```

## Tracking

Use [`track`](@ref) to obtain a [`PathResult`](@ref).

```@example
using HomotopyContinuation #hide
@var x t
H = Homotopy([x^2 - (4 - 3t)], [x], t)
r = track(EndgameTracker(H), [1.0])
@assert is_success(r) && solution(r) ≈ [2] #hide
r #hide
```

## Endgame calculations

```@docs
Endgame
EndgameResult
endgame
track_endgame
```
