# The solve function

The [`solve`](@ref) function is the most convenient way to solve general polynomial systems.
For the mathematical background take a look at our [introduction](https://www.juliahomotopycontinuation.org/guides/introduction/) guide.

```@docs
solve
solver_startsolutions
Solver
FiniteException
DeflationOptions
DetourOptions
```

To use the solver and start solutions separately, keep the starts with their solver.

```@example
using HomotopyContinuation #hide
@var x y
F = System([x^2+y^2+1, 2x+3y-1])
S, starts = solver_startsolutions(F; seed = 17)
R = solve(S, starts; show_progress = false)
@assert nsolutions(R) == 2 #hide
R #hide
```

With known starts you can use `solver_startsolutions(G, F, starts)` for a
start and target system, or `solver_startsolutions(H, starts)` for an
explicit homotopy. For a parameter homotopy, use
`solver_startsolutions(F, starts; start_parameters = p, target_parameters = q)`.

Use [`paths_to_track`](@ref) to find the number of paths before you start the calculation.

```@docs
paths_to_track
```
