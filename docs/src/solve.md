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
@assert seed(R) == seed(S) == 17 #hide
R #hide
```

The result shows `construction_seed` for the seed you gave the solver.
To repeat the calculation, use that seed when you construct the solver.
A direct call to `solve(F; seed = 17)` shows `random_seed` instead.
If the solver has no recorded seed, `seed(S)` returns `nothing`.

`R.start_system` gives the method that generated the starts. With `:auto`,
it shows the selected method. For starts that you supply independently,
the method is unknown and the value is `:none`. An iterator retains these
settings when you apply [`bitmask_filter`](@ref).

With known starts you can use `solver_startsolutions(G, F, starts)` for a
start and target system, or `solver_startsolutions(H, starts)` for an
explicit homotopy. For a parameter homotopy, use
`solver_startsolutions(F, starts; start_parameters = p, target_parameters = q)`.

Use [`paths_to_track`](@ref) to find the number of paths before you start the calculation.

```@docs
paths_to_track
result_iterator
solve_many
```

## Typed Core Options

```@docs
SolveOptions
StartSystemOptions
ScalingMode
TearingMode
PathKind
SolveTargets
SolveProfile
VerifyMode
CertifyMode
EndgameMode
DetourMode
NormalizePath
```
