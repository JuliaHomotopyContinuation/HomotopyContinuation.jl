# The solve function

The [`solve`](@ref) function is the most convenient way to solve general polynomial systems.
For the mathematical background take a look at our [introduction](https://www.juliahomotopycontinuation.org/guides/introduction/) guide.

```@docs
solve
solve_many
result_iterator
solver_startsolutions
Solver
SolveOptions
AbstractAlgorithm
AbstractStartSystem
AbstractStartSystemAlgorithm
ProfileMode
TargetMode
CertifyMode
VerifyMode
ScalingMode
TearingMode
ProjectiveMode
ProgressMode
FiniteException
DeflationOptions
DetourOptions
```

It is also possible to first construct the solver together with the start solutions, and then to solve the system.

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

Note that the result shows the random seed of the solver as `construction_seed`.

If start solutions are known, use `solver_startsolutions(G, F, starts)`, `solver_startsolutions(H, starts)` or
`solver_startsolutions(F, starts; start_parameters, target_parameters)`.

### Projective solutions

If all equations are homogeneous, the solutions are points in projective space. They are represented by points on a random real affine chart, so that real solutions are represented by real points.
To compare two projective points, compare the ratios of their coordinates. A system in one variable is always considered as affine.
To compute the solutions in affine space use `projective = false`.

```@example
using HomotopyContinuation #hide
@var x y
R = solve([x^2 - 4y^2]; seed = 17, show_progress = false)
@assert sort([real(q[1] / q[2]) for q in solutions(R)]) ≈ [-2, 2] #hide
[q[1] / q[2] for q in solutions(R)]
```

### Number of paths

The number of paths that need to be tracked is returned by [`paths_to_track`](@ref).

```@docs
paths_to_track
```
