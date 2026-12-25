# Solving parametrized systems with monodromy

Next to [`solve`](@ref), HomotopyContinuation.jl provides the function
[`monodromy_solve`](@ref) which uses the [monodromy method](https://www.juliahomotopycontinuation.org/guides/monodromy/#monodromy)
to solve a parameterized system of polynomials.
Often [`monodromy_solve`](@ref) allows to still compute all isolated solutions of a system where
the number of paths tracked in [`solve`](@ref) is already infeasible.
Make sure to check out our
[monodromy guide](https://www.juliahomotopycontinuation.org/guides/monodromy/)
for a more in depth introduction into this method.

For a projective result `M`, `real_solutions(M)` returns one real
representative for each numerically real point. It divides each group
of homogeneous coordinates by a coordinate of largest magnitude.
Use `certify(M)` to check the roots on the chart used by monodromy.

```@docs
monodromy_solve
MonodromyOptions
find_start_pair
start_pair
independent_normal
weighted_normal
```

It is also possible to verify (but not certify) that all solutions were found.
Note that this computation can take substantially longer than the original `monodromy_solve` computation.

```@docs
verify_solution_completeness
verify_completeness
```

`monodromy_solve` also supports `duplicate_check = :certified`. In this mode monodromy only
accepts solutions that certify as distinct. This is rigorous for literal duplicates already
covered by certified intervals, but `group_actions` / `equivalence_classes` remain heuristic
and endpoints that fail certification are discarded by policy rather than being proved duplicates.
The public solution set of a certified monodromy result is the canonical certified-distinct set
returned by [`solutions`](@ref) and counted by [`nsolutions`](@ref).
[`results`](@ref) gives the path records in the same order. [`nresults`](@ref)
counts these records. Each record describes only the last
segment that led to a solution. If the solver tracks solutions back to
the original parameters, the records come from that return solve.
Otherwise, an accepted start has zero steps and retains its starting
coordinates. A symmetry or conjugate image without an incoming path has
zero steps and no start solution. After variable elimination, the path
starts in reduced coordinates and the final solution uses the original
coordinates.
Inspect [`parameters`](@ref) and [`seed`](@ref) to repeat the computation.

## Monodromy Result

A call to [`monodromy_solve`](@ref) returns a [`MonodromyResult`](@ref).
Use [`is_success`](@ref) and [`is_heuristic_stop`](@ref) to check why
the computation stopped.

```@docs
MonodromyResult
MonodromyStatistics
is_heuristic_stop
permutations
trace_error
ndiscarded_uncertified
```

```@example
using HomotopyContinuation #hide
@var x a
F = System([x^2 - a]; parameters = [a])
M = monodromy_solve(F, [1.0], [1.0]; target_solutions_count = 2,
                    seed = 17, show_progress = false)
@assert nsolutions(M) == 2 && all(z -> only(z)^2 ≈ 1, solutions(M)) #hide
M #hide
```

A line cuts the unit circle at two points. Start with one point, use
monodromy to find the other and check the pair with the trace test.

```@example
using HomotopyContinuation #hide
@var x y a b c
f = x^2 + y^2 - 1
l = a*x + b*y + c
sys = System([f, l]; parameters = [a, b, c])
mres = monodromy_solve(sys, [-0.6-0.8im, -1.2+0.4im], [1, 2, 3];
                        seed = 17, show_progress = false)
complete = verify_solution_completeness(sys, mres)
@assert nsolutions(mres) == 2 && complete === true #hide
complete #hide
```

### Read the loop history

`M.statistics.solutions` lists the cumulative count after each completed
loop. With symmetry, this is the number of orbits. Loops in the same round
can have the same count. The search can reach its target before it records
another loop. The result lists any additional discoveries separately.
Use `nsolutions(M)` for the returned solutions and `norbits(M)` for the
returned orbits. The number of path segments can vary with thread scheduling.

## Group actions

If there is a group acting on the solution set of the polynomial system this can be provided with the `group_action` keyword for single group actions or with the `group_actions` keyword for compositions
of group actions. These will be internally transformed into `GroupActions`.

```@docs
GroupActions
```

To help with the more common group actions we provide some helper functions:

```@docs
SymmetricGroup
SymmetryGroup
block_symmetric_group
block_permutation_classes
orbits
norbits
orbit_representatives
nclasses
```
