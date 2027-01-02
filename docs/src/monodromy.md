# Solving parametrized systems with monodromy

Next to [`solve`](@ref), HomotopyContinuation.jl provides the function
[`monodromy_solve`](@ref) which uses the [monodromy method](https://www.juliahomotopycontinuation.org/guides/monodromy/#monodromy)
to solve a parameterized system of polynomials.
Often [`monodromy_solve`](@ref) allows to still compute all isolated solutions of a system where
the number of paths tracked in [`solve`](@ref) is already infeasible.
Make sure to check out our
[monodromy guide](https://www.juliahomotopycontinuation.org/guides/monodromy/)
for a more in depth introduction into this method.

If the input is a *homogeneous* polynomial system, solutions on a random affine chart of
projective space are computed.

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
The number of discarded endpoints is returned by [`ndiscarded_uncertified`](@ref).

## Monodromy Result

A call to [`monodromy_solve`](@ref) returns a [`MonodromyResult`](@ref):

```@docs
MonodromyResult
MonodromyStatistics
is_heuristic_stop
permutations
trace_error
ndiscarded_uncertified
```

To obtain information about a [`MonodromyResult`](@ref) also the functions [`solutions`](@ref), [`nsolutions`](@ref), [`parameters`](@ref), [`results`](@ref), [`nresults`](@ref),
[`is_success`](@ref) and [`seed`](@ref) are provided.

Example: monodromy for the two solutions of ``x^2-a=0``.

```@example
using HomotopyContinuation #hide
@var x a
F = System([x^2 - a]; parameters = [a])
M = monodromy_solve(F, [1.0], [1.0]; target_solutions_count = 2,
                    seed = 17, show_progress = false)
@assert nsolutions(M) == 2 && all(z -> only(z)^2 ≈ 1, solutions(M)) #hide
M #hide
```

Example: monodromy for a varying line that intersects the unit circle.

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

### Statistics

The number of solutions after each loop is stored in `M.statistics.solutions`. If there is a group action, this is the
number of orbits.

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
