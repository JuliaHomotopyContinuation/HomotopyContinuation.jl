# Results

A call to [`solve`](@ref) returns a [`Result`](@ref):
```@docs
Result
seed
path_results
is_complete
statistics
ResultStatistics
```

## Filtering results and solutions
```@docs
results
solutions
Base.real(::Result)
real_solutions
nonsingular
singular
at_infinity
failed
```

```@example
using HomotopyContinuation #hide
@var x y
F = System([(x-2)*y, y+x+3])
R = solve(F; seed = 17, show_progress = false)
@assert nsolutions(R) == nreal(R) == 2 #hide
@assert sort(first.(real_solutions(R))) ≈ [-3, 2] #hide
real_solutions(R)
```

### Result statistics

The numbers in the output of a [`Result`](@ref) are returned by [`statistics`](@ref).

### Uncertain endpoints

Sometimes it can't be decided whether a path has converged or whether two endpoints are equal.
These endpoints are not contained in `results(R)` and `solutions(R)`, and they are not counted by [`nresults`](@ref) and
[`nsolutions`](@ref). They can be accessed with `path_results(R)[R.unsure]`.

## Counting
```@docs
nresults
nsolutions
nreal
nnonsingular
nsingular
nat_infinity
nexcess_solutions
nfailed
ntracked
nfinite
nregular
nunconfirmed
```

## PathResult

Note that [`is_success`](@ref) returns `true` for both singular and non-singular solutions.
If the path tracking failed, [`solution`](@ref) returns the last point on the path.
To check whether a solution is real use [`is_real`](@ref).

```@docs
PathResult
SingularCluster
solution
is_success
is_at_infinity
is_excess_solution
is_failed
is_finite
is_singular
is_nonsingular
accuracy
cond
residual
steps
accepted_steps
rejected_steps
winding_number
path_number
start_solution
multiplicity
last_path_point
valuation
```

## ResultIterators

```@docs
ResultIterator
bitmask_filter
trace
solver
start_solutions
bitmask
```

A [`ResultIterator`](@ref) does not store the results but rather computes them on-the-fly when iterated over.
It may be passed along to [`solve`](@ref) as a set of start solutions. In this case, its target parameters are the new start parameters.
If a path of the first iterator has failed, the corresponding result in the second one is `:invalid_start`.
For several target parameters, `iterator_only = true` gives one iterator for each of them.

```@example
using HomotopyContinuation #hide
@var x y a[1:6]
F = System([
    (a[1]*x^2 + a[2]*y) * (a[3]*x + a[4]*y) + 1,
    (a[1]*x^2 + a[2]*y) * (a[5]*x + a[6]*y) + 1,
]; parameters = a)
P = [1, 2, 3, 4, 5, 7]
it = solve(F; iterator_only = true, target_parameters = P, seed = 17)
Q = [1, 2, 3, 4, 5, 8]
next_it = solve(F, it; iterator_only = true, target_parameters = Q, seed = 17)
points = collect(solutions(next_it))
@assert length(points) == 3 && all(z -> maximum(abs, F(z, Q)) < 1e-8, points) #hide
points #hide
```

You may `collect` a [`ResultIterator`](@ref) to obtain the results. Doing so actually tracks the paths.
To select some of the paths use [`bitmask_filter`](@ref).

```jldoctest
julia> using HomotopyContinuation

julia> @var x;

julia> it = solve([x^2 - 4]; iterator_only = true, seed = 17);

julia> positive = bitmask_filter(is_positive, it);

julia> only(only(collect(solutions(positive)))) ≈ 2
true
```
