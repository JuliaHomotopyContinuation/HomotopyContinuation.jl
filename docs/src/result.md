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

The display for `statistics(R)` shows the number of paths and nonsingular
solutions first. It includes singular solutions, multiplicities and
unresolved endpoints when present. Use the properties of the statistics
object for all counts, including zeros. For example, `statistics(R).unsure`
gives the number of uncertain endpoints.

### Uncertain endpoints

When the solver cannot confirm convergence or distinguish nearby roots,
it records the positions of the uncertain endpoints in `R.unsure`.
For a stored [`Result`](@ref), `results(R)`, `solutions(R)` and
`real_solutions(R)` exclude these endpoints. The same rule applies to
[`nresults`](@ref), [`nsolutions`](@ref), [`nreal`](@ref), the solution counts
in [`statistics`](@ref) and the displayed solution total. The full display
reports uncertainty separately. [`ntracked`](@ref) still counts all paths.

Use `path_results(R)[R.unsure]` to inspect the uncertain records.
Use [`path_results`](@ref) for every path or `results(R; only_finite = false)`
to include uncertain records in a selection. A single [`PathResult`](@ref)
reports the outcome of that path. Its status alone cannot tell you whether
the solver distinguished its endpoint from the others.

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

For a `PathResult`, [`is_success`](@ref) includes both regular and singular
finite endpoints. Use [`is_nonsingular`](@ref) to select regular endpoints.
The v2 properties `r.solution`, `r.path_number`, `r.singular` and `r.return_code`
are available for reading. At a finite singular endpoint `r.return_code` is
`:success` and `r.status` gives the more specific value `:singular`.

The display gives the path number when available. It shows up to three
coordinates. Use `solution(r)`, `start_solution(r)` and `valuation(r)` to
inspect the full vectors. If tracking fails, `solution(r)` gives the last
point on the path.

Use [`is_real`](@ref) to test whether a finite path ends at a real solution within
the given tolerances. Use [`certify`](@ref) for a proof.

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

A `ResultIterator` tracks paths on demand. With a parameterized system you can
use it as the start of a second solve. The first target then supplies the start
parameters for the second solve.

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

Use `collect(it)` to track all paths and store the results. Pass a Boolean
vector `B` as `bitmask = B` to `solve` to select paths by index.
[`bitmask_filter`](@ref) selects paths by a predicate.

```jldoctest
julia> using HomotopyContinuation

julia> @var x;

julia> it = solve([x^2 - 4]; iterator_only = true, seed = 17);

julia> positive = bitmask_filter(is_positive, it);

julia> only(only(collect(solutions(positive)))) ≈ 2
true
```
