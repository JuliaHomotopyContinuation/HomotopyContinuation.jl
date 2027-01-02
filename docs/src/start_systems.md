# Start Systems

## Total Degree

```@docs
TotalDegree
MultiHomogeneous
AutoStartSystem
total_degree
total_degree_start_solutions
bezout_number
multihomogeneous_bezout_number
HomotopyContinuation.find_optimal_partition
```

The number of paths for a total degree start system is returned by [`bezout_number`](@ref).

```@example
using HomotopyContinuation #hide
starts = total_degree_start_solutions([2, 2])
@assert length(starts) == 4 #hide
collect(starts)
```

## Mixed Volume (Polyhedral Homotopy)

```@docs
Polyhedral
polyhedral
PolyhedralTracker
PolyhedralStartSolutionsIterator
mixed_volume
```

With `only_non_zero = true` only solutions without zero coordinates are computed.

```@example
using HomotopyContinuation #hide
@var x y
F = System([2y + 3y^2 - x*y^3, x + 4x^2 - 2x^3*y])
tracker, starts = polyhedral(F; only_non_zero = false, seed = 17)
n = count(is_success, track.(tracker, starts))
tracker, starts = polyhedral(F; only_non_zero = true, seed = 17)
m = count(is_success, track.(tracker, starts))
@assert (n, m) == (6, 3) #hide
(n, m)
```

## Overdetermined

For overdetermined systems a square system is solved. The [`OverdeterminedTracker`](@ref) checks whether the computed
solutions are also solutions of the original system. If not, they are called excess solutions.

```@example
using HomotopyContinuation #hide
@var x t p
F = System([x^2 - p, x - 1], [x], [p])
S = RandomizedSystem(fix_parameters(F, [1.0]), zeros(1, 1))
H = Homotopy([x^2 - 1 - 3t], [x], t)
T = OverdeterminedTracker(Tracker(H), S)
positive = track(T, [2.0])
negative = track(T, [-2.0])
@assert is_success(positive) && is_excess_solution(negative) #hide
solution(positive), is_excess_solution(negative)
```

Here, ``x=-1`` is an excess solution, because it does not satisfy ``x-1=0``.

```@docs
OverdeterminedTracker
square_up
HomotopyContinuation.SquaredSystem
excess_solution_check!
excess_solution_check
```
