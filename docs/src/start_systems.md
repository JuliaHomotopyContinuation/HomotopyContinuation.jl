# Start Systems

## Start System Algorithms

```@docs
AbstractStartSystemAlgorithm
AutoStartSystem
TotalDegree
MultiHomogeneous
Polyhedral
AutoPolyhedral
```

## Total Degree

```@docs
total_degree
total_degree_start_solutions
bezout_number
multihomogeneous_bezout_number
HomotopyContinuationCore.find_optimal_partition
```

Use [`bezout_number`](@ref) for the total-degree bound. Use
[`paths_to_track`](@ref) with the same options as [`solve`](@ref) to
count the paths for a particular start system.

```@example
using HomotopyContinuation #hide
starts = total_degree_start_solutions([2, 2])
@assert length(starts) == 4 #hide
collect(starts)
```

## Mixed Volume (Polyhedral Homotopy)

```@docs
polyhedral
PolyhedralTracker
PolyhedralStartSolutionsIterator
mixed_volume
```

Set `only_non_zero = true` to exclude solutions with zero coordinates.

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

A solution of a square subsystem can fail one of the original equations.
Use [`OverdeterminedTracker`](@ref) to check each endpoint. If the original
system has parameters, set their target values with [`fix_parameters`](@ref)
before you construct the randomized system.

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

The square subsystem uses the first equation. Both paths reach roots of
that equation. Only the positive root satisfies `x - 1 = 0`.

```@docs
OverdeterminedTracker
square_up
HomotopyContinuationCore.SquaredSystem
excess_solution_check!
excess_solution_check
```
