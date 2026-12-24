# Start Systems

## Total Degree

```@docs
total_degree
total_degree_start_solutions
bezout_number
multihomogeneous_bezout_number
HomotopyContinuation.find_optimal_partition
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

```@docs
OverdeterminedTracker
square_up
HomotopyContinuation.SquaredSystem
excess_solution_check!
excess_solution_check
```
