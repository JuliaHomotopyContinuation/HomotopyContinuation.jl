# Positive Dimensional Solution Sets

The basic data structure to work with positive dimensional solution sets ``V(F)`` of a polynomial system ``F`` is a [`WitnessSet`](@ref) ``W``.
The general idea is to intersect ``V(F)`` with an (affine) linear space ``L`` such that
the intersection ``V(F) ∩ L`` consists of only finitely many points (witnesses).

```@docs
WitnessSet
```

Use a generic slice to determine the degree. A special affine slice can
have fewer finite points. In this case, `witness_set(W, L)` can return a set
with partial coverage. Use `move_slice(W, L)` to require a complete move.

Both the short and detailed displays identify an affine or a projective
witness set. The heading gives the dimension of the variety and its degree.
The detailed display also gives the ambient dimension. For example, three
homogeneous coordinates describe a projective plane of dimension two.
The representative points lie on an affine chart. Use `solutions(W)` for
the complete coordinates.
For a projective witness, `system(W)` gives the original homogeneous
equations without the chart equation. Use `copy(system(W))` if you
want to change these equations.

To compute a [`WitnessSet`](@ref) call [`witness_set`](@ref).

```@docs
witness_set
```

```@example
using HomotopyContinuation #hide
@var x y
F = System([x^2 + y^2 - 5], [x, y])
W = witness_set(F; seed = 17, show_progress = false)
@assert degree(W) == 2 && dim(W) == 1 #hide
@assert trace_test(W) < 1e-6 #hide
W #hide
```

A [`WitnessSet`](@ref) carries information about irreducibility.
```@docs
is_irreducible
```

To compute witness sets for all possible dimensions use [`regeneration`](@ref) or [`witness_sets`](@ref).

```@docs
regeneration
```

Witness sets can be decomposed into [irreducible components](https://en.wikipedia.org/wiki/Irreducible_component) by using the [`decompose`](@ref) function.

```@docs
decompose
```

For example, the union of two circles has two components of degree two.

```@example
using HomotopyContinuation #hide
@var x y
f = (x^2 + y^2 - 1) * ((x-1)^2 + (y-1)^2 - 1)
W = regeneration([f]; seed = 17, show_progress = false)
dec = decompose(W; seed = 17, show_progress = false)
N = NumericalIrreducibleDecomposition(dec)
@assert degrees(N) == Dict(1 => [2, 2]) #hide
N #hide
```

Use `membership(points, W)` to check several points in one call. The
solver returns the answers in input order. It can reuse the slice direction
and the certificate checks on the original witnesses.

```@example membership
using HomotopyContinuation
@var x y
F = System([y - x^2], [x, y])
L = LinearSubspace([0 1], [1])
W = witness_set(F, L, [[-1, 1], [1, 1]])
answers = membership([[2, 4], [2, 5], [0, 0]], W)
@assert answers == [true, false, true] #hide
answers #hide
```

All three queries use the same two witnesses. An incomplete sample can
give `missing`. Check for this value before you count the members.

For a decomposition `D`, `membership(points, D)` returns one list of
components per point. A point on two components occurs in both tests.
The solver keeps the slice and the certificate checks separate for each
component. It gives a warning if a test is inconclusive. Use
`membership(D, point)` to check the status of an individual point.

```@docs
membership
```

One can intersect two witness sets or intersect a witness set with a hypersurface.
Use [`intersect_witness_sets`](@ref) to request a vector of individual components.

When an intersection gives sets of different dimensions, the lower dimensional
sets carry the label `residual`. The next cut with a hypersurface keeps the
equations of the full intersection. This prevents a point on a larger component
from also appearing as an isolated point. To cut only the selected set, use
`residual = false` or [`intersect_witness_sets`](@ref).

For example, the first two equations below give the plane ``x = 0`` and the
line ``y = z = 1``. The third equation cuts the line at ``x = 0`` and ``x = 2``.
Only the second point is isolated in the full system.

```@example
using HomotopyContinuation #hide
@var x y z
F = System([x * (y - 1)], [x, y, z])
plane, line = intersect(witness_set(F), x * (z - 1))
h = x * (x - 2)
isolated = intersect(line, h)
both = intersect(line, h; residual = false)
component = only(components(decompose(line; seed = 17)))
@assert component.residual && degree(intersect(component, h)) == 1 #hide
@assert line.residual && degree(isolated) == 1 && degree(both) == 2 #hide
degree(isolated), degree(both)
```

```@docs
Base.intersect(::WitnessSet, ::WitnessSet)
Base.intersect(::WitnessSet, ::ModelKit.Symbolic)
intersect_witness_sets
intersect_hypersurface
```

## Numerical Irreducible Decomposition

A numerical irreducible decomposition for ``F`` is a collection of witness sets ``W₁, ..., Wᵣ`` such that the ``Wᵢ`` are all witness sets for different [irreducible components](https://en.wikipedia.org/wiki/Irreducible_component) and ``V(F)`` is their union.

```@docs
numerical_irreducible_decomposition
nid
```

The output of [`nid`](@ref) is a [`NumericalIrreducibleDecomposition`](@ref).

```@docs
NumericalIrreducibleDecomposition
```

```@docs
ncomponents
n_components
witness_sets
components
```

[`degrees`](@ref) groups the component degrees by dimension.

```@example
using HomotopyContinuation #hide
@var x y
c = x^2 + y^2 - 9
F = System([c*(x+y-3), c*(x-y-1)], [x,y])
D = nid(F; seed = 17, show_progress = false)
@assert degrees(D) == Dict(1 => [2], 0 => [1]) #hide
D #hide
```

## Computing Information about Witness Sets

To obtain information about a [`WitnessSet`](@ref) the following functions are provided.
```@docs
system
linear_subspace
```

[`solutions`](@ref) returns the witness points. [`results`](@ref) returns the path
records if the computation retained them, or `nothing` if no such records exist.
Use [`dim`](@ref), [`codim`](@ref) and [`degree`](@ref) for dimension,
codimension and degree.

To test for completeness of a [`WitnessSet`](@ref) you can perform a [`trace_test`](@ref)
```@docs
trace_test
```

## Move a slice and sample points

```@docs
move_slice
sample
sample_points
```
