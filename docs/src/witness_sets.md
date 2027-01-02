# Positive Dimensional Solution Sets

The basic data structure to work with positive dimensional solution sets ``V(F)`` of a polynomial system ``F`` is a [`WitnessSet`](@ref) ``W``.
The general idea is to intersect ``V(F)`` with an (affine) linear space ``L`` such that
the intersection ``V(F) ∩ L`` consists of only finitely many points (witnesses).

```@docs
WitnessSet
```

If ``L`` is generic, the number of witnesses is the degree of the variety.

If ``F`` is *homogeneous*, then ``V(F)`` is a variety in projective space, and the witnesses are points on a random
affine chart. In this case, `dim(W)` and `codim(W)` are the dimension and the codimension in projective space. With `projective = false` the affine cone is considered instead.
For example, a conic in the projective plane has dimension one, and its affine cone has dimension two.

To compute a [`WitnessSet`](@ref) call [`witness_set`](@ref).

```@docs
witness_set
```

Example: a witness set for a circle.

```@example
using HomotopyContinuation #hide
@var x y
F = System([x^2 + y^2 - 5], [x, y])
W = witness_set(F; seed = 17, show_progress = false)
@assert degree(W) == 2 && dim(W) == 1 #hide
@assert trace_test(W) < 1e-6 #hide
W #hide
```

The real points of a witness set in ``\mathbb{R}^2`` or ``\mathbb{R}^3`` can be drawn with [`visualize`](@ref), see [Visualization](@ref).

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

The following example decomposes the witness set for a union of two circles.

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

Membership in witness sets can be tested. The following example checks which of three points lie on a parabola.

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

If the membership of a point can't be decided, the answer is `missing`.
It is also possible to test membership in a [`NumericalIrreducibleDecomposition`](@ref). In this case, the components
that contain the point are returned.

```@docs
membership
```

One can intersect two witness sets or intersect a witness set with a hypersurface.

If an intersection has components of different dimensions, the next intersection with a hypersurface only returns points that are
isolated in the full system. In the following example, the first intersection is the union of the plane ``x=0`` and the line ``y=z=1``. The
hypersurface `h` intersects the line in two points, but one of them lies on the plane. To get both points use `residual = false`.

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

The following example computes the decomposition for a system whose solutions are a circle and a point.

```@example
using HomotopyContinuation #hide
@var x y
c = x^2 + y^2 - 9
F = System([c*(x+y-3), c*(x-y-1)], [x,y])
D = nid(F; seed = 17, show_progress = false)
@assert degrees(D) == Dict(1 => [2], 0 => [1]) #hide
D #hide
```

The degrees of the components are returned by [`degrees`](@ref).
## Computing Information about Witness Sets

To obtain information about a [`WitnessSet`](@ref) the following functions are provided.
```@docs
system
linear_subspace
```

Further functions are [`solutions`](@ref), [`results`](@ref), [`dim`](@ref), [`codim`](@ref) and [`degree`](@ref).

To test for completeness of a [`WitnessSet`](@ref) you can perform a [`trace_test`](@ref)
```@docs
trace_test
```

## Moving the linear space and sampling points

A witness set can be moved to another linear space. This can also be used to sample points.

```@docs
move_slice
sample
sample_points
```
