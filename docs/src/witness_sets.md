# Positive Dimensional Solution Sets

The basic data structure to work with positive dimensional solution sets ``V(F)`` of a polynomial system ``F`` is a [`WitnessSet`](@ref) ``W``.
The general idea is to intersect ``V(F)`` with an (affine) linear space ``L`` such that
the intersection ``V(F) ∩ L`` consists of only finitely many points (witnesses).

```@docs
WitnessSet
```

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

Membership in witness sets can be tested.

```@docs
membership
```

One can intersect two witness sets or intersect a witness set with a hypersurface.
Use [`intersect_witness_sets`](@ref) to request a vector of individual components.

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
