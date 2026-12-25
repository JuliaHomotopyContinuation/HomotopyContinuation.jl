# Linear Subspaces

We provide built-in data structures to work with (affine) linear subspaces ``L``
where ``L`` can be represented in either *extrinsic coordinates* ``x`` with
``L = \{ x | Ax = b \}`` or in *intrinsic coordinates* ``u`` with ``L = \{ Bu+p | u \}``.

```@example
using HomotopyContinuation #hide
L = LinearSubspace([1.0 1.0], [1.0])
@assert dim(L) == codim(L) == 1 #hide
L
```

## Coordinates

To specify which coordinates are given / expected the following can be used:
```@docs
Coordinates
Intrinsic
Extrinsic
```

## Constructors

```@docs
LinearSubspace
ExtrinsicDescription
IntrinsicDescription
```

The same point can be given in intrinsic or extrinsic coordinates.

```@example
using HomotopyContinuation #hide
A = LinearSubspace([1 0 3; 2 1 3], [5, -2])
u = [1.25]
x = coord_change(A, Intrinsic, Extrinsic, u)
@assert (dim(A), codim(A), ambient_dim(A)) == (1, 2, 3) #hide
@assert x ≈ A(u, Intrinsic) && maximum(abs, A(x, Extrinsic)) < 1e-12 #hide
@assert coord_change(A, Extrinsic, Intrinsic, x) ≈ u #hide
coord_change(A, Extrinsic, Intrinsic, x)
```

### Functions

```@docs
ambient_dim
codim
coord_change
dim
intrinsic
is_linear
extrinsic
geodesic
geodesic_distance
rand_subspace
rand_subspace!
intrinsic_subspace
translate
Base.intersect(L₁::LinearSubspace, L₂::LinearSubspace)
HomotopyContinuation.LinearAlgebra.cross(::LinearSubspace, ::LinearSubspace)
```
