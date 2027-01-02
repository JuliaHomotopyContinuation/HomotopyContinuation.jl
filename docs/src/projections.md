# Projections

The image of a variety under a polynomial map is described by a [`PseudoWitnessSet`](@ref). The general idea is to intersect the closure of the image with a linear space,
and to represent the intersection points by their preimages. For this, no equations for the image are needed.

Images in the plane and in space can be drawn with [`visualize`](@ref), see [Visualization](@ref).

## Maps and images

```@docs
AbstractProjectionMap
LinearProjection
PolynomialMap
RationalMap
project_witness
ProjectedWitness
projection_fiber
image_dimension
ImageDimension
```

## Pseudo-witness sets

```@docs
pseudo_witness_set
PseudoWitnessSet
PseudoWitnessCollection
project_decomposition
ProjectedDecomposition
projection_map
source_dim
target_dim
image_dim
image_points
image_slice
fiber_dim
fiber_degree
fiber_slice
lifts
```

## Intersections and membership

Membership in the closure of the image can be tested with [`membership`](@ref). For membership in the image itself use the option `mode = :image`. For example, the image of the
hyperbola ``xy=1`` under the projection to ``x`` consists of all nonzero numbers, and the closure also contains zero.

```@docs
slice_pseudo_witness
intersect_pseudo_witness_sets
pseudo_membership
PseudoMembershipResult
projection_boundary
```

## Trace tests

```@docs
fiber_trace_test
projected_trace_test
TraceTestResult
cross_check
verify_pseudo_witness
PseudoVerificationReport
```

## Implicit equations

```@docs
implicitize
Implicitization
extract_image_equations
ImplicitEquationsResult
numerical_hilbert_function
NumericalInterpolationTable
```

## Newton polytopes

If the image is a hypersurface, it is possible to compute the Newton polytope of its equation without computing the equation.

Note that [`tropical_membership`](@ref) can be inconclusive for directions which are close to a ray of the tropical hypersurface. Directions should be given
by integers or rational numbers, if possible.

```@docs
newton_polytope
NewtonPolytopeResult
newton_polytope_oracle
NewtonPolytopeOracle
query_newton_polytope
PolytopeOracleResult
polytope_lattice_points
tropical_membership
TropicalMembershipResult
```
