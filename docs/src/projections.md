# Projections

Use pseudo-witness sets to study the image of a variety under a map.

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
