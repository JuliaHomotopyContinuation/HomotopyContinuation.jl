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

Use `membership(points, PW; mode = :closure)` for the closure of the
image. Use `mode = :image` to require a lift. For example, the projection
of `x*y = 1` onto `x` contains every nonzero value. Zero belongs only to
the closure. The batch shares the equations for the moving slice and
checks each target separately. The answers follow the input order.
Count only answers equal to `true`. An inconclusive answer is `missing`.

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

Near a tropical ray, a root can move very slowly. For example, for
`x^2 + y^2 - 1`, the direction `[1, 1]` gives equal maximum weights to
both quadratic terms. In direction `[1, 1.01]`, only `y^2` has maximum
weight. Slow movement alone does not establish a tie. If the oracle
cannot resolve the direction, `tropical_membership` returns the status
`:inconclusive` and `in_trop = missing`. For an exact direction, use
integers or rationals, for example `[2, 3]` or `[2//3, 1//1]`.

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
