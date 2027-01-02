# Geometry

This page describes further functions for [Positive Dimensional Solution Sets](@ref). For an introduction to numerical irreducible decomposition see the article

Breiding, P. "Numerical Irreducible Decomposition in Julia." arXiv:2608.01966

Local algebras, local branches and critical points can also be drawn, see [Visualization](@ref).

## Regeneration and decomposition

The function [`nid`](@ref) first computes witness supersets and then decomposes them. The following functions can be used to do this in two steps.

```@docs
regenerate
witness_superset
witness_supersets
reduced_support
MonodromyDecomposition
monodromy_decompose!
```

## Components and intersections

The monodromy group of a component can be certified. The intersection of two witness sets can also be computed by intersecting their product with the diagonal.

```@docs
component_groups
certify_component_group
certify_component_groups
diagonal_intersection
```

## Projective varieties

The following functions are for varieties in a product of projective spaces.

```@docs
projective_nid
ProjectiveDecomposition
projective_witness_sets
MultidegreeWitness
multiprojective_witness_collection
MultiprojectiveWitnessCollection
multiprojective_membership
MultiprojectiveMembership
multiprojective_trace_test
```

## Singular points and local geometry

To obtain information about a single point of a variety the following functions are provided.

```@docs
tangent_space
singular_locus
local_algebra
LocalAlgebra
local_branches
LocalBranches
deflate_witness
DeflatedWitness
deflate_lvz
LVZDeflation
```

## Distance and real points

Real points on a variety can be computed by minimizing the Euclidean distance to a point.

```@docs
ed_critical_points
EDCriticalPoints
real_points_per_component
RealPointsPerComponent
```

## Check a decomposition

To check whether the computation of a numerical irreducible decomposition was successful use [`diagnose`](@ref). Further tests are provided by [`verify_decomposition`](@ref). Note that these tests are numerical and do not prove that the decomposition is complete.

```@docs
diagnose
RecoveryReport
audit
AuditReport
AuditFinding
evidence_cards
EvidenceCard
path_accounting
PathAccounting
PathReplayHandle
verify_decomposition
VerificationReport
CrossCheckResult
compare_decompositions
DecompositionComparison
```

## Repair a decomposition

If some of the paths have failed, it is possible to only repeat this part of the computation.

```@docs
retrack
resolve_singular
refine_partition
retry_stage
DecompositionUpdate
repair_decomposition
RepairReport
RepairAction
RepairStep
```
