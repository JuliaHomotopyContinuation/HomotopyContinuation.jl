# Geometry

Start with [Positive Dimensional Solution Sets](@ref) to compute witness sets.

## Regeneration and decomposition

```@docs
regenerate
witness_superset
witness_supersets
reduced_support
MonodromyDecomposition
monodromy_decompose!
```

## Components and intersections

```@docs
component_groups
certify_component_group
certify_component_groups
diagonal_intersection
```

## Projective varieties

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

```@docs
ed_critical_points
EDCriticalPoints
real_points_per_component
RealPointsPerComponent
```

## Check a decomposition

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
