# Certified tracking

[`certify`](@ref) checks endpoints. Use [`certify_path`](@ref) to check a path.

## Track progress

[`certify_path`](@ref), [`certify_paths`](@ref), [`checkpointed_certify_paths`](@ref),
[`certify_monodromy_loop`](@ref) and [`certify_monodromy_group`](@ref) use the
same [progress controls](@ref progress-controls) as [`solve`](@ref).
With `progress = :auto`, the panel appears on the first update after
0.4 seconds if `stderr` is a live terminal.

For one path, the bar shows progress along the current segment. For a batch,
it counts paths processed. The count restarts for each loop or checkpointed leg.
At 100%, check the final status and the number of certified paths.
The monodromy panel lists inferred destinations separately. They do not
count as certified paths.

## Paths and enclosures

The table for `certify_paths` gives the index of each path in the result
vector. Select a record to see the highest arithmetic precision used for
tracking and the precision of each enclosure. These can differ.

For a box `b` with an Arb enclosure, `b.center` and `b.radius` give a
`Float64` approximation and an outer radius. The inner bound
`b.uniqueness_radius` can decrease to zero after conversion. Use
`b.center_arb` and `b.uniqueness_arb` to inspect the original enclosures.

```@docs
certify_path
certify_paths
CertifiedTrackOptions
PreconditionerMode
CertifiedPaths
CertifiedPathResult
CertifiedBox
CertifiedTubeSegment
StrandSeparation
separate_strands
```

## Monodromy groups

For a group `G`, display `G.loops` to check the permutation for each loop.
The degree is the number of base roots. For each certified path, the tracker
tries to match its endpoint to a unique base root. An asterisk marks a loop
with one inferred destination. Both counts exclude that destination.

Display `G.loops[i]` to inspect the permutation, any inferred destination
and the step counts. Each accepted step advances one path. The tracker can
retry a rejected step with a smaller step size or higher precision.

```@docs
certify_monodromy_loop
CertifiedMonodromyLoop
certify_monodromy_group
CertifiedMonodromyGroup
group_order
is_primitive
is_transitive
minimal_block_systems
```

## Trace tests

```@docs
certify_parallel_trace
CertifiedTraceResult
```
