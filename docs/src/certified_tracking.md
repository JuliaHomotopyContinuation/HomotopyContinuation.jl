# Certified tracking

[`certify`](@ref) checks endpoints. Use [`certify_path`](@ref) to check a path.

## Track progress

[`certify_path`](@ref), [`certify_paths`](@ref), [`checkpointed_certify_paths`](@ref),
[`certify_monodromy_loop`](@ref) and [`certify_monodromy_group`](@ref) use the
same progress display as [`solve`](@ref). Choose one keyword.

- `progress = :auto` is the default. The panel appears on the first update
  after 0.4 seconds if `stderr` is a live terminal.
- `progress = true` or `show_progress = true` requests output even for short
  runs. Redirected streams receive plain text.
- `progress = false` or `show_progress = false` disables the display.
- Use `progress` with an `IO` stream, a [`TerminalProgress`](@ref) object or
  a function that receives each progress event.

For one path, the bar shows progress along the current segment. For a batch,
it counts paths processed. The count restarts for each loop or checkpointed leg.
At 100%, check the final status and the number of certified paths.
The monodromy panel lists inferred destinations separately. They do not
count as certified paths.

## Paths and enclosures

```@docs
certify_path
certify_paths
CertifiedPaths
CertifiedPathResult
CertifiedBox
CertifiedTubeSegment
StrandSeparation
separate_strands
```

## Monodromy groups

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
