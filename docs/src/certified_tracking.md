# Certified tracking

We provide support for certifying paths. While [`certify`](@ref) proves that there is a solution close to the endpoint of a path, [`certify_path`](@ref) also proves
that this solution is connected to the start solution by the path.
The implementation is based on ideas from the following articles.

* Guillemot, A. and Lairez, P. "Validated numerics for algebraic path tracking." arXiv:2401.17973
* Duff, T. and Lee, K. "Certified homotopy tracking using the Krawczyk method." arXiv:2402.07053

## Certify paths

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

The permutations of the solutions along loops in parameter space can be certified, too. They generate a subgroup of the monodromy group. Use
[`group_order`](@ref), [`is_transitive`](@ref) and [`is_primitive`](@ref) to obtain information about this group.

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

It is also possible to certify the paths in a trace test.

```@docs
certify_parallel_trace
CertifiedTraceResult
```
