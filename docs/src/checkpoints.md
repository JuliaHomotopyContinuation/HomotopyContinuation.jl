# Checkpoints

Intermediate results of a computation can be stored on disk, so that the computation can be continued after an interruption. For this, pass a directory as `checkpoints = "path"` to, e.g.,
[`solve`](@ref), [`monodromy_solve`](@ref) or [`nid`](@ref). To continue, repeat the same call with the same options and the same seed.

## [Progress controls](@id progress-controls)

The progress bar is controlled by the keyword `show_progress`. The keyword `progress` is the same.

| Value | Output |
|:------|:-------|
| `:auto` | Display the progress bar on an interactive terminal. |
| `true` | Always display the progress. |
| `false` | Do not display the progress. |
| An `IO` stream | Write the progress to this stream. |
| A [`TerminalProgress`](@ref) | Choose the stream, the colors and the update interval. |
| A function | The function is called with a named tuple for every event. |

The default for [`solve`](@ref), [`certify`](@ref), [`monodromy_solve`](@ref) and [`nid`](@ref) is `:auto`. The estimated remaining time only refers to the current step of the computation.

```@docs
TerminalProgress
```

## Storage

```@docs
CheckpointStore
DirectoryCheckpoints
MemoryCheckpoints
Checkpoint
checkpoint!
checkpoint_value
CheckpointRejected
```

## Certified paths

```@docs
checkpointed_certify_paths
```
