# Checkpoints

Use the same input, options and seed when you resume a computation.

## [Progress controls](@id progress-controls)

Use the `progress` keyword for solves, certification, tracking, monodromy and
witness set calculations. The v2 keyword `show_progress` also works. Use one
keyword per call.

| Value | Output |
|:------|:-------|
| `:auto` | Show a panel on a live terminal. Short calls can finish before the first update. |
| `true` | Request output even for short calls. Redirected streams receive plain text. |
| `false` | Suppress the panel, including progress from nested calculations. |
| An `IO` stream | Send progress to this stream. |
| A [`TerminalProgress`](@ref) object | Set the stream, color, live display and update interval. |
| A function | Receive one named tuple per event. Use `event.kind` and `event.elapsed` to identify each update. |

The default for `solve`, `certify`, `monodromy_solve` and certified tracking is
`:auto`. Some geometric operations, such as `sample` and `membership`, are
silent by default. A phase time measures only the indicated stage. Use
`@elapsed` around a call to measure its total time, including compilation.
The estimated time left applies to the current stage. A full bar means all
items have an outcome. Check the result for failures and unresolved paths.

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
