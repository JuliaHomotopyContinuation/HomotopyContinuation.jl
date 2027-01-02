# Package structure

The source code of HomotopyContinuation.jl is divided into submodules. To use the package it is not necessary to know them, because
all functions in this manual that belong to the user interface are exported by `HomotopyContinuation`. This page is for those who want to read the source code, to contribute to it, or to
use functions that are not exported.

## Overview

The general idea is that every submodule only uses the submodules which come before it. In the following table they are listed in the order in which they are
loaded.

| Submodule | Content | Source code | Documentation |
|:----------|:--------|:------------|:--------------|
| `ModelKit` | Symbolic expressions, systems and homotopies, and their evaluation | `src/model_kit` | [ModelKit](@ref), [Systems](@ref), [Homotopies](@ref) |
| `LA` | Linear algebra for path tracking, in particular matrix factorizations | `src/la` | internal |
| `Printing` | Helper functions for the output of results | `src/printing.jl` | internal |
| `Progress` | Progress bars | `src/progress.jl` | [Progress controls](@ref progress-controls) |
| `Checkpoints` | Storing intermediate results | `src/checkpoints.jl` | [Checkpoints](@ref) |
| `Certification` | Certification of solutions with interval arithmetic | `src/certification` | [Certification](@ref) |
| `HCCore` | Homotopies, path tracking, the endgame and [`solve`](@ref) | `src/core` | [The solve function](@ref), [Results](@ref), [Tracker](@ref), [EndgameTracker](@ref), [Linear Subspaces](@ref), [Miscellaneous](@ref) |
| `StartSystems` | Total degree and multi-homogeneous start systems | `src/start_systems` | [Start Systems](@ref) |
| `PolyhedralHomotopy` | Mixed volumes and polyhedral start systems | `src/polyhedral` | [Start Systems](@ref) |
| `CertifiedPathTracking` | Certification of paths and monodromy groups | `src/certified_path_tracking` | [Certified tracking](@ref) |
| `Monodromy` | The monodromy method | `src/monodromy` | [Solving parametrized systems with monodromy](@ref) |
| `NumericalAlgebraicGeometry` | Witness sets, numerical irreducible decomposition and images of varieties | `src/numerical_algebraic_geometry` | [Positive Dimensional Solution Sets](@ref), [Geometry](@ref), [Projections](@ref) |
| `Visualization` | Pictures of real points, curves, surfaces and related objects | `src/visualization` | [Visualization](@ref) |

For every submodule there is a file in `src` with the same name (in lower case for `Printing`, `Progress` and `Checkpoints`). It contains the imports and the list
of files which belong to the submodule.

## How the submodules work together

Let us follow the computation of a numerical irreducible decomposition through the submodules.

1. The user defines a [`System`](@ref) with `ModelKit`. For numerical computations it is converted into an [`InterpretedSystem`](@ref).
2. [`nid`](@ref) belongs to `NumericalAlgebraicGeometry`. It intersects the variety with linear subspaces and computes witness supersets. For this, paths
   are tracked with the [`Tracker`](@ref) from `HCCore`. In every step of the tracker, linear systems are solved with the functions from `LA`.
3. The witness supersets are decomposed by moving the linear subspaces along loops. This is done by `Monodromy`. Loops can be certified with `CertifiedPathTracking`.
4. The witness points are certified with `Certification`.

Similarly, [`solve`](@ref) for a single system first constructs a start system. This is the part of `StartSystems` and `PolyhedralHomotopy`. These two
submodules add methods to functions which are defined in `HCCore`. Therefore, they are loaded after `HCCore`, although the start system is needed first.

The results of these computations can be drawn with [`visualize`](@ref), which belongs to `Visualization`. It tracks
paths with `HCCore` and uses `NumericalAlgebraicGeometry` for witness sets. `Visualization` is loaded last, and no other
submodule uses it. It is not part of the WebAssembly build. The colors of the pictures are defined in
`src/visualization/style.css`, which is also used by the application in `wasm/web`.

## Names

All functions in the user interface are exported by `HomotopyContinuation`. For example, [`monodromy_solve`](@ref) can be used without mentioning the submodule `Monodromy`.
Some functions for working with symbolic expressions are only exported by `ModelKit`. They are used by, e.g., `ModelKit.symbolic_det`. See [Expression graphs](@ref).

Functions that are not exported can be used by writing the name of the submodule. For example,

```julia
HomotopyContinuation.LA.nullspace
```

Note that such functions are internal and can change without notice.

## Extensions

The folder `ext` contains the functions which need another package. They are only loaded together with this package.

* [SemialgebraicSets.jl](https://github.com/JuliaAlgebra/SemialgebraicSets.jl): see [Systems from SemialgebraicSets](@ref).
* [Makie](https://docs.makie.org): figures of the pictures computed by [`visualize`](@ref), see [Figures with Makie](@ref).
