# Introduction

[`HomotopyContinuation.jl`](https://www.JuliaHomotopyContinuation.org) is a package for the numerical solution of systems of polynomial equations.

This documentation is a purely **technical description** of the package functionality.
You can find tutorials, examples, how-to guides and explanations on our homepage
[JuliaHomotopyContinuation.org](https://www.JuliaHomotopyContinuation.org).

## First steps

```jldoctest
julia> using HomotopyContinuation

julia> @var x;

julia> R = solve([x^2 - 4]; show_progress = false, seed = 17);

julia> sort(only.(real_solutions(R))) ≈ [-2, 2]
true
```

See [Solve Examples](@ref) for systems with several variables and parameters. The real points of a variety in
``\mathbb{R}^2`` or ``\mathbb{R}^3`` can be drawn, see [Visualization](@ref).

## Contents

**Problem formulation**
```@contents
Pages = [
    "model_kit.md",
    "linear_subspaces.md",
    "systems.md",
    "homotopies.md"
]
Depth = 2
```

**Solving Systems**
```@contents
Pages = [
    "solve.md",
    "witness_sets.md",
    "monodromy.md",
    "result.md",
    "certification.md",
    "solve_examples.md",
    "start_systems.md",
]
Depth = 2
```

**Trackers**
```@contents
Pages = [
    "endgame_tracker.md",
    "tracker.md",
]
Depth = 2
```

**Further methods**
```@contents
Pages = [
    "certified_tracking.md",
    "geometry.md",
    "projections.md",
    "visualization.md",
    "checkpoints.md",
]
Depth = 2
```

**Miscellaneous**
```@contents
Pages = [
    "misc.md",
    "structure.md",
]
Depth = 2
```
