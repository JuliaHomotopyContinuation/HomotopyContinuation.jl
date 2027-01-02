# Visualization

The real points of a variety in ``\mathbb{R}^2`` or ``\mathbb{R}^3`` can be drawn with [`visualize`](@ref). It returns a
`Scene`, which can be written to a HTML file with [`save_html`](@ref). The file can be opened in a browser without further
software.

```@docs
visualize
save_html
HomotopyContinuation.Visualization.Scene
```

Example: a circle and a parabola.

```@example visualization
using HomotopyContinuation # hide
@var x y z
S = visualize((x^2 + y^2 - 4) * (y - x^2); tangents = :hover)
save_html(joinpath(mktempdir(), "curves.html"), S)
S # hide
```

## Figures with Makie

It is also possible to draw a scene with [Makie](https://docs.makie.org). Makie is not a dependency of
HomotopyContinuation.jl, so one of its backends has to be installed separately. `plot(S)` returns a figure for the scene
`S`, and `plot!(axis, S)` draws `S` into an axis.

```julia
using HomotopyContinuation, GLMakie
@var x y
S = visualize(x^2 + y^2 - 1)
GLMakie.save("circle.png", plot(S))

figure = Figure()
axis = Axis(figure[1, 1])
plot!(axis, S; colors = :red, linewidth = 4)
```

## Appearance

The pictures are drawn with the same colors in a HTML file and in a figure. A HTML file follows the light or dark theme of
the system, and a figure is light. With the option `theme = :light` or `theme = :dark` both use the given theme. Further
options change the colors, the width of curves, the size of points and the axes.

```@example visualization
visualize(x^2 + y^2 - 1; theme = :dark, linewidth = 4, axes = false)
```

## What can be drawn

The following table lists the objects that can be passed to [`visualize`](@ref).

| Object | Picture |
|:--|:--|
| expressions or a `System` | the components of dimension 0, 1 and 2, which are computed with [`nid`](@ref) |
| `WitnessSet`, `NumericalIrreducibleDecomposition` | points, curves and surfaces |
| `PseudoWitnessSet`, `ProjectedDecomposition` | images under linear and polynomial maps |
| `Implicitization`, `ImplicitEquationsResult` | the variety of the equations |
| `Result`, `MonodromyResult`, `CertificationResult`, a vector of points | the real points |
| the result of [`ed_critical_points`](@ref) | the critical points and the normals |
| the result of [`real_points_per_component`](@ref) | the sample points |
| `LinearSubspace` | a point, a line or a plane |
| [`LocalAlgebra`](@ref) | the monomial staircase |
| the result of [`local_branches`](@ref) | the local branches over a circle around the point |
| `NewtonPolytopeResult`, or the option `newton = true` | Newton polytopes |
| the option `mixed_cells = true` | the mixed cells in the Minkowski sum |

Several objects can be drawn in one picture. Example: the critical points of the distance from a point to an ellipse.

```@example visualization
F = System([x^2 / 4 + y^2 - 1], [x, y])
E = ed_critical_points(F, [0.5, 0.3]; show_progress = false)
visualize(F, E)
```

## Multiple components

With the option `thicken = true`, components of multiplicity greater than one are drawn thicker than the reduced variety.
Surfaces and plane curves get a translucent shell. Curves in ``\mathbb{R}^3`` get a tube, whose cross section shows the
directions of the local algebra. Note that the widths are only meant to compare directions and components.

Example: a double line in ``\mathbb{R}^3``.

```@example visualization
visualize(System([x^2, y], [x, y, z]); thicken = true)
```

## Mixed cells

Example: the mixed cells of two polynomials in two variables.

```@example visualization
F = System([1 + x^3 + y^2 + x * y, 1 + x^2 * y + y^3 + x], [x, y])
visualize(F; mixed_cells = true)
```

## Limitations

* Surfaces and plane curves are computed on a grid. Features which are smaller than a grid cell can be missed. In this
  case, increase `resolution`. Self-intersections of curves can appear rounded off.
* Real points where the reduced equation does not change its sign are not drawn.
* Components which are not real are skipped with a warning, also if they contain real points.
* Singular points are not computed separately.
