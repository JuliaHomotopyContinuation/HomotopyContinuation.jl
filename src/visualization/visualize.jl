##########################################################################
## visualize
##########################################################################

"""
    visualize(objects...; options...)

Draws the real points of one or several objects in ℝ² or ℝ³. Returns a [`Scene`](@ref
HomotopyContinuation.Visualization.Scene), which can be written to a file with [`save_html`](@ref).
If Makie is loaded, `plot(scene)` and `plot!(axis, scene)` draw it as well.

An object can be an expression, a vector of expressions or a `System`. In this case, the components of dimension at most 2
are computed with [`nid`](@ref) first. It can also be a `WitnessSet`, a `NumericalIrreducibleDecomposition`, a
`PseudoWitnessSet`, a `ProjectedDecomposition`, a `LinearSubspace`, a `Result`, a `MonodromyResult`, a
`CertificationResult`, a vector of points, a `NewtonPolytopeResult` or the result of `ed_critical_points`,
`real_points_per_component` or `implicitize`. A [`LocalAlgebra`](@ref) and the result of
`local_branches` have to be drawn on their own.

### Options

* `radius = 3.0`: the picture shows the box `[-radius, radius]ᵐ`.
* `tangents = false`: if `true`, tangent lines and tangent planes are drawn at some points. If `:hover`, they are drawn at
  the point under the mouse.
* `thicken = false`: if `true`, curves and surfaces of multiplicity greater than one are drawn thicker than the reduced
  variety. Surfaces and plane curves get a translucent shell, whose width is proportional to the multiplicity minus one.
  Curves in ℝ³ get a tube, whose cross section shows the directions of the local algebra. Note that the widths are not
  distances.
* `bottlenecks = false`: if `true`, segments are drawn which join two points of the curves and surfaces and are normal
  to them at both ends. The shortest one is labelled with its length. Only isolated bottlenecks are found.
* `resolution = nothing`: the number of grid cells per axis for plane curves (by default 240) and surfaces (by default 48).
  Features which are smaller than a cell can be missed.
* `seed = 0`: the random seed.

The following options change how the picture looks. They can also be passed to [`save_html`](@ref) and to `plot`.

* `title = ""`: the title.
* `axes = true`, `ticks = false`, `grid = false`: whether axes, axis ticks and a grid are shown.
* `legend = true`: whether the legend is shown.
* `colors`: a color or a vector of colors for the entries of the legend, given by names or hex strings.
* `theme`: `:light` or `:dark`. Without this option, a HTML file follows the theme of the system, and a Makie figure is
  light.
* `background`: the background color.
* `linewidth = 2.2`, `pointsize = 4.0`: the width of curves and the size of points in pixels.
* `opacity = 1.0`: the opacity of surfaces, between 0 and 1.
* `wireframe = false`: if `true`, surfaces are not filled. They are drawn as their cross sections with planes parallel to
  the coordinate planes. Filled regions in the plane are only outlined.

### Example
```julia
@var x y
D = nid(System([(y^2 - x^3 + x) * (x^2 + y^2 - 4)], [x, y]))
save_html("curves.html", visualize(D; tangents = :hover))
save_html("circle.html", visualize(x^2 + y^2 - 1))
```

Pictures which are not in the space of the variables have their own functions: [`visualize_real_count`](@ref),
[`visualize_amoeba`](@ref), [`visualize_tropical`](@ref), [`visualize_newton_polytopes`](@ref) and
[`visualize_mixed_cells`](@ref).
"""
function visualize(
        objects...; radius::Union{Nothing, Real} = nothing, tangents::Union{Bool, Symbol} = false,
        ticks::Bool = false, grid::Bool = false, thicken::Bool = false,
        resolution::Union{Nothing, Integer} = nothing, title::AbstractString = "",
        bottlenecks::Bool = false, axes::Bool = true, seed::Integer = 0,
        style...
    )
    isempty(objects) && throw(ArgumentError("nothing to draw"))
    isnothing(radius) || radius > 0 || throw(ArgumentError("radius must be positive"))
    unknown = setdiff(keys(style), _STYLE_OPTIONS)
    isempty(unknown) || throw(ArgumentError("unknown option $(first(unknown))"))
    finish(S) = _restyle(S; ticks, grid, axes = axes && !S.bare, style...)
    if any(o -> o isa Union{LocalAlgebra, LocalBranches}, objects)
        length(objects) == 1 ||
            throw(ArgumentError("a local algebra and local branches are drawn on their own"))
        object = only(objects)
        object isa LocalAlgebra && return finish(_staircase_scene(object, title))
        r = Float64(something(radius, 3.0))
        layers, coordinate = _branch_layers(object, r)
        names = ["Re s", "Im s", "Re $coordinate"]
        return finish(Scene(names, layers, r, :none, ticks, grid, title, false))
    end
    mode = tangents === true ? :points : tangents === false ? :none : tangents
    mode in (:none, :points, :hover) || throw(ArgumentError("tangents must be true, false or :hover"))
    if all(o -> o isa NewtonPolytopeResult, objects)
        return finish(_exponent_scene(objects, radius, false, title, Random.Xoshiro(seed)))
    end
    objects = map(o -> _geometric(o, seed), objects)
    rng = Random.Xoshiro(seed)
    options = (; radius = Float64(something(radius, 3.0)), resolution, thicken)
    layers = Layer[]
    for object in objects
        append!(layers, _layers(object, options, rng))
    end
    bottlenecks && append!(layers, _bottleneck_layers(objects, options.radius, rng))
    # names of the variables, from the first object that has them
    named = filter(o -> o isa Union{WitnessSet, NumericalIrreducibleDecomposition, PseudoWitnessSet, ProjectedDecomposition}, objects)
    names = [_axes(o) for o in (isempty(named) ? objects : named)]
    known = filter(!isnothing, names)
    isempty(known) && throw(ArgumentError("nothing to draw"))
    dims = unique(length.(filter(!isnothing, [_axes(o) for o in objects])))
    length(dims) == 1 || throw(ArgumentError("the objects live in different dimensions"))
    return finish(Scene(first(known), layers, options.radius, mode, ticks, grid, title, false))
end

# Newton polytopes and mixed cells live in the space of exponents
function _exponent_scene(objects, radius, mixed_cells, title, rng)
    layers, names, total = Layer[], nothing, 0
    for object in objects
        if object isa NewtonPolytopeResult
            append!(layers, _layers(object, nothing, nothing))
            new = ["a$i" for i in 1:object.ambient_dim]
        else
            F = _equations(object)
            if mixed_cells
                cells, volume = _mixed_cell_layers(F, rng)
                append!(layers, cells)
                total += volume
            else
                append!(layers, _newton_layers(F))
            end
            new = string.(variables(F))
        end
        isnothing(names) || length(names) == length(new) ||
            throw(ArgumentError("the objects live in different dimensions"))
        names = something(names, new)
    end
    mixed_cells && isempty(title) && (title = "Mixed cells, mixed volume $total")
    largest = maximum(
        maximum(abs, p) for l in layers for line in l.lines for p in line; init = 1.0
    )
    r = isnothing(radius) ? 1.1 * largest : Float64(radius)
    return Scene(names, layers, r, :none, false, false, title, false)
end

# A scene of one of the functions that have their own space
function _finish(
        names, layers, radius; title::AbstractString = "", ticks::Bool = false,
        grid::Bool = false, axes::Bool = true, style...
    )
    S = Scene(names, layers, radius, :none, ticks, grid, title, false)
    return _restyle(S; axes, style...)
end
