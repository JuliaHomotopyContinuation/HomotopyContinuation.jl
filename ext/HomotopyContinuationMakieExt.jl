module HomotopyContinuationMakieExt

# Draws the scenes of `visualize` with Makie: `plot(scene)` and `plot!(axis, scene)`.

import HomotopyContinuation
using Makie: Makie, Point2f, Point3f, Vec3f
import LinearAlgebra

const Visualization = HomotopyContinuation.Visualization
const HCScene = Visualization.Scene
const Axes = Union{Makie.Axis, Makie.Axis3, Makie.LScene}

dimension(S::HCScene) = length(S.axes)
point(S::HCScene, p) = dimension(S) == 2 ? Point2f(p[1], p[2]) : Point3f(p[1], p[2], p[3])

# The colors of the HTML viewer: light, unless the theme or the background is dark
function theme(S::HCScene)
    S.style.theme == "dark" && return Visualization._DARK
    S.style.theme == "light" && return Visualization._LIGHT
    isempty(S.style.background) && return Visualization._LIGHT
    c = Makie.RGBf(Makie.to_color(S.style.background))
    dark = 0.299 * c.r + 0.587 * c.g + 0.114 * c.b < 0.5
    return dark ? Visualization._DARK : Visualization._LIGHT
end

function color(S::HCScene, i)
    colors = S.style.colors
    isempty(colors) && return Makie.to_color(theme(S)["c$(mod(i - 1, 6))"])
    return Makie.to_color(colors[mod1(i, length(colors))])
end

background(S::HCScene) =
    Makie.to_color(isempty(S.style.background) ? theme(S)["bg"] : S.style.background)
foreground(S::HCScene) = Makie.to_color(theme(S)["fg"])
gridcolor(S::HCScene) = Makie.to_color(theme(S)["grid"])

transparent(c, α) = Makie.RGBAf(c.r, c.g, c.b, α)

# Polylines as one vector with NaN between them
function joined(S::HCScene, lines)
    gap = point(S, fill(NaN, dimension(S)))
    out = typeof(gap)[]
    for line in lines
        append!(out, (point(S, p) for p in line))
        push!(out, gap)
    end
    return out
end

function mesh!(ax, S::HCScene, vertices, triangles, c, α; normals = nothing)
    isempty(triangles) && return
    V = [point(S, v) for v in vertices]
    options = (; color = transparent(c, α), transparency = α < 1)
    if isnothing(normals) || dimension(S) == 2
        faces = [triangles[k][j] + 1 for k in eachindex(triangles), j in 1:3]
        # regions of the plane have one color
        dimension(S) == 2 && return Makie.mesh!(ax, V, faces; options..., shading = Makie.NoShading)
        return Makie.mesh!(ax, V, faces; options...)
    end
    # the triangles are not oriented consistently: turn them along the normals
    faces = map(triangles) do t
        i, j, k = t .+ 1
        n = LinearAlgebra.cross(vertices[j] - vertices[i], vertices[k] - vertices[i])
        outward = LinearAlgebra.dot(n, normals[i] + normals[j] + normals[k]) >= 0
        return Makie.GeometryBasics.TriangleFace{Int}(i, outward ? j : k, outward ? k : j)
    end
    N = [Vec3f(ν[1], ν[2], ν[3]) for ν in normals]
    return Makie.mesh!(
        ax, Makie.GeometryBasics.Mesh(V, faces; normal = N); options..., backlight = 1.0f0
    )
end

# A strip of half-width w along a plane curve
function band!(ax, S::HCScene, line, w, c)
    n = length(line)
    n > 1 || return
    vertices, triangles = Vector{Float64}[], Vector{Int}[]
    for k in 1:n
        t = line[min(k + 1, n)] - line[max(k - 1, 1)]
        len = hypot(t[1], t[2])
        ν = len > 0 ? [-t[2], t[1]] / len : [0.0, 0.0]
        push!(vertices, line[k] - w * ν, line[k] + w * ν)
        k < n && push!(triangles, [2k - 2, 2k - 1, 2k + 1], [2k - 2, 2k + 1, 2k])
    end
    return mesh!(ax, S, vertices, triangles, c, 0.28)
end

function draw_layer!(ax, S::HCScene, layer, i)
    c = isempty(layer.label) ? gridcolor(S) : color(S, i)
    style = S.style
    mesh!(
        ax, S, layer.vertices, layer.triangles, c, layer.opacity * style.opacity;
        layer.normals
    )
    if layer.shell > 0 && dimension(S) == 3
        for side in (-1, 1)
            offset = [v + side * layer.shell * ν for (v, ν) in zip(layer.vertices, layer.normals)]
            mesh!(ax, S, offset, layer.triangles, c, 0.16; layer.normals)
        end
    elseif layer.shell > 0
        foreach(line -> band!(ax, S, line, layer.shell, c), layer.lines)
    end
    if layer.fill && dimension(S) == 2
        for line in layer.lines
            Makie.poly!(ax, [point(S, p) for p in line]; color = transparent(c, 0.3))
        end
    end
    if !isempty(layer.lines)
        Makie.lines!(
            ax, joined(S, layer.lines); color = c, linewidth = style.linewidth,
            linestyle = layer.dashed ? :dash : :solid
        )
    end
    isempty(layer.points) || Makie.scatter!(
        ax, [point(S, p) for p in layer.points]; color = c, markersize = 2 * style.pointsize
    )
    for (p, text, _) in layer.labels
        Makie.text!(
            ax, point(S, p); text, color = foreground(S), fontsize = 12,
            align = (:center, isempty(layer.points) ? :center : :bottom)
        )
    end
    return
end

# Tangent lines on the longest arcs and tangent planes at two vertices
function draw_tangents!(ax, S::HCScene, layer, i)
    len, c = 0.2 * S.radius, foreground(S)
    longest = sort(eachindex(layer.lines); by = k -> -length(layer.lines[k]))
    for k in Iterators.take(longest, 2)
        j = (length(layer.lines[k]) + 1) ÷ 2
        v, p = layer.directions[k][j], layer.lines[k][j]
        isempty(v) && continue
        Makie.lines!(ax, [point(S, p - len * v), point(S, p + len * v)]; color = c)
        Makie.scatter!(ax, [point(S, p)]; color = color(S, i), markersize = 8)
    end
    dimension(S) == 3 && !isempty(layer.vertices) || return
    for k in (length(layer.vertices) ÷ 4, 3 * length(layer.vertices) ÷ 4)
        p, ν = layer.vertices[max(k, 1)], LinearAlgebra.normalize(layer.normals[max(k, 1)])
        u = LinearAlgebra.normalize(LinearAlgebra.cross(ν, abs(ν[3]) < 0.9 ? [0.0, 0, 1] : [1.0, 0, 0]))
        w = LinearAlgebra.cross(ν, u)
        corners = [p + 0.22 * S.radius * (σ * u + τ * w) for (σ, τ) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        mesh!(ax, S, corners, [[0, 1, 2], [0, 2, 3]], c, 0.35)
        Makie.scatter!(ax, [point(S, p)]; color = color(S, i), markersize = 8)
    end
    return
end

function draw!(ax, S::HCScene)
    for (i, layer) in enumerate(Visualization._shown_layers(S))
        draw_layer!(ax, S, layer, i)
        S.tangents === :none || draw_tangents!(ax, S, layer, i)
    end
    return ax
end

# The distance between two ticks
function tickstep(R)
    raw = R / 3
    e = 10.0^floor(log10(raw))
    return first(m * e for m in (1, 2, 5, 10) if m * e >= raw)
end

ticklabel(t) = isinteger(t) ? string(Int(t)) : string(round(t; sigdigits = 6))

# Axes through the origin with names, ticks and a grid, as the HTML viewer draws them
function draw_axes!(ax, S::HCScene)
    D, R = dimension(S), S.radius
    at(i, t, j = i, u = t) = point(S, [k == i ? t : k == j ? u : 0.0 for k in 1:D])
    h = tickstep(R)
    ticks = [k * h for k in floor(Int, -R / h):floor(Int, R / h)]
    if S.grid
        grid = [p for t in ticks for (i, j) in ((1, 2), (2, 1)) for p in (at(i, t, j, -R), at(i, t, j, R))]
        Makie.linesegments!(ax, grid; color = transparent(gridcolor(S), 0.5), linewidth = 1)
    end
    S.bare && return
    fg = foreground(S)
    # without a depth test, so that everything drawn afterwards covers them
    for i in 1:D
        Makie.lines!(ax, [at(i, -R), at(i, R)]; color = gridcolor(S), linewidth = 1.2, overdraw = true)
        Makie.text!(ax, at(i, 1.04R); text = S.axes[i], color = fg, fontsize = 11, overdraw = true)
        S.ticks || continue
        marks = filter(!iszero, ticks)
        Makie.scatter!(ax, [at(i, t) for t in marks]; color = fg, markersize = 3)
        for t in marks
            Makie.text!(
                ax, at(i, t); text = ticklabel(t), color = fg,
                fontsize = 11, offset = (3, -12)
            )
        end
    end
    return
end

"""
    plot!(axis, scene; options...)

Draws a scene computed by `visualize` into a Makie `Axis`, `Axis3` or `LScene`. The options are the ones of `visualize`
that change how the picture looks. The settings of the axis itself are not changed.
"""
function Makie.plot!(ax::Axes, S::HCScene; kwargs...)
    return draw!(ax, Visualization._restyle(S; kwargs...))
end

# An axis without decorations that shows the same part of space as the HTML viewer
function new_axis(figure_position, S::HCScene)
    ax = if dimension(S) == 2
        r = 1.12 * S.radius
        Makie.Axis(
            figure_position; aspect = Makie.DataAspect(), limits = (-r, r, -r, r),
            backgroundcolor = background(S)
        )
    else
        r = 1.1 * S.radius
        # the same viewing angles as the viewer, without perspective
        Makie.Axis3(
            figure_position; aspect = :data, limits = (-r, r, -r, r, -r, r),
            azimuth = -π / 2 - 0.7, elevation = 0.45, perspectiveness = 0.0, protrusions = 0
        )
    end
    Makie.hidedecorations!(ax)
    if dimension(S) == 2
        # the frame of the picture
        ax.bottomspinecolor = ax.topspinecolor = gridcolor(S)
        ax.leftspinecolor = ax.rightspinecolor = gridcolor(S)
    else
        Makie.hidespines!(ax)
        # the light of the viewer, from the upper left, turning with the camera
        Makie.set_directional_light!(
            ax.scene; direction = Vec3f(0.35, -0.55, -0.75), camera_relative = true
        )
    end
    return ax
end

"""
    plot(scene; size = (700, 750), options...)

Returns a Makie figure of a scene computed by `visualize`. The options are the ones of `visualize` that change how the
picture looks.
"""
function Makie.plot(S::HCScene; size = (700, 750), kwargs...)
    S = Visualization._restyle(S; kwargs...)
    figure = Makie.Figure(; size, backgroundcolor = background(S))
    isempty(S.title) || Makie.Label(
        figure[0, 1], S.title; color = foreground(S), font = :bold, fontsize = 15,
        halign = :left, tellwidth = false
    )
    ax = new_axis(figure[1, 1], S)
    draw_axes!(ax, S)
    draw!(ax, S)
    named = findall(l -> !isempty(l.label), S.layers)
    if S.style.legend && !isempty(named)
        # the names of the layers in their colors, as in the viewer
        legend = Makie.GridLayout(figure[2, 1]; tellwidth = false, halign = :left)
        for (k, i) in enumerate(named)
            Makie.Label(
                legend[fld1(k, 2), mod1(k, 2)], S.layers[i].label; color = color(S, i),
                fontsize = 14, halign = :left
            )
        end
    end
    return figure
end

end # module
