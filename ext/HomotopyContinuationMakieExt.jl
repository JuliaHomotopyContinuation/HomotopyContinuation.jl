module HomotopyContinuationMakieExt

# Draws the scenes of `visualize` with Makie: `plot(scene)` and `plot!(axis, scene)`.

import HomotopyContinuation
using Makie: Makie, Point2f, Point3f, Vec3f
import LinearAlgebra

const Visualization = HomotopyContinuation.Visualization
const HCScene = Visualization.Scene
const Axes = Union{Makie.Axis, Makie.Axis3, Makie.LScene}

const PALETTE = ["#2563eb", "#d9480f", "#0f8a5f", "#8b3fc4", "#b0851a", "#c2255c"]

dimension(S::HCScene) = length(S.axes)
point(S::HCScene, p) = dimension(S) == 2 ? Point2f(p[1], p[2]) : Point3f(p[1], p[2], p[3])

function color(S::HCScene, i)
    colors = isempty(S.style.colors) ? PALETTE : S.style.colors
    return Makie.to_color(colors[mod1(i, length(colors))])
end

function background(S::HCScene)
    return Makie.to_color(isempty(S.style.background) ? "white" : S.style.background)
end
function foreground(S::HCScene)
    c = Makie.RGBf(background(S))
    return 0.299 * c.r + 0.587 * c.g + 0.114 * c.b < 0.5 ? Makie.to_color("#ececee") : Makie.to_color("#1d1d1f")
end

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
    c = isempty(layer.label) ? transparent(foreground(S), 0.35) : color(S, i)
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
        ax, [point(S, p) for p in layer.points]; color = c, markersize = 2.5 * style.pointsize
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
        Makie.scatter!(ax, [point(S, p)]; color = color(S, i), markersize = 9)
    end
    dimension(S) == 3 && !isempty(layer.vertices) || return
    for k in (length(layer.vertices) ÷ 4, 3 * length(layer.vertices) ÷ 4)
        p, ν = layer.vertices[max(k, 1)], LinearAlgebra.normalize(layer.normals[max(k, 1)])
        u = LinearAlgebra.normalize(LinearAlgebra.cross(ν, abs(ν[3]) < 0.9 ? [0.0, 0, 1] : [1.0, 0, 0]))
        w = LinearAlgebra.cross(ν, u)
        corners = [p + 0.22 * S.radius * (σ * u + τ * w) for (σ, τ) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        mesh!(ax, S, corners, [[0, 1, 2], [0, 2, 3]], c, 0.35)
        Makie.scatter!(ax, [point(S, p)]; color = color(S, i), markersize = 9)
    end
    return
end

function draw!(ax, S::HCScene)
    for (i, layer) in enumerate(S.layers)
        draw_layer!(ax, S, layer, i)
        S.tangents === :none || draw_tangents!(ax, S, layer, i)
    end
    return ax
end

"""
    plot!(axis, scene; options...)

Draws a scene computed by `visualize` into a Makie `Axis`, `Axis3` or `LScene`. The options are the ones of `visualize`
that change how the picture looks. The settings of the axis itself are not changed.
"""
function Makie.plot!(ax::Axes, S::HCScene; kwargs...)
    return draw!(ax, Visualization._restyle(S; kwargs...))
end

function new_axis(figure_position, S::HCScene)
    R = S.radius
    names = S.axes
    fg = foreground(S)
    title = (; title = S.title, titlecolor = fg)
    ax = if dimension(S) == 2
        Makie.Axis(
            figure_position; title..., aspect = Makie.DataAspect(), limits = (-R, R, -R, R),
            backgroundcolor = background(S), xlabel = names[1], ylabel = names[2],
            xlabelcolor = fg, ylabelcolor = fg, xticklabelcolor = fg, yticklabelcolor = fg
        )
    else
        Makie.Axis3(
            figure_position; title..., aspect = :data, limits = (-R, R, -R, R, -R, R),
            xlabel = names[1], ylabel = names[2], zlabel = names[3],
            xlabelcolor = fg, ylabelcolor = fg, zlabelcolor = fg,
            xticklabelcolor = fg, yticklabelcolor = fg, zticklabelcolor = fg
        )
    end
    if S.bare
        Makie.hidedecorations!(ax)
        Makie.hidespines!(ax)
    else
        Makie.hidedecorations!(
            ax; label = false, ticklabels = !S.ticks, ticks = !S.ticks, grid = !S.grid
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
    draw!(new_axis(figure[1, 1], S), S)
    named = findall(l -> !isempty(l.label), S.layers)
    if S.style.legend && !isempty(named)
        elements = [
            isempty(S.layers[i].triangles) && isempty(S.layers[i].lines) ?
                Makie.MarkerElement(; color = color(S, i), marker = :circle) :
                Makie.LineElement(; color = color(S, i), linewidth = 3)
                for i in named
        ]
        Makie.Legend(
            figure[2, 1], elements, [S.layers[i].label for i in named];
            orientation = :horizontal, nbanks = cld(length(named), 2), framevisible = false,
            labelcolor = foreground(S), backgroundcolor = background(S), tellwidth = false,
            tellheight = true
        )
    end
    return figure
end

end # module
