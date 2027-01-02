const _Point = Vector{Float64}

# One legend entry. `directions[i][j]` is the tangent direction at `lines[i][j]`,
# or an empty vector where the tangent space is not a line.
struct Layer
    label::String
    points::Vector{_Point}
    lines::Vector{Vector{_Point}}
    directions::Vector{Vector{_Point}}
    # a triangle mesh, the indices of the triangles count from 0
    vertices::Vector{_Point}
    normals::Vector{_Point}
    triangles::Vector{Vector{Int}}
    # texts at points, with a longer text shown on hover
    labels::Vector{Tuple{_Point, String, String}}
    dashed::Bool
    # half-width of the translucent shell of a multiple component, 0 for none
    shell::Float64
    # opacity of the mesh
    opacity::Float64
    # whether a plane polygon, the first line, is filled
    fill::Bool
end

Layer(
    label; points = _Point[], lines = Vector{_Point}[], directions = Vector{_Point}[],
    vertices = _Point[], normals = _Point[], triangles = Vector{Int}[],
    labels = Tuple{_Point, String, String}[], dashed = false, shell = 0.0, opacity = 1.0, fill = false
) =
    Layer(
    label, points, lines, directions, vertices, normals, triangles, labels, dashed, shell,
    opacity, fill
)

# How a scene is drawn
struct Style
    colors::Vector{String}   # one per legend entry, cycled; empty for the default colors
    linewidth::Float64
    pointsize::Float64
    opacity::Float64         # of surfaces
    legend::Bool
    background::String       # empty for the background of the theme
    theme::String            # "light", "dark" or empty for the theme of the system
    wireframe::Bool          # surfaces and regions without filling
end

Style(;
    colors = String[], linewidth = 2.2, pointsize = 4.0, opacity = 1.0, legend = true,
    background = "", theme = "", wireframe = false
) = Style(
    _colors(colors), linewidth, pointsize, opacity, legend, string(background), _theme_name(theme),
    wireframe
)

function _theme_name(t)
    string(t) in ("", "light", "dark") || throw(ArgumentError("theme must be :light or :dark"))
    return string(t)
end

_colors(c::Union{AbstractString, Symbol}) = [string(c)]
_colors(c) = String[string(x) for x in c]


"""
    Scene

A picture computed by [`visualize`](@ref). It can be written to a file with [`save_html`](@ref).
"""
struct Scene
    axes::Vector{String}
    layers::Vector{Layer}
    radius::Float64
    tangents::Symbol   # :none, :points or :hover
    ticks::Bool
    grid::Bool
    title::String
    bare::Bool   # without coordinate axes
    style::Style
end

Scene(axes, layers, radius, tangents, ticks, grid, title, bare) =
    Scene(axes, layers, radius, tangents, ticks, grid, title, bare, Style())

const _STYLE_OPTIONS = (:colors, :linewidth, :pointsize, :opacity, :legend, :background, :theme, :wireframe)

# The scene with some of the options of `visualize` changed
function _restyle(
        S::Scene; axes::Bool = !S.bare, ticks::Bool = S.ticks, grid::Bool = S.grid,
        title::AbstractString = S.title, kwargs...
    )
    unknown = setdiff(keys(kwargs), _STYLE_OPTIONS)
    isempty(unknown) || throw(ArgumentError("unknown option $(first(unknown))"))
    old = (; (k => getfield(S.style, k) for k in _STYLE_OPTIONS)...)
    return Scene(
        S.axes, S.layers, S.radius, S.tangents, ticks, grid, title, !axes,
        Style(; old..., kwargs...)
    )
end

function Base.show(io::IO, S::Scene)
    return print(
        io, "Scene in ℝ", length(S.axes) == 2 ? "²" : "³", " with ", length(S.layers),
        length(S.layers) == 1 ? " layer" : " layers"
    )
end

# The segments in which planes parallel to the coordinate planes cut the triangles.
# The planes have the distance `step` from each other.
function _cross_sections(vertices, triangles, step)
    segments = Vector{_Point}[]
    for t in triangles, k in 1:3
        corners = (vertices[t[1] + 1], vertices[t[2] + 1], vertices[t[3] + 1])
        lo, hi = extrema(p -> p[k], corners)
        # the planes are shifted, so that they do not contain flat faces of the box
        for i in ceil(Int, lo / step - 0.5):floor(Int, hi / step - 0.5)
            c = (i + 0.5) * step
            ends = _Point[]
            for (p, q) in ((corners[1], corners[2]), (corners[2], corners[3]), (corners[3], corners[1]))
                (p[k] < c) == (q[k] < c) && continue
                push!(ends, p + (c - p[k]) / (q[k] - p[k]) * (q - p))
            end
            length(ends) == 2 && push!(segments, ends)
        end
    end
    return segments
end

# The layers as they are drawn
function _shown_layers(S::Scene)
    S.style.wireframe || return S.layers
    return map(S.layers) do l
        sections = length(S.axes) == 3 ? _cross_sections(l.vertices, l.triangles, S.radius / 10) :
            Vector{_Point}[]
        directions = [l.directions; [fill(Float64[], 2) for _ in sections]]
        Layer(
            l.label; l.points, lines = [l.lines; sections], directions, l.labels, l.dashed,
            l.opacity
        )
    end
end
