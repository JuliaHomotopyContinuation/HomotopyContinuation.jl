##########################################################################
## A self-contained HTML file: the data and a small viewer, no dependencies
##########################################################################

const _VIEWER_PATH = joinpath(@__DIR__, "viewer.html")
include_dependency(_VIEWER_PATH)
const _VIEWER = read(_VIEWER_PATH, String)

_json(x::Bool) = string(x)
_json(x::Integer) = string(x)
_json(x::Real) = isfinite(x) ? string(round(Float64(x); digits = 5)) : "null"
_json(x::Symbol) = _json(string(x))
function _json(x::AbstractString)
    # `<` is escaped so that a label cannot close the script element
    s = replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "<" => "\\u003c")
    return "\"" * s * "\""
end
_json(s::Style) = _json((; s.colors, s.linewidth, s.pointsize, s.opacity, s.legend, s.background))
_json(x::Tuple) = "[" * join(map(_json, x), ",") * "]"
_json(x::AbstractVector) = "[" * join(Iterators.map(_json, x), ",") * "]"
_json(x::NamedTuple) = "{" * join(("\"$k\":" * _json(v) for (k, v) in pairs(x)), ",") * "}"
# meshes are large: fewer digits are enough to draw them
_rounded(vs, digits) = [round.(v; digits) for v in vs]
_json(l::Layer) = _json(
    (;
        l.label, l.points, l.lines, l.directions, vertices = _rounded(l.vertices, 3),
        normals = _rounded(l.normals, 2), l.triangles, l.labels, l.dashed, l.shell, l.opacity, l.fill,
    )
)

function _html(S::Scene)
    data = (; S.title, S.axes, S.radius, S.tangents, S.ticks, S.grid, S.bare, S.layers, S.style)
    return replace(_VIEWER, "__DATA__" => _json(data))
end

"""
    save_html(path, scene; options...)

Writes a [`Scene`](@ref HomotopyContinuation.Visualization.Scene) to a HTML file at `path` and returns `path`. The file can
be opened in a browser without further software.

The options `title`, `axes`, `ticks`, `grid`, `legend`, `colors`, `background`, `linewidth`, `pointsize` and `opacity` change
how the scene is drawn. They are described in [`visualize`](@ref).
"""
function save_html(path::AbstractString, S::Scene; kwargs...)
    write(path, _html(_restyle(S; kwargs...)))
    return path
end
