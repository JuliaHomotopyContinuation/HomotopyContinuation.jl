##########################################################################
## A self-contained HTML file: the data and a small viewer, no dependencies
##########################################################################

const _VIEWER_PATH = joinpath(@__DIR__, "viewer.html")
include_dependency(_VIEWER_PATH)
const _VIEWER = read(_VIEWER_PATH, String)

# The colors, shared with the Makie extension and the browser application
const _STYLE_PATH = joinpath(@__DIR__, "style.css")
include_dependency(_STYLE_PATH)
const _STYLE_SHEET = read(_STYLE_PATH, String)

function _theme(block)
    return Dict(String(m[1]) => String(m[2]) for m in eachmatch(r"--(\w+):(#[0-9a-fA-F]{6})", block))
end
const _LIGHT, _DARK = map(m -> _theme(m[1]), collect(eachmatch(r":root\{([^}]*)\}", _STYLE_SHEET)))

_json(x::Bool) = string(x)
_json(x::Integer) = string(x)
_json(x::Real) = isfinite(x) ? string(round(Float64(x); digits = 5)) : "null"
_json(x::Symbol) = _json(string(x))
function _json(x::AbstractString)
    # `<` is escaped so that a label cannot close the script element
    s = replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "<" => "\\u003c")
    return "\"" * s * "\""
end
_json(s::Style) = _json((; s.colors, s.linewidth, s.pointsize, s.opacity, s.legend, s.background, s.theme, s.wireframe))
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
    data = (; S.title, S.axes, S.radius, S.tangents, S.ticks, S.grid, S.bare, layers = _shown_layers(S), S.style)
    themes = (; light = NamedTuple(Symbol(k) => v for (k, v) in _LIGHT), dark = NamedTuple(Symbol(k) => v for (k, v) in _DARK))
    return replace(
        _VIEWER, "__STYLE__" => _STYLE_SHEET, "__THEMES__" => _json(themes),
        "__DATA__" => _json(data)
    )
end

"""
    save_html(path, scene; options...)

Writes a [`Scene`](@ref HomotopyContinuation.Visualization.Scene) to a HTML file at `path` and returns `path`. The file can
be opened in a browser without further software.

The options `title`, `axes`, `ticks`, `grid`, `legend`, `theme`, `colors`, `background`, `linewidth`, `pointsize`, `opacity` and `wireframe` change
how the scene is drawn. They are described in [`visualize`](@ref).
"""
function save_html(path::AbstractString, S::Scene; kwargs...)
    write(path, _html(_restyle(S; kwargs...)))
    return path
end
