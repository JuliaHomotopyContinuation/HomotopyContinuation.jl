# Shared text layout for results and progress displays. The layout follows
# HomotopyContinuation v2: an underlined header, `•` bullets, `name → value`
# field lists, rounded box tables and right-aligned `label: value` blocks.

_plural(word::AbstractString, n::Integer) = n == 1 ? word :
    any(e -> endswith(word, e), ("ch", "sh", "s", "x")) ? word * "es" : word * "s"

# Print `title` and a line of `=` of the same width.
function _print_header(io::IO, title::AbstractString)
    println(io, title)
    return println(io, repeat("=", textwidth(title)))
end

# Yellow text for problems on a color terminal, plain text otherwise.
function _print_warning(io::IO, s::AbstractString)
    return get(io, :color, false) ? printstyled(io, s; color = :yellow) : print(io, s)
end
function _println_warning(io::IO, s::AbstractString)
    _print_warning(io, s)
    return println(io)
end

_field_value_string(val::AbstractFloat) = string(round(val; sigdigits = 5))
_field_value_string(val) = string(val)

# ` • name → value` for one field. Skip fields whose value is `nothing`.
function _print_fieldname(io::IO, name, val)
    val === nothing && return
    return println(io, " • ", name, " → ", _field_value_string(val))
end
_print_field(io::IO, obj, name::Symbol) = _print_fieldname(io, name, getfield(obj, name))

# A `TypeName:` header followed by one line per field.
function _print_fieldnames(io::IO, obj; title = string(typeof(obj)))
    println(io, title, ":")
    for name in fieldnames(typeof(obj))
        _print_field(io, obj, name)
    end
    return
end

function _align_cell(s::AbstractString, width::Int, align::Symbol)
    pad = width - textwidth(s)
    pad <= 0 && return s
    align === :right && return repeat(" ", pad) * s
    align === :left && return s * repeat(" ", pad)
    left = div(pad, 2)
    return repeat(" ", left) * s * repeat(" ", pad - left)
end

"""
    _box_table(io, headers, rows; align = :center, highlight = nothing)

Print a table with rounded corners in the layout of v2's PrettyTables output.
`rows` is a vector of row vectors. `align` is one symbol or one symbol per
column. `highlight(i, j)` can return a color symbol for the cell in row `i`,
column `j`; colors are used only if `io` supports them.
"""
function _box_table(
        io::IO, headers::AbstractVector, rows::AbstractVector;
        align = :center, highlight = nothing
    )
    ncols = length(headers)
    h = String[string(x) for x in headers]
    data = [String[string(x) for x in row] for row in rows]
    widths = [textwidth(h[j]) for j in 1:ncols]
    for row in data, j in 1:ncols
        widths[j] = max(widths[j], textwidth(row[j]))
    end
    aligns = align isa Symbol ? fill(align, ncols) : collect(align)
    color = get(io, :color, false)
    rule(l, m, r) = println(io, l, join((repeat("─", w + 2) for w in widths), m), r)
    rule("╭", "┬", "╮")
    println(io, "│", join((" " * _align_cell(h[j], widths[j], :center) * " " for j in 1:ncols), "│"), "│")
    rule("├", "┼", "┤")
    for (i, row) in enumerate(data)
        print(io, "│")
        for j in 1:ncols
            cell = _align_cell(row[j], widths[j], aligns[j])
            c = highlight === nothing ? nothing : highlight(i, j)
            print(io, " ")
            if color && c !== nothing
                printstyled(io, cell; color = c)
            else
                print(io, cell)
            end
            print(io, " │")
        end
        println(io)
    end
    return print(io, "╰", join((repeat("─", w + 2) for w in widths), "┴"), "╯")
end

# Right-aligned `label: value` lines, as in v2's progress meters.
function _label_value_lines(pairs; indent::Int = 2)
    isempty(pairs) && return String[]
    width = maximum(p -> textwidth(string(first(p))), pairs)
    return String[
        repeat(" ", indent) * lpad(string(first(p)), width) * ": " * string(last(p))
            for p in pairs
    ]
end

# Render a multi-line block with `f(io)` and print it without a trailing
# newline, so that the REPL does not show an empty line after it.
function _print_block(f, io::IO)
    s = sprint(f; context = io)
    return print(io, rstrip(s, '\n'))
end

# Result types that keep the interface of the NamedTuple they replace.
# Fields read as before (`r.points`, `(; points) = r`, `r[1]`, `haskey(r, :points)`,
# `merge`, splatting), and each type has a display of its own.
abstract type NamedResult end

_data(r::NamedResult) = getfield(r, :data)
Base.getproperty(r::NamedResult, s::Symbol) = getproperty(_data(r), s)
Base.propertynames(r::NamedResult, private::Bool = false) = propertynames(_data(r))
Base.hasproperty(r::NamedResult, s::Symbol) = hasproperty(_data(r), s)
Base.getindex(r::NamedResult, i) = _data(r)[i]
Base.haskey(r::NamedResult, k) = haskey(_data(r), k)
Base.get(r::NamedResult, k, default) = get(_data(r), k, default)
Base.keys(r::NamedResult) = keys(_data(r))
Base.values(r::NamedResult) = values(_data(r))
Base.pairs(r::NamedResult) = pairs(_data(r))
Base.length(r::NamedResult) = length(_data(r))
Base.iterate(r::NamedResult, state...) = iterate(_data(r), state...)
Base.merge(a::NamedTuple, r::NamedResult) = merge(a, _data(r))
Base.merge(r::NamedResult, others...) = merge(_data(r), others...)
Base.NamedTuple(r::NamedResult) = _data(r)
Base.:(==)(a::NamedResult, b::NamedResult) = typeof(a) == typeof(b) && _data(a) == _data(b)
Base.isequal(a::NamedResult, b::NamedResult) = typeof(a) == typeof(b) && isequal(_data(a), _data(b))
Base.hash(r::NamedResult, h::UInt) = hash(_data(r), hash(typeof(r).name, h))

"""
    @named_result Name

Define `struct Name{T<:NamedTuple} <: NamedResult` with one field `data`.
`Name(nt)` wraps a NamedTuple, `Name(nothing)` returns `nothing`.
"""
macro named_result(name)
    return quote
        export $(esc(name))
        Base.@__doc__ struct $(esc(name)){T <: NamedTuple} <: NamedResult
            data::T
        end
        $(esc(name))(::Nothing) = nothing
        $(esc(name))(r::NamedResult) = $(esc(name))(_data(r))
    end
end

# Short descriptions of large values: "15 points", "6×15 matrix".
_count_string(n::Integer, word) = string(n, " ", _plural(word, n))
_size_string(A::AbstractMatrix) = string(size(A, 1), "×", size(A, 2), " matrix")

# A point with few digits, at most `max` coordinates.
function _point_string(x::AbstractVector; digits::Int = 4, maxlen::Int = 6)
    fmt(z::Real) = string(round(z; sigdigits = digits))
    function fmt(z::Complex)
        abs(imag(z)) <= 1.0e-12 * max(1.0, abs(z)) && return fmt(real(z))
        abs(real(z)) <= 1.0e-12 * max(1.0, abs(z)) && return fmt(imag(z)) * "im"
        return string(fmt(real(z)), imag(z) < 0 ? " - " : " + ", fmt(abs(imag(z))), "im")
    end
    fmt(z) = string(z)
    items = [fmt(z) for z in Iterators.take(x, maxlen)]
    length(x) > maxlen && push!(items, "…")
    return "[" * join(items, ", ") * "]"
end

# Up to `max` points, one per line, then "⋮ (n more)".
function _print_points(io::IO, xs; indent = "   ", max::Int = 5)
    for x in Iterators.take(xs, max)
        println(io, indent, _point_string(x))
    end
    return length(xs) > max && println(io, indent, "⋮ (", length(xs) - max, " more)")
end

# A list of short items on one line, truncated.
function _short_list(xs; max::Int = 10)
    items = string.(collect(Iterators.take(xs, max)))
    length(xs) > max && push!(items, "…")
    return join(items, ", ")
end

# A number with `digits` significant digits and no rounding noise: 1.42e-31, 0.0123, 42.
function _num(x::Real; digits::Int = 3)
    isfinite(x) || return string(x)
    iszero(x) && return "0"
    abs(x) >= 1.0e200 && return "∞"
    e = floor(Int, log10(abs(x)))
    -3 <= e <= 5 && return string(round(x; sigdigits = digits))
    m = round(x / 10.0^e; sigdigits = digits)
    abs(m) >= 10 && (m /= 10; e += 1)
    return string(m, "e", e)
end
_num(x; kwargs...) = string(x)
