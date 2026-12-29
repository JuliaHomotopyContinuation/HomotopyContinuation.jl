module Printing

Base.Experimental.@optlevel 1

# Shared text layout for results and progress displays. The layout follows
# HomotopyContinuation v2: an underlined header, `•` bullets, `name → value`
# field lists, rounded box tables and right-aligned `label: value` blocks.
# No `export`s: Documenter walks submodules.

_plural(word::AbstractString, n::Integer) = n == 1 ? word :
    any(e -> endswith(word, e), ("ch", "sh", "s", "x")) ? word * "es" : word * "s"

# Print `title` and a line of `=` of the same width.
Base.@nospecializeinfer @noinline function _print_header(@nospecialize(io::IO), title::AbstractString)
    println(io, title)
    return println(io, repeat("=", textwidth(title)))
end

# Keep the warning legible on a light background. Color only its marker.
Base.@nospecializeinfer @noinline function _print_warning(@nospecialize(io::IO), s::AbstractString)
    if get(io, :color, false)
        marker = findfirst('•', s)
        if !isnothing(marker)
            print(io, SubString(s, 1, prevind(s, marker)))
            printstyled(io, '•'; color = :yellow, bold = true)
            return print(io, SubString(s, nextind(s, marker)))
        end
        return printstyled(io, s; bold = true)
    end
    return print(io, s)
end
Base.@nospecializeinfer @noinline function _println_warning(@nospecialize(io::IO), s::AbstractString)
    _print_warning(io, s)
    return println(io)
end

_field_value_string(val::AbstractFloat) = string(round(val; sigdigits = 5))
_field_value_string(@nospecialize(val)) = string(val)

# ` • name → value` for one field. Skip fields whose value is `nothing`.
Base.@nospecializeinfer @noinline function _print_fieldname(@nospecialize(io::IO), @nospecialize(name), @nospecialize(val))
    val === nothing && return
    return println(io, " • ", name, " → ", _field_value_string(val))
end
Base.@nospecializeinfer _print_field(@nospecialize(io::IO), @nospecialize(obj), name::Symbol) =
    _print_fieldname(io, name, getfield(obj, name))

Base.@nospecializeinfer _print_steps(@nospecialize(io::IO), accepted, rejected) =
    println(io, " • steps (accepted / rejected) → ", accepted, " / ", rejected)

# A `TypeName:` header followed by one line per field.
Base.@nospecializeinfer @noinline function _print_fieldnames(@nospecialize(io::IO), @nospecialize(obj); title = string(typeof(obj)))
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
@noinline function _box_table(
        @nospecialize(io::IO), headers::AbstractVector, rows::AbstractVector;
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
Base.@nospecializeinfer @noinline function _print_block(@nospecialize(f), @nospecialize(io::IO))
    buf = IOBuffer()
    ctx = IOContext(buf, io)
    f(ctx)
    s = String(take!(buf))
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
        Base.@__doc__ struct $(esc(name)){T <: NamedTuple} <: $NamedResult
            data::T
        end
        $(esc(name))(::Nothing) = nothing
        $(esc(name))(r::$NamedResult) = $(esc(name))($data(r))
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

# Keep small nonzero components in diagnostic previews, even near a singularity.
_preview_number(z, digits) = string(z)
_preview_number(z::AbstractFloat, digits) = string(round(z; sigdigits = digits))
function _preview_number(z::Complex, digits)
    a, b = reim(z)
    iszero(b) && return _preview_number(a, digits)
    iszero(a) && return _preview_number(b, digits) * "im"
    return string(_preview_number(a, digits), b < 0 ? " - " : " + ", _preview_number(abs(b), digits), "im")
end

# Fit whole coordinates on one line. Count the prefix in the available width.
Base.@nospecializeinfer @noinline function _point_preview(
        @nospecialize(io::IO), @nospecialize(x::AbstractVector);
        prefix = "", suffix = "", digits::Int = 7, maxlen::Int = 3
    )
    width = displaysize(io)[2]
    items = [_preview_number(z, digits) for z in Iterators.take(x, maxlen)]
    while true
        omitted = length(x) - length(items)
        tail = omitted == 0 ? "" : (isempty(items) ? "" : ", ") * "… $omitted more"
        line = string(prefix, "[", join(items, ", "), tail, "]", suffix)
        textwidth(line) <= width && return line
        isempty(items) && break
        pop!(items)
    end
    textwidth(prefix) + 3 + textwidth(suffix) <= width && return prefix * "[…]" * suffix
    return width >= 3 ? "[…]" : "…"
end

Base.@nospecializeinfer @noinline function _print_coordinates(
        @nospecialize(io::IO), @nospecialize(label), @nospecialize(x), @nospecialize(accessor)
    )
    n = length(x)
    prefix = " • $label → "
    if n <= 3
        preview = _point_preview(io, x; prefix)
        if !occursin('…', preview)
            println(io, preview)
            return
        end
    end
    println(io, prefix, _count_string(n, "coordinate"))
    for (i, z) in enumerate(Iterators.take(x, 3))
        println(io, "   ", i, "   ", _preview_number(z, 7))
    end
    return if n > 3
        println(io, "   …   ", n - 3, " more")
        println(io, "   Use ", accessor, " for all coordinates.")
    end
end

# Up to `max` points, one per line, then "⋮ (n more)".
Base.@nospecializeinfer @noinline function _print_points(
        @nospecialize(io::IO), @nospecialize(xs);
        indent = "   ", max::Int = 5, digits::Int = 4, maxlen::Int = 6
    )
    for x in Iterators.take(xs, max)
        println(io, _point_preview(io, x; prefix = indent, digits, maxlen))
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

# Clean unexported module API (no `_` prefixes across module boundaries)
const plural = _plural
const header = _print_header
const warning = _print_warning
const warnln = _println_warning
const fieldname = _print_fieldname
const field = _print_field
const steps = _print_steps
const fieldnames_block = _print_fieldnames
const box_table = _box_table
const label_value_lines = _label_value_lines
const block = _print_block
const data = _data
const count_string = _count_string
const size_string = _size_string
const point_string = _point_string
const preview_number = _preview_number
const point_preview = _point_preview
const print_coordinates = _print_coordinates
const print_points = _print_points
const short_list = _short_list
const num = _num

end # module Printing
