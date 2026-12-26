# Display helpers for review.jl and review.ipynb. The calculations use only the public API.
module ReviewSupport
using HomotopyContinuation, Printf

export demo_run, demo_progress, demo_section, demo_times, orbit_figure, force_figure, section_figure

const times = Pair{String, Float64}[]
in_notebook() = isdefined(Main, :IJulia) && Main.IJulia.inited

function demo_section(title)
    in_notebook() && return
    return println("\n", title, "\n", repeat("─", textwidth(title)))
end

function demo_run(label, f)
    flush(stdout)
    t = @elapsed value = f()
    push!(times, label => t)
    @printf("%s  ·  Total time %.2f s\n", label, t)
    return value
end

function demo_times()
    println("Elapsed time including compilation\n")
    for (name, seconds) in times
        @printf("  %6.2f s   %s\n", seconds, name)
    end
    return
end

# TerminalProgress writes a complete frame at each refresh. Jupyter has no
# cursor-up command. Replace this cell's previous frame and keep the last one.
# Use only in a cell with one progress display and no earlier output.
struct CellPanel <: IO end
Base.displaysize(::CellPanel) = (24, 96)
Base.flush(::CellPanel) = nothing
function Base.write(::CellPanel, bytes::Vector{UInt8})
    frame = replace(String(copy(bytes)), "\e[1A\r\e[2K" => "")
    Main.IJulia.clear_output(true)
    print(frame)
    flush(stdout)
    return length(bytes)
end

function demo_progress()
    in_notebook() || return TerminalProgress()
    return TerminalProgress(CellPanel(); live = true, color = false, interval = 0.35)
end

# Make standalone SVGs from the computed roots, the force sweep and the real sections.
# Keep the numerical cells independent of plotting packages and GUI backends.
function figure(draw, dir, file, title, caption)
    buf = IOBuffer()
    println(
        buf, """<svg xmlns="http://www.w3.org/2000/svg" width="850" height="492"
        viewBox="0 0 850 492" role="img">
        <title>$title</title><desc>$caption</desc>
        <rect width="850" height="492" rx="14" fill="#f3f6f5"/>
        <g font-family="system-ui, sans-serif" fill="#142d37">
        <text x="34" y="46" font-size="24" font-weight="650">$title</text>
        <text x="34" y="73" font-size="14" fill="#405c65">$caption</text>"""
    )
    draw(buf)
    println(buf, "</g></svg>")
    svg = String(take!(buf))
    path = joinpath(dir, file)
    write(path, svg)
    if in_notebook()
        display("image/svg+xml", svg)
    else
        println("Open ", path)
    end
    return nothing
end

# Bin the coordinates on a square grid. Use the same scale on both axes.
function orbit_figure(dir, points)
    fig = figure(
        dir, "periodic-points.svg", "Periodic points of the quadratic map",
        "Each position is the first coordinate of a solution. Brighter pixels contain more points."
    ) do io
        w, x0, y0 = 336, 85, 104
        radius = maximum(abs, points)
        limit = ceil(2radius) / 2
        pixel(z) = clamp(1 + floor(Int, (w - 1) * (z / limit + 1) / 2), 1, w)
        bins = zeros(Int, w, w)
        for z in points
            bins[pixel(real(z)), pixel(-imag(z))] += 1
        end
        println(io, """<rect x="$x0" y="$y0" width="$w" height="$w" rx="5" fill="#102d3a"/>""")
        for t in -1:1
            x, y = x0 + pixel(t), y0 + pixel(-t)
            println(
                io, """<path d="M$x $y0 v$w M$x0 $y h$w" stroke="#2c4b57" fill="none"/>
                <text x="$x" y="461" text-anchor="middle" font-size="12">$t</text>
                <text x="75" y="$(y + 4)" text-anchor="end" font-size="12">$t</text>"""
            )
        end
        for (lo, hi, color) in [
                (1, 1, "#399891"), (2, 4, "#55d6bd"),
                (5, 15, "#b0f2d6"), (16, typemax(Int), "#ffdf89"),
            ]
            print(io, "<path stroke=\"$color\" stroke-width=\"1.35\" d=\"")
            for j in 1:w, i in 1:w
                lo <= bins[i, j] <= hi && print(io, "M", x0 + i - 1, " ", y0 + j - 1, "h1.25 ")
            end
            println(io, "\"/>")
        end
        println(
            io, """<text x="253" y="482" font-size="13" text-anchor="middle">Real part</text>
            <text transform="translate(49 272) rotate(-90)" text-anchor="middle" font-size="13">Imaginary part</text>
            <text x="470" y="146" font-size="13" fill="#436570" letter-spacing="2">POINTS</text>
            <text x="468" y="196" font-size="46" font-weight="650">$(length(points))</text>
            <text x="470" y="234" font-size="15">Maximum distance from zero</text>
            <text x="470" y="269" font-size="26" font-weight="600">$(@sprintf("%.5f", radius))</text>
            <text x="470" y="324" font-size="14">Points per pixel</text>"""
        )
        for (i, (label, color)) in enumerate(
                zip(
                    ("1", "2–4", "5–15", "16+"),
                    ("#399891", "#55d6bd", "#b0f2d6", "#ffdf89")
                )
            )
            x = 470 + (i - 1) * 80
            println(
                io, """<rect x="$x" y="338" width="76" height="14" fill="$color"/>
                <text x="$x" y="374" font-size="13">$label</text>"""
            )
        end
    end
    return fig
end

function force_figure(dir, rows)
    # Focus on the transition. The table also includes the two more distant loads.
    window = filter(r -> 0.3 <= r.force <= 0.39, rows)
    return figure(
        dir, "spring-load.svg", "How many equilibria remain stable?",
        "Uniform force from 0.30 to 0.39. The vertical scale is logarithmic. Lines join the sampled loads."
    ) do io
        X(p) = round(Int, 94 + 690 * (p - 0.3) / 0.09)
        Y(n) = round(Int, 403 - 52 * log10(n))
        for t in 0:5
            y = Y(10^t)
            println(
                io, """<path d="M94 $y H784" stroke="#d4dfdf"/>
                <text x="81" y="$(y + 4)" text-anchor="end" font-size="12">$(10^t)</text>"""
            )
        end
        for t in 30:39
            println(io, """<text x="$(X(t / 100))" y="430" text-anchor="middle" font-size="12">0.$t</text>""")
        end
        for (field, label, color, x) in [
                (:real, "Real roots", "#006b7c", 94),
                (:stable, "Stable equilibria", "#bb4b19", 232),
            ]
            xy = [(X(r.force), Y(getproperty(r, field))) for r in window]
            polyline = join(("$x,$y" for (x, y) in xy), " ")
            println(
                io, """<circle cx="$x" cy="111" r="5" fill="$color"/>
                <text x="$(x + 12)" y="116" font-size="14">$label</text>
                <polyline points="$polyline" stroke="$color" stroke-width="2.5" fill="none"/>"""
            )
            for (px, py) in xy
                radius = field === :real ? 6 : 4
                println(io, """<circle cx="$px" cy="$py" r="$radius" fill="$color" stroke="white"/>""")
            end
        end
        println(io, """<text x="439" y="467" font-size="14" text-anchor="middle">Force per spring</text>""")
    end
end

# Two real sections of the same quadric. The curve at each height is a
# separate component. The eight isolated points come from the decomposition.
function section_figure(dir, points)
    return figure(
        dir, "components.svg", "One surface, two curves and eight isolated points",
        "Real sections at two heights. Both blue arcs belong to the same surface."
    ) do io
        println(
            io, """<path d="M66 109h32" stroke="#22648b" stroke-width="3"/>
            <text x="108" y="114" font-size="15">Surface section</text>
            <path d="M343 109h32" stroke="#ab461b" stroke-width="3" stroke-dasharray="6 3"/>
            <text x="385" y="114" font-size="15">Quartic curve</text>
            <circle cx="638" cy="109" r="6" fill="#00685e"/>
            <text x="652" y="114" font-size="15">Isolated point</text>"""
        )
        for (left, z) in ((80, 3), (483, 5))
            X(x) = left + 36 * (x + 2)
            Y(y) = 449 - 36 * (y + 2)
            println(
                io, """<text x="$(X(2))" y="148" font-size="17" text-anchor="middle" font-weight="600">z = $z</text>
                <rect x="$left" y="161" width="288" height="288" fill="white"/>"""
            )
            for t in -2:2:6
                color = iszero(t) ? "#829da0" : "#dce6e6"
                println(
                    io, """<path d="M$(X(t)) 161v288 M$left $(Y(t))h288" fill="none" stroke="$color"/>
                    <text x="$(X(t))" y="469" text-anchor="middle" font-size="13">$t</text>
                    <text x="$(left - 11)" y="$(Y(t) + 4)" text-anchor="end" font-size="13">$t</text>"""
                )
            end
            println(
                io, """<text x="$(X(6) + 17)" y="381" font-size="15">x</text>
                <text x="$(X(0) - 15)" y="151" font-size="15">y</text>"""
            )
            # Visible part of y = x + (z - 1)/x and y = x⁴ + x² - 1.
            a, b = sqrt(10 - z), sqrt((sqrt(29) - 1) / 2)
            for (xs, f, color, dash) in (
                    (range(3 - a, 3 + a; length = 240), x -> x + (z - 1) / x, "#22648b", "none"),
                    (range(-b, b; length = 240), x -> x^4 + x^2 - 1, "#ab461b", "6 3"),
                )
                xy = join((@sprintf("%.2f,%.2f", X(x), Y(f(x))) for x in xs), " ")
                println(io, """<polyline points="$xy" fill="none" stroke="$color" stroke-width="3" stroke-dasharray="$dash"/>""")
            end
            for v in points
                v[3] ≈ z || continue
                @printf(
                    io, """<circle cx="%.2f" cy="%.2f" r="6" fill="#00685e" stroke="white" stroke-width="1.5"/>""",
                    X(real(v[1])), Y(real(v[2]))
                )
            end
        end
    end
end
end
