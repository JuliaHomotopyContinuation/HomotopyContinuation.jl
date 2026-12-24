# Display helpers for review.jl and review.ipynb. The calculations use only the public API.
module ReviewSupport
using HomotopyContinuation, Printf

export demo_run, demo_progress, demo_section, demo_times, orbit_figure, force_figure

const times = Pair{String,Float64}[]
in_notebook() = isdefined(Main, :IJulia) && Main.IJulia.inited

function demo_section(title)
    in_notebook() && return
    println("\n", title, "\n", repeat("─", textwidth(title)))
end

function demo_run(label, f)
    flush(stdout)
    t = @elapsed value = f()
    push!(times, label => t)
    @printf("%s  ·  Total time %.2f s\n", label, t)
    value
end

function demo_times()
    println("Elapsed time including compilation\n")
    for (name, seconds) in times
        @printf("  %6.2f s   %s\n", seconds, name)
    end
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
    length(bytes)
end

function demo_progress()
    in_notebook() || return TerminalProgress()
    TerminalProgress(CellPanel(); live = true, color = false, interval = 0.35)
end

# Make standalone SVGs from the actual roots and the force sweep.
# Keep the numerical cells independent of plotting packages and GUI backends.
function figure(draw, dir, file, title, caption)
    buf = IOBuffer()
    println(buf, """<svg xmlns="http://www.w3.org/2000/svg" width="850" height="492"
        viewBox="0 0 850 492" role="img">
        <title>$title</title><desc>$caption</desc>
        <rect width="850" height="492" rx="14" fill="#f3f6f5"/>
        <g font-family="system-ui, sans-serif" fill="#142d37">
        <text x="34" y="46" font-size="24" font-weight="650">$title</text>
        <text x="34" y="73" font-size="14" fill="#405c65">$caption</text>""")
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
    nothing
end

# Bin the coordinates on a square grid. Use the same scale on both axes.
function orbit_figure(dir, points)
    fig = figure(dir, "periodic-points.svg", "Periodic points of the quadratic map",
        "Each position is the first coordinate of a solution. Brighter pixels contain more points.") do io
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
            println(io, """<path d="M$x $y0 v$w M$x0 $y h$w" stroke="#2c4b57" fill="none"/>
                <text x="$x" y="461" text-anchor="middle" font-size="12">$t</text>
                <text x="75" y="$(y + 4)" text-anchor="end" font-size="12">$t</text>""")
        end
        for (lo, hi, color) in [(1, 1, "#399891"), (2, 4, "#55d6bd"),
                                  (5, 15, "#b0f2d6"), (16, typemax(Int), "#ffdf89")]
            print(io, "<path stroke=\"$color\" stroke-width=\"1.35\" d=\"")
            for j in 1:w, i in 1:w
                lo <= bins[i,j] <= hi && print(io, "M", x0+i-1, " ", y0+j-1, "h1.25 ")
            end
            println(io, "\"/>")
        end
        println(io, """<text x="253" y="482" font-size="13" text-anchor="middle">Real part</text>
            <text transform="translate(49 272) rotate(-90)" text-anchor="middle" font-size="13">Imaginary part</text>
            <text x="470" y="146" font-size="13" fill="#436570" letter-spacing="2">POINTS</text>
            <text x="468" y="196" font-size="46" font-weight="650">$(length(points))</text>
            <text x="470" y="234" font-size="15">Maximum distance from zero</text>
            <text x="470" y="269" font-size="26" font-weight="600">$(@sprintf("%.5f", radius))</text>
            <text x="470" y="324" font-size="14">Points per pixel</text>""")
        for (i,(label,color)) in enumerate(zip(("1","2–4","5–15","16+"),
                ("#399891","#55d6bd","#b0f2d6","#ffdf89")))
            x = 470 + (i-1)*80
            println(io, """<rect x="$x" y="338" width="76" height="14" fill="$color"/>
                <text x="$x" y="374" font-size="13">$label</text>""")
        end
    end
    fig
end

function force_figure(dir, rows)
    # Focus on the transition. The table also includes the two more distant loads.
    window = filter(r -> 0.30 <= r.force <= 0.39, rows)
    figure(dir, "spring-load.svg", "How many equilibria remain stable?",
        "Uniform force from 0.30 to 0.39. The vertical scale is logarithmic. Lines join the sampled loads.") do io
        X(p) = round(Int, 94 + 690 * (p - 0.30) / 0.09)
        Y(n) = round(Int, 403 - 52 * log10(n))
        for t in 0:5
            y = Y(10^t)
            println(io, """<path d="M94 $y H784" stroke="#d4dfdf"/>
                <text x="81" y="$(y+4)" text-anchor="end" font-size="12">$(10^t)</text>""")
        end
        for t in 30:39
            println(io, """<text x="$(X(t/100))" y="430" text-anchor="middle" font-size="12">0.$t</text>""")
        end
        for (field, label, color, x) in [(:real,"Real roots","#006b7c",94),
                                          (:stable,"Stable equilibria","#bb4b19",232)]
            xy = [(X(r.force),Y(getproperty(r, field))) for r in window]
            polyline = join(("$x,$y" for (x,y) in xy), " ")
            println(io, """<circle cx="$x" cy="111" r="5" fill="$color"/>
                <text x="$(x+12)" y="116" font-size="14">$label</text>
                <polyline points="$polyline" stroke="$color" stroke-width="2.5" fill="none"/>""")
            for (px,py) in xy
                radius = field === :real ? 6 : 4
                println(io, """<circle cx="$px" cy="$py" r="$radius" fill="$color" stroke="white"/>""")
            end
        end
        println(io, """<text x="439" y="467" font-size="14" text-anchor="middle">Force per spring</text>""")
    end
end
end
