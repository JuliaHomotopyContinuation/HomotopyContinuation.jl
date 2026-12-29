export write_solutions, read_solutions, write_parameters, read_parameters

# v2 text files have a count on line one. Each subsequent block has one
# coordinate per line. The two columns contain its real and imaginary parts.
# Keep integer coordinates exact. Other numeric types (e.g. rationals) must
# have a decimal representation that the two-column reader can parse.
_file_number(x::Union{Integer, AbstractFloat}) = x
_file_number(x) = Float64(x)

function _write_points(filename, count, points)
    return open(filename, "w") do io
        println(io, count)
        # The release reader expects the blank line even for zero solutions.
        isempty(points) && println(io)
        for point in points
            println(io)
            for x in point
                println(io, _file_number(real(x)), ' ', _file_number(imag(x)))
            end
        end
    end
end

"""
    write_solutions(filename, solutions)
    write_solutions(filename, R)

Write solutions to a text file. The first line is the number of solutions. Each coordinate has its own
line with the real and the imaginary part. An empty line separates the solutions. Use
[`read_solutions`](@ref) to read the file.
"""
function write_solutions(filename, points::AbstractVector{<:AbstractVector{<:Number}})
    if !isempty(points)
        n = length(first(points))
        n > 0 && all(x -> length(x) == n, points) ||
            throw(DimensionMismatch("expected points of equal positive dimension"))
    end
    return _write_points(filename, length(points), points)
end
write_solutions(filename, R::Result) = write_solutions(filename, solutions(R))
"""
    write_parameters(filename, p)

Write the parameters `p` to a text file. Use [`read_parameters`](@ref) to read it.
"""
write_parameters(filename, p::AbstractVector{<:Number}) = _write_points(filename, length(p), (p,))

function _read_file_number(s)
    # The v2 writer prints Bool components literally, including those of im.
    s == "true" && return 1
    s == "false" && return 0
    n = tryparse(Int, s)
    return isnothing(n) ? parse(Float64, s) : n
end

function _read_coordinate(line)
    parts = split(line)
    length(parts) == 2 || throw(ArgumentError("expected two numeric columns"))
    return complex(_read_file_number(parts[1]), _read_file_number(parts[2]))
end

_read_points(filename) = open(_read_points, filename)
_read_points(bytes::AbstractVector{UInt8}) = _read_points(IOBuffer(bytes))
function _read_points(io::IO)
    header = strip(readline(io))
    n = tryparse(Int, header)
    if n === nothing
        count = parse(Float64, header)
        isinteger(count) && 0 <= count <= typemax(Int) || throw(ArgumentError("invalid count"))
        n = Int(count)
    end
    n >= 0 || throw(ArgumentError("negative count"))
    points = Vector{<:Complex}[]
    lines = String[]
    for line in eachline(io)
        if !isempty(strip(line))
            push!(lines, line)
        elseif !isempty(lines)
            push!(points, map(_read_coordinate, lines))
            empty!(lines)
        end
    end
    isempty(lines) || push!(points, map(_read_coordinate, lines))
    # Infer a concrete element type for uniform files without converting
    # integers to floating point when the file contains both kinds of point.
    return n, isempty(points) ? Vector{ComplexF64}[] : map(identity, points)
end

"""
    read_solutions(filename)

Read the solutions from a file, an open stream or a byte vector in the format of [`write_solutions`](@ref).
"""
function read_solutions(filename)
    n, points = _read_points(filename)
    n == length(points) || throw(ArgumentError("incorrect solution count"))
    all(x -> length(x) == length(first(points)), points) ||
        throw(DimensionMismatch("inconsistent point dimensions"))
    return points
end
"""
    read_parameters(filename)

Read the parameters from a file, an open stream or a byte vector in the format of [`write_parameters`](@ref).
"""
function read_parameters(filename)
    n, points = _read_points(filename)
    p = isempty(points) ? ComplexF64[] : collect(Iterators.flatten(points))
    n == length(p) || throw(ArgumentError("incorrect parameter count"))
    return p
end

export save

"""
    save(filename, C::CertificationResult)
    save(filename, C::IteratorCertificationResult)

Write a text report with the v2 summary and certificate sections. Return
`filename`. The final section lists the v3 classes and unresolved pairs.
Only certified endpoints have a class. A disk is shown as its center and
radius. The report is for inspection. Use [`write_solutions`](@ref) to
store coordinates for [`read_solutions`](@ref).
"""
function save(filename, result::CertificationResult)
    open(filename, "w") do io
        println(io, "## Summary")
        show(io, MIME"text/plain"(), result)
        println(io, "\n\n## Certificates")
        for c in certificates(result)
            Certification.write_certificate(io, c)
            println(io)
        end
        println(io, "\n## Classes")
        for (c, cls) in zip(certificates(result), result.classes)
            is_certified(c) || continue
            println(io, "Endpoint ", c.index, "  Class ", cls)
            println(io, "Approximation ", c.solution)
        end
        println(io, "Unresolved pairs ", result.undecided)
    end
    return filename
end

save(filename, result::IteratorCertificationResult) = save(filename, result.result)
