export write_solutions, read_solutions, write_parameters, read_parameters

# The text files have a count on line one. Each subsequent block has one
# coordinate per line. The two columns contain its real and imaginary parts.
# Keep integer coordinates exact. Other numeric types (e.g. rationals) must
# have a decimal representation that the two-column reader can parse.
_file_number(x::Union{Integer, AbstractFloat}) = x
_file_number(x) = Float64(x)

function _write_points(filename, count, points)
    return open(filename, "w") do io
        println(io, count)
        # The file format requires the blank line even for zero solutions.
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
    write_solutions(filename, result::Result)

Stores the solutions as a plain text file onto disk.
The storage format is as follows. The first line indicates the number of solutions stored
followed by a blank line.
Then the solutions are stored where each solution is separated by a blank line.
Note that the solutions are *always* considered as complex numbers.
See [`read_solutions`](@ref) for reading the solution file back.

Note that this is the same file format as used in [Bertini](https://bertini.nd.edu).

## Example

```julia
julia> write_solutions("solutions.txt", [[1, 1], [-1, 2]])

shell> cat solutions.txt
2

1 0
1 0

-1 0
2 0

julia> read_solutions("solutions.txt")
2-element Vector{Vector{Complex{Int64}}}:
 [1 + 0im, 1 + 0im]
 [-1 + 0im, 2 + 0im]
```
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
    write_parameters(filename, parameters)

Stores the parameters as a plain text file onto disk.
The storage format is as follows. The first line indicates the number of parameter values
stored followed by a blank line. Then the parameter values are stored.
See [`read_parameters`](@ref) for reading the file back.

Note that this is the same file format as used in [Bertini](https://bertini.nd.edu).

## Example

```julia
julia> write_parameters("parameters.txt", [2.0, -3.2 + 2im])

shell> cat parameters.txt
2

2.0 0.0
-3.2 2.0

julia> read_parameters("parameters.txt")
2-element Vector{ComplexF64}:
  2.0 + 0.0im
 -3.2 + 2.0im
```
"""
write_parameters(filename, p::AbstractVector{<:Number}) = _write_points(filename, length(p), (p,))

function _read_file_number(s)
    # Some files contain Bool components literally, including those of im.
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

Read the solutions stored with [`write_solutions`](@ref). It is also possible to pass an open stream or a vector of bytes.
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

Read the parameters stored with [`write_parameters`](@ref). It is also possible to pass an open stream or a vector of bytes.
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

Store a text representation of the certification result `C` on disk. It contains a summary, the certificates, and, for every certified solution, the class of equal
solutions it belongs to. The last line is the number of pairs of solutions for which it could not be decided whether they are equal. Returns `filename`.

To store the solutions, use [`write_solutions`](@ref).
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
