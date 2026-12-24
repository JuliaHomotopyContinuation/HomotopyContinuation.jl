export write_solutions, read_solutions, write_parameters, read_parameters

# v2 text files have a count on line one. Each subsequent block has one
# coordinate per line. The two columns contain its real and imaginary parts.
function _write_points(filename, count, points)
    open(filename, "w") do io
        println(io, count)
        for point in points
            println(io)
            for x in point
                z = ComplexF64(x)
                println(io, real(z), ' ', imag(z))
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
    _write_points(filename, length(points), points)
end
write_solutions(filename, R::Result) = write_solutions(filename, solutions(R))
"""
    write_parameters(filename, p)

Write the parameters `p` to a text file. Use [`read_parameters`](@ref) to read it.
"""
write_parameters(filename, p::AbstractVector{<:Number}) = _write_points(filename, length(p), (p,))

function _read_points(filename)
    open(filename) do io
        n = parse(Int, strip(readline(io)))
        n >= 0 || throw(ArgumentError("negative count"))
        points = Vector{ComplexF64}[]
        point = ComplexF64[]
        for line in eachline(io)
            parts = split(line)
            if isempty(parts)
                isempty(point) || push!(points, point)
                point = ComplexF64[]
            else
                length(parts) == 2 || throw(ArgumentError("expected two numeric columns"))
                push!(point, complex(parse(Float64, parts[1]), parse(Float64, parts[2])))
            end
        end
        isempty(point) || push!(points, point)
        n, points
    end
end

"""
    read_solutions(filename)

Read the solutions from a file of [`write_solutions`](@ref).
"""
function read_solutions(filename)
    n, points = _read_points(filename)
    n == length(points) || throw(ArgumentError("incorrect solution count"))
    all(x -> length(x) == length(first(points)), points) ||
        throw(DimensionMismatch("inconsistent point dimensions"))
    points
end
"""
    read_parameters(filename)

Read the parameters from a file of [`write_parameters`](@ref).
"""
function read_parameters(filename)
    n, points = _read_points(filename)
    p = reduce(vcat, points; init = ComplexF64[])
    n == length(p) || throw(ArgumentError("incorrect parameter count"))
    p
end

export save

"""Write a readable record of the certificate enclosures and duplicate classes."""
function save(path::AbstractString, result::CertificationResult)
    open(path, "w") do io
        println(io, result)
        for (c, cls) in zip(certificates(result), result.classes)
            println(io, "Endpoint ", c.index, "  Class ", cls, "  Precision ", c.precision)
            println(io, "Approximation ", c.solution)
            is_certified(c) || continue
            println(io, "Enclosure ", something(c.arb_enclosure, c.enclosure))
            println(io, "Uniqueness ", something(c.arb_uniqueness, c.uniqueness))
        end
        println(io, "Unresolved pairs ", result.undecided)
    end
end

save(path::AbstractString, result::IteratorCertificationResult) = save(path, result.result)
