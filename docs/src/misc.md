# Miscellaneous

## Storing solutions and parameters

The text format is the same as in v2. The first line gives the number of
solutions or the number of parameters. A blank line follows the count.
Each coordinate has two columns, real part first and imaginary part second.
Separate solutions with a blank line. Use a single block for parameters.

Both readers accept a filename, an open stream or a vector of bytes.
They leave an open stream open. If both entries on a line are machine
integers, the reader keeps them as integers. It reads decimal values as
`Float64`. Keep the original data if you need more precision.

```@docs
write_solutions
read_solutions
write_parameters
read_parameters
```

```@example
using HomotopyContinuation #hide
mktempdir() do dir
    s = joinpath(dir, "solutions.txt")
    p = joinpath(dir, "parameters.txt")
    write_solutions(s, [[1, 1], [-1, 2]])
    write_parameters(p, [2.0, -3.2 + 2im])
    @assert read_solutions(s) == [[1, 1], [-1, 2]] #hide
    @assert read_parameters(p) == [2.0, -3.2 + 2im] #hide
    read_solutions(s), read_parameters(p)
end
```

## Newton's method

```@docs
newton
NewtonResult
NewtonCache
```

Use [`is_success`](@ref) to check whether the iteration converged.
The method checks the residual and the correction in each coordinate.
Use one cache per task when you refine several points at the same time.

```@example
using HomotopyContinuation #hide
@var x
F = System([x^2 - 2])
cache = NewtonCache(F)
r = newton(F, [1.4], nothing, InfNorm(), cache)
@assert is_success(r) && only(solution(r)) ≈ sqrt(2) #hide
solution(r)
```

## Norms

```@docs
AbstractNorm
InfNorm
EuclideanNorm
WeightedNorm
distance
norm
update!
```

Use `norm(u, N)` to compute the norm of `u`. Use [`init!`](@ref) to
initialize the weights of a weighted norm.

## Unique points, group actions and multiplicities

```@docs
UniquePoints
search_in_radius
add!
multiplicities
unique_points
```

The package exports `UniquePoints`, `add!` and `search_in_radius` directly.
If another package exports the same name, qualify it with
`HomotopyContinuation`. The constructor uses its arguments to determine
the point and label types. Use `add!` to insert the first point.

```@example
using HomotopyContinuation
points = UniquePoints([0.0, 0.0], 1)
label, inserted = add!(points, [2.0, 3.0], 7)
@assert inserted && label == 7 #hide
match_label = search_in_radius(points, [2.01, 3.0], 0.02)
@assert match_label == 7 #hide
match_label #hide
```

To compare points up to a permutation, specify the group action.

```@example
using HomotopyContinuation #hide
X = [[1, 2, 3, 4], [2, 1, 3, 4], [1, 2, 4, 3], [2, 1, 4, 3]]
permutation(x) = [x[2], x[1], x[3], x[4]]
m = multiplicities(X; group_action = permutation)
@assert m == [[1, 2], [3, 4]] #hide
m #hide
```

## Debugging

```@docs
path_info
PathInfo
path_table
```
