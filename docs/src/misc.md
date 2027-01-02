# Miscellaneous

## Storing solutions and parameters

Solutions and parameters can be stored in a text file. The file starts with the number of solutions (resp. parameters). Then, every line contains the real and imaginary part of
one coordinate, and the solutions are separated by blank lines.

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

Use [`is_success`](@ref) to check whether Newton's method was successful.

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

The norm of a vector `u` is computed by `norm(u, N)`. The weights of a [`WeightedNorm`](@ref) are initialized with [`init!`](@ref).

## Unique points, group actions and multiplicities

```@docs
UniquePoints
search_in_radius
add!
multiplicities
unique_points
```

Note that the constructor of [`UniquePoints`](@ref) does not initialize the data structure with the point.

```@example
using HomotopyContinuation
points = UniquePoints([0.0, 0.0], 1)
label, inserted = add!(points, [2.0, 3.0], 7)
@assert inserted && label == 7 #hide
match_label = search_in_radius(points, [2.01, 3.0], 0.02)
@assert match_label == 7 #hide
match_label #hide
```

Points can also be compared up to a group action.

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
