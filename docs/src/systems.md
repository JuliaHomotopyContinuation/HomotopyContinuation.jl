# Systems

Systems ([`AbstractSystem`](@ref)) are the basic building blocks of homotopies.

```@docs
AbstractSystem
```

Use a [`System`](@ref) to formulate your problem symbolically. For numerical evaluation it is converted by [`fixed`](@ref) into an [`InterpretedSystem`](@ref).

```@docs
InterpretedSystem
fixed
```

## Interface

An [`AbstractSystem`](@ref) needs to implement the following methods:

```
Base.size(F::AbstractSystem)
ModelKit.variables(F::AbstractSystem)::Vector{Variable}
ModelKit.parameters(F::AbstractSystem) = Variable[]
ModelKit.variable_groups(::AbstractSystem)::Union{Nothing,Vector{Vector{Variable}}} = nothing
 # this has to work with x::Vector{Variable}
(F::AbstractSystem)(x, p = nothing)
 # this has to work with x::Vector{ComplexF64} and x::Vector{ComplexDF64}
evaluate!(u, F::AbstractSystem, x, p = nothing)
# this has only to work with x::Vector{ComplexF64}
evaluate_and_jacobian!(u, U, F::AbstractSystem, x, p = nothing)
```

If the system should be used in context of a parameter homotopy it is also necessary to
implement

```
taylor!(u, ::Val{1}, F::AbstractSystem, x, p::TaylorVector{2})
```

If several threads are used, every thread gets its own copy of the system by `deepcopy`. If this is not possible for your system, define a method for
`HomotopyContinuation.worker_system` or use `threading = false`.

## AffineChartSystem
```@docs
AffineChartSystem
on_affine_chart
```

## CompositionSystem
```@docs
CompositionSystem
compose
```

```@example
using HomotopyContinuation #hide
@var a b c x y z
g = System([a*b*c])
f = System([x+y, y+z, x+z])
@assert only(compose(g, f)([1, 2, 3])) == 60 #hide
(g ∘ f)([x, y, z])
```

## FixedParameterSystem
```@docs
FixedParameterSystem
fix_parameters
```

## RandomizedSystem
```@docs
RandomizedSystem
```

## Slices

```@docs
slice
SlicedSystem
Base.intersect(::Union{System,InterpretedSystem}, ::LinearSubspace)
```

## Real Systems
```@docs
is_real
```

## Systems from SemialgebraicSets

We provide a solver for the package [SemialgebraicSets.jl](https://github.com/JuliaAlgebra/SemialgebraicSets.jl). This requires to load `SemialgebraicSets`.

```@docs
semialgebraic_solver
SemialgebraicSetsHCSolver
```
