# Systems

Systems ([`AbstractSystem`](@ref)) are the basic building blocks of homotopies.

```@docs
AbstractSystem
```

Use a [`System`](@ref) to formulate a problem symbolically.
Use [`fixed`](@ref) to prepare it for fast numerical evaluation.
Version 3 uses an [`InterpretedSystem`](@ref) for this step.
Replace `CompiledSystem` and `MixedSystem` with `fixed` and remove
`set_default_compile` from v2 scripts. The deprecated `compile` keyword
on `fixed` and `solve` accepts v2 settings. Each setting uses the interpreter.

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

Load `SemialgebraicSets` before you construct the solver.
For an overdetermined system, the solver can track a square combination
of the original equations. A root of this square system can fail the
original equations. The solver excludes these excess solutions by default.

As in v2, use `SemialgebraicSetsHCSolver(; excess_residual_tol = tol)`
to accept approximate real points. The maximum absolute residual in the
original equations must be at most `tol`. Set `real_atol` and `real_rtol`
to control the test for real coordinates. This option gives no certificate
of an exact root. An uncertain path still prevents a complete result.

```@docs
semialgebraic_solver
SemialgebraicSetsHCSolver
```
