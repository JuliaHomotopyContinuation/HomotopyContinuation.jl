# Homotopies

Homotopies ([`AbstractHomotopy`](@ref)) are at the heart of homotopy continuation.
A homotopy is a parameterized family ``H(x,t)`` of polynomial systems.
By convention, homotopies are tracked from ``t=1`` to ``t=0``, i.e., ``H(x,1)`` is considered
the *start system* and ``H(x,0)`` is the *target system*.

```@docs
AbstractHomotopy
```
Use a [`Homotopy`](@ref) to formulate your problem symbolically.
[`fixed`](@ref) prepares it for numerical evaluation.
It replaces both `CompiledHomotopy` and `MixedHomotopy` from v2.

```@docs
InterpretedHomotopy
```

Below you can find a list of all pre-defined homotopies. Additionally the following
higher level constructors are exported.

```@docs
parameter_homotopy
linear_subspace_homotopy
set_subspaces!
```

## AffineChartHomotopy
```@docs
AffineChartHomotopy
```

See also [`on_affine_chart`](@ref).

## CoefficientHomotopy
```@docs
CoefficientHomotopy
```

## FixedParameterHomotopy
```@docs
FixedParameterHomotopy
```

See also [`fix_parameters`](@ref).

## ExtrinsicSubspaceHomotopy
```@docs
ExtrinsicSubspaceHomotopy
```

## IntrinsicSubspaceHomotopy
```@docs
IntrinsicSubspaceHomotopy
```

## IntrinsicSubspaceProjectiveHomotopy
```@docs
IntrinsicSubspaceProjectiveHomotopy
```

## ParameterHomotopy
```@docs
ParameterHomotopy
LinearPath
ArcPath
GeometricPath
start_parameters!
target_parameters!
```

## StraightLineHomotopy
```@docs
StraightLineHomotopy
```
