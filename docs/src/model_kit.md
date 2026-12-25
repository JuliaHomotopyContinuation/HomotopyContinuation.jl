# ModelKit

ModelKit is the symbolic input and modeling language of HomotopyContinuation.jl.
It is designed such that you can easily create an efficient formulation of your problem.

## Expressions and Variables
```@docs
Expression
Variable
@var
@unique_var
variables
```

```@example
using HomotopyContinuation #hide
@var a b x[1:2] y[1:2, 1:3]
@assert x[1] == Variable(:x, 1) && y[2, 3] == Variable(:y, 2, 3) #hide
y
```

Use `@polyvar` to create variables from DynamicPolynomials. Supply
`variable_ordering` when the order in a polynomial vector matters.

```@example
using HomotopyContinuation #hide
@polyvar x y
R = solve([x - 1, y - 2]; variable_ordering = [y, x], seed = 17, show_progress = false)
@assert only(real_solutions(R)) ≈ [2, 1] #hide
real_solutions(R)
```

## Supported operations

`Expression`s support the usual arithmetic operations (`+`, `-`, `*` and `/`), powers `x^r` with a constant exponent  `r`, as well as the following elementary functions:

```@example
using HomotopyContinuation #hide
@var x #hide
sin(x)
cos(x)
tan(x)
asin(x)
acos(x)
sinh(x)
cosh(x)
tanh(x)
exp(x)
log(x)
sqrt(x)
nothing #hide
```

!!! note "Branch conventions"
    The multivalued complex functions `asin`, `acos`, `log` and `sqrt`, as well as non-integer powers, are evaluated using their [principal branches](https://en.wikipedia.org/wiki/Principal_value). For these functions to vary analytically during path tracking, the arguments must stay in the domain of the principal branch. In particular, arguments must not cross a branch cut or pass through a branch point.

## Methods
```@docs
coefficients
coeffs_as_dense_poly
degree
degrees
differentiate
Base.conj(::ModelKit.Symbolic)
dense_poly
evaluate
expand
exponents_coefficients
poly_from_exponents_coefficients
horner
nvariables
monomials
subs
rand_poly
to_dict
to_number
is_number
is_polynomial
is_homogeneous
get_num_den
```

### Coefficients of a dense polynomial

```@example
using HomotopyContinuation #hide
@var x[1:3]
f, c = dense_poly(x, 3; coeff_name = :c)
g = x[1]^3 + x[2]^3 + x[3]^3 - 1
gc = coeffs_as_dense_poly(g, x, 3)
@assert subs(f, c => gc) == g #hide
subs(f, c => gc)
```

## System

```@docs
System
jacobian
expressions
optimize
multi_degrees
nparameters
parameters
support_coefficients
variable_groups
homogenize
dehomogenize
```

The order of the variables specifies how to read a point. In this example
the first coordinate is the value of `y`.

```@example
using HomotopyContinuation #hide
@var x y a b
F = System([x^2 + a, y^2 + b]; variables = [y, x], parameters = [a, b])
@assert F([2, 3], [5, -2]) == [14, 2] #hide
F([2, 3], [5, -2])
```

Compute the Jacobian symbolically or evaluate it directly at a point.

```@example
using HomotopyContinuation #hide
@var x y
F = System([x^2 + 3y, (y*x+1)^3])
u = evaluate(F, [2, 3])
J = jacobian(F)
@assert u == [13, 343] #hide
@assert jacobian(F, [2, 3]) == evaluate(J, [x, y] => [2, 3]) == [4 3; 441 294] #hide
jacobian(F, [2, 3])
```

## Homotopy

```@docs
Homotopy
```

As for a system, use [`expressions`](@ref), [`nvariables`](@ref), [`variables`](@ref),
[`nparameters`](@ref) and [`parameters`](@ref) to inspect a homotopy.

```@example
using HomotopyContinuation #hide
@var x y t a b
H = Homotopy([x^2 + t*a, y^2 + t*b], [x, y], t, [a, b])
@assert H([2, 3], 1, [5, 2]) == [9, 11] #hide
H([2, 3], 1, [5, 2])
```

## Evaluation in extended precision

`evaluate!`, `evaluate_and_jacobian!` and `taylor!` of interpreted systems and
homotopies choose their arithmetic from the type of the *input*. If the variables or
parameters have type `HomotopyContinuation.ComplexDF64`, the computation uses double-double
arithmetic. The interpreter converts the results to the type of the output buffer.
It creates the extended-precision workspaces on the first call that needs them.

```@docs
evaluate!
evaluate_and_jacobian!
jacobian!
taylor!
TaylorVector
TruncatedTaylorSeries
vectors
interpreter
Interpreter
```

## Expression graphs

The following operations are available in the `ModelKit` module.

```@docs
ModelKit.Symbolic
ModelKit.DAGBuilder
ModelKit.let_var!
ModelKit.unique_variable
ModelKit.definitions
ModelKit.inline_defs
ModelKit.sub_system
ModelKit.exact_system
ModelKit.rationalize_literals
ModelKit.symbolic_gradient
ModelKit.symbolic_adjugate
ModelKit.symbolic_det
ModelKit.mahajan_vinay_det
ModelKit.dag_sum
ModelKit.dag_prod
ModelKit.dag_node_count
ModelKit.arena_stats
ModelKit.with_arena
```

### Structural analysis and elimination

```@docs
ModelKit.analyze_system
ModelKit.SystemAnalysis
ModelKit.tear
ModelKit.TornSystem
ModelKit.TornElimination
ModelKit.reconstruct
ModelKit.matroid_circuit_squaring
ModelKit.MatroidSquaring
ModelKit.deflate_system
```

### Directional derivatives

```@docs
ModelKit.DirectionalEvaluator
ModelKit.jvp!
ModelKit.vjp!
```
