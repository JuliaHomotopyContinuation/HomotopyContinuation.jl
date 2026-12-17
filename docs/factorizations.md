# Custom Jacobian factorizations

Use a tag to select a factorization for square systems. Define a method
for the tag to allocate storage. Define a method for the tagged workspace
to factor each Jacobian. Julia uses multiple dispatch for both operations.

## Example

This example uses Julia's dense LU for parameter homotopies. Each tracker
reuses a matrix. Julia's `lu!` still allocates a pivot vector.

```julia
using HomotopyContinuation, LinearAlgebra

struct DenseTag end

function HomotopyContinuation.factorization_workspace(tag::DenseTag, H, default)
    H isa ParameterHomotopy || return nothing
    A = zeros(ComplexF64, size(H))
    factors = lu!(A; check = false)
    HomotopyContinuation.FactorizationWorkspace(tag, default, factors, A)
end

function HomotopyContinuation.factorize_jacobian!(w::HomotopyContinuation.FactorizationWorkspace{DenseTag}, J)
    lu!(copyto!(w.data, J); check = false)
end

@var x y a b
F = System([x^2 - a, y^2 - b], [x, y], [a, b])
H = ParameterHomotopy(F, [1, 1], [4, 9])
options = TrackerOptions(factorization = DenseTag())

result = track(Tracker(H; options), [1, 1])
@assert is_success(result) && result.x ≈ [2, 3]

starts = [[u, v] for u in (-1, 1) for v in (-1, 1)]
R = solve(H, starts; options, workers = 2)
@assert length(solutions(R)) == 4

M = monodromy_solve(F, [1, 1], [1, 1]; options, workers = 2,
    graph = :petal, expected = 4, seed = 41)
@assert nsolutions(M) == 4
```

The reusable `Solver(H; options)` also accepts these options.
For the compatibility interface, use
`tracker_options = (; factorization = DenseTag())` on `solve` or
`monodromy_solve`.

## Workspace and matrix operations

1. HomotopyContinuation calls `factorization_workspace(tag, H, default)` once per square
   tracker. Check the actual homotopy `H` and its standard solver `default`.
   Return `nothing` to keep the standard solver and any available SIMD
   batch tracking. Use the same selection for every copy of a homotopy.
2. Return `HomotopyContinuation.FactorizationWorkspace(tag, default, factors, data)`
   for a custom solver. The optional fourth argument holds scratch data.
   You can reuse the storage of a standard solver. For example, if
   `default.block_schur` exists, you can pass it as `factors` and supply
   a custom factorization method that fills the same blocks.
3. HomotopyContinuation passes the workspace and a read-only `Matrix{ComplexF64}` to
   `factorize_jacobian!`. Return factors of the same type as `w.factors`.
   HomotopyContinuation stores the result in `w.factors` for the Newton correction and
   subsequent Taylor solves. The default method calls
   `HomotopyContinuation.factorize!(w.factors, J)`.
4. Return `nothing` to use the standard solver for one matrix. HomotopyContinuation also
   retries the original matrix if `LinearAlgebra.issuccess(factors)`
   returns `false`. Exceptions from your code propagate to the caller.
   If your method changes a matrix in place, copy `J` first.

The factors must support `size(factors)`, `LinearAlgebra.issuccess(factors)`
and `LinearAlgebra.ldiv!(x, factors, b)`. The condition estimator solves
with the conjugate transpose. Provide
`LinearAlgebra.ldiv!(x, adjoint(factors), b)` or
`HomotopyContinuation.ldiv_adjoint!(x, factors, b)`. Each solve must write the result
into `x` and preserve `b`.

## Scope and performance

- Keep mutable storage in each workspace. Workers can run in parallel.
  A tracker can receive new parameter values.
- Check the equation structure and variable order before you use a
  special formula. Reuse of factors across blocks requires equal
  coefficients. Equal sparsity patterns alone are insufficient.
  Check any conditions that can change for each matrix.
- HomotopyContinuation can eliminate variables or change coordinates before it builds
  the tracker. Use `tearing = :none` if you need the original variables.
- A custom workspace uses scalar path tracking on each worker. The SIMD
  kernels have their own linear solvers. Rectangular systems keep the QR
  solver and its residual check. Extended-precision Jacobians, certification
  and independent reverse checks keep their standard solvers.
- Automatic retries inherit the tag. Explicit `retrack` options select
  their own methods. Increase `checkpoint_revision` when you change
  the implementation of a tag.
- Each new combination of tag, factors and scratch data types can require
  compilation of tracking code. Reuse the same types across dimensions.
  Store dimensions and index sets as data in the workspace.

## Measure the cost of a tag

Run `julia --project=. --startup-file=no benchmarks/factorization_dispatch.jl`
in a new process. The benchmark uses the same dense solver with and without
a tag. It reports the first call and the median of nine warm runs. Each
kernel iteration factors one matrix and does two solves with the same vector.
The path measurement includes the complete tracking loop.

To check the first standard solve, run these commands in separate processes
after package precompilation. The second process defines both extension
methods. Both processes select the standard solver.

```sh
julia --project=. --startup-file=no -t4 benchmarks/factorization_dispatch.jl default
julia --project=. --startup-file=no -t4 benchmarks/factorization_dispatch.jl unused
```
