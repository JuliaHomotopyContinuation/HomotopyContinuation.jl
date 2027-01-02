# Custom Jacobian factorizations

In every step of Newton's method a linear system with the Jacobian matrix must be solved. By default, this is done by an LU factorization. If the Jacobian matrices of
your system have a special structure, it is possible to provide your own factorization. This is available for square systems.

For this, one defines a type, called a tag, and two methods. The first method, `factorization_workspace`, allocates the memory for a tracker. The second method, `factorize_jacobian!`,
computes the factorization.

## Example

The following example uses the dense LU factorization from Julia for parameter homotopies.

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

It is also possible to use `Solver(H; options)`. For `solve` and `monodromy_solve` the tag can be given by
`tracker_options = (; factorization = DenseTag())`.

## The two methods

1. `factorization_workspace(tag, H, default)` is called once for every tracker. Here, `H` is the homotopy and `default` is the standard solver. The method
   returns `HomotopyContinuation.FactorizationWorkspace(tag, default, factors, data)`, where `data` is optional and can be used for additional memory. If it returns
   `nothing`, the standard solver is used. The decision must be the same for all copies of a homotopy.
   It is possible to reuse the memory of the standard solver. For example, if `default.block_schur` exists, it can be passed as `factors`.
2. `factorize_jacobian!(w, J)` gets the workspace `w` and the Jacobian matrix `J` of type `Matrix{ComplexF64}`. It returns the factorization, which must have the same type as
   `w.factors`. The matrix `J` must not be changed. If your algorithm works in place, copy `J` first. If the method returns `nothing`, or if
   `LinearAlgebra.issuccess(factors)` is `false`, the standard solver is used for this matrix.
   By default, `HomotopyContinuation.factorize!(w.factors, J)` is called.

For the factorization the following functions must be defined:

* `size(factors)`,
* `LinearAlgebra.issuccess(factors)`,
* `LinearAlgebra.ldiv!(x, factors, b)`,
* `LinearAlgebra.ldiv!(x, adjoint(factors), b)` or `HomotopyContinuation.ldiv_adjoint!(x, factors, b)`. This is used for estimating the condition number.

The result is written into `x`, and `b` must not be changed.

## Remarks

- Several trackers can run in parallel. Therefore, all memory must be stored in the workspace.
- The parameters of a tracker can change. If your factorization requires that some of the coefficients are equal, this must be checked for every matrix.
- Variables can be eliminated before the tracker is constructed. Use `tearing = :none`, if you need the original variables.
- With your own factorization the paths are tracked one after the other in every thread, instead of several at the same time.
- The factorization is not used for overdetermined systems, in extended precision, for certification, and when paths are tracked back to check them.
- If paths are tracked again, the same tag is used, unless the option `retrack` is given.
- If you change the implementation and use `checkpoints`, increase `checkpoint_revision`.
- For every new combination of types the tracker must be compiled. It is therefore better to store, e.g., dimensions as values and not as type parameters.

## Measuring the computation time

The following script compares the same dense solver with and without a tag. It should be run in a new process.

```sh
julia --project=. --startup-file=no benchmarks/factorization_dispatch.jl
```

It reports the time for the first call and the median of nine further runs. In the first part, every iteration consists of one factorization and two solves. The
second part measures the tracking of a path.

The next two commands measure the time for the first call of `solve`. In the second one, a tag is defined but not used.

```sh
julia --project=. --startup-file=no -t4 benchmarks/factorization_dispatch.jl default
julia --project=. --startup-file=no -t4 benchmarks/factorization_dispatch.jl unused
```
