# Linear subspaces

An affine linear subspace L of ℂⁿ has two descriptions.

* **Extrinsic:** L = {x | Ax = b}
* **Intrinsic:** L = {u₀ + Yv | v ∈ ℂᵏ}

A `LinearSubspace` stores both. The rows of A and the columns of Y are
orthonormal, so A can differ from the matrix in the constructor. The
subspace is the same.

```julia
using HomotopyContinuation
L = LinearSubspace([1 0 3; 2 1 3], [5, -2])
dim(L), codim(L), ambient_dim(L)      # (1, 2, 3)

x = coord_change(L, Intrinsic, Extrinsic, [0.5])
[1 0 3; 2 1 3] * x                    # [5, -2]
L(x)                                  # the residual A * x - b, near zero
L([0.5], Intrinsic)                   # the point u₀ + Y * [0.5], the same as x
coord_change(L, Extrinsic, Intrinsic, x)   # [0.5]
```

## Constructors

| Constructor | Result |
|---|---|
| `LinearSubspace(A, b)` | {x \| Ax = b}. The rows of A must be linearly independent. Without b the subspace contains the origin. |
| `intrinsic_subspace(Y, u0)` | {u₀ + Yv}. The columns of Y must be linearly independent. |
| `rand_subspace(n; dim)` or `rand_subspace(n; codim)` | A random subspace of ℂⁿ. Set `real = true` for real coefficients and `affine = false` for a subspace through the origin. |
| `rand_subspace(x; dim)` | A random subspace through the point x. |
| `L × K` | The product {(x, y) \| x ∈ L, y ∈ K}. |
| `intersect(L, K)` | The intersection, or `nothing` if it is empty. |
| `F ∩ L` | The system with the equations of the system F and of L. |
| `translate(L, δ)` | The parallel subspace with b + δ. With `ambient = true`, the subspace L + δ. |

## Products

Type `×` as `\times` followed by the tab key. The first coordinates of
`L × K` belong to L and the last ones to K. The dimensions add up.

```julia
L = LinearSubspace([1 1], [2])                # a line in ℂ²
K = LinearSubspace([1 0 0; 0 1 1], [3, 4])    # a line in ℂ³
M = L × K
dim(M), codim(M), ambient_dim(M)              # (2, 3, 5)
```

A product is a special slice for a variety in a product of spaces. The
number of points on it is one of the multidegrees of the variety.

```julia
@var x[1:2] y[1:2]
F = System([x[1]^2 + x[2]^2 - 1, y[1]^3 + y[2]^3 - 1], [x; y])
S = rand_subspace(2; dim = 1) × rand_subspace(2; dim = 1)
R = solve(F; target_subspace = S)
nsolutions(R)                                 # 2 * 3 = 6
```

The product of more than two subspaces is `L₁ × L₂ × L₃`.

`×` is also the cross product of vectors in `LinearAlgebra`. Both packages
export the same function, so `using LinearAlgebra` causes no conflict.

## Coordinates and information

| Function | Result |
|---|---|
| `dim(L)`, `codim(L)`, `ambient_dim(L)` | The dimensions |
| `is_linear(L)` | `true` if L contains the origin |
| `extrinsic(L)` and `intrinsic(L)` | The two descriptions. They unpack as `A, b = extrinsic(L)` and `Y, u0 = intrinsic(L)`. |
| `coord_change(L, from, to, x)` | Change between the coordinates `Extrinsic` and `Intrinsic` |
| `L(x)` and `L(v, Intrinsic)` | The residual A * x - b, and the point u₀ + Y * v |
| `L == K` | `true` if both store the same equations. Different equations can describe the same subspace. Then `geodesic_distance(L, K)` is near zero. |
| `copy(L)` | A copy that shares no data with L |
| `geodesic(L, K)` | The geodesic γ with γ(0) = L and γ(1) = K |
| `geodesic_distance(L, K)` | Its length |

## Slices of witness sets

A witness set for a component of dimension d uses a subspace of codimension d.

```julia
@var x y
W = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1)
linear_subspace(W)
L = LinearSubspace([1 -1], [0])
move_slice(W, L)                              # the two points on x = y
witness_set(W.system, L)                      # the same points, without W
```

For a pseudo-witness set, `linear_subspace(PW)` is the slice M of the image.
The complete slice of the source is π⁻¹(M) ∩ N with the fiber slice N. This
is not the product M × N in general. See
[operations on images](geometry.md#operations-on-images).
