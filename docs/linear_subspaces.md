# Linear subspaces

An (affine) linear subspace $L\subset\mathbb C^n$ can be represented in two ways:

* in *extrinsic* coordinates, $L = \{x \mid Ax = b\}$,
* in *intrinsic* coordinates, $L = \{Yv+u_0 \mid v \in \mathbb C^k\}$.

A `LinearSubspace` stores both representations. Here, the rows of $A$ and the columns of $Y$ are
orthonormal. Therefore, $A$ can be different from the matrix in the constructor, but the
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

The following functions construct a linear subspace.

| Constructor | Result |
|---|---|
| `LinearSubspace(A, b)` | The subspace $\{x \mid Ax = b\}$. The rows of $A$ must be linearly independent. Without `b` the subspace contains the origin. |
| `intrinsic_subspace(Y, u0)` | The subspace $\{Yv+u_0\}$. The columns of $Y$ must be linearly independent. |
| `rand_subspace(n; dim)` or `rand_subspace(n; codim)` | A random subspace of $\mathbb C^n$. Use `real = true` for real coefficients and `affine = false` for a subspace through the origin. |
| `rand_subspace(x; dim)` | A random subspace through the point `x`. |
| `L × K` | The product $\{(x, y) \mid x \in L, y \in K\}$. |
| `intersect(L, K)` | The intersection, or `nothing` if it is empty. |
| `F ∩ L` | The system consisting of the equations of the system `F` and of `L`. |
| `translate(L, δ)` | The parallel subspace $\{x \mid Ax = b+\delta\}$. For `ambient = true`, this is the subspace $L + \delta$. |

## Products

The symbol `×` is obtained by typing `\times` and then the tab key. The first coordinates of
`L × K` belong to `L` and the last ones to `K`. The dimension of the product is the sum of the dimensions.

```julia
L = LinearSubspace([1 1], [2])                # a line in ℂ²
K = LinearSubspace([1 0 0; 0 1 1], [3, 4])    # a line in ℂ³
M = L × K
dim(M), codim(M), ambient_dim(M)              # (2, 3, 5)
```

Products of linear subspaces are useful for studying varieties in a product of spaces. The number of points in the intersection
is one of the multidegrees of the variety. For example, here we intersect the product of a conic and a cubic curve with the product of two lines. This gives $2\cdot 3=6$ points.

```julia
@var x[1:2] y[1:2]
F = System([x[1]^2 + x[2]^2 - 1, y[1]^3 + y[2]^3 - 1], [x; y])
S = rand_subspace(2; dim = 1) × rand_subspace(2; dim = 1)
R = solve(F; target_subspace = S)
nsolutions(R)                                 # 2 * 3 = 6
```

It is also possible to take products of more than two subspaces, for instance `L₁ × L₂ × L₃`.
Note that `×` is the same function as in `LinearAlgebra`, where it is the cross product of vectors. Both packages can be used together.

## Coordinates and information

To obtain information about a linear subspace the following functions are provided.

| Function | Result |
|---|---|
| `dim(L)`, `codim(L)`, `ambient_dim(L)` | The dimension, the codimension and the dimension of the ambient space. |
| `is_linear(L)` | `true` if `L` contains the origin. |
| `extrinsic(L)` and `intrinsic(L)` | The two representations. It is possible to write `A, b = extrinsic(L)` and `Y, u0 = intrinsic(L)`. |
| `coord_change(L, from, to, x)` | Change between the coordinates `Extrinsic` and `Intrinsic`. |
| `L(x)` and `L(v, Intrinsic)` | The vector $Ax - b$ and the point $Yv+u_0$. |
| `L == K` | `true` if both have the same equations. Note that different equations can define the same subspace. In this case, `geodesic_distance(L, K)` is close to zero. |
| `copy(L)` | A copy of `L`. |
| `geodesic(L, K)` | The geodesic $\gamma$ with $\gamma(0) = L$ and $\gamma(1) = K$. |
| `geodesic_distance(L, K)` | The length of this geodesic. |

## Linear subspaces of witness sets

The witness set of a variety of dimension $d$ contains a linear subspace of codimension $d$. For example, let us consider the circle.

```julia
@var x y
W = witness_set(System([x^2 + y^2 - 1], [x, y]); dim = 1)
linear_subspace(W)
L = LinearSubspace([1 -1], [0])
move_slice(W, L)                              # the two points on x = y
witness_set(W.system, L)                      # the same points, without W
```

For a pseudo-witness set `PW` of a projection $\pi$, `linear_subspace(PW)` is the linear subspace $M$ in the space of the image. The preimages lie on $\pi^{-1}(M)\cap N$, where
$N$ is another linear subspace for the fibers. See [operations on images](geometry.md#operations-on-images).
