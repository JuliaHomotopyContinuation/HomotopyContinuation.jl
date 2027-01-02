# HomotopyContinuation for browsers with WasmGC

The file `index.html` can be opened in a browser without an internet connection. It solves systems of polynomial equations with as many equations as variables. Variables are single lower-case letters except `i` and `e`, or names with an index such as `x1`, `x2` and `x10`. By default, the variables are ordered as x, y, z, followed by the other letters in alphabetical order and then by the names with an index. To solve the system select "Solve system". For a complete intersection of positive dimension select "Witness set" before.

## Use the library

The solver is contained in the file `systems.wasm`. The file `solver.mjs` is an optional interface for JavaScript. The same solver can be used for several systems.

```js
import { createHomotopySolver } from './solver.mjs'

const bytes = await (await fetch('./systems.wasm')).arrayBuffer()
const solve = createHomotopySolver(bytes)
try {
  const result = await solve('x^3=y; y^3=x')
  console.log(result.roots.map(root => [root.point, root.endgame]))
  console.log(result.certified && result.reachedBound)
} finally {
  solve.close()
}
```

There are three options for each call.

| Option | Default | Other values |
| --- | --- | --- |
| `mode` | `'monodromy'` | `'total'` |
| `endgame` | `'auto'` | `'power_series'`, `'cauchy'` |
| `seed` | `17` | Any unsigned 32-bit integer |

For example, a total degree homotopy is used by `await solve('x^3=0', { mode: 'total', endgame: 'cauchy', seed: 42 })`. This must be called before `solve.close()`. Another default for the endgame can be set by `createHomotopySolver(bytes, {endgame: 'cauchy'})`. An option in a single call is only used for this call.

### The result

The numbers in the input are read in double precision (`Float64`). Complex coefficients and coordinates consist of two such numbers for the real and the imaginary part. During path tracking the precision can be increased. Certificates are for the expanded polynomials with the stored coefficients.

If `certified` and `reachedBound` are both true, there are certificates with disjoint boxes and the number of solutions is the product of the degrees. If a solution can't be certified, this does not prove that there is no solution. The result can be incomplete if there are singular solutions, solutions at infinity or failed paths. The plot in the page only shows the endpoints of the segments of each path, and not the steps in between.

For the last segment of each path the function `track_endgame` is used. For each finite solution the field `endgame` contains `kind`, `winding` and `accuracy`. The winding number belongs to the path and does not prove the multiplicity of the solution. The accuracy is an estimate and not part of the certificate. For example, a total degree homotopy for `x^3=0` gives one singular solution with winding number 3, which is not certified.

The list `root.endgame.routes` contains the steps of the endgame that were used. For example, `series_to_cauchy` means that the endgame has changed from power series to Cauchy's method. Every step is listed once in a fixed order. From this list one can neither see the order in which the steps were used, nor whether a repetition was successful. For regular solutions it can happen that neither power series nor Cauchy's method is used, even if one of them was selected.

With `solve.certify(text, point)` a single point can be certified. The result is a box or `null`.

### How the system is solved

For monodromy, the computation starts with one path. If its endpoint is singular, this solution is kept, and other start solutions are tried until a regular solution is found. Only regular solutions are used for the loops. The computation is stopped if the product of the degrees is reached, after 24 loops, or after six loops in a row without a new solution. For total degree homotopies up to three choices of random phases are tried. Because of these limits the result can be incomplete.

Every instance of the module uses one thread. To solve several systems at the same time use one instance in each worker. Arbitrary precision, the repetition of paths in other affine charts and the parallel solver of the Julia package are not available. The precisions that can be used are fixed when the module is built. Unknown options give an error.

### Resource limits

The input can have at most 65,536 characters and 32 levels of parentheses. It must consist of ASCII characters, except for the Unicode minus sign. Exponents must be nonnegative integers. The degrees and the numbers of paths must be signed 32-bit integers.

The product of the degrees can be at most 10,000. This can be changed by `createHomotopySolver(bytes, {maxPaths: 20000})`. The limit is for computing start solutions and for the number of start solutions given by the user. If start solutions are given, a part of the solutions can be tracked also if the product of the degrees is larger. If the product is too large for a 32-bit integer, `bound` is `null`.

The equations are expanded before the system is solved. At most eight million comparisons of terms are allowed for each input. The Jacobian matrix can have at most 100,000 entries, and the estimated support can have at most two million exponents. For large systems the memory of the browser may not be sufficient. Note that the number of paths can grow exponentially.

### Numerical deflation

```js
const d = api.deflate('(x-1)^2=0; y=x', [[1, 0], [1, 0]], { maxDepth: 4 })
console.log(d.ranks, d.regularized) // [1, 2], true
```

Here, `api` is a solver from `createHomotopySolver`. The point has one pair of numbers for each variable. First, the residual is checked. Then, in every step minors of the Jacobian matrix are added to the system and the numerical rank is computed. By default there are at most four steps, and each step can have at most 10,000 minors. If the matrix has full rank, the point is corrected by solving a least squares problem.

If the full rank is not reached, the result is inconclusive. This is a numerical computation. It does not prove that the solution is isolated or singular, and it does not prove its multiplicity. Therefore, `certified` is always false. In the page, singular endpoints are deflated automatically.

### Affine witness sets

```js
const circle = api.witnessSet('x^2 + y^2 = 1', { seed: 17 })
try {
  console.log(circle.slice, circle.points, circle.traceError)
  const horizontal = circle.solve({ A: [[0, 1]], b: [0.6] })
  console.log(horizontal.roots)
} finally {
  circle.close()
}
```

For m equations in n variables with m < n it is assumed that the variety is a complete intersection of dimension n − m. Then, n − m random complex linear equations are added, and the system is solved by a total degree homotopy.

The endpoints are in `roots`, and the regular ones are in `points`. The latter can be moved to other linear slices. If all endpoints are regular and have disjoint certificates, and if their number is the product of the degrees or the trace error is smaller than 10⁻⁶, this number is returned as `degree`. Otherwise, `degree` is `null`. The certificates are for the system together with the linear equations. It is not proved that the dimension is correct or that the slice is generic.

For the trace test the points are moved to two parallel slices. A small error indicates that no points are missing, but this is not a proof. If the test was not possible, `traceError` is `null`. With `circle.deflate(point)` a point on the original slice can be deflated. Singular points can't be moved to another slice.

It is not possible to decompose a witness set, to compute witness sets for all dimensions, or to use projective varieties.

## Systems with parameters

If the same system must be solved for many parameters, use `prepare`. It returns an object with its own instance of the module. The compiled code is shared by all objects. Every object can be closed independently of the others.

```js
const api = createHomotopySolver(bytes)
const cubic = api.prepare('x^3=p', {parameters: ['p']})
try {
  const count = cubic.setStart({p: 1})  // Find all three start points once.
  const batch = cubic.solveMany([{p: 8}, {p: 27}, {p: [0, 1]}])
  const next = cubic.solve({p: 64})
  console.log(count, batch.map(r => r.roots.length), next.roots)
} finally {
  cubic.close()
  api.close()
}
```

- `setStart(values)` computes the start solutions by a total degree homotopy and returns their number. All start solutions must be regular, and none can be missing.
- `setStart(values, points)` uses the given start solutions. Each point is a list of coordinates in the order of the variables. For example, `cubic.setStart({p: 1}, [[1]])` only tracks the solution that starts at 1. The points are checked numerically. If they are not accepted, the previous start solutions are kept.
- `solve(target)` tracks the start solutions to one target.
- `solveMany(targets)` tracks the start solutions to several targets, one after the other. The results have the same order as the targets. Note that a page does not respond during this computation, unless a worker is used.
- `close()` releases the instance. Results that were already returned can still be used.

Values are real numbers or pairs `[real, imaginary]`. The name of a parameter is one lower-case letter except e, i, x, y and z. The coefficients must be affine linear in the parameters. For example, `x^3+a*x=b` with the parameters `['a','b']` is possible. Products and powers of parameters, and division by a parameter give an error. The options `endgame` and `seed` are passed to `prepare`.

For every target the array `paths` has one entry for each start solution. Here, `paths[j].root` is the index of the endpoint in `roots`. Several paths can have the same endpoint. For failed paths there is a field `error` with one of the following numbers: −1 (path tracking failed), −2 (the endpoint could not be decided), −3 (the path diverges) and −5 (the residual is too large). The field `certified` only refers to the endpoints in `roots`, and `reachedBound` must be checked separately. If only some of the start solutions are given, the result is not complete.

## Intersect with affine linear subspaces

If there are fewer equations than variables, the variety can be intersected with affine linear subspaces. They are given by a matrix A and a vector b with one row for each missing equation. Then, the equations A x = b are added to the system. The order of the coordinates is given by `variables`. By default, the variables that appear in the equations are used.

```js
const api = createHomotopySolver(bytes)
const circle = api.prepare('x^2+y^2=1', {variables: ['x','y']})
try {
  circle.setStart({A: [[0,1]], b: [0]}, [[1,0], [-1,0]])
  const [horizontal, vertical] = circle.solveMany([
    {A: [[0,1]], b: [0.6]},
    {A: [[1,0]], b: [0]},
  ])
  console.log(horizontal.roots, vertical.roots)
} finally {
  circle.close()
  api.close()
}
```

To intersect two lines in the plane, leave the equations empty and give both rows of A and b. To intersect a sphere in three variables with a line, give the equations of two planes. Parameters and linear subspaces can be used together. In this case, no parameter can have the name `b`.

The coefficients of the linear equations are moved along straight segments, and not along geodesics in the Grassmannian as in the Julia package. Only isolated intersection points are computed. Even if two slices are regular, there can be a singular point on the path between them. Therefore, each result should be checked. If the target does not have the correct format, an error is thrown. If the matrix A does not have full rank, the result for this target has `code: -29` and a field `error`. The other targets are still computed.

## Direct WebAssembly interface

The module `systems.wasm` can be used without JavaScript in any runtime that supports WasmGC. It has no imports. Every instance stores the input and the last result. All indices start at zero. Integers have type i32 and coordinates have type f64.

1. Copy the text with `put_char(index, code)`, one character after the other.
2. Call `wasm_solve(length, mode, endgame, seed)`. It returns the number of roots, or a negative number if there is an error. The mode is 0 for monodromy and 1 for total degree. The endgame is 0 for automatic, 1 for power series and 2 for Cauchy's method. The default seed in the JavaScript interface is 17.
3. Read `info(k)`. For k = 0, …, 10 these are the dimension, the product of the degrees, the number of roots, 1 if the roots are certified, the number of legs, the number of steps, the number of failed legs, the number of loops, the number of undecided endpoints, the number of endpoints at infinity, and the number of the equation with an error. The undecided endpoints and the endpoints at infinity are also counted as failed legs.
4. Read `root_field(i,k)` for the root i. For k = 0, …, 9 these are the index of the start solution, the number of the loop, the kind (1 for regular, 2 for singular), the winding number, the accuracy, the bit mask for the steps of the endgame, the number of components in extended precision, the residual, the relative residual, and the number of points on the path. The index is −1 for the first solution in monodromy.
5. Read `path_coordinate(i,k,j)` for the point k on the path of root i. Here, even j are for the real parts and odd j for the imaginary parts. The last point is the solution. The radius of the certificate is `box_field(i,-2)`. It is zero if the root could not be certified.

The default settings are `wasm_solve(length, 0, 0, 17)`. The previous name `solve_text` still calls the same function.

The maximal product of the degrees is changed by `set_path_budget(count)`. To certify or deflate a point call `clear_values()`, add its coordinates with `put_value(re, im)`, and then call `verify_staged(length)` or `wasm_deflate(length, max_depth)`. After the deflation, the ranks are `deflation_rank(i)`, the residual is `deflation_value(-1)`, and the coordinates are `deflation_value(2*i)` and `deflation_value(2*i+1)`.

There is also an older interface for dense systems of degree at most three in at most three variables. Here, `begin_segment(n)` clears the arrays and returns the total number of coefficients. Every nonzero coefficient of the target system is given by `coefficient(slot,0,0,re,im)`. For n = 1, 2 and 3 each equation has 4, 10 and 20 coefficients. The terms xᵃyᵇzᶜ are sorted by a + 4b + 16c in increasing order. Terms of degree larger than three and variables that do not exist are left out. Then, call `solve_system(mode,method,seed)` and read the result as above.

### Prepared batches without JavaScript

Every prepared system needs its own instance of the module.

1. Copy the text and call `wasm_prepare(length, parameters, ambient)`. The bit mask for the parameters starts with bit 0 for a. The mask for the variables is the sum of x = 1, y = 2 and z = 4. If it is zero, the variables are taken from the text. For other variables call `declare_variable(0)`, then `declare_variable(id)` for every variable, and use −1 as the mask. The id is 1, 2, 3 for x, y, z. For the other letters it is the ASCII code minus 93, and for xk it is 26 + k. The function returns the number of complex values for each target. The number of variables is `prepared_dimension()`. If there is an error, the previous system and its start solutions are deleted.
2. Call `clear_values()` and add the values for the start system with `put_value(re,im)`. First, these are the parameters in alphabetical order, and then the rows of A, each followed by its entry of b. If start solutions are given, their coordinates follow in the order of the variables. Then, call `wasm_set_start(point_count, endgame, seed)`. If `point_count` is zero, the start solutions are computed.
3. Call `clear_values()`, add the values for all targets in the same way but without start solutions, and call `wasm_solve_many(endgame)`.
4. Call `select_target(i)` to get the i-th result. It can be read as above. In addition, `path_outcome(i,j)` is the index of the root for path j, or a negative number if the path failed. For more targets repeat steps 3 and 4.

For a witness set prepare a system without parameters that has fewer equations than variables, and call `wasm_witness(endgame, seed)`. The result can be read as above, and the trace error is `witness_trace()`. The linear equations are `slice_value(i)`, row by row, where each row is followed by its entry of b, and real and imaginary parts alternate. The regular witness points are the start solutions for the next calls of `wasm_solve_many`.

## Adaptive tracking

The precision is changed during path tracking. At the beginning `Float64` is used. If this is not sufficient, first only the residual is computed in double-double precision, and then the whole step in double-double or quad-double precision. The endgame uses the same precisions. The arithmetic is from the package MultiFloats.

The coefficients in the input, the points between two segments in monodromy and the displayed coordinates have type `Float64`. For certification, complex balls in double precision (`CDisk`) are used first. If a solution is ill-conditioned, double-double precision (`DDDisk`) is used. A small residual is not sufficient for a certificate. Arb and arbitrary precision are not available in the browser.

For every solution the array `endgame.components` has one entry for each variable. Each entry consists of two arrays, one for the real part and one for the imaginary part. They contain one, two or four numbers of type `Float64`, where the largest is the first. Their sum is the coordinate in extended precision. The sum must be computed in extended precision. The rounded coordinates are in `root.point`.

More information is available in the direct interface after a successful call. The function `endpoint_limbs()` returns the number of components for each real or imaginary part, and `coordinate_limb(i,j)` is the component `j` of the coordinate `i`. Here, the real and the imaginary part of each variable are counted as two coordinates. The components must be read before the next segment is computed. It is possible that there is only one component although a higher precision was used earlier on the path. After `follow`, the functions `follow_dd_steps()` and `follow_qd_steps()` return the numbers of steps that were tried in double-double and in quad-double precision. They do not include the endgame.
