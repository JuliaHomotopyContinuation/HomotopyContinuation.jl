# HomotopyContinuation for browsers with WasmGC

Open `index.html` in a browser. This file contains the application and one
WebAssembly module. It works offline. Enter one equation per variable.
Use single lower-case letters except `i` and `e`, or indexed names such
as `x1`, `x2` and `x10`. The default order is x, y, z, then the remaining
letters alphabetically, then indexed names in numerical order. Select
**Witness set** for a positive-dimensional complete intersection.
Then select **Solve system**.

## Use the library

The entire solver is in `systems.wasm`. The optional JavaScript adapter
copies text and returns objects. Use the same solver for successive calls.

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

The solver accepts three optional settings per call.

| Option | Default | Other values |
| --- | --- | --- |
| `mode` | `'monodromy'` | `'total'` |
| `endgame` | `'auto'` | `'power_series'`, `'cauchy'` |
| `seed` | `17` | Any unsigned 32-bit integer |

For a total-degree solve, use
`await solve('x^3=0', { mode: 'total', endgame: 'cauchy', seed: 42 })`
before you call `solve.close()`.

The parser reads Float64 literals. A complex coefficient
or coordinate uses two Float64 values for the real and imaginary parts.
Adaptive tracking can increase working precision after input. The interval
check applies to the expanded polynomial with its stored coefficients.
A full result requires disjoint certified boxes and the product-of-degrees
number of solutions. A failed check gives no proof of absence.
Singular roots, paths to infinity and tracking failures can give a partial result.
The graph connects segment endpoints. It omits the intermediate steps.

The final segment of each path uses HomotopyContinuation's numerical `track_endgame` driver.
You can set a different default with `createHomotopySolver(bytes, {endgame: 'cauchy'})`.
An option on a solve call applies only to that call.
The `endgame` field of each finite solution gives `kind`, `winding` and
`accuracy`. A winding number describes the tracked path. It does not prove
the multiplicity of a root. The accuracy estimate is separate from the
interval proof. For example, `x^3=0` gives one unverified singular solution
with winding number 3 in the total-degree test.

Read `root.endgame.routes` for the stages that ran on the last segment.
For example, `series_to_cauchy` means that automatic mode switched samplers.
The list shows each stage once in a fixed order. It does not show the
execution order or prove that a retry succeeded. A regular finish can
skip both samplers even when a method was selected.

Each instance runs on one thread. Use one instance per worker for
independent solves. The module reads at most 65,536 characters, with at
most 32 levels of parentheses. Use ASCII or the Unicode minus sign.
The solver rejects unsupported options. The build sets the precision.
Use `solve.certify(text, point)` for a separate Float64 interval check.
It returns a box or `null`. The module has no Arb fallback.

The monodromy solver starts with one path. If the seed is singular, it
keeps that result and checks other starts for a regular seed. Each loop
uses only regular starts. The solver stops after 24 loops or at the
degree bound. Total degree tries up to three sets of phases. These limits
can give partial results. The module does not run chart recovery or the
native parallel solver.

### Resource limits

The text interface accepts higher degrees and more than three variables.
Exponents must be nonnegative integers. Degrees and enumerated path counts
must fit signed 32-bit integers. The default limit on the product of the
equation degrees is 10,000. Set `createHomotopySolver(bytes, {maxPaths: 20000})`
to change it. This limit applies to start enumeration and explicit start
counts. Known starts can trace a subset even if the product is larger.
The bound is `null` if it does not fit the index type.

The parser expands products before it creates the interpreter. It rejects
expansions that exceed the comparison budget or the workspace budget.
The current budgets allow eight million term comparisons per input,
100,000 entries per square Jacobian and two million exponent entries
in the estimated support. A large input can exhaust browser memory
before a solve finishes. The path count can grow exponentially.

### Numerical deflation

```js
const d = api.deflate('(x-1)^2=0; y=x', [[1, 0], [1, 0]], { maxDepth: 4 })
console.log(d.ranks, d.regularized) // [1, 2], true
```

Supply one complex pair per variable. The solver checks the residual,
adds Jacobian minors and measures the numerical rank at each stage.
The default depth is four. Each stage allows up to 10,000 minors.
The solver uses a least-squares correction when it reaches full rank.
A rank sequence that stops below full rank is inconclusive. The numerical
check does not prove isolation, multiplicity or a singular root.
`certified` is always false for this operation. The page tries this check
automatically on singular endpoints.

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

For m equations in n variables with m < n, the solver assumes a complete
intersection of dimension n − m. It appends n − m generic complex linear
equations and runs total degree. `roots` contains the numerical endpoints.
`points` contains regular starts for subsequent slice moves. `degree` is
the count only if the regular points reach the degree bound and have
disjoint certificates. Otherwise it is `null`. Certificates apply to the
sliced system. The solver does not prove the dimension or genericity.

The trace test moves the points to two parallel slices. A small trace error
is numerical evidence. It does not prove completeness. A missing trace
gives `null`. Use `circle.deflate(point)` for a numerical rank check on the
original slice. A singular point cannot start a regular slice move.
The interface does not split components, run a cascade across dimensions,
or compute projective witness sets.

## Prepare one system for many targets

Call `prepare` once. It returns an opaque solver object. Each object has
its own Wasm instance. The objects share compiled code. You can close
one object and continue to use another.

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

- `setStart(values)` uses total degree once. It requires a full set of
  regular start solutions. The return value is the number of start points.
- `setStart(values, points)` uses known solutions. Each point lists its
  coordinates in variable order. For example, `cubic.setStart({p: 1}, [[1]])`
  selects only the branch that starts at 1. The checks for supplied
  points are numerical. A rejected update preserves the previous start.
- `solve(target)` tracks all saved starts to one target.
- `solveMany(targets)` runs one serial batch inside Wasm. Each target uses
  the same start system. The return array follows the input order.
  The calls are synchronous. Use a worker to keep a page responsive.
- `close()` releases the reference to the instance. Results already
  returned to the caller remain available.

Use real numbers or `[real, imaginary]` pairs. Each parameter name is
one lower-case letter except e, i, x, y and z. Parameters must enter the
coefficients affinely. For example, `x^3+a*x=b` works with parameters
`['a','b']`. The solver rejects parameter products, powers above one and
division by a parameter. Use `endgame` and `seed` in the preparation options.

Each successful target has a `paths` array with one record per start.
`paths[j].root` is an index into `roots`. Several paths can reach one
root. A failed path has an `error` code. Codes −1, −2, −3 and −5 indicate
a tracking failure, an unresolved endpoint, infinity and a failed residual
check. The certificate flag applies only to the returned roots. Check
`reachedBound` separately. A batch with selected starts can be incomplete.

## Intersect with affine linear subspaces

List the ambient variables in the desired coordinate order. Omit the list to use the variables
in the equations. Supply one row of A and one value
of b for each missing equation. The solver adds the equations A x = b.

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

For two lines in a plane, use empty equation text and supply both rows
of A and b. For a sphere in three variables, supply two plane equations
to intersect the sphere with a line. You can combine parameters and
slices. In that case, reserve `b` for the slice offsets.

The solver interpolates the coefficients of the affine equations on
straight segments. This interface handles isolated intersections. It
does not compute a basis for a positive-dimensional intersection or
use the native Grassmannian path. A path can encounter a singularity
between two regular slices. Check each result. A malformed target
causes an input error. A rank-deficient target has `code: -29` and
`error` in its result. The solver continues with later targets.

## Direct WebAssembly interface

Instantiate `systems.wasm` with no imports in a runtime with WasmGC.
Each instance owns the input buffer and the latest result. Use zero-based
indices. Pass all integers as i32 and all coordinates as f64.

1. Copy the text with `put_char(index, code)` for each character.
2. Call `wasm_solve(length, mode, endgame, seed)` once. The result is the
   number of roots. Negative values indicate errors. Mode 0 selects
   monodromy and 1 selects total degree. Endgame 0 selects automatic mode,
   1 selects power series and 2 selects Cauchy. Seed 17 is the default
   in the JavaScript adapter.
3. Read `info(k)`. Indices 0 through 10 give the dimension, bound, root
   count, certificate flag, leg count, step count, failed legs, loops,
   unresolved endpoints, endpoints at infinity and input error row.
   The last two endpoint counts are included in failed legs.
4. Read `root_field(i,k)`. Indices 0 through 9 give the source index,
   loop number, kind (1 regular or 2 singular), winding, accuracy, route
   mask, precision component count, residual, relative residual and
   number of path points. The source index is −1 for a monodromy seed.
5. Read `path_coordinate(i,k,j)` for point k of root i. Even j gives
   the real part. Odd j gives the imaginary part. Use the last path
   point for the solution. `box_field(i,-2)` returns the certificate
   radius. Zero means that the solver could not certify this point.

Use `wasm_solve(length, 0, 0, 17)` for the default settings. The previous
name `solve_text` still calls the same function.

Use `set_path_budget(count)` to change the start budget. To check a point of
any supported dimension, call `clear_values()`, append its coordinates with
`put_value(re, im)` and call `verify_staged(length)` or
`wasm_deflate(length, max_depth)`. Read the rank sequence with
`deflation_rank(i)`, the residual with `deflation_value(-1)` and the complex
coordinates with `deflation_value(2*i)` and `deflation_value(2*i+1)`.

The legacy dense ABI retains its cubic layout. For dense coefficients, call `begin_segment(n)` to clear the arrays.
It returns the total number of slots. Use `coefficient(slot,0,0,re,im)`
for each nonzero target coefficient. Each equation uses 4, 10 or 20
slots for n = 1, 2 or 3. Sort terms by increasing a + 4b + 16c for
xᵃyᵇzᶜ. Omit terms above total degree three and absent variables.
Call `solve_system(mode,method,seed)` and read the same result fields.

### Prepared batches without JavaScript

Use a private Wasm instance per prepared solver.

1. Copy the text. Call `wasm_prepare(length, parameters, ambient)`.
   The parameter mask starts at bit 0 for a. The ambient mask uses
   x = 1, y = 2 and z = 4. Use zero to infer variables from the text.
   To set a larger ambient space, call `declare_variable(0)`, then
   `declare_variable(id)` per variable and pass −1 for the ambient mask.
   Variable IDs are 1 to 3 for x, y, z, ASCII code minus 93 for the other
   letters and 26 + k for xk.
   The return value is the number of complex values per target.
   Read `prepared_dimension()` for the number of variables. A failed
   preparation clears the previous family and its start points.
2. Call `clear_values()`. Append each complex value with `put_value(re,im)`.
   Use parameters in alphabetical order, then each row of A followed
   by its offset. Append any supplied start points in variable order.
   Call `wasm_set_start(point_count, endgame, seed)`. Use zero points
   to compute the start solutions.
3. Call `clear_values()`. Append all targets in the same format, without
   the start points. Call `wasm_solve_many(endgame)` once.
4. Call `select_target(i)` to load result i. Read the usual result fields
   and `path_outcome(i,j)` for the root index or negative status of path j.
   Repeat steps 3 and 4 for each new batch.

To construct witnesses, prepare a system without parameters and with
fewer equations than variables. Call `wasm_witness(endgame, seed)`.
Read the usual result fields and `witness_trace()`. Read `slice_value(i)`
in row order, with the offset after each row and alternating real and
imaginary parts. The regular witnesses serve as the saved start points
for subsequent calls to `wasm_solve_many`.

## Adaptive tracking

HomotopyContinuation changes working precision during each path. The tracker starts with
Float64 and can use a double-double residual, then switch to double-double
or quad-double arithmetic for full steps. The numerical endgame uses the
same precision ladder. MultiFloats supplies the extended arithmetic.

Input coefficients, the points between monodromy segments and the
displayed coordinates use Float64. The Krawczyk check uses Float64
complex balls (`CDisk`) with a double-double disk (`DDDisk`) fallback for
ill-conditioned roots. A small numerical residual alone gives no certificate.
This build does not use Arb or arbitrary precision in the browser.

Each solution has an `endgame.components` array. The entry for each variable
has two arrays. The first gives the parts of the real value. The second
gives the parts of the imaginary value. Each array has one, two or four
Float64 values, with the largest part first. Use extended precision to add
these parts. Use `root.point` for the rounded coordinates.

The raw Wasm interface gives more information after a successful call.
Use `endpoint_limbs()` to get the number of Float64 components per real or
imaginary part. Use `coordinate_limb(i,j)` to read component `j` of coordinate
`i`. Both indices start at zero. The coordinate order is real, imaginary,
then the next variable. Read all components before the next segment.
A result can have one component even if the tracker used more precision
earlier. After `follow`, `follow_dd_steps()` and `follow_qd_steps()` give
the counts of full steps attempted at each precision. These counts exclude
the endgame.
