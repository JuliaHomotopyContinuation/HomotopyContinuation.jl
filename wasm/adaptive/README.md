## Adaptive tracking

HomotopyContinuation can change the precision during each path. The tracker starts with
Float64 and can use a double-double residual. It can switch to double-double
or quad-double arithmetic for full steps. The numerical endgame uses the
same precision options. MultiFloats supplies the arithmetic.

Input coefficients, the points between monodromy segments and the
displayed coordinates use Float64. The Krawczyk check uses Float64
complex balls. A small numerical residual alone gives no certificate.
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
