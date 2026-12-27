# Numerical algebraic geometry in HomotopyContinuation

Research and implementation plan, 11 December 2026. The baseline is local `main` at
`c4bf68f`. The reference programs are Bertini 1.7 and HomotopyContinuation.jl
versions 2.22.4 and 2.24.1 ("v2"). See the [experiments and reproduction instructions](../benchmarks/nag/README.md).

## First decision

Build a witness set for each dimension from the input equations. Keep the
original equations and the evidence for each path. Use the existing monodromy
code to split each set into irreducible components.

Start with two independent methods.

1. Use a separate generic slice for each dimension on small systems. This
   gives a simple reference calculation with an explicit start count.
2. Use the regenerative cascade to reuse work between dimensions. Compare it
   with three-stage *u*-regeneration on sparse systems. Keep both methods
   available when the first calculation loses paths or gives an ambiguous rank.

The first delivery target is the **reduced complex affine decomposition**.
A complete implementation also needs separate tests for multiplicities,
embedded components, projections, products of projective spaces, and real sets.
The sections below give those tests. The [implementation guide](geometry.md)
describes the methods in `nid(F)`, their limits and the supporting
operations. See [checkpoints](checkpoints.md) for restart and validation.
The baseline comparison below describes the repository before these changes.

### What the experiments changed

* On the [11-component system](../benchmarks/nag/README.md#bertini-17),
  Bertini used 328 main paths for separate dimensions. Regeneration used
  104 main paths and 78 preparation moves. This makes regeneration a
  priority for a second implementation. The counts exclude filtering.
* On the [two descriptions of a line](../benchmarks/nag/README.md#homotopycontinuationjl),
  the v2 membership result depended on the equation used to represent
  the line. HomotopyContinuation also had undecided candidates. Preserve the system used
  for each test. A failed transfer must not delete a component.
* The [odd cubic](../benchmarks/nag/README.md#trace-test-on-an-odd-cubic)
  gave 20 false passes with symmetric translations and none after the
  correction. With the default limit, seven searches still stopped early.
  Keep trace results separate from loop limits and discovery counts.

## Evidence and scope

The local catalog has 698 papers. Its positive-dimensional and real geometry
category contains 38 papers. The catalog is a citation collection. Important
methods also appear in its other categories or outside the collection.
I used the catalog to select papers, then checked the algorithms in the papers
and the two implementations. The links below work without the local collection.

The local decomposition collection has 84 systems. All passed the schema
validator. There are 73 affine, 7 projective, 3 multiprojective and 1 torus
examples. Of the 84 systems, 71 specify reduced isolated components and no
embedded components. Only 60 of those are affine with no explicit exclusions.
These counts describe the inputs. The validator cannot establish mathematical
correctness. The papers and the 84 files were local files outside the baseline
commit. The [five example systems](../benchmarks/nag/examples.jl) run without them.

### What the programs already do

| Operation | HomotopyContinuation at the baseline | Reference implementation and design consequence |
|---|---|---|
| Start from equations | [Automatic selection](../src/core/start_systems/auto_solve.jl) supports total degree, multihomogeneous degree, polyhedral starts and systems with extra equations. | [Bertini](https://bertini.nd.edu/) supplies total and multihomogeneous degree starts. [v2](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl) also supplies polyhedral starts. Reuse HomotopyContinuation's solvers after slicing. |
| Track and finish paths | [Precision changes](../src/core/tracking/precision_ladder.jl), [power series](../src/core/endgame/power_series.jl), [Cauchy endgame](../src/core/endgame/cauchy.jl), charts and deflation. | Bertini has adaptive multiprecision and both endgames. [v2](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/endgame_tracker.jl) uses valuations and Hermite extrapolation. Keep each endpoint classification separate. |
| Move a slice | [Intrinsic and extrinsic subspace homotopies](../src/core/homotopies/subspace_homotopies.jl) track points between specified slices. | Bertini provides sampling and membership. [v2 witness sets](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/witness_set.jl) bind the system, slice and points. HomotopyContinuation needs that persistent representation. |
| Find and split witness sets | [Slice monodromy](../src/monodromy/linear_subspace.jl) can expand a seed and partition supplied points. | Bertini generates supersets, removes excess points and partitions the result. [v2](https://www.juliahomotopycontinuation.org/guides/nid/) combines regeneration and decomposition. HomotopyContinuation needs the generation and filtering stages. |
| Verify results | [Krawczyk boxes](../src/certification/krawczyk.jl), [path enclosures](../src/certified_path_tracking/certified_tracker.jl), [permutations and trace bounds](../src/certified_path_tracking/certified_monodromy.jl). | A root box concerns a particular system. An enclosed path concerns a particular start. Neither gives the number of components. |

The existing [11-component benchmark](../benchmarks/harness/monodromy_bench.jl)
constructs the surface and curve witnesses analytically. It checks the partitions
of 2 and 8 points. It does not discover the eight isolated points. Keep this
test for partition quality. Run a separate test from the original equations.

## From equations to witness sets

### Definition and data to retain

Let X be a pure d-dimensional subset of the zero set of F in complex
affine n-space. Assume X is a union of components. Put k = n − d.
A generic slice L has **d independent rows** in A x = b. Thus
`codim(L) == d` and `dim(L) == k`. The finite set P = X ∩ L
has one point per unit of geometric degree. The triple (F, L, P) is a
witness set. For a generically reduced component, the rank of the Jacobian
of F at a general witness is k. The sliced Jacobian has full column rank.
A small singular value at a special point is insufficient to infer dimension.
See [Breiding, Definition 2.2 and Remark 2.5](https://arxiv.org/pdf/2608.01966#page=4).

Proposed records for HomotopyContinuation follow.

| Record | Data and invariant |
|---|---|
| Problem | Original system, variable order, fixed parameters, ambient space, variable groups, patches and excluded zero loci. Record every random transformation and its seed. |
| Witness candidate | Original coordinates, optional lifted coordinates, slice, source path, rank estimates, residuals, endpoint status and certificates with the system they cover. |
| Witness set | One dimension and one slice. Store distinct points, unresolved candidates, generic multiplicity evidence and the start count. Keep the geometric degree separate from the sum of multiplicities. |
| Decomposition | Sets by dimension, orbit indices, loop matches, trace bounds, failed paths, rejected candidates and the requested dimension range. A partial computation retains all unresolved records. |

Use the same representation for dimension zero with no slice rows. Each
distinct isolated point gives one geometric component. Handle an identically
zero system as the full ambient space. A nonzero constant equation gives the
empty set. A failed computation must have a different result from both cases.

### Choose the start system

* Total degree gives the product of the equation degrees. With d linear slices
  and k randomized equations of degrees D₁ through Dₖ, this is ∏ Dᵢ.
  Use this count for small comparisons.
* For variable groups of dimensions nⱼ and degree matrix D, take the
  coefficient of ∏ zⱼ^nⱼ in ∏ᵢ(∑ⱼ Dᵢⱼ zⱼ). This is a path bound for
  the grouped problem. It does not give the multidegree of each component.
  Compare [HomotopyContinuation's implementation](../src/core/start_systems/mbezout.jl) with
  [v2's linear products and iterators](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/total_degree.jl).
* For sparse systems, use mixed cells and binomial starts. Track to a
  generic coefficient system, then to the target coefficients.
  [Huber and Sturmfels](https://doi.org/10.1090/S0025-5718-1995-1297471-4)
  treat torus roots. [Li and Wang](https://www.math.kth.se/math/GRU/2007.2008/SF2716/PAPERS/BKK.Li.pdf)
  give an affine bound with the origin added to the supports.
  Use `only_torus = true` only when the domain excludes zero coordinates.
* Retain the polynomial representation when possible. For rational input,
  record all original denominators before cancellation. For example, x/x = 1
  excludes x = 0. To impose h ≠ 0, the extra equation u h − 1 = 0 works in
  a lifted space. Slices in that space can change the measured degree.
  Slice the original coordinates when reporting the original degree.

**Start radii.** On Cyclic-5, the target coefficients have unit
magnitude. A random phase must preserve this property. With Julia 1.12.6
and seeds 7 and 17, computing the magnitude after rotation gave some
radii of 0.9999999999999999. The [polyhedral solver](../src/polyhedral/polyhedral.jl)
now uses the logarithms of the magnitudes before rotation. For an added
constant it uses the actual rounded and bounded exponent. The
[regression test](../test/start_systems_test.jl) checks every cell at both seeds.

### Three ways to generate candidate points

**Dimension by dimension.** For each admissible k, order equations by
decreasing degree. Keep k equations and add generic combinations of the
other equations to them. Append n − k slice rows without randomizing them.
Solve this square system. Check the original equations and the slice at
each endpoint. A generic square system can have extra roots. Selecting
k rows solely by rank can lose isolated roots altogether
([Bassik, Example 1.3](https://arxiv.org/abs/2609.28909)).
Use this method as an independent comparison for small systems and for
a requested dimension. Retain all singular candidates for further tests.

**Classical cascade.** Embed the system with random linear slices and
slack variables. Start at an upper bound on the dimension. At each level
save the candidate points with zero slack. Continue the regular starts
with nonzero slack to the next level by removing one slice. Check
membership in higher-dimensional components before counting the lower
ones. See [Sommese and Verschelde, Algorithm 1 and Theorem 3](https://arxiv.org/abs/math/9906198).

**Regenerative cascade.** Use a nested set of random combinations of the
original equations in decreasing degree order. At level k, replace a
linear slice with a product of Dₖ general linear forms. Move the available
points to the individual factors. Deform the product to the next equation.
Separate endpoints that satisfy the full original F from points that only
satisfy this stage. Store the first group as candidates. Use eligible
points in the second group to start the next level. Preserve ambiguous
cases for a retry. This last distinction is essential. Discarding all
intermediate nonsolutions would remove starts for lower dimensions.
See [Hauenstein, Sommese and Wampler on regeneration](https://www3.nd.edu/~jhauenst/preprints/hswRegeneration.pdf)
and [RegenerativeCascade, Theorem 2.3](https://www3.nd.edu/~sommese/preprints/RegenCascade.pdf#page=8).

In the [Bertini 1.7 source](https://bertini.nd.edu/download.html),
`src/parse_input.c` sets the default `WITNESSGENTYPE` to 2.
In `src/numericalIrredDecomp.c`, 0 selects the classical cascade,
1 selects separate dimensions and 2 selects the regenerative cascade.
The subsequent stages group endpoints, remove excess points, deflate
and decompose. See also `src/regen_pos_dim_track.c`,
`src/membership_junk.c`, `src/ldt_junk_removal.c` and `src/pureDecomp.c`.

### Equation by equation with an extra variable

[Duff, Leykin and Rodriguez, Algorithms 2 and 3](https://arxiv.org/pdf/2206.02869#page=7)
give the *u*-generation construction. [Breiding, Sections 3 and 5](https://arxiv.org/pdf/2608.01966#page=12)
describes the v2 implementation. These are related to the Bertini cascade
but use different intermediate sets.

For a new equation h of degree e and a d-dimensional intermediate set,
perform the following steps.

1. Keep the components contained in h = 0 at dimension d. Test containment
   at generic points. If the result is ambiguous, resample before deciding.
2. For the other points, remove one slice row ℓ and keep the remaining
   d − 1 rows fixed. If d = 0, test the point directly.
3. For each of the q remaining witnesses, introduce u with uᵉ = 1.
   This gives q e starting pairs. Replace ℓ by a generic linear equation
   a(x,u) = 0. Keep the previous polynomial equations fixed.
4. Check every new start. If any start fails, choose another a and repeat
   the move. Bound the retries and report the missing starts.
5. Keep a fixed and deform uᵉ − 1 to h(x) with a generic complex factor.
   Move a to u = c, then drop u. The new candidate dimension is d − 1.
   In projective coordinates use uᵉ − ℓ₀(x)ᵉ with a suitable linear form ℓ₀.
6. Merge the results at each dimension. Remove points on larger components.
   Process each old set once per equation. Store the input and output sets
   separately or process codimensions in descending order.

One direct *u*-homotopy uses q e paths. Both v2 and v3 divide this operation into
three legs. Count each leg, all rejected trials and any subsequent
monodromy loops when comparing work. The path savings in the original
construction do not automatically apply to this implementation.

The [three-leg example](../benchmarks/nag/checkpoints.jl) shows where to
save and check each batch. Run the [restart test](checkpoints.md) to
continue from the auxiliary slice in a second process.

[v2.24.1 source](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl)
has separate functions for `initialize_hypersurfaces`, `intersect_all!`,
`track_intersection!`, `fill_up!` and `decompose`. After the last trial
it can continue with the accepted starts and a warning. In v3, check
`diagnose(D)` for unresolved paths. When two paths reach the same regular
point, v3 uses the last setting of the solver's strict retry schedule.
For the first leg, the new endpoints must pass the start check for the
second leg. If a path fails or a collision persists on any leg, v3 can repeat
the entire intersection. Singular endpoints and paths to infinity in the
second leg do not by themselves trigger a restart. The limit is five attempts
by default. A replacement slice supersedes the earlier attempt. The original reports remain available
for inspection. A numerical retry has outcome `:numerical`. Only a successful
path certificate gives the outcome `:certified`.

**Equation order matters.** [Breiding, Theorem 5.1](https://arxiv.org/abs/2608.01966) assumes that every intermediate
component needed for a reduced final component is itself reduced at the
relevant stage. A generic invertible randomization of the full equation
vector addresses this issue under Proposition 5.3. It can increase degrees
and destroy sparsity. v2 uses a degree-ordered triangular randomization in
the affine case. The proposition uses a dense Gaussian matrix. Distinguish
these two constructions. For projective data, preserve the grading.
Never infer emptiness from the absence of regular starts.

### Sparse systems and repeated parameter values

[Chen, Section 3](https://arxiv.org/pdf/2304.08598#page=7) modifies the
coefficient path in a polyhedral homotopy. For the unmixed Laurent case,
the equations share one monomial support. The paths give samples of
reduced components in the torus at successive dimensions. A sample on a
component does not give its degree. Transfer the sample to an affine
slice and complete the witness set before reporting that degree.
Check coordinate strata separately when the requested space includes them.
For example, xy = 0 has two affine components and no torus points.

For a family F(x,p), first solve at a generic complex parameter p₀.
Check the generic fiber count before reusing its points. Move the
points to each requested target with a
[parameter homotopy](../src/core/homotopies/parameter_homotopy.jl).
If a move fails, retry from another generic fiber with a fixed retry
limit. See [Bates, Brake and Niemerg, Sections 3 and 3.2](https://arxiv.org/pdf/1804.04183#page=9).
For nonlinear parameter dependence, moving p inside F differs from
interpolating the two evaluated systems. Record which path was used.
Check x² = p at p = 0 for coalescence. Check px = 1 there for a root
at infinity. Check px = 0 there for a new positive-dimensional fiber.
Continuation from p ≠ 0 reaches only x = 0 in the last case. A separate
decomposition at the target is necessary.

## Filter, sample and decompose

### Membership and sampling

To sample a represented component, move its slice to another generic slice
of the same codimension. Use [HomotopyContinuation's subspace solver](../src/core/solve/pipeline.jl).
Require a one-to-one match on a return path before reusing a questionable
sample. A random slice gives generic complex samples. It does not specify
a uniform probability measure on the variety.

For the [homotopy membership test](https://homepages.math.uic.edu/~jan/Articles/intro.pdf#page=26)
at y, keep the same component and choose a general
slice through y. Track **all** its witnesses to that slice. Use an endgame
for singular endpoints. Compare with y in a common chart. Residuals of F
can exclude a point, but two components of F can both have zero residual.

* Report a numerical match when a path reaches y within the estimated error.
* Report a numerical exclusion only after all required paths are accounted
  for and separated from y, or after a direct exclusion by an equation.
* Return an undecided result if the source set is incomplete, a required
  path fails, a slice is exceptional or the error bounds overlap. Try another
  slice through y. A match can still establish positive evidence when
  other paths fail.

To remove excess candidates, traverse dimensions from high to low.
At a candidate for dimension d, test membership in the larger components.
A singular sliced solution alone can represent either a point on a larger
component or a genuine multiple component. The
[local dimension test of Bates, Hauenstein, Peterson and Sommese, Section 3](https://academicweb.nd.edu/~sommese/preprints/BHPSLocalDim.pdf)
uses the growth of truncated dual spaces and a multiplicity bound. Preserve
an undecided result if the rank or depth limit prevents a decision.
Test this distinction on a double line and on two planes that meet at the origin.

### Monodromy and the trace test

Move the slice around loops that avoid the discriminant. Match the return
points to the original slice. Record the permutation, rejected matches and
path evidence. Form orbits from reliable matches. Require a bijection for
each claimed full permutation. A failed leg cannot establish a link.
A single seed can recover one component while missing every other component.
See [Leykin and Verschelde on monodromy breakup](https://arxiv.org/abs/cs/0509067)
and [Duff et al. on parameter graphs](https://arxiv.org/abs/1609.08722).

For a general pencil A x = b + t v, let S(t) be the sum of the continued
points. On a complete union of components, S(t) is affine in t.
A zero trace defect is consistent with **any union** of complete components.
Use orbit evidence to decide which points belong together.
See [Sommese, Verschelde and Wampler, Theorem 3.6](https://academicweb.nd.edu/~cwample1/Preprints/traces.pdf)
and [Leykin, Rodriguez and Sottile, Propositions 3 and 4](https://arxiv.org/pdf/1608.00540#page=4).

The [regression test](../test/monodromy_test.jl) uses y = x³ − x with
the slice y = 0. The witnesses have x = −1, 0, 1. All three are simple.
The branch through zero satisfies x(−t) = −x(t) near zero. Its symmetric
second difference vanishes exactly. This gives a false pass for a single
point at every sufficiently small symmetric step. More precision cannot
correct this error.

The numerical test now samples t = 0, 1, ρ with one common complex
direction v and a random unit complex ρ away from ±1. For each point it
caches the contribution to

    (S(ρ) − S(0)) − ρ (S(1) − S(0)).

This expression compares two slopes with no division. It uses two
translations, as before. The test applies during slice discovery,
post-hoc slice verification and orbit breakup. An orbit merge invalidates
the previous group's result. The separate certified path routine already
uses asymmetric steps. A small computed defect remains numerical evidence.

The certified calculation encloses the defect in an interval. An interval
that excludes zero refutes linearity for the tracked points. If it contains
zero, compare the upper bound with the requested tolerance. The revised
code reports `:inconclusive` if that bound is too large. In the
[parallel lines test](../test/certified_tracking_test.jl) the bound was
about 4.9 × 10⁻²⁹. It passes at 10⁻⁶ and is inconclusive at 10⁻¹⁰⁰.

The [v2.24.1 implementation](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl#L2113-L2228)
also treats singleton traces as weak evidence. It delays acceptance of
singletons, asks for repeated links between small-trace points and checks
proper subsets. For orbits above 12 points, its minimality search checks
pairs only. Test these policies on a line and a nearly linear conic
before selecting thresholds for HomotopyContinuation.

For a general parameter family, the sum of the solutions need not be
affine in the parameter. For example, x = p² is a complete one-point
fiber. Use a valid auxiliary trace construction such as the
[bilinear test](../src/monodromy/driver_and_verify.jl). Track auxiliary
witnesses separately. A failure to find all auxiliary witnesses can also
cause a nonzero trace.

## Reliability requirements

Use the [checkpoint design for decomposition](checkpoints.md#checkpoints-for-numerical-decomposition)
to keep unfiltered points and the evidence for each decision. A failure
in a later test must leave the earlier data available for a new test.

| Question | Evidence needed | Response if the evidence is insufficient |
|---|---|---|
| Did the solver follow the path? | A path enclosure, or numerical tracking with step, precision, residual and return checks. | Retry with smaller steps, higher precision or a new generic route. Record failures. |
| Is the endpoint regular and finite? | Check the original equations, coordinate chart, scaled correction and Jacobian rank. | Compare endgames in different charts. Retain singular, infinite and unresolved endpoints separately. |
| Do two points coincide? | Disjoint enclosures establish separation. Inclusion in a uniqueness region can establish identity for the same system. | Refine overlapping boxes. Avoid merging by a fixed Euclidean distance. |
| Is this a zero of all equations? | A proof for the complete system or a valid reduction with evidence for the remaining rows. | Keep the result as a numerical candidate. Separate rejection from failure to reject. |
| Did the calculation find all the roots? | A valid global upper bound attained by distinct certified roots, or an independent exhaustive argument for that domain. | Report the number found and the unresolved paths. |
| Is this one irreducible component? | Generic slice, reliable orbit links and a trace check. | Report a numerical partition or an unresolved group. Record the assumptions. |

**Path certification.** [Duff and Lee, Algorithms 1 and 2](https://arxiv.org/pdf/2402.07053#page=8)
use a Krawczyk test over an interval of the path parameter. A predictor
can center the enclosure along the path. Require successive validated
segments to refer to the same branch. An isolated endpoint certificate
cannot detect a jump to another regular branch. Test with two paths
that approach one another and then separate. Compare the start and
end labels as well as the final point set.

**Rank decisions.** An exact zero pivot is sufficient evidence of a
singular block in exact arithmetic. A tiny computed pivot needs a scale
and an error estimate. In the [two-row test](../test/linear_algebra_test.jl),
multiplying 0.1 + 0.2i by its rounded reciprocal gives a value just below
one. The difference creates a false nonzero pivot for two identical rows.
[BlockTriangularLU](../src/la/block_lu.jl) now uses the exact multiplier
one for identical nonzero pivot entries. If the last entries differ by
one floating-point step, the pivot remains nonzero. Neither result alone
establishes the numerical rank of a general Jacobian. Compare rank estimates
after scaling and at increased precision.

**Endpoint control.** The [Bertini precision paper](https://arxiv.org/abs/math/0605105)
relates the required precision to conditioning and correction error.
[Timme](https://arxiv.org/abs/1902.02968) combines mixed precision with
step control. At a suspected singular endpoint, compare the
[power series estimate](https://academicweb.nd.edu/~cwample1/Preprints/MSW1992PowerSeriesEndgame.pdf)
after the winding substitution with a
[Cauchy average](https://academicweb.nd.edu/~cwample1/Preprints/MSW1991CauchyEndgame.pdf)
over a closed cycle. Record the cycle length, radius, endpoint error
and chart. A path count or winding number alone does not determine the
generic multiplicity of a component.

**Extra equations.** A small least-squares correction can occur at a
stationary point with nonzero residual. For example, x and x − 1 have
a stationary sum of squared residuals at x = 1/2. Test every original row.
If one row interval excludes zero on a root box, reject that box for F.
If every row interval contains zero, the rows could still vanish at
different points in the box. In particular, keep the meaning of
[`excess_solution_check`](../src/certification/square_up.jl) separate from
a proof of existence. See [Breiding, Rose and Timme](https://arxiv.org/abs/2011.05000)
and [Duff, Hein and Sottile, Section 3](https://arxiv.org/abs/1812.02851).

**Uncertain data.** For measured parameters, a small perturbation can
change dimension or multiplicity. Keep the requested parameter value
and the result at that value. If requested, report a nearby exceptional
parameter, its distance and the result there separately. See
[Cobian, Hauenstein and Wampler](https://arxiv.org/abs/2403.18749).

## Further operations and acceptance tests

| Operation | Method and source | Small acceptance test |
|---|---|---|
| Intersect two witness sets | Start on X × Y. Move to the diagonal x = y. Use a cascade for excess dimensions. [Sommese, Verschelde and Wampler, Theorem 2.5 and Algorithm 2.6](https://arxiv.org/abs/math/0404108). v2.24.1 `intersect(W,H)` requires H to have one equation. | Intersect a curve with itself and with a transverse line. Keep the common curve in the first case. |
| Project and eliminate | Store source witnesses, the projection and complementary cuts of the generic fiber. Count distinct images. [Hauenstein and Sommese, Sections 1.4 and 2](https://academicweb.nd.edu/~jhauenst/preprints/hsProjectionMembership.pdf). | Project xy = 1 to x. Zero belongs to the closure but has no affine lift. Also project y² = x to x. Two lifts give one image point. |
| Work in projective spaces | Fix one patch per factor. Store the number of cuts per factor and each nonempty slice type. Use multiregeneration and the Segre trace test. [Hauenstein and Rodriguez, Algorithms 3.2 and 4.8, Theorem 6.4](https://arxiv.org/abs/1507.07069). | The twisted cubic graph in projective 3-space × projective 1-space gives 3 points for cuts (1,0) and 1 for (0,1). Preserve both counts. |
| Recover nonreduced support | Use [LVZ deflation](https://arxiv.org/abs/math/0408419) for isolated singularities. For a component, keep a deflated system and a projection that work at generic samples. See [Hauenstein and Wampler, Theorem 5.4](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf). | The double line (x − 1)² = 0 has geometric degree 1 and generic multiplicity 2. [Move the witness](../benchmarks/nag/README.md#move-a-witness-on-a-double-line) to a fresh slice and back. Automate the construction of the reduced support. |
| Find embedded components | Use higher-order deflation, local dual spaces and containment tests. [Leykin, Theorem 3.8 and Algorithm 5.3](https://arxiv.org/abs/0801.3105) explains why a depth limit can give a truncated result. [Noetherian operators](https://arxiv.org/abs/2006.13881) encode further ideal data. | For the ideal generated by z² and z(y + x²), recover the plane z = 0 and detect the embedded parabola. A reduced decomposition has only the plane. |
| Separate local branches | Use local slices, a small neighborhood and local monodromy. [Edwards and Hauenstein](https://arxiv.org/abs/2412.17952). | The globally irreducible curve y² = x²(x + 1) has two local branches at the origin. |
| Find real points and topology | Use a perturbed distance critical system subject to [Hauenstein's Theorem 5](https://arxiv.org/abs/1105.6266). Use separate projection and cell algorithms for topology, as in [Bertini_real](https://academicweb.nd.edu/~cwample1/Preprints/bbhhswBertiniReal.pdf). | Compare x² + y² = 1, 0 and −1 over the reals. Expect a circle, one point and the empty set. A generic real slice can miss the circle. |
| Sample a family and compute its monodromy group | Reuse the regular fiber at generic parameters. Record each loop and its matching permutation. [Duff and Lee](https://arxiv.org/abs/2603.17288) discuss certification. | For x³ = p, a loop once around zero gives a 3-cycle. A loop with zero winding gives the identity. A computed subgroup need not be the full group. |

## Tests from the local collection

The identifiers below are file names without the `.toml` extension.
The values are the expectations in the local collection. Verify them
independently before using them to accept a solver. Only the examples in
the [experiment directory](../benchmarks/nag) have reproduction scripts here.

| Test | Expected result or required check |
|---|---|
| `two_planes_origin_c4` | Two planes of degree 1. The origin belongs to both. Do not count it as an isolated component. |
| `adjacent_minors_2x4` | Three components of dimension 5 with degrees 2, 2 and 4. Check the partition of all eight witnesses. |
| `svw_classic_mixed_dim` | A quadric surface, one cubic curve, three lines and one isolated point. Compare all three generators by dimension. |
| `adjacent_minors_4x4` | At dimension 9 expect four components of degree 4 and eight of degree 2. At dimensions 8 and 7 expect two linear components and one degree-20 component respectively. |
| `breiding2026_rational_curve` | One quartic. Check the denominators at every sample and respect the original domain. |
| `twisted_cubic_p3`, `multiregen_twisted_cubic_graph` | Projective degree 3 in the first case. Multidegrees 3 and 1 in the second. |
| `cyclic4_embedded_points` | Two conics on the reduced support. Check the eight embedded points separately. |
| `kuramoto_4cycle_torus` | Two conics, one line and two isolated points in the torus. Test the two embedded points separately. Reject zero coordinates. |

## Implementation and remaining verification

The [comparisons](../benchmarks/nag/results/decomposition.tsv) cover eight
systems with three seeds and five methods. All 120 runs matched the
known component equations and degrees. The 60 runs on `circle`, `mixed`,
`planes` and `svw` retained partial stages. Successful comparison with these examples
does not establish general completeness. The following list gives the
original priorities and the cases to test as coverage increases.

1. **Witness records and direct slices.** Extend the research calculation
   to validate inputs, handle zero and constant equations, and store
   all unresolved paths. Test affine curves, two intersecting planes,
   a circle with an isolated point and the 11-component example.
2. **Sampling, membership and numerical decomposition.** Add a three-way
   membership result, dimension filtering, orbit diagnostics and fresh
   slice checks. Test incomplete sets, tangent slices, failed transports,
   the odd cubic and a missing whole component.
3. **Regeneration.** Compare the regenerative cascade with *u*-generation.
   Vary equation order, randomization and scaling. Measure starts, moved
   slices, endgames, retries, extra roots and unresolved paths separately.
   Preserve the independent calculation for small reference cases.
4. **Other ambient spaces and geometric operations.** Add projective
   and product slices, diagonal intersections, projections and exclusions.
   Compare each slice type and the reported domain.
5. **Singular structure and real geometry.** Add deflated witnesses,
   local dimension and multiplicity, then embedded components and real
   critical points. Require separate coverage reports for these operations.

For every stage, store the seed, actual slice coefficients, equation order,
random matrices, solver options and precision history. Compare the sorted
degrees per dimension and component membership on a second slice. A count
alone cannot distinguish two conics from a quartic. Publish failed runs
and unresolved candidates with the successful results.
