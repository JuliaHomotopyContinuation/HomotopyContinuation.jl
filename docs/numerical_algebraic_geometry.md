# Numerical algebraic geometry in HomotopyContinuation

This is a research and design report from 11 December 2026. It explains the mathematical background for numerical algebraic geometry in HomotopyContinuation.jl, compares the available methods, and describes the plan for the implementation. The word *baseline* refers to the state of the local branch `main` at commit `c4bf68f`, before the methods were implemented. The methods that are available now are described in the [guide](geometry.md), and [checkpoints](checkpoints.md) explains how to restart a computation.

For the experiments we used Bertini 1.7 and the releases 2.22.4 and 2.24.1 of HomotopyContinuation.jl. Below, *the release* means version 2.24.1. The computations can be repeated with the [scripts and instructions for the experiments](../benchmarks/nag/README.md).

## Summary of the plan

Let F be a system of polynomials. We first compute a witness set for each dimension of V(F) from the equations. The original equations and the information about each path are kept. Then, each witness set is decomposed into irreducible components by monodromy, for which code already exists at the baseline.

For the first step we start with two independent methods.

1. For small systems, every dimension is computed separately with its own generic slice. The number of start points is known explicitly, so this method serves as a reference.
2. The regenerative cascade uses the results of one dimension for the next one. It is compared with *u*-regeneration in three steps for sparse systems. Both methods remain available, because one of them can lose paths or lead to an ambiguous rank.

The first goal is the decomposition of the reduced variety in complex affine space. Multiplicities, embedded components, projections, products of projective spaces and real points need separate methods and tests, which are discussed below.

### Results of the experiments

* For the [system with 11 components](../benchmarks/nag/README.md#bertini-17) Bertini tracked 328 main paths when each dimension was computed separately. With regeneration there were 104 main paths and 78 moves for preparing the start points. These numbers do not include the paths for removing superfluous points. For this reason, regeneration has priority as the second method.
* For a line that is given by [two different equations](../benchmarks/nag/README.md#homotopycontinuationjl) the result of the membership test in the release depended on the equation. At the baseline some points were undecided. Therefore, each test should store the system it has used, and a component must not be removed because a move of the slice has failed.
* For an [odd cubic](../benchmarks/nag/README.md#trace-test-on-an-odd-cubic) the trace test gave 20 wrong results for symmetric translations, and none after the correction that is explained below. Seven of the computations still stopped too early with the default limit for the loops. The result of the trace test should therefore be stored separately from the limits for the loops and the number of points.

## Literature and existing implementations

We selected the papers from a local collection of 698 references. Of these, 38 are in the category for positive dimensional varieties and real geometry, but important methods also appear in other categories or outside of the collection. The algorithms were then compared with the papers and with the two implementations. All links below work without the local collection.

There is also a local collection of 84 systems with known decompositions: 73 are affine, 7 projective, 3 multiprojective and 1 is defined on the torus. For 71 of them the isolated components are reduced and there are no embedded components, and 60 of these are affine without excluded points. All files have the correct format. This does not prove that the expected results are correct. The papers and the 84 files are not part of the baseline commit, but the [five example systems](../benchmarks/nag/examples.jl) can be used without them.

### Comparison of the implementations

| Operation | Baseline | Other implementations and consequences for the design |
|---|---|---|
| Start systems | There is an [automatic choice](../src/start_systems/ab_initio.jl) between total degree, multihomogeneous and polyhedral start systems. Systems with more equations than variables are possible. | [Bertini](https://bertini.nd.edu/) has total degree and multihomogeneous start systems, and the [release](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl) also polyhedral ones. After slicing, the existing solvers can be used. |
| Path tracking and endgames | [Precision changes](../src/core/tracking/precision_ladder.jl), a [power series](../src/core/endgame/power_series.jl) and a [Cauchy endgame](../src/core/endgame/cauchy.jl), affine charts and deflation. | Bertini has adaptive multiprecision and both endgames. The [release](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/endgame_tracker.jl) uses valuations and Hermite extrapolation. The classification of each endpoint should be stored separately. |
| Moving a slice | [Intrinsic and extrinsic homotopies for linear subspaces](../src/core/homotopies/subspace_homotopies.jl) track points between two given slices. | Bertini has sampling and membership tests. In the [release](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/witness_set.jl) a witness set consists of the system, the slice and the points. Such a data structure is needed. |
| Computing and decomposing witness sets | [Monodromy for slices](../src/monodromy/linear_subspace.jl) can find more points from one start point, and decomposes a given set of points. | Bertini computes supersets, removes superfluous points and decomposes the result. The [release](https://www.juliahomotopycontinuation.org/guides/nid/) combines regeneration and decomposition. At the baseline the computation of witness supersets and the removal of points are missing. |
| Certification | [Krawczyk boxes](../src/certification/krawczyk.jl), [enclosures of paths](../src/certified_path_tracking/certified_tracker.jl), [permutations and bounds for the trace](../src/certified_path_tracking/certified_monodromy.jl). | A box for a zero refers to one system, and an enclosure of a path to one start point. Neither of them gives the number of components. |

In the existing [benchmark with 11 components](../benchmarks/harness/monodromy_bench.jl) the witness points for the surface and the curves are computed from a formula. It tests the decomposition of 2 and 8 points, but the eight isolated points are not computed. We keep this benchmark for the decomposition step and need another test that starts from the equations.

## From equations to witness sets

### Definition and data

Let X be a union of irreducible components of V(F) in complex affine n-space, all of dimension d, and let k = n − d. A generic slice L is given by d independent linear equations A x = b, so that `codim(L) == d` and `dim(L) == k`. The set P = X ∩ L is finite, and the number of points is the degree of X. The triple (F, L, P) is a witness set for X.

If X is generically reduced, the Jacobian of F at a general witness point has rank k, and the Jacobian of the sliced system has full column rank. Note that a small singular value at a special point is not sufficient for determining the dimension. See [Breiding, Definition 2.2 and Remark 2.5](https://arxiv.org/pdf/2608.01966#page=4).

We propose the following data structures.

| Data structure | Content |
|---|---|
| Problem | The original system, the order of the variables, fixed parameters, the ambient space, groups of variables, charts and excluded zero sets. Every random transformation is stored with its seed. |
| Witness candidate | The original coordinates, possibly the lifted coordinates, the slice, the path, estimates for the rank, residuals, the status of the endpoint, and certificates together with the system they refer to. |
| Witness set | One dimension and one slice, the distinct points, unresolved candidates, information about multiplicities, and the number of start points. The degree and the sum of the multiplicities are different numbers. |
| Decomposition | The witness sets for each dimension, the orbits, the monodromy loops, bounds for the trace, failed paths, rejected candidates and the range of dimensions. A partial computation keeps all unresolved data. |

In dimension zero there are no equations for the slice, and every isolated point is a component. If all equations are zero, V(F) is the whole space. If one equation is a nonzero constant, V(F) is empty. A computation that has failed must be distinguished from both cases.

### Start systems

* For the total degree homotopy we have d linear equations and k randomized equations of degrees D₁, ..., Dₖ. The number of paths is ∏ Dᵢ. This is useful for small comparisons.
* For variable groups of dimensions nⱼ and a matrix D of degrees, the number of paths is the coefficient of ∏ zⱼ^nⱼ in ∏ᵢ(∑ⱼ Dᵢⱼ zⱼ). This is a bound for the grouped problem and not the multidegree of a component. Compare the [implementation](../src/start_systems/mbezout.jl) with the [linear products and iterators of the release](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/total_degree.jl).
* For sparse systems we use mixed cells and binomial start systems. The paths are first tracked to a system with generic coefficients and then to the given coefficients. [Huber and Sturmfels](https://doi.org/10.1090/S0025-5718-1995-1297471-4) consider zeros in the torus. [Li and Wang](https://www.math.kth.se/math/GRU/2007.2008/SF2716/PAPERS/BKK.Li.pdf) give a bound for affine space by adding the origin to the supports. The option `only_torus = true` should only be used if zero coordinates are excluded.
* The form of the polynomials should be kept if possible. For rational functions all original denominators must be stored before they are cancelled. For example, x/x = 1 excludes x = 0. The condition h ≠ 0 can be expressed by the additional equation u h − 1 = 0. However, slices in this larger space can change the degree. To compute the degree of the original variety, the slices must be taken in the original coordinates.

*Radii of the start points.* For Cyclic-5 the coefficients of the target system have absolute value one, and multiplication with a random number on the unit circle must preserve this. With Julia 1.12.6 and the seeds 7 and 17, some radii were 0.9999999999999999, when the absolute value was computed after the multiplication. The [polyhedral solver](../src/polyhedral/polyhedral.jl) now uses the logarithms of the absolute values before the multiplication. For a constant term that was added, the exponent after rounding is used. A [test](../test/start_systems_test.jl) checks all cells for both seeds.

### Three methods for computing candidates

*Dimension by dimension.* For each possible k we sort the equations by decreasing degree, take the first k equations, and add random linear combinations of the others to them. Then, n − k linear equations are added, which are not randomized, and we solve this square system. Each endpoint is tested in the original equations and the equations for the slice, because the square system can have more zeros. Note that isolated points can be lost if k equations are only selected by their rank ([Bassik, Example 1.3](https://arxiv.org/abs/2609.28909)). This method serves as an independent comparison for small systems, and for computing a single dimension. All singular candidates are kept for further tests.

*Classical cascade.* Random linear slices and slack variables are added to the system. We start with an upper bound for the dimension. At each level the points whose slack variables are zero are candidates. The regular points with nonzero slack variables are start points for the next level, where one linear equation is removed. Before the candidates for a lower dimension are counted, we must test whether they lie on components of larger dimension. See [Sommese and Verschelde, Algorithm 1 and Theorem 3](https://arxiv.org/abs/math/9906198).

*Regenerative cascade.* We take random linear combinations of the equations, sorted by decreasing degree. At level k one linear equation is replaced by a product of Dₖ general linear forms. The known points are moved to each of the factors, and the product is deformed to the next equation. Some of the endpoints satisfy all equations of F, and these are the candidates. The other endpoints only satisfy the equations up to this level. They are the start points for the next level. If they were removed, points in lower dimensions would be lost, so it is essential to distinguish the two cases. Ambiguous cases are kept and repeated. See [Hauenstein, Sommese and Wampler on regeneration](https://www3.nd.edu/~jhauenst/preprints/hswRegeneration.pdf) and [RegenerativeCascade, Theorem 2.3](https://www3.nd.edu/~sommese/preprints/RegenCascade.pdf#page=8).

In the [source code of Bertini 1.7](https://bertini.nd.edu/download.html) the default for `WITNESSGENTYPE` is set to 2 in `src/parse_input.c`. In `src/numericalIrredDecomp.c` the value 0 stands for the classical cascade, 1 for separate dimensions and 2 for the regenerative cascade. In the next stages the endpoints are grouped, superfluous points are removed, and the remaining points are deflated and decomposed. See also `src/regen_pos_dim_track.c`, `src/membership_junk.c`, `src/ldt_junk_removal.c` and `src/pureDecomp.c`.

### Equation by equation with an additional variable

The algorithm *u*-regeneration is due to [Duff, Leykin and Rodriguez, Algorithms 2 and 3](https://arxiv.org/pdf/2206.02869#page=7), who call the basic construction *u*-generation. The implementation in HomotopyContinuation.jl is described in [Breiding, Sections 3 and 5](https://arxiv.org/pdf/2608.01966#page=12). The method is related to the cascade in Bertini, but the intermediate sets are different.

Let h be the next equation, of degree e, and consider a witness set of dimension d for the previous equations.

1. We test which witness points satisfy h = 0. The corresponding components are contained in this hypersurface and stay in dimension d. If a test is ambiguous, it is repeated with other generic points.
2. For the remaining points one linear equation ℓ of the slice is removed, and the other d − 1 equations are fixed. For d = 0 the points are tested directly.
3. We introduce a variable u with uᵉ = 1. If there are q remaining points, this gives q e start points. The equation ℓ is replaced by a general linear equation a(x,u) = 0, while the polynomial equations are fixed.
4. Every new start point is checked. If one of them fails, the move is repeated with another a. The number of trials is bounded, and missing points are reported.
5. Now a is fixed, and uᵉ − 1 is deformed to h(x) with a generic complex factor. Then, a is moved to u = c and u is removed. The new candidates have dimension d − 1. In projective coordinates we use uᵉ − ℓ₀(x)ᵉ with a suitable linear form ℓ₀.
6. The results are merged for each dimension, and points on larger components are removed. Each of the previous sets is used once per equation. For this, the old and new sets are stored separately, or the codimensions are processed in descending order.

A single *u*-homotopy has q e paths. In HomotopyContinuation.jl it is divided into three homotopies. To compare the methods one has to count the paths in all three of them, in all trials and in the subsequent monodromy loops. The savings of the original construction therefore do not automatically apply to this implementation.

The [example with three legs](../benchmarks/nag/checkpoints.jl) shows at which points the paths can be saved and checked. In the [checkpoint guide](checkpoints.md#run-the-three-legs-of-u-regeneration) the computation is continued in a second process.

Unresolved paths can be found with `diagnose(D)`. If two paths reach the same regular point, they are tracked again with strict settings. The endpoints of the first homotopy must be valid start points for the second one. If a path fails, or if two endpoints still agree, the whole intersection can be repeated, by default up to five times. Singular endpoints and paths to infinity in the second homotopy are not a reason for repeating it. The result of the last trial is used, and the reports of the earlier ones are kept. A repeated path has the outcome `:numerical`, or `:certified` if the path was certified.

*The order of the equations.* In [Breiding, Theorem 5.1](https://arxiv.org/abs/2608.01966) it is assumed that the intermediate components from which a reduced component arises are themselves reduced. By Proposition 5.3 this can be achieved by multiplying the vector of equations with a generic invertible matrix. However, this can increase the degrees and destroy sparsity. The proposition uses a dense Gaussian matrix, while the release uses a triangular matrix for the equations sorted by degree in the affine case. These two constructions must be distinguished. In projective space the combinations have to be homogeneous. If there are no regular start points, we can't conclude that there are no components.

### Sparse systems and many parameters

[Chen, Section 3](https://arxiv.org/pdf/2304.08598#page=7) changes the path of the coefficients in a polyhedral homotopy. In the unmixed case, where all equations have the same monomials, the paths give points on the reduced components in the torus, one dimension after the other. A point on a component does not determine its degree. For this, we have to move it to an affine slice and complete the witness set. Components in the coordinate hyperplanes need a separate computation. For example, xy = 0 has two components in affine space, but no points in the torus.

For a family F(x,p) we first solve the system for a generic complex parameter p₀, and check whether the number of solutions is correct. Then, the solutions are moved to each of the requested parameters by a [parameter homotopy](../src/core/homotopies/parameter_homotopy.jl). If this fails, another generic parameter is used, up to a fixed number of trials. See [Bates, Brake and Niemerg, Sections 3 and 3.2](https://arxiv.org/pdf/1804.04183#page=9). If F is not linear in p, moving p is different from interpolating between the two systems, and it should be stored which of them was used.

The following examples should be tested at p = 0. For x² = p two solutions coincide, for px = 1 the solution goes to infinity, and for px = 0 there is a new component of positive dimension. In the last case a path from p ≠ 0 only ends at x = 0, so that a separate decomposition is necessary for p = 0.

## Membership, sampling and decomposition

### Membership and sampling

To sample points on a component we move its slice to another generic slice of the same codimension with the [solver for linear subspaces](../src/core/solve/pipeline.jl). If the result is uncertain, we track back and require that the points are mapped one to one. In this way we get generic complex points, but not a uniform distribution on the variety.

For the [homotopy membership test](https://homepages.math.uic.edu/~jan/Articles/intro.pdf#page=26) at a point y we choose a general slice through y and move all witness points of the component to this slice. If an endpoint is singular, an endgame is used. Then, the endpoints are compared with y in a common chart. If y does not satisfy F, it is not contained. The converse is not true, since there can be several components with the same equations.

* If one of the paths ends at y within the estimated error, y is a numerical member. This holds even if other paths have failed.
* If all paths were successful and none of them ends at y, or if an equation is not satisfied, y is not a member.
* In all other cases the test is undecided, for example if witness points are missing, if a path fails, if the slice is not general or if the error bounds overlap. Then, we can try another slice through y.

To remove superfluous candidates, we go from larger to smaller dimensions. A candidate for dimension d is tested for membership in the components of larger dimension. A singular point can lie on such a component, but also on a component with a multiplicity. These two cases can be distinguished by the [local dimension test of Bates, Hauenstein, Peterson and Sommese, Section 3](https://academicweb.nd.edu/~sommese/preprints/BHPSLocalDim.pdf), which uses the growth of truncated dual spaces and a bound for the multiplicity. If the rank or the maximal depth do not allow a decision, the candidate stays undecided. Suitable tests are a double line, and two planes that meet at the origin.

### Monodromy and the trace test

We move the slice along loops that avoid the discriminant and compare the endpoints with the points on the original slice. This gives a permutation, and the orbits are contained in the irreducible components. A claimed permutation must be a bijection, and a path that has failed does not connect two points. If we start with a single point, we can find all points of its component, while all other components are missed. See [Leykin and Verschelde on monodromy breakup](https://arxiv.org/abs/cs/0509067) and [Duff et al. on graphs of parameters](https://arxiv.org/abs/1609.08722).

For a general pencil of slices A x = b + t v let S(t) be the sum of the witness points. If the points belong to a union of components and none of them is missing, S(t) is an affine linear function of t. Hence, the trace test is also passed by a union of several components, and the orbits are needed to decide which points belong together. See [Sommese, Verschelde and Wampler, Theorem 3.6](https://academicweb.nd.edu/~cwample1/Preprints/traces.pdf) and [Leykin, Rodriguez and Sottile, Propositions 3 and 4](https://arxiv.org/pdf/1608.00540#page=4).

The following example is used in a [test](../test/monodromy_test.jl). The curve y = x³ − x and the slice y = 0 have the intersection points x = −1, 0, 1. Near zero the point x(t) that starts at x = 0 satisfies x(−t) = −x(t). Therefore, its symmetric second difference is zero, and this single point passes the trace test for all small symmetric steps, although two points are missing. A higher precision does not help.

For this reason, the numerical test now uses t = 0, 1, ρ with one common complex direction v and a random ρ on the unit circle, not close to ±1. For each point its contribution to

    (S(ρ) − S(0)) − ρ (S(1) − S(0))

is stored. This expression compares two slopes without a division and needs two translations, as before. The test is used when points are found by monodromy, for checking a slice, and for the decomposition. If two orbits are joined, the result for the previous group is no longer valid. The function for certified paths already used asymmetric steps.

In the certified version the expression is enclosed in an interval. If the interval does not contain zero, the trace is not linear. If it contains zero, the upper bound is compared with the tolerance, and the result is `:inconclusive` if the bound is too large. In the [test with parallel lines](../test/certified_tracking_test.jl) the bound was about 4.9 × 10⁻²⁹. The test is passed for the tolerance 10⁻⁶ and is inconclusive for 10⁻¹⁰⁰.

The [implementation in the release](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl#L2113-L2228) does not immediately accept a single point with zero trace. It waits with such points, requires repeated connections between points with small trace, and tests proper subsets. For orbits with more than 12 points only pairs are tested. Before choosing tolerances, these rules should be tested for a line and for a conic that is almost linear.

For a general family of parameters the sum of the solutions is not affine linear. For example, x = p² has a single solution. In this case another construction is needed, such as the [bilinear test](../src/monodromy/driver_and_verify.jl). The auxiliary points in this test must be counted separately, because a missing auxiliary point also leads to a nonzero trace.

## Requirements for reliable results

All points should be stored before some of them are removed, together with the reason for each decision. Then, if a later test fails, it can be repeated with the same data. See [checkpoints for numerical decomposition](checkpoints.md#checkpoints-for-numerical-decomposition).

| Question | What is needed for the answer | What to do otherwise |
|---|---|---|
| Did the solver follow the path? | An enclosure of the path, or numerical tracking with checks for the step size, the precision, the residual and the way back. | Repeat with smaller steps, higher precision or another generic path. Failures are stored. |
| Is the endpoint regular and finite? | The original equations, the chart, the size of a Newton correction after scaling, and the rank of the Jacobian. | Compare endgames in different charts. Singular endpoints, points at infinity and unresolved endpoints are kept separately. |
| Are two points equal? | Disjoint enclosures show that they are different. If one enclosure lies in the region of uniqueness of the other one for the same system, they are equal. | Refine boxes that overlap. Points should not be identified because of a fixed Euclidean distance. |
| Is the point a zero of all equations? | A proof for the complete system, or for a valid reduction together with an argument for the other equations. | The point remains a numerical candidate. It is a difference whether a point was rejected or could not be rejected. |
| Were all zeros found? | A global upper bound that is attained by distinct certified zeros, or another independent argument. | Report the number of zeros and of unresolved paths. |
| Is this one irreducible component? | A generic slice, reliable connections between the points and a trace test. | Report a numerical decomposition or an undecided group, together with the assumptions. |

*Certified paths.* [Duff and Lee, Algorithms 1 and 2](https://arxiv.org/pdf/2402.07053#page=8) use the Krawczyk method for an interval of the path parameter. The enclosure can be centered along the path by a predictor. Consecutive segments must belong to the same path. Note that a certificate for the endpoint alone does not exclude that the tracker has jumped to another path. As a test we can take two paths that come close to each other and then separate. Here, one has to compare which start point belongs to which endpoint, and not only the set of endpoints.

*Rank.* In exact arithmetic a pivot that is zero shows that a matrix is singular. For a small pivot in floating point arithmetic we need the scale and an estimate for the error. In a [test with two equal rows](../test/linear_algebra_test.jl) the product of 0.1 + 0.2i and its rounded reciprocal is slightly smaller than one, and this leads to a pivot that is not zero. Now [BlockTriangularLU](../src/la/block_lu.jl) uses the exact multiplier one for pivot entries that are equal and not zero. If the last entries differ by one floating point step, the pivot is still not zero. Neither of the two results determines the numerical rank of a general Jacobian. For this, estimates after scaling and for a higher precision should be compared.

*Endpoints.* The [paper on the precision in Bertini](https://arxiv.org/abs/math/0605105) relates the required precision to the condition number and the error of the correction. [Timme](https://arxiv.org/abs/1902.02968) combines mixed precision with step size control. If an endpoint seems to be singular, the [power series estimate](https://academicweb.nd.edu/~cwample1/Preprints/MSW1992PowerSeriesEndgame.pdf) after substituting the winding number is compared with the [Cauchy integral](https://academicweb.nd.edu/~cwample1/Preprints/MSW1991CauchyEndgame.pdf) over a closed cycle. The length of the cycle, the radius, the error and the chart are stored. Note that the number of paths or the winding number do not determine the multiplicity of a component.

*More equations than variables.* The correction in a least squares method can be small at a point that is not a zero. For example, for x and x − 1 the sum of squares has a stationary point at x = 1/2. Therefore, all original equations must be tested. If the interval for one equation does not contain zero on a box, there is no zero of F in this box. If all intervals contain zero, the equations can still vanish at different points of the box. In particular, [`excess_solution_check`](../src/certification/square_up.jl) is not a proof that a zero exists. See [Breiding, Rose and Timme](https://arxiv.org/abs/2011.05000) and [Duff, Hein and Sottile, Section 3](https://arxiv.org/abs/1812.02851).

*Uncertain data.* If the parameters are measured, a small perturbation can change the dimension or the multiplicity. The result for the given parameter should be kept. If requested, a close exceptional parameter, its distance and the result there can be reported separately. See [Cobian, Hauenstein and Wampler](https://arxiv.org/abs/2403.18749).

## Further operations

For each of the following operations we give a method and a small example that can be used as a test.

| Operation | Method and source | Example |
|---|---|---|
| Intersect two witness sets | Start on X × Y and move to the diagonal x = y. If the dimension is larger than expected, a cascade is used. [Sommese, Verschelde and Wampler, Theorem 2.5 and Algorithm 2.6](https://arxiv.org/abs/math/0404108). In the release the witness set H in `intersect(W,H)` must be given by a single equation. | The intersection of a curve with itself, which is the curve, and with a transverse line. |
| Projection and elimination | Store the witness points of the source, the projection and the slices of the general fiber. Distinct images are counted. [Hauenstein and Sommese, Sections 1.4 and 2](https://academicweb.nd.edu/~jhauenst/preprints/hsProjectionMembership.pdf). | Project xy = 1 to x. Zero lies in the closure of the image, but it is not the image of a point. For the projection of y² = x to x two points have the same image. |
| Products of projective spaces | Use one affine chart for each factor. Store the number of linear equations for each factor and all types of slices with a nonempty intersection. Use multiregeneration and the trace test for the Segre embedding. [Hauenstein and Rodriguez, Algorithms 3.2 and 4.8, Theorem 6.4](https://arxiv.org/abs/1507.07069). | The graph of the twisted cubic in projective 3-space × projective 1-space has 3 points for slices of type (1,0) and 1 point for (0,1). Both numbers must be stored. |
| Components with multiplicities | Use [deflation by Leykin, Verschelde and Zhao](https://arxiv.org/abs/math/0408419) for isolated points. For a component, store a deflated system and a projection that can be used at generic points. See [Hauenstein and Wampler, Theorem 5.4](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf). | The double line (x − 1)² = 0 has degree 1 and multiplicity 2. The [witness point is moved](../benchmarks/nag/README.md#move-a-witness-on-a-double-line) to another slice and back. The construction of the reduced system should be automatic. |
| Embedded components | Use higher order deflation, local dual spaces and containment tests. [Leykin, Theorem 3.8 and Algorithm 5.3](https://arxiv.org/abs/0801.3105) explains why the result can be incomplete if the depth is bounded. [Noetherian operators](https://arxiv.org/abs/2006.13881) describe further properties of the ideal. | The ideal generated by z² and z(y + x²) has the component z = 0 and an embedded parabola. A decomposition of the reduced variety only consists of the plane. |
| Local branches | Use local slices, a small neighborhood and local monodromy. [Edwards and Hauenstein](https://arxiv.org/abs/2412.17952). | The irreducible curve y² = x²(x + 1) has two local branches at the origin. |
| Real points and topology | Use the critical points of the distance for a perturbed system, under the assumptions of [Hauenstein, Theorem 5](https://arxiv.org/abs/1105.6266). The topology needs other algorithms for projections and cells, see [Bertini_real](https://academicweb.nd.edu/~cwample1/Preprints/bbhhswBertiniReal.pdf). | The real zeros of x² + y² = 1, 0 and −1 are a circle, a point and the empty set. Note that a generic real slice can miss the circle. |
| Families and monodromy groups | Use the regular solutions for generic parameters and store each loop with its permutation. The certification is discussed by [Duff and Lee](https://arxiv.org/abs/2603.17288). | For x³ = p, a loop that goes once around zero gives a 3-cycle, and a loop with winding number zero the identity. The computed group can be a proper subgroup. |

## Examples from the local collection

The names in the following table are the names of the files without the ending `.toml`. The results are those given in the local collection, and they should be verified independently before they are used for testing a solver. Scripts are only available for the examples in the [directory with the experiments](../benchmarks/nag).

| Example | Expected result |
|---|---|
| `two_planes_origin_c4` | Two planes of degree 1. The origin lies on both planes and is not an isolated component. |
| `adjacent_minors_2x4` | Three components of dimension 5 with degrees 2, 2 and 4. The decomposition of all eight witness points should be checked. |
| `svw_classic_mixed_dim` | A quadric surface, a cubic curve, three lines and an isolated point. The three methods for computing candidates should be compared for each dimension. |
| `adjacent_minors_4x4` | In dimension 9 there are four components of degree 4 and eight of degree 2. There are two linear components in dimension 8 and one component of degree 20 in dimension 7. |
| `breiding2026_rational_curve` | One curve of degree 4. The denominators must be checked at every point, and the original domain must be respected. |
| `twisted_cubic_p3`, `multiregen_twisted_cubic_graph` | A projective curve of degree 3 in the first case, and the multidegrees 3 and 1 in the second. |
| `cyclic4_embedded_points` | The reduced variety consists of two conics. The eight embedded points should be checked separately. |
| `kuramoto_4cycle_torus` | Two conics, one line and two isolated points in the torus. The two embedded points should be tested separately, and points with a zero coordinate must be excluded. |

## Implementation and further tests

The [comparison](../benchmarks/nag/results/decomposition.tsv) contains eight systems, three seeds and five methods. In all 120 runs the components and their degrees were correct. The 60 runs for `circle`, `mixed`, `planes` and `svw` also stored the intermediate stages. These examples do not show that the result is complete in general.

The following list contains the original priorities of the plan and the cases that should be tested.

1. *Witness sets and direct slices.* Check the input, treat zero and constant equations, and store all unresolved paths. Tests are affine curves, two planes that intersect, a circle with an isolated point and the system with 11 components.
2. *Sampling, membership and decomposition.* Add a membership test with three possible results, the removal of superfluous points, information about the orbits, and checks on another slice. Tests are incomplete witness sets, tangent slices, moves that fail, the odd cubic and a missing component.
3. *Regeneration.* Compare the regenerative cascade with *u*-generation for different orders of the equations, randomizations and scalings. The start points, moves of slices, endgames, repetitions, superfluous zeros and unresolved paths should be counted separately. The independent method is kept for small systems.
4. *Other ambient spaces and geometric operations.* Add slices for projective space and for products, intersections with the diagonal, projections and excluded sets. Each type of slice and the domain of the result should be compared.
5. *Singularities and real geometry.* Add deflated witness sets, the local dimension and the multiplicity, and later embedded components and real critical points. For each of these operations it should be reported separately what is covered.

For every stage we store the seed, the coefficients of the slices, the order of the equations, the random matrices, the options of the solver and the precision. The results are compared by the sorted degrees in each dimension and by membership tests on a second slice. The number of points is not sufficient, since it can't distinguish two conics from a quartic. Runs that have failed and unresolved candidates should be published together with the successful results.
