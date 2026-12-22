# Sources and tests for numerical algebraic geometry

This index covers the public geometry algorithms and the numerical methods
that they use. A reference gives the mathematical method. Some HomotopyContinuation
implementations use a restricted form of that method. The last column
gives the test and its limits.

**Published** means the test uses equations from the cited example.
**Adapted** means the test changes a parameter, a slice, or the problem.
**Derived** means the test has an independent answer that is easy to check.

See the [equations and results](../benchmarks/nag/literature/README.md)
for 114 systems. The [comparison with Bertini and HomotopyContinuation.jl](../benchmarks/nag/README.md)
uses a smaller common set. The [research notes](numerical_algebraic_geometry.md)
give the method selection criteria.

## Witness construction and decomposition

| Method in HomotopyContinuation | Mathematical source | Test and expected result |
|---|---|---|
| Generic slices and square subsystems, `witness_superset` and `witness_set` | [Breiding, Definition 2.2 and Example 2.4](https://arxiv.org/pdf/2608.01966#page=4) and [Duff, Hein and Sottile, Section 3](https://arxiv.org/abs/1812.02851) | Published. The [mixed system](../test/geometry_test.jl) has one surface, two quartics and eight points. Check the original rows after squaring. |
| Classical cascade, `cascade` | [Sommese and Verschelde, Algorithm 1 and equation (5)](https://arxiv.org/pdf/math/9906198#page=4) | Published. The [cascade tests](../test/cascade_test.jl) check the sphere, twisted cubic, three lines and isolated point in [equations (1) and (2)](https://arxiv.org/pdf/math/0503688#page=3). |
| Linear-product regeneration, `regenerate` | [Hauenstein, Sommese and Wampler](https://academicweb.nd.edu/~jhauenst/preprints/hswRegeneration.pdf) and [Hauenstein, Theorem 3.3.2](https://academicweb.nd.edu/~jhauenst/preprints/hauenstein_thesis.pdf#page=53) | Published. [Chen, Example 1.1](https://arxiv.org/pdf/2304.08598#page=1) gives a circle and (2,1). The [geometry tests](../test/geometry_test.jl) also check a repeated factor. |
| Regenerative cascade | [Hauenstein, Sommese and Wampler, Theorem 2.3](https://academicweb.nd.edu/~sommese/preprints/RegenCascade.pdf#page=9) | Published. The [cascade tests](../test/cascade_test.jl) check retained points and starts for the next dimension. Check the three degrees 2, 2 and 4 for the [adjacent minors](https://arxiv.org/pdf/1310.4128#page=4). |
| u-generation and `intersect_hypersurface` | [Duff, Leykin and Rodriguez, Algorithms 2 and 3](https://arxiv.org/pdf/2206.02869#page=7) and [Breiding, Section 5](https://arxiv.org/abs/2608.01966) | Published and derived. Run [Example 1.1](../benchmarks/nag/examples.jl) and the [circle cuts](../test/geometry_test.jl). A second copy of the circle retains it. The cut y = 0 gives two points. |
| Slice monodromy and `decompose` | [Leykin and Verschelde, Algorithm 2.1](https://arxiv.org/pdf/cs/0509067#page=5) | Adapted. [Three quadrics](https://arxiv.org/pdf/2409.09622#page=1) have equal degrees. The [test](../test/literature_test.jl) checks every point against its own factor for each of the five methods. |
| `decompose` for pseudo-witness sets | [Leykin, Rodriguez and Sottile, trace test](https://arxiv.org/abs/1608.00540), projected trace, with the slice monodromy above | Derived. The projection of a curve to [z(z − x³) = 0](../test/pseudo_witness_operations_test.jl) gives degrees 1 and 3 for four seeds. A quartic image of a circle under a polynomial map stays whole. With one image point left on each of two circles, the search restores degrees 2 and 2. |
| Linear trace test | [Leykin, Rodriguez and Sottile, Propositions 3 and 4 and Example 5](https://arxiv.org/pdf/1608.00540#page=4) | Published. Move the [folium](../test/literature_test.jl) to 2y − x = t. The sum of x + 1 is (13 − t)/3 at t = 1, 2, 3. The [odd cubic](../benchmarks/nag/trace.jl) checks a false positive for symmetric samples. |
| Projective charts, `projective_nid` | [Breiding, Section 5.3](https://arxiv.org/abs/2608.01966) | Published. The [survey](../benchmarks/nag/results/literature.tsv) checks a quartic surface and a sextic curve. The [chart test](../test/cascade_test.jl) checks the twisted cubic. A chart can omit a component at infinity. |
| Product charts and `projective_witness_sets` | [Hauenstein and Rodriguez, Examples 4.12 and 6.5](https://arxiv.org/pdf/1507.07069#page=11) | Published. [Count the points](../test/literature_test.jl) for each of four slice types. The [twisted cubic graph](../test/geometry_test.jl) gives 3 and 1. This checks multidegrees only. |

## Operations on components

| Method | Mathematical source | Test and expected result |
|---|---|---|
| `sample` and `move_slice` | [Al-Rashed and Pfister, Example 4.1](https://arxiv.org/abs/1010.3129) | Derived. [Move two witnesses](../test/geometry_test.jl) of a circle to a new line and back. The unordered pair must agree. |
| `sample_points` and `trace_test` | The slice moves and trace test above | Derived. Nine points from the [unit circle](../test/pseudo_witness_operations_test.jl) satisfy its equation, from a witness set and from a pseudo-witness set. The trace vanishes for all points and not for one point. |
| `slice_pseudo_witness` and `intersect_hypersurface` for images | Pull back the equation to the source and test membership | Derived. Decompose the projection to [two circles](../test/pseudo_witness_operations_test.jl) and cut one of them by x = y. Expect two points and none from the other circle. |
| `membership` | [Verschelde, homotopy membership test](https://homepages.math.uic.edu/~jan/Articles/intro.pdf#page=26) | Derived. The [unit circle](../test/geometry_test.jl) contains (1,0) and excludes (0,0). One missing witness must allow an inconclusive result. |
| `diagonal_intersection` and `intersect_witness_sets` | [Sommese, Verschelde and Wampler, Theorem 2.5 and Algorithm 2.6](https://arxiv.org/abs/math/0404108) | Derived. Intersect the unit circle and y = 0 by [product continuation](../test/cascade_test.jl) and by [substitution with membership checks](../test/geometry_test.jl). Expect two points. The product method assumes proper dimension. |
| `project_witness` and `projection_fiber` | [Hauenstein and Sommese, Sections 1.4 and 2](https://academicweb.nd.edu/~jhauenst/preprints/hsProjectionMembership.pdf) | Derived. For [y² = x](../test/geometry_test.jl), two lifts give one image point. For xy = 1, the fiber at x = 0 is empty. The projection closure still contains zero. |
| `tangent_space` and `singular_locus` | [Hauenstein and Wampler, isosingular sets](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf) and [Leykin, Example 4.3](https://arxiv.org/abs/0801.3105) | Published. The [Whitney umbrella](../test/literature_test.jl) has tangent dimensions 3 and 2 at the two test points. For z² and z(y + x²), the [rank drops on a parabola](../test/geometry_test.jl). This alone cannot establish an embedded component. |
| `reduced_support` and `deflate_witness` | [Hauenstein and Wampler, Theorem 5.4](https://academicweb.nd.edu/~cwample1/Preprints/hwIsosingular.pdf#page=14) and [nonreduced witnesses, Example 3.5](https://arxiv.org/pdf/2601.04383#page=10) | Published and derived. The [double circle](../test/literature_test.jl) has geometric degree 2. The [double line](../test/cascade_test.jl) has ranks 0 then 1 and multiplicity 2. Removing explicit powers cannot compute a general radical. |
| Singular witness recovery in `nid` | [Dayton, Example 5](https://arxiv.org/abs/2102.09496), [Zeng, Example 9.2](https://arxiv.org/pdf/2101.09180#page=31), [line incidence, Example 2.3](https://arxiv.org/pdf/2511.21333#page=4) | Published systems. The [seven regression tests](../test/literature_test.jl) check the geometric profiles, local multiplicities, distinct witnesses and numerical traces. The [negative tests](../test/retry_test.jl) reject mismatched path counts and nonisolated roots. |
| `local_algebra` | [Dayton, Li and Zeng, Example 2 and Figure 2](https://arxiv.org/pdf/2103.05738#page=9) | Published. For [x − y + x², x − y + y²](../test/literature_test.jl) at the origin the dimensions are 1, 2, 3, 3. The first repeated dimension gives numerical multiplicity 3. |
| `local_branches` | [Edwards and Hauenstein, Table 1](https://arxiv.org/pdf/2412.17952#page=18) and [Brake, Hauenstein and Vinzant, Example 7](https://arxiv.org/abs/1605.04203) | Published. The [node](../test/literature_test.jl) has two single cycles. Four lines and their sextic perturbation both have four local branches. Only the lines split globally. |
| `critical_points` | [Draisma et al., Section 2](https://arxiv.org/pdf/1309.0049#page=4) | Derived. [Squared distance](../test/geometry_test.jl) from (2,0) to the unit circle has stationary points (±1,0). |
| `real_samples` | [Hauenstein, Theorem 5 and Example 7](https://arxiv.org/pdf/1105.6266#page=8) | Derived. [Circles](../test/cascade_test.jl) with squared radii 1, 0 and −1 give 2, 1 and 0 samples. HomotopyContinuation checks regular stationary points and isolated singular points. This test gives no guarantee for all real components. |

## Numerical methods used by these algorithms

| Method | Source | Test |
|---|---|---|
| Total degree and multihomogeneous starts | [Verschelde, Root Counts and Start Systems](https://homepages.math.uic.edu/~jan/PHCpack/node3.html) | [Start iterators](../test/start_systems_test.jl) check counts against the permanent and solve cyclic and Katsura systems. |
| Polyhedral starts | [Huber and Sturmfels](https://doi.org/10.1090/S0025-5718-1995-1297471-4) and [Li and Wang](https://www.math.kth.se/math/GRU/2007.2008/SF2716/PAPERS/BKK.Li.pdf) | [Start system tests](../test/start_systems_test.jl) separate torus roots from coordinate zeros. |
| Prediction, correction and precision | [Timme, Algorithms 2.7 and 4.3](https://arxiv.org/abs/1902.02968) and [Bates et al.](https://arxiv.org/abs/math/0605105) | [Tracking tests](../test/tracker_test.jl) compare successful paths and precision changes. |
| Power series and Cauchy endgames | [Power series](https://academicweb.nd.edu/~cwample1/Preprints/MSW1992PowerSeriesEndgame.pdf) and [Cauchy integrals](https://academicweb.nd.edu/~cwample1/Preprints/MSW1991CauchyEndgame.pdf) | [Endgame tests](../test/endgame_test.jl) check winding numbers and singular endpoints with each method alone. |
| Isolated root deflation | [Leykin, Verschelde and Zhao](https://arxiv.org/abs/math/0408419) | [Endgame tests](../test/endgame_test.jl) check rank recovery and behavior at infinity. |
| Krawczyk verification, distinct roots and real roots | [Breiding, Rose and Timme, Theorem 3.6](https://arxiv.org/pdf/2011.05000#page=7) | [Certification tests](../test/certification_test.jl) include singular boxes, scaling and higher precision. |
| Certified paths | [Duff and Lee, Algorithms 1 and 2](https://arxiv.org/pdf/2402.07053#page=8) | [Path tests](../test/certified_tracking_test.jl) include difficult paths. [Retry tests](../test/retry_test.jl) check failure and recovery with a step limit. |
| Parameter monodromy and certified permutations | [Duff et al., Algorithm 3.1](https://arxiv.org/abs/1609.08722) and [Duff and Lee, Algorithms 3 to 5](https://arxiv.org/pdf/2603.17288#page=5) | [Graph tests](../test/monodromy_test.jl) and [certified group tests](../test/certified_tracking_test.jl) check fibers and permutations. The [component group tests](../test/component_groups_test.jl) check a transposition on a parabola and a fixed point on a line. |

Checkpoint storage, recovery policy and terminal reporting are HomotopyContinuation features.
Their tests compare [continued calculations](../test/monodromy_restart_test.jl)
with uninterrupted ones, [reject invalid replacements](../test/partition_retry_test.jl)
and [inspect progress events](../test/progress_test.jl).
