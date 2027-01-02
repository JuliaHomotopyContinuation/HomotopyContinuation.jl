# Six large systems

For six of the systems in the [survey](README.md) more than 1,024 paths are needed. The script [large.jl](large.jl) computes their components in all dimensions. The known components are only used to check the output. The [results](../results/large.tsv) contain both seeds and the numbers of all paths that were not successful.

| System | Dimensions and degrees | Components | Witness points |
|---|---|---:|---:|
| Gr(2,6) | Dimension 8, degree 14 | 1 | 14 |
| Y5 | Dimension 5, degree 56 | 1 | 56 |
| Hilb²(P²) | Dimension 4, degree 21 | 1 | 21 |
| Rank-four skew matrix locus | Dimension 3, degree 45 | 1 | 45 |
| Factor analysis | Degree 8 curve and four isolated points | 5 | 12 |
| Spherical 12-bar linkage | Two threefolds, 34 surfaces and eight curves | 44 | 436 |
| **Total per seed** | | **53** | **584** |

For both seeds the numbers and the degrees of the components were correct. All points satisfy the equations, and all trace tests were passed. In each run 24,806 paths were tracked for preparing the start points and for the intersections.

| Seed | Monodromy paths | Singular endpoints | Paths to infinity | Endgame failures | Maximum scaled residual |
|---:|---:|---:|---:|---:|---:|
| 17 | 10,034 | 2,513 | 2,947 | 10 | 2.303 × 10⁻¹⁴ |
| 29 | 10,598 | 2,513 | 2,948 | 12 | 4.003 × 10⁻¹⁴ |

## Repeat the computations

We used Julia 1.13.3 with four threads and one BLAS thread. Run the following commands from the root of the repository. The second command computes a single system.

```sh
julia --project=. -O0 -t4 benchmarks/nag/literature/large.jl > /tmp/hc-large.tsv
julia --project=. -O0 -t4 benchmarks/nag/literature/large.jl cubic_12bar_spherical_linkage
```

The seeds are 17 and 29, and there are at most 131,072 paths for each intersection. The results of completed stages are stored in `benchmarks/cache/nag-large/`, with one directory for each system, method, seed and choice of the equations. If the command is called again, they are used; see [Restart a computation from a checkpoint](../../../docs/checkpoints.md).

## The table for the results

The column `observed` contains a pair of dimension and degree for each component. They are compared with the pairs in [catalog.toml](catalog.toml). It is also checked that the points on each slice are distinct. The original equations are evaluated with 256 bits, where the residual in each row is divided by the maximum of one and a bound for the absolute values of the terms. It must be smaller than 10⁻⁸. For components of positive dimension a trace test is computed.

In all six systems there are paths for which the endpoint could not be used. The column `unresolved` contains the numbers of singular endpoints, of paths to infinity and of failures in the endgame. The column `path_legs` is the number of paths for the preparation and for the intersections. The paths and loops for monodromy are counted separately. Paths that were read from a checkpoint are included.

There is an error if the components, the points or the trace tests are not correct. If these tests are passed but paths have failed, the result is still marked as partial. Recall that these tests do not prove that the decomposition is complete or that the components are irreducible. For systems with more equations than variables see also the [remarks on certification](../../../docs/geometry.md#certification).

## Remarks on the systems

* Projective systems. For Gr(2,6) regeneration uses the first 15 quadrics. These and the other quadrics are replaced separately by linear combinations with triangular matrices, whose diagonal entries are one, so that the zero set does not change. With the original order of the equations a step in the preparation was not successful for Gr(2,6). For Y5 and Hilb²(P²) the regenerative cascade could not verify that the regular points in an intermediate step are distinct. In the script the original quadrics are checked with the same affine chart and slice. Independent slices for the dimensions 8, 5 and 4 gave the same degrees for the seed 17.
* Skew matrix. The regenerative cascade found 45 points, and an independent slice in dimension 3 gave the same degree. With independent slices in all dimensions there was one failed path in dimension 0.
* Factor analysis. For regeneration with the original equations there were 10 failures in the endgame for the seed 17 and 12 for the seed 29. Independent slices for the seed 17 gave the same components with seven failed paths. With the equations below we get the same components without failed paths. All 12 points also satisfy the original equations on the slice.
* Linkage. Here, regeneration uses all 17 equations. The two threefolds have degree 8 each, the total degree of the surfaces is 384, and the total degree of the curves is 36. For the seed 29 there were 13 points on the surfaces for which the trace test was inconclusive. After the computation was continued with a limit of 120 loops without progress, all groups were decided. This took 6.4 seconds without the time for computing the witness points. When the computation was repeated for both seeds, 171 checkpoints were used for each of them, and no new loops were needed. In another computation for the seed 17 the equations of the spheres were subtracted from the equations for the distances, such that four equations become linear. The result were the same 44 components.

## Verify the curves of the linkage

The decomposition can be [verified](../../../docs/geometry.md#check-component-groups-after-decomposition) by certified monodromy loops. The script [linkage_groups.jl](linkage_groups.jl) does this for the curves of the linkage. It uses the checkpoints from above.

```sh
julia --project=. -O0 -t4 benchmarks/nag/literature/linkage_groups.jl
```

For each of the two seeds all 540 paths, i.e., 15 loops for the 36 points, were certified. The [results](../results/linkage_groups.tsv) have one row for every curve in the order of the decomposition.

| Curves | Degree of each curve | Group on each curve | Order of each group |
|---:|---:|---|---:|
| 6 | 4 | S4 | 24 |
| 2 | 6 | S6 | 720 |

The computation was repeated for the first slice with the seed 29 for the loops, and the groups were the same. The comparison of the permutations of all witness points was inconclusive after 15 loops and successful after 24 loops.

This proves that the points in each group lie on the same component. It does not prove that the witness sets are complete. For the surfaces and the threefolds there are more equations than variables on the slice, and the groups were not verified.

## Factor analysis

We explain how the components can be computed by hand. Let X = [[a,b],[b,d]] be the covariance matrix, C = [[2,1],[1,3]] the data matrix and β the loading vector. By the equation for the determinant, X is invertible. Let S = X⁻¹(X − C)X⁻¹. The last four equations say that τᵢ Sᵢᵢ = 0 for each i and that Sβ = 0.

If β = 0, then X is diagonal by the covariance equations and both τᵢ are nonzero. The two equations for the diagonal of S give a = 2 and d = 3. If β ≠ 0, then at least one τᵢ is nonzero, since X has rank two. If both are nonzero, then the diagonal entries of S vanish, and Sβ = 0 implies that the other entry vanishes, too. If one τᵢ is zero, then the corresponding entry of β is nonzero. Again, the other diagonal entry of S vanishes, and Sβ = 0 implies S = 0. Hence, X = C if β ≠ 0.

Therefore, we can keep the first three covariance equations and replace the other five equations by a − 2, d − 3, 30γ − 5 − b, β₁(b − 1) and β₂(b − 1). Both cases satisfy these equations. In the computation we used independent slices with the seed 17, and the points were checked in all eight original equations.
