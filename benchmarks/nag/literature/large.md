# Six systems above the survey limit

The [driver](large.jl) searches all dimensions for the six systems that
exceeded the [survey](README.md) limit of 1,024 paths. It uses the reference
profiles only to check the output. The [results](../results/large.tsv)
include both seeds and all path warnings.

| System | Dimensions and degrees | Components | Witness points |
|---|---|---:|---:|
| Gr(2,6) | Dimension 8, degree 14 | 1 | 14 |
| Y5 | Dimension 5, degree 56 | 1 | 56 |
| Hilb²(P²) | Dimension 4, degree 21 | 1 | 21 |
| Rank-four skew matrix locus | Dimension 3, degree 45 | 1 | 45 |
| Factor analysis | Degree 8 curve and four isolated points | 5 | 12 |
| Spherical 12-bar linkage | Two threefolds, 34 surfaces and eight curves | 44 | 436 |
| **Total per seed** | | **53** | **584** |

Both seeds gave the reference component counts and degrees. All point
checks and applicable numerical trace tests passed. Each run included
24,806 preparation and intersection paths across the six systems.

| Seed | Monodromy paths | Singular endpoints | Paths to infinity | Endgame failures | Maximum scaled residual |
|---:|---:|---:|---:|---:|---:|
| 17 | 10,034 | 2,513 | 2,947 | 10 | 2.303 × 10⁻¹⁴ |
| 29 | 10,598 | 2,513 | 2,948 | 12 | 4.003 × 10⁻¹⁴ |

## Repeat the runs

Use Julia 1.13.3 with four threads. The driver sets one BLAS thread.
Run these commands from the repository root. The second command selects
one system.

```sh
julia --project=. -O0 -t4 benchmarks/nag/literature/large.jl > /tmp/hc-large.tsv
julia --project=. -O0 -t4 benchmarks/nag/literature/large.jl cubic_12bar_spherical_linkage
```

The driver uses seeds 17 and 29. It sets a limit of 131,072 paths per cut.
Repeat the command to reuse checkpoints in `benchmarks/cache/nag-large/`.
Each directory identifies the system, method, seed and equation choice.
The [checkpoint guide](../../../docs/checkpoints.md) describes the restart checks.

## Read the results

Each pair in `observed` gives the dimension and degree of one component.
The driver compares all pairs with the [catalog](catalog.toml). It checks
the distinct points on each slice and evaluates all original equations
in 256-bit arithmetic. It divides each residual by the larger of one and
the bound on the magnitude of the terms in that row. The limit is 10⁻⁸.
The numerical trace test applies to the positive-dimensional groups.

All full searches have partial path coverage. The `unresolved` column
separates singular endpoints, paths to infinity and endgame failures.
The `path_legs` column counts preparation and intersection paths. The
monodromy columns count paths and loops separately. A restart can reuse
these paths. The counts include that work.

The driver fails if the profile, point checks or trace tests disagree.
It preserves a partial status even when those checks pass. These checks
do not prove completeness or irreducibility. For overdetermined systems,
the [certification limits](../../../docs/geometry.md) also apply.

## Method checks

* **Projective systems.** Regeneration uses the first 15 quadrics for
  Gr(2,6). It mixes those rows and the remaining quadrics separately.
  Each triangular matrix has diagonal entries equal to one. This preserves
  the zero set. In the original order, a preparation step for Gr(2,6)
  failed validation. In separate cascade runs for Y5 and Hilb²(P²), the
  solver could not verify distinct regular points at an intermediate step.
  The driver checks the original quadrics again with the same
  affine chart and slice. Independent slices at dimensions 8, 5 and 4
  gave the same degrees at seed 17.
* **Skew matrix.** The regenerative cascade found 45 points. An independent
  slice at dimension 3 gave the same degree. An additional search with
  independent slices in all dimensions left one failed path at dimension 0.
* **Factor analysis.** Regeneration on the original rows recorded 10
  endgame failures at seed 17 and 12 at seed 29. Independent slices at
  seed 17 gave the same components with seven failed paths. A separate
  reduction gave the same profile without remaining warnings. All 12
  points passed a second check on the original sliced equations.
* **Linkage.** Regeneration uses all 17 original equations. The two
  threefolds have degree 8 each. The surfaces have total degree 384
  and the curves have total degree 36. At seed 29, the first partition
  left 13 surface points in groups with inconclusive traces. Restarting
  with a limit of 120 loops without progress resolved the groups in
  6.4 seconds on the test machine. This time excludes the initial solve.
  A subsequent replay for each seed reused 171 checkpoints and resumed
  the monodromy search in all three dimensions. It needed no new loops.
  An independent run at seed 17 subtracted the sphere equations from
  the distance equations. This made four rows linear and gave the same
  44 components.

## Verify the linkage curve groups

The [optional check](../../../docs/geometry.md#check-component-groups-after-decomposition)
uses certified loops after numerical discovery. The [linkage experiment](linkage_groups.jl)
reuses the decomposition checkpoints.

```sh
julia --project=. -O0 -t4 benchmarks/nag/literature/linkage_groups.jl
```

For each slice seed, 15 loops certified all 540 paths on the 36 curve
witnesses. The [results](../results/linkage_groups.tsv) give one row per
curve in decomposition order.

| Curves | Degree of each curve | Group on each curve | Order of each group |
|---:|---:|---|---:|
| 6 | 4 | S4 | 24 |
| 2 | 6 | S6 | 720 |

The extra generator check kept the first slice fixed and changed the
loop seed to 29. The component groups stayed the same. The comparison
of the proposed permutations on the full witness set was inconclusive
after 15 loops. It passed after 24 loops.

This proof applies to the reported curve witnesses. It does not establish
completeness of the fiber. The surface and threefold slices have more
equations than variables. Their groups remain unverified.

## Independent check for factor analysis

Write the covariance matrix as X = [[a,b],[b,d]], the data matrix as
C = [[2,1],[1,3]] and the loading vector as β. The determinant equation
makes X invertible. Put S = X⁻¹(X − C)X⁻¹. The last four equations require
τᵢ Sᵢᵢ = 0 for each i and Sβ = 0.

If β = 0, the covariance equations make X diagonal. Both τ entries must
be nonzero. The two diagonal score equations give a = 2 and d = 3.
If β ≠ 0, at least one τ entry is nonzero because X has rank two.
If both are nonzero, both diagonal entries of S vanish. Then Sβ = 0
forces the off-diagonal entry to vanish. If one τ entry is zero, the
corresponding loading must be nonzero. The other diagonal score and
Sβ = 0 again give S = 0. Thus X = C in this case.

Keep the first three covariance equations. Replace the other five rows
with a − 2, d − 3, 30γ − 5 − b, β₁(b − 1) and β₂(b − 1).
These equations describe both cases. The check used independent slices
with seed 17 and checked the points against all eight original rows.
