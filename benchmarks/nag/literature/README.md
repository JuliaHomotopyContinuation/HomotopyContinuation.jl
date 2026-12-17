# Numerical decomposition of 114 systems

The [results](../results/literature.tsv) give one row per system.
The [algorithm index](../../../docs/algorithm_tests.md) links the methods
to the papers and executable tests. The inputs have no PDF dependency.

## Reproduce the checks

Run these commands from the repository root with the project installed.

```sh
julia --project=. test/literature_test.jl
julia --project=. benchmarks/nag/literature/run.jl --recovery=/tmp/hc-recovery.tsv > /tmp/hc-results.tsv
julia --project=. benchmarks/nag/literature/run.jl --strict --seed=29 macaulay_pair dayton_ultrasingular_surface_c5
julia --project=. benchmarks/nag/literature/demo.jl alrashed_ex511_spheres_parabolas regenerative_cascade ./sphere-run
```

The [default tests](../../../test/literature_test.jl) check all 442 rows.
They run selected decompositions, all five methods on three quadrics,
local branch tests and the independent central curve calculation.
They also test all seven systems that previously lost multiple witnesses.
The [survey](run.jl) runs the full comparison. It checks each result
against the recorded answers. It reports known differences and fails on
regressions. Use `--strict` to reject partial results, differences and
skipped systems. Use `--seed=N` to change the random slices.
Use `--max-paths=N` to change the path limit. A higher limit can
increase memory use and run time. Run the demo again with the same
directory to reuse work.
See the [terminal guide](../../../docs/geometry.md#watch-a-calculation).

## Results

The survey used Julia 1.13.3, the independent slice method, seed 17,
one worker and a limit of 1,024 paths per square start. The limit uses
a conservative product of degrees. The survey does not try to allocate
a large start set to find out if it fits.

| Outcome | Previous | Current |
|---|---:|---:|
| Expected counts without a recovery event | 71 | 71 |
| Expected counts after recovery, no remaining warning | 0 | 37 |
| Expected counts with partial coverage | 30 | 0 |
| Different counts with partial coverage | 7 | 0 |
| Over the path limit, equation checks only | 6 | 6 |

The 108 calculations include three tests of multiprojective slice counts.
The other 105 compare component dimensions and degrees. A match does
not certify completeness, irreducibility, or scheme multiplicity.

In the 37 affected systems, the selected solves had 4,676 paths to
components of larger dimension. Another 105 paths led to 33 multiple
witnesses. Four systems required a new square solve for at least one
slice. The others used the existing path records and additional checks.
The initial counts below come from a fresh Julia process. A second run
in an existing process gave different initial path counts on three systems.
Both runs gave the same component profiles, final path classifications
in the recovery table and trace results.

| System | Cause of the retry | Change |
|---|---|---|
| Spheres and parabolas | 14 failed paths in the first solve | Remove the common sphere factors for the lower slice. Check the original equations again. |
| Quiver with generic coefficients | Four paths in incomplete cycles and 24 uncertain endpoints | Change the endgame or scaling according to the defect on each slice. |
| Frame surface in ten variables | The scaled solve returned large uncertified endpoints | Repeat two layers without automatic scaling. Check the finite roots and the endgame results at infinity. |
| Biprojective example 4.12 | One uncertain endpoint on the (1,1) slice | Repeat that slice without automatic scaling. Use larger slice types to check membership on the other two affected slices. |

The [large-system runs](large.md) cover the six systems above the path
limit. They use a separate [driver](large.jl) and [results file](../results/large.tsv).

## Repeat the affected systems with another seed

All 37 systems passed the strict comparison at all three seeds. Each run
recovered the same 33 witnesses by multiplicity and gave the same component
profiles. Coordinates on different slices can differ.

| Seed | Matched | Partial | Paths on larger components | Paths to multiple witnesses |
|---:|---:|---:|---:|---:|
| 17 | 37 | 0 | 4,676 | 105 |
| 29 | 37 | 0 | 4,676 | 105 |
| 43 | 37 | 0 | 4,531 | 105 |

At seeds 29 and 43 the quiver system required a change of scaling and
a Cauchy endgame on the same slice. At seed 43 five paths failed on
the first solve of Al-Rashed and Pfister, Example 5.4. The cofactor
retry avoided 145 paths to a component of larger dimension.

Use the system names from the recovery report to repeat the checks.
A strict run fails on any unresolved stage, incorrect profile, failed
point or trace check, or skipped system.

```sh
for seed in 29 43
do
  tail -n +2 benchmarks/nag/results/recovery.tsv | cut -f1 | \
    xargs julia --project=. benchmarks/nag/literature/run.jl --strict \
      --seed="$seed" --recovery="/tmp/recovery-$seed.tsv" > "/tmp/results-$seed.tsv"
done
```

## Singular roots and components

The previous survey lost 33 witnesses in seven systems. The following
table gives the number of distinct witnesses recovered at each multiplicity.
The [regression tests](../../../test/literature_test.jl) check each
multiplicity on the original slice. They also check the full component
profile, the original equations, certification and numerical traces.

| System and source | Double | Triple | Quadruple |
|---|---:|---:|---:|
| [Al-Rashed and Pfister, Example 5.3](https://arxiv.org/abs/1010.3129) | 2 | 0 | 0 |
| [Double real line, Section 8.2](https://arxiv.org/abs/1602.00700) | 1 | 0 | 0 |
| [Dayton, Example 5](https://arxiv.org/abs/2102.09496) | 0 | 0 | 12 |
| [Hoşten–Shapiro binomial system, Section 4](https://arxiv.org/abs/1310.4128) | 2 | 0 | 1 |
| [Lines in three dimensions, Example 2.3](https://arxiv.org/abs/2511.21333) | 8 | 0 | 0 |
| [Macaulay pair, Example 2](https://arxiv.org/pdf/2103.05738#page=9) | 0 | 1 | 0 |
| [Zeng, Example 9.2](https://arxiv.org/pdf/2101.09180#page=31) | 0 | 0 | 6 |
| Total | 13 | 1 | 19 |

For example, the Macaulay pair gives the regular point (−2,2) and the
triple root (0,0). There are four paths and two geometric points. The
Dayton system requires Jacobian minors for eight of the twelve multiple
witnesses. Two minors vanish identically. HomotopyContinuation checks the polynomial
coefficients before discarding a zero minor.

## Read the recovery report

The optional `--recovery` file gives one row for each system with a
slice retry, a membership check, a regularization or an unresolved slice.
Compare the [recorded report](../results/recovery.tsv) with the
[component counts](../results/literature.tsv).

* `initial_issues` gives the path counts before the extra checks.
  `retries` lists the actions taken on complete slices. A rejected
  attempt leaves the original slice in use.
* `higher_paths` counts paths to components of larger dimension.
  `deflated_paths` counts paths to the recovered multiple witnesses.
  `witnesses_by_multiplicity` counts distinct points. For example,
  `4=12` means twelve points of multiplicity four.
* `remaining_issues` gives the path counts after recovery. The selected
  solve can have a different path count. For example, the lower slice in
  the spheres and parabolas system uses the common factors to reduce
  the number of paths. Subtracting the final counts from the initial
  counts does not give a count of lost paths.
* `status` includes the numerical partition checks. Read `recovered`
  as a numerical result with no remaining warning. See the
  [acceptance checks](../../../docs/geometry.md#recover-singular-witnesses).

## How to read a result

* `probe_error` is the largest scaled error in a value or a directional
  derivative. The [reader](systems.jl) accepts only listed names, numbers
  and arithmetic. It builds a symbolic system and evaluates the input rows
  separately with 256-bit scalar arithmetic. It compares the Jacobian times
  a direction with a centered difference at step 2⁻⁶⁵. The three seeds
  are 17, 29 and 43. The error scale is the larger of 1 and the magnitude
  of the reference value. The limit is 10⁻⁹. This checks evaluation and
  differentiation. It cannot detect every transcription error.
* `expected` and `observed` contain one `dimension,degree` pair per
  geometric component. Equal pairs can occur more than once. For the three
  multiprojective systems the triples give two cut counts and a point count.
  The survey compares only the listed slice types. A Segre degree cannot
  replace a multidegree.
* `points` checks the original equations at every retained witness with
  a scaled residual limit of 10⁻⁸. For ordinary decompositions it also
  checks the count and distinctness of certified points on each slice.
  For a multiprojective slice, HomotopyContinuation already checks the points before
  returning them. A true value does not account for missing witnesses.
* `trace` checks the numerical verdict for every returned group that
  requires a trace. The multiprojective tests have no partition and show
  `missing`. `match` compares only the counts. The `status` column retains
  unresolved stages even if both checks pass.
* `nonreduced` and `embedded` mark special inputs. The expected pairs
  omit embedded components and do not repeat components by multiplicity.
  The rational curve uses the cleared equation during tracking. Its
  witnesses must satisfy the original rational equation and avoid y = 1.
  The torus example rejects zero coordinates. These checks do not implement
  general ideal saturation.

## Paper selection

[scan.py](scan.py) searches the full text of the 698 local papers
(18,036 pages). The [paper table](../results/papers.tsv) records the
counts for each search expression. The search found 170 papers with a
decomposition, witness or construction term. A keyword can occur only
in a reference. A zero count can also result from PDF text extraction.

```sh
python3 benchmarks/nag/literature/scan.py /path/to/papers > /tmp/hc-papers.tsv
```

The optional scan requires Python 3.11 or later, PyMuPDF, `catalog.json`
and the indexed PDFs. Each input names the paper by arXiv identifier
and gives the section or example. The [catalog inputs](catalog.toml)
preserve 84 systems and their reference counts from the local decomposition
collection. The [additional inputs](additional.toml) supply 30 more.
The full collection represents 42 indexed papers and two additional
primary sources. The two four-bar specializations share a formula but
use different lengths and have different decompositions. Seeds, methods
and restarts do not increase the count.

## Selected independent checks

* [Al-Rashed and Pfister, Example 5.11](https://arxiv.org/pdf/1010.3129#page=12).
  The three expanded polynomials agree exactly with the factored input.
  The two common sphere factors give degree 4 in dimension 2.
  Outside the spheres the curve components are two parabolas and two
  lines. The isolated point is (1,5,7).
* [Brake, Hauenstein and Vinzant, equation (7)](https://arxiv.org/pdf/1605.04203#page=19).
  For t = 4 the seven products xᵢsᵢ are equal. The [independent calculation](central.jl)
  eliminates the eleven linear rows and uses exact rational row reduction
  for all 128 choices with common product zero. Homogenizing the remaining
  forms gives the eleven linear spaces described in the paper. Three lines,
  one plane and one linear 3-space meet the affine chart. One line,
  four planes and one linear 3-space lie at infinity. For nonzero product
  a reciprocal variable excludes all those spaces. Two different generic
  slices each give ten distinct certified roots. Lift each root and check
  the original seventeen equations. The direct affine calculation must
  also separate the three lines from the degree-ten curve.
* [Edwards and Hauenstein, Table 1](https://arxiv.org/pdf/2412.17952#page=18).
  All six hypersurfaces are present. The highest degree is 59. In
  [Example 7 of the tropical curves paper](https://arxiv.org/abs/1605.04203),
  four concurrent lines and an irreducible sextic have the same local
  branch counts. The tests check local cycles and global groups separately.
* [Hypersurface arrangements, Examples 1 and 13](https://arxiv.org/abs/2409.09622).
  Products of the listed factors define complex unions for these tests.
  One union has three quadrics. The other has six planes and one cubic.
  The tests do not count real regions.
* [Binomial surface, equation (2)](https://arxiv.org/abs/1201.3401).
  Elimination gives x₀ = x₂⁻³x₃⁻² and x₁ = x₂²x₃. The exponent polygon
  with vertices (−3,−2), (1,0), (2,1) and (0,1) has normalized area 8.
  This gives the reference degree.
