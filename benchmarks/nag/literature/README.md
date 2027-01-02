# Numerical decomposition of 114 systems

This directory contains 114 polynomial systems from the literature, for which the irreducible components are known. The [results](../results/literature.tsv) have one row for each system. The [algorithm index](../../../docs/algorithm_tests.md) lists the papers and the tests for the methods we use.

## Repeat the computations

Run the following commands from the root of the repository.

```sh
julia --project=. test/literature_test.jl
julia --project=. benchmarks/nag/literature/run.jl --recovery=/tmp/hc-recovery.tsv > /tmp/hc-results.tsv
julia --project=. benchmarks/nag/literature/run.jl --strict --seed=29 macaulay_pair dayton_ultrasingular_surface_c5
julia --project=. benchmarks/nag/literature/demo.jl alrashed_ex511_spheres_parabolas u_regeneration ./sphere-run
```

The [tests](../../../test/literature_test.jl) check all 442 rows of the input. They compute some of the decompositions, apply several methods to three quadrics, and test the local branches and the separate computation for the central curve. They also contain the seven systems with singular witness points below.

The script [run.jl](run.jl) computes all decompositions and compares them with the known components. Known differences are reported, and there is an error if a result has become worse. With `--strict` there is also an error for partial results, differences and systems that are omitted. The random slices can be changed by `--seed=N` and the maximal number of paths by `--max-paths=N`. A larger number can need more memory and time. The last command stores its results in a directory. If it is called again with the same directory, the computation is continued. See also [Watch a calculation](../../../docs/geometry.md#watch-a-calculation).

## Results

We used Julia 1.13.3, independent slices, the seed 17, one thread and at most 1,024 paths for each square system. The number of paths is estimated from the degrees of the equations before the start solutions are computed.

| Outcome | Previous | Current |
|---|---:|---:|
| Expected counts without a recovery event | 71 | 71 |
| Expected counts after recovery, no remaining warning | 0 | 37 |
| Expected counts with partial coverage | 30 | 0 |
| Different counts with partial coverage | 7 | 0 |
| Over the path limit, equation checks only | 6 | 6 |

In this table, *previous* is the result of an earlier survey, in which the 33 singular witness points below were missing. Three of the 108 computations count points on slices in products of projective spaces. The other 105 compare the dimensions and the degrees of the components. Equal numbers do not prove that the decomposition is complete or that the components are irreducible, and they say nothing about multiplicities.

In the 37 systems with a recovery there were 4,676 paths to components of larger dimension and 105 paths to 33 singular witness points. For four systems at least one slice was solved again. For the others, the existing paths and further tests were sufficient. The numbers of paths in the table below are from a new Julia process. When the computation was repeated in the same process, these numbers were different for three systems. The components, the final classification of the paths and the trace tests were the same.

| System | Cause of the retry | Change |
|---|---|---|
| Spheres and parabolas | 14 failed paths in the first solve | Remove the common sphere factors for the lower slice. Check the original equations again. |
| Quiver with generic coefficients | Four paths in incomplete cycles and 24 uncertain endpoints | Change the endgame or scaling according to the defect on each slice. |
| Frame surface in ten variables | The scaled solve returned large uncertified endpoints | Repeat two layers without automatic scaling. Check the finite roots and the endgame results at infinity. |
| Biprojective example 4.12 | One uncertain endpoint on the (1,1) slice | Repeat that slice without automatic scaling. Use larger slice types to check membership on the other two affected slices. |

The [large systems](large.md) are the six systems that need more than 1,024 paths. They have a separate [script](large.jl) and [results](../results/large.tsv).

## Other seeds

The 37 systems were computed for three seeds with `--strict`. In each case the components and the 33 singular witness points with their multiplicities were the same. Note that the coordinates of the points depend on the slice.

| Seed | Matched | Partial | Paths on larger components | Paths to multiple witnesses |
|---:|---:|---:|---:|---:|
| 17 | 37 | 0 | 4,676 | 105 |
| 29 | 37 | 0 | 4,676 | 105 |
| 43 | 37 | 0 | 4,531 | 105 |

For the quiver system the scaling and the endgame were changed for the seeds 29 and 43, where the Cauchy endgame was used on the same slice. For the seed 43 there were five failed paths in the first solve of Example 5.4 by Al-Rashed and Pfister. By dividing by common factors, 145 paths to a component of larger dimension were avoided.

The computations can be repeated as follows.

```sh
for seed in 29 43
do
  tail -n +2 benchmarks/nag/results/recovery.tsv | cut -f1 | \
    xargs julia --project=. benchmarks/nag/literature/run.jl --strict \
      --seed="$seed" --recovery="/tmp/recovery-$seed.tsv" > "/tmp/results-$seed.tsv"
done
```

## Singular witness points

The following table shows the number of singular witness points for each multiplicity. In the [tests](../../../test/literature_test.jl) the multiplicities are checked on the original slice, as well as the components, the original equations, the certificates and the trace tests.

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

For example, the Macaulay pair has the regular point (−2,2) and the triple root (0,0), so that there are four paths but only two points. For eight of the twelve singular points in Dayton's example the minors of the Jacobian matrix are needed. Two of these minors are zero as polynomials. This is checked by computing their coefficients.

## The table for the recovery

With the option `--recovery` a second table is written. It has one row for each system for which a slice was solved again, membership was tested, a singular point was deflated, or a slice could not be completed. The [table](../results/recovery.tsv) for the computations above contains the following columns.

* `initial_issues`: the number of paths of each kind before the recovery. `retries` lists what was repeated. If the new result is not better, the original slice is used.
* `higher_paths`: the number of paths to components of larger dimension. `deflated_paths` is the number of paths to singular witness points, and `witnesses_by_multiplicity` the number of distinct points. For example, `4=12` means that there are twelve points of multiplicity four.
* `remaining_issues`: the number of paths after the recovery. The system that is solved in the recovery can have a different number of paths. For instance, for the spheres and parabolas the common factors are used to get fewer paths. Therefore, the difference to `initial_issues` is not the number of lost paths.
* `status`: this includes the numerical tests of the decomposition. The value `recovered` means that no warnings are left. See [Recover singular witnesses](../../../docs/geometry.md#recover-singular-witnesses).

## The table for the results

* `probe_error` compares two evaluations of the equations and of a directional derivative. The input is read by [systems.jl](systems.jl), which only accepts names of variables, numbers and arithmetic operations. On the one hand the symbolic system is evaluated, on the other hand the rows are evaluated directly with 256 bits. The Jacobian matrix times a vector is compared with a symmetric difference quotient with step 2⁻⁶⁵. The seeds are 17, 29 and 43. The error is divided by the maximum of 1 and the absolute value, and it must be smaller than 10⁻⁹. Not every mistake in copying the equations can be found by this.
* `expected` and `observed` contain a pair `dimension,degree` for every component. For the three systems in products of projective spaces there are triples, which consist of the numbers of linear equations in each factor and the number of points. Here, only the listed types of slices are compared.
* `points` shows whether all points satisfy the original equations with a scaled residual smaller than 10⁻⁸. For the ordinary decompositions it is also checked that the certified points are distinct and that their number is correct. For products of projective spaces this is already done when the slice is computed. The value `true` does not exclude that points are missing.
* `trace` shows whether all groups that need a trace test have passed it. For products of projective spaces the witness sets are not decomposed, and the value is `missing`. `match` only compares the numbers of points. If a stage was not completed, this can be seen from `status`.
* `nonreduced` and `embedded` mark systems with multiplicities or embedded components. The expected pairs do not contain embedded components, and components are not repeated according to their multiplicity. For the rational curve the denominators are cleared for path tracking, and the witness points must satisfy the original rational equation and y ≠ 1. In the example on the torus points with a zero coordinate are removed. The ideals are not saturated in general.

## Selection of the papers

The script [scan.py](scan.py) searches the text of 698 papers (18,036 pages). The [table](../results/papers.tsv) shows how often each expression was found. In 170 papers there was an expression for decompositions, witness sets or their construction. Note that an expression can also appear in the references only, and that the text of a PDF file can't always be extracted.

```sh
python3 benchmarks/nag/literature/scan.py /path/to/papers > /tmp/hc-papers.tsv
```

For this script Python 3.11 or later, PyMuPDF, the file `catalog.json` and the PDF files are needed. They are not needed for the computations. For each system we give the arXiv number and the section or example. There are 84 systems in [catalog.toml](catalog.toml), which are taken from the [collection of decompositions](../../decomposition/README.md), and 30 systems in [additional.toml](additional.toml). They come from 42 of the papers and from two further sources. The two four-bar linkages have the same equations but different lengths, and their decompositions are different. Different seeds and methods are not counted separately.

## Computations by hand

For some of the systems the components can be verified separately.

* [Al-Rashed and Pfister, Example 5.11](https://arxiv.org/pdf/1010.3129#page=12).
  The three polynomials were multiplied out and agree with the product of the factors. The two spheres give degree 4 in dimension 2. Outside of the spheres there are two parabolas and two lines, and the isolated point is (1,5,7).
* [Brake, Hauenstein and Vinzant, equation (7)](https://arxiv.org/pdf/1605.04203#page=19).
  For t = 4 the seven products xᵢsᵢ are equal. In the [separate computation](central.jl) we first eliminate the eleven linear equations. If the common product is zero, there are 128 cases, which are solved by row reduction over the rational numbers. After homogenizing we get the eleven linear spaces from the paper. Three lines, one plane and one linear space of dimension 3 meet the affine chart. One line, four planes and one linear space of dimension 3 are at infinity. If the product is not zero, we add a variable for its inverse. Then, two generic slices give ten distinct certified points each, which are checked in the original seventeen equations. In the direct computation the three lines must be separated from the curve of degree ten.
* [Edwards and Hauenstein, Table 1](https://arxiv.org/pdf/2412.17952#page=18).
  All six hypersurfaces are included. The largest degree is 59. In [Example 7 of the paper on tropical curves](https://arxiv.org/abs/1605.04203) four lines through a point and an irreducible curve of degree six have the same numbers of local branches. Therefore, the local and the global decomposition are tested separately.
* [Hypersurface arrangements, Examples 1 and 13](https://arxiv.org/abs/2409.09622).
  We take the product of the factors, which defines the union of the complex hypersurfaces. The first example consists of three quadrics and the second of six planes and one cubic. Real regions are not counted.
* [Binomial surface, equation (2)](https://arxiv.org/abs/1201.3401).
  By elimination we get x₀ = x₂⁻³x₃⁻² and x₁ = x₂²x₃. The polygon with vertices (−3,−2), (1,0), (2,1) and (0,1) has normalized area 8, which is the degree.
