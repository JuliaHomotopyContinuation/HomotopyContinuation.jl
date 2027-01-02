# Experiments for numerical irreducible decomposition

In the following experiments we compute decompositions for which the components are known from the equations. Computing the witness points, testing membership and decomposing witness sets are tested separately. The algorithms are explained in the [research report](../../docs/numerical_algebraic_geometry.md).

There are two more collections of experiments. The [paper survey](literature/README.md) contains 114 systems from the literature with their [results](results/literature.tsv), and the [large systems](literature/large.md) are those which need more paths than the limit in the survey. The [restart example](checkpoints.jl) repeats a small computation with two paths and three legs of u-regeneration; see [Restart a computation from a checkpoint](../../docs/checkpoints.md).

All commands are run from the root of the repository. We used macOS on Apple silicon, Julia 1.13.3, one Julia thread and one BLAS thread. The experiments with HomotopyContinuation were repeated with Julia 1.12.6. The seeds are 17, 29 and 43. Note that the same seed gives different random numbers in different programs, and that the witness points depend on the slice. Therefore, one should compare the degrees of the components and test membership.

The results for each seed are in the tables for [Bertini](results/bertini.tsv), [HomotopyContinuation](results/wndr.tsv), [release 2.22.4 and 2.24.1](results/hc.tsv), the [double line](results/double_line.tsv) and the [trace test](results/trace.tsv).

## Running times

The script [api_sweep.jl](api_sweep.jl) measures the functions for witness sets. It checks every result and prints the median time and the allocated memory. The first two calls are not counted.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=1 --startup-file=no --project=. benchmarks/nag/api_sweep.jl
```

The script [shared_factors.jl](shared_factors.jl) measures two decompositions and the intersection of two witness sets for the seeds that are passed as arguments. It checks the dimensions, the degrees, whether the components are irreducible, and the residuals. The result is the median of 11 calls after two calls for compilation. The time for constructing the two witness sets and for the checks is not included.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=1 --startup-file=no --project=. benchmarks/nag/shared_factors.jl 17 0 1 18 19 20
```

To compare two revisions, run the same script for both of them on a computer on which no other programs are running. The input, the seeds and the number of threads are fixed. Nevertheless, two revisions can track different paths, which should be taken into account when comparing the times.

## Examples

The equations are defined in [examples.jl](examples.jl). For the first five systems there are also [input files for Bertini](bertini). Let a = x − 1 and c = x² + y² − 9.

| Input | Equations | Components and degree |
|---|---|---|
| `prefix` | a², a | One reduced line of degree 1. |
| `tie` | a², xa | One reduced line of degree 1, since xa − a² = a. |
| `double` | a² | One line of degree 1 with multiplicity 2. |
| `circle` | c(x + y − 3), c(x − y − 1) | One conic of degree 2 and the isolated point (2,1), where c = −4. See [Chen, Example 1.1](https://arxiv.org/abs/2304.08598). |
| `mixed` | [Breiding, Eq. 1.2](https://arxiv.org/abs/2608.01966) | One surface of degree 2, two curves of degree 4 and eight isolated points. |
| `planes` | xz, xw, yz, yw | Two planes of dimension 2, which intersect in the origin. |
| `adjacent` | Adjacent minors of a 2 × 4 matrix | The matrices of rank one, which have degree 4, and two components of degree 2, where one of the two middle columns is zero. See [Adrovic and Verschelde, Example 2.4](https://arxiv.org/pdf/1310.4128#page=4). |
| `svw` | [Sommese, Verschelde and Wampler, equations 1 and 2](https://arxiv.org/pdf/math/0503688#page=3) | A sphere, a twisted cubic, three lines and the isolated point (½,½,½). |

Let us explain the components of `mixed`. Let p = xy − x² − z + 1 and q = x⁴ + x² − y − 1. The equations are pq(x − 3)(x − 5), pq(y − 3)(y − 5) and p(z − 3)(z − 5). The surface is given by p = 0. Outside of this surface z must be 3 or 5, and for each of the two values q = 0 defines a curve of degree 4. The remaining points are the eight points in {3,5}³. By substituting we see that p ≠ 0 and q ≠ 0 at each of them. Therefore, there are 11 components, and generic slices for dimension 2, 1 and 0 give 2, 8 and 8 points.

## Comparison of the methods

The methods that are available for `nid` and related functions are compared by the following script. The functions are described in the [guide](../../docs/geometry.md).

```sh
julia --project=. -t1 benchmarks/nag/decomposition.jl
```

In the [results](results/decomposition.tsv) the column for the degrees starts with dimension n − 1 and ends with dimension zero, where the dimensions are separated by a slash. There are five methods, eight systems and three seeds. In all 120 computations the components were correct and all groups of points passed the numerical trace test. In the 60 computations for `circle`, `mixed`, `planes` and `svw` at least one stage was marked as partial. A stage can consist of many paths, and it is also partial if an earlier stage was partial. So this is not the number of failed paths.

## Bertini 1.7

We used the serial version of Bertini, which was compiled from the [source](https://bertini.nd.edu/download.html) with GMP 6.3.0 and MPFR 4.2.2. The SHA-256 value of the archive is `4ab961418ebfca15d98fd9a6f3a90e22f778402d5759a8e249016eea350a6d92`.

```sh
cmake -S BertiniSource_v1.7 -B build -DBUILD_PARALLEL=OFF -DCMAKE_PREFIX_PATH=/opt/homebrew
cmake --build build --parallel 5
```

Bertini writes files with fixed names, so that we need a new directory for each run. In the following script `bertini` is the absolute path of the program.

```sh
bertini="$PWD/build/bertini"
runs=$(mktemp -d)
for input in benchmarks/nag/bertini/*.input; do
    name=$(basename "$input" .input)
    for trial in 0-17 1-17 2-17 2-29 2-43; do
        run="$runs/$name-$trial"
        mkdir "$run"
        sed -e "s/WITNESSGENTYPE: 2;/WITNESSGENTYPE: ${trial%-*};/" \
            -e "s/RANDOMSEED: 17;/RANDOMSEED: ${trial#*-};/" "$input" > "$run/input"
        (cd "$run" && "$bertini" > log) || exit 1
    done
done
echo "$runs"
```

Here, `TRACKTYPE: 1` computes a numerical irreducible decomposition and `MPTYPE: 2` selects adaptive precision; see the [Bertini manual](https://bertini.nd.edu/BertiniUsersManual.pdf). In all 25 runs the components had the expected degrees. For `double` the regenerative cascade used one deflation and reported multiplicity 2 in the file `main_data`. The first run of the classical cascade for `mixed` was stopped after 45 seconds. It was successful when it was repeated with a limit of 90 seconds.

The next table shows the number of paths for `mixed` with seed 17. The numbers are taken from the summaries in `log`, and the triples are for codimension 1, 2 and 3.

| `WITNESSGENTYPE` | Main paths | Total main paths | Candidate points | Bad endpoints | Final points |
|---|---|---:|---|---:|---|
| 0, classical cascade | 256, 53, 36 | 345 | 2, 17, 36 | 1 | 2, 8, 8 |
| 1, dimension by dimension | 8, 64, 256 | 328 | 2, 31, 186 | 0 | 2, 8, 8 |
| 2, regenerative cascade | 8, 48, 48 | 104 | 2, 17, 36 | 0 | 2, 8, 8 |

For regeneration, 42 + 36 further moves were needed to prepare the start points. In codimension 1 there were six nonsolutions, which gave 6 × 8 start points for the next step, and in codimension 2 there were twelve, which gave 12 × 4 start points. Bertini removed 9 and 28 superfluous points in the last two steps. The number of main paths does not include the preparation, the removal of superfluous points, the trace test and the decomposition. In the classical cascade one path failed although all degrees are correct. This shows that one should also look at failed paths.

## HomotopyContinuation.jl

The witness sets for every dimension are computed from the equations by the following script.

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project=. benchmarks/nag/direct_slices.jl
```

The script does not use `nid`. For dimension n − k it takes k equations and adds random linear combinations of the other equations. The linear equations for the slice are not changed. The resulting system is solved with a total degree start system, and the numbers of regular, singular, infinite and failed paths are stored. For the regular endpoints it is checked whether they satisfy the original equations. Only distinct regular points that pass this test are decomposed.

In the [results](results/wndr.tsv) the column `degrees` contains the number of points in each group. A dash means that there is no group of regular points, which does not imply that there is no component. A question mark means that the decomposition was not successful. The column `match` shows whether the groups agree with the known components. For this, [examples.jl](examples.jl) evaluates the factors, and compares the number of points and the coordinates of isolated points with an absolute and relative tolerance of 10⁻⁷.

| Input | Runs with the expected regular groups | Remarks |
|---|---:|---|
| `prefix` | 1 of 3 | One undecided point for the seeds 17 and 43. |
| `tie` | 2 of 3 | One undecided point for the seed 43. |
| `double` | 0 of 3 | Two singular paths and no regular point for each seed. |
| `circle` | 3 of 3 | Two points on the conic and the point (2,1). |
| `mixed` | 3 of 3 | Two points on the surface, four on each curve and all eight isolated points. |

In the three undecided cases `certify` was successful when it was called for the original system together with the slice. This is shown in the column `rechecked`. Here, `certify` can use a different square subsystem, and it was not proven that both certificates belong to the same point. Therefore, the points are still counted as undecided.

For `mixed` the number of paths was the same for all three seeds.

| Dimension | Starts | Regular | Singular | At infinity | Failed | Excess among regular | Groups |
|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 8 | 8 | 0 | 0 | 0 | 6 | 2 |
| 1 | 64 | 20 | 24 | 20 | 0 | 12 | 4, 4 |
| 0 | 256 | 8 | 184 | 64 | 0 | 0 | eight singletons |

The total number of 328 paths is the same as for Bertini when each dimension is computed separately. The number of singular endpoints and of paths to infinity is different, because the random combinations and the classification of the endpoints are different. In this experiment the singular endpoints are not used. In general, one needs membership tests, local dimension tests and deflation for them.

### The order of the equations

For equations with multiplicities the result of regeneration can depend on the order of the equations. This was observed with the releases 2.22.4 and 2.24.1 of this package. The following table describes six runs of `nid` for each input and each value of `sorted` (two releases and three seeds). Here, *empty* means that no witness set was returned. In none of the 90 runs there were witness sets that could not be decomposed.

| Input | `sorted=true` (default) | `sorted=false` | `sorted=:randomized` |
|---|---|---|---|
| `prefix` | empty | match | match |
| `tie` | match | match | match |
| `double` | empty | empty | empty |
| `circle` | match | match | match |
| `mixed` | match | match | match |

With `sorted=true` the equations are sorted by increasing degree, and with `sorted=false` the order is not changed. With `sorted=:randomized` they are sorted by decreasing degree and replaced by random linear combinations with an upper triangular matrix. The double line is not reduced, and this case is excluded in [Breiding, Remark 2.5](https://arxiv.org/abs/2608.01966). The ideal of `prefix`, however, is reduced, and the first equation after sorting is the linear one.

To find the reason, witness sets for a² and a were computed on the same slice in release 2.24.1. Each of them consists of one point with x ≈ 1, and the distance between the two points was at most 1.25 × 10⁻¹⁶. For all three seeds the membership test returned `false` for the point on the simple line and the witness set of the double line, and `true` for the converse. In regeneration, membership decides which points are kept in the same dimension, so that the component was lost. It was not determined which step of the path tracking caused the wrong result.

### Move a witness on a double line

```sh
julia --startup-file=no -t1 --project=. benchmarks/nag/double_line.jl
```

In the [experiment for the double line](double_line.jl) the singular endpoints are kept. For every slice there were two paths with the same endpoint. The internal function `deflate_singular!` needed one step to obtain a system for which this point is an isolated regular solution on the slice.

The derivative 2(x − 1) of the equation defines the same line with multiplicity one. With this equation the point was moved to another slice and back. The script checks that x = 1 and that both slices are satisfied. The distance to the original point was at most 4.45 × 10⁻¹⁶. That the multiplicity is two follows from the equation and not from this computation. To do this in general, one has to store a deflated system and a projection that can be used for all slices.

### Trace test on an odd cubic

```sh
julia --startup-file=no -t1 --project=. benchmarks/nag/trace.jl
```

The [experiment for the trace test](trace.jl) uses the curve y = x³ − x and the slice y = 0. The start point is (0,0). The complete witness set also contains (−1,0) and (1,0). The seeds are 1, …, 20, and the limit is the value of `max_loops_no_progress`, i.e., the number of successive loops without new points after which the computation stops.

| Test | Complete with three points | Incomplete | Incorrectly complete |
|---|---:|---:|---:|
| Symmetric translations, limit 5 | 0 | 0 | 20 |
| Asymmetric translations, limit 5 | 13 | 7 | 0 |
| Asymmetric translations, limit 30 | 20 | 0 | 0 |

The symmetric translations were used in commit `9a2d22f`, and the code for the trace was the same in `c4bf68f`. With asymmetric translations and limit 5 the computation stopped once with one point and six times with two points. In each of these cases the trace test showed that the points are not complete. If all three points were given, then the decomposition returned one group that passed the trace test for all 20 seeds. The larger limit is only used in the experiment and in the corresponding test. By default, the limit is 5.

## Membership in a witness set

The script [membership.jl](membership.jl) measures the time and memory of `membership` for 64 points.

```sh
julia --startup-file=no --threads=1 --project=. benchmarks/nag/membership.jl > membership.tsv
```

Each row of the output belongs to one call. The results are checked for every point. There are 15 measurements after three calls for compilation. One should compare the median times and check that the compilation time is zero.

In the first case the 64 points are different points on the parabola, and none of them is on the slice. In the other cases there are points that do not satisfy the equations, the witness points themselves, and points on another component of the same system. In `two_parabolas` the equation is given by its factors, and in `expanded` it is multiplied out. The difference between the two is the time for path tracking when the factors are not known.
