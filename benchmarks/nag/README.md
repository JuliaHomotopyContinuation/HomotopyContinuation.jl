# Numerical decomposition experiments

Run the [NAG interface benchmark](api_sweep.jl) from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=1 --startup-file=no --project=. benchmarks/nag/api_sweep.jl
```

The script checks each result before it reports the median time and
allocated bytes. It omits two warm-up calls. The input order, seeds,
and number of threads are fixed. Run the same script on both revisions
on an idle machine. A timing difference alone does not establish that
the solvers did the same work.

Run the same two decompositions and the intersection of two witness sets
on v2.24.1 and v3 with [shared_factors.jl](shared_factors.jl).
The command below uses six seeds. To test v2, change `--project=.` to
the path of an environment with v2.24.1.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=1 --startup-file=no --project=. benchmarks/nag/shared_factors.jl 17 0 1 18 19 20
```

The script checks dimensions, degrees, component status and residuals.
It reports the median of 11 calls after two warmup calls. It excludes
the construction of the two input witness sets and the result checks.

See the [paper survey](literature/README.md) for 114 systems, the test commands
and the [results for each system](results/literature.tsv).
The [large-system runs](literature/large.md) cover the six systems above
the default path limit.

These experiments compare the results with the components that follow
from the equations. They test discovery, membership and partitioning
separately. See the [research report](../../docs/numerical_algebraic_geometry.md)
for the algorithms and the proposed acceptance tests.

The [restart example](checkpoints.jl) uses two paths and three legs of
u-regeneration. See the [commands and expected results](../../docs/checkpoints.md).

The tables contain the measurements for each seed from
[Bertini](results/bertini.tsv), [HomotopyContinuation.jl](results/hc.tsv),
[HomotopyContinuation](results/wndr.tsv), the [double line](results/double_line.tsv)
and the [trace experiment](results/trace.tsv).
Only the Bertini table required extraction from the solver logs.

Run the commands from the repository root. The tests used macOS on Apple
silicon, Julia 1.13.3, one Julia thread and one BLAS thread.
I also checked HomotopyContinuation with Julia 1.12.6. The three
seeds were 17, 29 and 43. The same seed gives different random data
in different solvers. Compare component degrees and membership.
Different slices usually give different witness coordinates.

## Decomposition in HomotopyContinuation

Run `julia --project=. -t1 benchmarks/nag/decomposition.jl` for the
[five-method comparison](results/decomposition.tsv). This uses the
[public interface](../../docs/geometry.md). The earlier `v3.jl`
experiment below uses a separate research implementation.

The comparison checks the equations for each component, the number of
components and the degree of each one. The degree column starts at
dimension n − 1 and ends at dimension zero. A slash separates dimensions.
All 120 trials matched the reference answers. All nontrivial orbits passed
the numerical trace test. The 60 trials on `circle`, `mixed`, `planes` and
`svw` each retained at least one partial stage. A stage can include many paths, and
partial status can carry forward. Do not interpret that column as a count
of failed paths.

## Expected components over the complex numbers

The [Julia inputs](examples.jl) and the [Bertini inputs](bertini) use
the same equations for the first five systems. The HomotopyContinuation tests include
three more systems from the local catalog. Put a = x − 1 and c = x² + y² − 9.

| Input | Equations | Components and degree |
|---|---|---|
| `prefix` | a², a | One reduced line of degree 1. |
| `tie` | a², xa | One reduced line of degree 1. Subtraction gives xa − a² = a. |
| `double` | a² | One line of geometric degree 1 with multiplicity 2. |
| `circle` | c(x + y − 3), c(x − y − 1) | One conic of degree 2 and the isolated point (2,1). At this point c = −4. See [Chen, Example 1.1](https://arxiv.org/abs/2304.08598). |
| `mixed` | [Breiding, Eq. 1.2](https://arxiv.org/abs/2608.01966) | One surface of degree 2, two curves of degree 4 and eight isolated points. |
| `planes` | xz, xw, yz, yw | Two planes of dimension 2. The origin belongs to both. |
| `adjacent` | Adjacent minors of a two by four matrix | One rank-one component of degree 4 and two components of degree 2. A middle column vanishes on each of the latter. See [Adrovic and Verschelde, Example 2.4](https://arxiv.org/pdf/1310.4128#page=4). |
| `svw` | [Sommese, Verschelde and Wampler, equations 1 and 2](https://arxiv.org/pdf/math/0503688#page=3) | A sphere, a twisted cubic, three lines and the isolated point (½,½,½). |

For `mixed`, put p = xy − x² − z + 1 and q = x⁴ + x² − y − 1.
The equations are pq(x − 3)(x − 5), pq(y − 3)(y − 5) and p(z − 3)(z − 5).
The graph p = 0 gives the surface. Away from the surface, z is 3 or 5.
For each value, q = 0 gives a quartic graph. The remaining points are
the eight triples in {3,5}³. Direct substitution gives p ≠ 0 and q ≠ 0
at every triple. Thus the example requires **11 components**.
A generic slice in each dimension gives 2, 8 and 8 points respectively.

## Bertini 1.7

I built the serial program from the [official source archive](https://bertini.nd.edu/download.html)
with GMP 6.3.0 and MPFR 4.2.2. The archive SHA-256 was
`4ab961418ebfca15d98fd9a6f3a90e22f778402d5759a8e249016eea350a6d92`.

```sh
cmake -S BertiniSource_v1.7 -B build -DBUILD_PARALLEL=OFF -DCMAKE_PREFIX_PATH=/opt/homebrew
cmake --build build --parallel 5
```

Set `bertini` to the absolute path of the executable. Use a fresh directory
for each run because Bertini writes files with fixed names.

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

`TRACKTYPE: 1` requests a decomposition. `MPTYPE: 2` selects adaptive
precision. See the [Bertini manual](https://bertini.nd.edu/BertiniUsersManual.pdf).
All 25 completed runs returned the expected component degrees.
The regenerative runs on `double` reported one deflation and multiplicity 2
in `main_data`. The first classical run on `mixed` exceeded a 45-second
test limit. It finished on a second attempt with a 90-second limit.

For `mixed` and seed 17, the following counts come from the witness
superset and witness set summaries in `log`. Each triple lists
codimensions 1, 2 and 3 in that order.

| `WITNESSGENTYPE` | Main paths | Total main paths | Candidate points | Bad endpoints | Final points |
|---|---|---:|---|---:|---|
| 0, classical cascade | 256, 53, 36 | 345 | 2, 17, 36 | 1 | 2, 8, 8 |
| 1, dimension by dimension | 8, 64, 256 | 328 | 2, 31, 186 | 0 | 2, 8, 8 |
| 2, regenerative cascade | 8, 48, 48 | 104 | 2, 17, 36 | 0 | 2, 8, 8 |

Regeneration also required 42 + 36 preparation moves. In codimension 1,
six nonsolutions gave 6 × 8 starts at the next level. In codimension 2,
twelve nonsolutions gave 12 × 4 starts. Bertini removed 9 and 28 excess
candidates from the last two levels. Main path counts omit preparation,
filtering, trace and partition work. They do not measure elapsed time.
The classical result shows why a degree check must retain path failures.

## HomotopyContinuation.jl

Use the repository's [pinned environment](../hc/Project.toml) for 2.22.4.
Use a temporary environment for 2.24.1. Each call to `nid` gets a fresh
system. Save the warnings as well as the table.

```sh
julia --startup-file=no --project=benchmarks/hc -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project=benchmarks/hc benchmarks/nag/hc.jl > hc22.tsv 2> hc22.err
hc24=$(mktemp -d)
julia --startup-file=no --project="$hc24" -e 'using Pkg; Pkg.add(PackageSpec(name="HomotopyContinuation", version=v"2.24.1"))'
julia --startup-file=no -t1 --project="$hc24" benchmarks/nag/hc.jl > hc24.tsv 2> hc24.err
julia --startup-file=no -t1 --project="$hc24" benchmarks/nag/hc_membership.jl
```

The [driver](hc.jl) prints `dimension:degrees`. Both versions gave the
same result for each of the 45 trials. Each cell below describes six runs
(two versions and three seeds). A match means agreement with the geometric
degrees and the analytic component checks above. The driver also queries
`witness_sets(N; only_irreducible = false)`. The `unresolved` column counts
sets that this query adds. That count was zero in all 90 runs.
An empty result means that the solver returned no witness sets.

| Input | `sorted=true` (default) | `sorted=false` | `sorted=:randomized` |
|---|---|---|---|
| `prefix` | empty | match | match |
| `tie` | match | match | match |
| `double` | empty | empty | empty |
| `circle` | match | match | match |
| `mixed` | match | match | match |

The [ordering code](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl#L577-L595)
sorts by **increasing** degree for `true`. It leaves the input order for
`false`. For `:randomized` it uses decreasing degree and upper triangular
random combinations. The double line falls outside the reduced case
in [Breiding, Remark 2.5](https://arxiv.org/abs/2608.01966).
The final ideal for `prefix` is reduced. Its default order even starts
with the simple equation. Its empty result needs a separate explanation.

[The membership diagnostic](hc_membership.jl) uses internal functions from
v2.24.1. It constructs both hypersurface witness sets on the same
initial slice. Each set has one point. The largest distance between these
points in the infinity norm was 1.25 × 10⁻¹⁶ or less. In all three runs,
`membership` returned false for the simple line's point on the double
line. It returned true in the reverse direction. Both points have x ≈ 1.
The [intersection step](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/numerical_irreducible_decomposition.jl#L849-L866)
uses containment to decide which points stay at the same dimension.
This diagnostic isolates an asymmetric membership decision. It does
not establish which internal tracking step caused the failure.

## HomotopyContinuation

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project=. benchmarks/nag/v3.jl
julia --startup-file=no -t1 --project=. benchmarks/nag/double_line.jl
julia --startup-file=no -t1 --project=. benchmarks/nag/trace.jl
```

### Direct slices from the equations

The [driver](v3.jl) takes k equations and adds random combinations
of the remaining equations. It keeps n − k slice rows fixed. It uses
total-degree starts with tearing disabled. It saves the counts of
regular, singular, infinite and failed paths. It checks each regular
endpoint against the original system with the same slice. It only
partitions distinct regular candidates that pass this check.

The `degrees` column gives the group sizes. A dash means that the
calculation supplied no regular group. A question mark indicates
an unresolved partition. A dash cannot establish emptiness.
The `match` column compares the groups with the known components
at that dimension. The [comparison code](examples.jl) checks the
factors, the group sizes and the isolated coordinates. It uses absolute
and relative tolerances of 10⁻⁷. The v2 driver applies the same checks
across all dimensions. The comparison does not certify completeness.

| Input | Runs with the expected regular groups | Observation |
|---|---:|---|
| `prefix` | 1 of 3 | One undecided candidate at seeds 17 and 43. |
| `tie` | 2 of 3 | One undecided candidate at seed 43. |
| `double` | 0 of 3 | Two singular paths and no regular witness at each seed. |
| `circle` | 3 of 3 | Two conic witnesses and the point (2,1). |
| `mixed` | 3 of 3 | Two surface witnesses, four on each quartic and all eight isolated points. |

In all three undecided cases the `rechecked` column records a successful
second check with `certify` on the original sliced system. This check can
use a different square subsystem. The driver keeps the original undecided
count. Linking the two enclosures requires additional evidence.

For `mixed`, all three trials gave the following path counts.

| Dimension | Starts | Regular | Singular | At infinity | Failed | Excess among regular | Groups |
|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 8 | 8 | 0 | 0 | 0 | 6 | 2 |
| 1 | 64 | 20 | 24 | 20 | 0 | 12 | 4, 4 |
| 0 | 256 | 8 | 184 | 64 | 0 | 0 | eight singletons |

The 328 paths agree with the total-degree calculation in Bertini.
The distribution between singular and infinite endpoints differs.
The two programs use different randomizations and endpoint tests.
The experiment does not resolve the singular paths. A general solver
still needs membership tests, local dimension tests and deflation.

### Move a witness on a double line

The [double line experiment](double_line.jl) retains the singular
endpoints. Each generic slice gave two paths in one cluster. HomotopyContinuation's
internal `deflate_singular!` needed one stage to recover an isolated
root of the sliced system. Isolation here applies only on that slice.

For this equation, the x derivative 2(x − 1) defines the same line
with multiplicity one. I used that equation to move the point to a new
slice and back. The script checked x = 1 and both slice residuals.
The largest return error in the infinity norm was 4.45 × 10⁻¹⁶ or less.
The known factorization establishes multiplicity two. The transport
checks the support only. A general version needs to retain a deflated
system and a projection that work as the slice moves.

### Trace test on an odd cubic

The [trace experiment](trace.jl) starts at (0,0) on y = x³ − x with the
slice y = 0. The correct witness set also contains (−1,0) and (1,0).
It uses seeds 1 through 20. The limit is the number of consecutive
cycles without progress allowed by `max_loops_no_progress`.

| Test | Complete with three points | Incomplete | Incorrectly complete |
|---|---:|---:|---:|
| Symmetric translations, limit 5 | 0 | 0 | 20 |
| Asymmetric translations, limit 5 | 13 | 7 | 0 |
| Asymmetric translations, limit 30 | 20 | 0 | 0 |

The original run used the symmetric implementation from `9a2d22f`.
The same trace code was present in `c4bf68f`. At limit 5 the revised calculation stopped once with one point
and six times with two points. The separate verification rejected each
partial result. For all 20 seeds, partitioning the supplied three points
gave one group that passed the trace test. Only the experiment and the
regression test use the larger limit. The solver default remains 5.

## Membership in a witness set

Run [membership.jl](membership.jl) with Julia 1.13 and each project in turn.

```sh
julia --startup-file=no --threads=1 --project=. benchmarks/nag/membership.jl > v3.tsv
julia --startup-file=no --threads=1 --project=/path/to/v2.24.1 benchmarks/nag/membership.jl > v2.tsv
```

Each row gives the time and memory for 64 queries. The script checks
every answer in input order. It runs each batch three times before it
records 15 measurements. Compare the median time for each case and mode.
Check that the compilation time is zero.

The first case uses 64 different points on the parabola. None are on
the witness slice. The other cases include points off the equations,
known witnesses and points on a different component of the same system.
Compare `two_parabolas` and `expanded` to see the cost of path tracking
when the equations do not give explicit factors.
