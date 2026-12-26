# HomotopyContinuation.jl v3 vs. v2.24.1

12 December 2026 · [HomotopyContinuation.jl v2.24.1](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/releases/tag/v2.24.1) ("v2")

## Current solver interface

See the [migration guide](hc-migration.md) for examples. The original
comparison below describes HomotopyContinuation at `78e7301`. Its gap table is historical.

The [comparison script](../benchmarks/hc/feature_comparison.jl) now uses the
same option names in both packages for the shared examples. On Julia 1.13.3,
26 of 28 shared examples gave the same output. These examples include the
circle membership test, the rational curve, early stops with supplied starts,
iterator filters and direct certification of a solve result. The count excludes
the separate tests for overdetermined certification and HomotopyContinuation-specific functions.
It measures agreement on these examples only.

For the other two examples, the equation is `x² = p`. Each call requests
two result iterators. Both calls start at `p = 1` with roots −1 and 1.

| Targets | HomotopyContinuation roots in target order | v2.24.1 roots in target order |
|---|---|---|
| 4, 9 | ±2, ±3 | ±2, ±2 |
| 9, 4 | ±3, ±2 | ±3, ±3 |

The [v2 implementation](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl#L510-L515)
sets the target on a copy of the solver and passes the original solver to the
iterator. Separate calls in v2 gave the correct roots. HomotopyContinuation keeps each target
separate. The [interface tests](../test/interface_test.jl) also read the
iterators in reverse order and read one iterator twice.

Both HomotopyContinuation decomposition methods in the script now exclude (2, 1) from
the circle. A uniqueness box for the unsliced equations contains that point.
An isolated root cannot lie on a curve. The
[membership tests](../test/interface_geometry_test.jl) also cover a partial
witness set where the answer must remain inconclusive.

Use `using HomotopyContinuation` in both versions. The v3 package exports
`bezout_number`, `UniquePoints`, `search_in_radius` and `add!` directly.
See the [migration guide](hc-migration.md#imports-and-endgame-limits)
for the endgame limits and changes to imports.

Other additions include the `:arc_grid` monodromy default with verified conjugation and `:connected`
stopping, the second-slice trace test, overdetermined path and component-group
certification via exact polynomial syzygies, and the `adaptive` WebAssembly
profile with double-double/quad-double tracking and `DDDisk` certification.

## Parallel certification and interrupt recovery

The [test report](certification-and-interrupts.md) gives the measurements,
test commands and an optional patch for v2.24.1. HomotopyContinuation now uses the
monodromy index to compare certified roots across batches. It can return
counts without retaining every certificate. A solve can return partial
results after Ctrl+C. Witness checks use the requested worker count.
Custom tracker norms are outside the scope of this work.

## Earlier results on main at `8eb1ce9`

The two certification defects in section 1 have regression tests in
[common_zero_test.jl](../test/common_zero_test.jl). HomotopyContinuation now requires proof
that the same point satisfies every equation. A path certificate also
requires proof that the extra equations hold along the path.

| Check | Result after the correction |
|---|---|
| Consistent equations with δ = 0 | Both roots have certificates. |
| Inconsistent equations with δ = 2⁻²⁰ | HomotopyContinuation rejected both candidates as excess roots. |
| Inconsistent equations with δ = 2⁻⁶⁰ or 2⁻¹⁰⁰ | No roots or certificates. The result is incomplete because the candidates remain unverified. |
| Two valid endpoints with no solution between them | No path certificate. The square control path has a certificate. |

The [proof procedure](../src/certification/row_relations.jl) uses exact
polynomial identities and interval arithmetic. The search for identities
has limits. If the proof fails, a valid solution can remain unverified.
Use `is_complete` to check the solve status. Keep the distinction between
a numerical result and a certificate when you set `certify = :none`.

### Changes to the solver

* [Projective systems and rational equations](../test/projective_rational_test.jl).
  HomotopyContinuation chooses an affine chart for each projective factor. The seed fixes
  the chart. The tests recover both ratios for `x² − y² = 0` and a point
  with `y = 0` for `xy = 0`. A certificate covers the chosen chart.
  `nid` finds the circle and the isolated point in either equation order.
  It recovers the rational curve of degree 4. It checks denominators and
  reports partial coverage if it must discard a witness at a possible pole.
  The circle test at (2, 1) still gives `:inconclusive` (later resolved under
  [Current solver interface](#current-solver-interface) above).
* [Path results](../test/iterator_test.jl).
  Use `solve(F; iterator_only = true)` to read one path at a time.
  A Boolean `bitmask` selects starts. The iterator keeps no earlier path
  records. It omits checks between paths. Use `certify(F, it)` to check
  the successful endpoints together. This call stores their certificates.
  Use `DistinctCertifiedSolutions`, `add_solution!` and `merge!` to
  combine batches. Check `distinctness_proven` before using the count.
  Use `stop_early_cb` to stop a solve after a successful path. If starts
  remain, `stopped` is true and `is_complete` is false.
* [Solve methods and results](../test/convenience_test.jl).
  HomotopyContinuation accepts expression vectors, `solve(G, F, starts)` and
  `solve(H, starts)` for a symbolic homotopy. A single call can take
  multiple parameter targets or target slices. Use `real_solutions`,
  `statistics` and `newton` for numerical results.
* [Other tools](../test/solver_tools_test.jl).
  Use `compose` and `fix_parameters` to prepare systems.
  Use `init!`, `step!` and `path_info` to inspect a path. HomotopyContinuation can read
  and write text files for solutions and parameters.
  [Point searches](../test/point_search_test.jl) accept a distance function.
  Use `unique_points` to select representatives and `multiplicities` to
  find repeated entries in a sample. The counts apply to the sample.
  They give no proof of algebraic multiplicity. The optional
  [SemialgebraicSets extension](../ext/HomotopyContinuationSemialgebraicSetsExt.jl)
  supplies `semialgebraic_solver` for finite sets of regular real roots.

The [memory test](../benchmarks/hc/iterator_memory.jl) counted 1,728
regular paths in each mode on HomotopyContinuation `1f7d25a`. Peak process memory was
9.87 GiB for the full result and 4.73 GiB for the iterator. These are
single runs with Julia 1.13.3, `-t1 -O0 --compiled-modules=existing`,
total degree starts and no certification or endgame. The measurements
include compilation. They do not predict memory use for other systems.

### MixedSubdivisions v2.0.0

The package and benchmark projects select
[commit 6788974](https://github.com/saschatimme/MixedSubdivisions.jl/commit/67889741ede7d7c86cf53a35dec955cd8d067bb3)
with the [Pkg source settings](https://pkgdocs.julialang.org/v1/toml-files/).
If your active project does not use these settings, install that revision
in the active environment before you resolve HomotopyContinuation.

```julia
using Pkg
Pkg.add(PackageSpec(url = "https://github.com/saschatimme/MixedSubdivisions.jl.git",
                    rev = "67889741ede7d7c86cf53a35dec955cd8d067bb3"))
```

[Polyhedral starts](../src/polyhedral/polyhedral.jl) use 64-bit lifting
heights. Use `HomotopyContinuation.polyhedral_start_system(F; rng = Random.Xoshiro(17))` with
`using Random` to supply a generator. Supply only one of `rng` and `seed`.
The same generator supplies all attempts. The cell order fixes the path
numbers across worker counts. Set `balance = true` in
`polyhedral_start_system`, `solve` or `Solver` to lower the heights of
non-vertex terms. The default is `false`.
The [integration tests](../test/mixed_subdivisions_test.jl) compare the
toric exponents with a calculation that uses arbitrary precision integers.

### Verification

I ran all 34 test files listed in [runtests.jl](../test/runtests.jl) in
five Julia 1.13.3 processes with four threads per process. All 73,078
checks passed. The working directory included the existing changes to
ball arithmetic and certification. I repeated 105 checks on a clean copy
of `8eb1ce9`. All 49 common root and path checks, 39 MixedSubdivisions checks
and 17 point search checks passed. I ran the four optional SemialgebraicSets
checks separately with `--compile=min`. All four passed. All 127 upstream
MixedSubdivisions checks passed in a separate copy of the selected commit.

## Original comparison at HomotopyContinuation `78e7301`

Sections 1 to 5 record the original results and priorities. The tables
in these sections describe the code before the corrections above.

## 1. Two incorrect certificates

An overdetermined system has more equations than unknowns. v2 can solve such systems. Its [certification function](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/certification.jl#L627-L636) requires a square system. It refused all four direct certification tests below. The defects concern the additional guarantees that HomotopyContinuation gives.

### An inconsistent system

Use `f = x² − 2` and `g = x² − 2 + δx`. If δ is nonzero, subtraction gives `x = 0`. Then `f = −2`. Thus the equations have no common root. An exact evaluation at `x = 1` confirmed that HomotopyContinuation kept each coefficient δ.

```julia
using HomotopyContinuation
@var x
F = System([x^2 - 2, x^2 - 2 + 2.0^-60 * x], [x])
ncertified(certify(F, [[sqrt(2.0)]]))   # Observed 1. Expected 0.
R = solve(F; seed = 17)
ncertified(R.certification)             # Observed 2. Expected 0.
```

| δ | Actual roots | HomotopyContinuation certified the candidate near +√2 | Roots returned by HomotopyContinuation | Certificates in the solve result | Excess roots removed |
|---|---:|---|---:|---:|---:|
| 0 | 2 | Yes | 2 | 2 | 0 |
| 2⁻²⁰ | 0 | No | 0 | 0 | 2 |
| 2⁻⁶⁰ | 0 | **Yes** | **2** | **2** | **0** |
| 2⁻¹⁰⁰ | 0 | **Yes** | **2** | **2** | **0** |

The default solve and `certify = :full` gave the same counts with seed 17. All four calls in each mode returned `is_complete(R) == true`. The [completion check](../src/core/solve/result.jl#L155-L188) describes the status of the paths. It cannot prove that the original equations have a common root.

The [direct certifier](../src/certification/krawczyk.jl#L1242-L1274) proves that a square subset has a root. The [remaining equation checks](../src/certification/krawczyk.jl#L952-L1027) can exclude a root if a residual interval excludes zero. If each interval contains zero, different points in the box can satisfy different equations.

The [automatic solve](../src/core/start_systems/auto_solve.jl#L660-L680) uses a square combination of the equations. The [filter](../src/core/solve/pipeline.jl#L530-L569) removes a candidate only for `:excess`. A certificate for the square combination can remain in the result for the original system.

### A path with two valid endpoints

Use `f = x² − p` and `g = f + (p − 1)(p − 2)`. Start at `x = 1` and move `p` from 1 to 2. At both ends the equations agree. At `p = 1.5` they differ by −0.25 for every x. No continuous solution path exists.

```julia
using HomotopyContinuation
@var x p
F = System([x^2 - p, x^2 - p + (p - 1)*(p - 2)], [x], [p])
certify_path(F, [1.0], [1.0], [2.0]).certified   # Observed true. Expected false.
```

HomotopyContinuation returned `:certified` in three steps. It [tracks a square combination](../src/certified_path_tracking/certified_tracker.jl#L542-L567) and checks the original equations at the [start](../src/certified_path_tracking/certified_tracker.jl#L3502-L3506) and [end](../src/certified_path_tracking/certified_tracker.jl#L4395-L4406). Exact checks at both ends would still miss this failure.

**Recommended correction.** Identify the equations that each certificate covers. Report a candidate as unverified when only the square system has a proof. Require a proof for every original equation along a certified path. For example, an exact identity can show that the extra equations follow from the square equations. Retain the numerical filters to reject excess roots. Add both examples to the [endpoint tests](../test/overdetermined_test.jl#L55-L71) and [path tests](../test/certified_tracking_test.jl#L659-L663). Check all consumers of these results, including monodromy and witness sets.

## 2. Feature comparison

The tables compare tasks. A different function name alone does not count as a missing feature. **Run** means that the comparison script exercised a small example. **Review** means that the evidence comes from source code, documentation or existing tests.

### Formulate and solve a system

| Task | HomotopyContinuation on main | Evidence |
|---|---|---|
| Symbolic equations, parameters, derivatives, Jacobians and Taylor series | Available. Both packages have interpreted and compiled evaluators. HomotopyContinuation adds expression graphs, shared definitions and directional derivatives. | Review · [HomotopyContinuation ModelKit](../src/ModelKit.jl) · [v2 systems](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/systems/) |
| Pass an expression vector directly to `solve` | Wrap the vector in `System` first. The direct call failed in HomotopyContinuation. Both packages accept a system. HomotopyContinuation also has a constructor for MultivariatePolynomials. | Run · [constructors](../src/model_kit/system.jl#L100-L175) · [v2 inputs](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl#L71-L115) |
| Use total degree or a polyhedral start system | Available. Each method returned −2 and 2 for `x² − 4` in both packages. | Run · [HomotopyContinuation start selection](../src/core/start_systems/auto_solve.jl#L590-L629) · [v2 starts](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/start_systems/) |
| Use variable groups, mixed volume, torus restrictions and path counts | Available. HomotopyContinuation can select a variable partition and a start system automatically. It can compute mixed cells with multiple threads. | Review · [start tests](../test/start_systems_test.jl#L107) · [mixed cells](../src/polyhedral/polyhedral.jl#L55-L81) |
| Solve homogeneous equations directly in projective space | Available. As in v2, `solve`, `nid`, `witness_set` and `monodromy_solve` use a random affine chart for homogeneous equations. | Run · [dimension check](../src/core/start_systems/scaling.jl#L141-L151) · [v2 charts](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/total_degree.jl#L48-L114) |
| Move a linear slice | Available with intrinsic, extrinsic and projective coordinates. HomotopyContinuation also uses projective charts in the endgame. This does not supply an automatic chart for the preceding input. | Review · [slice tests](../test/overdetermined_test.jl#L238-L264) · [v2 homotopies](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/homotopies/) |
| Supply a start system, target system and start points | Partial. v2 accepts `solve(G, F, starts)`. HomotopyContinuation returned the same roots for this example with `CoefficientHomotopy(InterpretedSystem(F), InterpretedSystem(G))`. The target comes first. | Run · [HomotopyContinuation constructor](../src/core/start_systems/coefficient_homotopy.jl#L24-L69) · [v2 constructor](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl#L311-L355) |
| Solve a symbolic `Homotopy` directly | Missing adapter. HomotopyContinuation can evaluate it. The solver expects `AbstractSolverHomotopy`. A test implements the adapter for a linear homotopy. | Run · [protocol](../src/core/homotopies/abstract_homotopy.jl) · [test adapter](../test/homotopy_protocol_test.jl#L1-L175) |
| Solve for many parameter vectors or target slices in one call | Partial. v2 returned ±2 and ±3 for `x² = p` with targets 4 and 9. A loop with one HomotopyContinuation `Solver` gave the same results. The direct call requested `start_subspace`. HomotopyContinuation lacks the v2 options for input and output transforms. | Run · [reusable solver](../src/core/solve/solver.jl#L367-L385) · [v2 batch options](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/solve.jl#L454-L531) |

### Track paths, check results and handle large solves

| Task | HomotopyContinuation on main | Evidence |
|---|---|---|
| Track, repeat failed paths and classify endpoints | Available. HomotopyContinuation records attempts, reverse checks, winding numbers and singular clusters. It has deflation, double-double and quad-double arithmetic, and eight-lane batch tracking. | Review · [solve stages](../src/core/solve/pipeline.jl#L78-L123) · [tracking code](../src/core/tracking/precision_ladder.jl) · [v2 tracker](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/tracker/) |
| Discover roots with monodromy | Available. Both packages found −1 and 1 from one start for `x² = p`. HomotopyContinuation also supports symmetry, permutations, custom sampling, stop callbacks and trace checks. | Run · [options](../src/monodromy/options_and_result.jl#L177-L198) · [v2 monodromy](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/monodromy/) |
| Certify a batch of square-system roots | Available. For 2, −2 and 2, each package certified three candidates and counted two distinct roots. Check `distinctness_proven` before using a HomotopyContinuation count if boxes overlap. | Run · [certificates](../src/certification/krawczyk.jl#L61-L90) · [v2 certification](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/certification/) |
| Read results one path at a time and certify an iterator | Missing. v2 returned two path records and two distinct certified roots. HomotopyContinuation has start iterators. It allocates a record for each path. It lacks result masks and certification by spatial partition. | Run · [record allocation](../src/core/solve/pipeline.jl#L630-L639) · [v2 iterator certification](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/certification.jl#L3707-L3745) |
| Add and merge certified roots across batches | Missing public interface. v2 reported two distinct roots and one duplicate after three insertions. HomotopyContinuation has an internal monodromy pool and a batch duplicate detector. | Run · [pool](../src/monodromy/fiber_pool.jl) · [v2 insertion and merge](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/certification.jl#L1666-L1743) |
| Stop a standard solve at the first successful path | Missing. v2 returned one root. HomotopyContinuation rejected `stop_early_cb`. v2 also supports progress and partial results after an interrupt. The HomotopyContinuation monodromy callback applies only to monodromy. | Run · [solve options](../src/core/start_systems/auto_solve.jl#L610-L634) · [v2 options](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/solve/) |
| Select real, singular, failed or multiple solutions | Partial. HomotopyContinuation exposes records, clusters and certified real counts. v2 offers `real_solutions`, result filters, statistics and positivity checks. HomotopyContinuation lacks these general helpers. `nsolutions` in HomotopyContinuation applies to monodromy. | Run · [HomotopyContinuation results](../src/core/solve/result.jl#L92-L169) · [v2 results](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/result/) |
| Refine a point with Newton's method | Missing public function. v2 refined 2.01 for `x² − 4`. HomotopyContinuation uses Newton steps internally. | Run · [correction code](../src/core/tracking/step_kernels.jl#L69) · [v2 Newton function](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/newton.jl#L104-L121) |
| Advance one step, inspect a path and change the norm | Partial. HomotopyContinuation has `track`, scaling and step counts. It has `init!`, `step!` and `path_info` with `path_table`, but no general norm interface. | Review · [HomotopyContinuation tracker](../src/core/tracking/state_and_options.jl#L158-L183) · [v2 utilities](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/misc/) |

Other interface gaps include [system composition, fixed parameters and mixed evaluation](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/systems/), [solution and parameter files, and point searches](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/misc/). v2 also has a [SemialgebraicSets adapter](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/blob/v2.24.1/src/semialgebraic_sets.jl). HomotopyContinuation has no equivalent public adapter.

HomotopyContinuation has additional functions for [certified paths, permutations, groups and strand separation](../src/certified_path_tracking/certified_monodromy.jl). The square path test returned `:certified`. A root certificate alone gives no proof of the path. A numerical trace check alone gives no proof of completeness. The [trace result](../src/certified_path_tracking/certified_monodromy.jl#L1362-L1373) distinguishes these cases.

## 3. Positive-dimensional solution sets

A witness set records a system, a linear slice and the points where the slice meets a component. v2 can [generate witness sets, decompose them and test membership](https://www.juliahomotopycontinuation.org/HomotopyContinuation.jl/stable/witness_sets/).

HomotopyContinuation on main can [find points on a slice](../test/overdetermined_test.jl#L299-L313). It can also [split a complete witness set of one dimension](../src/monodromy/linear_subspace.jl#L428-L450). The [test for a line and a cubic](../test/overdetermined_test.jl#L333-L357) supplies the witness points. This test does not check automatic discovery across dimensions.

The separate `sascha/nag-research` worktree adds `WitnessSet`, `nid`, regeneration, cascades, membership and intersections. It also adds progress reports and checkpoints. These changes were uncommitted. I tested a copy to keep the results independent of later edits.

| Test | v2.24.1 | HomotopyContinuation research copy |
|---|---|---|
| Use `c = x² + y² − 9`. Solve `c(x + y − 3) = c(x − y − 1) = 0`. | One curve of degree 2 and one point of degree 1 | Same with `:slices` and `:u_regeneration`. The curve had status `:heuristic_complete`. |
| Test membership in the circle at (3, 0) and (2, 1). | True, false | `:member`, `:inconclusive` with both methods. A negative decision needs sufficient coverage. The second result leaves membership open. Now the passed trace test decides it: `:nonmember`. |
| Decompose `x² + y² − z = 0` and `x/(y − 1) + y + z − 1 = 0`. | One curve of degree 4 | `nid` rejected the rational equation. The input check in `src/numerical_algebraic_geometry/witness.jl` requires polynomials. |
| Find the projective points of `x² − y² = 0`. | `solve` with total degree found two points. | `projective_nid` returned two components of dimension 0 and degree 1. Direct `solve` still rejected the input. |

The research worktree contains two useful records from earlier runs. I checked the files and counted the rows. I did not repeat these runs.

* In `benchmarks/nag/results/decomposition.tsv`, all 120 runs matched the expected component data. Of these, 60 retained at least one partial stage.
* In `benchmarks/nag/results/literature.tsv`, 108 of 114 cases matched. Of these, 37 used recovery. The other six cases exceeded the path limit. They have no decomposition result.

Check the stage reports before you accept a decomposition. A match of component degrees alone cannot establish completeness. The research checkpoints save completed batches. The solver still uses all path records for the final checks. This leaves the need for a low-memory result iterator.

## 4. Recommended order of work

| Priority | Change | Acceptance test |
|---|---|---|
| 1 | Separate a certificate for a square system from a certificate for the original equations. Apply the same rule to paths. | Each inconsistent example above gives zero certificates for the original system. The path with no interior solution cannot return `:certified`. The square controls still pass. |
| 2 | Review and integrate the polynomial geometry work. Preserve partial and inconclusive results. | Recover the circle and point from equations. Repeat with the equation order reversed. Check membership and all unresolved stages. |
| 3 | Add automatic affine charts and rational decomposition. | Recover both projective points without a manual chart. Test a point with `y = 0` in a second example. Recover the degree-4 curve and exclude poles. |
| 4 | Add result iterators, incremental certification and controlled stops. | Split duplicate roots across batches. Match the full result after merging. Record peak memory. Mark a stopped solve as partial. |
| 5 | Add the missing solve methods and result helpers. | Run the same symbolic homotopy, start and target systems, parameter list, real-root filter and Newton refinement in both packages. |

## 5. Scope and repeat instructions

I compared public operations, source code and selected tests. I used Julia 1.13.3 with one worker. These checks do not measure speed. I did not run the full package test suites.

* HomotopyContinuation 0.1.0 at `78e7301828ba28fea8a5eee2de2116d53892a372` was the basis for the comparison. The working copy had existing edits in `src/certification/krawczyk.jl` and `src/model_kit/ball_f64.jl`. I repeated the direct certification, default solve and invalid path checks on a clean copy of the commit. Both errors occurred there.
* The research copy was based on `c4bf68f51d40c31f49ea7cbf82b10e7bb398ac94`. Its local source files changed during the review. The table describes the copy taken at 08:55 CET. The research results can change as development continues.
* The [local v2 benchmark project](../benchmarks/hc/Project.toml) pins 2.22.4. I used a separate project for [v2.24.1](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/commit/7d4a682588ddbfed9a5c92dc3e03cf4459fead26). I also checked [the changes up to v2 main at cfe6f04](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/compare/7d4a682588ddbfed9a5c92dc3e03cf4459fead26...cfe6f0449c45f4557fcaa2d731d295bcb019cb54). The only source change prevents decomposition from reordering the input equations.

Run the [comparison script](../benchmarks/hc/feature_comparison.jl) from the HomotopyContinuation root. Use a separate Julia process for each package.

```sh
julia --startup-file=no -t1 --project=. benchmarks/hc/feature_comparison.jl v3
hc_project=$(mktemp -d)
julia --startup-file=no --project="$hc_project" -e 'using Pkg; Pkg.add(PackageSpec(name="HomotopyContinuation", version=v"2.24.1"))'
julia --startup-file=no -t1 --project="$hc_project" benchmarks/hc/feature_comparison.jl hc
```

To repeat the original comparison, use the script from `1f7d25a`. The current script prints each observation, including errors for unavailable calls. A zero exit code means that the script finished. Inspect the reported counts and return codes.
