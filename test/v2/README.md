# Regression tests from HomotopyContinuation v2.24.1

The source is [v2.24.1](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/tree/7d4a682588ddbfed9a5c92dc3e03cf4459fead26/test).
Use the package project from the repository root.

```sh
HC_TESTSET=v2 julia --project=. --startup-file=no test/runtests.jl
HC_TESTSET=v2_extensive julia --project=. --startup-file=no test/runtests.jl
```

The default suite includes all tests in the first command.
The second command runs the nine large quintic and conic checks. The release
excluded this file from its default suite. The optional SemialgebraicSets
tests run in the extension job.

## Parallel CI jobs

Each CI job runs one group. To repeat a job locally, replace `v2` in the
first command with the group name. The `v2` selector runs all five groups.

| Group | Tests | Checks |
| --- | --- | ---: |
| `v2_solve` | Solve, results and related files | 293 |
| `v2_certification` | Certification and witness sets | 145 |
| `v2_nid` | Decomposition except Bricard6R | 56 |
| `v2_bricard` | Both Bricard6R decompositions | 3 |
| `v2_monodromy` | Monodromy | 86 |
| **Total** | | **583** |

The two Bricard6R calculations use the same system. They take nearly half
the time of the decomposition tests on the review machine. They run together
in `bricard_test.jl`. All other decomposition cases stay in `nid_test.jl`.

## The six main release files

The 427 release checks include
repeated assertions in loops. The v3 tests add two checks. Julia did not record
the v2 deprecation macro in the comparison run. The release also evaluated an
ACR degree without an assertion.

| File | Release checks | v3 checks | Changes |
| --- | ---: | ---: | --- |
| solve | 75 | 76 | Check the supported Bézout number. Unwrap the solver homotopy to check both subspace types. |
| result | 63 | 63 | At zero tolerance, select points with exactly real coordinates. A computed imaginary part can be exactly zero. |
| certification | 105 | 105 | Force a collision in the v3 index. Compare the indexed classes and undecided points with the small input algorithm. |
| witness_set | 40 | 40 | Check geometric codimension 1 for the projective conic. Check ArgumentError on three invalid inputs. |
| nid | 58 | 59 | Check the generated seed, the native endgame budget, cached traces, orbit unions and the trace precheck. Assert the ACR degree. |
| monodromy | 86 | 86 | Track a double root. Insert its endpoint twice in the certified fiber and verify the representative and original winding. |

V3 closes verified orbits. A second swap leaves them separate. The same swap
can join open orbits. The release joined the two orbits on the second swap.
V3 also keeps the original singular path separate from its regular certified
representative. These checks use the v3 operations that the solver uses.

The certification data in `../data/3264_real_sols.txt` comes from the same
release. The tests use the shared systems in `../test_systems.jl`. The optional
quintic test requests the stored target parameters explicitly. The v2 helper
returned only the system. The v3 solve selects phases from a seed. All root
counts in the optional tests retain the release expectations.

## Related tests

The tests cover binomial systems, polyhedral starts, endgames, linear
spaces and endgame tracking. They also include the parameter solve with a zero root, a system
with transcendental functions and the polynomial conversion solve. The
subspace tests convert intrinsic coordinates to ambient coordinates before
comparison. The fixed phase tests set the phase on the native total degree
homotopy. A regular v3 path has winding one.

The v3 binomial iterator replaces the old binomial system solver. The
tests check the original residuals and the production start points. The
overflow test checks the automatic switch from Int128 to BigInt. The v2
Windows GMP setters have no v3 equivalent.

The path tests check the five coordinate orders from the three valuation
examples. V3 has no corresponding field for the five private derivative
estimates. The tests check the displays of the path information and the
coordinate orders.

Each file starts with the same Julia random seed as the release suite.
Some solver calls request a fresh seed. A repeat can follow different paths.
Use `path_results(R)[R.unsure]` to inspect uncertain endpoints separately
from the solution count.
