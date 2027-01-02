# Regression tests

The tests in this folder solve systems for which the solutions, the degrees or the decomposition are known. They are part of the default test suite and can be run separately from the root of the repository.

```sh
HC_TESTSET=regression julia --project=. --startup-file=no test/runtests.jl
```

The tests are divided into the following groups. To run only one group, use its name instead of `regression`.

| Group | Tests |
| --- | --- |
| `regression_solve` | Solving systems and the results, and the related tests below |
| `regression_certification` | Certification and witness sets |
| `regression_nid` | Numerical irreducible decomposition |
| `regression_bricard` | Two decompositions of the Bricard 6R linkage |
| `regression_monodromy` | Monodromy |

The two decompositions of the Bricard linkage take almost as long as all other decompositions together. Therefore, they are a separate group.

There are nine larger tests with quintics and conics, which are not part of the default test suite. To run them use the following command.

```sh
HC_TESTSET=regression_extensive julia --project=. --startup-file=no test/runtests.jl
```

The tests for the extension for SemialgebraicSets.jl are in [semialgebraic_sets.jl](../semialgebraic_sets.jl).

## Related tests

The file `related.jl` contains tests for binomial systems, polyhedral start systems, endgames, linear subspaces and the endgame tracker. It also contains a parameter homotopy with a zero solution, a system with transcendental functions and a system that is converted from another polynomial type.

## Data and random numbers

The certification tests use the 3264 real conics in [3264_real_sols.txt](../data/3264_real_sols.txt). Systems that are used in several tests are defined in [test_systems.jl](../test_systems.jl).

Every file starts with the same random seed. Some tests use a new seed in `solve`, so that the paths can be different if a test is repeated. Endpoints for which it is not clear whether they are solutions can be inspected with `path_results(R)[R.unsure]`.
