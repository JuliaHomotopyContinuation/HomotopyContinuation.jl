# Benchmarks

There are two directories for benchmarks in this repository.

- [`benchmark/`](../benchmark/) contains the performance tests that are run automatically by `.github/workflows/Performance.yml`. The file `benchmark/benchmarks.jl` measures the time after compilation, and `benchmark/ttfx/ttfx_check.jl` measures the time of the first and of a later call.
- `benchmarks/` (this directory) contains larger collections of polynomial systems and experiments. They are run by hand.

## Contents

| Path | Description | How to start |
|---|---|---|
| `benchmarks/systems/` | A collection of polynomial systems (`tier_a` to `tier_d` and `hcjl`) | [systems/README.md](systems/README.md), `systems/validate.jl` |
| `benchmarks/harness/` | Scripts for measuring `solve`, monodromy, the evaluation of systems and single stages of the computation | `harness/run.jl`, `harness/solve.jl`, `harness/monodromy.jl` |
| `benchmarks/matched/` | Comparison of two revisions of this repository for the same start solutions | [matched/README.md](matched/README.md), `matched/extended.py` |
| `benchmarks/reference/` | Computation of start solutions and reference endpoints with a fixed release | [log/README.md](log/README.md#reference-data) |
| `benchmarks/large_scale/` | Large parameter homotopies and systems with symmetries | [large_scale/README.md](large_scale/README.md), `large_scale/suite.jl` |
| `benchmarks/decomposition/` | A collection of varieties with known irreducible decompositions | [decomposition/README.md](decomposition/README.md), `decomposition/validate.jl` |
| `benchmarks/nag/` | Experiments for numerical algebraic geometry and the decomposition of 114 systems from the literature | [nag/README.md](nag/README.md), [nag/literature/README.md](nag/literature/README.md) |
| `benchmarks/overdetermined/` | Systems with more equations than variables | [overdetermined/README.md](overdetermined/README.md), `overdetermined/suite.jl` |
| `benchmarks/robustness/` | Tests whether every path ends at the correct solution | [robustness/README.md](robustness/README.md), `robustness/runtests.jl` |
| `benchmarks/log/` | Results of earlier measurements | [log/README.md](log/README.md), [log/CHANGELOG.md](log/CHANGELOG.md) |
| `benchmarks/*.jl` | Single scripts for linear algebra, certification and iterators | `julia --project=benchmarks <script>.jl` |

## Environment

Some of the scripts need further packages, for example `MixedSubdivisions` or `BenchmarkTools`. They are installed as follows.

```sh
julia --startup-file=no --project=benchmarks -e 'using Pkg; Pkg.instantiate()'
```

Scripts that only use `HomotopyContinuation`, for example those in `benchmarks/nag/`, can also be run with `--project=.` from the root of the repository.
