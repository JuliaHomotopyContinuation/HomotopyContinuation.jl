# Benchmarks

This repository has two top-level benchmark directories with distinct roles:

- [`benchmark/`](../benchmark/): Automated CI performance gates run by `.github/workflows/Performance.yml` (warm runtime regression checks via `benchmark/benchmarks.jl`, and cold/warm latency checks via `benchmark/ttfx/ttfx_check.jl`).
- `benchmarks/` (this directory): Research, robustness, v2 comparison, and problem-catalog suites run manually on local hardware.

## Directory map

| Path | Purpose | Entry point / docs |
|---|---|---|
| `benchmarks/systems/` | Tiered polynomial system catalog (`tier_a` through `tier_d` and `hcjl`) | [systems/README.md](systems/README.md), `systems/validate.jl` |
| `benchmarks/harness/` | Solvers, monodromy, evaluator, and stage profiling runners | `harness/run.jl`, `harness/solve.jl`, `harness/monodromy.jl` |
| `benchmarks/matched/` | Matched head-to-head v2 vs v3 comparisons and extended suites | [matched/README.md](matched/README.md), `matched/run.sh` |
| `benchmarks/hc/` | Feature and performance comparisons against HomotopyContinuation v2 | `hc/feature_comparison.jl` (see [docs/homotopycontinuation-comparison.md](../docs/homotopycontinuation-comparison.md)) |
| `benchmarks/large_scale/` | Large-scale parameter homotopy and block-orbit suites | [large_scale/README.md](large_scale/README.md), `large_scale/suite.jl` |
| `benchmarks/decomposition/` | Positive-dimensional decomposition problem catalog | [decomposition/README.md](decomposition/README.md), `decomposition/validate.jl` |
| `benchmarks/nag/` | Numerical algebraic geometry sweeps and the 114-system literature survey | [nag/README.md](nag/README.md), [nag/literature/README.md](nag/literature/README.md) |
| `benchmarks/overdetermined/` | Overdetermined system benchmark suite | [overdetermined/README.md](overdetermined/README.md), `overdetermined/suite.jl` |
| `benchmarks/robustness/` | Numerical robustness and endgame golden comparisons | [robustness/README.md](robustness/README.md), `robustness/runtests.jl` |
| `benchmarks/log/` | Historical timing logs and baselines | [log/README.md](log/README.md), [log/CHANGELOG.md](log/CHANGELOG.md) |
| `benchmarks/*.jl` | Standalone micro- and feature-focused scripts (linear algebra, certification, iterators, distinctness) | Run with `julia --project=benchmarks <script>.jl` |

## Environment

Use `benchmarks/Project.toml` for suites that require extra packages (such as `MixedSubdivisions` or `BenchmarkTools`):

```sh
julia --startup-file=no --project=benchmarks -e 'using Pkg; Pkg.instantiate()'
```

Scripts that only depend on `HomotopyContinuation` itself (for example `benchmarks/nag/` and `benchmarks/hc/feature_comparison.jl v3`) can be run directly with `--project=.` from the repository root.
