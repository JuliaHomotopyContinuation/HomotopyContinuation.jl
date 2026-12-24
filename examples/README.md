# Review the v3 interface

Run the [Jupyter notebook](review.ipynb) or the [Julia script](review.jl).
Both contain the same examples, explanations and checks. The notebook shows
the plots with the results. The script prints the paths to the three SVG files.

## Run the demo

Start in the root of this repository. Use Julia 1.13 or later.
Install the project dependencies once.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### Julia

Run the script in a terminal to see the live progress panels.

```sh
julia --project=. --threads=2 examples/review.jl
```

To inspect the results after the run, start `julia --project=. --threads=2`
and enter the following commands at the Julia prompt.

```julia
include("examples/review.jl")
orbit_result                # Full report
println(orbit_result)       # Short summary
statistics(orbit_result)
solution(r)                 # All coordinates of the first tracked path
show(IOContext(stdout, :limit => false), "text/plain", c)  # Both enclosures
first(solutions(orbit_result), 3)
certification(geo_projective)
```

### JupyterLab

Use JupyterLab with the IJulia kernel. If you need the kernel, run
`julia -e 'using Pkg; Pkg.add("IJulia")'` from your usual Julia environment.
On macOS or Linux, start JupyterLab with this command.

```sh
JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 jupyter lab examples/review.ipynb
```

Select the Julia 1.13 kernel or a later Julia kernel. Select **Run → Run All Cells**.
You can also use **Shift+Enter** to run one cell at a time. Start with a fresh
kernel. The first cell checks that Julia loaded the package from this checkout.

## What to inspect

Allow four to six minutes on a fast computer with two Julia threads.
Initial compilation can take longer. The large examples use real calculations
to keep the progress panels visible. Run times and the order of the solutions
can change. Compare the counts and the checks below each result.

| Section | Check |
| --- | --- |
| 1. Total degree | Track one path. Solve all 131,072 paths. Compare the short and full reports, the residuals and the plot. |
| 2. Certification | Shift the periodic sequences. The two lists have 262,144 entries and 131,072 distinct certified roots. Read back the saved points and certify them again. The iterator finds four real roots. |
| 3. Polyhedral starts | Compare 8,193 paths with the total degree bound of 1,594,323. |
| 4. Monodromy | Start from one equilibrium. Track 59,049 roots to each of nine loads. The sweep tracks 531,441 paths. Compare the real root counts with the numerical stability test. |
| 5. Witness sets | Compare an affine surface with a projective curve. Both have degree 59,049. Decompose a different system into two curves of degree 128 and test membership. |
| 6. Pseudo-witness sets | Inspect 6,561 certified lifts of a polynomial map. The trace test gives numerical evidence of completeness. |
| 7. Tracking | Inspect a single step and a singular endpoint. Compare endpoint certificates with proofs for 4,096 full paths. In the last example two uncertain endpoints give zero accepted solutions. |
| 8. Certified permutations | Inspect two loops that permute the same roots. Check the group order of 8,192 and the 2,048 pairs it preserves. |

### Mixed dimensions in Section 5

The second part of Section 5 follows [Paul Breiding’s paper](https://arxiv.org/pdf/2608.01966).
Start with the three equations in Example 1.1. Compare `nid` with
`regeneration` followed by `decompose`. Inspect the two real sections in
`components.svg`. Check the eight isolated points, a special line, membership,
a sphere intersection, equation order, projective dimensions and a rational curve.
The last cell repeats Example 1.1 with 50 seeds. For each seed, `paper_checks`
records the degree comparison and the diagnostic status separately.
A match does not prove that the calculation found every component.
The demo also checks all eight isolated points for seed 8044. Two paths
reached the same endpoint in an earlier version of v3 for this seed.
The demo sets seeds for repeatable comparisons. To check the published calls
with their original options, run `julia --project=. test/nid_examples.jl`.
The [migration guide](../docs/hc-migration.md#how-does-v3-check-the-witness-sets)
explains how v3 checks a sample and when it changes the chart.

## JupyterLab previews

The first panel shows a total degree solve in progress. The path count
increases before the endgame determines the solution count.

![Total degree solve at ten percent](total-degree-progress.png)

The first plot shows the initial coordinates of all periodic sequences.

![Periodic points of the quadratic map](periodic-points.png)

The second plot shows where the stable equilibrium count drops to one.

![Result of the spring load sweep in JupyterLab](spring-load.png)

The notebook replaces each progress panel in the cell when the counts change.
It retains the last panel. A terminal shows the native animation. Redirected
output uses a plain text log. **Phase time** measures one stage of a solve.
**Total time** measures the full call, including compilation.
Use `progress = false` to skip the panel for an individual call.
Certified tracking shows processed paths, successful proofs and step counts.
Certified monodromy also shows the loop number and endpoint matches.
Each loop starts at zero. The final panel combines both loops.

The final section lists all measured times and the output directory.
Each run keeps its own temporary directory. It contains `points.txt`,
`loads.txt`, `certificates.txt`, `periodic-points.svg`, `spring-load.svg` and
`components.svg`.
Use `read_solutions` and `read_parameters` for the first two files.
The certificate file is a report for inspection.

## Keep the two versions in sync

Edit [review.jl](review.jl). Each `# %%` starts a code cell. Each
`# %% [markdown]` starts a text cell. Both versions use
[review_support.jl](review_support.jl) for timing, progress and plots.
Use Python 3 to generate a clean notebook and check it.

```sh
python3 examples/build_review.py
python3 examples/build_review.py --check
```
