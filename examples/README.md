# Examples

The examples are available as a [Jupyter notebook](review.ipynb) and as a [Julia script](review.jl). Both contain the same computations and explanations. In the notebook the plots are displayed below the computations. The script prints the paths of the three SVG files instead.

## Run the examples

Julia 1.13 or later is needed. First, install the dependencies of the project from the root of this repository.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### Julia

If the script is run in a terminal, progress bars are displayed during the computations.

```sh
julia --project=. --threads=2 examples/review.jl
```

To study the results afterwards, start `julia --project=. --threads=2` and run the following commands.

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

For the notebook the IJulia kernel is needed. It can be installed by `julia -e 'using Pkg; Pkg.add("IJulia")'`. On macOS or Linux, JupyterLab is then started as follows.

```sh
JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 jupyter lab examples/review.ipynb
```

Select the kernel for Julia 1.13 or later. To run the whole notebook use Run → Run All Cells in the menu. To run a single cell use Shift+Enter. We recommend to start with a new kernel. The first cell checks that the package is loaded from this repository.

## Contents

With two threads the computations take between four and six minutes on a fast computer, and longer if the package must be compiled first. Some of the examples are large, so that one can see the progress bars. The running times and the order of the solutions can change from run to run. The numbers of solutions should not change.

| Section | Content |
| --- | --- |
| 1. Total degree | We track a single path, and then all 131,072 paths. We show the short and the full output, the residuals and a plot. |
| 2. Certification | We shift periodic sequences and certify both lists. Together they have 262,144 entries and 131,072 distinct solutions. The solutions are saved, read from the file and certified again. With an iterator we find four real solutions. |
| 3. Polyhedral starts | A polyhedral start system with 8,193 paths. The total degree bound is 1,594,323. |
| 4. Monodromy | We start from one equilibrium and find 59,049 solutions. They are tracked to nine different loads, which gives 531,441 paths. We compare the number of real solutions with a numerical test for stability. |
| 5. Witness sets | An affine surface and a projective curve, both of degree 59,049. Then, we decompose another system into two curves of degree 128 and test membership. |
| 6. Pseudo-witness sets | The image of a polynomial map with 6,561 certified preimages. The trace test indicates that no points are missing. |
| 7. Tracking | Single steps of the tracker and a singular endpoint. We compare certificates for endpoints with certificates for 4,096 paths. In the last example there are two uncertain endpoints, and therefore no solutions are returned. |
| 8. Certified permutations | Two loops that permute the same solutions. The group has order 8,192 and preserves 2,048 pairs. |

### Mixed dimensions in Section 5

The second part of Section 5 follows the article [Numerical Irreducible Decomposition in Julia](https://arxiv.org/pdf/2608.01966). We start with the system of three equations from Example 1.1 and compare `nid` with `regeneration` followed by `decompose`. The file `components.svg` shows two real sections of the variety. Then, we consider the eight isolated points, a special line, membership tests, the intersection with a sphere, the order of the equations, dimensions in projective space, and a rational curve.

In the last cell Example 1.1 is computed with 50 different seeds. For every seed `paper_checks` stores whether the degrees are correct and, separately, the status of `diagnose`. Correct degrees do not prove that all components were found. For seed 8044 the eight isolated points are also compared, because two paths had the same endpoint for this seed in an earlier version of the code.

In the examples the seeds are fixed. To run the examples from the article with their original options use `julia --project=. test/nid_examples.jl`. How witness sets are checked is explained in the [guide for numerical algebraic geometry](../docs/geometry.md#recover-missing-witness-points).

## Pictures

The first picture shows the progress bar for a total degree homotopy. The number of solutions is only known after the endgame.

![Progress bar for a total degree homotopy at ten percent](total-degree-progress.png)

The next picture shows the first coordinates of all periodic sequences.

![Periodic points of the quadratic map](periodic-points.png)

In the last picture one can see where the number of stable equilibria decreases to one.

![Number of equilibria for different loads](spring-load.png)

In the notebook the progress bar is updated in the cell, and its last state is kept. In a terminal it is animated. If the output is redirected to a file, plain text is written. "Phase time" is the time for one step of a computation, and "Total time" is the time for the whole call including compilation. Use `progress = false` to disable the progress bar for a single call.

For certified path tracking, the number of paths, the number of certified paths and the number of steps are displayed. For certified monodromy, the number of the loop and the number of matched endpoints are displayed as well. The counting starts at zero for every loop, and the last output is for both loops together.

At the end, the script prints all running times and the name of the output directory. Every run has its own temporary directory with the files `points.txt`, `loads.txt`, `certificates.txt`, `periodic-points.svg`, `spring-load.svg` and `components.svg`. The first two can be read with `read_solutions` and `read_parameters`. The file with the certificates is only meant for reading.

## How to change the examples

Changes should be made in [review.jl](review.jl). Here, `# %%` starts a cell with code, and `# %% [markdown]` starts a cell with text. The functions for measuring times, for the progress bars and for the plots are in [review_support.jl](review_support.jl). The notebook is then generated and checked with Python 3.

```sh
python3 examples/build_review.py
python3 examples/build_review.py --check
```
