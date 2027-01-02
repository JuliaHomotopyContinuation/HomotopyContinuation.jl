# Can a nonlinear test replace the determinants?

The tracker uses determinants of the Jacobian matrix to detect that a step goes to another path. In this report we study whether this can be replaced by a test that evaluates the nonlinear system at a second point. None of the rules we tried passed all tests, so the criteria in the package were not changed. A fixed direction can give the value zero on two different branches, and a test along the step can also miss that two paths were exchanged.

We used PR #764 at `f68163e6` and PR #788 at `24c9f845`. The other rules are defined in the [script for this study](probe_study.jl), which changes the methods only in its own Julia process.

## Results

We used Julia 1.13.3 with one BLAS thread. The [tests](framework.jl) were run for both PRs and for seven variants of PR #764. In the variants the determinants are not used. The predictor, the choice of the precision and the convergence test for Newton's method are the same. The suite S11 is not included.

| Tracker | Diagnostic trials passed out of 364 | Wrong assignments in diagnostics | Other failures in diagnostics | Wrong assignments in 83,664 paths | Paths that stopped in 83,664 |
|---|---:|---:|---:|---:|---:|
| PR #764 | 338 | 103 | 13 | 0 | 0 |
| PR #788 | 330 | 73 | 3 | 1,020 | 0 |
| `none` | 108 | 1,394 | 7 | 56,596 | 0 |
| `global` | 319 | 382 | 13 | 0 | 0 |
| `coordinate` | 334 | 94 | 13 | 0 | 0 |
| `uniform` | 340 | 21 | 13 | 0 | 0 |
| `power` | 326 | 23 | 61 | 0 | 52,101 |
| `growth` | 342 | 13 | 15 | 0 | 0 |
| `conjugate` | 346 | 10 | 14 | 0 | 0 |

One trial in the second column can consist of many paths. An assignment is wrong if the tracker reports success but the endpoint is not within the tolerance of the correct solution. The other failures are paths that stopped, errors when tracking backwards, and failed numerical tests. Some of these tests concern a part of the algorithm that is not used in the variant. The last two columns are for the 83,664 paths in S14. All systems were constructed to be difficult, and the numbers don't show how often errors occur for other systems.

### Comparison with certified paths

The [small reference](golden.tsv) consists of 63 certified paths. Of these, 14 paths for four systems are new. In each trial the endpoint is compared with the solution that belongs to the start solution, also if the order of the start solutions was changed.

| Tracker | Correct assignments out of 603 comparisons | Wrong assignments |
|---|---:|---:|
| PR #764 | 603 | 0 |
| PR #788 | 514 | 89 |
| `uniform` | 603 | 0 |
| `growth` | 603 | 0 |
| `conjugate` | 603 | 0 |

In S13 the systems are also solved with the default options and with stricter options forth and back. For `phase_reverse` the result of PR #788 were two distinct certified solutions, and both paths were confirmed by tracking backwards. Nevertheless, both endpoints were wrong. Therefore, the certified paths are used as the reference. Solving with stricter options is only a test for consistency.

### The 46 systems

Of the 2,484 chosen start solutions, 2,301 paths in 45 systems were certified. For 165 paths the maximal number of steps was reached, and for 18 paths a singularity was reported. For `rc_circuit_badly_scaled_issue414_instance` no path was certified. The input and the indices were compared with the stored reference.

The following trackers returned the correct endpoint for all 2,301 paths, with the strict options and with the options for the first pass. Here, every path is tracked once, without the endgame and without further attempts.

| Tracker | First-pass accepted steps | First-pass rejected steps | First-pass cost units | Strict cost units |
|---|---:|---:|---:|---:|
| PR #764 | 96,623 | 4,010 | 100,683 | 224,218 |
| `none` | 93,650 | 4,332 | 98,750 | 226,743 |
| `global` | 95,256 | 6,208 | 101,569 | 224,073 |
| `uniform` | 155,732 | 45,047 | 200,934 | 281,924 |
| `growth` | 161,066 | 40,237 | 201,454 | 283,851 |
| `conjugate` | 161,521 | 40,420 | 202,109 | 283,366 |

For the first pass the cost of `growth` was 2.00 times the cost of PR #764, and the cost of `uniform` was almost the same. The cost is the number of steps weighted by the precision. It is not the running time, and it does not contain the additional evaluation and linear system for each test. These systems alone do not show that it is dangerous to omit the determinants. In S14, however, there were 56,596 wrong endpoints for `none`.

## The rules

### 1. The nonlinear remainder

Let $v$ be a fixed direction. For a regular square system we define

$$
W(x,t;v) = J_xF(x,t)^{-1} \big(F(x+v,t)-F(x,t)\big)-v .
$$

If $F$ is replaced by $A(t)F$ with an invertible matrix $A(t)$, then $W$ does not change in exact arithmetic, because both evaluations use the same $t$. The determinant of the Jacobian matrix, on the other hand, is multiplied by $\det A(t)$. For weighted least squares problems this argument does not hold in general.

In the implementation the scaling $D$ of the variables is fixed for each segment. We compare $D^{-1}W(x,t;Dv)$ for two successive linearizations in Newton's method. After an accepted step the new value is stored. After a rejected step the old value is kept.

- `none`: neither this test nor the determinants are used.
- `global`: a step is rejected if the real part of the inner product of two successive values is negative. For this, the squares of both norms must be greater than the machine precision of `Float64`.
- `coordinate`: the same test for every coordinate. It is sufficient that one of the products is negative. Both rules are only applied under the original conditions for the use of such tests.
- `uniform`: the test for the coordinates is also used for scaled interpreted systems, and the safety tests are also used for $\beta_\tau > 0.8$. In this case the strict options for the predictor are used.
- `growth`: as `uniform`, but the step size is limited. Let $L_i=\sqrt{|v_i|^2+|W_i|^2}$ in scaled coordinates and $R=\max_i L_{i,\mathrm{new}}/L_{i,\mathrm{old}}$. If $R>1$, then the next step is at most $0.9h_{\mathrm{prev}}/(R-1)$. This is the distance to the singularity if the norm grows like the inverse of this distance, which is an assumption.
- `conjugate`: as `growth`, but with the complex conjugate of the direction.

In S02 there is a test with a second pair of solutions that are close to each other. Here, `global` missed 284 wrong endpoints and `coordinate` eight. The reason is that a large value in a coordinate that does not change can hide the change of sign in the inner product. With `growth` there were four wrong endpoints, but two paths stopped in S07 for the branch with exponent 1.5.

### 2. A fixed direction is not sufficient

In the systems of [S15](phase_folds.jl) we have the equations $y=1$ and, in dimension three, $z=1$. The first equation is

$$
 (1+iat)^2 \big[(x-c(t))^2 - (t^2+e^2)- k(y-1)^2 - l(z-1)^2\big]=0 ,
$$

where $c(t)=2+t^2-t^3/3$ and $e=10^{-6}$. The terms with $k$ and $l$ and their first derivatives vanish at the solutions. Therefore, the solutions and the Jacobian matrices on both branches do not depend on $k$ and $l$.

Let $u$ be the displacement. Then, the first coordinate of the remainder at a solution is

$$
 W_1 = \frac{u_1^2-k u_2^2-l u_3^2}{2(x-c(t))}.
$$

For $l=0$ and $k=(u_1/u_2)^2$ this is zero on both branches. In dimension three the original direction is proportional to $(w e^{i\theta},e^{2i\theta},e^{3i\theta})$. If we choose $k=2w^2\cos(2\theta)$ and $l=-w^2$, then the value is zero for this direction and for its complex conjugate. In the tests the coefficients are always computed from the original direction, also if the tracker uses another one.

The 18 paths on the positive branch were certified. The tracker of PR #764 returned four wrong endpoints, but `solve` with default options returned the correct endpoint in all 18 cases. With `growth` there were nine and with `conjugate` six wrong endpoints for the tracker. In both cases the three examples for which both directions give zero were wrong.

### 3. The distance to a singularity

For a single power $x=C+(d-s)^\alpha$, for which the first two Taylor coefficients are nonzero, we have

$$
 z=3x_3/x_2-2x_2/x_1=1/d,\qquad
 \operatorname{Re}(\overline{z}x_3/x_2)=(2-\alpha)/(3|d|^2).
$$

The rule `power` is as `uniform`, but the step is at most $0.9/|z|$ if $\operatorname{Re}z>0$ and the second expression is positive. All five tests in S07 for the step size close to the critical exponent were passed. In S14, however, 52,101 paths stopped, and also two smooth paths with a turn. At a regular turn the first derivative can be small, and then $x_2/x_1$ is arbitrarily large. So three coefficients are not sufficient to decide whether the path behaves like a single power.

### 4. The displacement between two points

The script [secants.jl](secants.jl) observes the accepted steps and does not change them. Let $u=x_{\mathrm{new}}-x_{\mathrm{old}}$. We compare the remainder for $u$ at the old point with the remainder for $-u$ at the new point. For PR #764 there were 674 accepted steps in S15. The real part of the inner product was negative for all four steps to a wrong branch and for no other step.

The following two examples show that this is not true in general.

1. Let $(x-2-1.25t)^2=t^2+(3/8)^2$. The positive branch goes from 2 to 3.25 as $t$ goes from $-1/2$ to $1/2$. The wrong endpoint is 2, and the displacement to this point is zero.
2. Let $F=x-t+t(x-t)^2$. The path $x=t$ is regular and the Jacobian is 1. The remainder is $t u^2$, which changes its sign at zero although the path is a straight line.

Both paths are certified in the tests. In the first example the wrong endpoint is given to the test. We do not claim that the tracker takes this step.

## Conclusion

The new tests are used for future changes, and the rules above are not used in the package. With a single direction a change of the branch can be missed, and the sign of the remainder can also change on a regular path. It is an open question whether one can bound the Newton correction on the whole segment of a step, and whether the cost would be acceptable. Such a rule must be tested with the examples in Sections 2 and 4.

## Repeat the computations

First, compute the [reference](README.md). Each revision needs its own Julia project, but the files of the benchmark must be the same. If known errors are found, the exit code of `framework.jl` is 1 and the table is still written. One should look at the table before concluding that this is the case. Use a new Julia process for each rule.

```sh
D=benchmarks/robustness
julia --project=. --startup-file=no -t2 "$D/framework.jl" --out "$OUT/current.tsv"
julia --project="$PR788" --startup-file=no -t2 "$D/framework.jl" --out "$OUT/pr788.tsv"
for mode in none global coordinate uniform power growth conjugate
do
    julia --project=. --startup-file=no -t2 "$D/probe_study.jl" "$mode" --out "$OUT/$mode.tsv"
done
julia --project=. --startup-file=no -t1 "$D/secants.jl"
julia --project=. --startup-file=no -t4 "$D/probe_study.jl" growth --certified "$OUT/reference" "$OUT/growth"
python3 "$D/check.py" "$D/golden.tsv" "$OUT/growth"
julia --project=. --startup-file=no -t1 "$D/probe_study.jl" growth --direct "$SAMPLE_REFERENCE" "$INPUTS" 64 > "$OUT/growth-direct.tsv"
```

Here, `PR788` is a directory with the revision `24c9f845` and the same dependencies. `SAMPLE_REFERENCE` is the stored reference for the 46 systems from the [first measurements](results-605e4e87.md). It must not be in the same directory as the small reference. Before adding up the work, check that the systems, the input, the indices of the start solutions and the options are the same.
